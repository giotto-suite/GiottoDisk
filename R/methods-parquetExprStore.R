#' @include class-parquetExprStore.R
NULL

# storeRead ####
# Two-phase op execution:
#   @ops       chain prefix: folded into the composed query via @read_fun
#              wrap + .pe_apply_ops before materialization.
#   @post_ops  chain suffix: applied AFTER the lazy query has been
#              collected, mutating `value` in place. Only applied for
#              output modes that materialize (tibble / data.table /
#              dgcmatrix). `query` and `duckdb` outputs return the
#              lazy-only view — callers using those outputs are
#              responsible for applying @post_ops themselves if they
#              want fully-baked values.
#
# Two lazy carriers, one set of modifications:
#   query      an Acero query over an arrow Dataset.
#   duckdb     a tbl_dbi over duckdb's own `read_parquet`, compiled by
#              .pestore_to_duckdb. DuckDB owns the scan; arrow is not in
#              the path at all.
# Both apply the SAME subset predicates (.pe_apply_axis_pred) and the SAME
# op chain (.pe_apply_ops), because both are dplyr and dplyr lowers to
# Acero and dbplyr alike. Switching between the two outputs changes who
# executes the scan, not what the scan returns.
#
# Index remapping is a SEPARATE bake step from @post_ops, and only the
# dgcmatrix output currently performs it:
#   dgcmatrix  row_id / col_id are remapped to subset positions (via
#              .pe_remap_row / .pe_remap_col, always AFTER @post_ops --
#              the executors key on on-disk ids) and surfaced as
#              @feat_ids / @cell_ids dimnames. Rows whose ids fall
#              outside the current subset are dropped.
#   tibble     row_id / col_id come back as raw ON-DISK ids, not yet
#   data.table remapped, and no unmappable-row filtering is applied.
#              Callers needing subset positions call .pe_remap_row /
#              .pe_remap_col themselves -- normally AFTER aggregating,
#              since remap is a per-row match() against @cell_idx /
#              @gene_idx and is far cheaper on an 18k-row aggregate than
#              on a full triplet stream.
#   query      raw on-disk ids (no materialization, so no remap).
#   duckdb
#
# The tabular outputs are expected to converge on dgcmatrix's remapped
# coordinates; until they do, treat their id columns as on-disk.

# ---- shared axis predicates -------------------------------------------------
#
# `cell_idx` / `gene_idx` narrowing becomes an arrow predicate. Three shapes,
# all exact -- the predicate admits precisely the in-view entries, so nothing
# downstream re-filters:
#
#   1. gapless               -> range alone
#   2. gaps, few dropped     -> range AND `!(x %in% dropped)`
#                               (the range is required for CORRECTNESS here)
#   3. gaps, few kept        -> `x %in% kept` alone, NO range
#
# Case 3 looks like an omission and is not: a `col_id` range prunes no row
# groups (the file is cell-major) while still costing a comparison per row.
# Adding it "for symmetry" is a measured regression. adr/0008 has the numbers
# and the sort-order argument.
#
# Bounds come from min/max, never first/last -- `idx` is not guaranteed sorted
# (`feats_to_use` may be HVG-rank ordered). Gap detection runs on unique values
# so duplicates cannot make `n == span` accidentally true, and `dropped` is
# materialized only when case 2 wins.

#' @keywords internal
#' @noRd
.pe_axis_pred <- function(idx) {
    if (length(idx) == 0L) return(NULL)
    u  <- unique(as.integer(idx))
    lo <- min(u)
    hi <- max(u)
    span <- hi - lo + 1L
    gapless  <- (length(u) == span)
    use_anti <- !gapless && (span - length(u)) < length(u)
    list(lo = lo, hi = hi,
         gapless   = gapless,
         use_anti  = use_anti,
         use_range = gapless || use_anti,
         dropped   = if (use_anti) setdiff(lo:hi, u) else integer(0),
         kept      = u)
}

# Emit a plan as quoted predicate expressions over column `col`, with values
# inlined as literals. One emitter for both consumers: `storeRead` chains them
# onto a lazy query, `.union_substore_filter_expr()` ANDs them into a
# per-substore clause. Returns list() when there is nothing to filter.

#' @keywords internal
#' @noRd
.pe_axis_pred_exprs <- function(plan, col) {
    if (is.null(plan)) return(list())
    sym <- as.name(col)
    out <- list()
    if (plan$use_range) {
        out[[length(out) + 1L]] <-
            bquote(.(sym) >= .(plan$lo) & .(sym) <= .(plan$hi))
    }
    if (!plan$gapless) {
        out[[length(out) + 1L]] <- if (plan$use_anti) {
            bquote(!(.(sym) %in% .(plan$dropped)))
        } else {
            bquote(.(sym) %in% .(plan$kept))
        }
    }
    out
}

# Apply an axis plan to a lazy query, on either carrier. One site for both, so
# a subset can never be applied to one output and skipped on the other.
#
# The shapes come from `.pe_axis_pred_exprs()` in every case; this only decides
# HOW a membership set reaches the engine. Acero takes it as a hash set, which
# is what adr/0008 measured and there is nothing to fix. dbplyr inlines it into
# the query TEXT, so on a tbl_dbi a large set becomes a large SQL string:
# measured over a 500k-row scan, 1k ids cost the same as a registered
# semi-join, 20k cost 8x, and 100k cost 38x on top of 778 KB of SQL. Above the
# threshold the ids are registered instead and the test becomes a semi/anti
# join, which dbplyr renders as EXISTS / NOT EXISTS -- the same shape the
# tabular path's `id_filter` already uses, and NULL-safe where NOT IN is not.
#
# The range half is kept as literals either way: shape 2 needs it for
# correctness (adr/0008), and it is also the only half DuckDB can turn into a
# row-group prune.

#' @keywords internal
#' @noRd
.pe_apply_axis_pred <- function(x, plan, col) {
    if (is.null(plan)) return(x)
    ids <- if (plan$use_anti) plan$dropped else if (!plan$gapless) plan$kept
           else integer(0L)
    thresh <- getOption("giottodisk.duckdb_in_subquery_threshold", 100L)
    if (!inherits(x, "tbl_dbi") || length(ids) <= thresh) {
        for (p in .pe_axis_pred_exprs(plan, col)) x <- dplyr::filter(x, !!p)
        return(x)
    }
    if (plan$use_range) {
        sym <- as.name(col)
        x <- dplyr::filter(x,
            !!bquote(.(sym) >= .(plan$lo) & .(sym) <= .(plan$hi)))
    }
    ids_tbl <- .pe_register_ids(dbplyr::remote_con(x), ids, col)
    if (plan$use_anti) {
        dplyr::anti_join(x, ids_tbl, by = col)
    } else {
        dplyr::semi_join(x, ids_tbl, by = col)
    }
}

#' @keywords internal
#' @noRd
.pe_register_ids <- function(conn, ids, col) {
    name <- tolower(paste0("gd_peid_", .make_uid()))
    tab <- do.call(arrow::arrow_table,
        stats::setNames(list(as.integer(ids)), col))
    duckdb::duckdb_register_arrow(conn, name, tab)
    dplyr::tbl(conn, name)
}


# * pestore ####

#' @rdname storeRead
#' @param max_rows,max_cols integer or `Inf` (optional). Set a dimension
#'   guard for `output = "dgcmatrix"`. A materialized sparseMatrix must
#'   have at least one axis narrowed to within the cap — both exceeding
#'   errors. Defaults via `getOption("giottodisk.dgc_max_rows", 100L)` /
#'   `getOption("giottodisk.dgc_max_cols", 100L)`. Asymmetric so
#'   "narrow slice" usage (100 × Inf or Inf × 100) is allowed; the
#'   intent is `[`-subset along one axis before materializing. Pass
#'   `Inf` to disable the cap on an axis (`Inf`/`Inf` disables the
#'   guard entirely).
#'
#'   These are **not** a chunk size. They guard a single materialization
#'   against accidentally pulling the whole store into memory; they do not
#'   size or enable the streaming windows that bounded passes use. For those
#'   see [storeChunkInfo()].
#' @section Index coordinates by output mode:
#' `parquetExprStore` / `unionParquetExprStore` outputs differ on *two*
#' independent axes, and switching `output` changes both.
#'
#' Beyond whether `@post_ops` are applied (see Details), the `row_id` /
#' `col_id` columns are not in the same coordinate system across modes:
#'
#' * `output = "dgcmatrix"` and `output = "dbmatrix"` return values indexed by
#'   **subset position**, with `@feat_ids` / `@cell_ids` attached as
#'   dimnames. Rows whose ids fall outside the store's current `[`-subset are
#'   dropped.
#' * `output = "tibble"` and `output = "data.table"` return the raw
#'   **on-disk** `row_id` / `col_id`, without remapping and without
#'   unmappable-row filtering, even though `@post_ops` *are* applied. A
#'   caller that needs subset positions applies `.pe_remap_row()` /
#'   `.pe_remap_col()` itself, and is usually better off doing so after
#'   aggregating -- remapping is a per-row `match()` against `@cell_idx` /
#'   `@gene_idx`, so it is far cheaper on a per-gene aggregate than on a
#'   full triplet stream.
#' * `output = "query"` and `output = "duckdb"` never materialize, so ids
#'   are likewise raw on-disk values.
#'
#' The practical consequence: moving from `"dgcmatrix"` to a tabular
#' output does not error, but `row_id` / `col_id` silently change meaning.
#' The tabular modes are expected to converge on the remapped coordinates
#' in a later release; until then, treat their id columns as on-disk.
#' @export
setMethod("storeRead", signature("parquetExprStore"), function(store,
    output = c("query", "tibble", "duckdb", "dgcmatrix", "dbmatrix"),
    max_rows = NULL, max_cols = NULL, ...) {
    if (is.character(output)) output <- match.arg(output)

    if (identical(output, "dbmatrix")) {
        dots <- list(...)
        .check_duckdb_dots(dots)
        return(.pestore_to_dbmatrix(store,
            duckdb_params = dots$duckdb_params %||% list()))
    }

    # duckdb rebuilds the scan from `read_parquet` rather than reading through
    # an arrow Dataset, so it returns before the @read_fun wrap below — that
    # wrap composes an ARROW query and this path never builds one. The subset
    # predicates and the op chain are applied inside, by the same functions.
    # `fields` / `callback` / `duckdb_params` have no formals here; they reach
    # `queryableStore`'s method through `...`, so read them off it.
    if (identical(output, "duckdb")) {
        dots <- list(...)
        .check_duckdb_dots(dots)
        return(.pestore_to_duckdb(store,
            fields        = dots$fields,
            callback      = dots$callback,
            duckdb_params = dots$duckdb_params %||% list()))
    }

    # Phase 1: wrap @read_fun with subset filters + arrow-side @ops
    has_subset <- length(store@cell_idx) > 0L || length(store@gene_idx) > 0L
    has_ops    <- length(store@ops) > 0L
    if (has_subset || has_ops) {
        orig_rf <- store@read_fun
        ops <- store@ops
        # Plans are built by `.pe_axis_pred()` and applied by
        # `.pe_apply_axis_pred()`, shared with the union read path and with the
        # duckdb rebuild so all three get the same predicates. See those
        # functions for the strategy and the measurements behind it.
        ci_plan <- .pe_axis_pred(store@cell_idx)
        gi_plan <- .pe_axis_pred(store@gene_idx)

        store@read_fun <- function(x, ...) {
            ds <- orig_rf(x, ...)
            ds <- .pe_apply_axis_pred(ds, ci_plan, "row_id")
            ds <- .pe_apply_axis_pred(ds, gi_plan, "col_id")
            if (length(ops) > 0L) ds <- .pe_apply_ops(ds, ops)
            ds
        }
    }

    # dgcmatrix intercept: collect + apply @post_ops + build sparseMatrix
    if (identical(output, "dgcmatrix")) {
        atab <- callNextMethod(store = store, output = "query", ...)
        return(.pe_to_dgcmatrix(store, atab,
            max_rows = max_rows, max_cols = max_cols))
    }

    # query: return lazy without applying @post_ops (documented)
    if (identical(output, "query")) {
        return(callNextMethod(store = store, output = output, ...))
    }

    # tibble path: collect + apply @post_ops R-side. @post_ops mutates
    # via data.table `:=`, so convert to data.table for the mutation, then
    # back to tibble to preserve the "tibble" output contract.
    df <- data.table::as.data.table(
        callNextMethod(store = store, output = "tibble", ...))
    df <- .pe_apply_post_ops_df(df, store@post_ops)
    dplyr::as_tibble(df)
})

# Build a Bioconductor-convention sparseMatrix (rows = genes, cols = cells)
# from the lazy arrow triplet query. The `x` slot is filled from `value`,
# which @post_ops has already mutated in place -- there is no separate
# normalized column. dimnames = (feat_ids, cell_ids) reflect any pending
# subset state since `[` already narrows those slots.
#
# Asymmetric dimension guard: a materialized matrix is intended as a
# "slice" of the dataset. At least one axis must be within
# max_rows / max_cols; both unbounded is rejected with a clear hint to
# `[`-subset first. Defaults from options
# `giottodisk.dgc_max_rows` / `giottodisk.dgc_max_cols` (100 each).
#
# TODO ScaledMatrix: when zscoreScaleParam / per-gene centering arrives
# (cell-population op kind), the dgCMatrix here can be wrapped in
# ScaledMatrix::ScaledMatrix(., center = gene_means, scale = gene_sds)
# so per-gene centering applies lazily on top of the sparse libsize-log
# values without densifying. The op record's gene-axis lookup table
# would supply `center` / `scale` directly.

.pe_check_dgc_dims <- function(n_rows, n_cols, max_rows, max_cols) {
    if (is.null(max_rows)) max_rows <-
        getOption("giottodisk.dgc_max_rows", 100L)
    if (is.null(max_cols)) max_cols <-
        getOption("giottodisk.dgc_max_cols", 100L)
    # Accept Inf as "no cap on this axis"; otherwise require a whole number.
    .as_cap <- function(x, nm) {
        if (is.numeric(x) && length(x) == 1L && !is.na(x) &&
            (is.infinite(x) || x %% 1 == 0)) {
            return(if (is.infinite(x)) x else as.integer(x))
        }
        stop("`", nm, "` must be a whole number or `Inf`.", call. = FALSE)
    }
    max_rows <- .as_cap(max_rows, "max_rows")
    max_cols <- .as_cap(max_cols, "max_cols")
    # Asymmetric guard: at least one axis must be ≤ its cap.
    if (n_rows > max_rows && n_cols > max_cols) {
        stop("[storeRead] dgcmatrix output would materialize ",
             format(n_rows, big.mark = ","), " genes x ",
             format(n_cols, big.mark = ","),
             " cells, with neither axis below the cap (max_rows = ",
             max_rows, ", max_cols = ", max_cols, "). ",
             "`[`-subset along one axis first, or override via ",
             "`max_rows` / `max_cols` args or options ",
             "`giottodisk.dgc_max_rows` / `giottodisk.dgc_max_cols`.",
             call. = FALSE)
    }
    invisible(NULL)
}

.pe_to_dgcmatrix <- function(store, atab,
    max_rows = NULL,
    max_cols = NULL) {
    n_rows <- as.integer(store@n_genes)
    n_cols <- as.integer(store@n_cells)
    # `max_rows` / `max_cols` are a contract about the matrix the caller
    # receives, so the cap is checked against the oriented dims.
    cap <- .pe_orient(store, n_rows, n_cols)
    .pe_check_dgc_dims(cap[[1L]], cap[[2L]], max_rows, max_cols)

    # `atab` is the lazy query with @ops + @cell_idx / @gene_idx already
    # composed (built by callNextMethod(output = "query") in the caller).
    # Only the three triplet columns are read: the partition column
    # `source_id` is one string per stored value, and converting it cost more
    # time and memory than the rest of the read together. @post_ops are the
    # one consumer of it (a `multiply` payload is keyed by uid), so it is kept
    # only when there are any.
    row_id <- col_id <- value <- source_id <- NULL  # NSE
    if (length(store@post_ops) > 0L) {
        df <- dplyr::collect(dplyr::select(atab,
            dplyr::any_of(c("row_id", "col_id", "value", "source_id"))))
        data.table::setDT(df)
        # Apply @post_ops R-side; mutates df$value in place.
        df <- .pe_apply_post_ops_df(df, store@post_ops)
        col_ids <- df$col_id
        row_ids <- df$row_id
        x_col <- df$value
        rm(df)
    } else {
        # Without post-ops no table is needed: pull each column out of the
        # arrow result and drop the result before the matrix is built.
        tab <- arrow::as_arrow_table(dplyr::select(atab, row_id, col_id, value))
        col_ids <- as.vector(tab$col_id)
        row_ids <- as.vector(tab$row_id)
        x_col <- as.vector(tab$value)
        rm(tab)
    }

    # Map original parquet ids -> 1..n_rows / 1..n_cols positions.
    # row_id (cell axis) -> j (matrix col); col_id (gene axis) -> i (matrix row).
    i_pos <- .pe_remap_col(col_ids, store)
    j_pos <- .pe_remap_row(row_ids, store)
    rm(col_ids, row_ids)

    .pe_build_csc(store, i_pos, j_pos, x_col, n_rows, n_cols)
}

# Assemble the dgCMatrix from storage-axis positions (i = gene, j = cell),
# dropping positions outside the view. Shared by the single-store and union
# builders.
#
# Built as CSC directly: one radix order of the entries plus a column count
# for @p. `Matrix::sparseMatrix()` goes through a triplet matrix and a
# conversion, holding several full copies of i, j and x at once -- measured at
# about twice the transient memory on an 87M-value window. The direct build
# assumes each (row, column) pair occurs once, which a store's triplets
# satisfy; if one ever does not, it falls back to `sparseMatrix()`, which sums
# duplicates as before.
.pe_build_csc <- function(store, i_pos, j_pos, x, n_rows, n_cols) {
    keep <- !is.na(i_pos) & !is.na(j_pos)
    if (!all(keep)) {
        i_pos <- i_pos[keep]; j_pos <- j_pos[keep]; x <- x[keep]
    }
    rm(keep)

    # Last logical-position site: which storage axis becomes the matrix row.
    ij <- .pe_orient(store, i_pos, j_pos)
    rm(i_pos, j_pos)
    rows <- as.integer(ij[[1L]])
    cols <- as.integer(ij[[2L]])
    rm(ij)
    dims <- as.integer(unlist(.pe_orient(store, n_rows, n_cols)))
    dimnames <- .pe_orient(store, store@feat_ids, store@cell_ids)

    o <- order(cols, rows, method = "radix")
    rows <- rows[o]
    x <- as.double(x)[o]
    cols <- cols[o]
    rm(o)

    p <- c(0L, cumsum(tabulate(cols, nbins = dims[[2L]])))

    # Once ordered, rows must rise strictly within each column. A step that
    # does not rise is either a column boundary or a duplicate pair.
    steps <- which(diff(rows) <= 0L)
    if (length(steps) &&
        length(setdiff(steps, p[-c(1L, length(p))]))) {
        return(Matrix::sparseMatrix(i = rows, j = cols, x = x, dims = dims,
            dimnames = dimnames, repr = "C"))
    }
    rm(cols, steps)

    methods::new("dgCMatrix",
        i = rows - 1L,
        p = as.integer(p),
        x = x,
        Dim = dims,
        Dimnames = lapply(dimnames, function(d) if (length(d)) d else NULL)
    )
}

# * upestore ####

# storeRead: fuses substores via Arrow's UnionDataset (purely virtual —
# no filesystem ops). Per-substore subset state (@cell_idx / @gene_idx)
# is preserved by wrapping each substore's read_fun the same way
# parquetExprStore::storeRead does. Output dispatch (query / tibble /
# duckdb) handled inline since unionParquetExprStore doesn't inherit
# queryableStore.

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("unionParquetExprStore"), function(store,
    fields = NULL,
    output = c("query", "tibble", "duckdb", "dgcmatrix", "dbmatrix"),
    callback = NULL,
    duckdb_params = list(),
    max_rows = NULL, max_cols = NULL,
    ...) {
    output <- match.arg(output, choices = c("query", "tibble", "duckdb",
        "dgcmatrix", "dbmatrix"))

    if (identical(output, "dbmatrix")) {
        .check_duckdb_dots(list(...))
        return(.pestore_to_dbmatrix(store, duckdb_params = duckdb_params))
    }

    # duckdb rebuilds the scan natively and returns before the arrow union
    # below. It applies the same composite substore filter and the same @ops.
    if (identical(output, "duckdb")) {
        .check_duckdb_dots(list(...))
        return(.pestore_to_duckdb(store, fields = fields,
            callback = callback, duckdb_params = duckdb_params))
    }

    # Open each substore as a Dataset (no read_fun wrapping), then union
    # them via `arrow::open_dataset(list(...))`. Per-substore
    # `@cell_idx`/`@gene_idx` filters from `[`-subset are applied as a
    # single composite source_id-aware expression below -- previously we
    # wrapped each substore's read_fun with `dplyr::filter`, which
    # converted Dataset to arrow_dplyr_query and broke the union step
    # (open_dataset(list(...)) can't accept arrow_dplyr_query objects).
    substore_dsets <- lapply(store@stores, .store_simple_read)
    atab <- arrow::open_dataset(substore_dsets)

    filt_expr <- .union_substore_filter_expr(store@stores)
    if (!is.null(filt_expr)) {
        atab <- dplyr::filter(atab, !!filt_expr)
    }
    # Apply union-level @ops chain. Composite (source_id, orig_row_id)
    # cell-axis keys span all substores in a single join, identical to
    # the single-store path. No per-substore dispatch needed.
    if (length(store@ops) > 0L) {
        atab <- .pe_apply_ops(atab, store@ops)
    }

    if (!is.null(fields)) atab <- dplyr::select(atab, dplyr::all_of(fields))
    if (!is.null(callback)) atab <- callback(atab)
    switch(output,
        # query: return lazy without applying @post_ops
        "query"  = atab,
        # tibble: collect + apply @post_ops R-side; return tibble
        "tibble" = {
            df <- data.table::as.data.table(dplyr::collect(atab))
            df <- .pe_apply_post_ops_df(df, store@post_ops)
            dplyr::as_tibble(df)
        },
        # dgcmatrix: collect + apply @post_ops + build sparseMatrix
        "dgcmatrix" = .union_pe_to_dgcmatrix(store, atab,
            max_rows = max_rows, max_cols = max_cols)
    )
})


# dgCMatrix materialization for unionParquetExprStore — same shape as the
# single-store path. The union's storeRead has already composed @ops +
# substore filters into the lazy query; collect and build sparseMatrix.
# Position mapping is done via union-level @feat_ids / @cell_ids, which
# reflect any pending [`-subset state.

.union_pe_to_dgcmatrix <- function(store, atab,
                                    max_rows = NULL, max_cols = NULL) {
    n_rows <- as.integer(store@n_genes)
    n_cols <- as.integer(store@n_cells)
    # `max_rows` / `max_cols` are a contract about the matrix the caller
    # receives, so the cap is checked against the oriented dims.
    cap <- .pe_orient(store, n_rows, n_cols)
    .pe_check_dgc_dims(cap[[1L]], cap[[2L]], max_rows, max_cols)

    # setDT converts in place; as.data.table() would copy every column
    df <- dplyr::collect(atab)
    data.table::setDT(df)
    source_id <- row_id <- col_id <- value <- NULL  # NSE

    # Apply @post_ops R-side; mutates df$value in place. Post-op union
    # payload (e.g. a `multiply` op's per-substore factor vectors) is keyed
    # by uid + on-disk id, so .pe_apply_post_op_multiply_df resolves it across
    # substores.
    df <- .pe_apply_post_ops_df(df, store@post_ops)

    # Both axes resolve per substore, from its own (source_id, on-disk id).
    # j: orig_row_id within the substore's @cell_idx (or 1..n_cells) ->
    # union-global position via offsets. i: on-disk col_id -> gene position
    # through the substore's own @gene_idx. Substores share feat_ids (names,
    # in order) but not on-disk col_id layout: samples with different panels
    # are each narrowed to the shared genes, so one gene sits at a different
    # col_id in each.
    j_pos <- rep(NA_integer_, nrow(df))
    i_pos <- rep(NA_integer_, nrow(df))
    offset <- 0L
    for (s in store@stores) {
        ci <- if (length(s@cell_idx) > 0L) s@cell_idx
              else seq_len(as.integer(s@n_cells))
        gi <- if (length(s@gene_idx) > 0L) s@gene_idx
              else seq_len(as.integer(s@n_genes))
        n_keep <- length(ci)
        in_sub <- which(df$source_id == s@uid)
        if (length(in_sub) > 0L) {
            j_pos[in_sub] <- offset + match(df$row_id[in_sub], ci)
            i_pos[in_sub] <- match(df$col_id[in_sub], gi)
        }
        offset <- offset + n_keep
    }
    x_col <- df$value
    rm(df)

    .pe_build_csc(store, i_pos, j_pos, x_col, n_rows, n_cols)
}

# Build the source_id-aware composite filter expression for a union read.
#
# Returns an unevaluated R call suitable for `dplyr::filter(atab, !!expr)`,
# or NULL if no substore has a `@cell_idx`/`@gene_idx` subset (no filter
# needed, all rows pass).
#
# Shape:
#   (source_id == uid_a & row_id %in% ci_a & col_id %in% gi_a) |
#   (source_id == uid_b & row_id %in% ci_b)                    |
#   ...                                                        |
#   (source_id %in% <no_subset_uids>)
#
# A substore without any subset contributes its uid to the trailing
# `source_id %in% <...>` OR'd clause, so all rows from that substore pass.
#
# Efficiency: arrow's expression engine compiles `%in%` to `is_in()` (hash
# set, O(1) per row) and applies parquet stats pushdown on `row_id` /
# `col_id` row-group min/max, so the engine skips entire row groups that
# can't contain a match. Cost scales with `length(@cell_idx) +
# length(@gene_idx)` per substore (inline IN list size). The natural
# ceiling is the cell/feature ID universe; for parquetExprStore the
# slot-resident char-vector limit (~10^8 cells) keeps IN lists tractable.
.union_substore_filter_expr <- function(stores) {
    needs_filter <- vapply(stores, function(s) {
        length(s@cell_idx) > 0L || length(s@gene_idx) > 0L
    }, logical(1L))
    if (!any(needs_filter)) return(NULL)

    no_subset_uids <- vapply(stores[!needs_filter],
        function(s) s@uid, character(1L))

    clauses <- list()
    for (i in which(needs_filter)) {
        s <- stores[[i]]
        parts <- c(
            list(bquote(source_id == .(s@uid))),
            .pe_axis_pred_exprs(.pe_axis_pred(s@cell_idx), "row_id"),
            .pe_axis_pred_exprs(.pe_axis_pred(s@gene_idx), "col_id")
        )
        clause <- Reduce(function(a, b) bquote(.(a) & .(b)), parts)
        clauses[[length(clauses) + 1L]] <- clause
    }
    if (length(no_subset_uids) > 0L) {
        clauses[[length(clauses) + 1L]] <- bquote(source_id %in% .(no_subset_uids))
    }
    Reduce(function(a, b) bquote(.(a) | .(b)), clauses)
}

# storeWrite ####

# * pestore ####

# Direct parquet -> parquet path. Reads the input's lazy triplet stream
# (with `[`-subset filters already applied), remaps row_id / col_id from
# original-substore positions to local positions in the input's narrowed
# universe via a small in-mem arrow lookup, then streams to the output's
# `source_id=<new_uid>/` hive partition. No matrix materialization.

#' @rdname storeWrite
#' @export
setMethod(
    "storeWrite",
    signature("parquetExprStore", "parquetExprStore"),
    function(store, data, ...) {
        .pestore_write_from_parquet_input(store, data)
    }
)

# * upestore ####

#' @rdname storeWrite
#' @export
setMethod(
    "storeWrite",
    signature("parquetExprStore", "unionParquetExprStore"),
    function(store, data, ...) {
        .pestore_write_from_parquet_input(store, data)
    }
)

# Shared body for both signatures above. `data` is the input store; `store`
# is the fresh target parquetExprStore (path + uid).
.pestore_write_from_parquet_input <- function(store, data) {
    # Writing bakes the queued chain into on-disk values and hands back a
    # store with empty chains. An orientation flip is not part of that chain
    # and would not be baked, so a transposed input would write bytes in the
    # storage orientation while the caller believes it asked for the flipped
    # one -- silently, since the written store reports whatever its own flag
    # says. Refuse instead. Physically reorienting the file is a repartition,
    # a different and materializing operation that this is not.
    if (isTRUE(data@transposed)) {
        stop("[storeWrite] the input store is transposed. t() is a view-time ",
             "flip and is not baked by a write; call t() again to restore ",
             "the storage orientation before writing.", call. = FALSE)
    }
    if (file.exists(store@path) && !dir.exists(store@path)) {
        stop("[storeWrite] output path exists as a file: ", store@path,
            "\n  pre-allocated store path must be a directory or absent.",
            call. = FALSE)
    }

    # Dispatch on `@post_ops`:
    #   * empty: existing fast arrow-lazy remap. Cell/gene narrowing is
    #     handled via left-join in `.pestore_remap_query`, no R-side pass.
    #   * non-empty: chunk-stream bake via the mat-shape @post_ops
    #     executor.  Each chunk becomes a sparseMatrix, @post_ops
    #     applies in place via positional scalef indexing (no arrow
    #     left-join), triplets are extracted and written to a shard.
    #     Row ids get remapped to the narrowed output cell axis.
    if (length(data@post_ops) > 0L) {
        .pestore_write_baked(store, data)
    } else {
        .pestore_write_windowed(store, data)
    }

    # Slots copied from input -- already correctly narrowed by any
    # `[`-subset. `cell_idx`/`gene_idx` stay empty on the fresh output
    # (no subset queued).  `@post_ops` is also empty on the fresh output
    # since values are baked in.
    store@cell_ids <- data@cell_ids
    store@feat_ids <- data@feat_ids
    store@n_cells  <- as.numeric(data@n_cells)
    store@n_genes  <- as.numeric(data@n_genes)
    .pestore_finalize_stats(store)
}


# Chunk-stream bake: iterate substores + chunks, read raw triplets, build
# a sparseMatrix band, apply `@post_ops` in place via the mat-shape
# executor (positional scalef — no arrow left-join), extract normalized
# triplets, remap row_id to the narrowed output cell axis, write a shard.
#
# Complexity: O(nnz) per chunk for build + apply + extract; global sort
# of shards is implicit because chunks are visited in cell order and each
# shard is sorted by (row_id, col_id) at write time.
.pestore_write_baked <- function(store, data) {
    n_out      <- as.integer(data@n_cells)
    P_out      <- as.integer(data@n_genes)
    chunk_size <- as.integer(.exprbase_chunk_size(data))
    hvg_idx    <- seq_len(P_out)   # identity on the narrowed feat axis
    post_ops   <- data@post_ops

    # Build sub_infos, one entry per substore.
    parent_ops <- if (inherits(data, "unionParquetExprStore")) data@ops
                  else list()
    # Both phase chains are transplanted in one step, so each substore is
    # self-sufficient for reading: `[` then slices @post_ops per chunk and
    # `storeRead` applies them.
    sub_infos <- lapply(.exprbase_substores(data), function(se) {
        sub <- .exprbase_inject_parent_ops(se$store, parent_ops, post_ops)
        # scalef_vecs is vestigial here for the same reason as on the PCA
        # paths: `[` slices @post_ops per chunk and `storeRead` applies them,
        # so no caller reads a pre-extracted per-cell vector. Kept empty so
        # `info` is one shape across readers.
        list(sub         = sub,
             offset      = as.integer(se$cell_offset),
             n_sub       = as.integer(sub@n_cells),
             hvg_orig    = .pe_orig_col(hvg_idx, sub),
             scalef_vecs = list())
    })

    partition_dir <- .idpath(store@path, store@uid)
    if (!dir.exists(partition_dir)) {
        dir.create(partition_dir, recursive = TRUE, showWarnings = FALSE)
    }

    # Windows from the shared seam (`.pe_windows`). `inject_ops = FALSE`
    # because `sub_infos` above already transplanted both chains; the
    # descriptor is used for the walk, the offset and the substore ordinal,
    # and the injected substore is read off `sub_infos[[d$index]]`.
    #
    # The global sort is implicit and depends on the walk order: `.pe_windows`
    # yields substores in axis order and cell ranges ascending within each, so
    # shards are visited in cell order and each is sorted at write time. A
    # window order that did not respect the cell axis would silently break the
    # output store's cell-major layout.
    part_idx <- 0L
    for (d in .pe_windows(data, chunk_size, inject_ops = FALSE)) {
        info <- sub_infos[[d$index]]
        M    <- .pe_read_chunk_sub(info, d$cs, d$ce, post_ops, P_out)
        if (!is.null(M) && length(M@x) > 0L) {
            # M is P_out × chunk_n (genes × cells, normalized), so the
            # CSC structure gives gene per nonzero via @i and cell per
            # nonzero by expanding the column pointers.
            col_pos    <- M@i + 1L                # gene pos, 1-based
            cell_local <- rep.int(seq_len(ncol(M)), diff(M@p))
            row_global <- d$offset + d$cs + cell_local - 1L
            dt <- data.table::data.table(
                row_id = as.integer(row_global),
                col_id = as.integer(col_pos),
                value  = M@x
            )
            data.table::setorder(dt, row_id, col_id)
            .write_parquet_file(dt,
                file.path(partition_dir,
                    sprintf("part-%d.parquet", part_idx)))
            part_idx <- part_idx + 1L
        }
    }
    invisible(NULL)
}

# Lazy-chain write: one cell window at a time, each sorted and written as its
# own file, in cell order, so the output is cell-major (the layout AGENTS.md
# states and the Gram kernel checks) with memory bounded by the window.
#
# The sort cannot be left to one arrange() over the whole query: write_dataset()
# writes batches as its threads finish them and drops the order (a 169,420-cell
# store came back in 170,944 runs of cells, a different layout every run), and
# collecting the sorted query whole holds the entire output at once (17.9 GB
# peak for a 300M-value store). See adr/0018.
.pestore_write_windowed <- function(store, data) {
    partition_dir <- .idpath(store@path, store@uid)
    if (!dir.exists(partition_dir)) {
        dir.create(partition_dir, recursive = TRUE, showWarnings = FALSE)
    }
    row_id <- NULL  # NSE
    part_idx <- 0L
    for (d in .pe_windows(data, .pe_write_chunk_size(data))) {
        # window-local row ids start at 1; shift them to the output axis
        off <- d$offset + d$cs - 1L
        tb <- .pestore_remap_query(.pe_window_store(d)) |>
            dplyr::mutate(row_id = row_id + off) |>
            dplyr::compute()
        if (tb$num_rows > 0L) {
            .write_parquet_file(tb,
                file.path(partition_dir, sprintf("part-%d.parquet", part_idx)),
                chunk_size = 1048576L)
            part_idx <- part_idx + 1L
        }
        # the Arrow table is freed only when R collects it, and R does not see
        # Arrow's allocation; without this the previous window can still be
        # resident when the next one sorts, doubling the peak
        rm(tb)
        invisible(gc(verbose = FALSE))
    }
    # a view with no stored values still has to read back as a store
    if (part_idx == 0L) {
        .write_parquet_file(
            arrow::arrow_table(row_id = integer(), col_id = integer(),
                value = double()),
            file.path(partition_dir, "part-0.parquet"))
    }
    invisible(NULL)
}

# Window for the lazy-chain write. The sort holds a collected Arrow table plus
# its sorted copy; measured at 60-100 bytes per stored value of process peak
# (17.6M values: +1.05 GB; 300M values at 4 windows: +7.5 GB, the upper end
# because Arrow's allocator keeps freed pages), hence 96.
.pe_write_chunk_size <- function(pe) {
    .pe_window_cells(pe, bytes_per_nz = 96, k = 0L)
}

# Build the lazy remapped triplet query for a (possibly subset) input.
# Returns an arrow_dplyr_query whose schema is (row_id, col_id, value),
# row_id / col_id renumbered to local positions in the input's narrowed
# `@cell_ids` / `@feat_ids` universe, sorted by (row_id, col_id).
.pestore_remap_query <- function(pe) {
    is_union <- inherits(pe, "unionParquetExprStore")

    # ---- row_id (cell) remap table ----
    # Use data.table for LUT construction: data.table::rbindlist over the
    # per-substore frames is materially faster than do.call(rbind, ...) when
    # the union has many substores. Same constructor style as the
    # (parquetExprStore, memoryMatrix) write path above.
    if (is_union) {
        n_per <- vapply(pe@stores, function(s) as.integer(s@n_cells),
            integer(1L))
        offsets <- c(0L, cumsum(n_per)[-length(n_per)])
        cell_remap_dt <- data.table::rbindlist(lapply(seq_along(pe@stores),
            function(k) {
                s <- pe@stores[[k]]
                local_orig <- if (length(s@cell_idx) > 0L) {
                    s@cell_idx
                } else {
                    seq_len(s@n_cells)
                }
                data.table::data.table(
                    source_id   = s@uid,
                    row_id_orig = as.integer(local_orig),
                    row_id_new  = as.integer(seq_along(local_orig) +
                        offsets[k])
                )
            }))
    } else {
        local_orig <- if (length(pe@cell_idx) > 0L) {
            pe@cell_idx
        } else {
            seq_len(pe@n_cells)
        }
        cell_remap_dt <- data.table::data.table(
            row_id_orig = as.integer(local_orig),
            row_id_new  = as.integer(seq_along(local_orig))
        )
    }
    cell_remap <- arrow::as_arrow_table(cell_remap_dt)

    # ---- col_id (gene) remap table ----
    # Per substore on a union: they share feat_ids (names, in order) but not
    # on-disk col_id layout, so the same gene can sit at a different col_id
    # in each.
    subs <- if (is_union) pe@stores else list(pe)
    do_gene_remap <- any(vapply(subs, function(s) length(s@gene_idx) > 0L,
        logical(1L)))
    gene_remap_dt <- if (!do_gene_remap) {
        NULL
    } else if (is_union) {
        data.table::rbindlist(lapply(pe@stores, function(s) {
            gi <- if (length(s@gene_idx) > 0L) s@gene_idx
                  else seq_len(s@n_genes)
            data.table::data.table(
                source_id   = s@uid,
                col_id_orig = as.integer(gi),
                col_id_new  = seq_along(gi)
            )
        }))
    } else {
        data.table::data.table(
            col_id_orig = as.integer(pe@gene_idx),
            col_id_new  = seq_along(pe@gene_idx)
        )
    }

    # ---- join + remap ----
    # `by` must be fully named -- arrow's dplyr join handler trips on the
    # mixed-named form `c("source_id", "row_id" = "row_id_orig")` because
    # the unnamed element parses with an empty name on the right side.
    q <- storeRead(pe)
    if (is_union) {
        q <- dplyr::left_join(q, cell_remap,
            by = c("source_id" = "source_id",
                   "row_id" = "row_id_orig"))
    } else {
        q <- dplyr::left_join(q, cell_remap,
            by = c("row_id" = "row_id_orig"))
    }
    q <- dplyr::mutate(q, row_id = row_id_new)
    q <- dplyr::select(q, -row_id_new)
    if (do_gene_remap) {
        gene_by <- if (is_union) {
            c("source_id" = "source_id", "col_id" = "col_id_orig")
        } else {
            c("col_id" = "col_id_orig")
        }
        q <- dplyr::left_join(q, arrow::as_arrow_table(gene_remap_dt),
            by = gene_by)
        q <- dplyr::mutate(q, col_id = col_id_new)
        q <- dplyr::select(q, -col_id_new)
    }
    q <- dplyr::select(q, -dplyr::any_of("source_id"))
    q <- dplyr::arrange(q, row_id, col_id)
    dplyr::select(q, row_id, col_id, value)
}

# from a dgCMatrix / Matrix / matrix.  Convenience path: useful for tests
# and small datasets that already live in memory.  The streaming Input
# classes (e.g. `mtxInput()`, `tenxH5Input()`) plus
# `storeWrite(parquetExprStore, exprInput)` are the production entry
# point for raw inputs — that path never materializes a dgCMatrix.

# * memoryMatrix ####

#' @rdname storeWrite
#' @export
setMethod(
    "storeWrite",
    signature("parquetExprStore", "memoryMatrix"),
    function(store, data, ...) {
        # Coerce to dgCMatrix for uniform .summary access.
        if (!inherits(data, "dgCMatrix")) {
            data <- methods::as(data, "CsparseMatrix")
        }
        sm <- Matrix::summary(data)
        # In Giotto convention, expression matrices are gene x cell
        # (rows = genes, cols = cells), whereas the store's triplet schema is
        # cell-major: row_id = cell index, col_id = gene index (row_id is the
        # sort key, so cell-major is what makes row-group pruning work). Hence
        # the flip: row_id <- sm$j, col_id <- sm$i.
        dt <- data.table::data.table(
            row_id = as.integer(sm$j),
            col_id = as.integer(sm$i),
            value  = as.double(sm$x)
        )
        data.table::setorder(dt, row_id, col_id)

        # source_id=<uid>/ hive partition layout — shared with parquetStore
        # via .write_parquet (calls arrow::write_dataset, produces
        # part-N.parquet naming). A union store can hardlink substore
        # partition dirs without renaming or rewriting files.
        if (file.exists(store@path) && !dir.exists(store@path)) {
            unlink(store@path)
        }
        .write_parquet(store, dt)

        store@n_cells <- as.numeric(ncol(data))
        store@n_genes <- as.numeric(nrow(data))
        if (length(store@cell_ids) == 0L && !is.null(colnames(data)))
            store@cell_ids <- as.character(colnames(data))
        if (length(store@feat_ids) == 0L && !is.null(rownames(data)))
            store@feat_ids <- as.character(rownames(data))
        .pestore_finalize_stats(store)
    }
)



# dim / nrow / ncol ####
# Bioconductor convention: expression matrices are gene x cell, so
# nrow = genes and ncol = cells -- unless `@transposed`, which presents the
# same bytes cell x gene. These are logical-position sites, so they consult
# the flag; nothing in the op chain does.

#' @export
setMethod("dim", "parquetExprStore",
    function(x) as.numeric(unlist(.pe_orient(x, x@n_genes, x@n_cells)))
)

#' @export
setMethod("nrow", "parquetExprStore", function(x) dim(x)[[1L]])

#' @export
setMethod("ncol", "parquetExprStore", function(x) dim(x)[[2L]])

#' @export
setMethod("dim", "unionParquetExprStore",
    function(x) as.numeric(unlist(.pe_orient(x, x@n_genes, x@n_cells)))
)

#' @export
setMethod("nrow", "unionParquetExprStore", function(x) dim(x)[[1L]])

#' @export
setMethod("ncol", "unionParquetExprStore", function(x) dim(x)[[2L]])

# dimnames / rownames / colnames ####
# `rownames()` and `colnames()` in base R consult `dimnames()` first; defining
# `dimnames` here makes them work uniformly without separate methods.

#' @export
setMethod("dimnames", "unionParquetExprStore",
    function(x) .pe_orient(x, x@feat_ids, x@cell_ids)
)

#' @export
setMethod("dimnames", "parquetExprStore",
    function(x) .pe_orient(x, x@feat_ids, x@cell_ids)
)

# `rownames<-` and `colnames<-` fall back to `dimnames<-`. Define the
# setter so downstream Giotto code that does `rownames(x) <- ...` after
# normalize works transparently with our class. On parquetExprBase so the
# union a multi's joint expression reads through gets it too: a union maps
# positions, and its `@feat_ids` / `@cell_ids` are labels as on one store.
#' @export
setMethod("dimnames<-",
    signature(x = "parquetExprBase", value = "list"),
    function(x, value) {
        # Length is checked here because nothing downstream does. `@feat_ids`
        # is the VIEW's names and must stay parallel to `@gene_idx`; a
        # mismatched assignment is not caught until a materializing read
        # fails inside Matrix with a message that points nowhere near the
        # rename. Dims of 0 are an unpopulated store, where assignment is how
        # the axis gets named.
        .check <- function(v, n, axis) {
            if (n > 0L && length(v) != n) {
                stop("[", class(x)[[1L]], "] ", axis, " names length (",
                     length(v), ") != ", axis, " count (", n,
                     "). Names apply to the current view, which a subset ",
                     "may have narrowed.", call. = FALSE)
            }
        }
        if (length(value) >= 1L && !is.null(value[[1L]])) {
            .check(value[[1L]], as.integer(x@n_genes), "feature")
            x@feat_ids <- as.character(value[[1L]])
        }
        if (length(value) >= 2L && !is.null(value[[2L]])) {
            .check(value[[2L]], as.integer(x@n_cells), "cell")
            x@cell_ids <- as.character(value[[2L]])
        }
        # A union's reads resolve each substore's ids against its own, so
        # the names go down to the substores, as remapIDs() sends them:
        # every substore carries the shared feat_ids and its share of the
        # cell_ids.
        if (inherits(x, "unionParquetExprStore")) {
            offset <- 0L
            x@stores <- lapply(x@stores, function(s) {
                n <- as.integer(s@n_cells)
                s@feat_ids <- x@feat_ids
                s@cell_ids <- x@cell_ids[offset + seq_len(n)]
                offset <<- offset + n
                s
            })
        }
        x
    }
)

# show methods live in methods-show.R alongside the other store types.


# [ subset ####

# `pe[i, j]` returns a new parquetExprStore narrowed to the kept rows
# (genes) / columns (cells). The Parquet file on disk is unchanged;
# the @cell_idx / @gene_idx slots record the original-parquet positions
# of the kept entries so storeRead can filter via Arrow.
#
# Bioconductor convention: rows = genes, cols = cells.
# Supported index types: integer, logical, character, missing.

.resolve_subset_idx <- function(idx, all_ids, axis_name) {
    if (is.logical(idx)) {
        if (length(idx) != length(all_ids)) {
            stop("[parquetExprStore subset] logical ", axis_name,
                 " index length (", length(idx), ") != n (", length(all_ids),
                 ").", call. = FALSE)
        }
        return(which(idx))
    }
    if (is.character(idx)) {
        m <- match(idx, all_ids)
        if (anyNA(m)) {
            bad <- idx[is.na(m)]
            stop("[parquetExprStore subset] character ", axis_name,
                 " index has unknown IDs: ",
                 toString(head(bad, 5L)),
                 if (length(bad) > 5L) ", ..." else "",
                 call. = FALSE)
        }
        return(m)
    }
    if (is.numeric(idx)) {
        return(as.integer(idx))
    }
    stop("[parquetExprStore subset] unsupported ", axis_name, " index type: ",
         class(idx)[1L], call. = FALSE)
}

# Helpers used by streaming methods after storeRead(pe) returns rows
# whose row_id / col_id are still in the ORIGINAL parquet coordinate
# system. After collect(), call these to map to subset positions
# (1..n_cells / 1..n_genes of the current view).

#' @keywords internal
#' @noRd
.pe_remap_row <- function(orig_row_ids, pe) {
    if (length(pe@cell_idx) == 0L) return(as.integer(orig_row_ids))
    as.integer(match(orig_row_ids, pe@cell_idx))
}

#' @keywords internal
#' @noRd
.pe_remap_col <- function(orig_col_ids, pe) {
    if (length(pe@gene_idx) == 0L) return(as.integer(orig_col_ids))
    as.integer(match(orig_col_ids, pe@gene_idx))
}

# Translate a vector of subset positions to the original parquet col_ids --
# used when a method needs the on-disk gene indices rather than view positions.

#' @keywords internal
#' @noRd
.pe_orig_col <- function(subset_pos, pe) {
    if (length(pe@gene_idx) == 0L) return(as.integer(subset_pos))
    as.integer(pe@gene_idx[subset_pos])
}

# Narrow by STORAGE axis. `gene` / `cell` are index vectors or NULL for
# "leave this axis alone" -- an explicit sentinel rather than `missing()`,
# so the orientation swap above can hand either side through without
# reconstructing missingness.
#' @keywords internal
#' @noRd
.pe_subset_axes <- function(x, gene = NULL, cell = NULL) {
    if (!is.null(gene)) {
        i_int <- .resolve_subset_idx(gene, x@feat_ids, "gene axis")
        new_gene_idx <- if (length(x@gene_idx) == 0L) {
            as.integer(i_int)
        } else {
            x@gene_idx[i_int]
        }
        x@feat_ids <- x@feat_ids[i_int]
        x@gene_idx <- as.integer(new_gene_idx)
        x@n_genes  <- as.numeric(length(x@feat_ids))
    }
    if (!is.null(cell)) {
        j_int <- .resolve_subset_idx(cell, x@cell_ids, "cell axis")
        new_cell_idx <- if (length(x@cell_idx) == 0L) {
            as.integer(j_int)
        } else {
            x@cell_idx[j_int]
        }
        x@cell_ids <- x@cell_ids[j_int]
        x@cell_idx <- as.integer(new_cell_idx)
        x@n_cells  <- as.numeric(length(x@cell_ids))
    }
    x
}

#' @export
setMethod("[",
    signature(x = "parquetExprStore", i = "ANY", j = "ANY", drop = "ANY"),
    function(x, i, j, ..., drop = TRUE) {
        # `[` indexes the LOGICAL matrix, so when transposed the caller's
        # first index selects cells and the second genes. Resolve that here,
        # once, and hand storage axes to the helper.
        first  <- if (missing(i)) NULL else i
        second <- if (missing(j)) NULL else j
        sides  <- .pe_orient(x, first, second)
        .pe_subset_axes(x, gene = sides[[1L]], cell = sides[[2L]])
    }
)

# i (genes) — applied uniformly to all substores (feat_ids are shared).
# j (cells) — mapped from union positions to per-substore positions via
# cumulative offsets; substores that get zero cells after the subset
# are dropped. Result is rebuilt through the constructor for invariant
# checks. Union-level @ops survive and get axis-sliced (cell axis uses
# the composite (source_id, orig_row_id) key spanning surviving
# substores; gene axis uses surviving feat_ids).

#' @export
setMethod("[",
    signature(x = "unionParquetExprStore", i = "ANY", j = "ANY", drop = "ANY"),
    function(x, i, j, ..., drop = TRUE) {
        # Same marshalling as the single-store method: `[` indexes the
        # LOGICAL matrix, so resolve the caller's two slots to storage axes
        # before the body, which is written in storage terms. Substores are
        # never transposed (the constructor refuses it), so `s[gene, ]`
        # below stays unambiguous.
        first  <- if (missing(i)) NULL else i
        second <- if (missing(j)) NULL else j
        sides  <- .pe_orient(x, first, second)
        gene   <- sides[[1L]]
        cell   <- sides[[2L]]

        if (!is.null(gene)) {
            new_stores <- lapply(x@stores, function(s) s[gene, ])
        } else {
            new_stores <- x@stores
        }
        if (!is.null(cell)) {
            j_int <- .resolve_subset_idx(cell, x@cell_ids, "cell axis")
            offsets <- c(0L, cumsum(vapply(new_stores,
                function(s) s@n_cells, numeric(1L))))
            kept <- list()
            for (k in seq_along(new_stores)) {
                lo <- as.integer(offsets[k]) + 1L
                hi <- as.integer(offsets[k + 1L])
                in_range <- j_int >= lo & j_int <= hi
                if (any(in_range)) {
                    local_j <- j_int[in_range] - as.integer(offsets[k])
                    kept[[length(kept) + 1L]] <- new_stores[[k]][, local_j]
                }
            }
            if (length(kept) == 0L) {
                stop("[unionParquetExprStore] cell subset selected no ",
                     "cells from any substore", call. = FALSE)
            }
            new_stores <- kept
        }
        new_union <- unionParquetExprStore(new_stores)

        # The union carries the chains; substores stay ops-clean by
        # constraint. Nothing to slice: op payloads are keyed by on-disk id,
        # which a narrowing view cannot move.
        new_union@ops      <- x@ops
        new_union@post_ops <- x@post_ops
        # The constructor builds in storage orientation (it refuses
        # transposed substores), so carry the union's own view flag across.
        new_union@transposed <- x@transposed
        new_union
    }
)

# cbind ####

# cbind2: pairwise combination producing a unionParquetExprStore. Higher
# arity (cbind(a, b, c, d)) lands here pairwise via base R's cbind/Matrix
# dispatch — left-fold builds a chain unionParquetExprStore(list(a, b)),
# then unionParquetExprStore(c(<existing union>@stores, list(c))).

#' @rdname unionParquetExprStore
#' @export
setMethod("cbind2",
    signature("parquetExprStore", "parquetExprStore"),
    function(x, y, ...) unionParquetExprStore(list(x, y))
)

#' @rdname unionParquetExprStore
#' @export
setMethod("cbind2",
    signature("unionParquetExprStore", "parquetExprStore"),
    function(x, y, ...) unionParquetExprStore(c(x@stores, list(y)))
)

#' @rdname unionParquetExprStore
#' @export
setMethod("cbind2",
    signature("parquetExprStore", "unionParquetExprStore"),
    function(x, y, ...) unionParquetExprStore(c(list(x), y@stores))
)

#' @rdname unionParquetExprStore
#' @export
setMethod("cbind2",
    signature("unionParquetExprStore", "unionParquetExprStore"),
    function(x, y, ...) unionParquetExprStore(c(x@stores, y@stores))
)


# Coercion ####

# `storeRead(output = "dgcmatrix")` already materializes an expression store
# into a sparse matrix, but nothing connected that capability to the coercion
# generic, so callers spelled for an in-memory carrier could not reach it.
# GiottoClass's `spatValues()` is the one that matters in practice: it does
#
#   e[][feats, , drop = FALSE] |> t_flex() |> as("dgCMatrix") |> ...
#
# and with no method here the failure was swallowed by that function's error
# handler and reported as "features ... not found", which points at the data
# rather than at the coercion. Registering against `parquetExprBase` covers
# the single and union stores together, since both answer `"dgcmatrix"`.
#
# This materializes, so it is the caller's job to narrow first --
# `store[feats, ]` -- rather than coerce a whole atlas. The coercion is an
# explicit request for the values in memory, so it does not apply the
# `giottodisk.dgc_max_rows` / `_cols` guard of `storeRead(output =
# "dgcmatrix")`, which stops accidental reads: code written for in-memory
# matrices (the GiottoConnect tools, Giotto's in-memory methods) calls
# `as(x[feats, , drop = FALSE], "dgCMatrix")` on either kind of input. Note that the
# `t_flex()` step above still has no route for a store, so `spatValues()` is
# not unblocked by this alone; that needs a lazy orientation flip.

#' @name parquetExprStore-coerce
#' @title Coerce an expression store to a sparse matrix
#' @description Reads the store into memory through `storeRead(output =
#' "dgcmatrix")`, without its size guard (`giottodisk.dgc_max_rows` /
#' `giottodisk.dgc_max_cols`): coercing is an explicit request for the values
#' in memory. Narrow the store first (`store[feats, ]`) rather than coercing a
#' whole dataset.
#' @returns `dgCMatrix`
NULL

setAs("parquetExprBase", "dgCMatrix", function(from) {
    storeRead(from, output = "dgcmatrix", max_rows = Inf, max_cols = Inf)
})


# Compare ####

#' @name parquetExprStore-compare
#' @title Compare an expression store against a threshold
#' @description
#' `>`, `>=`, `<`, `<=`, `==` and `!=` against a numeric scalar, or against
#' one threshold per row, return the
#' store with a lazy indicator queued on its op chain: stored entries that
#' pass keep value 1, entries that fail are dropped. Nothing is read until
#' the result is, so `rowSums(x >= 1)` counts per feature in one streaming
#' pass, and the comparison sees the values the chain produces -- after
#' normalization, if normalization is queued.
#'
#' The result is sparse only when an unstored zero fails the comparison, so a
#' comparison that is `TRUE` at 0 (`x >= 0`, `x < 1`, `x == 0`, ...) is an
#' error rather than a silent densification. Materialize a bounded slice with
#' `storeRead(x[i, j], output = "dgcmatrix")` for those.
#'
#' Passing entries read back as the double `1`, not `TRUE`, because a stored
#' value is a double on every read path. Sums and counts are unaffected.
#' @param e1,e2 a `parquetExprBase`-inheriting store and either a numeric
#'   scalar or one threshold per row (as base R's `m >= v`), in either order
#' @returns the store, with a `compare` record appended to its op chain
#' @examples
#' \dontrun{
#' rowSums(x >= 1)   # cells expressing each feature
#' colSums(x > 0)    # features detected per cell
#' }
NULL

#' @rdname parquetExprStore-compare
#' @export
setMethod("Compare", signature("parquetExprBase", "numeric"),
    function(e1, e2) .pe_compare(e1, .Generic, e2)
)

#' @rdname parquetExprStore-compare
#' @export
setMethod("Compare", signature("numeric", "parquetExprBase"),
    function(e1, e2) .pe_compare(e2, .pe_flip_compare(.Generic), e1)
)

#' @rdname parquetExprStore-compare
#' @export
setMethod("Compare", signature("parquetExprBase", "parquetExprBase"),
    function(e1, e2) {
        stop("[Compare] comparing two expression stores is not supported; ",
             "compare a store against a numeric scalar.", call. = FALSE)
    }
)

# `1 <= x` is `x >= 1`: keep the store on the left so the record has one shape.
.pe_flip_compare <- function(op) {
    switch(op,
        ">"  = "<",  ">=" = "<=",
        "<"  = ">",  "<=" = ">=",
        op) # == and != are symmetric
}

.pe_compare <- function(x, op, e2) {
    n_row <- nrow(x)
    if (!length(e2) %in% c(1L, n_row) || anyNA(e2)) {
        stop("[Compare] an expression store compares against a single ",
             "non-NA number, or one non-NA number per row (", n_row, ").",
             call. = FALSE)
    }
    e2 <- as.numeric(e2)
    op <- as.character(op) # `.Generic` carries a package attribute
    # The whole design rests on this: an unstored entry is 0, so if 0 passes,
    # every unstored entry would have to become a stored 1.
    dense <- do.call(op, list(0, e2))
    if (any(dense)) {
        bad <- e2[which(dense)[1L]]
        stop("[Compare] `x ", op, " ", bad, "` is TRUE for every unstored ",
             "zero, so the result would be dense. Use a comparison that 0 ",
             "fails, or materialize a bounded slice with ",
             "storeRead(x[i, j], output = \"dgcmatrix\") first.",
             call. = FALSE)
    }
    # One per row: base R's `m >= v` with length(v) == nrow(m), which is the
    # feature axis unless the store is transposed. The thresholds become a
    # payload keyed by on-disk id, so `[` after the comparison cannot shift
    # them. A single number is the scalar form, whatever the row count.
    axis <- "all"
    if (length(e2) > 1L) {
        axis <- if (isTRUE(x@transposed)) "cell" else "feat"
        e2 <- .pe_axis_factor_payload(x, e2, axis, fill = NA_real_)
    }
    # Lowerable on either carrier, so it goes wherever the chain currently
    # ends -- after a post op it has to run R-side too (monotonic rule).
    .pe_push_op_last(x, list(type = "compare", op = op, axis = axis, e2 = e2))
}


# Orientation ####

#' @rdname parquetExprStore-coerce
#' @section Transpose:
#' `t()` flips `@transposed` and touches nothing else -- no bytes move, no
#' record joins the op chain, and the queued chain is untouched. Ops address
#' semantic axes (`axis = "cell" | "feat" | "all"`) bound to on-disk columns,
#' never logical positions, so `axis = "cell"` still resolves to `row_id`
#' either way and no payload can be invalidated by the flip. The flag is read
#' only where a logical position resolves to a semantic axis: `dim()`,
#' `dimnames()`, `[`, and the reshape in `storeRead(output = "dgcmatrix")`.
#'
#' Being an involution, it is last-write-wins view state -- a slot beside
#' `@cell_idx` / `@gene_idx`, not a step. `t(t(x))` is `x`.
#'
#' It does not reorder the file. On-disk sort is `(row_id, col_id)`, i.e.
#' cell-major, so gene-axis access remains the scan-heavy direction however
#' the matrix is presented. Changing that is a materializing repartition and
#' is deliberately a different operation.
#' @export
setMethod("t", signature("parquetExprBase"), function(x) {
    x@transposed <- !x@transposed
    x
})
