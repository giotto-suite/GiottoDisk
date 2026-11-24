#' @include class-parquetExprStore.R
NULL

# parquetExprStore op chain — one sequence, split at materialization.
#
# The chain is ONE ordered sequence. The two slots record WHERE that sequence
# materializes, not which ops happen to be lowerable:
#
# @ops       the prefix that runs BEFORE materialization. Folded into the lazy
#            arrow query at storeRead time via .pe_apply_ops and executed by
#            Acero as a single plan. Necessarily composed only of ops that
#            lower to arrow -- but that is a CONSEQUENCE of the position, not
#            the definition of the slot.
#
# @post_ops  everything from the first step that cannot run in Acero onward.
#            Applied R-side to the collected data.table via
#            .pe_apply_post_ops_df, for every output mode and for streaming
#            consumers alike -- they all reach it through storeRead.
#
# So a perfectly lowerable op can legitimately sit on @post_ops: if it comes
# after a step that forced materialization, it has nowhere else to go. Reading
# @post_ops as "the ops that cannot be lowered" is the mistake -- it is "the
# suffix that runs after we left Acero."
#
# Each op is a pure-data record `list(type = <character>, ...params)`.
# No closures, no phase field on the record — the phase is determined by
# which slot the op lives in.
#
# Monotonic phase rule: once @post_ops has an entry, a later op cannot go on
# @ops -- it would execute before the post op rather than after it, since the
# fold applies all of @ops, collects, then all of @post_ops. Enforced by
# .pe_push_op. Materializing resets the split (storeWrite bakes the chain into
# on-disk values; the new store starts with both slots empty).
#
# A consumer that wants a lowerable op run R-side edits the chain rather than
# routing around it: .pe_demote_ops moves the op and everything after it to
# @post_ops (same monotonic rule, expressed as a rewrite).
#
# The roles in this file (producer / record / payload / carrier / executor /
# fold / chain editor / consumer) and the invariants connecting them are
# recorded in adr/0004-op-machinery-roles.md. The two that bite most often:
# executors are keyed by (record type, carrier) and NOT by phase, and a
# consumer must never infer what an op is capable of from which slot it is in.
#
# Why the slot means position rather than capability: adr/0005 (which
# supersedes adr/0002, the original phase split and its measurements). Why payloads
# are keyed by on-disk id: adr/0003. Why an op whose meaning depends on the
# current window must freeze that statistic when it is pushed, rather than
# consulting the window at read time: adr/0006.
#
# Op types currently supported:
#
#   multiply          (phase: either)
#     Multiply `value` by a per-axis factor. Sparsity-preserving, so it
#     lowers to Acero and applies over a collected triplet frame alike.
#     Params:
#       axis     "cell" | "feat" | "all"
#       factors  scalar (axis "all"), or a named list mapping a substore uid
#                to a numeric vector INDEXED BY ON-DISK ID. Invariant under
#                `[` -- on-disk ids do not move when a view narrows.
#
#   add               (phase: post only; bounded reads only)
#     Add a per-axis offset (centring). Params mirror `multiply`, with
#     `terms` in place of `factors`. Emitted by zscoreScaleParam with
#     `center = TRUE`, always onto @post_ops: Acero cannot synthesize the
#     implicit zeros, so `.pe_apply_op` refuses it.
#
#     The R-side executor densifies the frame into triplet form over the
#     slice being read (`.op_add_df`), so the zero block is explicit before
#     f(0) != 0 can matter. It runs only for a read that hands the fold that
#     slice -- `storeRead(output = "dgcmatrix")`, already bounded by
#     `.pe_check_dgc_dims()`. Every other consumer reaches the fold without
#     one and is refused: the sufficient-statistic verbs (`.pe_accum_raw`
#     and its callers -- QC stats, grouped feature stats, HVF, marker
#     moments) are correct only because an absent entry means 0, and a
#     windowed pass over a centred chain would densify the whole store. A
#     statistic over a centred chain that the producers need is derived from
#     the chain before the `add` instead (`.pe_axis_moments`). See adr/0027.
#
#   log               (phase: lazy or post)
#     log(value + 1) / log(base). Carries no axis-keyed state.
#     Params:
#       base     numeric. log base (default 2).
#
#   compare           (phase: lazy or post)
#     An indicator: keep the stored entries where `value <op> e2` holds and
#     set them to 1. Emitted by the `Compare` group methods, so `x >= 1` is
#     this record and `rowSums(x >= 1)` counts through the accumulator.
#     Unlike every op above it CHANGES WHICH ENTRIES ARE STORED -- it is the
#     first record that drops rows -- but it keeps the absent-means-0
#     invariant, because the producer refuses any comparison that is TRUE at 0
#     (that result would be dense). 1 rather than TRUE because `value` is a
#     double column on every carrier.
#     Params:
#       op       one of ">", ">=", "<", "<=", "==", "!=", store on the left
#       axis     "cell" | "feat" | "all". As base R's `m >= v` with
#                length(v) == nrow(m) is a per-row threshold, a vector
#                comparison is `axis = "feat"` (or "cell" when transposed).
#                Comparing against another store is a join, not this record.
#       e2       numeric scalar (axis "all"), or a payload shaped like
#                `multiply`'s `factors`: a named list mapping a substore uid
#                to thresholds INDEXED BY ON-DISK ID. An entry with no
#                threshold (NA) is dropped.
#
# Records are positional and self-contained: each does its work at the
# position it occupies, and a verb appends rather than revisiting anything it
# wrote earlier. Nothing needs to be applied in a particular order or to be
# present at all -- the chain supplies the sequencing.
#
# Extension protocol:
#   - Add a branch to .pe_apply_op (lazy) and/or .pe_apply_post_op_df
#     (triplets), depending on which engines can express it.
#   - .pe_apply_op serves BOTH lazy carriers -- Acero and a DuckDB tbl_dbi --
#     so write the branch in plain dplyr and it lowers to both. Reach for a
#     carrier test only where an engine cannot accept the other's data, as
#     .pe_payload_carrier does; a branch per engine is how the two outputs
#     drift apart.
#   - Key any payload by ON-DISK id, not by view position. That is what makes
#     it invariant under `[` -- see the subset-slice note at the bottom.
#   - Have the producing verb append the record; never edit an existing one.


# ---- @ops lazy-side executor ----------------------------------------------
#
# Carrier-agnostic: the same fold runs over an Acero query and over a DuckDB
# `tbl_dbi`, because every record here has a dplyr form and dplyr targets both.
# That is what keeps `output = "query"` and `output = "duckdb"` returning the
# same values -- the equivalence is structural, not something the tests police.
# Only `.op_multiply`'s payload has to know which engine it landed on.

# Apply a single prefix op record to the lazy query.
# Returns the augmented query.
.pe_apply_op <- function(atab, op) {
    switch(op$type,
        "log"      = .op_transform_log(atab, op),
        "expm1"    = .op_transform_expm1(atab, op),
        "multiply" = .op_multiply(atab, op),
        "compare"  = .op_compare(atab, op),
        "add"      = .op_add_refuse(op),
        stop("[.pe_apply_op] unknown arrow-side op type: ", op$type,
            call. = FALSE)
    )
}

# Fold the arrow-side chain — composes all @ops into one lazy query.
.pe_apply_ops <- function(atab, ops) {
    if (length(ops) == 0L) return(atab)
    for (op in ops) atab <- .pe_apply_op(atab, op)
    atab
}

# `log(value + 1)` rather than `log1p(value)`: DuckDB has no log1p and dbplyr
# has no translation for it, so log1p would reach the engine verbatim and fail
# at collect. log() is native to Acero, data.table and dbplyr (-> LN) alike,
# which keeps this one expression across all three carriers rather than a
# branch per engine. Cost on Acero is nil -- measured slightly faster
# single-threaded and indistinguishable at the default thread count, where the
# transform is memory-bandwidth bound. The accuracy difference is confined to
# value << 1 and is ~1e-16 absolute at value = 1e-9, orders below anything a
# library-normalized count reaches.
.op_transform_log <- function(x, op) {
    value <- NULL # NSE
    base <- op$base %||% 2
    if (data.table::is.data.table(x)) {
        return(x[, value := log(value + 1) / log(base)])
    }
    dplyr::mutate(x, value = log(value + 1) / log(!!base))
}

# The inverse of `log`: value -> base^value - 1.
#
# Sparsity-preserving, which is the only reason it can live here at all: an
# absent entry is 0 and base^0 - 1 is 0, so implicit zeros stay implicit and
# the op lowers to Acero like `multiply` rather than being refused like `add`.
#
# Written as `base^value - 1` rather than `expm1(value * log(base))` because
# the in-memory backends compute the former and the two are not bit-identical
# in general. Arrow's `^` agrees with R's elementwise, which is what makes the
# streamed and in-memory PAGE means comparable rather than merely close.
.op_transform_expm1 <- function(x, op) {
    value <- NULL # NSE
    base <- op$base %||% 2
    if (data.table::is.data.table(x)) {
        return(x[, value := base^value - 1])
    }
    dplyr::mutate(x, value = (!!base)^value - 1)
}

# Indicator of a comparison against a scalar or a per-axis threshold. One
# predicate call serves every carrier: spliced into `filter()` it lowers to
# Acero and dbplyr, and evaluated over the columns it is the data.table row
# selector. `which()` drops NA the way `filter()` does, so the two phases agree
# on a stored NA, and on an entry whose threshold is missing, as well.
#
# Returns a new table rather than mutating in place, since it drops rows --
# every caller already reassigns `df <- .pe_apply_post_ops_df(df, ...)`.
.op_compare <- function(x, op) {
    value <- w <- NULL # NSE
    axis <- op$axis %||% "all"
    if (identical(axis, "all")) {
        pred <- call(op$op, quote(value), op$e2)
        if (data.table::is.data.table(x)) {
            x <- x[which(eval(pred, x))]
            return(x[, value := 1])
        }
        return(x |>
            dplyr::filter(!!pred) |>
            dplyr::mutate(value = 1))
    }
    key <- if (identical(axis, "feat")) "col_id" else "row_id"
    pred <- call(op$op, quote(value), quote(w))
    if (data.table::is.data.table(x)) {
        w <- .pe_payload_rows(x, op$e2, key)
        x <- x[which(eval(pred, list(value = x$value, w = w)))]
        return(x[, value := 1])
    }
    by <- c("source_id" = "source_id"); by[key] <- "key_id"
    x |>
        dplyr::inner_join(.pe_payload_carrier(x, op$e2, key), by = by) |>
        dplyr::filter(!!pred) |>
        dplyr::mutate(value = 1) |>
        dplyr::select(-w)
}

# ---- multiply / add ---------------------------------------------------------
#
# Two primitives, matching the vocabulary the rest of the suite already uses
# for the same job (`BPCells::multiply_rows` / `add_rows`, and ScaledMatrix's
# `scale` / `center`). The axis lives on the record, so no axis suffix here.
#
#   list(type = "multiply", axis = "cell"|"feat"|"all", factors = <payload>)
#   list(type = "add",      axis = "cell"|"feat"|"all", terms   = <payload>)
#
# `<payload>` is either a scalar (axis "all") or a named list mapping a
# substore's uid to a numeric vector INDEXED BY ON-DISK ID -- `factors[[uid]][id]`
# is the multiplier for that row_id / col_id. Same shape as the `@stats`
# marginals, and invariant under `[` for the same reason: on-disk ids do not
# move when a view narrows, so nothing has to be sliced or re-derived.
#
# NOT named "scale": at the workflow tier that word means standardize, centring
# included (`scaleParam`, the "scaled" expression slot, `ScaledMatrix` itself),
# while at the operation tier it means multiply only. `multiply` is unambiguous
# and leaves `add` free for its counterpart.
#
# The two are NOT interchangeable in where they can run:
#
#   multiply  preserves sparsity -- an implicit zero stays zero -- so it lowers
#             to Acero, applies over a collected triplet frame, and survives
#             any output mode.
#   add       destroys it -- every implicit zero becomes the offset -- so it
#             CANNOT be expressed over triplets at all. It is honored only when
#             a bounded chunk is materialized, by wrapping rather than by
#             mutating values (see .pe_add_wrap and the ScaledMatrix note on
#             .pe_check_dgc_dims).

.op_multiply <- function(atab, op) {
    value <- w <- NULL   # NSE
    axis <- op$axis %||% "cell"
    if (identical(axis, "all")) {
        k <- as.numeric(op$factors)
        return(dplyr::mutate(atab, value = value * !!k))
    }
    key <- if (identical(axis, "feat")) "col_id" else "row_id"
    tbl_a <- .pe_payload_carrier(atab, op$factors, key)
    by <- c("source_id" = "source_id"); by[key] <- "key_id"
    atab |>
        dplyr::left_join(tbl_a, by = by) |>
        dplyr::mutate(value = value * w) |>
        dplyr::select(-w)
}

# Put the payload on the same engine as the query it joins into. Acero cannot
# read a tbl_dbi and DuckDB cannot read an arrow Table, so this is the one
# place in the chain where the carrier matters -- the join / multiply / drop
# above stays a single expression for both.
#
# The carrier is read off `x` rather than passed in. That matches
# `.op_transform_log`'s existing shape and keeps `.pe_apply_ops(x, ops)`
# callable unchanged from every site that already calls it.
#
# duckdb_register_arrow, not dbplyr::copy_inline: copy_inline writes the
# payload into the query TEXT as a literal VALUES list (one row per cell or
# per feature) and casts `w` to NUMERIC, which would move `value` off DOUBLE.
# Registration is zero-copy and leaves the types alone -- `key_id` stays int32
# against the int32 row_id/col_id from parquet, so the join needs no cast.
#
# No COALESCE on `w`: an unmatched key yields NA here, from arrow's
# `value * NA` and from DuckDB's NULL alike, matching the out-of-range index
# in .pe_apply_post_op_multiply_df. Defaulting the factor to 1 would instead
# return that entry's RAW value dressed as a normalized one.
.pe_payload_carrier <- function(x, factors, key) {
    tbl <- .pe_axis_payload_table(factors, key)
    tab <- arrow::as_arrow_table(data.frame(
        source_id = as.character(tbl$source_id),
        key_id    = as.integer(tbl$key_id),
        w         = as.numeric(tbl$w),
        stringsAsFactors = FALSE
    ))
    if (!inherits(x, "tbl_dbi")) return(tab)
    name <- tolower(paste0("gd_pew_", .make_uid()))
    duckdb::duckdb_register_arrow(dbplyr::remote_con(x), name, tab)
    dplyr::tbl(dbplyr::remote_con(x), name)
}

# `add` cannot be lowered to Acero (arrow has no way to synthesize the
# implicit zeros), and over triplets it runs only on a bounded slice -- see the
# op inventory above.
.op_add_refuse <- function(op) {
    stop("[storeRead] the store is centred (a per-", op$axis %||% "cell",
         " `add` op, from zscoreScaleParam(center = TRUE)): its values are ",
         "dense, so they are read only as a bounded slice, with ",
         "storeRead(output = \"dgcmatrix\") on a `[`-subset. Streaming passes ",
         "and tabular reads over the whole store are refused.", call. = FALSE)
}

# The slice a bounded read covers, for `.op_add_df`: one entry per substore,
# with its uid and the ON-DISK row and col ids in view.
.pe_read_slice <- function(store) {
    lapply(.exprbase_substores(store), function(se) {
        s <- se$store
        list(uid = as.character(s@uid),
            rows = if (length(s@cell_idx)) s@cell_idx else seq_len(as.integer(s@n_cells)),
            cols = if (length(s@gene_idx)) s@gene_idx else seq_len(as.integer(s@n_genes)))
    })
}

# Add a per-axis offset over a slice: the frame densifies into triplet form
# (every (row_id, col_id) of the slice, absent entries as 0), so every op
# after it keeps working on triplets. A slice too large to hold dense is
# refused (option `giottodisk.dense_max`, entries).
.op_add_df <- function(df, op, slice) {
    value <- source_id <- row_id <- col_id <- NULL   # NSE
    n <- sum(vapply(slice, function(s) as.numeric(length(s$rows)) * length(s$cols), 1))
    cap <- getOption("giottodisk.dense_max", 1e7)
    if (n > cap) {
        stop("[storeRead] the store is centred, so this read is dense: ",
             format(n, big.mark = ","), " values, over `giottodisk.dense_max` (",
             format(cap, big.mark = ","), "). `[`-subset to fewer cells or ",
             "features first.", call. = FALSE)
    }
    if (!"source_id" %in% names(df)) df[, source_id := slice[[1L]]$uid]
    full <- data.table::rbindlist(lapply(slice, function(s)
        data.table::CJ(source_id = s$uid, row_id = as.integer(s$rows),
            col_id = as.integer(s$cols))))
    df <- df[, list(source_id = as.character(source_id), row_id = as.integer(row_id),
        col_id = as.integer(col_id), value = as.numeric(value))]
    df <- df[full, on = c("source_id", "row_id", "col_id")]
    df[is.na(value), value := 0]
    axis <- op$axis %||% "cell"
    if (identical(axis, "all")) {
        df[, value := value + as.numeric(op$terms)]
        return(df)
    }
    key <- if (identical(axis, "feat")) "col_id" else "row_id"
    df[, value := value + .pe_payload_rows(df, op$terms, key, missing = 0)]
    df
}


# ---- @post_ops R-side executor (data.table shape) --------------------------
#
# Used by materializing output paths (tibble / data.table / dgcmatrix) and
# by any consumer that collects a triplet chunk into a data.table. Ops
# mutate `df$value` in place.

# `slice` (`.pe_read_slice()`): given by a bounded read, it lets an `add` run.
.pe_apply_post_op_df <- function(df, op, slice = NULL) {
    switch(op$type,
        "log"      = .op_transform_log(df, op),
        "expm1"    = .op_transform_expm1(df, op),
        "multiply" = .pe_apply_post_op_multiply_df(df, op),
        "compare"  = .op_compare(df, op),
        "add"      = if (is.null(slice)) .op_add_refuse(op) else .op_add_df(df, op, slice),
        stop("[.pe_apply_post_op_df] unknown post op type: ", op$type,
            call. = FALSE)
    )
}

.pe_apply_post_ops_df <- function(df, post_ops, slice = NULL) {
    if (length(post_ops) == 0L) return(df)
    for (op in post_ops) df <- .pe_apply_post_op_df(df, op, slice)
    df
}

.pe_apply_post_op_multiply_df <- function(df, op) {
    value <- source_id <- NULL   # NSE
    axis <- op$axis %||% "cell"
    if (identical(axis, "all")) {
        k <- as.numeric(op$factors)
        df[, value := value * k]
        return(df)
    }
    key <- if (identical(axis, "feat")) "col_id" else "row_id"
    # A substore the payload does not cover keeps its values (factor 1).
    df[, value := value * .pe_payload_rows(df, op$factors, key, missing = 1)]
    df
}

# A payload's value for every row of a collected triplet frame, by the row's
# on-disk `key` within its `source_id`. Positional index rather than a join:
# the payload is already a vector keyed by on-disk id, so `w[id]` is the whole
# lookup. A union carries one vector per substore, so split on source_id and
# index within each. Rows of a substore the payload does not cover get
# `missing`.
#
# `uniqueN` rather than `length(unique(...))`: the single-source branch only
# needs the COUNT, and materializing every distinct string first costs 20x
# more than counting them (0.061 s vs 0.003 s over 9.6M rows).
.pe_payload_rows <- function(df, payload, key, missing = NA_real_) {
    if (data.table::uniqueN(df$source_id) <= 1L) {
        w <- .pe_axis_payload_vec(payload, df$source_id[1L], 0L)
        if (is.null(w)) return(rep(missing, nrow(df)))
        return(w[df[[key]]])
    }
    out <- rep(missing, nrow(df))
    for (u in unique(df$source_id)) {
        w <- .pe_axis_payload_vec(payload, u, 0L)
        if (is.null(w)) next
        i <- which(df$source_id == u)
        out[i] <- w[df[[key]][i]]
    }
    out
}

# ---- Chain edit helpers ----------------------------------------------------

# Route an op record to the appropriate slot on the store. Enforces the
# monotonic-phase rule: once @post_ops has an entry, subsequent lazy
# pushes are ALSO routed to @post_ops (bumped) or rejected — we currently
# choose reject (strict), which is easier to debug and steers users to
# materialize when they hit the boundary.
#
# For our current op inventory (norm on @post_ops, no lazy pestore ops
# yet), the "phase = lazy" path is unused. When we add filter or similar
# lazy pestore ops, this helper is the enforcement point.
.pe_push_op <- function(pe, op, phase = c("lazy", "post")) {
    phase <- match.arg(phase)
    if (phase == "lazy" && length(pe@post_ops) > 0L) {
        stop("[.pe_push_op] cannot queue a lazy op after a post op is ",
             "already on @post_ops. Materialize first (via storeWrite) ",
             "to reset the chain, then push the lazy op.", call. = FALSE)
    }
    if (phase == "post") {
        pe@post_ops <- c(pe@post_ops, list(op))
    } else {
        pe@ops <- c(pe@ops, list(op))
    }
    pe
}


# Append a record at the end of the chain, wherever that end currently is.
#
# ADR 0002: "once `@post_ops` is non-empty, subsequent pushes go to `@post_ops`
# regardless of the op's natural phase". `.pe_push_op()` enforces that by
# erroring on a lazy push rather than rerouting, so the choice is the caller's
# to make -- and pushing `"lazy"` unconditionally means every store carrying a
# post op fails before the accumulator is ever reached.
#
# This is placement for ORDER, not for capability. The record has to run after
# whatever is already queued, and when `@post_ops` is non-empty that means post.
# Reading the slot to decide what an op *can* do would be invariant 3 of ADR
# 0004; reading it to decide where the end of the chain is, is not. Only use it
# for a record with an executor on both carriers.
.pe_push_op_last <- function(pe, op) {
    .pe_push_op(pe, op,
        phase = if (length(pe@post_ops) > 0L) "post" else "lazy")
}

# Read the store as it stands with NOTHING queued -- the values on disk,
# ignoring every op in either phase.
#
# For a consumer whose statistic is defined on the stored values rather than
# on whatever the chain produces. `.stream_filter_masks()` is the case: Giotto
# filter thresholds are count thresholds, and nothing stops a caller from
# filtering after normalizing, so the chain is suppressed explicitly rather
# than relied on to be absent.
#
# Note there is deliberately no "prefix up to op i" variant. Ops are
# positional and self-contained: a verb writes its record at the end of the
# chain and never revisits it, so no producer needs a basis cut partway
# through. An earlier version grew one to serve replace-in-place, which is
# exactly the reach-back that discipline forbids.
.pe_chain_none <- function(pe) {
    pe@ops <- list()
    pe@post_ops <- list()
    pe
}


# Demote an @ops entry, and every op after it, to the front of @post_ops.
#
# For a consumer that wants a lowerable op run R-side instead of in Acero:
# rather than routing around the chain (read `output = "query"` and reimplement
# the steps), it edits the chain and lets storeRead execute what it is given.
#
# The cascade is not optional. Materialization is one-way, so once op i runs
# R-side every op after it must too — this is the monotonic rule of
# .pe_push_op() expressed as a rewrite instead of a prohibition. Order within
# the chain is preserved end to end: the moved block keeps its internal order
# and lands ahead of whatever @post_ops already held, which by construction
# came after all of @ops.
#
# `from` selects the first op to demote, as either an @ops index or an op type
# (first match). A type with no match is an error — a consumer meaning "demote
# it if present" should guard with .pe_find_op_type().
.pe_demote_ops <- function(pe, from) {
    n <- length(pe@ops)
    if (is.character(from)) {
        idx <- .pe_find_op_type(pe@ops, from)
        if (is.na(idx)) {
            stop("[.pe_demote_ops] no op of type '", from, "' on @ops.",
                 call. = FALSE)
        }
        from <- idx
    }
    from <- as.integer(from)
    if (length(from) != 1L || is.na(from) || from < 1L || from > n) {
        stop("[.pe_demote_ops] `from` must select one of the ", n,
             " ops on @ops.", call. = FALSE)
    }

    moved <- pe@ops[from:n]
    pe@ops <- if (from == 1L) list() else pe@ops[seq_len(from - 1L)]
    pe@post_ops <- c(moved, pe@post_ops)
    pe
}


# ---- parquetExprBase substore iteration protocol ---------------------------
#
# Stream-pipeline methods (filterData, processData, analyzeData, ...) that
# work uniformly over both `parquetExprStore` and `unionParquetExprStore`
# dispatch on the shared `parquetExprBase` virtual and iterate via this
# protocol.
#
# Returns a list of substore-entry records. Each entry is a list:
#
#   $store        : the substore (always a parquetExprStore)
#   $cell_offset  : 0-based offset of this substore's cells in the
#                   union's `@cell_ids` axis (always 0 for a single
#                   parquetExprStore; cumulative substore offset for a
#                   unionParquetExprStore)

# Project a parent (union) @ops chain onto a single substore so its
# `storeRead()` carries the same pre-materialization recipe restricted to this
# substore's rows. For arrow-native ops with source-keyed payload the
# per-substore filter is applied here. The norm ops now live on
# @post_ops (not @ops), so this projection currently no-ops for it —
# @post_ops are consumed by streaming consumers via .pe_scalef_vec_for_sub
# and don't need to travel with the substore's own @ops.
# Project a union parent's phase chains onto one of its substores, so the
# substore alone is enough to read from.  Union substores carry no ops by
# constraint (see the `[` method for unionParquetExprStore) -- only the union
# does -- so anything reading a substore directly has to transplant them.
#
# `parent_post_ops` is optional and only injected when the substore has none
# of its own: for a single (non-union) store `.exprbase_substores()` yields
# the store itself, which already carries its @post_ops, and re-adding them
# would double-apply.
#
# Injecting @post_ops here rather than at chunk-read time keeps the substore
# self-sufficient: `[` narrows its cell axis and `storeRead` applies the chain,
# with the payload carried through untouched (it is keyed by on-disk id).
.exprbase_inject_parent_ops <- function(sub, parent_ops,
    parent_post_ops = list()) {
    if (length(parent_ops) > 0L) {
        sub@ops <- c(sub@ops, parent_ops)
    }
    if (length(parent_post_ops) > 0L && length(sub@post_ops) == 0L) {
        sub@post_ops <- c(sub@post_ops, parent_post_ops)
    }
    sub
}

.exprbase_substores <- function(x) {
    if (inherits(x, "unionParquetExprStore")) {
        offsets <- c(0L, cumsum(vapply(x@stores,
            function(s) as.integer(s@n_cells), integer(1L))))
        return(lapply(seq_along(x@stores), function(i) {
            list(store = x@stores[[i]],
                 cell_offset = offsets[i])
        }))
    }
    if (inherits(x, "parquetExprStore")) {
        return(list(list(store = x, cell_offset = 0L)))
    }
    stop("[.exprbase_substores] expected a parquetExprBase, got ",
        toString(class(x)), call. = FALSE)
}


# ---- cell windowing --------------------------------------------------------
#
# THE seam for streaming an expression store a cell window at a time. Every
# bounded pass over expression values goes through here: the statistic
# accumulators, the PCA forward/backward/gram/coords passes, and the
# `storeWrite` bake. Do not hand-roll a `while (cs <= n)` walk -- that loop
# existed in eight places before these two helpers, and the copies had already
# drifted (one folded its partials eagerly, one retained one per window).
#
# Why cell ranges and not row counts, or a cell SET: a contiguous `row_id`
# range is the gapless case in `.pe_axis_pred()`, so it lowers to a pure
# `row_id >= lo & row_id <= hi` that prunes parquet row groups -- the store is
# written cell-major (`setorder(row_id, col_id)`), so this is the only axis
# where narrowing prunes. A scattered set lowers to `is_in` and reads
# everything. It is also why windowing the FEATURE axis is a trap: it prunes
# nothing, so each batch rescans the store in full.
#
# Two shapes, because the call sites genuinely differ:
#
#   .pe_chunk_ranges()  the primitive -- chunk boundaries within one range.
#                       For a caller that already has its substore and a
#                       sub-range of it, as the parallel PCA band workers do.
#   .pe_windows()       substores x their full cell range, as descriptors.
#                       For a caller that means "the whole view".
#   .pe_bands() +       one range per worker, and a forked map over them.
#   .pe_band_lapply()   Chunks within a band come from .pe_chunk_ranges().
#
# Neither owns reduction, and that is deliberate: the four reductions in the
# package are irreconcilable (eager fold, scatter into a preallocated matrix,
# matrix accumulation, write a part-file). An iterator that tried to own them
# would grow a mode argument per caller.

# Chunk boundaries covering `[from, to]`. Returns a list of `c(cs, ce)`.
.pe_chunk_ranges <- function(from, to, chunk_size) {
    from <- as.integer(from)
    to   <- as.integer(to)
    if (is.na(from) || is.na(to) || to < from) return(list())
    chunk_size <- max(1L, as.integer(chunk_size))
    starts <- seq.int(from, to, by = chunk_size)
    lapply(starts, function(cs) c(cs, min(cs + chunk_size - 1L, to)))
}

# `[1, n]` split into one band per worker: the chunk primitive, one size up.
.pe_bands <- function(n, n_workers = .par_workers()) {
    n_workers <- max(1L, as.integer(n_workers))
    .pe_chunk_ranges(1L, n, max(1L, as.integer(ceiling(n / n_workers))))
}

# `f` over bands, forked when there is more than one worker on unix, else
# serial. Fork rather than mirai: workers need GiottoDisk internals
# (`.pe_read_chunk_sub`, `storeRead` and its S4 dispatch), which a forked child
# inherits copy-on-write and a socket daemon only has after loading the package.
.pe_band_lapply <- function(bands, f, n_workers = .par_workers()) {
    if (.Platform$OS.type == "unix" && n_workers > 1L) {
        .fork_safely(parallel::mclapply(bands, f,
            mc.cores = n_workers, mc.preschedule = TRUE))
    } else {
        lapply(bands, f)
    }
}

# Cell-window descriptors over a whole store or union. Each is
#
#   list(sub = <parquetExprStore>, cs = , ce = , offset = , index = )
#
# `sub` carries both op chains already (a union parent's are transplanted by
# `.exprbase_inject_parent_ops`, which is what makes the substore
# self-sufficient). `cs`/`ce` are positions in THAT substore's cell axis, not
# the view's -- `offset` converts, and is what the write path and the PCA passes
# use to place a window's rows globally. `index` is the substore's ordinal, for
# a caller carrying its own per-substore struct to look up (PCA's `sub_infos`).
#
# Unions iterate substores rather than taking a global cell range because
# `row_id` restarts per substore, so a global range is not a contiguous range
# on either side of the boundary and would prune nothing.
#
# `inject_ops = FALSE` skips the parent-op transplant, for a caller that has
# already prepared its substores.
.pe_windows <- function(pe, chunk_size, inject_ops = TRUE) {
    is_union <- inherits(pe, "unionParquetExprStore")
    out <- list()
    subs <- .exprbase_substores(pe)
    for (i in seq_along(subs)) {
        sub <- subs[[i]]$store
        # Only a union needs the transplant: for a single store
        # `.exprbase_substores()` yields the store itself, which already
        # carries its chains, and re-adding them would double-apply.
        if (is_union && isTRUE(inject_ops)) {
            sub <- .exprbase_inject_parent_ops(sub, pe@ops, pe@post_ops)
        }
        n_sub <- as.integer(sub@n_cells)
        for (rng in .pe_chunk_ranges(1L, n_sub, chunk_size)) {
            out[[length(out) + 1L]] <- list(
                sub    = sub,
                cs     = rng[[1L]],
                ce     = rng[[2L]],
                offset = as.integer(subs[[i]]$cell_offset),
                index  = i
            )
        }
    }
    out
}

# The window as a store to read from. Skips `[` when the window covers the
# whole substore: the narrowing would add an exact-range predicate that admits
# every row anyway, and a store with no `@cell_idx` is the cheaper plan.
#
# Index with `cs:ce`, never `seq.int(cs, ce)` -- an ALTREP compact seq becomes
# one hyperslab where a materialized vector becomes a point selection.
.pe_window_store <- function(d) {
    if (d$cs == 1L && d$ce == as.integer(d$sub@n_cells)) return(d$sub)
    d$sub[, d$cs:d$ce]
}


# ---- shared chunk reader (used by storeWrite baking) ------------------------
#
# Reads cells [sub_cs, sub_ce] from `info$sub` and returns the normalized
# chunk, or NULL when the chunk holds no nonzeros.
#
# Goes through the framework verbs -- `[` to narrow the cell axis, `storeRead`
# to filter, materialize and apply @post_ops -- rather than hand-rolling a
# query.  Three things fall out of that:
#   * the gene predicate comes from `sub@gene_idx`, which `storeRead` already
#     applies; the old explicit `col_id %in% hvg_orig` filter duplicated it.
#   * a contiguous cell chunk is the gapless case in `.pe_axis_pred()`, so the
#     cell predicate becomes a pure `row_id >= lo, row_id <= hi` range that
#     prunes parquet row groups, instead of an `is_in` over the chunk's ids.
#   * @post_ops application lives in one place instead of two.
#
# `info$sub` must already carry both phase chains --
# `.exprbase_inject_parent_ops()` transplants a union parent's @ops and
# @post_ops onto the substore -- so `[` slices @post_ops to this chunk's cells
# and `storeRead` applies them.
#
# Returns genes x cells (Bioconductor convention); callers index accordingly
# rather than materializing a `t()`.
#
# `info` is a list whose only field this reader touches is `$sub`, the
# parquetExprStore substore with both op chains already injected. Callers also
# carry `$hvg_orig` and `$scalef_vecs`, and pass `post_ops` / `P_hvg`, none of
# which are read here now that `storeRead` owns the gene filter and the
# @post_ops apply; they are kept so `info` and the call signature stay one
# shape across readers.
.pe_read_chunk_sub <- function(info, sub_cs, sub_ce, post_ops, P_hvg) {
    M <- storeRead(info$sub[, sub_cs:sub_ce], output = "dgcmatrix",
                   max_rows = Inf, max_cols = Inf)
    if (length(M@x) == 0L) return(NULL)
    M
}


# ---- introspection helpers -------------------------------------------------

# Find the index of the first op of a given type in a chain. Returns
# NA_integer_ when not present. Chain-agnostic — pass @ops or @post_ops.
.pe_find_op_type <- function(ops, type) {
    if (length(ops) == 0L) return(NA_integer_)
    idx <- which(vapply(ops, function(op) identical(op$type, type),
        logical(1L)))
    if (length(idx) == 0L) NA_integer_ else as.integer(idx[1L])
}


# Orientation ####

# Swap a (row, col) pair iff the store is transposed. Every site that turns a
# logical position into a semantic axis goes through this, so the flip is
# spelled once and the op machinery never has to know about it: ops name
# semantic axes bound to on-disk columns, so orientation is invisible to them.
#' @keywords internal
#' @noRd
.pe_orient <- function(x, row_side, col_side) {
    if (x@transposed) list(col_side, row_side) else list(row_side, col_side)
}
