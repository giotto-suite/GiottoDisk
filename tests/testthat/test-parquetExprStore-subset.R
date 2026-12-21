# Tests for parquetExprStore `[` subset method (Step 2.3-bis)


test_that("`[` with integer indices narrows feat_ids and cell_ids", {
    mat <- .rand_counts()
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)

    sub <- pe[c(2L, 5L, 7L), c(1L, 3L, 10L, 20L)]
    expect_s4_class(sub, "parquetExprStore")
    expect_equal(sub@n_genes, 3)
    expect_equal(sub@n_cells, 4)
    expect_equal(sub@feat_ids, paste0("g", c(2, 5, 7)))
    expect_equal(sub@cell_ids, paste0("c", c(1, 3, 10, 20)))
    expect_equal(sub@gene_idx, c(2L, 5L, 7L))
    expect_equal(sub@cell_idx, c(1L, 3L, 10L, 20L))
})


test_that("`[` with character IDs subsets correctly", {
    mat <- .rand_counts(seed = 2)
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)

    sub <- pe[c("g3", "g8"), c("c5", "c10", "c25")]
    expect_equal(sub@n_genes, 2)
    expect_equal(sub@n_cells, 3)
    expect_equal(sub@feat_ids, c("g3", "g8"))
    expect_equal(sub@cell_ids, c("c5", "c10", "c25"))
    expect_equal(sub@gene_idx, c(3L, 8L))
    expect_equal(sub@cell_idx, c(5L, 10L, 25L))
})


test_that("`[` with logical indices works", {
    mat <- .rand_counts(n_genes = 5L, n_cells = 10L, seed = 3)
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    keep_g <- c(TRUE, FALSE, TRUE, FALSE, TRUE)
    keep_c <- rep(c(TRUE, FALSE), 5)

    sub <- pe[keep_g, keep_c]
    expect_equal(sub@n_genes, 3)
    expect_equal(sub@n_cells, 5)
    expect_equal(sub@gene_idx, c(1L, 3L, 5L))
    expect_equal(sub@cell_idx, c(1L, 3L, 5L, 7L, 9L))
})


test_that("`[` chains correctly (subset of subset)", {
    mat <- .rand_counts(n_genes = 10L, n_cells = 20L, seed = 4)
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)

    s1 <- pe[3L:8L, 5L:15L]               # 6 genes x 11 cells
    s2 <- s1[c(1L, 4L, 6L), c(2L, 5L, 9L)] # 3 x 3
    # Original-parquet positions
    expect_equal(s2@gene_idx, c(3L, 6L, 8L))
    expect_equal(s2@cell_idx, c(6L, 9L, 13L))
    expect_equal(s2@feat_ids, rownames(mat)[c(3, 6, 8)])
    expect_equal(s2@cell_ids, colnames(mat)[c(6, 9, 13)])
})


test_that("dim / dimnames respect the subset", {
    mat <- .rand_counts(seed = 5)
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    sub <- pe[1L:4L, 1L:7L]
    expect_equal(dim(sub), c(4, 7))
    expect_equal(nrow(sub), 4)
    expect_equal(ncol(sub), 7)
    expect_equal(rownames(sub), paste0("g", 1:4))
    expect_equal(colnames(sub), paste0("c", 1:7))
})


test_that("storeRead on a subset filters via Arrow (lazy, no rewrite)", {
    mat <- .rand_counts(seed = 6)
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    sub <- pe[c(2L, 4L, 9L), c(3L, 7L, 12L)]

    df <- dplyr::collect(storeRead(sub))
    # All returned row_ids should be in the subset's cell_idx
    expect_true(all(df$row_id %in% sub@cell_idx))
    expect_true(all(df$col_id %in% sub@gene_idx))

    # Element-wise check: reconstruct the subset matrix and compare
    rt <- Matrix::sparseMatrix(
        i = match(df$col_id, sub@gene_idx),
        j = match(df$row_id, sub@cell_idx),
        x = df$value,
        dims = c(nrow(sub), ncol(sub))
    )
    rownames(rt) <- sub@feat_ids
    colnames(rt) <- sub@cell_ids
    ref <- mat[c(2, 4, 9), c(3, 7, 12)]
    expect_equal(unname(as.matrix(rt)), unname(as.matrix(ref)))
})


test_that("duckdb carrier: gapless cell subset matches Acero (shape 1)", {
    skip_if_no_duckdb()
    pe <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .rand_counts(seed = 11))[, 5:14]
    expect_true(.pe_axis_pred(pe@cell_idx)$gapless)
    .expect_dd_parity(pe)
})

test_that("duckdb carrier: gapped cell subset matches Acero (shape 2, anti)", {
    skip_if_no_duckdb()
    pe <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .rand_counts(seed = 12))[, c(1:8, 10:30)]
    expect_true(.pe_axis_pred(pe@cell_idx)$use_anti)
    .expect_dd_parity(pe)
})

test_that("duckdb carrier: scattered gene subset matches Acero (shape 3, kept)", {
    skip_if_no_duckdb()
    pe <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .rand_counts(seed = 13))[c(1L, 4L, 9L, 12L), ]
    # adr/0008: kept-set only, no range -- a col_id range prunes nothing.
    expect_false(.pe_axis_pred(pe@gene_idx)$use_range)
    .expect_dd_parity(pe)
})

test_that("duckdb carrier: both axes subset matches Acero", {
    skip_if_no_duckdb()
    pe <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .rand_counts(seed = 14))[c(2L, 5L, 11L), 3:15]
    .expect_dd_parity(pe)
})

test_that("duckdb carrier: a large membership set is registered, not inlined", {
    # Above the threshold the `%in%` half becomes a semi join rather than a
    # literal IN list, which is a rewrite of HOW the set reaches the engine --
    # the result must be unchanged.
    skip_if_no_duckdb()
    withr::local_options(giottodisk.duckdb_in_subquery_threshold = 2L)
    pe <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .rand_counts(n_genes = 40L, seed = 15))[c(1L, 5L, 9L, 14L, 22L, 31L), ]
    tbl <- storeRead(pe, output = "duckdb")
    # The compiled query is registered as a view, so remote_query() on the
    # returned tbl is just `SELECT * FROM <view>` -- read the definition.
    defn <- DBI::dbGetQuery(dbplyr::remote_con(tbl), sprintf(
        "SELECT sql FROM duckdb_views() WHERE view_name = '%s'",
        dbplyr::remote_name(tbl)))$sql
    expect_match(defn, "EXISTS")
    expect_false(grepl("IN \\(1, 5, 9", defn))
    .expect_dd_parity(pe)
})

test_that("duckdb carrier: an axis range reaches the parquet scan itself", {
    # The point of rebuilding rather than bridging the Arrow scanner: the range
    # must land on READ_PARQUET, where it prunes row groups, not above it as a
    # filter over an already-materialized scan. Also guards the int32 literal
    # typing -- a double bound would force a cast and cost the prune.
    skip_if_no_duckdb()
    pe <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .rand_counts(n_genes = 20L, n_cells = 400L, seed = 16))
    tbl <- storeRead(pe[, 100:140], output = "duckdb")
    plan <- DBI::dbGetQuery(dbplyr::remote_con(tbl),
        paste("EXPLAIN SELECT * FROM", dbplyr::remote_name(tbl)))[[2L]]
    plan <- paste(plan, collapse = " ")
    expect_match(plan, "READ_PARQUET")
    expect_match(plan, "row_id>=100")
    expect_match(plan, "row_id<=140")
})


test_that("`[` errors on invalid character IDs", {
    mat <- .rand_counts()
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    expect_error(pe[c("g1", "missing_gene"), ], "unknown IDs")
    expect_error(pe[, c("c1", "missing_cell")], "unknown IDs")
})


test_that("`[` errors on logical of wrong length", {
    mat <- .rand_counts()
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    # names the AXIS, not the position: once a store can be transposed,
    # "row" depends on orientation while "gene" does not
    expect_error(pe[c(TRUE, FALSE), ], "logical gene axis")
})


test_that("filterGiotto applies on parquet backend (Step 2.3-bis end-to-end)", {
    skip_if_not_installed("Giotto")
    mat <- .rand_counts(n_genes = 30L, n_cells = 80L, density = 0.4, seed = 99)
    pe  <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    locs <- data.frame(cell_ID = colnames(mat),
                        x_index = runif(ncol(mat)),
                        y_index = runif(ncol(mat)))
    g <- Giotto::createGiottoObject(expression = mat, spatial_locs = locs,
                                     verbose = FALSE)
    eo <- new("exprObj", name = "raw", exprMat = pe,
              spat_unit = "cell", feat_type = "rna")
    g  <- GiottoClass::setExpression(g, x = eo, name = "raw", verbose = FALSE)

    # Reference: filterGiotto on the in-memory dgCMatrix path
    g_mem <- Giotto::createGiottoObject(expression = mat, spatial_locs = locs,
                                         verbose = FALSE)
    g_mem_f <- suppressWarnings(Giotto::filterGiotto(g_mem,
        expression_threshold   = 1,
        feat_det_in_min_cells  = 5,
        min_det_feats_per_cell = 5,
        verbose = FALSE))

    # Streaming path
    g_pq_f <- suppressWarnings(Giotto::filterGiotto(g,
        expression_threshold   = 1,
        feat_det_in_min_cells  = 5,
        min_det_feats_per_cell = 5,
        verbose = FALSE))

    # Both should keep the same cell_IDs and feat_IDs
    expect_setequal(
        colnames(GiottoClass::getExpression(g_pq_f)),
        colnames(GiottoClass::getExpression(g_mem_f))
    )
    expect_setequal(
        rownames(GiottoClass::getExpression(g_pq_f)),
        rownames(GiottoClass::getExpression(g_mem_f))
    )

    # Backend after filter is still parquetExprStore (lazy subset)
    em <- GiottoClass::getExpression(g_pq_f)
    expect_s4_class(slot(em, "exprMat"), "parquetExprStore")
})


# --- orientation (`@transposed`) -------------------------------------------
# Transpose is view state, not a chain step. These tests exist to pin that
# claim rather than the flag's mechanics: the load-bearing ones are that the
# flip leaves `@ops` untouched and that it commutes with a queued axis-keyed
# op in both orders. If a positional op ever joins the expression chain those
# two will break, which is the signal that orientation has become chain state.

.tp_store <- function(mat) {
    storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
}
.tp_big_caps <- function() {
    withr_opts <- options(giottodisk.dgc_max_rows = 1e6,
                          giottodisk.dgc_max_cols = 1e6)
    withr_opts
}

test_that("t() is an involution that never touches the chain", {
    old <- .tp_big_caps(); on.exit(options(old), add = TRUE)
    pe <- .tp_store(.rand_counts())

    expect_false(pe@transposed)
    expect_true(t(pe)@transposed)
    expect_false(t(t(pe))@transposed)

    # no record joins @ops, and the existing chain is carried unchanged
    expect_identical(t(pe)@ops, pe@ops)
    expect_identical(t(pe)@post_ops, pe@post_ops)
})

test_that("t() flips the logical presentation only", {
    old <- .tp_big_caps(); on.exit(options(old), add = TRUE)
    mat <- .rand_counts()
    pe  <- .tp_store(mat)

    expect_identical(dim(t(pe)), rev(dim(pe)))
    expect_identical(dimnames(t(pe)), rev(dimnames(pe)))
    expect_identical(nrow(t(pe)), ncol(pe))
    expect_identical(ncol(t(pe)), nrow(pe))

    # and it is a real transpose, not just relabelling
    expect_equal(
        as.matrix(as(t(pe), "dgCMatrix")),
        t(as.matrix(as(pe, "dgCMatrix")))
    )
})

test_that("`[` indexes the logical matrix, not the storage axes", {
    old <- .tp_big_caps(); on.exit(options(old), add = TRUE)
    mat   <- .rand_counts()
    pe    <- .tp_store(mat)
    genes <- rownames(mat)[1:2]

    upright <- pe[genes, ]      # genes are rows
    flipped <- t(pe)[, genes]   # genes are columns once flipped

    expect_identical(sort(rownames(upright)), sort(colnames(flipped)))
    expect_true(flipped@transposed)
    expect_equal(
        as.matrix(as(flipped, "dgCMatrix")),
        t(as.matrix(as(upright, "dgCMatrix")))
    )
})

test_that("t() commutes with a queued axis-keyed op", {
    # The claim that makes orientation view state: ops name semantic axes
    # bound to on-disk columns, so a flip cannot re-key or reorder them.
    old <- .tp_big_caps(); on.exit(options(old), add = TRUE)
    mat <- .rand_counts()
    pe  <- .tp_store(mat)
    f   <- runif(ncol(mat), 0.5, 2)
    rec <- list(type = "multiply", axis = "cell",
                factors = setNames(list(f), pe@uid))

    op_then_flip <- t(.pe_push_op(pe, rec, phase = "lazy"))
    flip_then_op <- .pe_push_op(t(pe), rec, phase = "lazy")

    expect_equal(
        as.matrix(as(op_then_flip, "dgCMatrix")),
        as.matrix(as(flip_then_op, "dgCMatrix"))
    )
    # the op record itself is carried across the flip untouched
    expect_identical(op_then_flip@ops, flip_then_op@ops)
})

test_that("a transposed store is refused where bytes would disagree", {
    old <- .tp_big_caps(); on.exit(options(old), add = TRUE)
    pe <- .tp_store(.rand_counts())

    # writing bakes the chain, but not the flip -- so refuse rather than
    # persist bytes that contradict what the returned store reports
    expect_error(
        storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
                   t(pe)),
        "transposed"
    )
    # and a union cannot mix orientations: feat_ids/cell_ids would mean
    # opposite axes across substores
    expect_error(unionParquetExprStore(list(t(pe), t(pe))), "transposed")
})


# --- margin statistics ------------------------------------------------------
# rowSums/colSums/rowMeans/colMeans stream through the accumulator rather than
# materializing. The cases worth pinning are the ones that fail quietly: a
# margin with no stored entries, and a transposed store.

test_that("margins match the in-memory matrix, zeros included", {
    mat <- .rand_counts()
    # an all-zero feature and an all-zero cell contribute NO rows to the
    # aggregate, so a naive result would come back short
    mat[1, ] <- 0
    mat[, 1] <- 0
    mat <- Matrix::drop0(mat)
    pe <- .tp_store(mat)

    # this fixture's dimnames can carry names of their own; compare values
    strip <- function(v) { names(v) <- as.character(unname(names(v))); v }

    expect_equal(strip(rowSums(pe)),  strip(Matrix::rowSums(mat)))
    expect_equal(strip(colSums(pe)),  strip(Matrix::colSums(mat)))
    expect_equal(strip(rowMeans(pe)), strip(Matrix::rowMeans(mat)))
    expect_equal(strip(colMeans(pe)), strip(Matrix::colMeans(mat)))

    expect_length(rowSums(pe), nrow(mat))
    expect_length(colSums(pe), ncol(mat))
    expect_identical(rowSums(pe)[[1L]], 0)
    expect_identical(colSums(pe)[[1L]], 0)
})

test_that("margins follow the logical orientation", {
    pe <- .tp_store(.rand_counts())
    tp <- t(pe)
    expect_equal(rowSums(tp),  colSums(pe))
    expect_equal(colSums(tp),  rowSums(pe))
    expect_equal(rowMeans(tp), colMeans(pe))
    expect_identical(names(rowSums(tp)), colnames(pe))
})

test_that("margins see a queued op and refuse dims", {
    old <- .tp_big_caps(); on.exit(options(old), add = TRUE)
    mat <- .rand_counts()
    pe  <- .tp_store(mat)
    rec <- list(type = "multiply", axis = "cell",
                factors = setNames(list(rep(2, ncol(mat))), pe@uid))
    pen <- .pe_push_op(pe, rec, phase = "lazy")

    strip <- function(v) { names(v) <- as.character(unname(names(v))); v }
    expect_equal(strip(rowSums(pen)), strip(Matrix::rowSums(mat) * 2))

    # a caller passing dims = 2 means something this cannot do
    expect_error(rowSums(pe, dims = 2), "dims")
})

test_that("as(store, \"dgCMatrix\") reads past the dgcmatrix guard; storeRead keeps it", {
    set.seed(9)
    m <- Matrix::rsparsematrix(150, 120, 0.1)
    dimnames(m) <- list(paste0("g", 1:150), paste0("c", 1:120))
    pe <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m)
    withr::local_options(giottodisk.dgc_max_rows = 100L,
        giottodisk.dgc_max_cols = 100L)
    expect_error(storeRead(pe, output = "dgcmatrix"), "max_rows")
    x <- as(pe, "dgCMatrix")
    expect_s4_class(x, "dgCMatrix")
    expect_equal(as.matrix(x[rownames(m), colnames(m)]), as.matrix(m),
        ignore_attr = TRUE)
    sub <- as(pe[c("g3", "g7"), , drop = FALSE], "dgCMatrix")
    expect_identical(dim(sub), c(2L, 120L))
})
