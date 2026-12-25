# storeRead(output = "dbmatrix"): a dbSparseMatrix view over the duckdb scan.
#
# The reference throughout is output = "dgcmatrix" on the same store, which
# renumbers to view positions the same way, so every case is a parity check.
# Subsets are deliberately unsorted: positions must follow @cell_idx /
# @gene_idx order, and sorted fixtures cannot tell a lookup from a rank.

skip_if_no_dbmatrix <- function() {
    testthat::skip_if_not_installed("dbMatrix")
    testthat::skip_if_not_installed("duckdb")
    testthat::skip_if_not_installed("dbplyr")
}

.dbm_mat <- function(n_genes = 20L, n_cells = 30L, seed = 1L)
    .rand_counts(n_genes, n_cells, density = 0.4, seed = seed, lambda = 4L,
        pad = 3L)

.dbm_store <- function(m) {
    storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m)
}

# Compare a dbmatrix read against the dgcmatrix read of the same store.
.expect_dbm_parity <- function(pe) {
    ref <- storeRead(pe, output = "dgcmatrix", max_rows = Inf, max_cols = Inf)
    out <- storeRead(pe, output = "dbmatrix")
    expect_s4_class(out, "dbSparseMatrix")
    expect_equal(dim(out), dim(ref))
    expect_identical(dimnames(out), dimnames(ref))
    got <- methods::as(out, "dgCMatrix")
    expect_equal(as.matrix(got), as.matrix(ref), tolerance = 1e-10)
    invisible(out)
}


test_that("dbmatrix matches dgcmatrix on a whole store", {
    skip_if_no_dbmatrix()
    .expect_dbm_parity(.dbm_store(.dbm_mat(seed = 31)))
})


test_that("dbmatrix follows unsorted subsets on both axes", {
    skip_if_no_dbmatrix()
    pe <- .dbm_store(.dbm_mat(seed = 32))
    sub <- pe[c(9L, 2L, 17L, 5L), c(25L, 3L, 14L, 1L, 30L)]
    out <- .expect_dbm_parity(sub)
    expect_identical(rownames(out), sub@feat_ids)
    expect_identical(colnames(out), sub@cell_ids)
})


test_that("dbmatrix follows one axis subset alone", {
    skip_if_no_dbmatrix()
    pe <- .dbm_store(.dbm_mat(seed = 33))
    .expect_dbm_parity(pe[c(12L, 4L, 7L), ])
    .expect_dbm_parity(pe[, c(20L, 6L, 11L)])
})


test_that("dbmatrix respects a transposed store", {
    skip_if_no_dbmatrix()
    pe <- .dbm_store(.dbm_mat(seed = 34))
    out <- .expect_dbm_parity(t(pe[c(3L, 1L), c(8L, 2L, 5L)]))
    expect_equal(dim(out), c(3L, 2L))
})


test_that("dbmatrix applies queued norm ops before renumbering", {
    skip_if_no_dbmatrix()
    skip_if_not_installed("Giotto")
    pe <- .dbm_store(.dbm_mat(seed = 35))
    pe <- GiottoGenerics::processData(pe,
        Giotto::normParam("library", scalefactor = 1e4))
    pe <- GiottoGenerics::processData(pe,
        Giotto::normParam("log", base = 2, offset = 1))
    # the subset lands after the ops, so their on-disk-keyed payloads have
    # to join before positions change
    .expect_dbm_parity(pe[c(6L, 1L, 13L), c(22L, 4L, 9L, 17L)])
})


test_that("dbmatrix on a union renumbers across substores", {
    skip_if_no_dbmatrix()
    m1 <- .dbm_mat(n_genes = 15L, n_cells = 10L, seed = 36)
    m2 <- .dbm_mat(n_genes = 15L, n_cells = 8L, seed = 37)
    pe1 <- .dbm_store(m1)
    pe2 <- .dbm_store(m2)
    pe1@cell_ids <- paste0("a_", pe1@cell_ids)
    pe2@cell_ids <- paste0("b_", pe2@cell_ids)
    u <- unionParquetExprStore(list(pe1, pe2))

    out <- .expect_dbm_parity(u)
    expect_equal(dim(out), c(15L, 18L))
    .expect_dbm_parity(u[c(11L, 2L, 7L), c(14L, 3L, 12L, 1L)])
})


test_that("dbmatrix on a union places genes per substore", {
    skip_if_no_dbmatrix()
    # substores whose genes sit at different on-disk col_ids
    x <- .mixed_panel_union()
    for (u in list(x$u, x$u[c("g4", "g1"), ],
        x$u[c("g4", "g1"), c("a2", "b3", "b6")])) {
        out <- .expect_dbm_parity(u)
        ref <- x$m[rownames(u), colnames(u), drop = FALSE]
        expect_equal(as.matrix(methods::as(out, "dgCMatrix")),
            as.matrix(ref), tolerance = 1e-10)
    }
})


test_that("dbMatrix ops run on the view", {
    skip_if_no_dbmatrix()
    m <- .dbm_mat(seed = 38)
    pe <- .dbm_store(m)
    out <- storeRead(pe[c(4L, 2L, 9L), ], output = "dbmatrix")
    ref <- as.matrix(m[c(4L, 2L, 9L), ])

    expect_equal(as.numeric(rowSums(out)), unname(rowSums(ref)))
    expect_equal(as.numeric(colSums(out)), unname(colSums(ref)))
    got <- as.matrix(methods::as(log1p(out), "dgCMatrix"))
    expect_equal(got, log1p(ref), tolerance = 1e-10)
})


test_that("dbmatrix uses a supplied connection and view name", {
    skip_if_no_dbmatrix()
    pe <- .dbm_store(.dbm_mat(seed = 39))
    conn <- DBI::dbConnect(duckdb::duckdb())
    on.exit(DBI::dbDisconnect(conn, shutdown = TRUE), add = TRUE)

    out <- storeRead(pe, output = "dbmatrix",
        duckdb_params = list(conn = conn, name = "my_counts"))
    expect_identical(dbplyr::remote_con(out@value), conn)
    expect_identical(out@name, "my_counts")
    expect_true("my_counts" %in% DBI::dbListTables(conn))

    expect_error(storeRead(pe, output = "dbmatrix", conn = conn),
        "inside `duckdb_params`")
})


test_that("dbmatrix applies @post_ops in the same query", {
    skip_if_no_dbmatrix()
    pe <- .dbm_store(.dbm_mat(seed = 40))
    pe <- .pe_push_op(pe, list(type = "log", base = 2), phase = "post")
    .expect_dbm_parity(pe[c(5L, 2L, 11L), c(19L, 3L, 8L)])
})


test_that("dbmatrix applies demoted norm ops, payloads included", {
    skip_if_no_dbmatrix()
    skip_if_not_installed("Giotto")
    m1 <- .dbm_mat(n_genes = 15L, n_cells = 10L, seed = 41)
    m2 <- .dbm_mat(n_genes = 15L, n_cells = 8L, seed = 42)
    pe1 <- .dbm_store(m1)
    pe2 <- .dbm_store(m2)
    pe1@cell_ids <- paste0("a_", pe1@cell_ids)
    pe2@cell_ids <- paste0("b_", pe2@cell_ids)
    u <- unionParquetExprStore(list(pe1, pe2))
    u <- GiottoGenerics::processData(u,
        Giotto::normParam("library", scalefactor = 1e4))
    u <- GiottoGenerics::processData(u,
        Giotto::normParam("log", base = 2, offset = 1))
    # the multiply carries a per-substore payload keyed by on-disk id
    u <- .pe_demote_ops(u, "multiply")
    expect_length(u@ops, 0L)
    .expect_dbm_parity(u[c(9L, 1L, 4L), c(13L, 2L, 17L, 6L)])
})
