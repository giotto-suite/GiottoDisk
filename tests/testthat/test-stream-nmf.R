# Streaming NMF: reduceData(<store>, nmfParam("als")) gives the same
# factorization as the in-memory ALS method, whatever the window size or the
# number of workers.
.nmf_store_fixture <- function(P = 40L, N = 240L, k = 3L,
    envir = parent.frame()) {
    set.seed(11)
    w <- matrix(stats::rexp(P * k), P, k)
    h <- matrix(stats::rexp(k * N), k, N)
    m <- Matrix::Matrix(w %*% h * matrix(stats::rbinom(P * N, 1, 0.3), P, N),
        sparse = TRUE)
    m <- methods::as(m, "CsparseMatrix")
    dimnames(m) <- list(paste0("g", seq_len(P)), paste0("c", seq_len(N)))
    path <- withr::local_tempfile(fileext = ".parquet", .local_envir = envir)
    list(m = m, store = storeWrite(parquetExprStore(path = path), m))
}

.nmf_same <- function(a, b, tol = 1e-6) {
    expect_equal(a$loadings, b$loadings, tolerance = tol)
    expect_equal(a$coords, b$coords, tolerance = tol)
    expect_equal(a$d, b$d, tolerance = tol)
    expect_identical(a$iter, b$iter)
}

test_that("streaming ALS NMF equals the in-memory ALS method", {
    skip_if_not_installed("Giotto")
    s <- .nmf_store_fixture()
    p <- Giotto::nmfParam("als", k = 3, seed = 1L)
    mem <- reduceData(s$m, p)
    disk <- reduceData(s$store, p)
    .nmf_same(disk, mem)
    expect_identical(rownames(disk$coords), colnames(s$m))
    expect_identical(rownames(disk$loadings), rownames(s$m))
})

test_that("the result does not depend on windows or workers", {
    skip_if_not_installed("Giotto")
    s <- .nmf_store_fixture()
    p <- Giotto::nmfParam("als", k = 3, seed = 1L)
    ref <- reduceData(s$m, p)
    withr::local_options(giottodisk.chunk_size = 37L)
    .nmf_same(reduceData(s$store, p), ref)
    skip_on_os("windows")
    # a store this small gets one worker; force two to test the bands
    local_mocked_bindings(.pe_nmf_workers = function(x) 2L)
    .nmf_same(reduceData(s$store, p), ref)
})

test_that("workers scale with the stored values", {
    s <- .nmf_store_fixture()
    withr::local_options(giottodisk.par_workers = 4L)
    expect_identical(.pe_nmf_workers(s$store), 1L)
    expect_identical(.pe_nmf_workers(s$store, min_nnz = 1000), 2L)
    expect_identical(.pe_nmf_workers(s$store, min_nnz = 1), 4L)
})

test_that("auto reads a store that fits the budget, and streams otherwise", {
    skip_if_not_installed("Giotto")
    skip_if_not_installed("RcppML")
    s <- .nmf_store_fixture()
    auto <- Giotto::nmfParam("auto", k = 3, seed = 1L)
    dry <- Giotto::nmfParam("auto", k = 3, seed = 1L, dry_run = TRUE)
    expect_s4_class(reduceData(s$store, dry), "rcppmlNmfParam")
    rcpp <- reduceData(s$m, Giotto::nmfParam("rcppml", k = 3, seed = 1L))
    expect_equal(reduceData(s$store, auto)$coords, rcpp$coords)
    # explicit rcppml on a store reads it
    expect_equal(reduceData(s$store, Giotto::nmfParam("rcppml", k = 3,
        seed = 1L))$coords, rcpp$coords)
    # too little free RAM: stream
    local_mocked_bindings(.sc_free_ram = function() 1)
    resolved <- reduceData(s$store, dry)
    expect_s4_class(resolved, "alsNmfParam")
    expect_identical(resolved$k, 3L)
    .nmf_same(reduceData(s$store, auto),
        reduceData(s$m, Giotto::nmfParam("als", k = 3, seed = 1L)))
})

test_that("features narrow the streamed store", {
    skip_if_not_installed("Giotto")
    s <- .nmf_store_fixture()
    feats <- paste0("g", 1:15)
    sub <- reduceData(s$store[feats, ], Giotto::nmfParam("als", k = 2,
        seed = 1L))
    expect_identical(rownames(sub$loadings), feats)
    .nmf_same(sub, reduceData(s$m[feats, ], Giotto::nmfParam("als", k = 2,
        seed = 1L)))
})

test_that("a union store (cells split over two stores) gives the same result", {
    skip_if_not_installed("Giotto")
    s <- .nmf_store_fixture()
    m <- s$m
    st1 <- storeWrite(parquetExprStore(path = withr::local_tempfile(
        fileext = ".parquet")), m[, 1:100])
    st2 <- storeWrite(parquetExprStore(path = withr::local_tempfile(
        fileext = ".parquet")), m[, 101:240])
    u <- unionParquetExprStore(list(st1, st2))
    p <- Giotto::nmfParam("als", k = 3, seed = 1L)
    .nmf_same(reduceData(u, p), reduceData(m, p))
})
