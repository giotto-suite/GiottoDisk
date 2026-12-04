# Gram-eigen PCA for matrix-like input (in memory or a dense DelayedArray
# on disk): two passes over blocks of cells, the algebra shared with the
# parquet path through .gram_eigen_solve().

.gram_fixture <- function(n = 300L, p = 12L, seed = 1L) {
    set.seed(seed)
    m <- matrix(rnorm(n * p), p, n) * seq_len(p)
    dimnames(m) <- list(sprintf("f%02d", seq_len(p)), sprintf("c%03d", seq_len(n)))
    m
}

.prcomp_ref <- function(m, k, scale) {
    prcomp(t(m), center = TRUE, scale. = scale, rank. = k)
}

test_that("gram PCA of an in-memory matrix matches prcomp", {
    m <- .gram_fixture()
    for (sc in c(FALSE, TRUE)) {
        res <- reduceData(m, gramEigenPcaParam(ncp = 5L, scale = sc))
        ref <- .prcomp_ref(m, 5L, sc)
        expect_equal(abs(unname(res$u)), abs(unname(ref$x)), tolerance = 1e-8)
        expect_equal(unname(res$sdev), ref$sdev[1:5], tolerance = 1e-8)
        expect_equal(rownames(res$u), colnames(m))
        expect_equal(rownames(res$v), rownames(m))
    }
})

test_that("gram PCA reads an HDF5-backed matrix in blocks", {
    skip_if_not_installed("HDF5Array")
    m <- .gram_fixture()
    h5 <- withr::local_tempfile(fileext = ".h5")
    a <- HDF5Array::writeHDF5Array(m, h5, "x", with.dimnames = TRUE)
    withr::local_options(giottodisk.pca_block_mb = 0.005) # ~50 cells a block
    expect_gt(length(.matrix_col_blocks(ncol(a), .matrix_block_cells(a))), 3L)
    res <- reduceData(a, gramEigenPcaParam(ncp = 4L, scale = FALSE))
    ref <- reduceData(m, gramEigenPcaParam(ncp = 4L, scale = FALSE))
    expect_equal(res, ref, tolerance = 1e-10)
    # a feature subset
    fs <- rownames(m)[c(2, 5, 7, 9, 11)]
    sub <- reduceData(a, gramEigenPcaParam(ncp = 3L, scale = FALSE,
        feats_to_use = fs))
    expect_equal(rownames(sub$v), fs)
    expect_equal(abs(unname(sub$u)),
        abs(unname(.prcomp_ref(m[fs, ], 3L, FALSE)$x)), tolerance = 1e-8)
})

test_that("gram PCA refuses what it cannot read", {
    expect_error(reduceData(list(1), gramEigenPcaParam()), "no gram-eigen")
    m <- .gram_fixture(p = 4L)
    expect_warning(reduceData(m, gramEigenPcaParam(ncp = 10L)), "ncp")
})
