# HDF5-backed expression (e.g. an image embedding written with h5_file) is
# adopted into a project's vault like a BPCells matrix: moved, re-pointed,
# registered, and tracked by snapshotSave().

.h5_expr <- function(dir) {
    set.seed(2)
    m <- matrix(rnorm(8 * 20), 8, 20,
        dimnames = list(paste0("f", 1:8), paste0("c", 1:20)))
    f <- file.path(dir, "emb.h5")
    # R writes in R's order, so HDF5Array() gives features x cells, as it
    # does for the embedding worker's h5py file; then the delayed ops Giotto
    # applies (two transposes, dimnames)
    HDF5Array::writeHDF5Array(m, f, "embedding")
    d <- t(t(HDF5Array::HDF5Array(f, "embedding")))
    dimnames(d) <- dimnames(m)
    list(m = m, d = d, file = f)
}

test_that("an HDF5-backed DelayedMatrix is found, adopted and re-pointed", {
    skip_if_not_installed("HDF5Array")
    td <- withr::local_tempdir()
    ext <- withr::local_tempdir()
    src <- suppressMessages(sourceCreate(td, type = "gDirSource"))
    x <- .h5_expr(ext)
    expect_equal(.h5_seed(x$d)$file, normalizePath(x$file))
    expect_null(.h5_seed(x$m))
    expect_false(sourceContains(src, x$d))

    # outside the dump: skipped with a warning unless allowed
    expect_warning(same <- sourceAdopt(src, x$d), "skipping external")
    expect_identical(same, x$d)

    withr::local_options(giottodisk.adopt_external = TRUE)
    a <- sourceAdopt(src, x$d)
    expect_false(file.exists(x$file))
    expect_true(sourceContains(src, a))
    expect_equal(as.matrix(a), x$m)
    expect_equal(basename(.h5_seed(a)$file), "data")
    man <- .gdsrc_json_read(src@path, consolidate = TRUE)$content
    uid <- basename(dirname(.h5_seed(a)$file))
    expect_true(uid %in% names(man))
    expect_equal(man[[uid]]$store, "h5ArrayStore")
    # adopting again is a no-op
    expect_identical(sourceAdopt(src, a), a)
})

test_that("snapshotSave adopts and tags HDF5-backed expression", {
    skip_if_not_installed("HDF5Array")
    td <- withr::local_tempdir()
    ext <- withr::local_tempdir()
    withr::local_options(giottodisk.adopt_external = TRUE,
        giotto.use_conda = FALSE)
    x <- .h5_expr(ext)
    g <- GiottoClass::createGiottoObject(expression = list(cell = list(
        image_emb = list(raw = x$d))), verbose = FALSE)
    g@source <- suppressMessages(sourceCreate(td, type = "gDirSource"))
    g <- snapshotSave(g@source, g, name = "emb", verbose = FALSE)
    m <- GiottoClass::getExpression(g, feat_type = "image_emb",
        output = "matrix")
    expect_true(sourceContains(g@source, m))
    g2 <- snapshotLoad(g@source, name = "emb")
    m2 <- GiottoClass::getExpression(g2, feat_type = "image_emb",
        output = "matrix")
    expect_equal(as.matrix(m2), x$m)
    # the adopted file is protected: pruning keeps it
    sourcePrune(g@source, grace = FALSE)
    expect_true(file.exists(.h5_seed(m2)$file))
})
