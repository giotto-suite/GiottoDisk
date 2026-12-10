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

# Two datasets of one HDF5 file, as DelayedMatrices with dimnames
.h5_two <- function(dir = NULL, file = file.path(dir, "two.h5")) {
    set.seed(3)
    dn <- list(paste0("f", 1:8), paste0("c", 1:20))
    m1 <- matrix(rnorm(8 * 20), 8, 20, dimnames = dn)
    m2 <- m1 * 10
    HDF5Array::writeHDF5Array(m1, file, "a")
    HDF5Array::writeHDF5Array(m2, file, "b")
    d1 <- HDF5Array::HDF5Array(file, "a")
    d2 <- HDF5Array::HDF5Array(file, "b")
    dimnames(d1) <- dn
    dimnames(d2) <- dn
    list(m1 = m1, m2 = m2, d1 = d1, d2 = d2, file = normalizePath(file))
}

.h5_gobject <- function(td, raw, normalized = NULL) {
    vals <- list(raw = raw)
    if (!is.null(normalized)) vals$normalized <- normalized
    g <- GiottoClass::createGiottoObject(
        expression = list(cell = list(emb = vals)), verbose = FALSE)
    g@source <- suppressMessages(sourceCreate(td, type = "gDirSource"))
    g
}

.h5_get <- function(g, values) {
    GiottoClass::getExpression(g, feat_type = "emb", values = values,
        output = "matrix")
}

.h5_records <- function(src) {
    man <- .gdsrc_json_read(src@path, consolidate = TRUE)$content
    Filter(function(r) identical(r$store, "h5ArrayStore"), man)
}

test_that("two datasets of one HDF5 file are adopted as one artifact", {
    skip_if_not_installed("HDF5Array")
    td <- withr::local_tempdir()
    ext <- withr::local_tempdir()
    withr::local_options(giottodisk.adopt_external = TRUE,
        giotto.use_conda = FALSE)
    x <- .h5_two(ext)
    g <- .h5_gobject(td, x$d1, x$d2)
    g <- snapshotSave(g@source, g, name = "two", verbose = FALSE)
    expect_false(file.exists(x$file))
    a <- .h5_get(g, "raw")
    b <- .h5_get(g, "normalized")
    expect_identical(.h5_seed(a)$file, .h5_seed(b)$file)
    expect_equal(as.matrix(a), x$m1)
    expect_equal(as.matrix(b), x$m2)
    recs <- .h5_records(g@source)
    expect_length(recs, 1L)
    expect_equal(names(recs), basename(dirname(.h5_seed(a)$file)))
    g2 <- snapshotLoad(g@source, name = "two")
    expect_equal(as.matrix(.h5_get(g2, "normalized")), x$m2)
})

test_that("raw and a delayed op on the same HDF5 dataset adopt once", {
    skip_if_not_installed("HDF5Array")
    td <- withr::local_tempdir()
    ext <- withr::local_tempdir()
    withr::local_options(giottodisk.adopt_external = TRUE,
        giotto.use_conda = FALSE)
    x <- .h5_two(ext)
    g <- .h5_gobject(td, x$d1, x$d1 * 2)
    g <- snapshotSave(g@source, g, name = "delayed", verbose = FALSE)
    expect_false(file.exists(x$file))
    expect_equal(as.matrix(.h5_get(g, "normalized")), x$m1 * 2)
    expect_length(.h5_records(g@source), 1L)
    g2 <- snapshotLoad(g@source, name = "delayed")
    expect_equal(as.matrix(.h5_get(g2, "raw")), x$m1)
    expect_equal(as.matrix(.h5_get(g2, "normalized")), x$m1 * 2)
})

test_that("a snapshot reading one dataset of an HDF5 file protects the file", {
    skip_if_not_installed("HDF5Array")
    td <- withr::local_tempdir()
    ext <- withr::local_tempdir()
    withr::local_options(giottodisk.adopt_external = TRUE,
        giotto.use_conda = FALSE)
    x <- .h5_two(ext)
    g <- .h5_gobject(td, x$d1, x$d2)
    g <- snapshotSave(g@source, g, name = "both", verbose = FALSE)
    # a second object reading only dataset "b" of the adopted file
    b <- .h5_get(g, "normalized")
    g_b <- .h5_gobject(withr::local_tempdir(), b)
    g_b@source <- g@source
    g_b <- snapshotSave(g@source, g_b, name = "only_b", verbose = FALSE)
    snapshotDelete(g@source, name = "both")
    sourcePrune(g@source, grace = FALSE)
    expect_true(file.exists(.h5_seed(b)$file))
    g2 <- snapshotLoad(g@source, name = "only_b")
    expect_equal(as.matrix(.h5_get(g2, "raw")), x$m2)
})

test_that("snapshotSave registers HDF5 written while the dump is the vault", {
    skip_if_not_installed("HDF5Array")
    td <- withr::local_tempdir()
    withr::local_options(giotto.use_conda = FALSE,
        giottodisk.artifact_dump = getOption("giottodisk.artifact_dump"))
    src <- suppressMessages(sourceCreate(td, type = "gDirSource"))
    setArtifactDumpDir(src)
    x <- .h5_two(file = file.path(getArtifactDumpDir(), "emb.h5"))
    g <- .h5_gobject(withr::local_tempdir(), x$d1, x$d2)
    g@source <- src
    expect_true(sourceContains(src, x$d1))
    g <- snapshotSave(src, g, name = "dump", verbose = FALSE)
    # registered where it is, one record for the file, tagged by the save
    expect_true(file.exists(x$file))
    recs <- .h5_records(src)
    expect_equal(names(recs), "emb.h5")
    expect_length(unlist(recs[[1L]]$giottosave), 1L)
    sourcePrune(src, grace = FALSE)
    expect_true(file.exists(x$file))
    g2 <- snapshotLoad(src, name = "dump")
    expect_equal(as.matrix(.h5_get(g2, "normalized")), x$m2)
})

test_that("a failed HDF5 adoption leaves the caller's object readable", {
    skip_if_not_installed("HDF5Array")
    td <- withr::local_tempdir()
    ext <- withr::local_tempdir()
    withr::local_options(giottodisk.adopt_external = TRUE,
        giotto.use_conda = FALSE)
    x <- .h5_two(ext)
    y <- .h5_two(ext, file = file.path(ext, "other.h5"))
    g <- .h5_gobject(td, x$d1, y$d2)
    # the first file moves and is re-pointed, the second re-point fails
    n <- 0L
    repoint <- .h5_repoint
    local_mocked_bindings(.h5_repoint = function(x, file) {
        n <<- n + 1L
        if (n > 1L) stop("re-point failed")
        repoint(x, file)
    })
    expect_error(snapshotSave(g@source, g, name = "fail", verbose = FALSE),
        "re-point failed")
    expect_true(file.exists(x$file))
    expect_true(file.exists(y$file))
    expect_equal(as.matrix(.h5_get(g, "raw")), x$m1)
    expect_equal(as.matrix(.h5_get(g, "normalized")), y$m2)
    expect_length(.h5_records(g@source), 0L)
    expect_length(.gdsrc_snapshot_names(.gdsrc_giottosave_dir(td)), 0L)
    # and a later save goes through
    local_mocked_bindings(.h5_repoint = repoint)
    g <- snapshotSave(g@source, g, name = "ok", verbose = FALSE)
    expect_false(file.exists(x$file))
    expect_equal(as.matrix(.h5_get(g, "normalized")), y$m2)
    expect_length(.h5_records(g@source), 2L)
})
