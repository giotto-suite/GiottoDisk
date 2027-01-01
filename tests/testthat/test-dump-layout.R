# A store in the artifact dump is written in the vault's layout,
# <dump>/<uid>/data, so a dump pointed at a project holds it where adoption
# keeps it.

.edges <- function() {
    data.table::data.table(from = c("a", "b", "c"), to = c("b", "c", "a"),
        weight = c(1, 0.5, 0.25))
}

test_that("a store created in the dump is at <dump>/<uid>/data", {
    dump <- withr::local_tempdir()
    withr::local_options(giottodisk.artifact_dump = dump)
    s <- storeCreate(type = "parquetEdge")
    expect_identical(basename(s@path), "data")
    expect_identical(basename(dirname(s@path)), s@uid)
    expect_identical(normalizePath(dirname(dirname(s@path))),
        normalizePath(dump))
    # wrapping the same path again gives the same uid
    s <- storeWrite(s, .edges(), type = "kNN", directed = TRUE)
    fs <- fileStore(path = s@path, read_fun = function(x) x)
    expect_identical(fs@uid, s@uid)
    # a path outside the dump's layout keeps a fresh uid
    other <- fileStore(path = file.path(withr::local_tempdir(), "x", "data"),
        read_fun = function(x) x)
    expect_false(identical(other@uid, "x"))
})

test_that("a store in a dump at the project is adopted where it is", {
    src <- gDirSource(withr::local_tempdir())
    withr::local_options(giottodisk.artifact_dump = getArtifactDumpDir())
    setArtifactDumpDir(src, verbose = FALSE)
    s <- storeWrite(storeCreate(type = "parquetEdge"), .edges(),
        type = "kNN", directed = TRUE)
    before <- s@path
    expect_false(sourceContains(src, s))
    s <- sourceAdopt(src, s)
    expect_true(sourceContains(src, s))
    expect_identical(s@path, before)
    expect_true(dir.exists(before))
})

test_that("a store from elsewhere is still moved into the vault", {
    src <- gDirSource(withr::local_tempdir())
    withr::local_options(giottodisk.artifact_dump = withr::local_tempdir())
    s <- storeWrite(storeCreate(type = "parquetEdge"), .edges(),
        type = "kNN", directed = TRUE)
    before <- s@path
    s <- sourceAdopt(src, s)
    expect_true(sourceContains(src, s))
    expect_false(identical(s@path, before))
    expect_false(dir.exists(before))
    expect_identical(basename(dirname(s@path)), s@uid)
})

test_that("sourceWrite() leaves nothing in the dump", {
    dump <- withr::local_tempdir()
    withr::local_options(giottodisk.artifact_dump = dump)
    src <- gDirSource(withr::local_tempdir())
    st <- sourceWrite(src, .edges(), store_type = "parquetEdgeStore",
        type = "kNN", directed = TRUE)
    expect_true(sourceContains(src, st))
    expect_identical(basename(dirname(st@path)), st@uid)
    expect_length(list.files(dump), 0L)
})

test_that("sourcePrune() removes what a dump at the project leaves behind", {
    src <- gDirSource(withr::local_tempdir())
    withr::local_options(giottodisk.artifact_dump = getArtifactDumpDir())
    setArtifactDumpDir(src, verbose = FALSE)
    # scratch deletes its data and leaves its emptied <uid> folder
    tmp <- .dump_tempfile()
    dir.create(tmp)
    unlink(tmp, recursive = TRUE)
    expect_true(dir.exists(dirname(tmp)))
    suppressMessages(sourcePrune(src))
    expect_false(dir.exists(dirname(tmp)))
})
