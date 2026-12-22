# snapshotLoad: error paths (missing dir, unknown name w/ fuzzy match,
# fallback listing) + success paths (valid name, NULL picks most recent).

# Helper: gDirSource with optional set of snapshot names on disk.
.mk_snapshot_src <- function(names = character()) {
    td <- tempfile("snapLoad_"); dir.create(td)
    src <- gDirSource(td)
    dir.create(.snap_gsdir(td))
    for (nm in names) .write_snapshot_fixture(td, nm, list(name = nm))
    list(src = src, td = td)
}


# Error paths ####

test_that("snapshotLoad: errors clearly when no snapshots exist", {
    x <- .mk_snapshot_src()
    on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
    expect_error(
        snapshotLoad(x$src, name = "anything"),
        "no snapshots found",
        fixed = TRUE
    )
})

test_that("snapshotLoad: typo close to an available snapshot suggests it", {
    x <- .mk_snapshot_src(c("snap_v1", "other_name"))
    on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
    # adist("snap_v2", "snap_v1") = 1; threshold = max(2, ceil(7 * 0.25)) = 2
    err <- expect_error(snapshotLoad(x$src, name = "snap_v2"))
    expect_match(conditionMessage(err), "Did you mean", fixed = TRUE)
    expect_match(conditionMessage(err), "snap_v1",       fixed = TRUE)
})

test_that("snapshotLoad: no close typo falls back to listing available", {
    x <- .mk_snapshot_src(c("snap_v1", "other_name"))
    on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
    err <- expect_error(snapshotLoad(x$src, name = "totally_unrelated_zzz"))
    expect_match(conditionMessage(err), "Available",   fixed = TRUE)
    expect_match(conditionMessage(err), "snap_v1",     fixed = TRUE)
    expect_match(conditionMessage(err), "other_name",  fixed = TRUE)
})


# Success path ####

test_that("snapshotLoad: valid name returns the serialized object", {
    x <- .mk_snapshot_src(c("snap_v1"))
    on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
    obj <- snapshotLoad(x$src, name = "snap_v1")
    expect_equal(obj, list(name = "snap_v1"))
})

test_that("snapshotLoad: NULL name picks the most recent by mtime", {
    x <- .mk_snapshot_src()
    on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
    # Write two snapshots with staggered mtimes -- older, then newer.
    older <- .write_snapshot_fixture(x$td, "snap_old", list(tag = "old"))
    Sys.setFileTime(older, Sys.time() - 60L)
    .write_snapshot_fixture(x$td, "snap_new", list(tag = "new"))
    obj <- snapshotLoad(x$src, name = NULL)
    expect_equal(obj$tag, "new")
})


# qs2 ####

test_that("snapshots save and load with qs2", {
    skip_if_not_installed("qs2")
    skip_if_not_installed("GiottoData")
    withr::local_options(giotto.use_conda = FALSE)
    td <- withr::local_tempdir()
    g <- GiottoData::loadGiottoMini("visium", verbose = FALSE)
    g@source <- sourceCreate(td, type = "gDirSource")

    snapshotSave(g@source, g, name = "snap_qs2", method = "qs2",
                 verbose = FALSE)
    snaps <- file.path(td, "giottosave")
    expect_identical(basename(.snap_file(td, "snap_qs2")), "gobject.qs2")
    g2 <- snapshotLoad(g@source, name = "snap_qs2")
    expect_identical(GiottoClass::spatIDs(g2), GiottoClass::spatIDs(g))

    # an older caller hands on its unresolved default vector; it resolves to
    # the first element, as match.arg() resolves a default
    snapshotSave(g@source, g, name = "snap_default",
                 method = c("RDS", "qs"), verbose = FALSE)
    expect_identical(basename(.snap_file(td, "snap_default")), "gobject.RDS")
    expect_setequal(.gdsrc_snapshot_names(snaps),
                    c("snap_qs2", "snap_default"))
})


# Snapshots from older GiottoClass ####

test_that("spatial locations saved as sdimx / sdimy load renamed", {
    rlang::local_options(giotto.use_conda = FALSE, giotto.verbose = FALSE)
    proj <- tempfile("snap_old_sl_")
    on.exit(unlink(proj, recursive = TRUE), add = TRUE)
    n <- 5L
    locs <- data.table::data.table(cell_ID = paste0("c", seq_len(n)),
        x_index = as.numeric(seq_len(n)), y_index = as.numeric(rev(seq_len(n))))
    m <- matrix(1, 2L, n, dimnames = list(c("g1", "g2"), locs$cell_ID))
    g <- GiottoClass::createGiottoObject(expression = m, spatial_locs = locs,
        backend = proj)
    g <- GiottoClass::saveGiotto(g, name = "old")

    # rewrite the snapshot as GiottoClass < 0.9.1 left it
    f <- .snap_file(proj, "old")
    old <- readRDS(f)
    data.table::setnames(old@spatial_locs$cell$raw@coordinates,
        c("x_index", "y_index"), c("sdimx", "sdimy"))
    old@versions$gclass <- package_version("0.9.0")
    saveRDS(old, f)

    g2 <- GiottoClass::loadGiotto(proj, name = "old")
    sl <- GiottoClass::getSpatialLocations(g2, output = "data.table")
    expect_setequal(names(sl), c("cell_ID", "x_index", "y_index"))
    expect_equal(sl[match(locs$cell_ID, cell_ID), .(x_index, y_index)],
        locs[, .(x_index, y_index)], ignore_attr = TRUE)
})

test_that("disk-backed polygons saved as giottoPolygon load as wkbPolygon", {
    rlang::local_options(giotto.use_conda = FALSE, giotto.verbose = FALSE)
    proj <- tempfile("snap_old_poly_")
    on.exit(unlink(proj, recursive = TRUE), add = TRUE)
    n <- 5L
    sq <- sprintf("POLYGON ((%1$d %2$d, %3$d %2$d, %3$d %4$d, %1$d %4$d, %1$d %2$d))",
        seq_len(n) * 10L, 0L, seq_len(n) * 10L + 5L, 5L)
    pv <- terra::vect(sq)
    pv$poly_ID <- paste0("c", seq_len(n))
    m <- matrix(1, 2L, n, dimnames = list(c("g1", "g2"), pv$poly_ID))
    g <- GiottoClass::createGiottoObject(expression = m, backend = proj)
    g <- GiottoClass::setPolygonInfo(g,
        GiottoClass::createGiottoPolygon(pv, name = "cell", verbose = FALSE),
        verbose = FALSE)
    g <- suppressMessages(GiottoClass::saveGiotto(g, name = "old"))

    # rewrite the snapshot as GiottoClass < 0.9.2 left it
    f <- .snap_file(proj, "old")
    old <- readRDS(f)
    old@spatial_info$cell <- .as_legacy_gpoly(old@spatial_info$cell)
    old@versions$gclass <- package_version("0.9.1")
    saveRDS(old, f)

    g2 <- suppressMessages(GiottoClass::loadGiotto(proj, name = "old"))
    gp <- GiottoClass::getPolygonInfo(g2, return_giottoPolygon = TRUE)
    expect_s4_class(gp, "wkbPolygon")
    expect_s4_class(gp@geometry, "parquetGeomBase")
    expect_setequal(GiottoClass::spatIDs(gp, use_cache = FALSE), pv$poly_ID)
    expect_equal(sort(suppressWarnings(terra::expanse(as.terra(gp@geometry)))),
        rep(25, n))
})
