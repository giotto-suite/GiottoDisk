# spatValues() on a backed object: polygon geometry read lazily through the
# parquetCoordinator's carrier, joined with in-memory values in the engine.

skip_if_no_carrier <- function() {
    skip_if_not_installed("GiottoData")
    skip_if_not_installed("duckdb")
    skip_if_not_installed("dbplyr")
}

# the vizgen mini with its z0 polygons written to a store
.backed_vizgen <- function() {
    g <- GiottoData::loadGiottoMini("vizgen", verbose = FALSE)
    src <- suppressMessages(gDirSource(withr::local_tempdir(
        .local_envir = parent.frame(2L))))
    p <- GiottoClass::getPolygonInfo(g, "z0", return_giottoPolygon = TRUE)
    p@spatVector <- sourceWrite(src, p[])
    g <- GiottoClass::setPolygonInfo(g, p, verbose = FALSE,
        initialize = FALSE)
    g@source <- src
    g
}

sv <- function(g, ...) GiottoClass::spatValues(g, ..., verbose = FALSE)

test_that("geometry reads lazily, and into memory as the in-memory WKB", {
    skip_if_no_carrier()
    mem <- sv(GiottoData::loadGiottoMini("vizgen", verbose = FALSE),
        feats = "geom", poly_info = "z0")
    g <- .backed_vizgen()
    expect_s3_class(sv(g, feats = "geom", poly_info = "z0",
        output = "duckdb"), "tbl_duckdb_connection")
    expect_s3_class(sv(g, feats = "geom", poly_info = "z0",
        output = "arrow"), "arrow_dplyr_query")
    dt <- sv(g, feats = "geom", poly_info = "z0")
    expect_s3_class(dt, "data.table")
    expect_identical(dt$geom[match(mem$cell_ID, dt$cell_ID)], mem$geom)
})

test_that("in-memory values join the lazy geometry in duckdb", {
    skip_if_no_carrier()
    g <- .backed_vizgen()
    keys <- list(GiottoClass::svkey("leiden_clus", spat_unit = "aggregate"),
        GiottoClass::svkey("geom", poly_info = "z0", spat_unit = "z0"))
    lazy <- dplyr::collect(sv(g, svkey = keys, output = "duckdb"))
    mem <- sv(g, svkey = keys)
    expect_setequal(lazy$cell_ID, mem$cell_ID)
    lazy <- lazy[match(mem$cell_ID, lazy$cell_ID), ]
    expect_identical(lazy$leiden_clus, mem$leiden_clus)
})

test_that("a space applies through duckdb; arrow refuses it", {
    skip_if_no_carrier()
    g <- suppressMessages(GiottoClass::spin(.backed_vizgen(), angle = 90,
        space = "rot"))
    got <- sv(g, feats = "geom", poly_info = "z0", space = "rot")
    mem <- GiottoClass::spin(GiottoClass::getPolygonInfo(
        GiottoData::loadGiottoMini("vizgen", verbose = FALSE), "z0"), 90,
        x0 = 0, y0 = 0)
    expect_equal(as.vector(terra::ext(terra::vect(got$geom, crs = ""))),
        as.vector(terra::ext(mem)))
    expect_error(sv(g, feats = "geom", poly_info = "z0", space = "rot",
        output = "arrow"), "pending transform")
})

test_that("a view narrows the store's geometry", {
    skip_if_no_carrier()
    g <- suppressMessages(subset(.backed_vizgen(), leiden_clus == 1,
        spat_unit = "aggregate", view = "c1"))
    keep <- sv(g, feats = "leiden_clus", spat_unit = "aggregate",
        view = "c1")$cell_ID
    got <- sv(g, svkey = list(
        GiottoClass::svkey("leiden_clus", spat_unit = "aggregate"),
        GiottoClass::svkey("geom", poly_info = "z0", spat_unit = "z0")),
        view = "c1", unit_join = "z0", output = "duckdb")
    expect_setequal(dplyr::pull(got, "cell_ID"),
        intersect(keep, GiottoClass::spatIDs(g, spat_unit = "z0")))
})

test_that("geometry read into memory is capped", {
    skip_if_no_carrier()
    g <- .backed_vizgen()
    withr::local_options(giottodisk.geom_max_rows = 10)
    expect_error(sv(g, feats = "geom", poly_info = "z0"),
        "giottodisk.geom_max_rows")
    expect_no_error(sv(g, feats = "geom", poly_info = "z0",
        output = "duckdb"))
})
