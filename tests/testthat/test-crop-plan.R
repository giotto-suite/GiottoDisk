# Crops after the view optimizer: native centroid crops run as a filter on
# the locations; polygon crops cull by centroid only as far as is safe.

.edge_polys <- function() {
    p <- terra::vect(c("POLYGON ((3 3, 7 3, 7 7, 3 7, 3 3))",
        "POLYGON ((1 1, 2 1, 2 2, 1 2, 1 1))"), crs = "")
    p$poly_ID <- c("edge", "inside")
    p
}

test_that("a polygon store records its per-axis half-extent", {
    st <- parquetGeomStore() |> storeWrite(.edge_polys())
    expect_equal(.pgeom_max_half_extent(st), c(x = 2, y = 2))
    expect_null(.pgeom_max_poly_radius(st))
    expect_identical(.pgeom_reach(st), 2)
})

test_that("an intersects crop keeps polygons whose centroid is outside", {
    p <- .edge_polys()
    roi <- terra::vect("POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))", crs = "")
    gp <- GiottoClass::createGiottoPolygon(p, name = "cell", verbose = FALSE)
    gp@geometry <- parquetGeomStore() |> storeWrite(p)
    engines <- "terra"
    if (requireNamespace("duckdb", quietly = TRUE)) engines <- c(engines,
        "duckdb")
    for (eng in engines) {
        expect_setequal(spatIDs(spatRelate(gp, roi, relation = "intersects",
            engine = eng)), c("edge", "inside"))
        expect_identical(spatIDs(spatRelate(gp, roi, relation = "within",
            engine = eng)), "inside")
    }
    # no recorded reach: no cull, still exact
    gp@geometry@params$max_half_extent <- NULL
    expect_null(.spatrelate_cull_pad(gp@geometry, list(list(
        type = "spat_relate", y_wkt = "POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))",
        relation = "intersects"))))
    expect_setequal(spatIDs(spatRelate(gp, roi, relation = "intersects",
        engine = "terra")), c("edge", "inside"))
})

test_that("a crop region becomes ranges, half-planes, or an exact test", {
    expect_null(.crop_region_filter(c(0, 10, -Inf, 5))$exact)
    tri <- "POLYGON ((0 0, 10 0, 5 8, 0 0))"
    expect_null(.crop_region_filter(tri)$exact)
    ell <- "POLYGON ((0 0, 10 0, 10 2, 2 2, 2 10, 0 10, 0 0))"
    expect_s4_class(.crop_region_filter(ell)$exact, "SpatVector")
    withr_opt <- options(giottodisk.crop_halfplane_max = 2L)
    on.exit(options(withr_opt), add = TRUE)
    expect_s4_class(.crop_region_filter(tri)$exact, "SpatVector")
})

test_that("a crop filters stored locations lazily, matching terra", {
    set.seed(1)
    co <- data.frame(cell_ID = paste0("c", 1:500),
        x_index = stats::runif(500, 0, 100), y_index = stats::runif(500, 0, 100))
    st <- sourceWrite(gDirSource(tempfile("locs_")), co)
    ref <- function(region) {
        pts <- terra::vect(as.matrix(co[, c("x_index", "y_index")]),
            type = "points")
        co$cell_ID[unique(terra::relate(pts, terra::vect(region),
            "intersects", pairs = TRUE)[, 1L])]
    }
    q <- .filter_locs(st, .crop_region_filter(c(20, 60, -Inf, 50)))
    expect_s3_class(q, "arrow_dplyr_query")
    expect_setequal(dplyr::collect(q)$cell_ID,
        co$cell_ID[co$x_index >= 20 & co$x_index <= 60 & co$y_index <= 50])
    tri <- "POLYGON ((10 10, 90 20, 40 80, 10 10))"
    ell <- "POLYGON ((0 0, 60 0, 60 20, 20 20, 20 60, 0 60, 0 0))"
    for (r in c(tri, ell)) {
        got <- dplyr::collect(.filter_locs(st, .crop_region_filter(r)))
        expect_setequal(got$cell_ID, ref(r))
    }
})

test_that("a backed view's crops match in memory without reading centroids into terra", {
    skip_if_not_installed("GiottoData")
    v <- suppressMessages(GiottoData::loadGiottoMini("vizgen",
        verbose = FALSE))
    b <- suppressMessages(suppressWarnings(
        sourceWrite(gDirSource(tempfile("vzcrop_")), v)))
    keep <- function(g) {
        g <- GiottoClass::spin(g, 30, x0 = 0, y0 = 0, space = "rot")
        xy <- GiottoClass::spatValues(g, c("x_index", "y_index"), space = "rot",
            spat_unit = "aggregate", verbose = FALSE)
        w <- unname(c(stats::quantile(xy$x_index, c(.3, .7)),
            stats::quantile(xy$y_index, c(.3, .7))))
        g <- GiottoClass::crop(g, w, view = "v", space = "rot")
        g <- GiottoClass::crop(g, c(-Inf, stats::quantile(xy$x_index, .6), -Inf, Inf),
            view = "v", space = "rot")
        GiottoClass::spatValues(g, "x_index", spat_unit = "aggregate", view = "v",
            verbose = FALSE)$cell_ID
    }
    local_mocked_bindings(.projected_points = function(...) {
        stop("read every centroid into terra")
    })
    got <- keep(b)
    expect_gt(length(got), 0L)
    expect_setequal(got, keep(v))
})
