# storeRead(output = "dbspatial"): a dbSpatial view over the duckdb scan.
#
# The reference throughout is output = "terra" on the same store, which
# applies the crop, the ops and the pending transform R-side, so every case is
# a parity check on ids and vertex coordinates.

skip_if_no_dbspatial <- function() {
    testthat::skip_if_not_installed("dbSpatial")
    testthat::skip_if_not_installed("duckdb")
    testthat::skip_if_not_installed("dbplyr")
}

# 5x5 grid of 10x10 squares over (0, 50), shifted by `xoff`
.dbs_polys <- function(xoff = 0, prefix = "cell_") {
    p <- terra::as.polygons(terra::rast(nrows = 5, ncols = 5,
        xmin = xoff, xmax = xoff + 50, ymin = 0, ymax = 50, vals = 1:25))
    p$poly_ID <- paste0(prefix, 1:25)
    terra::crs(p) <- ""
    p
}

# Feature ids and vertex coordinates, ordered by id.
.dbs_key <- function(x, id) {
    x <- x[order(x[[id]]), ]
    list(id = x[[id]],
        xy = unname(sf::st_coordinates(x)[, c("X", "Y"), drop = FALSE]))
}

.expect_dbs_parity <- function(store, id = "poly_ID", ...) {
    ref <- sf::st_as_sf(storeRead(store, output = "terra", ...))
    out <- storeRead(store, output = "dbspatial", ...)
    expect_s4_class(out, "dbSpatial")
    got <- sf::st_as_sf(out)
    expect_gte(nrow(ref), 1L)
    k_ref <- .dbs_key(ref, id)
    k_got <- .dbs_key(got, id)
    expect_identical(k_got$id, k_ref$id)
    expect_equal(k_got$xy, k_ref$xy, tolerance = 1e-9)
    invisible(out)
}


test_that("dbspatial matches terra on a polygon store", {
    skip_if_no_dbspatial()
    pg <- parquetGeomStore() |> storeWrite(.dbs_polys())
    .expect_dbs_parity(pg)
})


test_that("dbspatial matches terra on point stores, flat and tiled", {
    skip_if_no_dbspatial()
    pts <- make_tile_pts()
    .expect_dbs_parity(parquetGeomStore() |> storeWrite(pts), id = "id")
    .expect_dbs_parity(parquetGeomTileStore() |> storeWrite(pts), id = "id")
})


test_that("dbspatial applies a crop, an extent and a pending transform", {
    skip_if_no_dbspatial()
    pg <- parquetGeomStore() |> storeWrite(.dbs_polys())
    .expect_dbs_parity(crop(pg, terra::ext(0, 30, 0, 30)))
    .expect_dbs_parity(pg, extent = terra::ext(20, 50, 10, 40))

    moved <- spin(spatShift(pg, dx = 7, dy = -3), angle = 30)
    .expect_dbs_parity(moved)
    # a crop after the transform is back-projected to the on-disk frame
    .expect_dbs_parity(crop(moved, terra::ext(10, 40, 0, 30)))
})


test_that("dbspatial reads a centroids() store as its centroid points", {
    skip_if_no_dbspatial()
    pg <- parquetGeomStore() |> storeWrite(.dbs_polys())
    out <- .expect_dbs_parity(centroids(pg))
    got <- sf::st_as_sf(out)
    expect_true(all(sf::st_geometry_type(got) == "POINT"))
    # the point is built in the on-disk frame, then transformed
    .expect_dbs_parity(centroids(spin(spatShift(pg, dx = 5), angle = 45)))
})


test_that("dbspatial on a union reads every substore", {
    skip_if_no_dbspatial()
    p1 <- parquetGeomStore() |> storeWrite(.dbs_polys(0, "a_"))
    p2 <- parquetGeomStore() |> storeWrite(.dbs_polys(100, "b_"))
    u <- rbind2(p1, p2)
    out <- .expect_dbs_parity(u)
    expect_equal(nrow(sf::st_as_sf(out)), 50L)
    .expect_dbs_parity(crop(u, terra::ext(20, 130, 0, 30)))
    .expect_dbs_parity(spatShift(u, dx = 10))
})


test_that("dbSpatial verbs run on the view", {
    skip_if_no_dbspatial()
    polys <- .dbs_polys()
    P <- storeRead(parquetGeomStore() |> storeWrite(polys),
        output = "dbspatial")
    conn <- dbplyr::remote_con(P@value)
    Q <- storeRead(parquetGeomStore() |> storeWrite(make_tile_pts()),
        output = "dbspatial", duckdb_params = list(conn = conn))

    a <- dplyr::collect(sf::st_area(P)@value)
    expect_equal(sort(a$poly_ID), sort(polys$poly_ID))
    expect_equal(a$area, rep(100, 25))

    # each grid point sits at the centre of exactly one square
    j <- dplyr::collect(sf::st_join(Q, P, join = sf::st_intersects)@value)
    expect_equal(nrow(j), 25L)
    expect_setequal(j$poly_ID, polys$poly_ID)
})


test_that("dbspatial uses a supplied connection and view name", {
    skip_if_no_dbspatial()
    conn <- DBI::dbConnect(duckdb::duckdb())
    on.exit(DBI::dbDisconnect(conn, shutdown = TRUE), add = TRUE)
    pg <- parquetGeomStore() |> storeWrite(.dbs_polys())

    out <- storeRead(pg, output = "dbspatial",
        duckdb_params = list(conn = conn, name = "my_polys"))
    expect_identical(dbplyr::remote_con(out@value), conn)
    expect_identical(out@name, "my_polys")
    c_out <- storeRead(centroids(pg), output = "dbspatial",
        duckdb_params = list(conn = conn, name = "my_centroids"))
    expect_identical(c_out@name, "my_centroids")
    expect_true(all(c("my_polys", "my_centroids") %in%
        DBI::dbListTables(conn)))

    expect_error(storeRead(pg, output = "dbspatial", conn = conn),
        "inside `duckdb_params`")
})
