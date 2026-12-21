# End-to-end CosMx disk reader tests. Fixture: helper-cosmx-fixture.R
# (2 FOVs, a `1e+05` vertex after > 1 MB of integer vertices, an orphan
# polygon, a cell without a polygon).

.cosmx_skip <- function() {
    skip_if_not_installed("arrow")
    skip_if_not_installed("Giotto")
}

.cosmx_obj <- function(d, ...) {
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    suppressMessages(
        importCosMxDisk(d, backend = p, version = "v6")$create_gobject(
            ..., verbose = FALSE)
    )
}

test_that("polygon CSV with coordinates written as 1e+05 is read", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir()
    g <- suppressWarnings(.cosmx_obj(d))

    sl <- GiottoClass::getSpatialLocations(g, output = "data.table")
    # c_1_2_1 is centered at (5100, 99990); its top edge is the 1e+05 vertex
    expect_equal(sl[cell_ID == "c_1_2_1", c(x_index, y_index)], c(5100, 99990))
})

test_that("polygons of cells with no expression are dropped, with a warning", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir()
    expect_warning(g <- .cosmx_obj(d),
                   "1 of 15003 polygons belong to cells")

    poly_ids <- GiottoClass::spatIDs(GiottoClass::getPolygonInfo(g,
        return_giottoPolygon = TRUE))
    expr_ids <- colnames(GiottoClass::getExpression(g, feat_type = "rna",
        values = "raw")[])
    expect_false("c_1_2_4" %in% poly_ids)
    expect_setequal(poly_ids, expr_ids)
    # the filter must not reorder vertices: every fixture cell is a 20 x 20
    # square, which a scrambled ring would not be
    areas <- terra::expanse(GiottoClass::getPolygonInfo(g,
        return_giottoPolygon = TRUE))
    area <- areas[[which(vapply(areas, is.numeric, logical(1L)))[[1L]]]]
    expect_true(all(abs(area - 400) < 1e-6))
})

test_that("cells with expression but no polygon are dropped", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir()
    g <- suppressWarnings(.cosmx_obj(d))

    ids <- GiottoClass::spatIDs(g)
    expect_length(ids, 15002L)
    expect_false("c_1_2_3" %in% ids)
    expect_setequal(GiottoClass::pDataDT(g)$cell_ID, ids)
})

test_that("an export with no orphan polygons loads without a warning", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir()
    pf <- file.path(d, "Fixture-polygons.csv")
    writeLines(grep("c_1_2_4", readLines(pf), value = TRUE, invert = TRUE), pf)
    expect_no_warning(.cosmx_obj(d), message = "polygons belong to cells")
})

test_that("control probes are split out by the default split_keyword", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir()
    g <- suppressWarnings(.cosmx_obj(d))
    expect_setequal(GiottoClass::list_expression(g)$feat_type,
                    c("rna", "negprobes", "falsecode"))
})

# transcripts ####

.tx_count <- function(g, feat_type) {
    gp <- GiottoClass::getFeatureInfo(g, feat_type = feat_type,
        return_giottoPoints = TRUE)
    nrow(storeRead(gp@spatVector, output = "tibble"))
}

test_that("version \"default\" reads the transcripts as v6", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    expected <- .mk_cosmx_tx(d)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    g <- suppressWarnings(suppressMessages(
        importCosMxDisk(d, backend = p)$create_gobject(
            load_transcripts = TRUE, verbose = FALSE)))
    expect_equal(.tx_count(g, "rna"), sum(expected[c("GENEA", "GENEB")]))
})

test_that("load_transcripts writes every detection, split by feat_type", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    expected <- .mk_cosmx_tx(d)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    g <- suppressWarnings(.cosmx_obj(d, load_transcripts = TRUE))

    expect_equal(.tx_count(g, "rna"),
                 sum(expected[c("GENEA", "GENEB")]))
    expect_equal(.tx_count(g, "negprobes"), expected[["Negative1"]])
    expect_equal(.tx_count(g, "falsecode"), expected[["SystemControl1"]])
})

test_that("transcript coordinates and vendor cell assignment are kept", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d, gz = TRUE)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    r <- suppressWarnings(importCosMxDisk(d, backend = p, version = "v6"))
    st <- r$load_transcripts(output = "store", verbose = FALSE)
    expect_s4_class(st, "parquetGeomTileStore")

    tx <- storeRead(st, output = "tibble")
    hit <- tx[tx$cell == "c_1_2_1", ]
    # the 1e+05 detection, untouched; CellComp survives the blank lead-in
    # the tile store keeps the coordinates as x_index / y_index
    expect_setequal(hit$y_index, c(99990, 100000))
    expect_true("Membrane" %in% tx$CellComp)
})

test_that("the transcript writer bakes `scale` into the coordinates", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    r <- suppressWarnings(importCosMxDisk(d, backend = p, version = "v6"))
    st <- r$load_transcripts(output = "store", scale = c(0.5, 0.25),
                             verbose = FALSE)
    expect_length(st@post_ops, 0L)
    tx <- storeRead(st, output = "tibble")
    hit <- tx[tx$cell == "c_1_2_1", ]
    expect_setequal(hit$x_index, 0.5 * 5100)
    expect_setequal(hit$y_index, 0.25 * c(99990, 100000))
})

test_that("micron = TRUE scales polygons, cell centers and transcripts", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    reader <- function(micron) {
        p <- tempfile("cosmx_proj_")
        dir.create(p)
        suppressWarnings(importCosMxDisk(d, backend = p, version = "v6",
                                         micron = micron))
    }
    gp <- suppressWarnings(suppressMessages(
        reader(FALSE)$create_gobject(verbose = FALSE)))
    gu <- suppressWarnings(suppressMessages(
        reader(TRUE)$create_gobject(verbose = FALSE)))

    sp <- GiottoClass::getSpatialLocations(gp, output = "data.table")
    su <- GiottoClass::getSpatialLocations(gu, output = "data.table")
    expect_identical(su$cell_ID, sp$cell_ID)
    expect_equal(su[cell_ID == "c_1_2_1", c(x_index, y_index)],
                 0.12028 * c(5100, 99990))
    expect_equal(su$y_index, 0.12028 * sp$y_index)

    pp <- GiottoClass::getPolygonInfo(gp, polygon_name = "cell",
                                      return_giottoPolygon = FALSE)
    pu <- GiottoClass::getPolygonInfo(gu, polygon_name = "cell",
                                      return_giottoPolygon = FALSE)
    expect_length(pu@post_ops, 0L)
    expect_equal(as.vector(ext(pu)), 0.12028 * as.vector(ext(pp)))
    vp <- data.table::as.data.table(pp, geom = "XY")
    vu <- data.table::as.data.table(pu, geom = "XY")
    expect_equal(nrow(vu), nrow(vp))
    expect_equal(range(vu$y), 0.12028 * range(vp$y))
    # the fixture cells are 20 x 20 px squares
    au <- terra::expanse(pu)
    au <- au[[which(vapply(au, is.numeric, logical(1L)))[[1L]]]]
    expect_equal(au, rep(400 * 0.12028^2, length(au)))

    r <- reader(TRUE)
    st <- r$load_transcripts(output = "store", verbose = FALSE)
    expect_length(st@post_ops, 0L)
    tx <- storeRead(st, output = "tibble")
    expect_setequal(tx[tx$cell == "c_1_2_1", ]$y_index,
                    0.12028 * c(99990, 100000))
    tx <- storeRead(r$load_transcripts(micron = FALSE, output = "store",
                                       verbose = FALSE), output = "tibble")
    expect_setequal(tx[tx$cell == "c_1_2_1", ]$y_index, c(99990, 100000))
})

test_that("the tx_file is converted to parquet once and reused", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d)
    dump <- tempfile("dump_")
    withr::local_options(giottodisk.artifact_dump = dump)
    tx <- file.path(d, "Fixture_tx_file.csv")

    first <- GiottoDisk:::.cosmx_ensure_parquet(tx)
    stamp <- file.mtime(list.files(first, full.names = TRUE, recursive = TRUE))
    expect_message(second <- GiottoDisk:::.cosmx_ensure_parquet(tx,
        verbose = TRUE), "using cached conversion")
    expect_identical(first, second)
    expect_equal(file.mtime(list.files(second, full.names = TRUE,
        recursive = TRUE)), stamp)
    expect_true(startsWith(first, dump))
})

test_that("the tx_file conversion keeps only the requested fovs", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    tx <- file.path(d, "Fixture_tx_file.csv")

    sub <- GiottoDisk:::.cosmx_ensure_parquet(tx, fovs = 2)
    expect_named(GiottoDisk:::.cosmx_tx_fov_files(sub), "fov=2")
    expect_identical(arrow::open_dataset(sub)$num_rows, 3L)

    whole <- GiottoDisk:::.cosmx_ensure_parquet(tx)
    expect_false(identical(sub, whole))
    expect_named(GiottoDisk:::.cosmx_tx_fov_files(whole), c("fov=1", "fov=2"))
})

test_that("a cached whole-file conversion serves a fov subset", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    tx <- file.path(d, "Fixture_tx_file.csv")

    whole <- GiottoDisk:::.cosmx_ensure_parquet(tx)
    expect_message(sub <- GiottoDisk:::.cosmx_ensure_parquet(tx, fovs = 2,
        verbose = TRUE), "using cached conversion")
    expect_identical(sub, whole)
})

test_that("load_transcripts restricts to the reader's fovs", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    r <- suppressWarnings(importCosMxDisk(d, backend = p, version = "v6",
        fovs = 2))
    tx <- storeRead(r$load_transcripts(output = "store", verbose = FALSE),
        output = "tibble")
    expect_setequal(unique(tx$fov), 2L)
    expect_equal(nrow(tx), 3L)
})

test_that("load_transcripts stops when no requested fov is in the tx_file", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d)
    dump <- tempfile("dump_")
    withr::local_options(giottodisk.artifact_dump = dump)
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    r <- suppressWarnings(importCosMxDisk(d, backend = p, version = "v6",
        fovs = 99))
    expect_error(r$load_transcripts(output = "store", verbose = FALSE),
        "no transcripts in Fixture_tx_file.csv for fovs 99", fixed = TRUE)
    expect_length(list.files(file.path(dump, "cosmx_cache")), 0L)
})

test_that("RNA read only as transcripts keeps the cells of the RNA metadata", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    .mk_cosmx_tx(d, n_blank = 10L)
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    w <- capture_warnings(g <- suppressMessages(
        importCosMxDisk(d, backend = p, version = "v6")$create_gobject(
            load_expression = FALSE, load_transcripts = TRUE,
            verbose = FALSE)))
    meta <- data.table::fread(file.path(d, "Fixture_metadata_file.csv"))
    expect_setequal(GiottoClass::spatIDs(g), setdiff(meta$cell, "c_1_2_3"))
    expect_true(any(grepl("c_1_2_4", w)))
})

test_that("transcripts stream into tile partitions within each FOV", {
    .cosmx_skip()
    withr::local_options(giottodisk.artifact_dump = tempfile("dump_"))
    d <- withr::local_tempdir()
    withr::local_seed(5)
    n <- 3000L
    tx <- data.table::data.table(fov = rep(1:2, each = n), cell_ID = 0L,
        cell = "c_1_1_0", x_local_px = 1L, y_local_px = 1L,
        x_global_px = round(stats::runif(2L * n, 0, 4000)) +
            rep(c(0, 5000), each = n),
        y_global_px = round(stats::runif(2L * n, 0, 4000)), z = 0L,
        target = sample(c("GENEA", "GENEB"), 2L * n, TRUE), CellComp = "")
    f <- file.path(d, "Spread_tx_file.csv")
    data.table::fwrite(tx, f, scipen = 100L)
    path <- GiottoDisk:::.cosmx_ensure_parquet(f)
    src <- gDirSource(path = withr::local_tempdir())
    st <- sourceWrite(src, GiottoDisk:::cosmxTxInput(path),
        store_type = "parquetGeomTile", threshold = 500, workers = 1L,
        window_rows = 700L, buffer_rows = 900L)
    expect_s4_class(st, "parquetGeomTileStore")

    df <- as.data.frame(dplyr::collect(storeRead(st, omit_internals = FALSE)))
    expect_identical(nrow(df), 2L * n)
    expect_identical(names(df)[5:6], c("feat_ID", "fov"))
    nr <- st@tiles@metadata$n_records
    expect_identical(length(nr), 18L) # s = ceiling(sqrt(3000 / 500)) per FOV
    expect_lt(max(nr) / min(nr), 1.5)
    expect_true(all(tapply(df$fov, df$tile_index,
        function(x) length(unique(x))) == 1L))
    # row_index contiguous per tile, every point inside its tile bounds
    by_tile <- split(df$row_index, df$tile_index)
    expect_true(all(vapply(by_tile, function(r) {
        identical(sort(r), seq_along(r))
    }, logical(1L))))
    b <- st@tiles@bounds[df$tile_index, , drop = FALSE]
    expect_true(all(df$x_index >= b[, 1L] & df$x_index <= b[, 2L] &
        df$y_index >= b[, 3L] & df$y_index <= b[, 4L]))

    # crop prunes tiles and returns exactly the points inside
    e <- terra::ext(st)
    q <- terra::ext(e$xmin, e$xmin + (e$xmax - e$xmin) / 3,
        e$ymin, e$ymin + (e$ymax - e$ymin) / 3)
    cr <- crop(st, q)
    expect_gt(length(cr@tile_filter), 0L)
    expect_lt(length(cr@tile_filter), 18L)
    expect_identical(nrow(dplyr::collect(storeRead(cr))), sum(
        df$x_index >= q$xmin & df$x_index <= q$xmax &
            df$y_index >= q$ymin & df$y_index <= q$ymax))

    # the same store from parallel workers, and the FOV partitions
    st2 <- sourceWrite(src, GiottoDisk:::cosmxTxInput(path),
        store_type = "parquetGeomTile", threshold = 500, workers = 2L,
        window_rows = 700L, buffer_rows = 900L)
    expect_identical(st2@tiles@metadata$n_records, nr)
    expect_named(GiottoDisk:::.cosmx_tx_fov_files(path), c("fov=1", "fov=2"))
})

# signature parity with the in-memory reader ####

test_that("create_gobject accepts every argument of the in-memory reader", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    mem <- names(formals(
        suppressWarnings(Giotto::importCosMx(d))$create_gobject))
    dsk <- names(formals(suppressWarnings(
        importCosMxDisk(d, backend = p))$create_gobject))
    expect_length(setdiff(mem, dsk), 0L)
    # same order, so positional calls mean the same thing on both readers
    expect_identical(dsk[seq_along(mem)], mem)
})

test_that("image folders that are not found are skipped with a warning", {
    .cosmx_skip()
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    expect_warning(g <- .cosmx_obj(d), "no composite, overlay image folder")
    expect_length(GiottoClass::list_images_names(g), 0L)
})

test_that("createGiottoCosMxObject(backend =) passes one argument list", {
    .cosmx_skip()
    skip_if_not("backend" %in% names(formals(Giotto::createGiottoCosMxObject)))
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    p <- tempfile("cosmx_proj_")
    dir.create(p)
    g <- suppressWarnings(suppressMessages(Giotto::createGiottoCosMxObject(d,
        backend = p, version = "v6", poly_pref = "csv",
        load_expression = TRUE, load_transcripts = FALSE,
        feat_type = c("rna", "negprobes", "falsecode"),
        split_keyword = list("^Negative", "^SystemControl"),
        verbose = FALSE)))
    expect_length(GiottoClass::spatIDs(g), 302L)
    expect_false(is.null(g@source))
})

test_that("composite images load and sit on their FOVs", {
    .cosmx_skip()
    skip_if_not("JPEG" %in% terra::gdal(drivers = TRUE)$name)
    skip_if_not(exists(".cosmx_file_fov_fmt", envir = asNamespace("Giotto")))
    d <- .mk_cosmx_disk_dir(n_fov1 = 300L)
    # AtoMx names images with 5-digit FOV numbers
    dir.create(file.path(d, "CellComposite"))
    for (f in 1:2) {
        r <- terra::rast(nrows = 64, ncols = 64, nlyrs = 3, vals = 128)
        terra::writeRaster(r, file.path(d, "CellComposite",
            sprintf("CellComposite_F%05d.jpg", f)), filetype = "JPEG",
            datatype = "INT1U")
    }
    g <- suppressWarnings(.cosmx_obj(d,
        load_images = list(composite = "composite")))
    expect_setequal(GiottoClass::list_images_names(g),
                    c("composite_fov001", "composite_fov002"))
})
