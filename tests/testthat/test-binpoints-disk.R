# Store-backed giottoBinPoints: 2 um bins on disk, aggregated into polygons. Ground truth is
# the fixture's 2 um matrix summed over the bins inside each polygon.

skip_if_not_installed("Giotto")
skip_if_not_installed("hdf5r")
skip_if_not_installed("tilework")
skip_if_not_installed("duckdb")

.q <- function(x) suppressWarnings(suppressMessages(x))

# rectangle polygons with their edges between bin centres
.bp_rects <- function(rects) {
    wkt <- sprintf("POLYGON ((%1$s %3$s, %2$s %3$s, %2$s %4$s, %1$s %4$s, %1$s %3$s))",
        rects$xmin, rects$xmax, rects$ymin, rects$ymax)
    sv <- terra::vect(wkt)
    sv$poly_ID <- rects$poly_ID
    sv
}

test_that("disk bin points sum the bins inside each polygon", {
    fx <- .write_visiumhd_fixture()
    withr::local_options(list(giottodisk.dgc_max_rows = Inf,
                              giottodisk.dgc_max_cols = Inf,
                              giottodisk.spatial_query_engine = "duckdb"))
    proj <- withr::local_tempdir()
    g <- .q(importVisiumHDDisk(file.path(fx$root, "binned_outputs"),
        backend = proj, bin = 2)$create_gobject(load_image = FALSE,
                                                verbose = FALSE))
    pe <- GiottoClass::getExpression(g, spat_unit = "bin002",
                                     output = "exprObj")[]
    sl <- GiottoClass::getSpatialLocations(g, spat_unit = "bin002",
                                           output = "data.table")
    bp <- .q(.binpoints_disk(pe, sl, gDirSource(path = proj)))
    expect_s4_class(bp, "giottoBinPoints")
    expect_true(.gbp_store_backed(bp))
    expect_identical(featIDs(bp), pe@feat_ids)
    # bins with counts: a scan of the store agrees with its cached marginals
    rows <- seq_len(pe@n_cells)
    no_stats <- pe
    no_stats@stats <- list()
    expect_identical(.pe_rows_with_counts(no_stats, rows),
                     .pe_rows_with_counts(pe, rows))
    # only bins with counts
    expect_equal(nrow(bp), sum(Matrix::colSums(fx$m2[, sl$cell_ID]) > 0))

    # two overlapping rectangles and one apart; edges on even coordinates
    r <- lapply(sl[, c("x_index", "y_index")], function(v) floor(range(v)))
    mid <- function(v, f) 2 * round((v[1] + f * diff(v)) / 2)
    rects <- data.frame(
        poly_ID = c("a", "b", "c"),
        xmin = c(mid(r$x_index, 0), mid(r$x_index, 0.3), mid(r$x_index, 0.7)),
        xmax = c(mid(r$x_index, 0.5), mid(r$x_index, 0.6),
                 mid(r$x_index, 1) + 2),
        ymin = c(mid(r$y_index, 0), mid(r$y_index, 0.2), mid(r$y_index, 0)),
        ymax = c(mid(r$y_index, 0.6), mid(r$y_index, 0.8), mid(r$y_index, 0.4))
    )
    g <- .q(GiottoClass::setPolygonInfo(g,
        GiottoClass::createGiottoPolygon(.bp_rects(rects), name = "cell")))
    g <- GiottoClass::setFeatureInfo(g, bp, feat_type = "rna",
                                     verbose = FALSE)
    expect_s4_class(GiottoClass::getFeatureInfo(g, feat_type = "rna",
        return_giottoPoints = TRUE), "giottoBinPoints")
    expect_true(.gbp_store_backed(GiottoClass::getFeatureInfo(g, feat_type = "rna",
        return_giottoPoints = TRUE)))

    g <- .q(GiottoClass::calculateOverlap(g, spat_info = "cell",
                                          feat_info = "rna"))
    g <- .q(GiottoClass::overlapToMatrix(g, poly_info = "cell",
                                         feat_info = "rna", name = "raw"))
    got <- storeRead(GiottoClass::getExpression(g, spat_unit = "cell",
        feat_type = "rna", output = "exprObj")[], output = "dgcmatrix")

    m2 <- fx$m2[pe@feat_ids, ]
    inside <- function(k) {
        sl$cell_ID[sl$x_index > rects$xmin[k] & sl$x_index < rects$xmax[k] &
                   sl$y_index > rects$ymin[k] & sl$y_index < rects$ymax[k]]
    }
    exp <- vapply(seq_len(nrow(rects)), function(k) {
        Matrix::rowSums(m2[, inside(k), drop = FALSE])
    }, numeric(nrow(m2)))
    dimnames(exp) <- list(rownames(m2), rects$poly_ID)
    expect_true(all(lengths(lapply(seq_len(3), inside)) > 0L))
    expect_gt(length(intersect(inside(1), inside(2))), 0L)
    expect_identical(colnames(got), rects$poly_ID)
    expect_equal(as.matrix(got[rownames(exp), ]), exp)
})

test_that("disk bin points take the bin size", {
    fx <- .write_visiumhd_fixture()
    withr::local_options(list(tilework.warn_sequential = FALSE))
    b8 <- file.path(fx$root, "binned_outputs", "square_008um")
    bp <- .q(importVisiumHDDisk(file.path(fx$root, "binned_outputs"),
        backend = withr::local_tempdir(), bin = 8)$load_transcripts(
        bin = 8, expr_path = b8, tissue_positions_path = b8,
        scalefactors_path = b8, verbose = FALSE))[[1L]]
    expect_s4_class(bp, "giottoBinPoints")
    expect_true(.gbp_store_backed(bp))
    expect_equal(nrow(bp), sum(Matrix::colSums(fx$m8) > 0))
    tot <- dplyr::collect(dplyr::summarise(storeRead(bp@counts),
                                           x = sum(value)))$x
    expect_equal(tot, sum(fx$m8))
})

test_that("a crop view and feature selection narrow disk bin points", {
    fx <- .write_visiumhd_fixture()
    withr::local_options(list(tilework.warn_sequential = FALSE))
    proj <- withr::local_tempdir()
    g <- .q(importVisiumHDDisk(file.path(fx$root, "binned_outputs"),
        backend = proj, bin = 2)$create_gobject(load_transcripts = TRUE,
                                                load_image = FALSE,
                                                verbose = FALSE))
    sl <- GiottoClass::getSpatialLocations(g, spat_unit = "bin002",
                                           output = "data.table")
    r <- lapply(sl[, c("x_index", "y_index")], range)
    e <- terra::ext(r$x_index[1] - 0.5, mean(r$x_index), r$y_index[1] - 0.5,
                    mean(r$y_index))
    feats <- rownames(fx$m2)[1:2]
    g <- GiottoClass::crop(g, e, geom = "poly", view = "roi")
    got <- GiottoClass::combineFeatureData(g, feat_type = "rna",
        spat_unit = NULL, sel_feats = list(rna = feats), view = "roi")[[1]]

    inside <- sl[x_index >= e$xmin & x_index <= e$xmax &
                 y_index >= e$ymin & y_index <= e$ymax]
    m <- Matrix::summary(fx$m2[feats, inside$cell_ID, drop = FALSE])
    exp <- data.table::data.table(feat_ID = feats[m$i], count = m$x,
        x = inside$x_index[m$j], y = inside$y_index[m$j])
    key <- function(d) {
        d <- d[, list(feat_ID, count = as.numeric(count), x, y)]
        data.table::setorder(d, feat_ID, x, y)[]
    }
    expect_gt(nrow(exp), 0L)
    expect_equal(key(got), key(exp), ignore_attr = TRUE)
})

test_that("subsetGiotto() narrows disk bin points by feature and extent", {
    fx <- .write_visiumhd_fixture()
    withr::local_options(list(tilework.warn_sequential = FALSE))
    g <- .q(importVisiumHDDisk(file.path(fx$root, "binned_outputs"),
        backend = withr::local_tempdir(), bin = 2)$create_gobject(
        load_transcripts = TRUE, load_image = FALSE, verbose = FALSE))
    bp <- GiottoClass::getFeatureInfo(g, return_giottoPoints = TRUE)
    e <- terra::ext(bp)
    xmid <- mean(c(e$xmin, e$xmax))
    feats <- featIDs(bp)[1:2]
    g2 <- .q(GiottoClass::subsetGiotto(g, spat_unit = "bin002",
        feat_ids = feats))
    g2 <- .q(GiottoClass::subsetGiottoLocs(g2, spat_unit = "bin002",
        x_max = xmid))
    bp2 <- GiottoClass::getFeatureInfo(g2, return_giottoPoints = TRUE)
    expect_s4_class(bp2, "giottoBinPoints")
    expect_true(.gbp_store_backed(bp2))
    d <- data.table::as.data.table(bp2)
    expect_setequal(unique(d$feat_ID), intersect(feats, unique(d$feat_ID)))
    expect_true(all(d$feat_ID %in% feats))
    expect_true(all(d$x <= xmid))
})

test_that("area bins on disk match memory in every engine, ties included", {
    fx <- .write_visiumhd_fixture()
    withr::local_options(list(giottodisk.dgc_max_rows = Inf,
                              giottodisk.dgc_max_cols = Inf))
    proj <- withr::local_tempdir()
    g <- .q(importVisiumHDDisk(file.path(fx$root, "binned_outputs"),
        backend = proj, bin = 2)$create_gobject(load_image = FALSE,
                                                verbose = FALSE))
    pe <- GiottoClass::getExpression(g, spat_unit = "bin002",
                                     output = "exprObj")[]
    sl <- GiottoClass::getSpatialLocations(g, spat_unit = "bin002",
                                           output = "data.table")
    ux <- sort(unique(sl$x_index))
    w <- stats::median(diff(ux))   # the grid's bin width
    bp <- .q(.binpoints_disk(pe, sl, gDirSource(path = proj),
        bin_width = w, bin_overlap = "area"))
    expect_identical(bp@bin_overlap, "area")
    mem <- GiottoClass::createGiottoBinPoints(
        GiottoClass::createExprObj(fx$m2[pe@feat_ids, sl$cell_ID]),
        GiottoClass::createSpatLocsObj(
            sl[, c("x_index", "y_index", "cell_ID")]),
        bin_width = w, bin_overlap = "area")
    plain <- function(d) {
        d <- data.table::setorder(d[, c("bin_ID", "feat_ID", "count")],
            bin_ID, feat_ID)
        lapply(d, as.vector)
    }
    expect_identical(plain(binPointsTable(bp, bin_id = TRUE)),
        plain(data.table::as.data.table(mem, bin_id = TRUE)))

    # "b" before "a"; their shared edge runs through a column of bin centres,
    # whose squares split in equal halves: ties go to "a"
    e <- ux[ceiling(length(ux) / 2)]
    yr <- range(sl$y_index)
    rects <- data.frame(poly_ID = c("b", "a"),
        xmin = c(e, min(ux) + 0.3 * w), xmax = c(max(ux) - 0.3 * w, e),
        ymin = yr[1] + 0.3 * w, ymax = yr[2] - 0.7 * w)
    gp <- GiottoClass::createGiottoPolygon(.bp_rects(rects), name = "cell")
    want <- GiottoClass::binOverlaps(GiottoClass::calculateOverlap(gp, mem),
        mem)
    expect_false(anyDuplicated(want$bin_ID) > 0L)
    on_edge <- sl$cell_ID[sl$x_index == e]
    tied <- want[bin_ID %in% on_edge, poly_ID]
    expect_gt(length(tied), 0L)
    expect_true(all(tied == "a"))
    g <- .q(GiottoClass::setPolygonInfo(g, gp))
    sp <- GiottoClass::getPolygonInfo(g, name = "cell",
        return_giottoPolygon = TRUE)[]
    key <- function(d) as.list(data.table::setorder(
        data.table::as.data.table(d), bin_ID, poly_ID))
    engines <- c("terra", "duckdb",
        if (requireNamespace("sedonadb", quietly = TRUE)) "sedona")
    for (eng in engines) {
        od <- .q(calculateOverlap(sp, bp, engine = eng))   # the slot's rule
        expect_identical(key(binOverlapsTable(od)), key(want), label = eng)
    }
})
