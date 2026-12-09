# Adopting images into a gDirSource vault. The image is its @file_path.
# GiottoClass reads a JPEG-2000 TIFF through a VRT under tempdir() (GiottoClass
# adr/0005), so terra::sources() names the VRT, not the image.

# a JPEG-2000 giottoLargeImage over a private copy of the GiottoClass fixture,
# so a test can delete the original
.jp2k_image <- function(name = "jp2k") {
    fx <- system.file("extdata", "toy_jp2k.ome.tif", package = "GiottoClass")
    if (!nzchar(fx)) testthat::skip("GiottoClass JPEG-2000 fixture not found")
    d <- tempfile("jp2k_")
    dir.create(d)
    f <- file.path(d, basename(fx))
    file.copy(fx, f)
    img <- GiottoClass::createGiottoLargeImage(f, name = name, verbose = FALSE)
    if (!grepl("\\.vrt$", terra::sources(img@raster_object))) {
        testthat::skip("GiottoClass does not read JPEG-2000 through a VRT")
    }
    img
}

.img_src <- function() {
    td <- tempfile("imgsrc_")
    list(td = td, src = gDirSource(td))
}

.img_uid <- function(img) basename(dirname(img@file_path))

describe("sourceAdopt(gDirSource, giottoLargeImage)", {
    it("copies the JPEG-2000 file, not the VRT it is read through", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        img <- .jp2k_image()
        orig <- img@file_path

        out <- sourceAdopt(x$src, img)
        expect_true(startsWith(normalizePath(out@file_path),
            normalizePath(.gdsrc_vault_dir(x$td))))
        expect_identical(unname(tools::md5sum(out@file_path)),
            unname(tools::md5sum(orig)))
        expect_identical(unname(terra::values(out@raster_object)),
            unname(terra::values(img@raster_object)))
    })

    it("leaves an image that reads after the original is gone", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        img <- .jp2k_image()
        vals <- unname(terra::values(img@raster_object))

        out <- sourceAdopt(x$src, img)
        unlink(dirname(img@file_path), recursive = TRUE)
        out <- GiottoClass::reconnect(out)
        expect_identical(unname(terra::values(out@raster_object)), vals)
    })

    it("is seen by sourceContains, so a second adopt copies nothing", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        img <- .jp2k_image()
        expect_false(sourceContains(x$src, img))

        out <- sourceAdopt(x$src, img)
        expect_true(sourceContains(x$src, out))
        n_vault <- length(list.dirs(.gdsrc_vault_dir(x$td),
            recursive = FALSE))
        again <- sourceAdopt(x$src, out)
        expect_identical(again@file_path, out@file_path)
        expect_length(list.dirs(.gdsrc_vault_dir(x$td), recursive = FALSE),
            n_vault)
    })

    it("records a content fingerprint, not a per-object hash", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        a <- sourceAdopt(x$src, .jp2k_image("a"))
        tif <- system.file("extdata", "toy_intensity.tif",
            package = "GiottoClass")
        skip_if_not(nzchar(tif))
        b <- sourceAdopt(x$src,
            GiottoClass::createGiottoLargeImage(tif, verbose = FALSE))

        ha <- x$src[.img_uid(a), "hash"]
        expect_identical(ha, GiottoClass::fingerprint_data(a@raster_object))
        expect_false(identical(ha, x$src[.img_uid(b), "hash"]))
    })

    it("refuses an image whose @file_path is a VRT", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        d <- tempfile("mosaic_")
        dir.create(d)
        on.exit(unlink(d, recursive = TRUE), add = TRUE)
        tiles <- file.path(d, c("t1.tif", "t2.tif"))
        terra::writeRaster(terra::rast(nrows = 10, ncols = 10,
            xmin = 0, xmax = 10, ymin = 0, ymax = 10, vals = 1), tiles[[1L]])
        terra::writeRaster(terra::rast(nrows = 10, ncols = 10,
            xmin = 10, xmax = 20, ymin = 0, ymax = 10, vals = 2), tiles[[2L]])
        v <- file.path(d, "mosaic.vrt")
        terra::vrt(tiles, filename = v)
        img <- GiottoClass::createGiottoLargeImage(v, name = "mosaic",
            verbose = FALSE)

        expect_error(sourceAdopt(x$src, img), "VRT as its @file_path")
        expect_length(list.dirs(.gdsrc_vault_dir(x$td), recursive = FALSE), 0L)
    })

    it("adopts the raster of an image made from a SpatRaster", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        r <- terra::rast(nrows = 10, ncols = 10, vals = seq_len(100))
        img <- GiottoClass::createGiottoLargeImage(r, verbose = FALSE)
        expect_null(img@file_path)

        out <- sourceAdopt(x$src, img)
        expect_true(sourceContains(x$src, out))
        expect_identical(unname(terra::values(out@raster_object)),
            unname(terra::values(img@raster_object)))
    })
})

describe("sourceAdopt(gDirSource, SpatRaster)", {
    it("refuses a raster read through a VRT", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        img <- .jp2k_image()
        expect_error(sourceAdopt(x$src, img@raster_object), "VRT")
        expect_length(list.dirs(.gdsrc_vault_dir(x$td), recursive = FALSE), 0L)
    })
})

describe("snapshotSave with a JPEG-2000 image", {
    skip_if_not_installed("GiottoData")
    g0 <- GiottoUtils::gwith_options(list(giotto.use_conda = FALSE),
        GiottoData::loadGiottoMini("visium", verbose = FALSE)
    )

    it("copies the image into the vault when exporting", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        g <- g0
        g@source <- x$src
        img <- .jp2k_image()
        g <- GiottoClass::setGiotto(g, img, verbose = FALSE)

        g <- snapshotSave(x$src, g, name = "v1", verbose = FALSE)
        out <- GiottoClass::getGiottoImage(g, name = "jp2k")
        expect_identical(unname(tools::md5sum(out@file_path)),
            unname(tools::md5sum(img@file_path)))
        expect_true(.img_uid(out) %in% .ss_gdsrc_detect_uid_images(g))
        expect_true(.snap_tag(x$td, "v1") %in%
            unlist(x$src[.img_uid(out), "giottosave"]))
    })

    it("keeps a reference to the original when not exporting", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        g <- g0
        g@source <- x$src
        img <- .jp2k_image()
        g <- GiottoClass::setGiotto(g, img, verbose = FALSE)

        g <- snapshotSave(x$src, g, name = "v1", export_image = FALSE,
            verbose = FALSE)
        out <- GiottoClass::getGiottoImage(g, name = "jp2k")
        expect_identical(out@file_path, img@file_path)
        expect_false(sourceContains(x$src, out))
    })
})

# ---- images written straight into the vault ------------------------------
# A writer that knows its object (Giotto's processImages() on a disk-backed
# object) writes into getArtifactDumpDir(src), one directory per image;
# adoption then only registers it (vault-resident adoption).

.vault_tif <- function(src, id = "img_a") {
    d <- file.path(getArtifactDumpDir(src), id)
    dir.create(d, recursive = TRUE)
    r <- terra::rast(nrows = 20, ncols = 30, nlyrs = 2,
        extent = c(0, 30, 0, 20), vals = seq_len(1200))
    names(r) <- c("a", "b")
    f <- file.path(d, "img.tif")
    terra::writeRaster(r, f, datatype = "INT2U", NAflag = NA)
    f
}

.vault_vrt <- function(src, id = "img_tiles") {
    d <- file.path(getArtifactDumpDir(src), id)
    dir.create(file.path(d, "img_tiles"), recursive = TRUE)
    tiles <- vapply(1:2, function(i) {
        r <- terra::rast(nrows = 10, ncols = 10, nlyrs = 1,
            extent = c((i - 1) * 10, i * 10, 0, 10), vals = i * (1:100))
        f <- file.path(d, "img_tiles", sprintf("t_%d.tif", i))
        terra::writeRaster(r, f, datatype = "INT2U", NAflag = NA)
        f
    }, character(1L))
    v <- file.path(d, "img.vrt")
    terra::vrt(tiles, filename = v, overwrite = TRUE)
    v
}

describe("images written into the vault", {
    it("getArtifactDumpDir(src) names the vault and sets nothing", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        before <- getArtifactDumpDir()
        expect_identical(getArtifactDumpDir(x$src), .gdsrc_vault_dir(x$src@path))
        expect_identical(getArtifactDumpDir(), before)
    })

    it("are registered in place by sourceAdopt, once", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        f <- .vault_tif(x$src)
        img <- GiottoClass::createGiottoLargeImage(f, name = "a",
            use_rast_ext = TRUE, verbose = FALSE)
        expect_true(sourceContains(x$src, img))
        expect_null(x$src["img_a"])

        out <- sourceAdopt(x$src, img)
        expect_identical(out@file_path, img@file_path)
        expect_identical(unlist(x$src["img_a", "store"]), "IMAGE")
        n <- length(x$src[, "store"])
        sourceAdopt(x$src, out)
        expect_length(x$src[, "store"], n)
    })

    it("treat a VRT and its tiles as one artifact", {
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        v <- .vault_vrt(x$src)
        img <- GiottoClass::createGiottoLargeImage(v, name = "t",
            use_rast_ext = TRUE, verbose = FALSE)
        out <- sourceAdopt(x$src, img)
        expect_identical(out@file_path, img@file_path)
        expect_identical(unlist(x$src["img_tiles", "store"]), "IMAGE")
        # tile paths are relative to the VRT: the project can move
        expect_true(any(grepl('relativeToVRT="1"', readLines(v))))
    })

    it("survive a snapshot round trip; unsaved ones are pruned", {
        skip_if_not_installed("GiottoData")
        x <- .img_src()
        on.exit(unlink(x$td, recursive = TRUE), add = TRUE)
        g <- GiottoData::loadGiottoMini("visium", verbose = FALSE)
        g@source <- x$src
        kept <- GiottoClass::createGiottoLargeImage(.vault_vrt(x$src, "keep"),
            name = "kept", use_rast_ext = TRUE, verbose = FALSE)
        g <- GiottoClass::setGiotto(g, kept, verbose = FALSE)
        snapshotSave(x$src, g, name = "s1", verbose = FALSE)
        expect_identical(unlist(x$src["keep", "store"]), "IMAGE")

        # written and registered, but never part of a saved object
        lost <- sourceAdopt(x$src, GiottoClass::createGiottoLargeImage(
            .vault_tif(x$src, "lost"), name = "lost", use_rast_ext = TRUE,
            verbose = FALSE))
        suppressMessages(sourcePrune(x$src, grace = FALSE))
        expect_false(dir.exists(file.path(.gdsrc_vault_dir(x$td), "lost")))
        expect_true(dir.exists(file.path(.gdsrc_vault_dir(x$td), "keep")))

        g2 <- suppressMessages(suppressWarnings(snapshotLoad(x$src)))
        # (snapshotLoad leaves image pointers to be reconnected)
        img2 <- GiottoClass::reconnect(
            GiottoClass::getGiottoImage(g2, name = "kept"))
        expect_identical(unname(terra::values(img2@raster_object)),
            unname(terra::values(kept@raster_object)))
    })
})
