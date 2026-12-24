#' @name snapshotSave
#' @title Write Giotto Snapshot
#' @description
#' Register a gobject snapshot into the source
#' @param src `gsource` object. Used to provide default save locations
#' and save formats for a managed Giotto backend.
#' @param x `giotto` object to write
#' @param method `character`, `"auto"` (default), `"qs2"` or `"rds"`.
#'   `"auto"` writes `qs2` when the qs2 package is installed and RDS
#'   otherwise. `qs2` writes and reads several times faster, on
#'   `getOption("giottodisk.snapshot_threads")` threads (by default up to 8).
#' @param method_params `list` (optional) list of additional named params for
#'   save method.
#' @param overwrite `logical` (default = FALSE). Whether to overwrite if a
#'   snapshot of the same name exists.
#' @param keep `logical` (default = TRUE). Whether the snapshot is to be kept
#'   long-term. A tool saving working states it may clean up later saves
#'   them with `FALSE`. Change it later with [snapshotMetadata()].
#' @param creator `character`. Who made the snapshot: `"user"` (default), or
#'   the package that saved it.
#' @param session `character` (optional). Id of the session that saved it.
#' @param parents `character` (optional). Tags of the snapshots this one was
#'   made from, the main line first (see [snapshotInfo()]). By default, the
#'   snapshots `x` was last loaded from or saved as (`@versions$snapshot`):
#'   one, or several for an object combined from others.
#' @param description `character` (optional) free text.
#' @param labels `character` (optional) labels.
#' @param extra named `list` (optional) of fields for the package that
#'   saved the snapshot.
#' @param verbose verbosity
#' @param ... additional params to pass (none implemented)
#' @details What the save records about itself (all but the object) is
#'   written beside it as `snapshot.json` and listed by [snapshotInfo()].
#' @returns the modified gobject (invisible): data adopted into the project,
#'   and `@versions$snapshot` set to the new snapshot's tag, so the next
#'   save records this one as its parent. Save as `g <- snapshotSave(src,
#'   g)`. `snapshotSave(gDirSource, giottoMulti)` captures each child's so the
#'   multi-level object sees post-adoption file handles.
#' @section giottoMulti:
#'   Each sample with a source is saved as its own snapshot,
#'   `<name>_<sample>`, in its own project, and the multi's snapshot holds the
#'   multi without those samples; [snapshotLoad()] reads them back from their
#'   snapshots. A sample held in memory stays in the multi's snapshot.
#'   [snapshotDelete()] on the multi deletes its sample snapshots, and refuses
#'   to delete a sample snapshot that a multi in the same project still holds.
NULL

#' @rdname snapshotSave
#' @param export_image `logical` (default = TRUE) Whether to make a copy of
#'   external images in the project directory
#' @export
setMethod("snapshotSave", signature("gDirSource", "giotto"), function(src, x,
    name = format(Sys.time(), "%Y%m%d_giottosave"),
    method = c("auto", "qs2", "rds"),
    method_params = list(),
    overwrite = FALSE,
    export_image = TRUE,
    keep = TRUE,
    creator = "user",
    session = NULL,
    parents = NULL,
    description = NULL,
    labels = NULL,
    extra = NULL,
    verbose = NULL,
    ...) {
    method <- .snapshot_method(method)
    checkmate::assert_list(method_params)
    checkmate::assert_flag(overwrite)
    .adopt_session_reset()
      
    p <- x@source@path
    vmsg(.v = verbose, "[GiottoDisk] Saving giotto...")
    print_list(list(
        backend = sprintf("`%s`", class(src)),
        path = p
    ), pre = "  ")
    .gdsrc_check_schema(p, site = "[snapshotSave]")
    gsdir <- .gdsrc_giottosave_dir(p)
    if (!dir.exists(gsdir)) dir.create(gsdir, recursive = TRUE)
    if (!methods::hasArg(name)) {
        name <- .ss_gdsrc_find_autoname(gsdir, name)
    }
    .gdsrc_assert_snapshot_name(name)
    if (name %in% .gdsrc_snapshot_names(gsdir) && !overwrite) {
       stop("[snapshotSave] giotto snapshot of this name already exists.\n",
          "Change 'name' or set 'overwrite = TRUE'", call. = FALSE)
    }
    # the tag is minted before adoption, which records it on what it adopts
    tag <- .gdsrc_snapshot_tag(name)
    # the snapshots this object last passed are the new one's parents,
    # unless the caller names them
    info <- .ss_gdsrc_info(name = name, tag = tag, keep = keep,
        creator = creator, session = session,
        object = GiottoClass::objUID(x),
        parents = parents %||% .gdsrc_obj_snapshot(x),
        description = description, labels = labels, extra = extra)
  
    vmsg(.v = verbose, "[GiottoDisk] checking images...")
    x <- .ss_gdsrc_register_external_images(x,
        giottosave = tag,
        export_image = export_image,
        verbose = verbose
    )

    vmsg(.v = verbose, "[GiottoDisk] checking expression values...")
    x <- .ss_gdsrc_register_external_expr(x,
        giottosave = tag,
        verbose = verbose
    )

    vmsg(.v = verbose, "[GiottoDisk] checking spatial stores...")
    x <- .ss_gdsrc_register_external_geom(x,
        giottosave = tag,
        verbose = verbose
    )

    vmsg(.v = verbose, "[GiottoDisk] checking overlap stores...")
    x <- .ss_gdsrc_register_external_overlap(x,
        giottosave = tag,
        verbose = verbose
    )

    vmsg(.v = verbose, "[GiottoDisk] checking network stores...")
    x <- .ss_gdsrc_register_external_network(x,
        giottosave = tag,
        verbose = verbose
    )
  
    # tagging --------------------------------------------------- #
    # Queued before the folder exists: a tag protects nothing until its
    # folder is in place, so a save cut short leaves only dead tags, and the
    # folder never appears ahead of its tags (adr/0023).
    vmsg(.v = verbose, "[GiottoDisk] tagging snapshot artifacts...")
    .gdsrc_json_add_tags(src@path, uid = .ss_gdsrc_detect_uid(x), tag = tag)

    vmsg(.v = verbose, "[GiottoDisk] writing snapshot")
    .gdsrc_obj_snapshot(x) <- tag
    .ss_gdsrc_write_snapshot(x, gsdir = gsdir, tag = tag,
        method = method, method_params = method_params, info = info
    )

    # an overwrite: older snapshots of this name go once this one is in place
    .ss_gdsrc_drop_older(gsdir, name = name, keep = tag)

    vmsg(.v = verbose, "[GiottoDisk] done")
    invisible(x)
})
#' @rdname snapshotSave
#' @export
setMethod("snapshotSave", signature("gDirSource", "giottoMulti"), function(src, x,
    name = format(Sys.time(), "%Y%m%d_giottosave"),
    method = c("auto", "qs2", "rds"),
    method_params = list(),
    overwrite = FALSE,
    export_image = TRUE,
    keep = TRUE,
    creator = "user",
    session = NULL,
    parents = NULL,
    description = NULL,
    labels = NULL,
    extra = NULL,
    verbose = NULL,
    ...) {
    method <- .snapshot_method(method)
    checkmate::assert_list(method_params)
    checkmate::assert_flag(overwrite)
    .adopt_session_reset()

    p <- x@source@path
    vmsg(.v = verbose, "[GiottoDisk] Saving giottoMulti...")
    print_list(list(
        backend  = sprintf("`%s`", class(src)),
        path     = p,
        children = length(x@objects)
    ), pre = "  ")

    .gdsrc_check_schema(p, site = "[snapshotSave]")
    gsdir <- .gdsrc_giottosave_dir(p)
    if (!dir.exists(gsdir)) dir.create(gsdir, recursive = TRUE)
    if (!methods::hasArg(name)) {
        name <- .ss_gdsrc_find_autoname(gsdir, name)
    }
    .gdsrc_assert_snapshot_name(name)
    if (name %in% .gdsrc_snapshot_names(gsdir) && !overwrite) {
        stop("[snapshotSave] giottoMulti snapshot of this name already exists.\n",
            "Change 'name' or set 'overwrite = TRUE'", call. = FALSE)
    }
    # the tag is minted before adoption, which records it on what it adopts
    tag <- .gdsrc_snapshot_tag(name)
    # the snapshots this object last passed are the new one's parents,
    # unless the caller names them
    info <- .ss_gdsrc_info(name = name, tag = tag, keep = keep,
        creator = creator, session = session,
        object = GiottoClass::objUID(x),
        parents = parents %||% .gdsrc_obj_snapshot(x),
        description = description, labels = labels, extra = extra)

    # Recurse into sourced children. Per-child snapshots in each child's
    # own vault are what protect that child's artifacts from sourcePrune;
    # the multi's own .rds re-references those artifacts via embedded
    # file handles. Naming "<multi_name>_<child_name>" makes the
    # provenance visible in each child's giottosave/ listing. They are the
    # multi snapshot's members: what it holds, not what it was made from.
    members <- structure(character(), names = character())
    for (child_name in names(x@objects)) {
        child <- x@objects[[child_name]]
        if (is.null(child@source)) next
        vmsg(.v = verbose, sprintf(
            "[GiottoDisk] saving child '%s' snapshot...", child_name
        ))
        x@objects[[child_name]] <- snapshotSave(child@source, child,
            name           = paste0(name, "_", child_name),
            method         = method,
            method_params  = method_params,
            overwrite      = overwrite,
            export_image   = export_image,
            keep           = keep,
            creator        = creator,
            session        = session,
            extra          = extra,
            verbose        = verbose,
            ...
        )
        members[[child_name]] <- .gdsrc_obj_snapshot(x@objects[[child_name]])
    }
    info$members <- as.list(members)

    # Multi-level adoption — shared-domain expression slots may hold
    # in-memory matrices that need to land in the multi's vault.
    vmsg(.v = verbose, "[GiottoDisk] checking multi-level expression values...")
    x <- .ss_gdsrc_register_external_expr(x,
        giottosave = tag,
        verbose    = verbose
    )
    vmsg(.v = verbose, "[GiottoDisk] checking multi-level network stores...")
    x <- .ss_gdsrc_register_external_network(x,
        giottosave = tag,
        verbose    = verbose
    )

    # Tag multi-level artifacts only — child-level uids were tagged in
    # their respective child snapshotSave calls above, and a joint union
    # store's substores are theirs, so only what this project holds is
    # tagged here. Queued before the folder exists, as for a giotto snapshot.
    vmsg(.v = verbose, "[GiottoDisk] tagging multi-level artifacts...")
    manifest <- as.data.frame(src)
    uids <- c(.ss_gdsrc_detect_uid_matrices(x, manifest),
        .ss_gdsrc_detect_uid_networks(x))
    .gdsrc_json_add_tags(src@path, uid = intersect(uids, manifest$uid),
        tag = tag)

    # Write the multi without the children saved above: each is in its own
    # snapshot, which snapshotLoad() reads back by tag. Sidecars still
    # describe the whole multi.
    vmsg(.v = verbose, "[GiottoDisk] writing multi snapshot")
    .gdsrc_obj_snapshot(x) <- tag
    .ss_gdsrc_write_snapshot(x, gsdir = gsdir, tag = tag,
        method = method, method_params = method_params, info = info,
        stored = .gm_strip_samples(x, members)
    )

    # an overwrite: older snapshots of this name go once this one is in place
    .ss_gdsrc_drop_older(gsdir, name = name, keep = tag)

    vmsg(.v = verbose, "[GiottoDisk] done")
    invisible(x)
})




# internals ####

# copied from GiottoClass
.create_terra_spatraster <- function(image_path) {
    raster_object <- try(terra::rast(x = image_path, noflip = TRUE))
    if (inherits(raster_object, "try-error")) {
        stop(raster_object, " can not be read by terra::rast() \n")
    }
    return(raster_object)
}

# The subobjects in `slot`. `[[` on a giottoMulti selects a child, so a
# multi's own (joint) subobjects are read off the slot.
.ss_subobjects <- function(gobject, slot) {
    if (!inherits(gobject, "giottoMulti")) return(gobject[[slot]])
    leaves <- function(x) {
        if (is.null(x)) return(list())
        if (!is.list(x)) return(list(x))
        unlist(lapply(unname(x), leaves), recursive = FALSE)
    }
    leaves(methods::slot(gobject, slot))
}

.ss_gdsrc_register_external_expr <- function(gobject, giottosave, verbose = NULL) {
    src <- gobject@source
    data_list <- .ss_subobjects(gobject, "expression")
    for (x_i in data_list) {
        mat <- x_i[]
        if (!inherits(mat, "IterableMatrix")) next
        if (sourceContains(src, mat)) next

        vmsg(.v = verbose, sprintf(
            "[GiottoDisk] adopting external matrix '%s'",
            GiottoClass::objName(x_i)
        ))

        mat <- sourceAdopt(src, mat, giottosave = giottosave)
        x_i[] <- mat
        gobject <- GiottoClass::setGiotto(gobject, x_i, verbose = FALSE)
    }
    gobject
}

.ss_gdsrc_register_external_images <- function(gobject, giottosave,
    export_image = TRUE,
    verbose = NULL) {
    src <- gobject@source
    img_list <- gobject[["images"]]
    for (img in img_list) {
        if (!inherits(img, "giottoLargeImage")) next
        r <- img@raster_object
        if (is.null(r)) next
        if (sourceContains(src, img)) {
            # Already in the vault (adopted earlier, or converted at ingest).
            # Loading rebuilds the raster from @extent, which placement
            # (rescale, spatShift) does not update: record where it is now.
            e <- terra::ext(r)[]
            if (!isTRUE(all.equal(unname(as.vector(img@extent)), unname(e)))) {
                img@extent <- e
                gobject <- GiottoClass::setGiotto(gobject, img, verbose = FALSE)
            }
            next
        }
        # not exporting leaves an on-disk image where it is: @file_path keeps
        # naming it and reconnect() reopens it on load
        if (!export_image && any(nzchar(.img_source_file(img)))) next

        vmsg(.v = verbose, sprintf(
            "[GiottoDisk] processing external image '%s'",
            GiottoClass::objName(img)
        ))

        img <- sourceAdopt(src, img, giottosave = giottosave)
        gobject <- GiottoClass::setGiotto(gobject, img, verbose = FALSE)
    }
    gobject
}

.ss_gdsrc_detect_uid <- function(gobject) {
    manifest <- as.data.frame(gobject@source)
    uids <- c()
    # matrices
    uids <- c(uids, .ss_gdsrc_detect_uid_matrices(gobject, manifest))
    # points
    uids <- c(uids, .ss_gdsrc_detect_uid_spatial_points(gobject))
    # polys
    uids <- c(uids, .ss_gdsrc_detect_uid_spatial_polygons(gobject))
    # overlaps
    uids <- c(uids, .ss_gdsrc_detect_uid_overlaps(gobject))
    # networks (nn + spatial)
    uids <- c(uids, .ss_gdsrc_detect_uid_networks(gobject))
    # images
    uids <- c(uids, .ss_gdsrc_detect_uid_images(gobject))
    uids
}

# vault images only (sourceContains): one from the source dataset is never an
# artifact. Vault images are artifacts/<uid>/<file>.
.ss_gdsrc_detect_uid_images <- function(gobject) {
    src <- gobject@source
    prefix <- paste0(normalizePath(.gdsrc_vault_dir(src@path),
        mustWork = FALSE), "/")
    uids <- character()
    for (img in gobject[["images"]]) {
        if (!inherits(img, "giottoLargeImage")) next
        if (!inherits(img@raster_object, "SpatRaster") ||
            !sourceContains(src, img)) next
        f <- normalizePath(.img_source_file(img), mustWork = FALSE)
        uids <- c(uids, sub("/.*$", "", substring(f, nchar(prefix) + 1L)))
    }
    unique(uids)
}

# detect spatial store uids — uses .ss_store_uids so union stores get
# expanded to their substore uids (a union has no @uid of its own).
.ss_gdsrc_detect_uid_spatial_points <- function(gobject) {
    unlist(lapply(gobject[["feat_info"]], function(x) {
        lapply(.feat_info_stores(x), .ss_store_uids)
    }))
}

# The stores a feature info object holds: a giottoPoints' store, both stores
# of a store-backed giottoBinPoints. In-memory giottoBinPoints hold none;
# GiottoClass saves them itself.
.feat_info_stores <- function(x) {
    if (inherits(x, "giottoBinPoints")) {
        if (!.gbp_store_backed(x)) return(list())
        return(list(spatial = x@spatial, counts = x@counts))
    }
    if (inherits(x, "giottoPoints") && inherits(x[], "dataStore")) {
        return(list(x[]))
    }
    list()
}
.ss_gdsrc_detect_uid_spatial_polygons <- function(gobject) {
    polys_list <- gobject[["spatial_info"]]
    is_tracked_class <- vapply(polys_list,
        function(x) inherits(x[], "dataStore"),
        FUN.VALUE = logical(1L)
    )
    polys_list <- polys_list[is_tracked_class]
    if (length(polys_list) == 0L) return(c())
    unlist(lapply(polys_list, function(x) .ss_store_uids(x[])))
}

.ss_gdsrc_detect_uid_overlaps <- function(gobject) {
    poly_list <- gobject[["spatial_info"]]
    uids <- c()
    for (poly_obj in poly_list) {
        ovlps <- poly_obj@overlaps
        if (is.null(ovlps)) next
        for (feat_name in names(ovlps)) {
            if (feat_name == "intensity") next
            ovlp <- ovlps[[feat_name]]
            if (!inherits(ovlp, "overlapPointDisk")) next
            uids <- c(uids, ovlp@data@uid)
        }
    }
    uids
}

# detect network store uids — networks land in @network on nnNetObj /
# spatialNetworkObj. In-memory igraphs are skipped; only dataStore-backed
# networks (typically parquetEdgeStore after a setter auto-write) carry
# vault uids and need snapshot tagging to survive sourcePrune.
.ss_gdsrc_detect_uid_networks <- function(gobject) {
    uids <- c()
    for (slot in c("nn_network", "spatial_network")) {
        net_list <- .ss_subobjects(gobject, slot)
        for (net_obj in net_list) {
            net <- net_obj@network
            if (!inherits(net, "dataStore")) next
            uids <- c(uids, .ss_store_uids(net))
        }
    }
    uids
}

.ss_gdsrc_register_external_geom <- function(gobject, giottosave, verbose = NULL) {
    src <- gobject@source

    pts_list <- gobject[["feat_info"]]
    for (pts_obj in pts_list) {
        if (inherits(pts_obj, "giottoBinPoints") &&
            .gbp_store_backed(pts_obj)) {
            stores <- .feat_info_stores(pts_obj)
            external <- !vapply(stores, function(st) sourceContains(src, st),
                logical(1L))
            if (!any(external)) next
            vmsg(.v = verbose, sprintf(
                "[GiottoDisk] adopting external bin points '%s'",
                pts_obj@feat_type
            ))
            for (s_name in names(stores)[external]) {
                slot(pts_obj, s_name) <- sourceAdopt(src, stores[[s_name]],
                    giottosave = giottosave)
            }
            gobject <- GiottoClass::setGiotto(gobject, pts_obj, verbose = FALSE)
            next
        }
        # giottoBinPoints stay in memory; GiottoClass saves them itself
        if (!inherits(pts_obj, "giottoPoints")) next
        store <- pts_obj[]
        if (!inherits(store, "dataStore")) next
        if (sourceContains(src, store)) next

        vmsg(.v = verbose, sprintf(
            "[GiottoDisk] adopting external points '%s'",
            GiottoClass::objName(pts_obj)
        ))

        store <- sourceAdopt(src, store, giottosave = giottosave)
        pts_obj[] <- store
        gobject <- GiottoClass::setGiotto(gobject, pts_obj, verbose = FALSE)
    }

    poly_list <- gobject[["spatial_info"]]
    for (poly_obj in poly_list) {
        store <- poly_obj[]
        if (!inherits(store, "dataStore")) next
        if (sourceContains(src, store)) next

        vmsg(.v = verbose, sprintf(
            "[GiottoDisk] adopting external polygons '%s'",
            GiottoClass::objName(poly_obj)
        ))

        store <- sourceAdopt(src, store, giottosave = giottosave)
        poly_obj[] <- store
        gobject <- GiottoClass::setGiotto(gobject, poly_obj, verbose = FALSE)
    }

    gobject
}

.ss_gdsrc_register_external_overlap <- function(gobject, giottosave, verbose = NULL) {
    src <- gobject@source

    poly_list <- gobject[["spatial_info"]]
    for (poly_obj in poly_list) {
        ovlps <- poly_obj@overlaps
        if (is.null(ovlps)) next
        modified <- FALSE

        for (feat_name in names(ovlps)) {
            if (feat_name == "intensity") next
            ovlp <- ovlps[[feat_name]]
            if (!inherits(ovlp, "overlapPointDisk")) next
            if (sourceContains(src, ovlp@data)) next

            vmsg(.v = verbose, sprintf(
                "[GiottoDisk] adopting external overlap '%s/%s'",
                GiottoClass::objName(poly_obj), feat_name
            ))

            depends <- c(ovlp@poly_uids, ovlp@feat_uids)
            ovlp@data <- sourceAdopt(src, ovlp@data,
                giottosave = giottosave, depends = depends
            )
            poly_obj@overlaps[[feat_name]] <- ovlp
            modified <- TRUE
        }

        if (modified) {
            gobject <- GiottoClass::setGiotto(gobject, poly_obj, verbose = FALSE)
        }
    }

    gobject
}

# Mirror of the geom/overlap registrants for networks. The common path
# is: user calls setNearestNetwork / setSpatialNetwork with an in-memory
# igraph on a backed gobject → setter auto-writes via
# sourceWrite(gDirSource, igraph) → network is already vault-resident
# before snapshotSave runs. This helper covers the rarer case where a
# parquetEdgeStore was attached externally (e.g. constructed manually,
# or moved between projects): data already on disk elsewhere is adopted at
# save, while data in memory is written when it is set. Walks both
# @nn_network and @spatial_network slots uniformly.
.ss_gdsrc_register_external_network <- function(gobject, giottosave, verbose = NULL) {
    src <- gobject@source

    for (slot in c("nn_network", "spatial_network")) {
        net_list <- .ss_subobjects(gobject, slot)
        for (net_obj in net_list) {
            net <- net_obj@network
            if (!inherits(net, "dataStore")) next
            if (sourceContains(src, net)) next

            vmsg(.v = verbose, sprintf(
                "[GiottoDisk] adopting external network '%s'",
                GiottoClass::objName(net_obj)
            ))

            net_obj@network <- sourceAdopt(src, net, giottosave = giottosave)
            gobject <- GiottoClass::setGiotto(gobject, net_obj, verbose = FALSE)
        }
    }

    gobject
}

# canonical hash(es) of the underlying storage, stripping lazy ops /
# view state. Returns a character vector — one entry per leaf / substore
# so each manifest entry can be matched independently. This handles
# compound stores (multi-leaf IterableMatrix, union*Store) without the
# concat-collapse trick that never matched any single manifest hash.
.ss_hash_expr_base <- function(mat) {
    if (inherits(mat, "IterableMatrix")) {
        vapply(.im_leaf_dirs(mat),
            function(d) .hash(BPCells::open_matrix_dir(d)),
            FUN.VALUE = character(1L)
        )
    } else if (inherits(mat, "HDF5Array")) {
        .hash(HDF5Array::HDF5Array(HDF5Array::path(mat), HDF5Array::name(mat)))
    } else if (inherits(mat, "unionParquetStore") ||
               inherits(mat, "unionParquetExprStore")) {
        unlist(lapply(mat@stores, .ss_hash_expr_base))
    } else if (inherits(mat, "dataStore")) {
        .hash(storeRead(.store_nostate(mat)))
    } else {
        .hash(mat)
    }
}

# Returns the uids of all leaf / substore artifacts inside a (possibly
# compound) store. Used by the spatial-store detectors where direct
# @uid access fails for union stores (which have @stores, not @uid).
.ss_store_uids <- function(x) {
    if (inherits(x, c("unionParquetStore", "unionParquetExprStore",
        "unionParquetEdgeStore"))) {
        return(unlist(lapply(x@stores, .ss_store_uids)))
    }
    if (inherits(x, "fileStore")) return(x@uid)
    character(0L)
}

# Detect manifest uids of the expression matrices currently held by a
# gobject. Used by snapshotSave to know which artifacts to tag.
#
# Two-path dispatch:
#
#   * parquetExprStore / unionParquetExprStore carry a stable `@uid` slot
#     assigned at construction and persisted as the vault directory name.
#     We extract it directly via .ss_store_uids. Hash matching is unsuitable
#     for these classes because `.ss_hash_expr_base` reaches them via
#     `.hash(storeRead(.store_nostate(mat)))`, which digests an arrow
#     `FileSystemDataset` R6 wrapper — base R `serialize()` doesn't invoke
#     active bindings (so $files / $schema never enter the bytes) and
#     stores externalptrs as a null placeholder. Result: every
#     parquetExprStore digests to the same constant regardless of data,
#     and the subsequent `manifest[!duplicated(hash)]` step collapses all
#     of them onto a single arbitrary uid — wrong uids get tagged or none
#     at all.
#
#   * IterableMatrix / HDF5Array don't carry a stable identity slot
#     (BPCells assigns uid by manifest registration, not on the matrix
#     handle). `.ss_hash_expr_base` digests S4 backends with real path /
#     dim slots there, so hash matching is content-discriminating and
#     stable across re-opens — keep the hash path for them.
.ss_gdsrc_detect_uid_matrices <- function(gobject, manifest) {
    tracked_classes <- c("IterableMatrix", "HDF5Array",
                         "parquetExprStore", "unionParquetExprStore")
    mat_list <- .ss_subobjects(gobject, "expression")

    is_tracked_class <- vapply(mat_list,
        function(x) inherits(x[], tracked_classes),
        FUN.VALUE = logical(1L)
    )
    mat_list <- mat_list[is_tracked_class]
    if (length(mat_list) == 0L) return(c())

    # Split between direct-uid (parquetExprStore family) and hash-match
    # (BPCells / HDF5Array) — see header comment.
    direct_uids <- character(0L)
    hash_mats   <- list()
    for (x in mat_list) {
        m <- x[]
        if (inherits(m, c("parquetExprStore", "unionParquetExprStore"))) {
            direct_uids <- c(direct_uids, .ss_store_uids(m))
        } else {
            hash_mats <- c(hash_mats, list(m))
        }
    }

    hash_uids <- character(0L)
    if (length(hash_mats) > 0L) {
        protected_hash <- unlist(lapply(hash_mats, .ss_hash_expr_base))
        manifest_dedup <- manifest[!duplicated(hash)]
        hash_uids <- manifest_dedup[hash %in% protected_hash, uid]
    }

    c(direct_uids, hash_uids)
}

# add numerical suffix to prevent file naming collision
# p is the gsave subdirectory
# name is the proposed gsave name
.ss_gdsrc_find_autoname <- function(p, name) {
    ntest <- name
    counter <- 1L
    existing_names <- .gdsrc_snapshot_names(p)
    while (ntest %in% existing_names) {
        ntest <- sprintf("%s_%02d", name, counter)
        counter <- counter + 1L
        if (counter > 100L) {
            stop("[snapshotSave] automatic 'name' setting failed\n", call. = FALSE)
        }
    }
    ntest
}

# staged inside giottosave/ so the final rename stays on one filesystem
# `stored` is what the object file holds, when not `x` itself (a multi
# without its separately saved samples); sidecars always describe `x`.
.ss_gdsrc_write_snapshot <- function(x, gsdir, tag, method, method_params,
    info, stored = x) {
    stage <- file.path(gsdir, paste0(".staging_", tag))
    dir.create(stage)
    on.exit(unlink(stage, recursive = TRUE, force = TRUE), add = TRUE)

    .save_serialized(stored, file.path(stage, .gdsrc_snapshot_objfile(method)),
        method, method_params
    )
    .ss_gdsrc_write_sidecars(x, stage)
    .ss_gdsrc_write_info(info, stage)
    if (!file.rename(stage, file.path(gsdir, tag))) {
        stop("[snapshotSave] save failed\n", call. = FALSE)
    }
    invisible(file.path(gsdir, tag))
}

# The multi as its snapshot file holds it: the samples saved as their own
# snapshots (`members`, sample name to tag) are left out, and recorded with
# their sources and the sample order so snapshotLoad() can read them back.
# A sample held in memory has no snapshot and stays.
.gm_strip_samples <- function(x, members) {
    saved <- names(members)
    if (!length(saved)) return(x)
    attr(x, "gdsrc_samples") <- list(
        order = names(x@objects),
        snapshots = lapply(stats::setNames(saved, saved), function(nm) list(
            tag = members[[nm]], source = x@objects[[nm]]@source))
    )
    x@objects <- x@objects[setdiff(names(x@objects), saved)]
    x
}

# every snapshot of `name` other than `keep`, deleted the way
# snapshotDelete() deletes: the object goes, the folder and its description
# stay (adr/0024)
.ss_gdsrc_drop_older <- function(gsdir, name, keep) {
    snaps <- .gdsrc_snapshots(gsdir)
    old <- snaps$tag[snaps$name == name & snaps$tag != keep]
    for (tag in old) .gdsrc_snapshot_remove_object(file.path(gsdir, tag))
    invisible(old)
}

# Delete a snapshot in folder `dir`: remove its object, which is what makes a
# folder a snapshot and its tag protect anything; keep the folder, with the
# files that describe it, so the snapshots made from it still name an
# existing parent (adr/0024). The time is recorded first: sourcePrune() keeps
# what a snapshot reached for a grace period after it (adr/0025).
.gdsrc_snapshot_remove_object <- function(dir) {
    .gdsrc_info_mark_deleted(dir)
    unlink(.gdsrc_snapshot_objfiles(dir), force = TRUE)
    invisible(dir)
}

# Save method, lower-cased. The first element is taken so that a caller's
# unresolved default vector resolves as match.arg() resolves a default.
# "auto", or NULL from a caller that left the choice to GiottoDisk: qs2 when
# it is installed, else RDS
.snapshot_method <- function(method) {
    method <- if (is.null(method)) "auto" else tolower(method[1L])
    method <- match.arg(method, choices = c("auto", "rds", "qs2"))
    if (method != "auto") return(method)
    if (requireNamespace("qs2", quietly = TRUE)) "qs2" else "rds"
}

# qs2 threads for snapshot writes and reads, unless the caller passes them
.snapshot_threads <- function() {
    n <- getOption("giottodisk.snapshot_threads")
    if (!is.null(n)) return(as.integer(n))
    cores <- parallel::detectCores()
    if (is.na(cores)) return(1L)
    as.integer(max(1L, min(8L, cores - 1L)))
}

.save_serialized <- function(x, file, method, method_params = list()) {
    switch(method,
        "rds" = do.call(saveRDS, c(list(object = x, file = file), method_params)),
        "qs2" = {
            package_check(pkg_name = "qs2", repository = "CRAN")
            method_params$nthreads <- method_params$nthreads %||%
                .snapshot_threads()
            do.call(qs2::qs_save, c(list(object = x, file = file),
                method_params))
        }
    )
}
