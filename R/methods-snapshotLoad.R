#' @name snapshotLoad
#' @title Load Giotto Snapshot
#' @description
#' Load a gobject snapshot. If no name is provided, the most recent
#' snapshot is automatically loaded.
#' @param src `gsource` object or `character` filepath to project dir if
#'   `gDirSource` controlled.
#' @param name `character` (optional) name of specific snapshot to load.
#'   if NULL, the most recent is selected
#' @param load_params `list` additional parameters (if any) for loading
#'   or reading giotto object
#' @param verbose verbosity
#' @param ... additional params to pass (none implemented)
#' @returns `giotto` object (possibly with additional downstream load
#'   steps needed), with `@versions$snapshot` set to the loaded snapshot's
#'   tag. A `giottoMulti` snapshot's samples are read from their own
#'   snapshots (see [snapshotSave()]).
NULL

#' @rdname snapshotLoad
#' @export
setMethod("snapshotLoad", signature("character"), function(src, ...) {
    if (!dir.exists(src)) {
        stop("[snapshotLoad] not an existing project directory\n", call. = FALSE)
    }
    gsrc <- sourceCreate(src, type = "gDirSource")
    snapshotLoad(gsrc, ...)
})

#' @rdname snapshotLoad
#' @export
setMethod("snapshotLoad", signature("gDirSource"), function(src,
    name = NULL,
    load_params = list(),
    verbose = NULL,
    ...) {
    checkmate::assert_character(name, null.ok = TRUE)
    checkmate::assert_list(load_params)
    p <- src@path
    .gdsrc_check_schema(p, site = "[snapshotLoad]")
    snaps_dir <- .gdsrc_giottosave_dir(p)

    available <- .gdsrc_snapshot_names(snaps_dir)
    if (length(available) == 0L) {
        stop("[snapshotLoad] no snapshots found in '", snaps_dir, "'",
            call. = FALSE)
    }
    # NULL name: the most recently written snapshot
    snap <- .gdsrc_find_snapshot(snaps_dir, name = name)
    if (is.null(snap)) {
        stop(.snapshot_name_not_found_msg(name, available), call. = FALSE)
    }

    return(.snapshot_read(snap$file, load_params = load_params))
    
    # to be completed by GiottoClass::loadGiotto
    # - image reconnection
    # - python path handling
    # - data.table overallocation
    # - gobject initialization
})

# internals ####

# The object in snapshot file `file`, brought up to date, with the snapshot
# it came from recorded, which the next save records as its parent
.snapshot_read <- function(file, load_params = list()) {
    gobject <- .load_serialized(file, load_params = load_params)
    gobject <- .drop_legacy_overlaps(gobject)
    gobject <- .update_store_affine_layout(gobject)
    gobject <- .update_edge_node_ids(gobject)
    if (methods::is(gobject, "giotto") || methods::is(gobject, "giottoMulti")) {
        .gdsrc_obj_snapshot(gobject) <- basename(dirname(file))
    }
    .gm_restore_samples(gobject, load_params)
}

# A multi saved without its samples (.gm_strip_samples) gets them back from
# their own snapshots, by tag, in their original order. Put straight into
# the slot: the multi was saved consistent with them, so nothing is rebuilt.
.gm_restore_samples <- function(x, load_params = list()) {
    rec <- attr(x, "gdsrc_samples", exact = TRUE)
    if (is.null(rec)) return(x)
    attr(x, "gdsrc_samples") <- NULL
    objects <- x@objects
    for (nm in names(rec$snapshots)) {
        s <- rec$snapshots[[nm]]
        dir <- file.path(.gdsrc_giottosave_dir(s$source@path), s$tag)
        f <- .gdsrc_snapshot_objfiles(dir)
        if (!length(f)) {
            stop(sprintf(paste0("[snapshotLoad] sample '%s' of this ",
                "giottoMulti is saved as snapshot '%s', which is missing or ",
                "was deleted:\n  %s"), nm, s$tag, dir), call. = FALSE)
        }
        objects[[nm]] <- .snapshot_read(f[[1L]], load_params = load_params)
    }
    x@objects <- objects[rec$order]
    x
}

# Build a "no snapshot named X" error message, with fuzzy suggestions when
# `name` is close to one of the available snapshot names. Uses base::adist
# (edit distance) so no new dep.
.snapshot_name_not_found_msg <- function(name, available) {
    head_msg <- paste0("[snapshotLoad] no snapshot named '", name, "'.")
    if (length(available) == 0L) return(head_msg)

    # Suggest by: (1) substring containment in either direction, then
    # (2) close edit distance (<= 2, or <= 25% of name length).
    contains <- available[grepl(name, available, fixed = TRUE) |
        vapply(available, grepl, logical(1L), x = name, fixed = TRUE)]
    d <- as.integer(utils::adist(name, available))
    threshold <- max(2L, ceiling(nchar(name) * 0.25))
    close <- available[!is.na(d) & d <= threshold]
    sugg <- unique(c(contains, close))

    if (length(sugg) > 0L) {
        sugg <- head(sugg, 5L)
        return(paste0(head_msg, " Did you mean: ",
            paste(shQuote(sugg), collapse = ", "), "?"))
    }
    paste0(head_msg, " Available: ",
        paste(shQuote(head(available, 10L)), collapse = ", "),
        if (length(available) > 10L) ", ..." else "")
}

# Overlaps saved before 0.0.0.4 hold a parquetStore, which the current
# overlap code no longer reads. Overlaps are scratch results of
# calculateOverlap(), so a loaded snapshot drops them rather than converting;
# rerunning calculateOverlap() rebuilds them.
.drop_legacy_overlaps <- function(gobject) {
    if (!methods::is(gobject, "giotto")) return(gobject)
    dropped <- character()
    for (su in names(gobject@spatial_info)) {
        poly <- gobject@spatial_info[[su]]
        legacy <- vapply(poly@overlaps, function(o) {
            inherits(o, "overlapPointDisk") && inherits(o@data, "parquetStore")
        }, logical(1L))
        if (!any(legacy)) next
        dropped <- c(dropped, paste0(su, "/", names(poly@overlaps)[legacy]))
        poly@overlaps <- poly@overlaps[!legacy]
        gobject@spatial_info[[su]] <- poly
    }
    if (length(dropped) > 0L) {
        warning("[snapshotLoad] dropped overlaps saved by an older GiottoDisk: ",
            toString(dropped), "\n  rerun calculateOverlap() to rebuild them",
            call. = FALSE)
    }
    gobject
}

# GiottoClass 0.8.0 stores affine2d pre-multiplied. A store's pending
# transform in a snapshot saved before then holds the transposed linear block;
# GiottoClass converts the rest of the object on initialize, which is also
# what moves the version on, so this runs first.
.update_store_affine_layout <- function(gobject) {
    if (methods::is(gobject, "giottoMulti")) {
        gobject@objects <- lapply(gobject@objects, .update_store_affine_layout)
        return(gobject)
    }
    if (!methods::is(gobject, "giotto")) return(gobject)
    v <- gobject@versions$gclass
    if (is.null(v) || v >= "0.8.0") return(gobject)
    for (sl in c("spatial_info", "feat_info")) {
        for (nm in names(methods::slot(gobject, sl))) {
            sv <- methods::slot(gobject, sl)[[nm]]@spatVector
            if (!inherits(sv, "parquetBase")) next
            methods::slot(gobject, sl)[[nm]]@spatVector <-
                .store_affine_from_post(sv)
        }
    }
    gobject
}

.store_affine_from_post <- function(x) {
    if (inherits(x, "unionParquetStore")) {
        x@stores <- lapply(x@stores, .store_affine_from_post)
    }
    if (!methods::.hasSlot(x, "post_ops")) return(x)
    x@post_ops <- lapply(x@post_ops, function(op) {
        if (!identical(op$type, "transform")) return(op)
        m <- op$affine2d@affine
        m[1:2, 1:2] <- t(m[1:2, 1:2])
        op$affine2d@affine <- m
        op$affine2d <- methods::initialize(op$affine2d)
        op
    })
    x
}

# GiottoDisk 0.0.0.11 keeps an edge store's node IDs in `@node_ids`. A store
# saved before then has a `@nodes` handle to a node file instead; its IDs are
# read from that file once, here. The file stays on disk and keeps serving
# any metadata columns it has, as node attributes.
.update_edge_node_ids <- function(gobject) {
    walk <- function(x) {
        if (is.list(x) && !is.object(x)) return(lapply(x, walk))
        if (isS4(x) && methods::.hasSlot(x, "network") &&
            inherits(x@network, "parquetEdgeStore")) {
            x@network <- .edge_fold_id_prefix(
                .edge_store_from_node_file(x@network))
        }
        x
    }
    if (methods::is(gobject, "giottoMulti")) {
        gobject@objects <- lapply(gobject@objects, .update_edge_node_ids)
    } else if (!methods::is(gobject, "giotto")) {
        return(gobject)
    }
    for (sl in c("nn_network", "spatial_network")) {
        methods::slot(gobject, sl) <- walk(methods::slot(gobject, sl))
    }
    gobject
}

# Before 0.0.0.12 a namespaced edge store kept its prefix in
# `@params$id_prefix` and applied it on read; it is folded into the IDs.
.edge_fold_id_prefix <- function(x) {
    prefix <- x@params$id_prefix
    if (is.null(prefix)) return(x)
    x@params$id_prefix <- NULL
    remapIDs(NULL, x, namespace = prefix)
}

.edge_store_from_node_file <- function(x) {
    if (methods::.hasSlot(x, "node_ids")) return(x)
    int_id <- node_id <- NULL  # NSE
    ds <- arrow::open_dataset(.edge_dir(x, "nodes"))
    nm <- ds |>
        dplyr::select(int_id, node_id) |>
        dplyr::collect()
    attr(x, "nodes") <- NULL
    methods::slot(x, "node_ids", check = FALSE) <-
        as.character(nm$node_id[order(nm$int_id)])
    # any other columns were node metadata: the file now serves them as the
    # store's node attributes
    methods::slot(x, "node_attrs", check = FALSE) <- setdiff(names(ds),
        c("row_index", "node_id", "int_id", "source_id"))
    x
}

.load_serialized <- function(path, load_params = list()) {
    fext <- tail(file_extension(path), 1L)
    fext <- match.arg(tolower(fext), choices = c("rds", "qs2"))

    read_fun <- switch(fext,
        "rds" = readRDS,
        "qs2" = {
            package_check("qs2", repository = "CRAN")
            load_params$nthreads <- load_params$nthreads %||%
                GiottoUtils::determine_cores()
            qs2::qs_read
        }
    )

    do.call(read_fun, args = c(list(file = path), load_params))
}

