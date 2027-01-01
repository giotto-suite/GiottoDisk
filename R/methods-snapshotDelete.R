#' @name snapshotDelete
#' @title Delete a Giotto Snapshot
#' @description
#' Delete a Giotto snapshot. By extension, also removes
#' the protection of the associated giottosave tag for
#' artifact pruning.
#'
#' Only the snapshot's object is removed. Its folder and the files that
#' describe it stay, a few kilobytes, so the snapshots made from it still name
#' an existing parent and [snapshotInfo()] can list it with
#' `deleted = TRUE`.
#' @param src `gsource` object or `character` filepath to project dir if
#'   `gDirSource` controlled.
#' @param name `character` (optional) name of specific snapshot to delete.
#'   if NULL, the most recent is selected
#' @param ... additional params to pass (none implemented)
#' @details Deleting a `giottoMulti` snapshot also deletes the snapshots of
#'   its samples (`<name>_<sample>`). A sample snapshot that a live multi in
#'   the same project holds is not deleted on its own: the multi reads its
#'   sample from it.
#' @returns `TRUE` invisibly if succeeds
NULL

#' @rdname snapshotDelete
#' @export
setMethod("snapshotDelete", signature("character", "character"), function(src, name, ...) {
    if (!dir.exists(src)) {
        stop("[snapshotDelete] not an existing project directory\n", call. = FALSE)
    }
    gsrc <- sourceCreate(src, type = "gDirSource")
    snapshotDelete(gsrc, name, ...)
})

#' @rdname snapshotDelete
#' @export
setMethod("snapshotDelete", signature("gDirSource", "character"), function(src, name, ...) {
    p <- src@path
    .gdsrc_check_schema(p, site = "[snapshotDelete]")
    gsdir <- .gdsrc_giottosave_dir(p)
    found <- .gdsrc_find_snapshot(gsdir, name = name)
    if (is.null(found)) {
        stop(
            sprintf("[snapshotDelete] no snapshot found with name '%s'\n", name),
            call. = FALSE
        )
    }

    snaps <- .gdsrc_snapshots(gsdir)
    tags <- snaps$tag[snaps$name == name]

    # A multi reads its samples back from their snapshots, so one it holds
    # goes with the multi, not on its own. Only this project's multis are
    # seen; one elsewhere fails to load if its sample snapshot is gone.
    info <- snapshotInfo(src)
    held <- vapply(info$members, function(m) any(m %in% tags), NA) &
        info$name != name
    if (any(held)) {
        stop(sprintf(paste0("[snapshotDelete] '%s' holds a sample of ",
            "giottoMulti snapshot %s, which reads it back from here. Delete ",
            "%s instead."), name, toString(shQuote(unique(info$name[held]))),
            if (length(unique(info$name[held])) > 1L) "those" else "that"),
            call. = FALSE)
    }

    # The samples' snapshots, "<name>_<sample>" in each sample's own
    # project, go too. Best-effort: a sample whose source is unreachable or
    # whose snapshot was already deleted produces a warning, not a hard
    # error. The multi is deleted first, so it no longer holds them.
    snap <- tryCatch(
        .load_serialized(found$file),
        error = function(e) NULL
    )

    # every snapshot of this name loses its object, so its tag matches no
    # snapshot, which is what releases its artifacts to sourcePrune; the
    # folder and its description stay (adr/0024)
    for (tag in tags) {
        .gdsrc_snapshot_remove_object(file.path(gsdir, tag))
    }

    for (s in .gm_sample_sources(snap)) {
        child_snap_name <- paste0(name, "_", s$name)
        tryCatch(
            snapshotDelete(s$source, child_snap_name),
            error = function(e) warning(sprintf(
                "[snapshotDelete] child snapshot '%s' delete failed: %s",
                child_snap_name, conditionMessage(e)
            ), call. = FALSE)
        )
    }
    invisible(TRUE)
})

# The samples of a multi snapshot that were saved as their own snapshots:
# recorded beside a multi saved without them, or the sourced children of
# one that embeds them. NULL for anything else.
.gm_sample_sources <- function(snap) {
    if (!inherits(snap, "giottoMulti")) return(NULL)
    rec <- attr(snap, "gdsrc_samples", exact = TRUE)
    if (!is.null(rec)) {
        return(lapply(names(rec$snapshots), function(nm) list(name = nm,
            source = rec$snapshots[[nm]]$source)))
    }
    out <- lapply(names(snap@objects), function(nm) {
        child <- snap@objects[[nm]]
        if (is.null(child@source)) return(NULL)
        list(name = nm, source = child@source)
    })
    out[!vapply(out, is.null, NA)]
}
