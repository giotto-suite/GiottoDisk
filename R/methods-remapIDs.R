# Remapping a store's IDs ([GiottoClass::remapIDs()]).
#
# The files are never rewritten. A store that keeps its IDs in memory -- an
# edge store's `@node_ids`, an expression store's `@cell_ids` and `@feat_ids`
# -- has them rewritten like any in-memory object, for a namespace or a
# rename. A store whose IDs are a column of its files queues an op instead,
# applied as it is read: `id_prefix` for a namespace, `id_rename` for a
# rename, whose map takes the IDs as the ops before it present them.

#' @rdname remapIDs
#' @title Remap a store's IDs
#' @description
#' Methods for [GiottoClass::remapIDs()]. IDs held in memory are rewritten;
#' IDs in a store's files are namespaced or renamed as they are read. The
#' files are not changed.
#' @param x subobject holding `y`
#' @param y store
#' @param namespace character. The sample name
#' @param rename named character vector, `c(old = "new")`
#' @param ids `"cell"` or `"feat"`
#' @param ... unused
#' @returns `y`, remapped
#' @keywords internal
#' @export
setMethod("remapIDs", signature(x = "ANY", y = "parquetEdgeStore"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        if (ids != "cell") return(y)
        y@node_ids <- remapIDs(y@node_ids, namespace = namespace,
            rename = rename)
        y
    }
)

# An expression store keeps its IDs in memory (`@cell_ids`, `@feat_ids`);
# the files hold only integer positions. So it is rewritten like any
# in-memory matrix, and everything that reads the slots sees one vocabulary.
# A union's substores are rewritten with it, since union and substore IDs
# are matched against each other.

.pe_remap_slot <- function(y, namespace, rename, ids) {
    if (ids == "feat") {
        y@feat_ids <- remapIDs(y@feat_ids, rename = rename)
    } else {
        y@cell_ids <- remapIDs(y@cell_ids, namespace = namespace,
            rename = rename)
    }
    y
}

#' @rdname remapIDs
#' @export
setMethod("remapIDs", signature(x = "ANY", y = "parquetExprStore"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        .pe_remap_slot(y, namespace, rename, ids)
    }
)

#' @rdname remapIDs
#' @export
setMethod("remapIDs", signature(x = "ANY", y = "unionParquetExprStore"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        y@stores <- lapply(y@stores, function(s) {
            remapIDs(x, s, namespace = namespace, rename = rename, ids = ids)
        })
        .pe_remap_slot(y, namespace, rename, ids)
    }
)

# Polygon stores filter on the ID column itself, so the prefix and the rename
# are ops in their chain (see `.op_id_prefix()`, `.op_id_rename()`) rather
# than store settings: what was queued before them still matches the stored
# IDs. A store with no op chain (an overlap carrier, which is never narrowed)
# has nothing to order against, and keeps them in `@params$prefix_cols` and
# `@params$rename_cols`, applied on read in that order.

.store_chained <- function(y) "ops" %in% methods::slotNames(y)

.store_prefix_col <- function(y, col, namespace) {
    prefix <- GiottoClass::remapIDs("", namespace = namespace)
    chained <- .store_chained(y)
    done <- if (chained) {
        any(vapply(y@ops, function(op) {
            identical(op$type, "id_prefix") && identical(op$col, col)
        }, logical(1L)))
    } else {
        !is.null(y@params$prefix_cols[[col]])
    }
    if (done) {
        stop(sprintf(
            "[remapIDs] '%s' of this %s is already namespaced",
            col, class(y)[[1L]]), call. = FALSE)
    }
    if (chained) {
        y@ops <- c(y@ops, list(list(type = "id_prefix", col = col,
            prefix = prefix)))
        return(y)
    }
    y@params$prefix_cols[[col]] <- prefix
    # the prefix is applied first on read, so a rename already recorded
    # moves into the namespace with the IDs
    map <- y@params$rename_cols[[col]]
    if (length(map)) {
        y@params$rename_cols[[col]] <- stats::setNames(
            paste0(prefix, map), paste0(prefix, names(map)))
    }
    y
}

# `rename` applied to the IDs as `map` presents them, as one map from stored
# IDs. One map per column, however many renames: one join on read.
.compose_rename <- function(map, rename) {
    out <- map %||% character(0L)
    # an ID `map` renamed away is no longer presented, and one it presents
    # is renamed through its entry
    fresh <- rename[!names(rename) %in% c(names(out), out)]
    hit <- out %in% names(rename)
    out[hit] <- rename[out[hit]]
    out <- c(out, fresh)
    out[names(out) != out]
}

.store_rename_col <- function(y, col, rename) {
    if (!.store_chained(y)) {
        y@params$rename_cols[[col]] <- .compose_rename(
            y@params$rename_cols[[col]], rename)
        return(y)
    }
    n <- length(y@ops)
    last <- if (n > 0L) y@ops[[n]]
    if (identical(last$type, "id_rename") && identical(last$col, col)) {
        y@ops[[n]]$map <- .compose_rename(last$map, rename)
    } else {
        y@ops <- c(y@ops, list(list(type = "id_rename", col = col,
            map = .compose_rename(NULL, rename))))
    }
    y
}

# IDs as the files hold them, for readers that go to the files directly
.stored_ids <- function(ids, map) {
    if (!length(map)) return(ids)
    i <- match(ids, map)
    ids[!is.na(i)] <- names(map)[i[!is.na(i)]]
    ids
}

# A namespace or a rename of the ID column `col`
.store_remap_col <- function(y, col, namespace, rename) {
    if (!is.null(rename)) return(.store_rename_col(y, col, rename))
    .store_prefix_col(y, col, namespace)
}

#' @rdname remapIDs
#' @export
setMethod("remapIDs",
    signature(x = "giottoPolygon", y = "parquetGeomBase"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        if (ids != "cell") return(y)
        .store_remap_col(y, "poly_ID", namespace, rename)
    }
)

# Points name their features in feat_ID; they have no cell IDs.

#' @rdname remapIDs
#' @export
setMethod("remapIDs",
    signature(x = "giottoPoints", y = "parquetGeomBase"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        if (ids != "feat") return(y)
        .store_rename_col(y, "feat_ID", rename)
    }
)

# The overlap files always hold `poly_ID` and `feat_ID`. A bin overlap's
# feat_ID is a bin's row in `@expr`, so its features are renamed there.

#' @rdname remapIDs
#' @export
setMethod("remapIDs",
    signature(x = "giottoPolygon", y = "overlapPointDisk"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        if (ids == "feat") {
            y@feat_ids <- GiottoClass::remapIDs(y@feat_ids, rename = rename)
            if (methods::is(y, "overlapBinsDisk")) {
                y@expr <- .pe_remap_slot(y@expr, NULL, rename, "feat")
            } else {
                y@data <- .store_rename_col(y@data, "feat_ID", rename)
            }
            return(y)
        }
        y@spat_ids <- GiottoClass::remapIDs(y@spat_ids,
            namespace = namespace, rename = rename)
        y@data <- .store_remap_col(y@data, "poly_ID", namespace, rename)
        y
    }
)

# A table keyed by cell or feature: cell metadata, spatial locations,
# enrichment (cell_ID), feature metadata (feat_ID).

#' @rdname remapIDs
#' @export
setMethod("remapIDs", signature(x = "ANY", y = "parquetStore"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        col <- if (ids == "feat") "feat_ID" else "cell_ID"
        if (!col %in% colnames(y)) return(y)
        .store_remap_col(y, col, namespace, rename)
    }
)
