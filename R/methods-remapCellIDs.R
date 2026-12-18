# Namespacing a store's cell IDs ([GiottoClass::remapCellIDs()]).
#
# The files are never rewritten. A store that keeps its IDs in memory -- an
# edge store's `@node_ids`, an expression store's `@cell_ids` -- has them
# rewritten like any in-memory object. A store whose IDs are a column of its
# files queues an `id_prefix` op instead, applied as it is read.

#' @rdname remapCellIDs
#' @title Namespace a store's cell IDs
#' @description
#' Methods for [GiottoClass::remapCellIDs()]. IDs held in memory are
#' rewritten; IDs in a store's files are prefixed as they are read. The files
#' are not changed.
#' @param x subobject holding `y`
#' @param y store
#' @param prefix character. The sample name
#' @param ... unused
#' @returns `y`, namespaced
#' @keywords internal
#' @export
setMethod("remapCellIDs", signature(x = "ANY", y = "parquetEdgeStore"),
    function(x, y, prefix, ...) {
        y@node_ids <- remapCellIDs(y@node_ids, prefix = prefix)
        y
    }
)

# An expression store keeps its cell IDs in memory (`@cell_ids`); the files
# hold only integer positions. So it is rewritten like any in-memory matrix,
# and everything that reads the slot sees one vocabulary. A union's substores
# are rewritten with it, since union and substore IDs are matched against
# each other.

#' @rdname remapCellIDs
#' @export
setMethod("remapCellIDs", signature(x = "ANY", y = "parquetExprStore"),
    function(x, y, prefix, ...) {
        y@cell_ids <- remapCellIDs(y@cell_ids, prefix = prefix)
        y
    }
)

#' @rdname remapCellIDs
#' @export
setMethod("remapCellIDs", signature(x = "ANY", y = "unionParquetExprStore"),
    function(x, y, prefix, ...) {
        y@stores <- lapply(y@stores, function(s) {
            remapCellIDs(x, s, prefix = prefix)
        })
        y@cell_ids <- remapCellIDs(y@cell_ids, prefix = prefix)
        y
    }
)

# Polygon stores filter on the ID column itself, so the prefix is an op in
# their chain (see `.op_id_prefix()`) rather than a store setting: what was
# queued before it still matches the stored local IDs. A store with no op
# chain (an overlap carrier, which is never narrowed) has nothing to order
# against, and keeps the prefix in `@params$prefix_cols`, applied on read.

.store_prefix_col <- function(y, col, prefix) {
    prefix <- GiottoClass::remapCellIDs("", prefix = prefix)
    chained <- "ops" %in% methods::slotNames(y)
    done <- if (chained) {
        any(vapply(y@ops, function(op) {
            identical(op$type, "id_prefix") && identical(op$col, col)
        }, logical(1L)))
    } else {
        !is.null(y@params$prefix_cols[[col]])
    }
    if (done) {
        stop(sprintf("[remapCellIDs] '%s' of this %s is already namespaced",
            col, class(y)[[1L]]), call. = FALSE)
    }
    if (chained) {
        y@ops <- c(y@ops, list(list(type = "id_prefix", col = col,
            prefix = prefix)))
    } else {
        y@params$prefix_cols[[col]] <- prefix
    }
    y
}

#' @rdname remapCellIDs
#' @export
setMethod("remapCellIDs",
    signature(x = "giottoPolygon", y = "parquetGeomBase"),
    function(x, y, prefix, ...) .store_prefix_col(y, "poly_ID", prefix)
)

#' @rdname remapCellIDs
#' @export
setMethod("remapCellIDs",
    signature(x = "giottoPolygon", y = "overlapPointDisk"),
    function(x, y, prefix, ...) {
        y@spat_ids <- GiottoClass::remapCellIDs(y@spat_ids, prefix = prefix)
        y@data <- .store_prefix_col(y@data, y@poly_id_col, prefix)
        y
    }
)
