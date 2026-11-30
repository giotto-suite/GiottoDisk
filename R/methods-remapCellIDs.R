# Namespacing a store's cell IDs ([GiottoClass::remapCellIDs()]).
#
# Stored IDs are never rewritten. The store records the prefix in
# `@params$id_prefix` and applies it wherever cell IDs are read, including
# where IDs a caller passes in are matched against stored ones. A store is
# namespaced once: the multi reads it from an unprefixed child, so a second
# prefix means a caller remapped something already global.

.store_set_id_prefix <- function(y, prefix) {
    if (!is.null(y@params$id_prefix)) {
        stop(sprintf(paste0("[remapCellIDs] this %s is already namespaced ",
            "as '%s'"), class(y)[[1L]], y@params$id_prefix), call. = FALSE)
    }
    y@params$id_prefix <- prefix
    y
}

#' @rdname remapCellIDs
#' @title Namespace a store's cell IDs
#' @description
#' Methods for [GiottoClass::remapCellIDs()]. The prefix is recorded on the
#' store and applied when cell IDs are read; the files are not changed.
#' @param x subobject holding `y`
#' @param y store
#' @param prefix character. The sample name
#' @param ... unused
#' @returns `y`, namespaced
#' @keywords internal
#' @export
setMethod("remapCellIDs", signature(x = "ANY", y = "parquetEdgeStore"),
    function(x, y, prefix, ...) .store_set_id_prefix(y, prefix)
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
