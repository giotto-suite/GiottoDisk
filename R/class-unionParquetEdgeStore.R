#' @include class-parquetEdgeStore.R class-gsource.R methods-store_nostate.R
NULL

# Several edge stores read as one network, as unionParquetExprStore reads
# several expression stores as one matrix. Nothing is rewritten: each member
# keeps its files, its own int IDs and any pending view of its own. The
# union's int space is the members' laid end to end -- member k's node i is
# union node offset[k] + i -- so `@node_ids` is the members' IDs concatenated
# and a read adds each member's offset as it scans. Every parquetEdgeStore
# method works on the union through that int space; only scanning the edges
# and reading node attributes go member by member.

#' @name unionParquetEdgeStore-class
#' @title Union of Parquet Edge Stores
#' @description
#' Several [parquetEdgeStore-class] networks read as one: the disjoint union
#' of their graphs, built without rewriting any of them. Members keep their
#' files and int IDs; the union numbers nodes by laying the members' end to
#' end and adds each member's offset as it reads. Node IDs must be distinct
#' across members, which a multi's namespaced IDs are. Narrowing a member
#' before combining it carries into the union, and the union narrows like
#' any edge store.
#' @slot stores list of [parquetEdgeStore-class] members.
#' @family store types
#' @seealso [unionParquetEdgeStore()], `rbind2()`
NULL

setClass("unionParquetEdgeStore",
    contains = "parquetEdgeStore",
    slots = list(stores = "list"),
    prototype = list(stores = list())
)

#' @name unionParquetEdgeStore
#' @title Combine edge stores into one network
#' @description
#' Build a [unionParquetEdgeStore-class] over `stores`. Also reached by
#' `rbind2()` on two edge stores. A member that is a union without pending
#' ops of its own contributes its members.
#' @param stores list of [parquetEdgeStore-class] objects with the same
#'   `type` and direction, and distinct node IDs.
#' @return A [unionParquetEdgeStore-class] object.
#' @family store constructors
#' @export
unionParquetEdgeStore <- function(stores) {
    site <- "[unionParquetEdgeStore]"
    if (!is.list(stores) || length(stores) == 0L ||
        !all(vapply(stores, methods::is, logical(1L), "parquetEdgeStore"))) {
        stop(site, " `stores` must be a list of parquetEdgeStore objects",
            call. = FALSE)
    }
    stores <- unlist(lapply(stores, function(s) {
        if (methods::is(s, "unionParquetEdgeStore") && length(s@ops) == 0L) {
            s@stores
        } else {
            list(s)
        }
    }), recursive = FALSE)
    for (sl in c("type", "directed")) {
        v <- unique(lapply(stores, methods::slot, sl))
        if (length(v) > 1L) {
            stop(site, " members differ in ", sl, ": ",
                toString(unlist(v)), call. = FALSE)
        }
    }
    node_ids <- unlist(lapply(stores, methods::slot, "node_ids"),
        use.names = FALSE)
    if (anyDuplicated(node_ids)) {
        stop(site, " node IDs repeat across members; namespace them first ",
            "(remapIDs())", call. = FALSE)
    }
    offs <- .edge_offsets(stores)
    # a member read through a view of its own keeps it: the union's vertex
    # selection is each member's, moved into the union's int space
    node_idx <- if (any(vapply(stores, .edge_has_ops, logical(1L)))) {
        unlist(Map(function(s, off) off + .edge_active_ints(s), stores, offs),
            use.names = FALSE)
    } else {
        integer(0L)
    }
    new("unionParquetEdgeStore",
        stores     = stores,
        path       = character(0L),
        node_ids   = node_ids,
        node_attrs = unique(unlist(lapply(stores, methods::slot,
            "node_attrs"))) %||% character(0L),
        node_idx   = as.integer(node_idx),
        n_cells    = as.numeric(length(node_ids)),
        n_edges    = sum(vapply(stores, function(s) as.numeric(s@n_edges),
            numeric(1L))),
        type       = stores[[1L]]@type,
        directed   = stores[[1L]]@directed
    )
}

# Where each member's int IDs start in the union's int space.
.edge_offsets <- function(stores) {
    n <- vapply(stores, function(s) length(s@node_ids), integer(1L))
    as.integer(cumsum(c(0L, n))[seq_along(stores)])
}


# READ ####

# The members' edges in the union's int space, as one lazy query. Each
# member's own ops apply first; `source_id` names the member, from its uid,
# whatever its files' layout.
.edge_union_scan <- function(x) {
    from_id <- to_id <- NULL  # NSE
    qs <- Map(function(s, off) {
        storeRead(s, output = "arrow") |>
            dplyr::mutate(from_id = from_id + !!off, to_id = to_id + !!off,
                source_id = !!s@uid)
    }, x@stores, .edge_offsets(x@stores))
    # members may carry different edge columns; the union has them all
    cols <- unique(unlist(lapply(qs, names)))
    qs <- lapply(qs, function(q) {
        for (cl in setdiff(cols, names(q))) {
            q <- dplyr::mutate(q, !!cl := NA_real_)
        }
        dplyr::select(q, dplyr::all_of(cols))
    })
    Reduce(dplyr::union_all, qs)
}

#' @rdname storeRead
setMethod("storeRead", signature(store = "unionParquetEdgeStore"),
    function(store,
             output  = c("arrow", "arrowstream", "tibble", "igraph",
                         "nodes"),
             minimal = TRUE,
             ...) {
        output <- match.arg(output)
        if (output == "nodes") {
            out <- .edge_node_table(store, .edge_active_ints(store))
            return(out[, setdiff(names(out), "int_id"), with = FALSE])
        }
        ds <- .edge_union_scan(store)
        for (op in store@ops) {
            ds <- .ptabular_apply_op(ds, op)
        }
        .edge_read_output(store, ds, output, minimal)
    }
)

# Node attributes of union int IDs `i`, member by member, in the order of
# `i`: one column per name in `cols`, NA where a member lacks it.
.edge_union_node_attrs <- function(x, i, cols) {
    offs <- .edge_offsets(x@stores)
    k <- findInterval(i, offs + 1L)
    parts <- lapply(unique(k), function(m) {
        sel <- which(k == m)
        a <- .edge_node_table(x@stores[[m]], i[sel] - offs[[m]], cols)
        a <- a[, intersect(cols, names(a)), with = FALSE]
        a[, ".pos" := sel]
        a
    })
    out <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    for (cl in setdiff(cols, names(out))) out[, (cl) := NA]
    out[order(out$.pos), cols, with = FALSE]
}


# COMBINE ####

.edge_rbind2 <- function(x, y, ...) unionParquetEdgeStore(list(x, y))

#' @rdname rbind
#' @export
setMethod("rbind2", signature("parquetEdgeStore", "parquetEdgeStore"),
    .edge_rbind2)


# IDS / VAULT ####

#' @rdname remapIDs
#' @export
setMethod("remapIDs", signature(x = "ANY", y = "unionParquetEdgeStore"),
    function(x, y, ..., namespace = NULL, rename = NULL, ids = "cell") {
        if (ids != "cell") return(y)
        y@stores <- lapply(y@stores, function(s) {
            remapIDs(x, s, namespace = namespace, rename = rename, ids = ids)
        })
        y@node_ids <- remapIDs(y@node_ids, namespace = namespace,
            rename = rename)
        y
    }
)

#' @rdname storeUID
#' @export
setMethod("storeUID", signature("unionParquetEdgeStore"), function(x, ...) {
    unlist(lapply(x@stores, storeUID), use.names = FALSE)
})

setMethod("storeExists", signature("unionParquetEdgeStore"),
    function(x, all = TRUE, ...) {
    res <- vapply(x@stores, storeExists, FUN.VALUE = logical(1L))
    if (isTRUE(all)) all(res) else res
})

setMethod("storePaths", signature("unionParquetEdgeStore"), function(x, ...) {
    unlist(lapply(x@stores, storePaths), use.names = FALSE)
})

#' @rdname sourceAdopt
#' @export
setMethod("sourceContains", signature("gDirSource", "unionParquetEdgeStore"),
    function(src, store, ...) {
    all(vapply(store@stores, function(s) sourceContains(src, s),
        FUN.VALUE = logical(1L)))
})

#' @rdname sourceAdopt
#' @export
setMethod("sourceAdopt", signature("gDirSource", "unionParquetEdgeStore"),
    function(src, store, meta = NULL, giottosave = NULL, ...) {
    store@stores <- lapply(store@stores, function(s) {
        sourceAdopt(src, s, meta = meta, giottosave = giottosave, ...)
    })
    store
})

setMethod(".store_nostate", "unionParquetEdgeStore", function(x, ...) {
    x@ops <- list()
    x@params <- list()
    x@node_idx <- integer(0L)
    x@stores <- lapply(x@stores, .store_nostate)
    x
})

setMethod("show", signature(object = "unionParquetEdgeStore"),
    function(object) {
    cat(sprintf("<unionParquetEdgeStore> type=%s directed=%s, %d stores\n",
        object@type, object@directed, length(object@stores)))
    cat(sprintf("  on disk: %s nodes, %s edges\n",
        format(object@n_cells, big.mark = ","),
        format(object@n_edges, big.mark = ",")))
    if (.edge_has_ops(object)) {
        cat(sprintf("  view:    %s nodes selected\n",
            format(.edge_n_vertices(object), big.mark = ",")))
    }
    invisible(object)
})
