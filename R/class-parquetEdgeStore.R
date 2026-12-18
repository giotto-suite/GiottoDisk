#' @include class-dataStore.R class-parquetStore.R class-fileInputs.R
NULL

# DRAFT: parquetEdgeStore — disk-backed network store.
#
# Mirrors parquetExprStore in shape. Stores network edges in long-format
# parquet, nodes as int IDs into the store's `@node_ids`. Subsetting via
# @ops plus the `@node_idx` vertex selection. Materialization via
# storeRead(output = "igraph") performs match() rank in R on the
# subsetted edge set so the in-mem igraph only ever sees the vertices
# of the relevant subgraph.


# CLASS ####

#' @name parquetEdgeStore-class
#' @title Parquet Edge Store (streaming)
#' @description
#' S4 class for **disk-backed cell networks** stored as long-format Apache
#' Parquet. Edges name their nodes by integer; `@node_ids` holds the node
#' IDs in that order, as [parquetExprStore-class] holds `@cell_ids`.
#'
#' Edge schema (locked):
#'
#' | Column     | Type      | Meaning                          |
#' |------------|-----------|----------------------------------|
#' | `from_id`  | int32     | node int ID; canonical sort key  |
#' | `to_id`    | int32     | node int ID                      |
#' | `weight`   | float32   | edge weight (e.g. sNN Jaccard)   |
#' | `distance` | float32   | PCA / spatial Euclidean distance |
#'
#' On-disk layout:
#'
#' ```
#' <store_root>/                  # @path
#' ├── edges/                     # arrow::open_dataset reads here
#' │   └── source_id=<uid>/
#' │       └── *.parquet
#' └── nodes/                     # only with node attributes
#'     └── source_id=<uid>/
#'         └── *.parquet          # int_id + one column per attribute
#' ```
#'
#' The edges are partitioned by the store's `@uid`, as every other parquet
#' store is. `source_id` lives only in the path, so it costs no space on
#' disk, and it tells the stores of a combined network apart: each keeps its
#' own `int_id`s, resolved through its own `@node_ids`.
#'
#' Node `i` is `@node_ids[i]`. Networks over points are not stored here
#' (adr/0028), so the IDs are a cell count long and stay in memory.
#'
#' Node attributes are values computed with the network, such as a kNN's
#' distance to its k-th neighbour: fixed with the edges, written beside them
#' and read only when asked for (`storeRead(output = "nodes")`, or the
#' vertex attributes of `output = "igraph"` with `minimal = FALSE`).
#' Annotations of the cells themselves belong in cell metadata, joined by ID
#' where an analysis needs them.
#'
#' Undirected networks (sNN, Delaunay, radius) store each pair once,
#' `from_id <= to_id`, and are marked `directed = FALSE`; algorithms that
#' need both directions union the edges with their swap. Directed networks
#' (kNN) keep each edge as written, from a cell to its neighbour, and are
#' marked `directed = TRUE`. The writer only sorts edges; the caller gives
#' the canonical form and the direction.
#'
#' @slot n_cells numeric. Vertex count (= `length(node_ids)`).
#' @slot n_edges numeric. Edge count.
#' @slot node_ids character. Node IDs, in `int_id` order.
#' @slot node_attrs character. Names of the stored node attributes; empty
#'   for none.
#' @slot node_idx integer. The vertex selection of a subset view; empty
#'   for none.
#' @slot type character. One of "kNN", "sNN", "spatial".
#' @slot directed logical. `TRUE`: edges as written (kNN); `FALSE`: each
#'   undirected pair once.
#' @family store types
#' @seealso [parquetEdgeStore()]
NULL

setClass("parquetEdgeStore",
    contains = c("queryableStore", "parquetBase"),
    slots = list(
        n_cells  = "numeric",
        n_edges  = "numeric",
        node_ids = "character",
        node_attrs = "character",
        node_idx = "integer",
        type     = "character",
        directed = "logical"
    ),
    prototype = list(
        n_cells  = 0,
        n_edges  = 0,
        node_ids = character(0),
        node_attrs = character(0),
        node_idx = integer(0),
        type     = NA_character_,
        directed = FALSE
    )
)


# CONSTRUCTOR ####

#' @name parquetEdgeStore
#' @title Create a Parquet Edge Store handle
#' @description
#' Construct a [parquetEdgeStore-class] handle around an existing store
#' root, or a yet-to-be-written one (the directory and edge parquets
#' are materialized later by [storeWrite()], which also sets `@node_ids`).
#'
#' Typically not called directly — produced by [sourceWrite()] dispatching
#' on an edge input marker ([edgeDTInput()], [igraphInput()],
#' [nnSearchInput()]).
#' @param path character. Path to the store root directory. May not
#'   exist yet; [storeWrite()] creates it. Edge parquets are written into
#'   `<path>/edges/`.
#' @param type character. Network type ("kNN" / "sNN" / "spatial").
#' @param directed logical. `TRUE` for a directed network (kNN), `FALSE`
#'   (default) for an undirected one stored once per pair.
#' @param n_edges numeric. Edge count. Auto-counted lazily if NA.
#' @param ... additional slots passed to `new()`.
#' @return [parquetEdgeStore-class] object.
#' @family store constructors
#' @export
parquetEdgeStore <- function(
    path     = .dump_tempfile(),
    type     = c("kNN", "sNN", "spatial"),
    directed = FALSE,
    n_edges  = NA_real_,
    ...
) {
    type <- match.arg(type)
    new("parquetEdgeStore",
        path     = path,
        n_edges  = as.numeric(n_edges),
        type     = type,
        directed = as.logical(directed),
        ...
    )
}


# INITIALIZE ####

setMethod("initialize", signature("parquetEdgeStore"),
    function(.Object, ...) {
        .Object <- callNextMethod(.Object, ...)

        # read_fun reads <path>/edges/ — handles file-or-dir
        if (.is_empty_fun(.Object@read_fun)) {
            .Object@read_fun <- function(x, ...) {
                arrow::open_dataset(sources = file.path(x, "edges"), ...)
            }
        }

        if (.Object@n_cells == 0) {
            .Object@n_cells <- as.numeric(length(.Object@node_ids))
        }

        # lazy n_edges
        if (is.na(.Object@n_edges)) {
            .Object@n_edges <- tryCatch(
                as.numeric(.dplyr_nrow(.Object@read_fun(.Object@path))),
                error = function(e) NA_real_
            )
        }
        .Object
    }
)

# One of the store's datasets: `"edges"`, or `"nodes"` for node attributes.
# Stores written before GiottoDisk 0.0.0.11 have a `nodes/` dataset holding
# their IDs too, read once on load (.update_edge_node_ids()).
.edge_dir <- function(x, what = "edges") file.path(x@path, what)


# NODE ATTRIBUTES ####
#
# Values computed with the network (adr/0028): written once beside the edges,
# keyed by int_id under the store's source_id, and never edited -- a network
# with other attributes is another network. Cell annotations stay in cell
# metadata.

.edge_check_nodes <- function(nodes, site) {
    if (is.null(nodes) || is.character(nodes)) return(invisible(NULL))
    if (!is.data.frame(nodes) || !"node_id" %in% names(nodes)) {
        stop("[", site, "] `nodes` must be node IDs or a table with a ",
            "`node_id` column", call. = FALSE)
    }
    if (anyDuplicated(nodes$node_id)) {
        stop("[", site, "] `nodes` repeats a node_id", call. = FALSE)
    }
    invisible(NULL)
}

# An igraph's vertices: IDs (names, else vertex numbers) and, when it has any
# other vertex attributes, a node attribute table.
.igraph_nodes <- function(g) {
    a <- igraph::vertex_attr(g)
    ids <- a$name %||% as.character(seq_len(igraph::vcount(g)))
    a$name <- NULL
    attrs <- if (length(a)) {
        data.table::data.table(node_id = as.character(ids),
            data.table::as.data.table(a))
    }
    list(node_id = as.character(ids), node_attrs = attrs)
}

# Write the attribute table for `node_ids`; nodes it does not cover get NA.
.edge_write_node_attrs <- function(store, node_ids, node_attrs) {
    store@node_attrs <- character(0L)
    if (is.null(node_attrs)) return(store)
    .edge_check_nodes(node_attrs, "storeWrite")
    a <- data.table::as.data.table(node_attrs)
    cols <- setdiff(names(a), "node_id")
    if (!length(cols)) return(store)
    reserved <- intersect(cols, c("int_id", "source_id"))
    if (length(reserved)) {
        stop("[storeWrite] node attribute names are reserved: ",
            toString(reserved), call. = FALSE)
    }
    out <- a[match(node_ids, as.character(a$node_id)), cols, with = FALSE]
    out <- data.table::data.table(int_id = seq_along(node_ids), out)
    .write_parquet(store, out, dir = .edge_dir(store, "nodes"))
    store@node_attrs <- cols
    store
}

# The attribute table of int IDs `i`, in that order: int_id, node_id and
# one column per attribute (the stored ones, or `cols`).
.edge_node_table <- function(x, i, cols = x@node_attrs) {
    int_id <- NULL  # NSE
    i <- as.integer(i)
    out <- data.table::data.table(int_id = i, node_id = .edge_node_ids(x, i))
    cols <- intersect(cols, x@node_attrs)
    if (!length(cols) || !length(i)) return(out)
    if (methods::.hasSlot(x, "stores")) {
        return(cbind(out, .edge_union_node_attrs(x, i, cols)))
    }
    a <- arrow::open_dataset(.edge_dir(x, "nodes")) |>
        dplyr::select(dplyr::all_of(c("int_id", cols))) |>
        dplyr::filter(int_id %in% !!i) |>
        dplyr::collect() |>
        data.table::as.data.table()
    cbind(out, a[match(i, a$int_id), cols, with = FALSE])
}


# INPUT MARKERS ####
#
# Same convention as class-fileInputs.R: edgeInput is a VIRTUAL base;
# concrete markers wrap an in-mem source via @params$data. In-mem
# inputs are a nonstandard escape hatch in the framework but the right
# shape for network construction — networks are typically produced
# in-memory by RANN / dbscan / igraph and never serialize to a 10x-
# style standard layout.


#' @name edgeInput-class
#' @title Base class for edge-table inputs
#' @description Virtual parent of [edgeDTInput-class], [igraphInput-class],
#'   [nnSearchInput-class].
#' @slot from_col,to_col character. Endpoint columns in the source.
#' @slot weight_col,distance_col character or NULL. Optional attr cols.
#' @slot nodes character, data.frame or NULL. The full node set, kept so
#'   nodes without edges survive the write: IDs, or a table with a `node_id`
#'   column whose other columns are node attributes. NULL takes the edges'
#'   endpoints.
#' @family store types
NULL

setClass("edgeInput",
    contains = c("fileStore", "VIRTUAL"),
    slots = list(
        from_col     = "character",
        to_col       = "character",
        weight_col   = "ANY",
        distance_col = "ANY",
        nodes        = "ANY"
    ),
    prototype = list(
        from_col     = "from",
        to_col       = "to",
        weight_col   = NULL,
        distance_col = NULL,
        nodes        = NULL
    )
)


# * edgeDTInput ####
setClass("edgeDTInput", contains = "edgeInput")

#' @name edgeDTInput
#' @title Wrap an in-memory data.table as an edge input
#' @param dt data.table with edge rows.
#' @param from_col,to_col character. Column names holding endpoint IDs.
#' @param weight_col,distance_col character or NULL.
#' @param nodes character, data.frame or NULL. Every node, including any
#'   without edges: their IDs, or a table with a `node_id` column whose other
#'   columns become node attributes. NULL takes the endpoints of `dt`.
#' @return [edgeDTInput-class] object.
#' @family store constructors
#' @export
edgeDTInput <- function(dt,
                        from_col     = "from",
                        to_col       = "to",
                        weight_col   = NULL,
                        distance_col = NULL,
                        nodes        = NULL) {
    checkmate::assert_data_frame(dt, min.rows = 1L)
    stopifnot(from_col %in% names(dt), to_col %in% names(dt))
    .edge_check_nodes(nodes, "edgeDTInput")
    new("edgeDTInput",
        path         = .dump_tempfile(),
        params       = list(data = dt),
        from_col     = from_col,
        to_col       = to_col,
        weight_col   = weight_col,
        distance_col = distance_col,
        nodes        = nodes
    )
}


# * igraphInput ####
setClass("igraphInput", contains = "edgeInput")

#' @name igraphInput
#' @title Wrap an in-memory igraph as an edge input
#' @description
#' Extracts edges via `igraph::as_data_frame()` at write time; vertex
#' `name`s (or the vertex numbers, without names) become the node IDs and
#' other vertex attributes become node attributes.
#' @param g `igraph` object.
#' @param weight_attr,distance_attr character or NULL.
#' @return [igraphInput-class] object.
#' @family store constructors
#' @export
igraphInput <- function(g,
                        weight_attr   = "weight",
                        distance_attr = NULL) {
    checkmate::assert_class(g, "igraph")
    new("igraphInput",
        path         = .dump_tempfile(),
        params       = list(data = g),
        from_col     = "from",
        to_col       = "to",
        weight_col   = weight_attr,
        distance_col = distance_attr
    )
}


# * nnSearchInput ####
setClass("nnSearchInput", contains = "edgeInput")

#' @name nnSearchInput
#' @title Wrap an RANN / dbscan kNN result as an edge input
#' @description
#' Expects a list with `nn.idx` (n x k integer) and `nn.dists`
#' (n x k float). Each input row expands to k edges at write time.
#' @param nn list with `nn.idx`, `nn.dists`.
#' @param cell_ids character. Vertex labels matching rows of `nn.idx`.
#' @return [nnSearchInput-class] object.
#' @family store constructors
#' @export
nnSearchInput <- function(nn, cell_ids) {
    stopifnot(is.list(nn), all(c("nn.idx", "nn.dists") %in% names(nn)))
    if (length(cell_ids) != nrow(nn$nn.idx)) {
        stop("[nnSearchInput] length(cell_ids) must equal nrow(nn$nn.idx)",
             call. = FALSE)
    }
    new("nnSearchInput",
        path         = .dump_tempfile(),
        params       = list(data = nn, cell_ids = cell_ids),
        from_col     = "from",
        to_col       = "to",
        weight_col   = NULL,
        distance_col = "distance"
    )
}


# STOREWRITE DISPATCH ####
#
# sourceWrite(gsource, inp, store_type = "parquetEdge", ...) routes to
# storeWrite(parquetEdgeStore, inp, ...). Shape:
#   (i) coerce input -> data.table of edges with string IDs + node universe
#   (ii) the universe becomes @node_ids; int ID = position in it
#   (iii) substitute int IDs into edges
#   (iv) sort by (from_id, to_id); the caller gives canonical edges
#   (v) write edge parquet

#' @rdname storeWrite
setMethod("storeWrite",
    signature(store = "parquetEdgeStore", data = "edgeInput"),
    function(store, data,
             type = c("kNN", "sNN", "spatial"),
             directed = FALSE,
             node_universe = NULL,
             node_attrs = NULL,
             ...) {
        type <- match.arg(type)

        # Coerce input -> (edges DT, node universe). Caller is expected
        # to have produced canonical edges (e.g. .undirected_unique on
        # the Giotto side for sNN/Delaunay) before reaching here.
        ext <- .edge_input_to_dt(data)
        edges <- ext$edges
        nodes <- node_universe %null% ext$node_ids
        node_attrs <- node_attrs %null% ext$node_attrs

        # Rename input's endpoint cols to canonical names so the core
        # writer can be column-agnostic across input markers.
        if (data@from_col != "from") {
            data.table::setnames(edges, data@from_col, "from")
        }
        if (data@to_col != "to") {
            data.table::setnames(edges, data@to_col, "to")
        }
        if (!is.null(data@weight_col) && data@weight_col %in% names(edges) &&
            data@weight_col != "weight") {
            data.table::setnames(edges, data@weight_col, "weight")
        }
        if (!is.null(data@distance_col) && data@distance_col %in% names(edges) &&
            data@distance_col != "distance") {
            data.table::setnames(edges, data@distance_col, "distance")
        }

        .edge_storewrite_core(
            store = store, edges = edges, nodes = nodes,
            node_attrs = node_attrs, type = type, directed = directed
        )
    }
)


#' @rdname storeWrite
#' @description
#' Direct data.table dispatch: the in-memory caller (e.g. GiottoClass's
#' `createNetwork()` machinery) hands a pre-canonicalized edge data.table with
#' character `from` / `to` columns plus optional `weight` / `distance` /
#' `shared`. Trusts the caller for canonical form — no swap, no dedup.
#' `node_attrs` is a table with a `node_id` column and one column per node
#' attribute.
setMethod("storeWrite",
    signature(store = "parquetEdgeStore", data = "data.table"),
    function(store, data,
             type = c("kNN", "sNN", "spatial"),
             directed = FALSE,
             node_universe = NULL,
             node_attrs = NULL,
             ...) {
        type <- match.arg(type)
        if (!all(c("from", "to") %in% names(data))) {
            stop("[storeWrite(parquetEdgeStore, data.table)] `data` must ",
                 "have `from` and `to` columns.", call. = FALSE)
        }
        nodes <- node_universe %null%
            as.character(unique(c(data$from, data$to)))
        .edge_storewrite_core(
            store = store, edges = data, nodes = nodes,
            node_attrs = node_attrs, type = type, directed = directed
        )
    }
)


#' @rdname storeWrite
#' @description
#' igraph dispatch: extracts edges via `igraph::as_data_frame()`, the
#' vertex universe via `V(g)$name` and the other vertex attributes as node
#' attributes, then delegates to the data.table path. Directedness defaults to `igraph::is_directed(data)` if not
#' explicitly passed. Used by GiottoClass's network setters when a
#' giotto object has a gsource backend.
setMethod("storeWrite",
    signature(store = "parquetEdgeStore", data = "igraph"),
    function(store, data,
             type = c("kNN", "sNN", "spatial"),
             directed = NULL,
             node_universe = NULL,
             node_attrs = NULL,
             ...) {
        type <- match.arg(type)
        if (is.null(directed)) directed <- igraph::is_directed(data)

        edge_dt <- data.table::as.data.table(
            igraph::as_data_frame(data, what = "edges")
        )
        # Preserve isolated vertices: full vertex set comes from V(g),
        # not just unique(c(from, to)).
        v <- .igraph_nodes(data)
        storeWrite(store, edge_dt,
            type = type,
            directed = directed,
            node_universe = node_universe %null% v$node_id,
            node_attrs = node_attrs %null% v$node_attrs,
            ...)
    }
)


# Core write logic shared by edgeInput + data.table storeWrite paths.
# Assumes:
#   - `edges` has columns "from"/"to" with character node IDs, plus any
#     optional payload cols (weight, distance, shared, ...).
#   - `nodes` is the full vertex universe (character).
#   - Caller is responsible for canonicalization. `directed` here is
#     pure metadata — recorded on @directed for readers, never gates
#     processing.
.edge_storewrite_core <- function(store, edges, nodes, node_attrs = NULL,
        type, directed) {
    from <- to <- NULL  # NSE

    # Node i is node_ids[i]. Point networks, which would not fit here, are
    # built per patch rather than stored (adr/0028).
    node_ids <- as.character(nodes)
    store <- .edge_write_node_attrs(store, node_ids, node_attrs)

    # --- substitute char -> int via match() ------------------------
    edges <- data.table::copy(edges)
    edges[, from_id := match(as.character(from), node_ids)]
    edges[, to_id   := match(as.character(to),   node_ids)]
    edges[, c("from", "to") := NULL]
    data.table::setcolorder(edges, c("from_id", "to_id"))
    # Sort once on storage-canonical key.
    data.table::setorder(edges, from_id, to_id)

    # --- write edge parquet ----------------------------------------
    .write_parquet(store, edges, dir = .edge_dir(store))

    # --- assemble store handle -------------------------------------
    store@node_ids <- node_ids
    store@n_cells  <- as.numeric(length(node_ids))
    store@n_edges  <- as.numeric(nrow(edges))
    store@type     <- type
    store@directed <- as.logical(directed)
    store
}


# helper — pull edges out of any edgeInput subclass
.edge_input_to_dt <- function(inp) {
    if (inherits(inp, "edgeDTInput")) {
        dt <- data.table::as.data.table(inp@params$data)
        # a given node set keeps nodes without edges
        nodes <- inp@nodes
        if (is.data.frame(nodes)) {
            return(list(edges = dt, node_ids = as.character(nodes$node_id),
                node_attrs = nodes))
        }
        node_universe <- as.character(nodes %null%
            unique(c(dt[[inp@from_col]], dt[[inp@to_col]])))
        list(edges = dt, node_ids = node_universe)

    } else if (inherits(inp, "igraphInput")) {
        g <- inp@params$data
        dt <- data.table::as.data.table(
            igraph::as_data_frame(g, what = "edges")
        )
        v <- .igraph_nodes(g)
        list(edges = dt, node_ids = v$node_id, node_attrs = v$node_attrs)

    } else if (inherits(inp, "nnSearchInput")) {
        nn <- inp@params$data
        cell_ids <- inp@params$cell_ids
        n  <- nrow(nn$nn.idx); k <- ncol(nn$nn.idx)
        dt <- data.table::data.table(
            from     = rep(cell_ids, each = k),
            to       = cell_ids[as.integer(t(nn$nn.idx))],
            distance = as.numeric(t(nn$nn.dists))
        )
        list(edges = dt, node_ids = as.character(cell_ids))

    } else {
        stop("[.edge_input_to_dt] unhandled input class: ",
             class(inp)[[1L]], call. = FALSE)
    }
}


# STOREREAD — five output modes ####
#
# arrow       : lazy dataset, raw int IDs
# arrowstream : nanoarrow_array_stream over that dataset, raw int IDs
# tibble      : collected data.table, character IDs (from @node_ids)
# igraph      : in-mem igraph; int internals + character V(g)$name, plus
#               the node attributes with minimal = FALSE
# nodes       : data.table of the view's nodes, node_id + node attributes
#
# All five apply @ops first (subsetting). For tibble + igraph, the
# rank step uses match() on the subsetted edge set so the in-mem
# materialized object only sees int32 IDs over the relevant subgraph.
#
# arrowstream exists for readers outside R -- an Arrow C Data Interface
# consumer pulls batches from it, so `@ops` are honoured by a caller that
# never sees this object. Handing out `@path` instead would read the files
# as they sit on disk, which a pending subset is not.
#
# It is a nanoarrow stream rather than an arrow RecordBatchReader so the
# contract does not name the engine that produced it: a later DuckDB- or
# SedonaDB-routed result can be returned through the same output, and
# sedona's view-typed columns pass through without R arrow touching them.
# A stream reads once and cannot be narrowed further without losing the
# source; narrowing belongs on the store or on output = "arrow".

#' @rdname storeRead
setMethod("storeRead", signature(store = "parquetEdgeStore"),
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

        # Open the edges dataset via inherited queryableStore path,
        # then apply @ops manually (we don't extend parquetStore, so
        # .pbase_storeread_processing isn't in our dispatch chain).
        ds <- callNextMethod(store, output = "query", ...)
        for (op in store@ops) {
            ds <- .ptabular_apply_op(ds, op)
        }
        .edge_read_output(store, ds, output, minimal)
    }
)

# The output modes after the scan, shared with unionParquetEdgeStore: `ds` is
# the store's edges with its ops applied.
.edge_read_output <- function(store, ds, output, minimal) {
    if (output == "arrow") return(ds)

    # `source_id` comes from the partition path; it keys stores within a
    # combined read and means nothing once the IDs are resolved
    if ("source_id" %in% names(ds)) {
        ds <- dplyr::select(ds, -dplyr::all_of("source_id"))
    }

    # Narrow to the edge columns for the two outputs whose consumer
    # cannot reshape afterwards: an igraph, and a stream already in the
    # hands of a foreign reader.
    if (output %in% c("igraph", "arrowstream") && isTRUE(minimal)) {
        keep <- c("from_id", "to_id")
        if ("weight" %in% names(ds)) keep <- c(keep, "weight")
        ds <- dplyr::select(ds, dplyr::all_of(keep))
    }

    if (output == "arrowstream") {
        return(nanoarrow::as_nanoarrow_array_stream(ds))
    }

    edges_dt <- data.table::as.data.table(dplyr::collect(ds))

    if (output == "tibble") {
        return(.edge_relabel_char(edges_dt, store))
    }

    # igraph
    .edge_to_igraph(edges_dt, store, directed = store@directed,
                    universe = store@node_idx,
                    attrs = !isTRUE(minimal))
}


# The node IDs of int IDs `i` (all when NULL). Every read of a node ID --
# returned to a caller, or matched against IDs a caller passed in -- goes
# through here, so a combined store can answer it across its members.
.edge_node_ids <- function(x, i = NULL) {
    if (is.null(i)) x@node_ids else x@node_ids[i]
}

# Replace int_id columns with character node IDs.
# Returns a fresh data.table preserving any extra columns (weight, distance).
.edge_relabel_char <- function(edges_dt, x) {
    edges_dt$from_id <- .edge_node_ids(x, edges_dt$from_id)
    edges_dt$to_id   <- .edge_node_ids(x, edges_dt$to_id)
    edges_dt
}


# Build an igraph from a subsetted edge table.
# Strategy: rank node ints down to a dense 1..V range over the actually
# referenced vertices (so the in-mem igraph never sees billion-scale
# ids). Set V(g)$name from the node IDs so callers can address vertices
# by their original character barcodes.
.edge_to_igraph <- function(edges_dt, x, directed = FALSE,
                            universe = integer(0), attrs = FALSE) {
    # Vertices come from the recorded selection when there is one, unioned
    # with whatever the edges reference. Inferring purely from edges is
    # right for a store read whole -- it is what keeps an in-memory graph
    # from holding a vertex per node on disk -- but it drops a selected
    # vertex that lost all its edges, which makes an ID subset return fewer
    # ids than were asked for. The union is bounded by the selection, so the
    # scale property survives.
    used_ints <- sort(unique(c(
        as.integer(universe), edges_dt$from_id, edges_dt$to_id
    )))

    # match() rank — faster than setNames(seq..., used)[as.character(...)]
    edges_dt$from_id <- match(edges_dt$from_id, used_ints)
    edges_dt$to_id   <- match(edges_dt$to_id,   used_ints)

    # vertices DF: first col is the vertex identifier (the ranks
    # 1..V that we just substituted into edges_dt). `name` is an
    # attribute igraph sets on V(g)$name automatically.
    v_df <- data.frame(
        id   = seq_along(used_ints),
        name = .edge_node_ids(x, used_ints),
        stringsAsFactors = FALSE
    )
    if (isTRUE(attrs) && length(x@node_attrs)) {
        a <- .edge_node_table(x, used_ints)
        v_df <- cbind(v_df, as.data.frame(a[, x@node_attrs, with = FALSE]))
    }

    igraph::graph_from_data_frame(edges_dt,
                                  directed = directed,
                                  vertices = v_df)
}


# SUBSETTING ####
#
# `[` follows igraph's adjacency-style semantics, with one-arg shorthand
# for the common induced-subgraph case:
#
#   x[v_set]                # induced subgraph (both endpoints in v_set)
#   x[v_a, v_b]             # from/to slice (matrix-shape)
#   x[, v]                  # to-endpoint filter
#   x[from = v, to = u]     # explicit named form (same as x[v, u])
#   x[..., negate = TRUE]   # complement of the above
#
# For undirected stores (`@directed = FALSE`) we store edges in canonical
# `from_id <= to_id` form. All asymmetric slices OR both orientations
# so the user-visible behavior matches an in-mem igraph on a symmetric
# graph — the canonical-storage detail doesn't leak.

# helper — translate a character or numeric vertex-id vector to the
# int_id space used in the edges parquet.
.edge_vset_to_int <- function(x, ids) {
    if (is.null(ids)) return(NULL)
    if (is.numeric(ids)) return(as.integer(ids))
    which(.edge_node_ids(x) %in% ids)
}

# The vertex set the store is currently a view of, as internal ints.
# Empty `@node_idx` means "not narrowed": every node.
.edge_node_universe <- function(x) {
    if (length(x@node_idx) > 0L) return(x@node_idx)
    seq_along(x@node_ids)
}

# Record a vertex selection on the view.
#
# `[` pushes an edge filter, which is what narrowing MEANS for the edges but
# says nothing about the vertices: a selected vertex whose partners were all
# dropped leaves no trace in the edge table, and the graph rebuilt from those
# edges would silently be missing it. Asking for N ids should not return fewer
# than N of them. So the selection is kept as view state alongside the filter,
# the same split `parquetExprStore` draws between `@cell_idx` and `@ops`.
.edge_record_vset <- function(x, v_int, negate = FALSE) {
    if (isTRUE(negate)) {
        x@node_idx <- setdiff(.edge_node_universe(x), v_int)
        return(x)
    }
    x@node_idx <- if (length(x@node_idx) == 0L) {
        as.integer(v_int)              # intersecting with "everything"
    } else {
        intersect(x@node_idx, v_int)
    }
    x
}

# helper — induced-subgraph filter (both endpoints in v_int).
# Works for canonical undirected storage without OR because the AND
# requirement catches both orientations regardless.
.edge_induced_op <- function(v_int, negate = FALSE) {
    from_id <- to_id <- NULL  # NSE
    expr <- bquote(from_id %in% .(v_int) & to_id %in% .(v_int))
    if (isTRUE(negate)) expr <- bquote(!(.(expr)))
    list(type = "filter", expr = expr)
}

# helper — directed/undirected adjacency slice (x[v_a, v_b]).
# For undirected canonical storage, also matches the swapped orientation.
.edge_slice_op <- function(v_a_int, v_b_int, directed, negate = FALSE) {
    from_id <- to_id <- NULL  # NSE
    expr <- if (isTRUE(directed)) {
        bquote(from_id %in% .(v_a_int) & to_id %in% .(v_b_int))
    } else {
        bquote(
            (from_id %in% .(v_a_int) & to_id %in% .(v_b_int)) |
            (from_id %in% .(v_b_int) & to_id %in% .(v_a_int))
        )
    }
    if (isTRUE(negate)) expr <- bquote(!(.(expr)))
    list(type = "filter", expr = expr)
}

# helper — single-endpoint filter (from = ... or to = ... alone).
# For undirected, "edge has v as an endpoint" — match either side.
.edge_endpoint_op <- function(v_int, side, directed, negate = FALSE) {
    from_id <- to_id <- NULL  # NSE
    expr <- if (!isTRUE(directed)) {
        bquote(from_id %in% .(v_int) | to_id %in% .(v_int))
    } else if (side == "from") {
        bquote(from_id %in% .(v_int))
    } else {
        bquote(to_id %in% .(v_int))
    }
    if (isTRUE(negate)) expr <- bquote(!(.(expr)))
    list(type = "filter", expr = expr)
}

# --- single-arg forms: x[v_set] = induced subgraph ----------------

setMethod("[",
    signature(x = "parquetEdgeStore", i = "character",
              j = "missing", drop = "missing"),
    function(x, i, j, ..., negate = FALSE, drop) {
        v_int <- .edge_vset_to_int(x, i)
        x@ops <- c(x@ops, list(.edge_induced_op(v_int, negate = negate)))
        .edge_record_vset(x, v_int, negate = negate)
    }
)

setMethod("[",
    signature(x = "parquetEdgeStore", i = "numeric",
              j = "missing", drop = "missing"),
    function(x, i, j, ..., negate = FALSE, drop) {
        v_int <- .edge_vset_to_int(x, i)
        x@ops <- c(x@ops, list(.edge_induced_op(v_int, negate = negate)))
        .edge_record_vset(x, v_int, negate = negate)
    }
)

# --- two-arg forms: x[i, j] = from/to slice -----------------------
# Register all four char/num combinations so dispatch is unambiguous.

.parquetedge_slice_method <- function(x, i, j, ..., negate = FALSE, drop) {
    v_a <- .edge_vset_to_int(x, i)
    v_b <- .edge_vset_to_int(x, j)
    x@ops <- c(x@ops, list(.edge_slice_op(
        v_a, v_b, directed = x@directed, negate = negate
    )))
    x
}

setMethod("[",
    signature(x = "parquetEdgeStore", i = "character",
              j = "character", drop = "missing"),
    .parquetedge_slice_method)
setMethod("[",
    signature(x = "parquetEdgeStore", i = "numeric",
              j = "numeric", drop = "missing"),
    .parquetedge_slice_method)
setMethod("[",
    signature(x = "parquetEdgeStore", i = "character",
              j = "numeric", drop = "missing"),
    .parquetedge_slice_method)
setMethod("[",
    signature(x = "parquetEdgeStore", i = "numeric",
              j = "character", drop = "missing"),
    .parquetedge_slice_method)

# --- x[, j] = to-endpoint filter ----------------------------------

.parquetedge_to_method <- function(x, i, j, ..., negate = FALSE, drop) {
    v_int <- .edge_vset_to_int(x, j)
    x@ops <- c(x@ops, list(.edge_endpoint_op(
        v_int, side = "to", directed = x@directed, negate = negate
    )))
    x
}

setMethod("[",
    signature(x = "parquetEdgeStore", i = "missing",
              j = "character", drop = "missing"),
    .parquetedge_to_method)
setMethod("[",
    signature(x = "parquetEdgeStore", i = "missing",
              j = "numeric", drop = "missing"),
    .parquetedge_to_method)

# --- x[from = ..., to = ...] = explicit named form ----------------
# Same observable behavior as x[i, j], routed through named args for
# callers who prefer the explicit shape.

setMethod("[",
    signature(x = "parquetEdgeStore", i = "missing",
              j = "missing", drop = "missing"),
    function(x, i, j, ..., from = NULL, to = NULL,
             negate = FALSE, drop) {
        f_int <- .edge_vset_to_int(x, from)
        t_int <- .edge_vset_to_int(x, to)
        if (is.null(f_int) && is.null(t_int)) return(x)
        if (!is.null(f_int) && !is.null(t_int)) {
            x@ops <- c(x@ops, list(.edge_slice_op(
                f_int, t_int, directed = x@directed, negate = negate
            )))
        } else if (!is.null(f_int)) {
            x@ops <- c(x@ops, list(.edge_endpoint_op(
                f_int, side = "from", directed = x@directed,
                negate = negate
            )))
        } else {
            x@ops <- c(x@ops, list(.edge_endpoint_op(
                t_int, side = "to", directed = x@directed,
                negate = negate
            )))
        }
        x
    }
)


# spatIDs ####
# Expose node IDs (character barcodes) for parquetEdgeStore. GiottoClass's
# spatIDs methods on nnNetObj / spatialNetworkObj can delegate to this
# method when the network's @network slot is a parquetEdgeStore instead
# of an in-memory igraph (see GiottoClass `methods-IDs.R`).
#
# Active-subset semantics: when `@ops` is empty (no subset pending), all
# node IDs are returned — preserves isolated vertices. With
# @ops pending, only nodes referenced by surviving edges are returned,
# matching how `igraph::V` behaves on a subgraph.
#
# What this answers is *node* identity — it reads `@node_ids` and has
# no opinion on what the nodes are. That it is reached through spatIDs() is
# only right while every network in the suite is over cells. A feature-keyed
# network would want featIDs() on the container with this same body behind it;
# the generic the caller picks is what supplies the entity type, as
# parquetGeomBase already does with poly_ID vs feat_ID.

#' @rdname spatIDs-generic
#' @export
setMethod("spatIDs", signature(x = "parquetEdgeStore"), function(x, ...) {
    unique(.edge_node_ids(x, .edge_active_ints(x)))
})

# The int IDs of the nodes the store is a view of, ascending.
.edge_active_ints <- function(x) {
    int_id <- from_id <- to_id <- NULL  # NSE
    # A recorded vertex selection is the answer outright: it is what the
    # caller asked for, it needs no edge scan, and unlike the edge-derived
    # path below it still counts a vertex whose partners were dropped.
    if (length(x@node_idx) > 0L) return(sort(unique(x@node_idx)))
    if (!.edge_has_ops(x)) return(seq_along(x@node_ids))

    # Subset is pending — read active edges (storeRead applies @ops) and
    # collect the int IDs they reference.
    edges <- storeRead(x, output = "arrow")
    used <- dplyr::union(
        edges |> dplyr::select(int_id = from_id),
        edges |> dplyr::select(int_id = to_id)
    ) |>
        dplyr::collect() |>
        dplyr::pull(int_id)
    sort(unique(as.integer(used)))
}


# Whether a read of `x` is narrowed by pending ops: its own, or for a union
# any of its members'.
.edge_has_ops <- function(x) {
    length(x@ops) > 0L || (methods::.hasSlot(x, "stores") &&
        any(vapply(x@stores, .edge_has_ops, logical(1L))))
}


# DIM / SHOW ####

# `@n_edges` and `@n_cells` describe the FILE. They are set when the store is
# written and never move, so once a subset queues an op they stop describing
# what the store is a view of. These helpers answer for the view.

# Active edges: the count after pending ops, which needs the scan the ops
# were deferred to avoid -- so it is only paid when there are ops to apply.
# Returns a double, as the other stores' `nrow()` does, so an edge count
# past 2^31 is representable.
#' @keywords internal
#' @noRd
.edge_n_active <- function(x) {
    if (!.edge_has_ops(x)) return(as.numeric(x@n_edges))
    .dplyr_nrow(storeRead(x, output = "arrow"))
}

# Active vertices. A recorded selection answers exactly and for free; with
# ops but no selection (a from/to slice, say) the vertex set is whatever the
# surviving edges reference, which is what `spatIDs()` already computes.
#' @keywords internal
#' @noRd
.edge_n_vertices <- function(x) {
    if (length(x@node_idx) > 0L) return(as.numeric(length(x@node_idx)))
    if (!.edge_has_ops(x)) return(as.numeric(x@n_cells))
    as.numeric(length(spatIDs(x)))
}

setMethod("dim", signature(x = "parquetEdgeStore"), function(x) {
    c(.edge_n_active(x), 4)
})

setMethod("nrow", signature(x = "parquetEdgeStore"), function(x) {
    .edge_n_active(x)
})

setMethod("show", signature(object = "parquetEdgeStore"), function(object) {
    cat(sprintf("<parquetEdgeStore> type=%s directed=%s\n",
                object@type, object@directed))
    # deliberately the on-disk figures and labelled as such: `show()` is
    # reached implicitly at the prompt and should not trigger the scan that
    # the active counts would need. The pending-ops line below says the view
    # differs; `nrow()` / `spatIDs()` answer for it.
    cat(sprintf("  on disk: %s nodes, %s edges\n",
                format(object@n_cells, big.mark = ","),
                format(object@n_edges, big.mark = ",")))
    cat(sprintf("  path:    %s\n", object@path))
    if (length(object@ops) > 0L) {
        cat(sprintf("  ops:     %d pending (view is narrower)\n",
                    length(object@ops)))
    }
    if (length(object@node_idx) > 0L) {
        cat(sprintf("  view:    %s nodes selected\n",
                    format(length(object@node_idx), big.mark = ",")))
    }
})

# as.igraph ####

# Registered on igraph's S3 generic rather than exposed as a new GiottoDisk
# verb, so GiottoClass can read a backed network by dispatch instead of
# calling `GiottoDisk::storeRead()` on a package it only Suggests.
# `as.igraph()` on a `spatialNetworkObj` / `nnNetObj` returns @network when it
# already holds a graph and otherwise hands the slot contents straight here.
#
# `minimal` keeps the storeRead() default and stays reachable through `...`.

#' @title Coerce a parquetEdgeStore to igraph
#' @name as.igraph.parquetEdgeStore
#' @description Read a backed network into an in-memory `igraph`. Equivalent
#' to `storeRead(x, output = "igraph")`, registered so that `as.igraph()` on a
#' network subobject with a backed `@network` resolves without the caller
#' naming this package.
#' @param x `parquetEdgeStore`
#' @param \dots passed to [storeRead()], e.g. `minimal`
#' @returns igraph
#' @seealso [storeRead()]
#' @exportS3Method igraph::as.igraph
as.igraph.parquetEdgeStore <- function(x, ...) {
    storeRead(x, output = "igraph", ...)
}


# as.data.table ####

# The edge-table counterpart of as.igraph() above, registered for the same
# reason: `as.data.table()` on a network subobject hands the `@network`
# contents here when they are backed.
#
# The from_id/to_id -> from/to rename lives on this side because the edge
# schema is this package's. GiottoClass's edge-table contract is from/to --
# what `igraph::as_data_frame(what = "edges")` produces for an in-memory
# network -- so a caller cannot tell which carrier answered.

#' @title Coerce a parquetEdgeStore to a data.table
#' @name as.data.table.parquetEdgeStore
#' @description Read a backed network into an in-memory edge table with
#' character node IDs. Equivalent to `storeRead(x, output = "tibble")` with the
#' endpoint columns renamed to the `from`/`to` the rest of the suite expects.
#' Registered so that `as.data.table()` on a network subobject with a backed
#' `@network` resolves without the caller naming this package.
#' @param x `parquetEdgeStore`
#' @param \dots passed to [storeRead()]
#' @returns data.table with `from`, `to`, and any edge attributes stored
#' alongside them (e.g. `weight`, `distance`)
#' @seealso [storeRead()]
#' @exportS3Method data.table::as.data.table
as.data.table.parquetEdgeStore <- function(x, ...) {
    dt <- storeRead(x, output = "tibble", ...)
    data.table::setnames(dt, c("from_id", "to_id"), c("from", "to"),
        skip_absent = TRUE)
    dt[]
}
