
#' @name storeRead
#' @title Read a `dataStore`
#' @description
#' Read from a `dataStore` inheriting object. The output should be a useful
#' representation of the contained data.
#' @param store `dataStore` inheriting object
#' @param extent `SpatExtent` to filter on (optional)
#' @param tile_idx `integerlike` (optional) specific tile number(s) to read
#' @param fields `character` (optional) specific fields/columns to read
#' @param output `character` (default = "query"). Format to get values in:
#'
#'   * "query" - produces an arrow lazy query
#'   * "arrowstream" - (`parquetEdgeStore` only) a
#'      `nanoarrow_array_stream` over the same query, with `@ops`
#'      already applied. Intended for a reader outside R: the batches can
#'      be pulled across the Arrow C Data Interface, so a consumer that
#'      never sees the store object still observes its pending subset.
#'      The stream can be read only once, and further filtering on it
#'      happens after the rows are read; narrow the store (or use
#'      `"query"`) before asking for it. Respects `minimal`, since a
#'      stream cannot be reshaped once handed over.
#'   * "tibble" - materialized dplyr tibble
#'   * "terra" - materialized `SpatVector`
#'   * "sf" - materialized `sf` object
#'   * "duckdb" - (requires {duckdb} and {dbplyr}) produces a `tbl_dbi`
#'      lazy query. **Note:** should not be used in a parallelized
#'      context as duckdb handles parallelization internally.
#'   * "dbmatrix" - (`parquetExprStore` family; requires {dbMatrix}) a lazy
#'      `dbSparseMatrix` over the same DuckDB scan as `"duckdb"`, with ids
#'      renumbered to the store's current view and nothing copied into the
#'      database. Takes `duckdb_params`. Applies `@post_ops` as well as `@ops`,
#'      in the same query, so it holds the same values as `"dgcmatrix"`.
#'   * "dbspatial" - (`parquetGeomBase` family; requires {dbSpatial}) a lazy
#'      `dbSpatial` over the same DuckDB scan as `"duckdb"`, with crops, ops
#'      and any pending transform applied and nothing copied into the
#'      database. A [centroids()] store reads as its centroid points. Takes
#'      `duckdb_params`.
#'   * "sedona" - (requires {sedonadb}) produces a `sedonadb_dataframe`.
#'      All pending Arrow-phase ops (`@ops`, `@crop`, `@window`) are
#'      applied via the Arrow pipeline before handing off. Pending affine
#'      transforms are applied via `ST_Affine` on the `geom` column.
#'      **Note:** `x_index`/`y_index` are not updated after a transform —
#'      use SedonaDB spatial functions for geometry-based filtering.
#' @param omit_internals `logical` (default `TRUE`). Whether to drop internal
#'   special columns (`row_index`, `source_id`) from materialized output
#'   (`"tibble"`, `"terra"`, `"sf"`). Set to `FALSE` to retain them, e.g.
#'   when downstream code needs these columns for joining.
#'   Has no effect for `"query"` or `"duckdb"` outputs (those always expose
#'   all columns).
#' @param ... additional params to pass (if any implemented)
NULL

# definitions ####

setMethod("storeRead", signature("ANY"), function(store, ...) {
    stop(sprintf("Reading not implemented for store type %s\n", class(store)))
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("fileStore"), function(store, ...) {
    if (.is_empty_fun(store@read_fun)) {
        stop("[storeRead] a specific 'read_fun' must be provided for `fileStore`\n",
             call. = FALSE)
    }
    
    .guard_store_written(store@path)
    .store_simple_read(store, ...)
})

#' @rdname storeRead
#' @param callback (optional) `function` where the first param
#'   should accept the {arrow} query. A function to apply to the
#'   query prior to output and after fields or other filters are
#'   applied.
#' 
#'   Mostly useful for outputs that require materialization.
#' @param duckdb_params named `list`. Settings for `output = "duckdb"`:
#'
#'   * `conn` - DBI connection to a duckdb instance. Optional for the stores
#'     that compile a native scan (`parquetStore`, `parquetGeomBase` and
#'     `parquetExprStore` families) — without one an ephemeral in-memory
#'     connection is created and kept alive by the returned `tbl_dbi`. A
#'     supplied connection is used as given, with no settings applied to it.
#'   * `name` - `character` (optional) label for the view the returned
#'     `tbl_dbi` points at. A random ID is generated if absent.
#'
#'   `name` is a label, not a cache key. Every call compiles a fresh scan and
#'   installs it with `CREATE OR REPLACE`, so passing a name a second time does
#'   not attach to the existing view — it *replaces* its definition, and a
#'   `tbl_dbi` already handed out under that name then silently reads the new
#'   store. Reuse a name only when discarding what the previous call returned.
#'
#'   The intermediate view holding the raw `read_parquet` scan is named
#'   internally and cannot be set. `storeRead()` derives a scan from the store's
#'   own state and keeps nothing on the database side between calls, so there is
#'   nothing to carry across them and no handle to carry it with. A consumer
#'   that wants a prepared table it modifies iteratively owns that itself,
#'   against a connection it controls.
#'
#'   Stores that still bridge an Arrow scan forward the whole list to
#'   [duckdb::duckdb_register_arrow()] and require `conn`. The native compile
#'   paths do not call that function, so they read only the two keys above and
#'   ignore anything else.
#'
#'   Both keys must go inside this list. Passing `conn` or `name` directly to
#'   `storeRead()` is an error rather than a silent no-op, since the result
#'   would otherwise be a valid `tbl_dbi` on a connection the caller did not
#'   choose.
#' @export
setMethod("storeRead", signature("queryableStore"), function(store,
    fields = NULL, 
    output = c("query", "tibble", "duckdb"), 
    callback = NULL,
    duckdb_params = list(),
    ...) {
    GiottoUtils::package_check("arrow")
    checkmate::assert_character(fields, null.ok = TRUE)
    checkmate::assert_function(callback, null.ok = TRUE)
    output <- match.arg(output, choices = c("query", "tibble", "duckdb"))
    atab <- callNextMethod(store = store, ...)
    # A store with no op chain carries its sample prefixes here; see
    # `.store_prefix_col()`.
    for (col in names(store@params$prefix_cols)) {
        atab <- .op_id_prefix(atab,
            list(col = col, prefix = store@params$prefix_cols[[col]]))
    }
    for (col in names(store@params$rename_cols)) {
        atab <- .op_id_rename(atab,
            list(col = col, map = store@params$rename_cols[[col]]))
    }
    if (!is.null(fields)) {
        atab <- dplyr::select(atab, dplyr::all_of(fields))
    }
    if (!is.null(callback)) atab <- callback(atab)
    switch(output,
        "query" = atab,
        "tibble" = dplyr::collect(atab),
        "duckdb" = .arrow_to_duckdb(atab, duckdb_params = duckdb_params)
    )
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("parquetStore"), function(store,
    fields = NULL,
    output = c("query", "tibble", "duckdb", "sedona"),
    callback = NULL,
    duckdb_params = list(),
    omit_internals = TRUE,
    ...) {
    checkmate::assert_character(fields, null.ok = TRUE)
    output <- match.arg(output, choices = c("query", "tibble", "duckdb", "sedona"))
    if (output == "sedona") return(.pstore_to_sedona(store, fields = fields, ...))
    if (output == "duckdb") return(.pstore_to_duckdb(store,
        fields = fields, duckdb_params = duckdb_params, ...))
    fields <- .pstore_fields_requested(store, fields)
    lazy_fields <- .pstore_lazy_fields(store, fields, output)

    # custom schema handling
    if (length(store@datatype) > 0L) {
        default_types <- as.list(.pstore_arrow_types(store))
        typelist <- lapply(default_types, .arrow_type_from_string)
        customlist <- lapply(store@datatype, .arrow_r_type_map)
        typelist <- modifyList(typelist, customlist)
        sc <- arrow::schema(typelist)

        formals(store@read_fun)$schema <- sc
    }

    atab <- callNextMethod(store, # queryableStore
        fields = lazy_fields,
        output = "query",
        callback = callback,
        ...
    )
  
    .pbase_storeread_processing(atab,
        store = store,
        fields = fields,
        output = output,
        duckdb_params = duckdb_params,
        omit_internals = omit_internals,
        ...
    )
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("unionParquetStore"), function(store,
    fields = NULL,
    output = c("query", "tibble", "duckdb", "sedona"),
    callback = NULL,
    duckdb_params = list(),
    omit_internals = TRUE,
    ...) {
    checkmate::assert_character(fields, null.ok = TRUE)
    output <- match.arg(output, choices = c("query", "tibble", "duckdb", "sedona"))
    if (output == "sedona") return(.pstore_to_sedona(store, fields = fields, ...))
    if (output == "duckdb") return(.pstore_to_duckdb(store,
        fields = fields, duckdb_params = duckdb_params, ...))
    fields <- .pstore_fields_requested(store, fields)
    lazy_fields <- .pstore_lazy_fields(store, fields, output)

    # custom schema handling
    if (length(store@datatype) > 0L) {
        default_types <- as.list(store@params$arrow_types)
        typelist <- lapply(default_types, .arrow_type_from_string)
        customlist <- lapply(store@datatype, .arrow_r_type_map)
        typelist <- modifyList(typelist, customlist)
        sc <- arrow::schema(typelist)

        store@stores <- lapply(store@stores, function(substore) {
            formals(substore@read_fun)$schema <- sc
            substore
        })
    }

    atab <- arrow::open_dataset(lapply(store@stores, .store_simple_read))
    source_order <- vapply(store@stores, function(s) s@uid, FUN.VALUE = character(1L))

    if (!is.null(lazy_fields)) {
        atab <- dplyr::select(atab, dplyr::any_of(lazy_fields))
    }
    if (!is.null(callback)) atab <- callback(atab)

    .pbase_storeread_processing(atab,
        store = store,
        fields = fields,
        output = output,
        source_order = source_order,
        duckdb_params = duckdb_params,
        omit_internals = omit_internals,
        ...
    )
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("unionParquetGeomStore"), function(store,
    extent = NULL,
    fields = NULL,
    output = c("query", "tibble", "terra", "sf", "duckdb", "sedona",
        "vertex_dt", "dbspatial"),
    callback = NULL,
    duckdb_params = list(),
    omit_internals = TRUE,
    ...) {
    output <- match.arg(output, choices = c("query", "tibble", "terra",
        "sf", "duckdb", "sedona", "vertex_dt", "dbspatial"))
    if (output == "sedona") return(.pstore_to_sedona(store, fields = fields, extent = extent, ...))
    if (output == "duckdb") return(.pstore_to_duckdb(store,
        fields = fields, extent = extent,
        duckdb_params = duckdb_params, ...))
    if (output == "dbspatial") {
        .check_duckdb_dots(list(...))
        return(.pgstore_to_dbspatial(store,
            extent = extent, duckdb_params = duckdb_params))
    }
    fields <- .pstore_fields_requested(store, fields)
    lazy_fields <- .pstore_lazy_fields(store, fields, output)

    # extent checking
    e <- .pstore_active_extent(store) # either NULL or SpatExtent
    if (!is.null(extent)) {
        if (!is.null(e)) {
            e <- terra::intersect(e, ext(extent))
        } else {
            e <- ext(extent)
        }
    }

    upstream_callback <- NULL
    if (!is.null(e)) {
        upstream_callback <- function(atab) {
            .dplyr_crop(atab,
                sdimx = "x_index",
                sdimy = "y_index",
                extent = e,
                inclusive = TRUE
            )
        }
    }

    source_order <- vapply(store@stores, function(s) s@uid, FUN.VALUE = character(1L))

    atab <- callNextMethod(store, # unionParquetStore
        fields = lazy_fields,
        output = "query",
        callback = upstream_callback,
        ...
    )

    dropcols <- character(0L)
    if (!is.null(fields)) { # handle upstream special col injections
        dropcols <- setdiff(specialCols(store), fields)
    }

    if (!is.null(callback)) atab <- callback(atab)
    result <- switch(output,
        "query" = atab,
        "tibble" = .pstore_to_tibble(atab,
            dropcols = dropcols,
            arrangecols = c("source_id", "tile_index", "row_index"),
            source_order = source_order,
            omit_internals = omit_internals),
        "vertex_dt" = .pgstore_to_vertex_dt(atab,
            dropcols = dropcols,
            arrangecols = c("source_id", "tile_index", "row_index"),
            source_order = source_order,
            crs = store@params$crs,
            use_xy_as_geom = .pgeom_xy_points(store),
            omit_internals = omit_internals
        ),
        .pgstore_to_spatial(atab,
            output = output,
            dropcols = dropcols,
            arrangecols = c("source_id", "tile_index", "row_index"),
            source_order = source_order,
            crs = store@params$crs,
            use_xy_as_geom = .pgeom_xy_points(store),
            omit_internals = omit_internals
        )
    )
    r_ops <- store@post_ops
    if (length(r_ops) > 0L && output %in% c("tibble", "terra", "sf",
        "vertex_dt")) {
        result <- .apply_post_ops(result, r_ops, output)
    }
    result
})

.pbase_storeread_processing <- function(atab, store,
    fields = NULL,
    output,
    source_order = NULL,
    duckdb_params = list(),
    omit_internals = TRUE,
    ...) {

    # `spat_relate` ops are handled at this level (not via `.apply_op`) so we
    # can route the predicate through sedonadb and narrow the arrow query
    # with the surviving id rows, keeping the rest of the chain lazy on
    # the arrow side. The local `sr_cache` caches the id arrow Table per
    # op position so subsequent `spat_relate`s in the same chain don't
    # re-evaluate prior predicates; the cache lives only for this storeRead
    # invocation and is never written to `store@ops`.
    sr_cache <- list()
    for (i in seq_along(store@ops)) {
        op <- store@ops[[i]]
        if (identical(op$type, "spat_relate")) {
            ids_tab <- .spat_relate_narrow(store, i, sr_cache)
            sr_cache[[as.character(i)]] <- ids_tab
            id_cols <- names(ids_tab)
            atab <- dplyr::semi_join(atab, ids_tab, by = id_cols)
        } else {
            atab <- .ptabular_apply_op(atab, op)
        }
    }

    # Narrow back to caller-requested fields. The upstream projection may
    # have widened the schema with op-referenced cols (so filter exprs
    # could resolve); drop them now. Keep specialCols since materialization
    # paths (.pstore_to_tibble, .pgstore_to_spatial) need row_index for
    # ordering and other specials for geom rebuild; specials get cleaned
    # later via `dropcols` / `omit_internals`. `any_of` is defensive
    # against schema changes by distinct() or other ops.
    if (!is.null(fields)) {
        keep <- unique(c(fields, specialCols(store)))
        atab <- dplyr::select(atab, dplyr::any_of(keep))
    }

    dropcols <- character(0L)
    if (!is.null(fields)) {
        # remove undesired special inject cols
        dropcols <- c(dropcols, setdiff(specialCols(store), fields))
    }

    switch(output,
        "query" = atab,
        "tibble" = .pstore_to_tibble(atab,
            dropcols = dropcols,
            source_order = source_order,
            omit_internals = omit_internals),
        "duckdb" = .arrow_to_duckdb(atab, duckdb_params = duckdb_params)
    )
}

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("parquetGeomStore"), function(store,
    extent = NULL,
    fields = NULL,
    output = c("query", "tibble", "terra", "sf", "duckdb", "sedona",
        "vertex_dt", "dbspatial"),
    callback = NULL,
    duckdb_params = list(),
    omit_internals = TRUE,
    ...) {
    output <- match.arg(output, choices = c("query", "tibble", "terra",
        "sf", "duckdb", "sedona", "vertex_dt", "dbspatial"))
    if (output == "sedona") return(.pstore_to_sedona(store, fields = fields, extent = extent, ...))
    if (output == "duckdb") return(.pstore_to_duckdb(store,
        fields = fields, extent = extent,
        duckdb_params = duckdb_params, ...))
    if (output == "dbspatial") {
        .check_duckdb_dots(list(...))
        return(.pgstore_to_dbspatial(store,
            extent = extent, duckdb_params = duckdb_params))
    }
    fields <- .pstore_fields_requested(store, fields)
    lazy_fields <- .pstore_lazy_fields(store, fields, output)

    # extent checking
    e <- .pstore_active_extent(store) # either NULL or SpatExtent
    if (!is.null(extent)) {
        if (!is.null(e)) {
            e <- terra::intersect(e, ext(extent))
        } else {
            e <- ext(extent)
        }
    }

    upstream_callback <- NULL
    if (!is.null(e)) {
        upstream_callback <- function(atab) {
            # extent filtering
            .dplyr_crop(atab,
                sdimx = "x_index",
                sdimy = "y_index",
                extent = e,
                inclusive = TRUE
            )
        }
    }

    atab <- callNextMethod(store, # parquetStore
        fields = lazy_fields,
        output = "query",
        callback = upstream_callback,
        ...
    )

    dropcols <- character(0L)
    if (!is.null(fields)) { # handle upstream special col injections
        dropcols <- setdiff(specialCols(store), fields)
    }

    if (!is.null(callback)) atab <- callback(atab)
    result <- switch(output,
        "query" = atab,
        "tibble" = .pstore_to_tibble(atab,
            dropcols = dropcols,
            omit_internals = omit_internals),
        "duckdb" = .arrow_to_duckdb(atab, duckdb_params = duckdb_params),
        "vertex_dt" = .pgstore_to_vertex_dt(atab,
            dropcols = dropcols,
            crs = store@params$crs,
            use_xy_as_geom = .pgeom_xy_points(store),
            omit_internals = omit_internals
        ),
        .pgstore_to_spatial(atab,
            output = output,
            dropcols = dropcols,
            crs = store@params$crs,
            use_xy_as_geom = .pgeom_xy_points(store),
            omit_internals = omit_internals
        )
    )
    r_ops <- store@post_ops
    if (length(r_ops) > 0L && output %in% c("tibble", "terra", "sf",
        "vertex_dt")) {
        result <- .apply_post_ops(result, r_ops, output)
    }
    result
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("parquetGeomTileStore"), function(store,
    extent = NULL,
    tile_idx = NULL,
    fields = NULL,
    output = c("query", "tibble", "terra", "sf", "duckdb", "sedona",
        "vertex_dt", "dbspatial"),
    callback = NULL,
    duckdb_params = list(),
    omit_internals = TRUE,
    ...) {
    output <- match.arg(output, choices = c("query", "tibble", "terra",
        "sf", "duckdb", "sedona", "vertex_dt", "dbspatial"))
    if (output == "sedona") return(.pstore_to_sedona(store, fields = fields, extent = extent, tile_idx = tile_idx, ...))
    if (output == "duckdb") return(.pstore_to_duckdb(store,
        fields = fields, extent = extent, tile_idx = tile_idx,
        duckdb_params = duckdb_params, ...))
    if (output == "dbspatial") {
        .check_duckdb_dots(list(...))
        return(.pgstore_to_dbspatial(store,
            extent = extent, tile_idx = tile_idx,
            duckdb_params = duckdb_params))
    }
    fields <- .pstore_fields_requested(store, fields)
    lazy_fields <- .pstore_lazy_fields(store, fields, output)

    upstream_callback <- NULL
    effective_tile_idx <- if (!is.null(tile_idx)) {
        as.integer(tile_idx)
    } else if (length(store@tile_filter) > 0L) {
        store@tile_filter
    }
    if (!is.null(effective_tile_idx)) {
        upstream_callback <- function(atab) {
            atab <- dplyr::filter(atab, tile_index %in% effective_tile_idx)
        }
    }

    atab <- callNextMethod(store,
        extent = extent,
        fields = lazy_fields,
        output = "query",
        callback = upstream_callback,
        ...
    )

    dropcols <- c("source_id")
    if (!is.null(fields)) { # handle upstream special col injections
        dropcols <- setdiff(specialCols(store), fields)
    }

    if (!is.null(callback)) atab <- callback(atab)
    result <- switch(output,
        "query" = atab,
        "tibble" = .pstore_to_tibble(atab,
            dropcols = dropcols,
            arrangecols = c("source_id", "tile_index", "row_index"),
            omit_internals = omit_internals),
        "duckdb" = .arrow_to_duckdb(atab,
            duckdb_params = duckdb_params),
        "vertex_dt" = .pgstore_to_vertex_dt(atab,
            dropcols = dropcols,
            arrangecols = c("source_id", "tile_index", "row_index"),
            crs = store@params$crs,
            use_xy_as_geom = .pgeom_xy_points(store),
            omit_internals = omit_internals
        ),
        .pgstore_to_spatial(atab,
            output = output,
            dropcols = dropcols,
            arrangecols = c("source_id", "tile_index", "row_index"),
            crs = store@params$crs,
            use_xy_as_geom = .pgeom_xy_points(store),
            omit_internals = omit_internals
        )
    )
    r_ops <- store@post_ops
    if (length(r_ops) > 0L && output %in% c("tibble", "terra", "sf",
        "vertex_dt")) {
        result <- .apply_post_ops(result, r_ops, output)
    }
    result
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("h5ArrayStore"), function(store, ...) {
    HDF5Array::HDF5Array(
        filepath = store@path,
        name = store@params$name,
        ...
    )
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("tileDBArrayStore"), function(store, ...) {
    TileDBArray::TileDBArray(
        path = store@path,
        attr = store@params$name,
        ...
    )
})

#' @rdname storeRead
#' @export
setMethod("storeRead", signature("bpcMatrixStore"), function(store, ...) {
    BPCells::open_matrix_dir(store@path, ...)
})


# as.data.frame ####

#' @export
setMethod("as.data.frame", "parquetBase", function(x, ...) {
    as.data.frame(storeRead(x, output = "tibble", ...))
})

#' @export
setMethod("as.data.frame", "parquetGeomBase",
    function(x, row.names = NULL, optional = FALSE, geom = NULL, ...) {
    if (is.null(geom)) {
        return(as.data.frame(storeRead(x, output = "tibble", ...)))
    }
    geom <- match.arg(geom, c("XY"))
    if (nzchar(x@geomtype) && !.pgeom_xy_points(x)) {
        stop("geom = \"XY\" requires a point geometry store")
    }
    xy_cols <- c("x_index", "y_index")
    # When @fields is set by a prior select op, inject xy_cols directly so
    # .pstore_fields_requested() keeps them through its intersection.
    if (!is.null(x@fields)) {
        x@fields <- unique(c(x@fields, xy_cols))
        tbl <- storeRead(x, output = "tibble", ...)
    } else {
        tbl <- storeRead(x, output = "tibble",
            fields = c(colnames(x), xy_cols), ...)
    }
    as.data.frame(dplyr::rename(tbl, x = "x_index", y = "y_index"))
})

# as.vector ####

#' @export
setMethod("as.vector", "parquetBase", function(x, mode = "any") {
    cols <- colnames(x)
    if (length(cols) != 1L) stop(
        "as.vector() requires exactly one column selected; use x[, col] first",
        call. = FALSE
    )
    val <- storeRead(x, output = "query") |> dplyr::pull(cols)
    stats::setNames(list(val), cols)
})

# as.terra ####

#' @export
setMethod("as.terra", "parquetGeomBase", function(x, ...) {
    storeRead(x, output = "terra", ...)
})


# internals ####

.guard_store_written <- function(path) {
    bool <- file.exists(path) # may be more than one
    if (any(!bool)) {
        unwritten <- path[!bool]
        stop("[storeRead] file does not exist:\n  ", 
            paste(unwritten, collapse = "\n  "), call. = FALSE)
    }
}

# `atab` - lazy arrow query table
# `dropcols` - character vector of cols to drop after materialization (if present)
# `arrangecols` - character vector of cols to arrange on. Order matters.
.pstore_to_tibble <- function(atab,
    dropcols = character(0L),
    arrangecols = c("source_id", "row_index"),
    source_order = NULL,
    selection = integer(0L),
    omit_internals = TRUE) {
    # enforced drops
    if (isTRUE(omit_internals)) {
        dropcols <- unique(c("row_index", "source_id", dropcols))
    }
  
    if (!"row_index" %in% names(atab)) {
        warning("[storeRead][parquet->tibble] row_index missing\n",
            "  Materialized row order is indeterminate", call. = FALSE)
    } else {
        atab <- dplyr::arrange(atab, 
            dplyr::across(dplyr::any_of(arrangecols)))
    }
    data <- dplyr::collect(atab)
    
    # align materialized with expected ordering
    if (!is.null(source_order) && "source_id" %in% names(data)) {
        data$source_id <- factor(data$source_id, levels = source_order)
        data <- dplyr::arrange(data, dplyr::across(dplyr::any_of(arrangecols)))
    }
    # align materialized with user-specified ordering
    if (length(selection) > 0L && is.unsorted(selection, na.rm = TRUE)) {
        sel_order <- rank(selection, ties.method = "first")
        data <- data[sel_order, , drop = FALSE]
    }
  
    dplyr::select(data, -dplyr::any_of(dropcols))
}

.arrow_to_duckdb <- function(atab, 
    duckdb_params = list()) {
    checkmate::assert_list(duckdb_params)
    package_check("duckdb")
    package_check("dbplyr")
  
    a <- duckdb_params
    if (is.null(a$conn)) {
        stop("[storeRead][parquet->duckdb] param error:\n",
            "duckdb_params$conn: duckdb connection needed", 
            call. = FALSE)
    }
    a$arrow_scannable <- atab
    a$name <- a$name %||% .make_uid()
    do.call(duckdb::duckdb_register_arrow, a)
  
    dplyr::tbl(a$conn, a$name)
}

# should not be performed on the whole, only in chunks or tiles
.pgstore_to_spatial <- function(atab,
    output = c("terra", "sf"),
    dropcols = character(0L),
    crs = NULL,
    use_xy_as_geom = FALSE,
    omit_internals = TRUE,
    ...) { # passthrough to .pstore_to_tibble()
    output <- match.arg(output, choices = c("terra", "sf"))

    if (isTRUE(use_xy_as_geom)) {
        # points: build point geometries from x_index/y_index
        dropcols <- setdiff(unique(c("geom", dropcols)),
            c("x_index", "y_index"))
        data <- .pstore_to_tibble(atab, dropcols = dropcols,
            omit_internals = omit_internals, ...)
        if (output == "sf") {
            sfdata <- sf::st_as_sf(data, coords = c("x_index", "y_index"),
                sf_column_name = "geom")
            if (!is.null(crs) && nzchar(crs)) {
                sfdata <- sf::st_set_crs(sfdata, crs)
            }
            return(sfdata)
        }
        sv <- terra::vect(data, geom = c("x_index", "y_index"))
        data$x_index <- NULL
        data$y_index <- NULL
        if (!is.null(crs) && nzchar(crs)) terra::crs(sv) <- crs
        return(sv)
    }

    # enforced drops (never drop geom)
    dropcols <- setdiff(
        unique(c("x_index", "y_index", dropcols)),
        "geom"
    )

    if (!"geom" %in% names(atab)) {
        stop("[storeRead][parquet->spatial] geom col missing\n")
    }

    data <- .pstore_to_tibble(atab, dropcols = dropcols,
        omit_internals = omit_internals, ...)

    if (output == "sf") {
        sfdata <- sf::st_as_sf(data, sf_column_name = "geom")
        if (!is.null(crs) && nzchar(crs)) {
            sfdata <- sf::st_set_crs(sfdata, crs)
        }
        return(sfdata)
    }

    # "terra": use WKB directly -- avoids sf R-level geometry allocation overhead
    wkb <- as.list(data$geom)
    data$geom <- NULL
    sv <- terra::vect(wkb)
    if (!is.null(crs) && nzchar(crs)) {
        terra::crs(sv) <- crs
    }
    if (ncol(data) > 0L) {
        terra::values(sv) <- data
    }
    sv
}


# Per-vertex data.table output. WKB → vertex coords via wk (no GDAL/GEOS,
# no SpatVector intermediate). Returns one row per vertex with `poly_ID`
# (from the store's `id` col) repeated per vertex plus any other attribute
# columns; columns `x`, `y` are the vertex coords. `part_id` / `ring_id`
# are preserved for multipart / hole geometry support — `geom_polygon`
# typically just needs `group = poly_ID` (or `interaction(poly_ID, part_id)`
# for multipart safety).
#
# Used by `storeRead(output = "vertex_dt")` and `as.data.table(pgb, geom = "XY")`.
#' @keywords internal
#' @noRd
.pgstore_to_vertex_dt <- function(atab,
    dropcols = character(0L),
    arrangecols = character(0L),
    crs = NULL,
    use_xy_as_geom = FALSE,
    omit_internals = TRUE,
    ...) {
    if (isTRUE(use_xy_as_geom)) {
        # one vertex per point, in the shape wk_coords gives polygons
        data <- .pstore_to_tibble(atab,
            dropcols = setdiff(unique(c("geom", dropcols)),
                c("x_index", "y_index")),
            arrangecols = arrangecols,
            omit_internals = omit_internals, ...)
        v <- data.table::as.data.table(data)
        data.table::setnames(v, c("x_index", "y_index"), c("x", "y"))
        v[, c("feature_id", "part_id", "ring_id") :=
            list(seq_len(.N), 1L, 0L)]
        return(v)
    }
    if (!requireNamespace("wk", quietly = TRUE)) {
        stop("[storeRead][vertex_dt] package 'wk' is required for ",
            "vertex_dt output. Install via install.packages('wk').",
            call. = FALSE)
    }

    # enforced drops (never drop geom; we need it to extract vertices)
    dropcols <- setdiff(
        unique(c("x_index", "y_index", dropcols)),
        "geom"
    )

    if (!"geom" %in% names(atab)) {
        stop("[storeRead][parquet->vertex_dt] geom col missing\n")
    }

    data <- .pstore_to_tibble(atab, dropcols = dropcols,
        arrangecols = arrangecols,
        omit_internals = omit_internals, ...)

    # Extract geom column, drop from attributes. The geom column may
    # arrive as `blob`, `wk_wkb`, or a list of raw vectors depending on
    # the upstream materialization. Coerce robustly.
    wkb_col <- data$geom
    data$geom <- NULL

    wkb_vec <- if (inherits(wkb_col, "wk_wkb")) {
        wkb_col
    } else if (is.list(wkb_col)) {
        wk::wkb(wkb_col)
    } else {
        wk::as_wkb(wkb_col)
    }

    # Per-vertex coords. wk::wk_coords returns feature_id (1..N polygon
    # order), part_id, ring_id, x, y. feature_id maps back to the row
    # order in `data`.
    v <- data.table::as.data.table(wk::wk_coords(wkb_vec))

    # Rejoin attributes by feature_id. data.table[v, on = "feature_id"]
    # is a right join — every vertex gets the attributes of its polygon.
    if (ncol(data) > 0L) {
        attrs <- data.table::as.data.table(data)
        attrs[, feature_id := seq_len(.N)]
        v <- attrs[v, on = "feature_id"]
    }

    v
}

# .pstore_to_sedona ####
#
# Translate a store's full state into a SedonaDB lazy dataframe backed by the
# original on-disk parquet files. SedonaDB reads the files directly via DataFusion,
# preserving GeoParquet metadata so geometry columns are natively recognised.
#
# Hive partition columns (`source_id`, `tile_index`) are virtual: they come
# from the directory layout, and without them `row_index` collides across
# tiles and source provenance is lost. sedonadb >= 0.4 discovers them when the
# store root is read, so the base view is built over that discovery
# (`.pstore_hive_base_sql`). One scan per root, not one view per tile: a
# per-tile UNION ALL overflows DataFusion's planner stack at a few hundred
# tiles (853-tile Atera transcripts: SIGILL).
#
# Pipeline:
#   1. Resolve tile specs (`.pstore_tile_specs`): one entry per
#      surviving `source_id=<uid>/tile_index=<n>/` directory, honoring the
#      `tile_idx` arg and `@tile_filter`.
#   2. Build the base view: one arm per substore root with a `source_id` /
#      `tile_index` predicate that DataFusion prunes files on -- the single
#      base view that downstream WHERE/projection/affine SQL targets.
#   3. SQL WHERE from: @crop/@window AABB on x_index/y_index (parquet stats
#      pushdown), @ops filter exprs via .r_expr_to_sql().
#   4. SELECT DISTINCT / LIMIT for distinct/head ops; tail/sample/join warn
#      and skip.
#   5. If an affine transform is pending: wrap in outer SELECT with ST_Affine
#      (one LIMIT 0 schema probe to enumerate non-geom columns).
#
# x_index/y_index are NOT updated after a transform — use SedonaDB spatial
# predicates for geometry-based filtering post-transform.
.pstore_to_sedona <- function(store, fields = NULL, ...) {
    GiottoUtils::package_check("sedonadb",
        repository = "r-universe:apache/sedonadb")
    if (!.sedonadb_has_discovery()) {
        stop("[storeRead][sedona] sedonadb >= 0.4.0 is required (installed: ",
            utils::packageVersion("sedonadb"), ")", call. = FALSE)
    }

    extra_args <- list(...)
    extent_arg <- extra_args$extent
    tile_idx_arg <- extra_args$tile_idx

    # Resolve fields the same way the arrow/duckdb path does — combines the
    # caller's `fields` arg with `store@fields` (set by `[, j]`), then expands
    # to include geom-store specials required by the sedona output.
    fields <- .pstore_fields_requested(store, fields)
    lazy_fields <- .pstore_lazy_fields(store, fields, output = "sedona")

    aff <- if (inherits(store, "parquetGeomBase")) .pgeom_pending_transform(store) else NULL

    # --- 1. Resolve tile specs + register one view per substore root ---
    specs <- .pstore_tile_specs(store, tile_idx_arg = tile_idx_arg)
    if (length(specs) == 0L) {
        stop("[storeRead][sedona] no tile directories match the requested filter\n",
            "  store path: ", toString(storePaths(store)), call. = FALSE)
    }
    # View names must be lowercase: DataFusion normalises unquoted identifiers
    # to lowercase at registration time, which would break double-quoted SQL refs.
    base_view_name <- tolower(paste0("gd_", .make_uid()))
    root_i <- 0L
    base_sql <- .pstore_hive_base_sql(specs,
        from_fn = function(root, has_tile) {
            root_i <<- root_i + 1L
            root_view_name <- sprintf("%s_r%d", base_view_name, root_i)
            sedonadb::sd_to_view(
                sedonadb::sd_read_parquet(paste0(root, "/")),
                root_view_name, overwrite = TRUE
            )
            sprintf('"%s"', root_view_name)
        },
        cast_fn = function(col, type) {
            sprintf("arrow_cast(%s, '%s')", col,
                if (type == "int") "Int32" else "Utf8")
        })
    sedonadb::sd_to_view(
        sedonadb::sd_sql(.sedona_view_sql(store, base_sql)),
        base_view_name, overwrite = TRUE
    )

    # --- 2. Build inner SQL via shared helper ---
    # the query geometry takes the CRS of the store's geom column
    sedona_geom_sql_fn <- function(op, store) {
        .sedona_query_geom_sql(op$y_wkt)
    }
    sedona_register_id_fn <- function(ids_tab) {
        name <- tolower(paste0("gd_idf_", .make_uid()))
        # `sd_to_view` accepts data.frame / nanoarrow, not arrow Table.
        sedonadb::sd_to_view(as.data.frame(ids_tab), name, overwrite = TRUE)
        name
    }
    inner_sql <- .pstore_sql_inner(store, base_view_name, extent_arg,
        lazy_fields,
        geom_sql_fn = sedona_geom_sql_fn,
        register_id_fn = sedona_register_id_fn,
        engine = "sedona")

    # --- 3. Wrap with ST_Affine if transform is pending ---
    # sedonadb 0.4 takes ST_Affine's arguments transposed; an untransformed
    # read is still fine there, so gate only the transform.
    if (!is.null(aff)) {
        GiottoUtils::package_check("sedonadb",
            repository = "r-universe:apache/sedonadb>=0.5.0")
    }
    sedona_probe_fn <- function(sql) {
        sedonadb::sd_collect(sedonadb::sd_sql(
            sprintf("SELECT * FROM (%s) AS _probe LIMIT 0", sql)
        ))
    }
    inner_sql <- .pstore_sql_affine_wrap(inner_sql, aff, sedona_probe_fn)

    sdf <- sedonadb::sd_sql(inner_sql)
    attr(sdf, "view_name") <- base_view_name
    sdf
}

#' Get the registered view name for a GiottoDisk SedonaDB dataframe
#'
#' Returns the DataFusion view name as a double-quoted SQL identifier, suitable
#' for embedding directly in [sedonadb::sd_sql()] queries. Only valid on
#' `sedonadb_dataframe` objects returned by `storeRead(output = "sedona")`.
#'
#' @param sdf A `sedonadb_dataframe` from `storeRead(output = "sedona")`.
#' @returns A length-1 character: the double-quoted view name, e.g. `'"gd_abc123"'`.
#' @export
sd_view_ref <- function(sdf) {
    nm <- attr(sdf, "view_name", exact = TRUE)
    if (is.null(nm)) stop(
        "no 'view_name' attribute found; ",
        "sdf must be produced by storeRead(output = \"sedona\")",
        call. = FALSE
    )
    sprintf('"%s"', nm)
}


# The CRS sedona queries give a store written without one. Files say
# `crs: null` (unknown), which sedona reads as OGC:CRS84 or as no CRS
# depending on version. Lng/lat would be wrong for spatial omics coordinates
# and invite geographic math on them; a local engineering frame claims only
# a planar Cartesian space -- no unit (`unity`) and no axis orientation. Set
# at read time so no artifact commits to it. adr/0026.
.SEDONA_PLANAR_CRS <- as.character(jsonlite::toJSON(list(
    `$schema` = "https://proj.org/schemas/v0.7/projjson.schema.json",
    type = "EngineeringCRS",
    name = "Giotto planar",
    datum = list(type = "EngineeringDatum", name = "Giotto planar"),
    coordinate_system = list(subtype = "Cartesian", axis = list(
        list(name = "x", abbreviation = "x", direction = "unspecified",
            unit = "unity"),
        list(name = "y", abbreviation = "y", direction = "unspecified",
            unit = "unity")))
), auto_unbox = TRUE))

# GeoParquet metadata of a geom store's `geom` column, from its first file.
# NULL when the files carry none.
.pgeom_geo_meta <- function(store) {
    f <- list.files(storePaths(store)[[1L]], pattern = "[.]parquet$",
        recursive = TRUE, full.names = TRUE)[1L]
    if (is.na(f)) return(NULL)
    geo <- arrow::open_dataset(f)$schema$metadata$geo
    if (is.null(geo)) return(NULL)
    geo <- jsonlite::fromJSON(geo, simplifyVector = FALSE)
    geo$columns[[geo$primary_column %||% "geom"]]
}

# The CRS a geom store is in, "" for none. `@params$crs` when set (GiottoDisk
# sets it on write), else what the files record -- a store opened from a path
# loses its params, and one written outside the suite never had them.
# GiottoDisk writes `crs: null` for none; under GeoParquet an omitted `crs`
# is OGC:CRS84.
.pgeom_store_crs <- function(store, geo_meta = .pgeom_geo_meta(store)) {
    if (!is.null(store@params$crs)) return(store@params$crs)
    if (is.null(geo_meta)) return("")
    if (!"crs" %in% names(geo_meta)) return("OGC:CRS84")
    crs <- geo_meta$crs
    if (is.null(crs)) return("")
    if (is.list(crs)) {
        return(as.character(jsonlite::toJSON(crs, auto_unbox = TRUE)))
    }
    crs
}

# SQL literal of the CRS a geom store is read in on sedona: its own CRS, or
# the planar frame for a store without one. SQL that builds geometry to
# compare against the store's uses it as a constant -- copying `ST_Crs()` per
# row turns a spatial join into a nested loop.
.sedona_crs_sql <- function(store, geo_meta = .pgeom_geo_meta(store)) {
    if (!inherits(store, "parquetGeomBase")) return(NULL)
    crs <- .pgeom_store_crs(store, geo_meta)
    if (!nzchar(crs)) crs <- .SEDONA_PLANAR_CRS
    sprintf("'%s'", gsub("'", "''", crs, fixed = TRUE))
}

# Sedona base view of a store: a geom store's `geom` is put in the CRS of
# .sedona_crs_sql(), so the view never depends on how a sedona version reads
# the file's `crs`. Points are rebuilt from x_index/y_index rather than given
# a CRS: sedona reads a WKB column whose file statistics have min == max (a
# one-point tile) as plain binary, which ST_SetCrs rejects. The 3-arg
# ST_Point, because ST_SetCrs(ST_Point()) fails to plan over multi-file scans
# in sedonadb 0.4.
.sedona_view_sql <- function(store, base_sql) {
    if (!inherits(store, "parquetGeomBase")) return(base_sql)
    on_disk <- "geom" %in% .pstore_get_fields(store)
    points <- .pgeom_xy_points(store)
    if (!on_disk && !points) return(base_sql)
    # the files are read only for a store opened from a path, which has
    # neither @params$crs nor @geomtype
    has_type <- isTRUE(nzchar(store@geomtype))
    geo_meta <- if (on_disk && (is.null(store@params$crs) || !has_type)) {
        .pgeom_geo_meta(store)
    }
    crs <- .sedona_crs_sql(store, geo_meta)
    # points written with WKB, opened from a path
    if (!points && !has_type) {
        points <- identical(unlist(geo_meta$geometry_types), "Point")
    }
    geom_sql <- if (points) {
        sprintf("ST_Point(x_index, y_index, %s)", crs)
    } else {
        sprintf("ST_SetCrs(geom, %s)", crs)
    }
    .pgeom_view_select(geom_sql, base_sql, on_disk)
}

# Points (and centroid views of polygon stores) take their geometry from
# x_index/y_index; a `geom` column, if on disk, is never read for them.
# adr/0029.
.pgeom_xy_points <- function(store) {
    if (!inherits(store, "parquetGeomBase")) return(FALSE)
    if (identical(store@geomtype, "points") ||
            isTRUE(store@params$use_xy_as_geom)) {
        return(TRUE)
    }
    # @geomtype unknown (store not initialized from disk): only points are
    # written without WKB
    !isTRUE(nzchar(store@geomtype)) && !"geom" %in% .pstore_get_fields(store)
}

# The base view's projection with `geom` built by `geom_sql`, replacing an
# on-disk one.
.pgeom_view_select <- function(geom_sql, base_sql, on_disk) {
    sprintf("SELECT %s, %s AS geom FROM (%s) AS _g",
        if (on_disk) "* EXCLUDE (geom)" else "*", geom_sql, base_sql)
}

# DuckDB base view of a store: points get `geom` from x_index/y_index, so
# predicates, ST_Affine and the overlap join on `geom` see points.
.duckdb_view_sql <- function(store, base_sql) {
    if (!.pgeom_xy_points(store)) return(base_sql)
    .pgeom_view_select("ST_Point(x_index, y_index)", base_sql,
        "geom" %in% .pstore_get_fields(store))
}

# .pstore_to_duckdb ####
#
# Translate a store's full state into a DuckDB lazy `tbl_dbi` backed by the
# original on-disk parquet files via DuckDB's `read_parquet` scanner.
# Mirrors `.pstore_to_sedona`: base view over hive discovery, WHERE for
# @crop/@window AABB + @ops
# filter exprs, DISTINCT / LIMIT for distinct/head, spatial extension's
# ST_* for spat_relate, ST_Affine wrap for pending transforms.
#
# Connection lifecycle:
#   - If `duckdb_params$conn` is supplied, the user owns it; we just register
#     temp views on it and return a tbl_dbi pointing at them.
#   - Otherwise an ephemeral in-memory connection is created. dbplyr::tbl
#     holds a reference (via the tbl_dbi's $src$con), so the connection
#     stays alive as long as the returned tbl is referenced and is gc'd
#     with it.
#
# `id_filter` ops (injected by `.spat_relate_narrow` for multi-spat_relate
# chains) are translated to a correlated EXISTS subquery against a duckdb
# temp table registered from the cached id arrow Table via
# `duckdb_register_arrow`.
.pstore_to_duckdb <- function(store, fields = NULL, duckdb_params = list(),
    ...) {
    GiottoUtils::package_check("duckdb")
    GiottoUtils::package_check("dbplyr")
    GiottoUtils::package_check("DBI")
    checkmate::assert_list(duckdb_params)

    extra_args <- list(...)
    .check_duckdb_dots(extra_args)
    extent_arg <- extra_args$extent
    tile_idx_arg <- extra_args$tile_idx

    # Connection: user-supplied or ephemeral. tbl_dbi holds a reference to
    # conn, so ephemeral connections are kept alive as long as the returned
    # tbl is referenced.
    conn <- duckdb_params$conn
    if (is.null(conn)) {
        conn <- DBI::dbConnect(duckdb::duckdb())
    }

    # Spatial extension is required for any geom-base store (ST_*, ST_Affine).
    # `INSTALL` is idempotent + cached after first run; `LOAD` per-connection.
    if (inherits(store, "parquetGeomBase")) {
        DBI::dbExecute(conn, "INSTALL spatial; LOAD spatial;")
    }

    # SQL paths (sedona / duckdb-native) don't need op_referenced col widening
    # in lazy_fields — WHERE references FROM scope regardless of SELECT
    # projection. Pass "sedona" to the helper to share that branch.
    fields <- .pstore_fields_requested(store, fields)
    lazy_fields <- .pstore_lazy_fields(store, fields, output = "sedona")

    aff <- if (inherits(store, "parquetGeomBase")) .pgeom_pending_transform(store) else NULL

    # --- 1. Resolve tile specs + register base view ---
    specs <- .pstore_tile_specs(store, tile_idx_arg = tile_idx_arg)
    if (length(specs) == 0L) {
        stop("[storeRead][duckdb] no tile directories match the requested filter\n",
            "  store path: ", toString(storePaths(store)), call. = FALSE)
    }
    base_view_name <- tolower(paste0("gd_dd_", .make_uid()))
    base_sql <- .pstore_hive_base_sql(specs,
        from_fn = function(root, has_tile) {
            # `hive_types`: `tile_index=001` is zero-padded, which stops
            # duckdb inferring an integer; left alone it is VARCHAR.
            types <- if (has_tile) {
                "{'source_id': VARCHAR, 'tile_index': INTEGER}"
            } else {
                "{'source_id': VARCHAR}"
            }
            sprintf(paste0("read_parquet('%s/**/*.parquet', ",
                "hive_partitioning = true, hive_types = %s)"),
                gsub("'", "''", root, fixed = TRUE), types)
        },
        cast_fn = function(col, type) col)
    DBI::dbExecute(conn,
        sprintf('CREATE OR REPLACE TEMP VIEW "%s" AS %s',
            base_view_name, .duckdb_view_sql(store, base_sql)))

    # --- 2. Build inner SQL via shared helper ---
    # DuckDB spatial's ST_GeomFromText takes (VARCHAR [, BOOLEAN]) — no
    # SRID arg, and no CRS enforcement (geometries are just GEOMETRY).
    duckdb_geom_sql_fn <- function(op, store) {
        wkt_esc <- gsub("'", "''", op$y_wkt, fixed = TRUE)
        sprintf("ST_GeomFromText('%s')", wkt_esc)
    }
    duckdb_register_id_fn <- function(ids_tab) {
        name <- tolower(paste0("gd_idf_", .make_uid()))
        duckdb::duckdb_register_arrow(conn, name, ids_tab)
        name
    }
    inner_sql <- .pstore_sql_inner(store, base_view_name, extent_arg,
        lazy_fields,
        geom_sql_fn = duckdb_geom_sql_fn,
        register_id_fn = duckdb_register_id_fn,
        engine = "duckdb")

    # --- 3. Wrap with ST_Affine if transform is pending ---
    duckdb_probe_fn <- function(sql) {
        DBI::dbGetQuery(conn,
            sprintf("SELECT * FROM (%s) AS _probe LIMIT 0", sql))
    }
    inner_sql <- .pstore_sql_affine_wrap(inner_sql, aff, duckdb_probe_fn)

    # Register final view + return a lazy tbl. Final-view registration lets
    # the user reference it via plain `tbl(conn, name)` and gives dbplyr a
    # stable handle.
    final_view_name <- duckdb_params$name %||%
        tolower(paste0("gd_dd_final_", .make_uid()))
    DBI::dbExecute(conn,
        sprintf('CREATE OR REPLACE TEMP VIEW "%s" AS %s',
            final_view_name, inner_sql))
    tbl <- dplyr::tbl(conn, final_view_name)
    attr(tbl, "view_name") <- base_view_name
    tbl
}


# .pgstore_to_dbspatial ####
#
# A dbSpatial view over the `.pstore_to_duckdb()` scan, which already applies
# the crop, the ops and the pending transform (ST_Affine) and types `geom` as
# GEOMETRY. Nothing is copied.
#
# A `centroids()` store is the one case the scan does not represent: its
# geometry is the stored centroid (x_index, y_index), not `geom`. Those
# columns are in the on-disk frame, so the point is built before the pending
# transform and the transform is applied to the point.
.pgstore_to_dbspatial <- function(store, extent = NULL, tile_idx = NULL,
    duckdb_params = list()) {
    GiottoUtils::package_check("dbSpatial")
    checkmate::assert_list(duckdb_params)
    conn <- duckdb_params$conn %||% .duckdb_connect()

    if (!isTRUE(store@params$use_xy_as_geom)) {
        x <- .pstore_to_duckdb(store, extent = extent, tile_idx = tile_idx,
            duckdb_params = list(conn = conn, name = duckdb_params$name))
        view_name <- dbplyr::remote_name(x)
    } else {
        aff <- .pgeom_pending_transform(store)
        store@post_ops <- Filter(function(op) op$type != "transform",
            store@post_ops)
        x <- .pstore_to_duckdb(store, extent = extent, tile_idx = tile_idx,
            duckdb_params = list(conn = conn))
        point <- "ST_Point(x_index, y_index) AS geom"
        sql <- sprintf('SELECT %s FROM "%s"',
            if ("geom" %in% colnames(x)) sprintf("* REPLACE (%s)", point)
            else paste("*,", point),
            dbplyr::remote_name(x))
        sql <- .pstore_sql_affine_wrap(sql, aff, function(sql) {
            DBI::dbGetQuery(conn,
                sprintf("SELECT * FROM (%s) AS _probe LIMIT 0", sql))
        })
        view_name <- duckdb_params$name %||%
            tolower(paste0("gd_dd_dbs_", .make_uid()))
        DBI::dbExecute(conn, sprintf('CREATE OR REPLACE TEMP VIEW "%s" AS %s',
            view_name, sql))
    }

    methods::new(
        methods::getClass("dbSpatial", where = asNamespace("dbSpatial")),
        name = view_name,
        value = dplyr::tbl(conn, view_name)
    )
}


# .pestore_to_duckdb ####
#
# The expression-store twin of `.pstore_to_duckdb`, and deliberately a much
# smaller function.
#
# `.pstore_to_duckdb` has to compile `@ops` into SQL text because the tabular
# ops have no form both engines accept -- `spat_relate` needs ST_*, `id_filter`
# needs EXISTS, `crop`/`window` are AABB literals, and `subset()` captures
# arbitrary R expressions that `.r_expr_to_sql` has to walk. The cost of that
# is a second implementation of the op registry, which is why the SQL side
# drops `join` / `tail` / `sample` with a warning and flattens op ordering.
#
# A parquetExprStore has no such problem: its subset predicates and its op
# chain are already dplyr, and dplyr lowers to Acero and to dbplyr alike. So
# this function only swaps the CARRIER -- build a tbl_dbi over DuckDB's own
# `read_parquet` instead of an arrow Dataset, then run the SAME
# `.pe_apply_axis_pred()` / `.pe_apply_ops()` the arrow path runs. That is what
# makes `output = "query"` and `output = "duckdb"` return the same values by
# construction rather than by test.
#
# Connection lifecycle mirrors `.pstore_to_duckdb`: a user-supplied conn is
# theirs and is used as-is, otherwise an ephemeral one is created and kept
# alive by the returned tbl_dbi's `$src$con`.
.pestore_to_duckdb <- function(store, fields = NULL, callback = NULL,
    duckdb_params = list()) {
    GiottoUtils::package_check("duckdb")
    GiottoUtils::package_check("dbplyr")
    GiottoUtils::package_check("DBI")
    checkmate::assert_list(duckdb_params)

    # Ours goes through `.duckdb_connect()` so the memory-limit option
    # applies; a user's connection keeps whatever settings they gave it.
    conn <- duckdb_params$conn %||% .duckdb_connect()

    specs <- .pstore_tile_specs(store)
    .pestore_guard_specs(store, specs)

    # hive_partitioning=false + a literal `source_id`: the payload itself is
    # only (row_id, col_id, value), so source_id has to be injected, and
    # letting duckdb infer it from the directory name would also let it pick
    # the type. As a literal it is VARCHAR, matching what arrow's hive
    # partitioning hands back and what the op payloads join against.
    base_view_name <- tolower(paste0("gd_pe_", .make_uid()))
    arms <- vapply(specs, function(spec) {
        path_escaped <- gsub("'", "''", spec$dir_path, fixed = TRUE)
        sprintf("SELECT *, %s FROM read_parquet('%s*.parquet', hive_partitioning=false)",
            .pstore_source_literal_col(spec), path_escaped)
    }, FUN.VALUE = character(1L))
    DBI::dbExecute(conn, sprintf('CREATE OR REPLACE TEMP VIEW "%s" AS %s',
        base_view_name, paste(arms, collapse = " UNION ALL ")))

    x <- dplyr::tbl(conn, base_view_name)

    # --- the arrow pipeline, verbatim ---
    # A union carries its substores' subset state in one composite
    # source_id-aware expression; DuckDB pushes that disjunction through the
    # UNION ALL and constant-folds each arm's source_id away, leaving a bare
    # id range on each scan. No per-arm construction needed.
    if (inherits(store, "unionParquetExprStore")) {
        filt <- .union_substore_filter_expr(store@stores)
        if (!is.null(filt)) x <- dplyr::filter(x, !!filt)
    } else {
        x <- .pe_apply_axis_pred(x, .pe_axis_pred(store@cell_idx), "row_id")
        x <- .pe_apply_axis_pred(x, .pe_axis_pred(store@gene_idx), "col_id")
    }
    x <- .pe_apply_ops(x, store@ops)
    if (!is.null(fields)) x <- dplyr::select(x, dplyr::all_of(fields))
    if (!is.null(callback)) x <- callback(x)

    # Register the compiled query as a view so `dbplyr::remote_name()` on the
    # result is a handle a caller can hit with plain SQL, as it is for
    # `.pstore_to_duckdb`.
    #
    # `duckdb_params$name` names that handle. The arrow bridge this replaced
    # applied it to the registered scanner, which was likewise the object the
    # returned tbl pointed at, so the caller-visible meaning carries over.
    final_view_name <- duckdb_params$name %||%
        tolower(paste0("gd_pe_final_", .make_uid()))
    DBI::dbExecute(conn, sprintf('CREATE OR REPLACE TEMP VIEW "%s" AS %s',
        final_view_name, as.character(dbplyr::remote_query(x))))
    tbl <- dplyr::tbl(conn, final_view_name)
    attr(tbl, "view_name") <- base_view_name
    tbl
}


# .pestore_to_dbmatrix ####
#
# A dbSparseMatrix view over the `.pestore_to_duckdb()` scan. Nothing is
# copied: the scan already carries the subset predicates and @ops, and this
# renumbers both axes to view positions and wraps the result.
#
# Renumbering comes after the op chain because op payloads are keyed by
# on-disk id (adr/0003). Positions follow @cell_idx / @gene_idx order, which
# is not sorted (HVF-ranked gene subsets are the usual case), so they come
# from a lookup table, never from a rank over the ids. A union needs the cell
# lookup even without a subset, since row_id repeats across substores; the
# lookup mirrors `.pestore_remap_query()`.
#
# Unlike "duckdb", this output is the matrix's values, so @post_ops run too.
# A lazy carrier never leaves the engine, so the suffix simply continues the
# same query (executors are keyed by op type and carrier, not slot: adr/0004).
.pestore_to_dbmatrix <- function(store, duckdb_params = list()) {
    GiottoUtils::package_check("dbMatrix")
    checkmate::assert_list(duckdb_params)

    conn <- duckdb_params$conn %||% .duckdb_connect()
    x <- .pestore_to_duckdb(store, duckdb_params = list(conn = conn))
    x <- .pe_apply_ops(x, store@post_ops)
    row_id <- col_id <- NULL  # NSE

    register_lut <- function(df) {
        name <- tolower(paste0("gd_pe_lut_", .make_uid()))
        duckdb::duckdb_register_arrow(conn, name, arrow::as_arrow_table(df))
        dplyr::tbl(conn, name)
    }
    axis_lut <- function(idx, n, col, pos) {
        orig <- if (length(idx) > 0L) idx else seq_len(n)
        stats::setNames(data.frame(as.integer(orig), seq_along(orig)),
            c(col, pos))
    }

    if (inherits(store, "unionParquetExprStore")) {
        offset <- 0L
        cell_lut <- lapply(store@stores, function(s) {
            lut <- axis_lut(s@cell_idx, s@n_cells, "row_id", "j_pos")
            lut$j_pos <- lut$j_pos + offset
            offset <<- offset + nrow(lut)
            cbind(source_id = s@uid, lut)
        })
        x <- dplyr::inner_join(x, register_lut(do.call(rbind, cell_lut)),
            by = c("source_id", "row_id"))
        # Per substore, like the cells: substores share feat_ids but not
        # on-disk col_id layout, so one gene can sit at a different col_id
        # in each.
        if (any(vapply(store@stores, function(s) length(s@gene_idx) > 0L,
            logical(1L)))) {
            gene_lut <- lapply(store@stores, function(s) {
                cbind(source_id = s@uid,
                    axis_lut(s@gene_idx, s@n_genes, "col_id", "i_pos"))
            })
            x <- dplyr::inner_join(x, register_lut(do.call(rbind, gene_lut)),
                by = c("source_id", "col_id"))
        } else {
            x <- dplyr::mutate(x, i_pos = col_id)
        }
    } else {
        if (length(store@cell_idx) > 0L) {
            x <- dplyr::inner_join(x, register_lut(
                axis_lut(store@cell_idx, 0L, "row_id", "j_pos")),
                by = "row_id")
        } else {
            x <- dplyr::mutate(x, j_pos = row_id)
        }
        if (length(store@gene_idx) > 0L) {
            x <- dplyr::inner_join(x, register_lut(
                axis_lut(store@gene_idx, 0L, "col_id", "i_pos")),
                by = "col_id")
        } else {
            x <- dplyr::mutate(x, i_pos = col_id)
        }
    }

    # storage axes are i = gene (col_id), j = cell (row_id)
    ij <- .pe_orient(store, "i_pos", "j_pos")
    x <- dplyr::transmute(x,
        i = !!rlang::sym(ij[[1L]]),
        j = !!rlang::sym(ij[[2L]]),
        x = dplyr::sql("CAST(value AS DOUBLE)"))

    view_name <- duckdb_params$name %||%
        tolower(paste0("gd_pe_dbm_", .make_uid()))
    DBI::dbExecute(conn, sprintf('CREATE OR REPLACE TEMP VIEW "%s" AS %s',
        view_name, as.character(dbplyr::remote_query(x))))

    methods::new(
        methods::getClass("dbSparseMatrix", where = asNamespace("dbMatrix")),
        value = dplyr::tbl(conn, view_name),
        name = view_name,
        init = TRUE,
        dims = as.integer(dim(store)),
        dim_names = lapply(dimnames(store), function(d) {
            factor(d, levels = unique(d))
        })
    )
}

# `conn` and `name` are keys of `duckdb_params`, not arguments of `storeRead`.
# Passed directly they land in `...`, which no duckdb path reads -- the caller
# then gets a working tbl_dbi on an ephemeral connection that is not theirs,
# with nothing to indicate the setting was dropped. Silence is the wrong answer
# there: the result looks right and the thing they wanted to control is not in
# use.
#
# Only these two names are rejected, and only on the duckdb paths. A catch-all
# on unrecognised `...` would misfire -- `omit_internals` is a formal on the
# tabular stores but lands in `...` for an expression store, and the geom
# stores pass `extent` / `tile_idx` through legitimately. Nothing downstream
# accepts either (the pestore `...` reaches `arrow::open_dataset`, whose
# formals are sources / schema / partitioning / hive_style / unify_schemas /
# format / factory_options), so there is no caller to break.
#
# Sedona has no equivalent: `.pstore_to_sedona` takes no `duckdb_params` and
# registers into a process-global session rather than a connection, so there is
# nothing to mis-pass.
.check_duckdb_dots <- function(dots) {
    bad <- intersect(c("conn", "name"), names(dots))
    if (length(bad) == 0L) return(invisible(NULL))
    stop("[storeRead][duckdb] ", paste(sprintf("`%s`", bad), collapse = ", "),
        " must be passed inside `duckdb_params`, not directly to ",
        "`storeRead()`:\n  storeRead(x, output = \"duckdb\", ",
        "duckdb_params = list(",
        paste(sprintf("%s = ...", bad), collapse = ", "), "))",
        call. = FALSE)
}


# `@uid` names the on-disk `source_id=` directory. A store minted fresh from a
# path gets a NEW uid, which points this scan at a directory that is not there
# -- the arrow path answers that with an empty result, so the failure is worth
# naming here rather than leaving as duckdb's "No files found".
.pestore_guard_specs <- function(store, specs) {
    if (length(specs) == 0L) {
        stop("[storeRead][pestore->duckdb] no source partitions resolved for ",
            toString(class(store)), call. = FALSE)
    }
    missing <- !vapply(specs, function(s) dir.exists(s$dir_path), logical(1L))
    if (any(missing)) {
        stop("[storeRead][pestore->duckdb] no parquet partition at:\n  ",
            paste(vapply(specs[missing], `[[`, character(1L), "dir_path"),
                collapse = "\n  "),
            "\n  `@uid` must match the on-disk `source_id=` directory.",
            call. = FALSE)
    }
    invisible(NULL)
}


# Resolve the per-tile directories that should back a SQL backend's base
# view. Used by both `.pstore_to_sedona` and `.pstore_to_duckdb`; the
# returned spec list is engine-neutral (just directory paths + partition
# metadata).
#
# Returns a list of specs, each:
#   list(uid, root, tile_index, dir_path, has_tile_index)
#
# - `uid`: source uid for the substore (becomes `source_id` literal).
# - `root`: the substore's hive root (`@path`), which holds `source_id=<uid>/`.
# - `tile_index`: integer index parsed from `tile_index=<n>/` (or 0L for stores
#   without a tile_index partition layer; in that case `has_tile_index = FALSE`
#   and tile_index is unused).
# - `dir_path`: filesystem directory passed to the engine's parquet reader
#   (`sd_read_parquet` / `read_parquet`); always ends with `/` so the engine
#   lists files under it rather than treating it as a single file path.
# - `has_tile_index`: TRUE for `parquetGeomBase`-inheriting stores (flat geom +
#   tiled geom both write a `tile_index=<n>` partition); FALSE for flat tabular
#   `parquetStore` which only has the `source_id=<uid>` partition.
#
# The list carries attribute `tile_filtered`: TRUE when a `tile_idx` arg or
# `@tile_filter` selected a subset of tiles.
#
# Pruning rules:
#   - If `tile_idx_arg` is supplied: keep only matching `tile_index=<n>` dirs.
#   - Else if `store@tile_filter` is set (parquetGeomTileStore only): keep
#     those.
#   - Else: include all tile dirs.
#
# `unionParquetStore` substores are walked in order — one spec per substore
# tile directory.
#
# `parquetExprStore` shares the no-tile branch: it writes the same
# `source_id=<uid>/` partition and has no tile layer, so the spec it produces
# is the flat tabular one. Its union must be named explicitly here — unlike
# every other union in the package it does not extend `fileStore`, so falling
# through to `list(store)` would reach for a `@path` slot the class lacks.
.pstore_tile_specs <- function(store, tile_idx_arg = NULL) {
    substores <- if (inherits(store, c("unionParquetStore",
                                       "unionParquetExprStore"))) {
        store@stores
    } else {
        list(store)
    }
    has_tile_index <- inherits(store, "parquetGeomBase")

    # Only parquetGeomTileStore exposes @tile_filter — flat geom stores have a
    # single tile_index=0 and no filter.
    eff_tile_idx <- if (!is.null(tile_idx_arg)) {
        as.integer(tile_idx_arg)
    } else if (inherits(store, "parquetGeomTileStore") &&
               length(store@tile_filter) > 0L) {
        store@tile_filter
    } else {
        NULL
    }

    specs <- unlist(lapply(substores, function(s) {
        uid <- s@uid
        source_dir <- file.path(s@path, paste0("source_id=", uid))
        if (!has_tile_index) {
            return(list(list(
                uid = uid,
                root = s@path,
                tile_index = 0L,
                dir_path = paste0(source_dir, "/"),
                has_tile_index = FALSE
            )))
        }
        tile_dirs <- list.files(source_dir, pattern = "^tile_index=",
            full.names = TRUE)
        if (length(tile_dirs) == 0L) return(list())
        tile_idxs <- as.integer(sub("^tile_index=", "", basename(tile_dirs)))
        if (!is.null(eff_tile_idx)) {
            keep <- tile_idxs %in% eff_tile_idx
            tile_dirs <- tile_dirs[keep]
            tile_idxs <- tile_idxs[keep]
        }
        if (length(tile_dirs) == 0L) return(list())
        Map(function(n, p) list(
            uid = uid,
            root = s@path,
            tile_index = n,
            dir_path = paste0(p, "/"),
            has_tile_index = TRUE
        ), tile_idxs, tile_dirs)
    }), recursive = FALSE)
    attr(specs, "tile_filtered") <- !is.null(eff_tile_idx)
    specs
}

# sedonadb gained hive partition discovery in 0.4.0, which the sedona reader
# is built on. Older versions count as not installed for engine selection.
.sedonadb_has_discovery <- function() {
    utils::packageVersion("sedonadb") >= "0.4.0"
}

# Base-view SQL over hive discovery: one arm per substore root, narrowed to
# that substore's `source_id` and, when tiles were selected, to those
# `tile_index` values. Both engines prune files on these partition
# predicates, so tile selection stays file-level without per-tile views.
#
# `from_fn(root)` returns the engine's FROM target for a root. `cast_fn(col,
# type)` casts a discovered partition column: duckdb types them through
# `hive_types` already, sedona discovers them as Utf8View and needs
# `arrow_cast` to reach the Utf8 / Int32 the rest of the package joins on.
.pstore_hive_base_sql <- function(specs, from_fn, cast_fn) {
    uids <- unique(vapply(specs, `[[`, character(1L), "uid"))
    tile_filtered <- isTRUE(attr(specs, "tile_filtered"))
    arms <- vapply(uids, function(uid) {
        sp <- Filter(function(x) identical(x$uid, uid), specs)
        has_tile <- sp[[1L]]$has_tile_index
        part <- if (has_tile) c("source_id", "tile_index") else "source_id"
        select_sql <- sprintf("* EXCLUDE (%s), %s AS source_id",
            paste(part, collapse = ", "), cast_fn("source_id", "string"))
        where_sql <- sprintf("source_id = '%s'", gsub("'", "''", uid))
        if (has_tile) {
            tile_sql <- cast_fn("tile_index", "int")
            select_sql <- paste0(select_sql, ", ", tile_sql, " AS tile_index")
            if (tile_filtered) {
                tiles <- vapply(sp, `[[`, integer(1L), "tile_index")
                where_sql <- sprintf("%s AND %s IN (%s)", where_sql,
                    tile_sql, paste(tiles, collapse = ", "))
            }
        }
        sprintf("SELECT %s FROM %s WHERE %s", select_sql,
            from_fn(sp[[1L]]$root, has_tile), where_sql)
    }, FUN.VALUE = character(1L))
    paste(arms, collapse = " UNION ALL ")
}

# Literal `source_id` column for one per-source SELECT arm. Only the
# expression-store duckdb path reads per source; its union filter relies on
# DuckDB folding each arm's constant `source_id` away.
.pstore_source_literal_col <- function(spec) {
    sprintf("'%s' AS source_id", gsub("'", "''", spec$uid, fixed = TRUE))
}


# Build the inner SELECT SQL for a parquet-backed SQL backend (sedona,
# duckdb). Translates `@crop`/`@window` (AABB), `@ops` (filter / head /
# distinct / spat_relate / id_filter), and final projection
# (`lazy_fields` / DISTINCT / `*`) into a single SQL string against
# `base_view_name`.
#
# Engine-specific bits are passed as functions:
#   - `geom_sql_fn(op, store)` -> SQL for the WKT side of a spat_relate
#     predicate (sedona includes SRID; duckdb omits it).
#   - `register_id_fn(ids_tab)` -> registers a cached id arrow Table as an
#     engine-side view, returns the view name (sedona uses sd_to_view,
#     duckdb uses duckdb_register_arrow).
# `engine` is a short label embedded in warning messages.
.pstore_sql_inner <- function(store, base_view_name, extent_arg,
        lazy_fields, geom_sql_fn, register_id_fn, engine) {
    where_clauses <- character(0L)

    # Crop/window AABB — float range on centroid columns; parquet stats
    # pushdown. @crop/@window only exist on geom-base stores; flat
    # parquetStore skips.
    e <- if (inherits(store, "parquetGeomBase")) .pstore_active_extent(store) else NULL
    if (!is.null(extent_arg)) {
        e <- if (!is.null(e)) terra::intersect(e, ext(extent_arg)) else ext(extent_arg)
    }
    if (!is.null(e)) {
        ev <- .ext_to_num_vec(e)
        where_clauses <- c(where_clauses, sprintf(
            "x_index >= %.17g AND x_index <= %.17g AND y_index >= %.17g AND y_index <= %.17g",
            ev[[1L]], ev[[2L]], ev[[3L]], ev[[4L]]
        ))
    }

    # The chain compiles to one flat SELECT, whose WHERE reads the columns as
    # stored. An `id_prefix` or `id_rename` op is applied by wrapping that
    # SELECT. An op after it that reads the changed column starts a new stage:
    # the query so far, IDs changed, becomes the FROM of the next SELECT,
    # which the engines inline into one plan rather than materialize.
    from_sql <- sprintf('"%s"', base_view_name)
    alias <- base_view_name
    n_stage <- 1L
    distinct_cols <- NULL
    limit_n <- NULL
    id_ops <- list()
    for (op in store@ops) {
        changed <- vapply(id_ops, `[[`, character(1L), "col")
        if (length(intersect(changed, .op_cols_read(op))) > 0L) {
            inner <- .sql_stage_select(from_sql, where_clauses,
                .sql_select_cols(distinct_cols), limit_n)
            inner <- .sql_wrap_id_ops(inner, id_ops,
                projected = distinct_cols, register_id_fn = register_id_fn)
            n_stage <- n_stage + 1L
            alias <- sprintf("_stage%d", n_stage)
            from_sql <- sprintf('(%s) AS "%s"', inner, alias)
            where_clauses <- character(0L)
            distinct_cols <- NULL
            limit_n <- NULL
            id_ops <- list()
        }
        switch(op$type,
            "id_prefix" = ,
            "id_rename" = id_ops <- c(id_ops, list(op)),
            "filter"   = where_clauses <- c(where_clauses,
                .r_expr_to_sql(op$expr, register_id_fn)),
            "head"     = limit_n <- op$n,
            "distinct" = distinct_cols <- op$cols,
            "spat_relate" = {
                if (!is.null(op$y_wkt)) {
                    sql_pred <- .sql_relation_fn(op$relation)
                    geom_sql <- geom_sql_fn(op, store)
                    where_clauses <- c(where_clauses, sprintf(
                        "%s(geom, %s)", sql_pred, geom_sql
                    ))
                } else {
                    warning(sprintf(
                        "[storeRead][%s] spat_relate with stored y is not yet implemented in the %s compile; the op is skipped",
                        engine, engine
                    ), call. = FALSE)
                }
            },
            "id_filter" = {
                # Internal op type — injected by `.spat_relate_narrow` when
                # a chain has multiple spat_relate ops so we don't re-run
                # earlier predicates. Engine registers the cached ids as a
                # view, returns its name; this helper builds the correlated
                # EXISTS subquery on the join keys.
                id_view_name <- register_id_fn(op$ids_tab)
                # `by` reads as in dplyr: a name is the store's column, its
                # value the ids table's (a view keeps a polygon store's
                # poly_ID by cell_ID)
                id_keys <- unname(op$by)
                store_keys <- names(op$by) %||% id_keys
                store_keys[!nzchar(store_keys)] <- id_keys[!nzchar(store_keys)]
                join_conds <- sprintf('"%s"."%s" = "%s"."%s"',
                    id_view_name, id_keys, alias, store_keys)
                where_clauses <- c(where_clauses, sprintf(
                    'EXISTS (SELECT 1 FROM "%s" WHERE %s)',
                    id_view_name, paste(join_conds, collapse = " AND ")
                ))
            },
            "tail"     = ,
            "sample"   = ,
            "join"     = warning(sprintf(
                "[storeRead][%s] op '%s' cannot be expressed as SQL and is skipped",
                engine, op$type), call. = FALSE),
            warning(sprintf("[storeRead][%s] unknown op type '%s' skipped",
                engine, op$type), call. = FALSE)
        )
    }

    # Column projection — DISTINCT op wins (it specifies its own cols);
    # otherwise honor `lazy_fields` if the caller narrowed via `[, j]` or
    # `fields = ...`; otherwise project everything.
    select_sql <- if (!is.null(distinct_cols)) {
        .sql_select_cols(distinct_cols)
    } else if (!is.null(lazy_fields)) {
        paste(sprintf('"%s"', lazy_fields), collapse = ", ")
    } else {
        "*"
    }
    inner_sql <- .sql_stage_select(from_sql, where_clauses, select_sql,
        limit_n)
    .sql_wrap_id_ops(inner_sql, id_ops,
        projected = distinct_cols %||% lazy_fields,
        register_id_fn = register_id_fn)
}

# One stage of the compiled chain.
.sql_stage_select <- function(from_sql, where_clauses, select_sql,
                              limit_n = NULL) {
    where_sql <- if (length(where_clauses) > 0L) {
        paste("WHERE", paste(where_clauses, collapse = " AND "))
    } else {
        ""
    }
    out <- trimws(sprintf("SELECT %s FROM %s %s", select_sql, from_sql,
        where_sql))
    if (!is.null(limit_n)) out <- paste(out, "LIMIT", limit_n)
    out
}

.sql_select_cols <- function(distinct_cols = NULL) {
    if (is.null(distinct_cols)) return("*")
    paste("DISTINCT", paste(sprintf('"%s"', distinct_cols), collapse = ", "))
}

# Wrap a finished SELECT so its ID columns come out changed by `id_ops`, in
# order: a prefix concatenated, a rename joined to its map (registered as a
# view, as an `id_filter`'s IDs are). `projected`: the columns the SELECT
# keeps, or NULL for all of them.
.sql_wrap_id_ops <- function(inner_sql, id_ops, projected = NULL,
                             register_id_fn) {
    out <- inner_sql
    for (k in seq_along(id_ops)) {
        op <- id_ops[[k]]
        if (!is.null(projected) && !op$col %in% projected) next
        col <- sprintf('"%s"', op$col)
        alias <- sprintf('"_id_op%d"', k)
        out <- if (identical(op$type, "id_prefix")) {
            sprintf("SELECT * EXCLUDE (%s), ('%s' || %s) AS %s FROM (%s) AS %s",
                col, gsub("'", "''", op$prefix, fixed = TRUE), col, col,
                out, alias)
        } else {
            lut <- register_id_fn(.id_rename_table(op$map))
            sprintf(paste0('SELECT %s.* EXCLUDE (%s), COALESCE("%s"."_id_new", ',
                '%s.%s) AS %s FROM (%s) AS %s LEFT JOIN "%s" ON %s.%s = ',
                '"%s"."_id_old"'),
                alias, col, lut, alias, col, col, out, alias, lut, alias, col,
                lut)
        }
    }
    out
}

# The columns an op reads: where the SQL compile starts a new stage.
.op_cols_read <- function(op) {
    switch(op$type %||% "",
        "filter"    = all.vars(op$expr),
        "distinct"  = op$cols,
        "id_filter" = unique(c(names(op$by), unname(op$by))),
        "join"      = unique(c(names(op$by), unname(op$by))),
        character(0L))
}


# Wrap an inner SELECT in an outer SELECT that applies a pending affine
# transform via ST_Affine. No-op when `aff` is NULL. The engine-specific
# `schema_probe_fn(inner_sql)` returns a data.frame whose names enumerate
# the projection's columns (used to emit non-geom cols verbatim and
# replace geom with ST_Affine(geom, ...)).
#
# duckdb and sedonadb (>= 0.5) both take the PostGIS argument order,
# ST_Affine(geom, a, b, d, e, xoff, yoff) with x' = a*x + b*y + xoff and
# y' = d*x + e*y + yoff. sedonadb 0.4 took a transposed order; the
# DESCRIPTION pin excludes it.
.pstore_sql_affine_wrap <- function(inner_sql, aff, schema_probe_fn) {
    if (is.null(aff)) return(inner_sql)
    schema_df <- schema_probe_fn(inner_sql)
    other_cols <- setdiff(names(schema_df), "geom")
    m <- aff@affine
    # Pre-multiply convention: M %*% c(x, y, 1)
    coefs <- c(m[1L, 1L], m[1L, 2L], m[2L, 1L], m[2L, 2L], m[1L, 3L], m[2L, 3L])
    affine_expr <- sprintf(
        "ST_Affine(geom, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g) AS geom",
        coefs[1L], coefs[2L], coefs[3L], coefs[4L], coefs[5L], coefs[6L]
    )
    outer_select <- if (length(other_cols) > 0L) {
        paste(c(paste(sprintf('"%s"', other_cols), collapse = ", "), affine_expr),
            collapse = ", ")
    } else {
        affine_expr
    }
    sprintf("SELECT %s FROM (%s) AS _t", outer_select, inner_sql)
}


# Translate an inlined R call expression to a SQL WHERE fragment.
# Handles operators produced by subset() after .inline_local_vars():
#   ==, !=, <, <=, >, >=, &/&&, |/||, !, (, %in%, is.na
# Half-plane filter exprs (a*x_index + b*y_index >= c) translate naturally
# since arithmetic operators map directly to SQL.
# Falls back to deparse() with a warning for unrecognised operators.
.r_expr_to_sql <- function(expr, register_id_fn = NULL) {
    if (is.name(expr)) return(sprintf('"%s"', as.character(expr)))
    if (is.atomic(expr)) {
        if (is.character(expr)) {
            escaped <- gsub("'", "''", expr)
            if (length(escaped) == 1L) return(sprintf("'%s'", escaped))
            return(sprintf("('%s')", paste(escaped, collapse = "', '")))
        }
        if (is.logical(expr)) return(if (isTRUE(expr)) "TRUE" else "FALSE")
        if (length(expr) == 1L) return(as.character(expr))
        return(sprintf("(%s)", paste(expr, collapse = ", ")))
    }
    if (!is.call(expr)) {
        warning("[storeRead][sedona] cannot translate expression to SQL; using deparse()",
            call. = FALSE)
        return(deparse(expr))
    }
    fn   <- as.character(expr[[1L]])
    args <- as.list(expr[-1L])
    L <- function() .r_expr_to_sql(args[[1L]], register_id_fn)
    R <- function() .r_expr_to_sql(args[[2L]], register_id_fn)
    switch(fn,
        "=="   = sprintf("%s = %s",     L(), R()),
        "!="   = sprintf("%s != %s",    L(), R()),
        "<"    = sprintf("%s < %s",     L(), R()),
        "<="   = sprintf("%s <= %s",    L(), R()),
        ">"    = sprintf("%s > %s",     L(), R()),
        ">="   = sprintf("%s >= %s",    L(), R()),
        "+"    = sprintf("%s + %s",     L(), R()),
        "-"    = if (length(args) == 1L) sprintf("-%s", L())
                 else sprintf("%s - %s", L(), R()),
        "*"    = sprintf("%s * %s",     L(), R()),
        "/"    = sprintf("%s / %s",     L(), R()),
        "&"    = ,
        "&&"   = sprintf("(%s AND %s)", L(), R()),
        "|"    = ,
        "||"   = sprintf("(%s OR %s)",  L(), R()),
        "!"    = sprintf("NOT (%s)",    L()),
        "("    = sprintf("(%s)",        L()),
        "%in%" = {
            rhs <- args[[2L]]
            # inline c(...) literals arrive as call objects — evaluate them
            if (is.call(rhs)) rhs <- eval(rhs)
            .sql_in_clause(L(), rhs, register_id_fn)
        },
        "is.na" = sprintf("%s IS NULL", L()),
        {
            warning(sprintf(
                "[storeRead][sedona] unsupported op '%s' in filter expression; using deparse()",
                fn), call. = FALSE)
            deparse(expr)
        }
    )
}

.pstore_fields_requested <- function(store, fields = NULL) {
    if (isTRUE(attr(fields, "lazy"))) return(fields) # already expanded, pass through
    if (is.null(fields) && is.null(store@fields)) return(NULL)
    if (!is.null(fields) && !is.null(store@fields)) {
        return(intersect(fields, store@fields))
    }
    fields %||% store@fields
}

.pstore_lazy_fields <- function(store, fields, output) {
    if (isTRUE(attr(fields, "lazy"))) return(fields)
    sql <- output %in% c("duckdb", "sedona")
    # points `geom` is virtual: the SQL views build it, arrow reads never
    # fetch an on-disk one (adr/0029)
    arrow_points <- !sql && .pgeom_xy_points(store)
    if (is.null(fields)) {
        if (!arrow_points || !"geom" %in% .pstore_disk_fields(store)) {
            return(NULL)
        }
        lazy <- setdiff(.pstore_disk_fields(store), "geom")
        attr(lazy, "lazy") <- TRUE
        return(lazy)
    }

    # Restrict user fields to upstream-available (on-disk) cols. Any
    # requested fields that come from queued join ops' y-stores will be
    # materialized post-join by `.apply_op` and narrowed back via the final
    # select in `.pbase_storeread_processing` -- they must NOT appear in
    # the upstream parquet projection.
    disk <- .pstore_disk_fields(store) %||% character(0L)
    if (sql && .pgeom_xy_points(store)) disk <- union(disk, "geom")
    lazy <- intersect(fields, disk)

    # Widen with cols referenced by queued ops -- arrow/dplyr's `select`
    # strips cols from the lazy schema, so filter predicates referencing
    # `[, j]`-dropped cols would fail at compile time. SQL engines (sedona)
    # reference cols via FROM regardless of SELECT projection, so no
    # widening is needed there. Final narrowing back to `fields` happens
    # in `.pbase_storeread_processing` after ops apply.
    if (output != "sedona") {
        op_refs <- .pstore_op_referenced_cols(store)
        if (length(op_refs) > 0L) {
            lazy <- unique(c(op_refs, lazy))
        }
    }

    # store requirements
    if (inherits(store, "parquetGeomBase")) {
        lazy <- unique(c("x_index", "y_index", "tile_index", lazy))
    }

    # output requirements
    if (!output %in% c("query", "duckdb", "sedona")) { # if a materialized format...
        lazy <- unique(c("source_id", "row_index", lazy))
    }
    if (output %in% c("terra", "sf", "vertex_dt")) {
        lazy <- unique(c("geom", lazy))
    }
    if (arrow_points) lazy <- setdiff(lazy, "geom")
    attr(lazy, "lazy") <- TRUE
    lazy
}

# Cols referenced by queued ops that downstream filter compile needs visible
# in the lazy schema. Intersected with disk_fields so synthetic / undeclared
# symbols (already inlined by `.inline_local_vars`) don't leak through, and
# so that y-side cols referenced by post-join filters don't get projected
# from the upstream (x-only) parquet -- those come in naturally via the
# join op's .apply_op handler.
.pstore_op_referenced_cols <- function(store) {
    if (length(store@ops) == 0L) return(character(0L))
    refs <- lapply(store@ops, function(op) {
        switch(op$type %||% "",
            "filter"   = all.vars(op$expr),
            "distinct" = op$cols,
            # Join keys must be visible in the upstream projection so
            # `.apply_op`'s dplyr::inner_join can find them on the x side.
            # `op$by` follows data.table syntax: names() = x cols, values
            # = y cols (or unnamed for same-name joins).
            "join"     = {
                nm <- names(op$by)
                if (is.null(nm)) op$by else nm
            },
            # spat_relate needs the `geom` column materialized so the arrow
            # path can build a SpatVector and call terra::relate.
            "spat_relate" = "geom",
            "id_prefix" = ,
            "id_rename" = op$col,
            character(0L)
        )
    })
    refs <- unique(unlist(refs))
    disk <- .pstore_disk_fields(store)
    if (is.null(disk)) return(refs)
    intersect(refs, disk)
}

# Effective schema of a store at the point downstream code is about to add
# the next op. Equals on-disk cols plus any cols recursively brought in by
# already-queued join ops. y's specials (row_index, source_id, etc.) are
# dropped except for the join keys, mirroring `.apply_op`'s join compile.
#
# Used to decide what symbols in `subset()` predicates and `[, j]` selectors
# are legitimate column references vs local R variables to inline. Computed
# JIT from `@ops` rather than cached on the store, so direct `@ops`
# manipulation (a supported pattern per AGENTS.md) stays correct.
.pstore_effective_schema <- function(store) {
    base <- .pstore_disk_fields(store) %||% character(0L)
    # points `geom` is virtual: always nameable, built where an engine needs it
    if (.pgeom_xy_points(store)) base <- union(base, "geom")
    for (op in store@ops) {
        if (identical(op$type, "join")) {
            y_eff <- .pstore_effective_schema(op$y)
            y_drop <- setdiff(specialCols(op$y), unname(op$by))
            base <- unique(c(base, setdiff(y_eff, y_drop)))
        }
    }
    base
}

# Emit a SQL IN clause. A long list is registered with the engine as a table
# and matched with a subquery: written into the query text instead, it is
# parsed and planned on every read, which on 169k IDs took 2-3 s against
# 8-11 ms registered (duckdb, sedona). A short list stays inline, where it is
# a constant filter the scan can prune row groups with; below about 100 IDs
# inline was also 1-2 ms faster. Without a registration hook the long list
# falls back to a VALUES subquery, named explicitly since DataFusion calls
# the column `column1` and DuckDB `col0`.
.sql_in_clause <- function(col_sql, vals, register_id_fn = NULL) {
    threshold <- getOption("giottodisk.sedona_in_subquery_threshold", 100L)
    if (length(vals) > threshold && !is.null(register_id_fn)) {
        name <- register_id_fn(arrow::arrow_table(v = vals))
        return(sprintf('%s IN (SELECT "v" FROM "%s")', col_sql, name))
    }
    if (length(vals) > threshold) {
        vals_sql <- if (is.character(vals)) {
            paste(sprintf("('%s')", gsub("'", "''", vals)), collapse = ", ")
        } else {
            paste(sprintf("(%s)", vals), collapse = ", ")
        }
        sprintf("%s IN (SELECT v FROM (VALUES %s) AS _in(v))",
            col_sql, vals_sql)
    } else {
        vals_str <- if (is.character(vals)) {
            paste(sprintf("'%s'", gsub("'", "''", vals)), collapse = ", ")
        } else {
            paste(vals, collapse = ", ")
        }
        sprintf("%s IN (%s)", col_sql, vals_str)
    }
}
