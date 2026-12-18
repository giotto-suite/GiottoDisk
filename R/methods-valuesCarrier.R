#' @include class-viewCoordinator.R
NULL

# valuesCarrier (parquetCoordinator) ####
#
# What GiottoClass's spatValues() reads a backed object's values into. Only a
# polygon store is read lazily today: spatial locations and cell metadata are
# held in memory even on a backed object, and an expression slice is read
# narrow and small. Those in-memory tables are lifted into the carrier and
# joined with the lazy geometry there, so the geometry never enters R unless
# `output = "data.table"` asks for it. The decision: GiottoClass adr/0018.
#
# Geometry leaves every carrier as WKB, as the in-memory path writes it. A
# store's pending transform is applied by the duckdb read (ST_Affine); an
# arrow query stays in on-disk coordinates (GiottoDisk#209), so the arrow
# carrier refuses geometry with a transform pending.

#' @rdname valuesCarrier-parquetCoordinator
#' @title valuesCarrier for disk-backed objects
#' @description [GiottoClass::valuesCarrier()] for [parquetCoordinator]: the
#' lazy `output`s of [GiottoClass::spatValues()] on a disk-backed object.
#' `"duckdb"` returns a `tbl_dbi`, `"arrow"` an arrow query, and
#' `"data.table"` reads the values into memory (geometry of at most
#' `getOption("giottodisk.geom_max_rows", 1e6)` polygons).
#' @param coordinator a `parquetCoordinator`
#' @param output `"data.table"`, `"duckdb"`, `"arrow"` or `"sedona"`
#' @param ... reserved
#' @returns a carrier, see [GiottoClass::valuesCarrier()]
#' @export
setMethod("valuesCarrier", signature(coordinator = "parquetCoordinator"),
    function(coordinator, output = "data.table", ...) {
        mem <- methods::callNextMethod(coordinator, output = "data.table")
        switch(output,
            data.table = .vc_collected(mem),
            duckdb = .vc_duckdb(mem, .duckdb_connect()),
            arrow = .vc_arrow(mem),
            sedona = stop("[spatValues] output = \"sedona\" is not ",
                "available yet; use \"duckdb\".", call. = FALSE),
            stop(sprintf("[spatValues] unknown output '%s'", output),
                call. = FALSE)
        )
    }
)

# A polygon held as a store, or NULL for one held in memory.
.vc_geom_store <- function(poly) {
    x <- poly[]
    if (inherits(x, "parquetGeomBase")) x else NULL
}

# The store's columns as spatValues() names them: cell_ID, then `feats`.
.vc_store_query <- function(store, feats, output, conn = NULL) {
    attrs <- setdiff(feats, "geom")
    q <- storeRead(store, fields = unique(c("poly_ID", feats)),
        output = output,
        duckdb_params = if (!is.null(conn)) list(conn = conn) else list())
    q <- dplyr::rename(q, cell_ID = "poly_ID")
    if ("geom" %in% feats && output == "duckdb") {
        q <- dplyr::mutate(q, geom = dplyr::sql("ST_AsWKB(geom)"))
    }
    dplyr::select(q, dplyr::all_of(c("cell_ID", attrs,
        intersect("geom", feats))))
}

# An in-memory table as arrow: a list column of raw vectors (WKB) is binary.
.vc_arrow_table <- function(x) {
    cols <- lapply(x, function(v) {
        if (is.list(v) && all(vapply(v, is.raw, logical(1L)))) {
            arrow::Array$create(v, type = arrow::binary())
        } else {
            v
        }
    })
    do.call(arrow::arrow_table, cols)
}

# The table operations shared by the lazy carriers: dplyr verbs that both
# dbplyr and arrow lower.
.vc_lazy_ops <- function(lift) {
    list(
        names = function(x) colnames(x),
        rename = function(x, old, new) {
            dplyr::rename(x, !!!rlang::set_names(old, new))
        },
        select = function(x, cols) dplyr::select(x, dplyr::all_of(cols)),
        join = function(tables, how = c("full", "inner", "left"),
            base = NULL) {
            how <- match.arg(how)
            tables <- lapply(tables, lift)
            if (how == "left") tables <- c(tables[base], tables[-base])
            verb <- switch(how,
                full = dplyr::full_join,
                inner = dplyr::inner_join,
                left = dplyr::left_join)
            Reduce(function(a, b) verb(a, b, by = "cell_ID"), tables)
        },
        lift = lift,
        finish = function(x) x
    )
}

.vc_duckdb <- function(mem, conn) {
    lift <- function(x) {
        if (!is.data.frame(x)) return(x)
        name <- tolower(paste0("gd_sv_", .make_uid()))
        duckdb::duckdb_register_arrow(conn, name, .vc_arrow_table(x))
        dplyr::tbl(conn, name)
    }
    carrier <- .vc_lazy_ops(lift)
    carrier$read <- function(poly, feats) {
        store <- .vc_geom_store(poly)
        if (is.null(store)) return(lift(mem$read(poly, feats)))
        .vc_store_query(store, feats, output = "duckdb", conn = conn)
    }
    carrier
}

.vc_arrow <- function(mem) {
    lift <- function(x) if (is.data.frame(x)) .vc_arrow_table(x) else x
    carrier <- .vc_lazy_ops(lift)
    carrier$read <- function(poly, feats) {
        store <- .vc_geom_store(poly)
        if (is.null(store)) return(lift(mem$read(poly, feats)))
        if ("geom" %in% feats && !is.null(.pgeom_pending_transform(store))) {
            stop(sprintf(paste0("[spatValues] polygon '%s' has a pending ",
                "transform, which output = \"arrow\" leaves unapplied. Use ",
                "output = \"duckdb\"."), GiottoClass::objName(poly)),
                call. = FALSE)
        }
        .vc_store_query(store, feats, output = "query")
    }
    carrier
}

# In memory, as for an in-memory object; a store's geometry is read through
# duckdb, which applies a pending transform, and collected.
.vc_collected <- function(mem) {
    carrier <- mem
    carrier$read <- function(poly, feats) {
        store <- .vc_geom_store(poly)
        if (is.null(store)) return(mem$read(poly, feats))
        conn <- .duckdb_connect()
        on.exit(DBI::dbDisconnect(conn), add = TRUE)
        q <- .vc_store_query(store, feats, output = "duckdb", conn = conn)
        if ("geom" %in% feats) {
            n <- dplyr::pull(dplyr::count(q))
            max_rows <- getOption("giottodisk.geom_max_rows", 1e6)
            if (n > max_rows) {
                stop(sprintf(paste0("[spatValues] reading the geometry of ",
                    "%s polygons into memory, past ",
                    "`giottodisk.geom_max_rows` (%s). Use output = ",
                    "\"duckdb\" to keep it lazy."), format(n, big.mark = ","),
                    format(max_rows, big.mark = ",")), call. = FALSE)
            }
        }
        out <- data.table::as.data.table(dplyr::collect(q))
        if ("geom" %in% feats) {
            data.table::set(out, j = "geom",
                value = list(lapply(out$geom, as.raw)))
        }
        out
    }
    carrier
}
