# Tests for parquetEdgeStore: disk-backed network store.
# Locks down:
#   - storeCreate / round-trip via storeWrite dispatch on data.table,
#     igraph, and edge input markers
#   - three storeRead output modes (arrow / tibble / igraph)
#   - [i, j] subsetting semantics (induced subgraph, adjacency slice,
#     to-endpoint filter, named-args, negate); undirected orientation
#     symmetry and directed strict slicing
#   - node_universe preserves isolated vertices
#   - sourceAdopt moves the store and keeps its node IDs
#   - sourceWrite via gDirSource for both data.table and igraph

# ---- helpers --------------------------------------------------------------

.tiny_undirected_dt <- function() {
    # 5-vertex hand-coded undirected sNN-like edge table — canonical from <= to.
    data.table::data.table(
        from   = c("a","a","a","b","b","c","d"),
        to     = c("b","c","d","c","d","d","e"),
        weight = c(0.9, 0.7, 0.5, 0.6, 0.4, 0.8, 0.3)
    )
}

.tiny_directed_dt <- function() {
    data.table::data.table(
        from = c("a","a","b","c","c","d"),
        to   = c("b","c","c","a","d","a")
    )
}


# ---- Class basics --------------------------------------------------------

test_that("storeCreate dispatches parquetEdgeStore by type alias", {
    s1 <- storeCreate(type = "parquetEdgeStore")
    s2 <- storeCreate(type = "parquetEdge")
    expect_s4_class(s1, "parquetEdgeStore")
    expect_s4_class(s2, "parquetEdgeStore")
})

test_that("empty parquetEdgeStore is constructible without files on disk", {
    s <- parquetEdgeStore(path = tempfile())
    expect_s4_class(s, "parquetEdgeStore")
    expect_length(s@node_ids, 0L)
    expect_false(storeExists(s))
})


# ---- storeWrite paths -----------------------------------------------------

test_that("storeWrite(parquetEdgeStore, data.table) writes the edges only", {
    dt <- .tiny_undirected_dt()
    s <- storeCreate(type = "parquetEdgeStore")
    s <- storeWrite(s, dt, type = "sNN", directed = FALSE)

    expect_equal(s@n_cells, 5)
    expect_equal(s@n_edges, 7)
    expect_equal(s@type, "sNN")
    expect_false(s@directed)
    # the node IDs are in the store, int_id i at position i
    expect_identical(s@node_ids, c("a", "b", "c", "d", "e"))
    expect_identical(list.files(s@path), "edges")
    # the edges sit under the store's own source_id partition
    part <- file.path(s@path, "edges", paste0("source_id=", s@uid))
    expect_length(list.files(part, pattern = "\\.parquet$"), 1L)
    # the partition key is a path, not a column of the files
    f <- list.files(file.path(s@path, "edges"), recursive = TRUE,
        full.names = TRUE)
    expect_false("source_id" %in% names(arrow::read_parquet(f)))
    # and stays out of everything but the lazy handle
    expect_true("source_id" %in% names(storeRead(s, output = "arrow")))
    expect_false("source_id" %in% names(storeRead(s, output = "tibble")))
    g <- storeRead(s, output = "igraph", minimal = FALSE)
    expect_false("source_id" %in% igraph::edge_attr_names(g))
})

test_that("storeWrite(parquetEdgeStore, igraph) extracts edges + vertex universe", {
    g <- igraph::make_graph(c("a","b", "b","c", "c","a", "d","e"),
                            directed = FALSE)
    igraph::E(g)$weight <- c(0.5, 0.7, 0.9, 0.3)
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), g, type = "sNN")
    expect_equal(s@n_cells, 5)        # a, b, c, d, e (including isolates none)
    expect_equal(s@n_edges, 4)
    # directed inferred from is_directed(g)
    expect_false(s@directed)
})

test_that("storeWrite picks up directed from igraph::is_directed()", {
    g <- igraph::make_graph(c("a","b", "b","c"), directed = TRUE)
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), g, type = "kNN")
    expect_true(s@directed)
})

test_that("node_universe arg preserves isolated vertices", {
    dt <- data.table::data.table(from = c("a","b"), to = c("b","c"))
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), dt,
                    type = "spatial", directed = FALSE,
                    node_universe = c("a","b","c","d","e"))
    # n_cells = full universe even though d/e have no edges
    expect_equal(s@n_cells, 5)
    expect_setequal(s@node_ids, c("a","b","c","d","e"))
    expect_setequal(spatIDs(s), c("a","b","c","d","e"))
})

test_that("edgeDTInput(nodes =) keeps nodes without edges", {
    dt <- data.table::data.table(from = c("a","b"), to = c("b","c"))
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
        edgeDTInput(dt, nodes = c("a","b","c","d")), type = "spatial")
    expect_identical(s@node_ids, c("a","b","c","d"))
    expect_length(s@node_attrs, 0L)
})


# ---- node attributes -------------------------------------------------------

test_that("an igraph's vertex attributes round-trip as node attributes", {
    g <- igraph::make_graph(c("a","b", "b","c", "c","a"), directed = FALSE)
    g <- igraph::add_vertices(g, 1L, name = "d")  # isolated
    igraph::V(g)$kdist <- c(1.5, 2.5, 3.5, NA)
    igraph::V(g)$core <- c(TRUE, TRUE, FALSE, TRUE)
    igraph::E(g)$weight <- c(0.1, 0.2, 0.3)
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), g, type = "sNN")
    expect_identical(s@node_attrs, c("kdist", "core"))
    # keyed by int_id under the store's own source_id; no ID column
    f <- list.files(file.path(s@path, "nodes", paste0("source_id=", s@uid)),
        full.names = TRUE)
    expect_setequal(names(arrow::read_parquet(f)), c("int_id", "kdist", "core"))

    # a whole-store graph holds the vertices its edges reach: a, b, c
    full <- storeRead(s, output = "igraph", minimal = FALSE)
    v <- match(igraph::V(full)$name, igraph::V(g)$name)
    expect_identical(igraph::V(full)$kdist, igraph::V(g)$kdist[v])
    expect_identical(igraph::V(full)$core, igraph::V(g)$core[v])
    # the lean graph stays lean
    lean <- storeRead(s, output = "igraph")
    expect_identical(igraph::vertex_attr_names(lean), "name")

    n <- storeRead(s, output = "nodes")
    expect_identical(names(n), c("node_id", "kdist", "core"))
    expect_identical(n$node_id, c("a", "b", "c", "d"))
    expect_identical(n$kdist, c(1.5, 2.5, 3.5, NA))
})

test_that("the nodes of a subset view carry their attributes", {
    dt <- .tiny_undirected_dt()
    nodes <- data.frame(node_id = c("a","b","c","d","e"), deg = c(3, 3, 3, 4, 1))
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
        edgeDTInput(dt, nodes = nodes), type = "sNN")
    sub <- s[c("b", "e")]
    n <- storeRead(sub, output = "nodes")
    expect_identical(n$node_id, c("b", "e"))  # e kept though it lost its edge
    expect_identical(n$deg, c(3, 1))
})

test_that("node attribute tables are checked", {
    dt <- data.table::data.table(from = "a", to = "b")
    expect_error(edgeDTInput(dt, nodes = data.frame(id = "a")), "node_id")
    expect_error(edgeDTInput(dt, nodes = data.frame(node_id = c("a", "a"))),
        "repeats")
    expect_error(storeWrite(storeCreate(type = "parquetEdgeStore"), dt,
        node_attrs = data.frame(node_id = "a", int_id = 1)), "reserved")
})

test_that("storeWrite via edgeDTInput escape hatch", {
    dt <- data.table::data.table(
        u = c("a","b","b"),
        v = c("b","c","a"),
        w = c(0.1, 0.2, 0.3)
    )
    inp <- edgeDTInput(dt, from_col = "u", to_col = "v",
                       weight_col = "w")
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), inp,
                    type = "kNN", directed = TRUE)
    expect_equal(s@n_edges, 3)
    r <- storeRead(s, output = "tibble")
    expect_setequal(names(r), c("from_id", "to_id", "weight"))
})


# ---- storeRead output modes -----------------------------------------------

test_that("storeRead arrow returns a queryable arrow dataset with raw ints", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    a <- storeRead(s, output = "arrow")
    r <- dplyr::collect(a)
    expect_true(is.integer(r$from_id) || is.numeric(r$from_id))
    expect_equal(nrow(r), 7L)
})

.collect_stream <- function(x) {
    as.data.frame(nanoarrow::convert_array_stream(x))
}

.stream_names <- function(x) {
    names(nanoarrow::infer_nanoarrow_schema(x)$children)
}

test_that("storeRead arrowstream yields a nanoarrow stream of edge columns", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    st <- storeRead(s, output = "arrowstream")
    expect_s3_class(st, "nanoarrow_array_stream")
    expect_setequal(.stream_names(st), c("from_id", "to_id", "weight"))

    r <- .collect_stream(st)
    expect_equal(nrow(r), 7L)
    expect_equal(sort(r$from_id),
                 sort(dplyr::collect(storeRead(s, output = "arrow"))$from_id))
})

test_that("storeRead arrowstream honours minimal = FALSE", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    wide <- .stream_names(storeRead(s, output = "arrowstream", minimal = FALSE))
    narrow <- .stream_names(storeRead(s, output = "arrowstream"))
    expect_true(all(c("from_id", "to_id") %in% wide))
    expect_gte(length(wide), length(narrow))
})

test_that("storeRead arrowstream applies pending @ops", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    sub <- s[c("a", "b", "c")]
    expect_gt(length(sub@ops), 0L)

    # the files on disk still hold all 7 edges; the stream must not
    full <- .collect_stream(storeRead(s, output = "arrowstream"))
    got <- .collect_stream(storeRead(sub, output = "arrowstream"))
    expect_lt(nrow(got), nrow(full))
    expect_equal(nrow(got),
                 nrow(dplyr::collect(storeRead(sub, output = "arrow"))))
})

test_that("an arrowstream crosses into R arrow with the subset applied", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    sub <- s[c("a", "b", "c")]

    # a consumer on the arrow side of the C Data Interface
    rbr <- arrow::as_record_batch_reader(storeRead(sub, output = "arrowstream"))
    rt <- as.data.frame(rbr$read_table())
    expect_equal(nrow(rt),
                 nrow(dplyr::collect(storeRead(sub, output = "arrow"))))
    expect_setequal(names(rt), c("from_id", "to_id", "weight"))
})

test_that("storeRead tibble gives char node IDs", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    r <- storeRead(s, output = "tibble")
    expect_s3_class(r, "data.table")
    expect_true(is.character(r$from_id))
    expect_setequal(unique(c(r$from_id, r$to_id)), c("a","b","c","d","e"))
})

test_that("storeRead igraph constructs with char V()$name and int internals", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    g <- storeRead(s, output = "igraph")
    expect_s3_class(g, "igraph")
    expect_setequal(igraph::V(g)$name, c("a","b","c","d","e"))
    expect_equal(igraph::ecount(g), 7L)
    expect_false(igraph::is_directed(g))
})


# ---- Subsetting -----------------------------------------------------------

test_that("x[v_set] is induced subgraph (both endpoints in v_set)", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    sub <- s[c("a","b","c")]
    r <- storeRead(sub, output = "tibble")
    # only a-b, a-c, b-c qualify
    expect_equal(nrow(r), 3L)
    expect_true(all(r$from_id %in% c("a","b","c")))
    expect_true(all(r$to_id   %in% c("a","b","c")))
})

test_that("undirected x[v_a, v_b] ORs both orientations", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    # in canonical storage, "a-d" lives as from=a, to=d.
    # Querying x[c("d"), c("a")] should still find it via OR.
    r <- storeRead(s[c("d"), c("a")], output = "tibble")
    expect_equal(nrow(r), 1L)
})

test_that("directed x[v_a, v_b] is strict (no orientation OR)", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_directed_dt(),
                    type = "kNN", directed = TRUE)
    # Directed edges: a->b, a->c, b->c, c->a, c->d, d->a
    # x["a", "b"] should match a->b only
    r_ab <- storeRead(s["a", "b"], output = "tibble")
    expect_equal(nrow(r_ab), 1L)
    # x["b", "a"] should match nothing (no b->a edge)
    r_ba <- storeRead(s["b", "a"], output = "tibble")
    expect_equal(nrow(r_ba), 0L)
})

test_that("x[, v] is to-endpoint filter; undirected matches either side", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    # Edges incident to "a" in the tiny DT: a-b, a-c, a-d  (3 edges)
    r <- storeRead(s[, "a"], output = "tibble")
    expect_equal(nrow(r), 3L)
    # All three edges have "a" on one side
    expect_true(all("a" %in% r$from_id | "a" %in% r$to_id))
})

test_that("named-arg form is equivalent to positional", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_directed_dt(),
                    type = "kNN", directed = TRUE)
    r1 <- storeRead(s["a", "b"], output = "tibble")
    r2 <- storeRead(s[from = "a", to = "b"], output = "tibble")
    expect_equal(r1, r2)
})

test_that("negate = TRUE returns complement", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    full <- storeRead(s, output = "tibble")
    induced <- storeRead(s[c("a","b","c")], output = "tibble")
    neg     <- storeRead(s[c("a","b","c"), negate = TRUE],
                         output = "tibble")
    expect_equal(nrow(induced) + nrow(neg), nrow(full))
})


# ---- spatIDs -------------------------------------------------------------

test_that("spatIDs(parquetEdgeStore) returns full node universe when no subset", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    expect_setequal(spatIDs(s), c("a", "b", "c", "d", "e"))
})

test_that("spatIDs respects active subset (induced subgraph drops isolates)", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    # induced on {a,b,c,d} drops vertex e (only edge d-e leaves the subset)
    expect_setequal(spatIDs(s[c("a", "b", "c", "d")]),
                    c("a", "b", "c", "d"))
})

test_that("spatIDs on an empty parquetEdgeStore returns character(0)", {
    s <- parquetEdgeStore(path = tempfile())
    expect_identical(spatIDs(s), character(0L))
})


# ---- sourceAdopt ----------------------------------------------------------

test_that("sourceAdopt(parquetEdgeStore) moves the store into the vault", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(),
                    type = "sNN", directed = FALSE)
    gdir <- file.path(tempdir(), paste0("edge_adopt_", basename(tempfile())))
    on.exit(unlink(gdir, recursive = TRUE), add = TRUE)
    src <- gDirSource(path = gdir)
    adopted <- sourceAdopt(src, s)

    expect_true(storeExists(adopted))
    vault <- normalizePath(file.path(gdir, "artifacts"), mustWork = FALSE)
    expect_true(startsWith(normalizePath(adopted@path), vault))
    expect_identical(adopted@node_ids, s@node_ids)
    # Read still works
    r <- storeRead(adopted, output = "tibble")
    expect_equal(nrow(r), 7L)
    expect_true(sourceContains(src, adopted))
})


# ---- sourceWrite (vault-resident from the start) -------------------------

test_that("sourceWrite(gDirSource, igraph) lands as a parquetEdgeStore", {
    gdir <- file.path(tempdir(), paste0("edge_srcwrite_", basename(tempfile())))
    on.exit(unlink(gdir, recursive = TRUE), add = TRUE)
    src <- gDirSource(path = gdir)
    g <- igraph::make_graph(c("a","b","b","c","c","a"), directed = FALSE)
    s <- sourceWrite(src, g)
    expect_s4_class(s, "parquetEdgeStore")
    expect_true(sourceContains(src, s))
    expect_equal(s@n_edges, 3L)
})

test_that("sourceWrite(gDirSource, data.table, store_type='parquetEdgeStore')", {
    gdir <- file.path(tempdir(), paste0("edge_srcwrite_dt_", basename(tempfile())))
    on.exit(unlink(gdir, recursive = TRUE), add = TRUE)
    src <- gDirSource(path = gdir)
    s <- sourceWrite(src, .tiny_undirected_dt(),
                     store_type = "parquetEdgeStore",
                     type = "sNN", directed = FALSE)
    expect_s4_class(s, "parquetEdgeStore")
    expect_equal(s@n_cells, 5)
})


# ---- sourceWrite(gDirSource, giotto) — gobject promotion -----------------

.tiny_gobject <- function(n_cells = 20) {
    skip_if_not_installed("GiottoClass")
    cells <- paste0("c_", sprintf("%02d", seq_len(n_cells)))
    mat <- matrix(rpois(n_cells * 50, 2), nrow = 50, ncol = n_cells,
                  dimnames = list(paste0("g_", seq_len(50)), cells))
    sl_dt <- data.table::data.table(
        cell_ID = cells, x_index = runif(n_cells), y_index = runif(n_cells)
    )
    sl <- GiottoClass::createSpatLocsObj(
        coordinates = sl_dt, spat_unit = "cell", provenance = "cell"
    )
    g <- GiottoClass::createGiottoObject(expression = mat)
    g <- GiottoClass::setSpatialLocations(g, sl, verbose = FALSE)

    ig <- igraph::sample_gnm(n_cells, 60, directed = FALSE)
    igraph::V(ig)$name <- cells
    nn <- methods::new("nnNetObj", network = ig, nn_type = "sNN",
        name = "sNN.test", spat_unit = "cell", feat_type = "rna",
        provenance = "cell")
    options("giotto.check_valid" = FALSE)
    GiottoClass::setNearestNetwork(g, nn, verbose = FALSE)
}

test_that("sourceWrite(gDirSource, giotto) promotes in-mem -> disk-backed", {
    skip_if_not_installed("GiottoClass")
    g <- .tiny_gobject()
    expect_null(g@source)

    gdir <- file.path(tempdir(), paste0("gw_promote_", basename(tempfile())))
    on.exit(unlink(gdir, recursive = TRUE), add = TRUE)
    src <- gDirSource(path = gdir)
    gb <- sourceWrite(src, g)

    expect_s4_class(gb@source, "gDirSource")
    nn_back <- GiottoClass::getNearestNetwork(gb, output = "nnNetObj",
        spat_unit = "cell", feat_type = "rna",
        nn_type = "sNN", name = "sNN.test")
    expect_s4_class(nn_back@network, "parquetEdgeStore")
})

test_that("sourceWrite(gDirSource, giotto) is idempotent at subobject level", {
    skip_if_not_installed("GiottoClass")
    g <- .tiny_gobject()
    gdir <- file.path(tempdir(), paste0("gw_idem_", basename(tempfile())))
    on.exit(unlink(gdir, recursive = TRUE), add = TRUE)
    src <- gDirSource(path = gdir)

    # First write: in-mem -> disk-backed.
    g1 <- sourceWrite(src, g)
    nn_class_1 <- class(GiottoClass::getNearestNetwork(g1, output = "nnNetObj",
        spat_unit = "cell", feat_type = "rna",
        nn_type = "sNN", name = "sNN.test")@network)

    # Second write: passes through setter dispatch again, but the
    # backend-aware setters' inherits(dataStore) guards skip re-writing.
    # No new manifest entries, same storage classes.
    n_before <- length(list.files(file.path(gdir, "artifacts")))
    g2 <- sourceWrite(src, g1)
    n_after <- length(list.files(file.path(gdir, "artifacts")))
    expect_equal(n_after, n_before)

    nn_class_2 <- class(GiottoClass::getNearestNetwork(g2, output = "nnNetObj",
        spat_unit = "cell", feat_type = "rna",
        nn_type = "sNN", name = "sNN.test")@network)
    expect_identical(nn_class_1, nn_class_2)

    # Different gDirSource handle pointing at same path: same behavior
    src2 <- gDirSource(path = gdir)
    n_before <- length(list.files(file.path(gdir, "artifacts")))
    g3 <- sourceWrite(src2, g1)
    n_after <- length(list.files(file.path(gdir, "artifacts")))
    expect_equal(n_after, n_before)
})

test_that("sourceWrite(gDirSource, giotto) warns on cross-source", {
    skip_if_not_installed("GiottoClass")
    g <- .tiny_gobject()
    gdir1 <- file.path(tempdir(), paste0("gw_x1_", basename(tempfile())))
    gdir2 <- file.path(tempdir(), paste0("gw_x2_", basename(tempfile())))
    on.exit(unlink(c(gdir1, gdir2), recursive = TRUE), add = TRUE)
    g_back <- sourceWrite(gDirSource(path = gdir1), g)
    expect_warning(
        sourceWrite(gDirSource(path = gdir2), g_back),
        "already backed by a different source"
    )
})


# ---- as.igraph -------------------------------------------------------------

test_that("as.igraph(parquetEdgeStore) matches storeRead(output = 'igraph')", {
    dt <- .tiny_undirected_dt()
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), dt,
        type = "sNN", directed = FALSE)

    g <- igraph::as.igraph(s)
    expect_s3_class(g, "igraph")
    # identical() compares igraph internals that carry no meaning here
    expect_true(igraph::identical_graphs(g, storeRead(s, output = "igraph")))
    expect_equal(igraph::vcount(g), 5L)
    expect_equal(igraph::ecount(g), 7L)
    expect_setequal(names(igraph::V(g)), c("a", "b", "c", "d", "e"))
})

test_that("as.igraph(parquetEdgeStore) forwards ... to storeRead", {
    # a second edge column, so `minimal` has something to drop and the
    # forwarding is observable rather than assumed
    dt <- .tiny_undirected_dt()
    dt[, distance := seq_len(.N)]
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), dt,
        type = "sNN", directed = FALSE)

    expect_setequal(igraph::edge_attr_names(igraph::as.igraph(s)), "weight")
    expect_setequal(
        igraph::edge_attr_names(igraph::as.igraph(s, minimal = FALSE)),
        c("weight", "distance")
    )
})


# ---- as.data.table ---------------------------------------------------------

test_that("as.data.table(parquetEdgeStore) returns the edge table as from/to", {
    dt <- .tiny_undirected_dt()
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), dt,
        type = "sNN", directed = FALSE)

    out <- data.table::as.data.table(s)
    expect_s3_class(out, "data.table")
    # GiottoClass's edge-table contract is from/to, not the stored from_id/to_id
    expect_false(any(c("from_id", "to_id") %in% names(out)))
    expect_true(all(c("from", "to", "weight") %in% names(out)))
    expect_equal(nrow(out), nrow(dt))
    expect_type(out$from, "character")

    # same edges as went in, as an undirected set
    key <- function(a, b) paste(pmin(a, b), pmax(a, b))
    expect_setequal(key(out$from, out$to), key(dt$from, dt$to))
})

test_that("as.data.table(parquetEdgeStore) honours a pending subset", {
    dt <- .tiny_undirected_dt()
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"), dt,
        type = "sNN", directed = FALSE)

    sub <- s[c("a", "b", "c")]
    out <- data.table::as.data.table(sub)
    expect_true(all(c(out$from, out$to) %in% c("a", "b", "c")))
    expect_lt(nrow(out), nrow(dt))
})


# ---- vertex universe (@node_idx) -----------------------------------------
# `[` pushes an edge filter, which says nothing about a selected vertex whose
# partners were all dropped. Without a recorded selection the graph rebuilt
# from surviving edges is silently missing it, so an ID subset returns fewer
# ids than were asked for.

test_that("an ID subset returns every id asked for, edges or not", {
    st <- storeWrite(parquetEdgeStore(path = tempfile()),
                     .tiny_undirected_dt())
    # "e" connects only to "d", so selecting it without "d" isolates it
    sel <- c("a", "b", "e")
    sub <- st[sel]

    g <- igraph::as.igraph(sub)
    expect_setequal(igraph::V(g)$name, sel)
    expect_equal(igraph::gorder(g), length(sel))
    # only a-b survives; e keeps no edge but keeps its vertex
    expect_equal(igraph::gsize(g), 1)
    expect_equal(sum(igraph::degree(g) == 0), 1)

    expect_setequal(spatIDs(sub), sel)
})

test_that("the recorded selection matches induced_subgraph exactly", {
    dt <- .tiny_undirected_dt()
    st <- storeWrite(parquetEdgeStore(path = tempfile()), dt)
    ref <- igraph::graph_from_data_frame(dt, directed = FALSE)

    for (sel in list(c("a", "b", "e"), c("a", "e"), c("c", "d", "e"))) {
        got <- igraph::as.igraph(st[sel])
        want <- igraph::induced_subgraph(ref, igraph::V(ref)$name %in% sel)
        expect_setequal(igraph::V(got)$name, igraph::V(want)$name)
        expect_equal(igraph::gsize(got), igraph::gsize(want))
    }
})

test_that("selections compose and negate complements", {
    st <- storeWrite(parquetEdgeStore(path = tempfile()),
                     .tiny_undirected_dt())

    # successive subsets intersect
    expect_setequal(spatIDs(st[c("a", "b", "c")][c("b", "c")]), c("b", "c"))

    # negate removes exactly the named set
    expect_setequal(spatIDs(st[c("a", "b"), negate = TRUE]), c("c", "d", "e"))
})

test_that("an unnarrowed store still infers its vertices from edges", {
    # the scale property: a whole-store read must not instantiate a vertex
    # per node just because `@node_ids` lists one
    st <- storeWrite(parquetEdgeStore(path = tempfile()),
                     .tiny_undirected_dt())
    expect_length(st@node_idx, 0L)
    expect_equal(igraph::gorder(igraph::as.igraph(st)), 5)
})


# ---- accessors answer for the view, not the file --------------------------
# @n_edges / @n_cells are written once and never move, so after a subset they
# describe the file rather than what the store is a view of.

test_that("nrow / dim track pending ops rather than the file", {
    st <- storeWrite(parquetEdgeStore(path = tempfile()),
                     .tiny_undirected_dt())
    expect_equal(nrow(st), 7)
    expect_equal(dim(st)[[1L]], 7)

    sub <- st[c("a", "b", "e")]      # only a-b survives
    expect_equal(sub@n_edges, 7)     # the file is unchanged...
    expect_equal(nrow(sub), 1)       # ...the view is not
    expect_equal(dim(sub)[[1L]], nrow(sub))

    # matches what actually materializes
    expect_equal(nrow(sub), igraph::gsize(igraph::as.igraph(sub)))
})

test_that("a from/to slice re-scans, having recorded no vertex selection", {
    st <- storeWrite(parquetEdgeStore(path = tempfile()),
                     .tiny_undirected_dt())
    sl <- st[c("a"), c("b", "c")]
    expect_length(sl@node_idx, 0L)
    expect_equal(nrow(sl), igraph::gsize(igraph::as.igraph(sl)))
})

test_that("show() reports the file honestly and flags the view", {
    st <- storeWrite(parquetEdgeStore(path = tempfile()),
                     .tiny_undirected_dt())
    out <- paste(capture.output(show(st[c("a", "b", "e")])), collapse = "\n")
    # the printed counts are labelled as on-disk, so they are not a claim
    # about the view -- show() must not trigger a scan to be correct
    expect_match(out, "on disk")
    expect_match(out, "ops:\\s+1 pending")
    expect_match(out, "3 nodes selected")
})


# ---- stores saved with a node file ---------------------------------------

test_that("a loaded store saved with a node file reads its IDs from it", {
    s <- storeWrite(storeCreate(type = "parquetEdgeStore"),
                    .tiny_undirected_dt(), type = "sNN", directed = FALSE)
    before <- storeRead(s, output = "tibble")
    # as GiottoDisk 0.0.0.10 saved it: a @nodes handle, IDs in a node file
    nodes <- file.path(s@path, "nodes", paste0("source_id=", s@uid))
    dir.create(nodes, recursive = TRUE)
    n <- length(s@node_ids)
    arrow::write_parquet(data.frame(row_index = seq_len(n),
        node_id = rev(s@node_ids), int_id = rev(seq_len(n)),
        tag = rev(paste0("t", seq_len(n)))),
        file.path(nodes, "part-0.parquet"))
    old <- s
    attr(old, "node_ids") <- NULL
    attr(old, "nodes") <- parquetStore(path = dirname(nodes))
    expect_false(methods::.hasSlot(old, "node_ids"))

    g <- GiottoClass::giotto()
    g@spatial_network <- list(cell = list(net = methods::new(
        "spatialNetworkObj", name = "net", network = old, spat_unit = "cell")))
    up <- .update_edge_node_ids(g)@spatial_network$cell$net@network
    expect_identical(up@node_ids, s@node_ids)  # in int_id order
    expect_false(methods::.hasSlot(up, "nodes"))
    expect_identical(storeRead(up, output = "tibble"), before)
    # its metadata columns are its node attributes now
    expect_identical(up@node_attrs, "tag")
    expect_identical(storeRead(up, output = "nodes")$tag, paste0("t", seq_len(n)))
})
