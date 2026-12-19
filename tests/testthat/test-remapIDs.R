# remapIDs() on stores: IDs held in memory are rewritten, IDs in files
# are prefixed on read; the files are never rewritten.

.remap_edge_store <- function() {
    dt <- data.table::data.table(
        from   = c("a", "a", "b", "c"),
        to     = c("b", "c", "c", "d"),
        weight = c(0.9, 0.7, 0.6, 0.8)
    )
    s <- storeCreate(type = "parquetEdgeStore")
    storeWrite(s, dt, type = "sNN", directed = FALSE)
}

test_that("an edge store reads its node IDs with the prefix", {
    s <- .remap_edge_store()
    r <- remapIDs(NULL, s, namespace = "x")

    expect_setequal(spatIDs(r), paste0("x::", c("a", "b", "c", "d")))
    tb <- storeRead(r, output = "tibble")
    expect_true(all(startsWith(c(tb$from_id, tb$to_id), "x::")))
    g <- storeRead(r, output = "igraph")
    expect_setequal(names(igraph::V(g)), paste0("x::", c("a", "b", "c", "d")))
    dt <- data.table::as.data.table(r)
    expect_true(all(startsWith(c(dt$from, dt$to), "x::")))

    # the store as written is untouched
    expect_setequal(spatIDs(s), c("a", "b", "c", "d"))
    expect_setequal(spatIDs(remapIDs(NULL, s, namespace = "y")),
        paste0("y::", c("a", "b", "c", "d")))
})

test_that("an edge store matches incoming IDs in its prefixed form", {
    r <- remapIDs(NULL, .remap_edge_store(), namespace = "x")
    sub <- r[c("x::a", "x::b", "x::c")]
    expect_setequal(spatIDs(sub), c("x::a", "x::b", "x::c"))
    # the stored, unprefixed IDs are not the store's IDs any more
    expect_length(spatIDs(r[c("a", "b")]), 0L)
})

test_that("an edge store's IDs are rewritten in memory, not on disk", {
    s <- .remap_edge_store()
    r <- remapIDs(NULL, s, namespace = "x")
    expect_identical(r@node_ids, paste0("x::", s@node_ids))
    expect_identical(r@path, s@path)  # same files
    expect_null(r@params$id_prefix)
})

test_that("a loaded store namespaced before 0.0.0.12 folds its prefix in", {
    s <- .remap_edge_store()
    old <- s
    old@params$id_prefix <- "x"  # as the read-time prefix recorded it
    g <- GiottoClass::giotto()
    g@spatial_network <- list(cell = list(net = methods::new(
        "spatialNetworkObj", name = "net", network = old, spat_unit = "cell")))
    up <- .update_edge_node_ids(g)@spatial_network$cell$net@network
    expect_identical(up@node_ids, paste0("x::", s@node_ids))
    expect_null(up@params$id_prefix)
})

test_that("a network subobject namespaces its backed network", {
    s <- .remap_edge_store()
    sn <- GiottoClass::createSpatNetObj(network = s, name = "net")
    out <- remapIDs(sn, namespace = "x")
    expect_setequal(spatIDs(out), paste0("x::", c("a", "b", "c", "d")))
})

.remap_pe <- function(cells) {
    m <- Matrix::sparseMatrix(i = c(1, 2, 1), j = c(1, 2, 3), x = c(1, 2, 3),
        dims = c(2, length(cells)), dimnames = list(c("g1", "g2"), cells))
    storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m)
}

test_that("an expression store prefixes its cell names and matches on them", {
    pe <- .remap_pe(c("c1", "c2", "c3"))
    r <- remapIDs(NULL, pe, namespace = "x")
    expect_identical(colnames(r), c("x::c1", "x::c2", "x::c3"))
    expect_identical(rownames(r), c("g1", "g2"))
    expect_identical(colnames(storeRead(r, output = "dgcmatrix")),
        c("x::c1", "x::c2", "x::c3"))
    expect_identical(colnames(r[, c("x::c3", "x::c1")]), c("x::c3", "x::c1"))
    expect_identical(colnames(pe), c("c1", "c2", "c3"))

    e <- remapIDs(GiottoClass::createExprObj(pe, name = "raw"),
        namespace = "x")
    expect_identical(colnames(e[]), c("x::c1", "x::c2", "x::c3"))
})

test_that("a union expression store prefixes itself and its substores", {
    a <- .remap_pe(c("c1", "c2", "c3"))
    b <- .remap_pe(c("d1", "d2", "d3"))
    u <- remapIDs(NULL, unionParquetExprStore(list(a, b)), namespace = "x")
    want <- paste0("x::", c("c1", "c2", "c3", "d1", "d2", "d3"))
    expect_identical(colnames(u), want)
    expect_identical(unlist(lapply(u@stores, colnames)), want)
    expect_identical(colnames(storeRead(u, output = "dgcmatrix")), want)
})

test_that("a remapped union reads by its new ids", {
    # substores whose genes sit at different on-disk col_ids
    x <- .mixed_panel_union()
    m <- as.matrix(x$m)
    ren <- stats::setNames(paste0("F", 1:5), paste0("g", 1:5))
    u <- remapIDs(NULL, x$u, rename = ren, ids = "feat")
    u <- remapIDs(NULL, u, namespace = "s")
    dimnames(m) <- list(unname(ren[rownames(m)]), paste0("s::", colnames(m)))
    for (s in u@stores) {
        expect_identical(s@feat_ids, rownames(m))
    }
    expect_identical(unlist(lapply(u@stores, colnames)), colnames(m))
    expect_equal(rowSums(u), rowSums(m))
    expect_equal(as.matrix(as(u[c("F4", "F1"), c("s::b3", "s::a2")],
        "dgCMatrix")), m[c("F4", "F1"), c("s::a2", "s::b3")])
})

# polygon stores: the prefix is an op in the chain -------------------------

.remap_backed_poly <- function(n = 6L) {
    sv <- terra::vect(data.frame(x = seq_len(n), y = seq_len(n),
        poly_ID = paste0("c", seq_len(n))), geom = c("x", "y"), crs = "")
    new("giottoPolygon", spatVector = parquetGeomStore() |> storeWrite(sv),
        name = "cell")
}

test_that("a polygon store reads its poly_IDs with the prefix", {
    gp <- .remap_backed_poly()
    out <- remapIDs(gp, namespace = "a")
    want <- paste0("a::c", 1:6)
    expect_setequal(spatIDs(out), want)
    expect_setequal(terra::values(as.terra(out@spatVector))$poly_ID, want)
    # the store as written is untouched
    expect_setequal(spatIDs(gp), paste0("c", 1:6))
    expect_error(remapIDs(out, out@spatVector, namespace = "b"),
        "already namespaced")
})

test_that("ops before the prefix match local IDs, ops after it prefixed ones", {
    gp <- .remap_backed_poly()
    # narrowed first, as a multi getter does, then namespaced
    gp@spatVector <- subset(gp@spatVector, poly_ID %in% c("c1", "c2", "c3"))
    out <- remapIDs(gp, namespace = "a")
    expect_setequal(spatIDs(out), paste0("a::c", 1:3))
    # a filter on the namespaced output speaks the prefixed IDs
    sv <- subset(out@spatVector, poly_ID == "a::c2")
    expect_identical(spatIDs(sv), "a::c2")
})

test_that("the duckdb compile applies the prefix in order with later ops", {
    skip_if_not_installed("duckdb")
    gp <- .remap_backed_poly()
    # narrowed on local IDs, namespaced, then filtered on prefixed ones
    gp@spatVector <- subset(gp@spatVector, poly_ID %in% c("c1", "c2", "c3"))
    gp <- remapIDs(gp, namespace = "a")
    got <- dplyr::collect(storeRead(gp@spatVector, output = "duckdb"))
    expect_setequal(got$poly_ID, paste0("a::c", 1:3))

    later <- subset(gp@spatVector, poly_ID %in% c("a::c2", "a::c5", "c3"))
    expect_identical(
        dplyr::collect(storeRead(later, output = "duckdb"))$poly_ID, "a::c2")
    expect_identical(
        dplyr::collect(storeRead(later, output = "query"))$poly_ID, "a::c2")
})

test_that("a backed overlap prefixes its poly IDs and its store", {
    sq <- expand.grid(cx = c(10, 20) + 0.3, cy = 10.3)
    wkt <- sprintf(
        "POLYGON ((%1$s %2$s, %3$s %2$s, %3$s %4$s, %1$s %4$s, %1$s %2$s))",
        sq$cx - 4, sq$cy - 4, sq$cx + 4, sq$cy + 4)
    polys <- terra::vect(wkt, crs = "")
    polys$poly_ID <- c("p1", "p2")
    g <- expand.grid(x = seq(0.5, 29.5, by = 1), y = seq(0.5, 19.5, by = 1))
    g$feat_ID <- "a"
    pts <- parquetGeomStore() |>
        storeWrite(terra::vect(g, geom = c("x", "y"), crs = ""))
    ov <- calculateOverlap(parquetGeomStore() |> storeWrite(polys), pts)
    expect_s4_class(ov, "overlapPointDisk")

    out <- remapIDs(new("giottoPolygon", name = "cell"), ov, namespace = "a")
    expect_setequal(out@spat_ids, c("a::p1", "a::p2"))
    got <- dplyr::collect(storeRead(out@data, output = "query"))
    expect_true(all(startsWith(got[[ov@poly_id_col]], "a::")))
    expect_setequal(ov@spat_ids, c("p1", "p2"))
    # aggregating it would join prefixed IDs to the local ones on disk
    expect_error(overlapToMatrix(out), "read through a giottoMulti")
})

test_that("a multi reads disk-backed polygons narrowed and namespaced", {
    # initialized, so each child registers its cells and the multi has a
    # spat_unit to narrow
    mk <- function() {
        suppressWarnings(GiottoClass::setPolygonInfo(GiottoClass::giotto(),
            .remap_backed_poly(), name = "cell", centroids_to_spatlocs = TRUE,
            verbose = FALSE))
    }
    mg <- suppressWarnings(GiottoClass::createGiottoMulti(list(a = mk(),
        b = mk())))
    # named outright: the children hold no feat_type, and subset() otherwise
    # asks the mapping for a default one
    mg <- suppressMessages(GiottoClass::subset(mg,
        cells = c("a::c1", "a::c2", "b::c3"), spat_unit = "cell",
        feat_type = "rna"))
    gps <- GiottoClass::getPolygonInfo(mg, return_giottoPolygon = TRUE,
        per_sample = TRUE)
    expect_setequal(spatIDs(gps$a, use_cache = FALSE), c("a::c1", "a::c2"))
    expect_setequal(spatIDs(gps$b, use_cache = FALSE), "b::c3")
    # the default output is the store itself
    sv <- GiottoClass::getPolygonInfo(mg, per_sample = TRUE)
    expect_s4_class(sv$a, "parquetGeomBase")
    expect_setequal(spatIDs(sv$a), c("a::c1", "a::c2"))
})

# renames ------------------------------------------------------------------ #

test_that("stores holding IDs in memory rename them", {
    s <- remapIDs(NULL, .remap_edge_store(), rename = c(b = "B"))
    expect_setequal(spatIDs(s), c("a", "B", "c", "d"))

    pe <- .remap_pe(c("c1", "c2", "c3"))
    r <- remapIDs(NULL, pe, rename = c(c2 = "cell_2"))
    expect_identical(colnames(r), c("c1", "cell_2", "c3"))
    f <- remapIDs(NULL, pe, rename = stats::setNames("G1", rownames(pe)[1L]),
        ids = "feat")
    expect_identical(rownames(f)[1L], "G1")
})

test_that("a polygon store renames its poly_IDs as it is read", {
    gp <- .remap_backed_poly()
    gp@spatVector <- subset(gp@spatVector, poly_ID %in% c("c1", "c2", "c3"))
    out <- remapIDs(gp, rename = c(c1 = "x", c5 = "y"))
    expect_setequal(spatIDs(out, use_cache = FALSE), c("x", "c2", "c3"))
    expect_setequal(spatIDs(gp, use_cache = FALSE), c("c1", "c2", "c3"))
    # a filter after the rename speaks the new IDs
    sv <- subset(out@spatVector, poly_ID %in% c("x", "c1"))
    expect_identical(dplyr::collect(storeRead(sv, output = "query"))$poly_ID,
        "x")
    skip_if_not_installed("duckdb")
    expect_setequal(
        dplyr::collect(storeRead(out@spatVector, output = "duckdb"))$poly_ID,
        c("x", "c2", "c3"))
    expect_identical(
        dplyr::collect(storeRead(sv, output = "duckdb"))$poly_ID, "x")
})

test_that("renames compose into one map; a later namespace applies to it", {
    gp <- .remap_backed_poly()
    out <- remapIDs(gp, rename = c(c1 = "x"))
    out <- remapIDs(out, rename = c(x = "y", c2 = "z"))
    renames <- Filter(function(op) op$type == "id_rename",
        out@spatVector@ops)
    expect_length(renames, 1L)
    expect_identical(renames[[1L]]$map, c(c1 = "y", c2 = "z"))
    out <- remapIDs(out, namespace = "a")
    expect_setequal(spatIDs(out, use_cache = FALSE),
        c("a::y", "a::z", paste0("a::c", 3:6)))
})

test_that("a table store renames its ID column", {
    dt <- data.table::data.table(cell_ID = paste0("c", 1:4), v = 1:4)
    st <- storeWrite(parquetStore(), dt)
    out <- remapIDs(NULL, st, rename = c(c2 = "B"))
    got <- dplyr::collect(storeRead(out, output = "query"))
    expect_identical(got$cell_ID[order(got$v)], c("c1", "B", "c3", "c4"))
    expect_identical(remapIDs(NULL, st, rename = c(c2 = "B"), ids = "feat"),
        st)
    skip_if_not_installed("duckdb")
    got <- dplyr::collect(storeRead(out, output = "duckdb"))
    expect_identical(got$cell_ID[order(got$v)], c("c1", "B", "c3", "c4"))
})

test_that("a backed overlap renames poly and feature IDs; counts follow", {
    sq <- expand.grid(cx = c(10, 20) + 0.3, cy = 10.3)
    wkt <- sprintf(
        "POLYGON ((%1$s %2$s, %3$s %2$s, %3$s %4$s, %1$s %4$s, %1$s %2$s))",
        sq$cx - 4, sq$cy - 4, sq$cx + 4, sq$cy + 4)
    polys <- terra::vect(wkt, crs = "")
    polys$poly_ID <- c("p1", "p2")
    g <- expand.grid(x = seq(0.5, 29.5, by = 1), y = seq(0.5, 19.5, by = 1))
    g$feat_ID <- rep(c("a", "b"), length.out = nrow(g))
    pts <- parquetGeomStore() |>
        storeWrite(terra::vect(g, geom = c("x", "y"), crs = ""))
    ov <- calculateOverlap(parquetGeomStore() |> storeWrite(polys), pts)
    gp <- new("giottoPolygon", name = "cell")
    out <- remapIDs(gp, ov, rename = c(p1 = "q1"))
    out <- remapIDs(gp, out, rename = c(a = "A"), ids = "feat")
    expect_setequal(out@spat_ids, c("q1", "p2"))
    expect_setequal(out@feat_ids, c("A", "b"))
    got <- dplyr::collect(storeRead(out@data, output = "query"))
    expect_setequal(got$poly_ID, c("q1", "p2"))
    expect_setequal(got$feat_ID, c("A", "b"))

    want <- as.matrix(storeRead(overlapToMatrix(ov, engine = "arrow"),
        output = "dgcmatrix"))
    dimnames(want) <- lapply(dimnames(want), function(d) {
        d[d == "p1"] <- "q1"
        d[d == "a"] <- "A"
        d
    })
    for (eng in c("arrow", if (requireNamespace("duckdb", quietly = TRUE))
        "duckdb")) {
        m <- as.matrix(storeRead(overlapToMatrix(out, engine = eng),
            output = "dgcmatrix"))
        expect_equal(m[rownames(want), colnames(want)], want, info = eng)
    }
})

test_that("a points store renames its features as it is read", {
    g <- data.frame(x = 1:4, y = 1:4, feat_ID = c("a", "b", "a", "c"))
    pts <- new("giottoPoints", feat_type = "rna",
        spatVector = parquetGeomStore() |>
            storeWrite(terra::vect(g, geom = c("x", "y"), crs = "")))
    out <- remapIDs(pts, rename = c(a = "A"), ids = "feat")
    got <- dplyr::collect(storeRead(out@spatVector, output = "query"))
    expect_identical(sort(got$feat_ID), c("A", "A", "b", "c"))
    expect_identical(remapIDs(pts, rename = c(a = "A")), pts)
})

# a giottoMulti over disk-backed networks ---------------------------------- #

# Two samples whose cells are the edge store's nodes, each holding the store
# as its own network.
.remap_net_multi <- function() {
    mk <- function() {
        m <- matrix(1, nrow = 2, ncol = 4,
            dimnames = list(c("f1", "f2"), c("a", "b", "c", "d")))
        g <- GiottoClass::createGiottoObject(expression = m, verbose = FALSE)
        GiottoClass::setSpatialNetwork(g, GiottoClass::createSpatNetObj(
            network = .remap_edge_store(), name = "net", spat_unit = "cell"),
            verbose = FALSE)
    }
    suppressWarnings(GiottoClass::createGiottoMulti(list(s1 = mk(),
        s2 = mk())))
}

test_that("a sample rename renames a joint disk-backed network", {
    mg <- .remap_net_multi()
    joint <- GiottoClass::getSpatialNetwork(mg, name = "net",
        output = "spatialNetworkObj")
    mg@spatial_network$cell$joint <- joint
    names(mg) <- c("ctrl", "treat")
    ids <- spatIDs(mg@spatial_network$cell$joint)
    expect_setequal(ids, c(paste0("ctrl::", c("a", "b", "c", "d")),
        paste0("treat::", c("a", "b", "c", "d"))))
})

test_that("a sample's disk-backed network writes back in its own IDs", {
    mg <- .remap_net_multi()
    sn <- GiottoClass::getSpatialNetwork(mg, name = "net", samples = "s1",
        output = "spatialNetworkObj")
    expect_true(all(startsWith(spatIDs(sn), "s1::")))
    # narrowed, so the store lists only some of the nodes it holds
    sn@network <- sn@network[c("s1::a", "s1::b")]
    mg <- GiottoClass::setSpatialNetwork(mg, sn, name = "back",
        sample = "s1", verbose = FALSE)
    stored <- mg@objects$s1@spatial_network$cell$back@network
    expect_false(any(grepl("::", stored@node_ids, fixed = TRUE)))
    reread <- GiottoClass::getSpatialNetwork(mg, name = "back",
        samples = "s1", output = "spatialNetworkObj")
    expect_setequal(spatIDs(reread), c("s1::a", "s1::b"))
})

test_that("a disk-backed network spanning samples is refused as one's", {
    mg <- .remap_net_multi()
    both <- GiottoClass::getSpatialNetwork(mg, name = "net",
        output = "spatialNetworkObj")
    expect_error(GiottoClass::setSpatialNetwork(mg, both, name = "back",
        sample = "s1"), "another sample's prefix \\('s2::'\\)")
})
