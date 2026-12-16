# unionParquetEdgeStore: several edge stores read as one network, checked
# against the disjoint union of the members' graphs.

.ue_store <- function(from, to, weight = NULL, nodes = NULL, ...) {
    dt <- data.table::data.table(from = from, to = to)
    if (!is.null(weight)) dt$weight <- weight
    storeWrite(storeCreate(type = "parquetEdgeStore"),
        edgeDTInput(dt, weight_col = if (!is.null(weight)) "weight",
            nodes = nodes),
        type = "spatial", ...)
}

.ue_pair <- function() {
    a <- .ue_store(c("a1", "a1", "a2"), c("a2", "a3", "a3"),
        weight = c(0.1, 0.2, 0.3))
    b <- .ue_store(c("b1", "b2"), c("b2", "b3"), weight = c(0.4, 0.5),
        nodes = c("b1", "b2", "b3", "b4"))  # b4 isolated
    list(a = a, b = b, u = rbind2(a, b))
}

.ue_key <- function(dt) sort(paste(dt$from_id, dt$to_id, dt$weight))

test_that("rbind2 gives a union whose edges are its members' edges", {
    x <- .ue_pair()
    u <- x$u
    expect_s4_class(u, "unionParquetEdgeStore")
    expect_identical(u@node_ids, c(x$a@node_ids, x$b@node_ids))
    expect_equal(nrow(u), 5)
    want <- rbind(storeRead(x$a, output = "tibble"),
        storeRead(x$b, output = "tibble"))
    expect_identical(.ue_key(storeRead(u, output = "tibble")), .ue_key(want))
    expect_setequal(spatIDs(u), c(x$a@node_ids, x$b@node_ids))
    # nothing written: the members' files are the union's
    expect_identical(storeUID(u), c(x$a@uid, x$b@uid))
    expect_true(storeExists(u))
})

test_that("its graph is the disjoint union of the members' graphs", {
    x <- .ue_pair()
    g <- storeRead(x$u, output = "igraph")
    ga <- storeRead(x$a, output = "igraph")
    gb <- storeRead(x$b, output = "igraph")
    expect_equal(igraph::ecount(g), igraph::ecount(ga) + igraph::ecount(gb))
    expect_setequal(igraph::V(g)$name, c(igraph::V(ga)$name, igraph::V(gb)$name))
    expect_identical(igraph::E(g)$weight[order(igraph::E(g)$weight)],
        c(0.1, 0.2, 0.3, 0.4, 0.5))
    expect_equal(igraph::gorder(igraph::as.igraph(x$u)), 6)
    # a stream for readers outside R carries the union's int space
    rt <- as.data.frame(nanoarrow::as_nanoarrow_array_stream(
        storeRead(x$u, output = "arrowstream")))
    expect_equal(sort(unique(c(rt$from_id, rt$to_id))), c(1:3, 4:6))
})

test_that("the arrow handle keys each member by its uid", {
    x <- .ue_pair()
    q <- dplyr::collect(storeRead(x$u, output = "arrow"))
    expect_setequal(unique(q$source_id), c(x$a@uid, x$b@uid))
    expect_false("source_id" %in% names(storeRead(x$u, output = "tibble")))
})

test_that("a union narrows like an edge store, across its members", {
    x <- .ue_pair()
    sub <- x$u[c("a1", "a2", "b2", "b4")]
    expect_setequal(spatIDs(sub), c("a1", "a2", "b2", "b4"))
    tb <- storeRead(sub, output = "tibble")
    expect_identical(paste(tb$from_id, tb$to_id), "a1 a2")
    expect_identical(storeRead(sub, output = "nodes")$node_id,
        c("a1", "a2", "b2", "b4"))
    expect_setequal(spatIDs(x$u[c("a1", "b1"), negate = TRUE]),
        c("a2", "a3", "b2", "b3", "b4"))
})

test_that("a member's own view carries into the union", {
    x <- .ue_pair()
    u <- rbind2(x$a[c("a1", "a2")], x$b)
    expect_setequal(spatIDs(u), c("a1", "a2", "b1", "b2", "b3", "b4"))
    tb <- storeRead(u, output = "tibble")
    expect_false(any(c(tb$from_id, tb$to_id) == "a3"))
    expect_equal(nrow(u), 3)
})

test_that("members are checked before they are combined", {
    x <- .ue_pair()
    expect_error(rbind2(x$a, x$a), "repeat")
    k <- .ue_store("k1", "k2", directed = TRUE)
    expect_error(rbind2(x$a, k), "directed")
    # a union with no ops of its own contributes its members
    c3 <- .ue_store("c1", "c2")
    expect_length(rbind2(x$u, c3)@stores, 3L)
})

test_that("edge columns and node attributes missing from a member are NA", {
    a <- .ue_store(c("a1", "a2"), c("a2", "a3"), weight = c(1, 2),
        nodes = data.frame(node_id = c("a1", "a2", "a3"), kd = c(1, 2, 3)))
    b <- .ue_store("b1", "b2",
        nodes = data.frame(node_id = c("b1", "b2"), core = c(TRUE, FALSE)))
    u <- rbind2(a, b)
    tb <- storeRead(u, output = "tibble")
    expect_identical(tb$weight[tb$from_id == "b1"], NA_real_)
    expect_setequal(u@node_attrs, c("kd", "core"))
    n <- storeRead(u, output = "nodes")
    expect_identical(n$kd, c(1, 2, 3, NA, NA))
    expect_identical(n$core, c(NA, NA, NA, TRUE, FALSE))
    g <- storeRead(u, output = "igraph", minimal = FALSE)
    expect_identical(igraph::V(g)$kd[match(c("a1", "b1"), igraph::V(g)$name)],
        c(1, NA))
})

test_that("remapCellIDs namespaces every member", {
    x <- .ue_pair()
    r <- remapCellIDs(NULL, x$u, prefix = "s")
    expect_identical(r@node_ids, paste0("s::", x$u@node_ids))
    expect_identical(r@stores[[2L]]@node_ids, paste0("s::", x$b@node_ids))
    expect_setequal(spatIDs(r[c("s::a1", "s::a2")]), c("s::a1", "s::a2"))
})

test_that("the edge building blocks read a union as one network", {
    x <- .ue_pair()
    g <- storeRead(x$u, output = "igraph")
    d <- .edge_degree(storeRead(x$u, output = "arrow"))
    expect_equal(d$deg, unname(igraph::degree(g)[x$u@node_ids[d$int_id]]))
    lk <- .edge_vertex_lookup(x$u, c(b3 = "z", a1 = "y"))
    expect_identical(x$u@node_ids[lk$int_id], c("a1", "b3"))
    loops <- dplyr::collect(.edge_self_loops(x$u, 1))
    expect_equal(nrow(loops), 7L)
})

test_that("a union is adopted, tagged and fingerprinted by its members", {
    x <- .ue_pair()
    gdir <- tempfile("ue_vault_")
    on.exit(unlink(gdir, recursive = TRUE), add = TRUE)
    src <- gDirSource(path = gdir)
    before <- .ue_key(storeRead(x$u, output = "tibble"))
    fp <- GiottoClass::fingerprint_data(x$u)
    expect_false(identical(fp, GiottoClass::fingerprint_data(x$a)))
    expect_false(sourceContains(src, x$u))
    ad <- sourceAdopt(src, x$u)  # moves the members' files
    expect_true(sourceContains(src, ad))
    vault <- normalizePath(file.path(gdir, "artifacts"))
    expect_true(all(startsWith(normalizePath(storePaths(ad)), vault)))
    expect_identical(.ss_store_uids(ad), c(x$a@uid, x$b@uid))
    expect_identical(.ue_key(storeRead(ad, output = "tibble")), before)
    # where its files sit is not part of what it is
    expect_identical(GiottoClass::fingerprint_data(ad), fp)
})
