# remapCellIDs() on stores: the prefix is recorded and applied on read; the
# files are never rewritten.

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
    r <- remapCellIDs(NULL, s, prefix = "x")

    expect_setequal(spatIDs(r), paste0("x::", c("a", "b", "c", "d")))
    tb <- storeRead(r, output = "tibble")
    expect_true(all(startsWith(c(tb$from_id, tb$to_id), "x::")))
    g <- storeRead(r, output = "igraph")
    expect_setequal(names(igraph::V(g)), paste0("x::", c("a", "b", "c", "d")))
    dt <- data.table::as.data.table(r)
    expect_true(all(startsWith(c(dt$from, dt$to), "x::")))

    # the store as written is untouched
    expect_setequal(spatIDs(s), c("a", "b", "c", "d"))
    expect_setequal(spatIDs(remapCellIDs(NULL, s, prefix = "y")),
        paste0("y::", c("a", "b", "c", "d")))
})

test_that("an edge store matches incoming IDs in its prefixed form", {
    r <- remapCellIDs(NULL, .remap_edge_store(), prefix = "x")
    sub <- r[c("x::a", "x::b", "x::c")]
    expect_setequal(spatIDs(sub), c("x::a", "x::b", "x::c"))
    # the stored, unprefixed IDs are not the store's IDs any more
    expect_length(spatIDs(r[c("a", "b")]), 0L)
})

test_that("an edge store is namespaced once", {
    r <- remapCellIDs(NULL, .remap_edge_store(), prefix = "x")
    expect_error(remapCellIDs(NULL, r, prefix = "y"), "already namespaced")
})

test_that("a network subobject namespaces its backed network", {
    s <- .remap_edge_store()
    sn <- GiottoClass::createSpatNetObj(network = s, name = "net")
    out <- remapCellIDs(sn, prefix = "x")
    expect_setequal(spatIDs(out), paste0("x::", c("a", "b", "c", "d")))
})

.remap_pe <- function(cells) {
    m <- Matrix::sparseMatrix(i = c(1, 2, 1), j = c(1, 2, 3), x = c(1, 2, 3),
        dims = c(2, length(cells)), dimnames = list(c("g1", "g2"), cells))
    storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m)
}

test_that("an expression store prefixes its cell names and matches on them", {
    pe <- .remap_pe(c("c1", "c2", "c3"))
    r <- remapCellIDs(NULL, pe, prefix = "x")
    expect_identical(colnames(r), c("x::c1", "x::c2", "x::c3"))
    expect_identical(rownames(r), c("g1", "g2"))
    expect_identical(colnames(storeRead(r, output = "dgcmatrix")),
        c("x::c1", "x::c2", "x::c3"))
    expect_identical(colnames(r[, c("x::c3", "x::c1")]), c("x::c3", "x::c1"))
    expect_identical(colnames(pe), c("c1", "c2", "c3"))

    e <- remapCellIDs(GiottoClass::createExprObj(pe, name = "raw"),
        prefix = "x")
    expect_identical(colnames(e[]), c("x::c1", "x::c2", "x::c3"))
})

test_that("a union expression store prefixes itself and its substores", {
    a <- .remap_pe(c("c1", "c2", "c3"))
    b <- .remap_pe(c("d1", "d2", "d3"))
    u <- remapCellIDs(NULL, unionParquetExprStore(list(a, b)), prefix = "x")
    want <- paste0("x::", c("c1", "c2", "c3", "d1", "d2", "d3"))
    expect_identical(colnames(u), want)
    expect_identical(unlist(lapply(u@stores, colnames)), want)
    expect_identical(colnames(storeRead(u, output = "dgcmatrix")), want)
})
