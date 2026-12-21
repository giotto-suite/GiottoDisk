# Edge stores, single and combined, through the pipes around them: view
# resolution (parquetCoordinator falls through to GiottoClass's network leaf,
# which narrows a backed network with `[`) and the snapshot lifecycle.

.pipe_net <- function(ids, seed) {
    set.seed(seed)
    n <- length(ids)
    dt <- data.table::data.table(from = ids, to = ids[c(2:n, 1L)],
        weight = runif(n))
    storeWrite(storeCreate(type = "parquetEdgeStore"),
        edgeDTInput(dt, weight_col = "weight"), type = "spatial")
}

.pipe_union <- function(ids) {
    half <- seq_len(length(ids) %/% 2L)
    rbind2(.pipe_net(ids[half], 1L), .pipe_net(ids[-half], 2L))
}

.has_network_leaf <- function() {
    methods::existsMethod("resolveRecipe",
        c("spatialNetworkObj", "dataTableCoordinator"))
}

test_that("a view narrows a backed network, single or combined", {
    skip_if_not_installed("GiottoData")
    skip_if_not(.has_network_leaf(), "GiottoClass without the network leaf")
    g <- GiottoData::loadGiottoMini("visium", verbose = FALSE)
    ids <- GiottoClass::spatIDs(g)
    co <- parquetCoordinator()
    v <- methods::new("giottoView", steps = list(subset(
        methods::new("giottoView", steps = list()),
        subset = quote(leiden_clus == 1), quote = FALSE)[[1L]]))
    keep <- GiottoClass::resolveKeep(co, g, v)
    kept <- keep$vector
    for (net in list(.pipe_net(ids, 3L), .pipe_union(ids))) {
        sn <- GiottoClass::createSpatNetObj(network = net, name = "net")
        out <- GiottoClass::resolveRecipe(sn, co, keep = keep, view = v)
        expect_true(inherits(out@network, class(net)[[1L]]))
        expect_setequal(GiottoClass::spatIDs(out), kept)
        tb <- storeRead(out@network, output = "tibble")
        expect_true(all(c(tb$from_id, tb$to_id) %in% kept))
    }
})

test_that("a combined network survives snapshot save, load and prune", {
    skip_if_not_installed("GiottoClass")
    rlang::local_options(giotto.check_valid = FALSE, giotto.verbose = FALSE)
    d <- tempfile("pipe_proj_")
    on.exit(unlink(d, recursive = TRUE), add = TRUE)
    n <- 40L
    locs <- data.table::data.table(cell_ID = paste0("c", seq_len(n)),
        x_index = seq_len(n), y_index = rev(seq_len(n)))
    m <- matrix(1, 2L, n, dimnames = list(c("g1", "g2"), locs$cell_ID))
    g <- GiottoClass::createGiottoObject(expression = m, spatial_locs = locs,
        backend = d)
    u <- .pipe_union(locs$cell_ID)
    want <- storeRead(u, output = "tibble")
    g <- GiottoClass::setSpatialNetwork(g,
        GiottoClass::createSpatNetObj(network = u, name = "net"),
        verbose = FALSE)

    snapshotSave(g@source, g, name = "with_union", verbose = FALSE)
    sourcePrune(g@source)  # the members are tagged, so they stay
    g2 <- snapshotLoad(d, name = "with_union")
    net <- GiottoClass::getSpatialNetwork(g2, name = "net",
        output = "spatialNetworkObj")@network
    expect_true(inherits(net, "unionParquetEdgeStore"))
    expect_true(sourceContains(g2@source, net))
    got <- storeRead(net, output = "tibble")
    expect_identical(sort(paste(got$from_id, got$to_id)),
        sort(paste(want$from_id, want$to_id)))
})
