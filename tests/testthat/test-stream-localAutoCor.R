# analyzeData(parquetExprBase, localAutoCorParam): local Moran's I, Getis-Ord
# Gi and Gi* streamed over the smoothing walk must equal Giotto's in-memory
# method.

.lm_objects <- function(G = 12L, N = 150L, seed = 11L, envir = parent.frame()) {
    withr::local_options(giotto.check_valid = FALSE, giotto.verbose = FALSE,
        giotto.no_python_warn = TRUE, giotto.cite = FALSE,
        .local_envir = envir)
    set.seed(seed)
    x <- runif(N, 0, 10); y <- runif(N, 0, 10)
    lam <- cbind(matrix(1.5, N, G - 3), x, 5 * (x < 4), 5 * (y < 3))
    m <- t(matrix(rpois(N * G, lam), N))
    m[1, ] <- 0          # a feature without variation
    dimnames(m) <- list(paste0("g", seq_len(G)), paste0("c", seq_len(N)))
    locs <- data.table::data.table(cell_ID = colnames(m),
        x_index = x, y_index = y)
    dir <- file.path(withr::local_tempdir(.local_envir = envir), "proj")
    g <- GiottoClass::createGiottoObject(expression = m, spatial_locs = locs,
        backend = dir)
    g <- Giotto::normalizeGiotto(g, scale_feats = FALSE, scale_cells = FALSE,
        verbose = FALSE)
    suppressMessages(GiottoClass::createSpatialNetwork(g, method = "kNN",
        k = 6L, verbose = FALSE))
}

test_that("streamed local statistics equal the in-memory method", {
    skip_if_not_installed("Giotto")
    skip_if_not(methods::isClass("localGetisOrdParam"),
        "Giotto without the local autocorrelation family")
    g <- .lm_objects()
    st <- GiottoClass::getExpression(g, values = "normalized",
        output = "exprObj")[]
    net <- GiottoClass::getSpatialNetwork(g, output = "spatialNetworkObj",
        verbose = FALSE)
    feats <- st@feat_ids[c(1, 2, 10:12)]
    x <- as.matrix(methods::as(st[feats, ], "dgCMatrix"))
    edges <- as.data.frame(GiottoClass::getSpatialNetwork(g,
        name = GiottoClass::objName(net), output = "networkDT"))
    rd <- function(s) {
        m <- as.matrix(storeRead(s, output = "dgcmatrix", max_rows = Inf,
            max_cols = Inf))
        m[feats, colnames(x)]
    }
    params <- list(
        Giotto::localAutoCorParam("moran"),
        Giotto::localAutoCorParam("moran", weighted = TRUE, variance = "total"),
        Giotto::localAutoCorParam("gi"),
        Giotto::localAutoCorParam("gi", weighted = TRUE),
        Giotto::localAutoCorParam("gi*"))
    for (p in params) {
        ref <- GiottoClass::analyzeData(x, p, network = edges)
        # one window, then windows small enough to need the network-order
        # rewrite of the (randomly ordered) cells
        for (cs in list(NULL, 40L)) {
            got <- withr::with_options(list(giottodisk.chunk_size = cs),
                GiottoClass::analyzeData(st[feats, ], p, network = net[]))
            expect_s4_class(got$statistic, "parquetExprStore")
            expect_identical(got$statistic@cell_ids, st@cell_ids)
            expect_equal(rd(got$statistic), ref$statistic, tolerance = 1e-12)
            expect_equal(rd(got$z), ref$z, tolerance = 1e-12)
        }
    }
    # the constant feature has no null: NA in every cell, as in memory
    expect_true(all(is.na(rd(got$statistic)[feats[1], ])))
})
