# Extracted from test-unionParquetEdgeStore.R:140

# prequel ----------------------------------------------------------------------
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

# test -------------------------------------------------------------------------
x <- .ue_pair()
gdir <- tempfile("ue_vault_")
on.exit(unlink(gdir, recursive = TRUE), add = TRUE)
src <- gDirSource(path = gdir)
expect_false(sourceContains(src, x$u))
ad <- sourceAdopt(src, x$u)
expect_true(sourceContains(src, ad))
vault <- normalizePath(file.path(gdir, "artifacts"))
expect_true(all(startsWith(normalizePath(storePaths(ad)), vault)))
expect_identical(.ss_store_uids(ad), c(x$a@uid, x$b@uid))
expect_identical(.ue_key(storeRead(ad, output = "tibble")),
        .ue_key(storeRead(x$u, output = "tibble")))
