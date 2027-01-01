# AnnData .h5ad inputs (R/h5ad.R), against the synthetic file of
# helper-h5ad-fixture.R. Every read is compared with the source R objects,
# never with a second read through the same path.

skip_if_not_installed("hdf5r")

proj <- withr::local_tempdir()
gsrc <- suppressMessages(gDirSource(proj))


# expression ####

test_that("CSR X streams into a cell-major store equal to the source", {
    fx <- make_h5ad(format = "csr")
    inp <- h5adInput(fx$path, batch_records = 40)
    expect_identical(inp@cell_ids, fx$cells)
    expect_identical(inp@feat_ids, .disambiguate_feat_ids(fx$genes))
    pe <- sourceWrite(gsrc, inp, store_type = "parquetExpr")
    expect_equal(dim(pe), c(ncol(fx$M), nrow(fx$M)))
    expect_equal(.store_triplets(pe), .source_triplets(fx$M))
    expect_true(.parts_cell_major(pe))
})

test_that("an X without stored values streams into a readable empty store", {
    fx <- make_h5ad(format = "csr")
    h5 <- hdf5r::H5File$new(fx$path, mode = "r+")
    h5$link_delete("X")
    .w_sparse(h5, "X", Matrix::drop0(fx$M * 0))
    h5$close_all()
    pe <- sourceWrite(gsrc, h5adInput(fx$path), store_type = "parquetExpr")
    expect_equal(dim(pe), c(ncol(fx$M), nrow(fx$M)))
    expect_identical(nrow(storeRead(pe, output = "tibble")), 0L)
})

test_that("CSC X is reordered to the same cell-major store", {
    fx <- make_h5ad(format = "csc", seed = 2L)
    pe <- sourceWrite(gsrc, h5adInput(fx$path, batch_records = 40),
                      store_type = "parquetExpr")
    expect_equal(.store_triplets(pe), .source_triplets(fx$M))
    expect_true(.parts_cell_major(pe))
})

test_that("the session option pins the batch size; the argument wins", {
    fx <- make_h5ad(seed = 3L)
    withr::local_options(giottodisk.h5_batch_rows = 40)
    pe <- sourceWrite(gsrc, h5adInput(fx$path), store_type = "parquetExpr")
    expect_true(.parts_cell_major(pe))                      # several parts
    expect_equal(.store_triplets(pe), .source_triplets(fx$M))
    expect_identical(.h5ad_max_rows(NULL), 40)
    expect_identical(.h5ad_max_rows(1e3), 1e3)
})

test_that("layers and raw resolve; a dense layer streams its non-zeros", {
    fx <- make_h5ad()
    pe <- sourceWrite(gsrc, h5adInput(fx$path, layer = "counts"),
                      store_type = "parquetExpr")
    expect_equal(.store_triplets(pe), .source_triplets(fx$M * 2))
    raw <- h5adInput(fx$path, layer = "raw")
    expect_identical(raw@feat_ids, fx$genes[1:10])
    expect_identical(raw@n_genes, 10L)
    dn <- sourceWrite(gsrc, h5adInput(fx$path, layer = "dense", batch_records = 100),
                      store_type = "parquetExpr")
    expect_true(.parts_cell_major(dn))                      # several blocks
    expect_equal(.store_triplets(dn), .source_triplets(fx$M))
    expect_error(h5adInput(fx$path, layer = "nope"), "Available: X, raw, counts, dense")
})


test_that("a dense X streams, and the sparse layers are named", {
    fx <- make_h5ad(seed = 6L)
    h5 <- hdf5r::H5File$new(fx$path, mode = "r+")
    h5$link_delete("X")
    .w_array(h5, "X", as.matrix(fx$M))
    h5$close_all()
    expect_message(inp <- h5adInput(fx$path, batch_records = 100), "'counts'")
    pe <- sourceWrite(gsrc, inp, store_type = "parquetExpr")
    expect_equal(.store_triplets(pe), .source_triplets(fx$M))
})


# networks ####

test_that("the kNN streams without self-loops, weighted 1 / (1 + distance), connectivities kept", {
    fx <- make_h5ad()
    inp <- h5adEdgeInput(fx$path, connectivities_key = "connectivities",
        distances_key = "distances", batch_records = 20)
    st <- sourceWrite(gsrc, inp, store_type = "parquetEdge")
    expect_true(st@directed)
    expect_identical(st@n_edges, as.numeric(length(fx$nb)))
    expect_gt(length(list.files(file.path(st@path, "edges",
        paste0("source_id=", st@uid)), pattern = "\\.parquet$")), 1L)

    got <- data.table::as.data.table(storeRead(st, output = "tibble"))
    data.table::setnames(got, c("from_id", "to_id"), c("from", "to"))
    from <- rep(seq_along(fx$cells), each = ncol(fx$nb)); to <- as.vector(t(fx$nb))
    want <- data.table::data.table(from = fx$cells[from], to = fx$cells[to],
        weight = 1 / (1 + fx$D[cbind(from, to)]), distance = fx$D[cbind(from, to)],
        connectivity = fx$conn[cbind(from, to)])
    data.table::setorder(got, from, to); data.table::setorder(want, from, to)
    expect_equal(got[, .(from, to, weight, distance, connectivity)], want)
    expect_true(all(got[, .N, by = from]$N == ncol(fx$nb)))  # uniform degree

    # same edges through the in-memory writer give the same store contents
    ref <- sourceWrite(gsrc, edgeDTInput(want, weight_col = "weight",
        distance_col = "distance"), store_type = "parquetEdge")
    ref_dt <- data.table::as.data.table(storeRead(ref, output = "tibble"))
    data.table::setnames(ref_dt, c("from_id", "to_id"), c("from", "to"))
    data.table::setorder(ref_dt, from, to)
    expect_equal(got[, .(from, to, weight, distance)],
                 ref_dt[, .(from, to, weight, distance)])
})

test_that("the distances' name picks the weights, unless weight_fun is given", {
    fx <- make_h5ad()
    edges <- function(key, ...) {
        st <- sourceWrite(gsrc, h5adEdgeInput(fx$path, distances_key = key,
            ...), store_type = "parquetEdge")
        data.table::setDT(dplyr::collect(
            arrow::open_dataset(file.path(st@path, "edges"))))
    }
    e <- edges("spatial_distances")
    expect_equal(e$weight, 1 / e$distance)
    expect_false("connectivity" %in% names(e))
    e <- edges("distances")
    expect_equal(e$weight, 1 / (1 + e$distance))
    e <- edges("distances", weight_fun = function(d) exp(-d))
    expect_equal(e$weight, exp(-e$distance))
    # the argument that used to pick them is refused, not ignored
    expect_error(sourceWrite(gsrc, h5adEdgeInput(fx$path,
        distances_key = "distances"), store_type = "parquetEdge",
        type = "spatial"), "weight_fun")
})

test_that("a connectivities-only graph is undirected, upper triangle", {
    fx <- make_h5ad()
    inp <- h5adEdgeInput(fx$path, connectivities_key = "spatial_connectivities")
    st <- sourceWrite(gsrc, inp, store_type = "parquetEdge",
        directed = inp@params$directed)
    expect_false(st@directed)
    up <- methods::as(Matrix::triu(fx$conn, 1), "TsparseMatrix")
    expect_identical(st@n_edges, as.numeric(length(up@x)))
    e <- data.table::setDT(dplyr::collect(arrow::open_dataset(file.path(st@path, "edges"))))
    expect_true(all(e$from_id < e$to_id))
    expect_equal(sort(e$weight), sort(up@x))
})
