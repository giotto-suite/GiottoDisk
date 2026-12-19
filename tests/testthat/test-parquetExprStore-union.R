# unionParquetExprStore: cbind2 of parquetExprStores, [-subset across
# substores, the duckdb carrier on a union, storeWrite / saveRDS round-trips.
# The op chain on a union is at the end.

# ---- cbind / unionParquetExprStore --------------------------------------
# These tests lock the cbind semantics. They reflect the *current behavior*
# rather than an ideal target -- the schema and key-uniqueness questions
# are unresolved (see comment on each test for what the test is asserting
# vs what an ideal contract would be).

.tiny_distinct_mat <- function(n_genes = 3L, cell_prefix = "c1_",
    cell_offset = 0L, value_offset = 0L, seed = 1L) {
    n_cells <- 4L
    set.seed(seed)
    m <- Matrix::sparseMatrix(
        i = c(1L, 2L, 3L, 1L),
        j = c(1L, 2L, 3L, 4L),
        x = as.double(c(10L, 20L, 30L, 40L) + value_offset),
        dims = c(n_genes, n_cells)
    )
    rownames(m) <- paste0("gene", seq_len(n_genes))
    colnames(m) <- paste0(cell_prefix, seq_len(n_cells) + cell_offset)
    m
}

test_that("cbind2(parquetExprStore, parquetExprStore) returns unionParquetExprStore", {
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "a", seed = 1))
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "b", cell_offset = 4L,
            value_offset = 100L, seed = 2))
    u <- cbind2(pe1, pe2)
    expect_s4_class(u, "unionParquetExprStore")
    expect_equal(u@n_genes, 3)
    expect_equal(u@n_cells, 8)
    expect_equal(u@feat_ids, c("gene1", "gene2", "gene3"))
    expect_equal(u@cell_ids, c("a1", "a2", "a3", "a4", "b5", "b6", "b7", "b8"))
})

test_that("union storeRead contains all rows from each substore", {
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "a", seed = 1))
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "b", cell_offset = 4L,
            value_offset = 100L, seed = 2))
    u <- cbind2(pe1, pe2)
    df <- as.data.frame(dplyr::collect(storeRead(u)))
    # Each substore contributes 4 non-zero entries; total = 8.
    expect_equal(nrow(df), 8L)
    # Values from both substores are present.
    expect_setequal(df$value, c(10, 20, 30, 40, 110, 120, 130, 140))
})

test_that("union storeRead carries source_id for substore disambiguation", {
    # NB: this locks the *current* behavior -- source_id is in the schema
    # because (row_id, col_id) is only locally unique per substore, so the
    # composite (source_id, row_id, col_id) is what uniquely identifies a
    # (cell, gene) entry post-union. If parquetExprStore is later changed
    # to re-number row_ids globally at union time, this test should be
    # updated together with the schema contract.
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "a", seed = 1))
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "b", cell_offset = 4L,
            value_offset = 100L, seed = 2))
    u <- cbind2(pe1, pe2)
    df <- as.data.frame(dplyr::collect(storeRead(u)))
    expect_true("source_id" %in% names(df))
    expect_setequal(unique(df$source_id), c(pe1@uid, pe2@uid))
    # Composite key (source_id, row_id, col_id) is globally unique.
    composite <- paste(df$source_id, df$row_id, df$col_id)
    expect_equal(length(unique(composite)), nrow(df))
})

test_that("cbind2 is associative across multi-arity calls", {
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "a", seed = 1))
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "b", cell_offset = 4L, seed = 2))
    pe3 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "c", cell_offset = 8L, seed = 3))
    # cbind2(cbind2(pe1, pe2), pe3) is the left-fold form base R uses
    u <- cbind2(cbind2(pe1, pe2), pe3)
    expect_s4_class(u, "unionParquetExprStore")
    expect_equal(u@n_cells, 12)
    expect_equal(length(u@stores), 3L)
    # all uids represented in the read
    df <- as.data.frame(dplyr::collect(storeRead(u)))
    expect_setequal(unique(df$source_id), c(pe1@uid, pe2@uid, pe3@uid))
})


# `[` subset + storeRead on a unionParquetExprStore ####
# Previously broken: the union wrapped each substore's read_fun with
# `dplyr::filter` for per-substore cell_idx/gene_idx, returning
# arrow_dplyr_query -- which `arrow::open_dataset(list(...))` can't
# accept. Fix: open each substore as a Dataset cleanly, then apply a
# composite source_id-aware filter expression once at the union level.

test_that("union [-subset on a single substore's cells reads correctly", {
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "a", seed = 1))
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "b", cell_offset = 4L, seed = 2))
    u <- cbind2(pe1, pe2)

    sub <- u[, "a1"]
    expect_s4_class(sub, "unionParquetExprStore")
    df <- as.data.frame(dplyr::collect(storeRead(sub)))
    # Only rows from pe1, only with row_id == 1 (the first cell)
    expect_setequal(unique(df$source_id), pe1@uid)
    expect_true(all(df$row_id == 1L))
})

test_that("union [-subset across substores reads correctly", {
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "a", seed = 1))
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        .tiny_distinct_mat(cell_prefix = "b", cell_offset = 4L, seed = 2))
    u <- cbind2(pe1, pe2)

    # One cell from each substore
    sub <- u[, c("a2", "b6")]
    df <- as.data.frame(dplyr::collect(storeRead(sub)))
    expect_setequal(unique(df$source_id), c(pe1@uid, pe2@uid))
    # pe1 row_id should be 2 (a2 is its 2nd cell), pe2 row_id should be 2 (b6 is its 2nd cell)
    pe1_rows <- df[df$source_id == pe1@uid, ]
    pe2_rows <- df[df$source_id == pe2@uid, ]
    expect_true(all(pe1_rows$row_id == 2L))
    expect_true(all(pe2_rows$row_id == 2L))
})

test_that("union [-subset round-trips to a matrix matching in-mem cbind subset", {
    m1 <- Matrix::sparseMatrix(
        i = c(1, 2, 3), j = c(1, 2, 1), x = c(11, 12, 13),
        dims = c(3, 2),
        dimnames = list(c("g1", "g2", "g3"), c("c1", "c2"))
    )
    m2 <- Matrix::sparseMatrix(
        i = c(1, 3), j = c(1, 2), x = c(21, 22),
        dims = c(3, 2),
        dimnames = list(c("g1", "g2", "g3"), c("c3", "c4"))
    )
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m1)
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m2)
    u <- cbind2(pe1, pe2)

    reconstruct <- function(store) {
        df <- as.data.frame(dplyr::collect(storeRead(store)))
        uid_to_idx <- stats::setNames(
            seq_along(store@stores),
            vapply(store@stores, function(s) s@uid, character(1L))
        )
        offsets <- c(0L, cumsum(vapply(store@stores,
            function(s) s@n_cells, numeric(1L))))
        df$global_cell_idx <- df$row_id +
            offsets[uid_to_idx[df$source_id]]
        Matrix::sparseMatrix(
            i = df$col_id, j = df$global_cell_idx, x = df$value,
            dims = c(store@n_genes, store@n_cells),
            dimnames = list(store@feat_ids, store@cell_ids)
        )
    }

    ref_full <- as.matrix(cbind(m1, m2))
    expect_equal(as.matrix(reconstruct(u)), ref_full)

    ref_cross <- as.matrix(cbind(m1, m2)[, c("c1", "c3")])
    expect_equal(as.matrix(reconstruct(u[, c("c1", "c3")])), ref_cross)

    ref_sub2 <- as.matrix(cbind(m1, m2)[, c("c3", "c4")])
    expect_equal(as.matrix(reconstruct(u[, c("c3", "c4")])), ref_sub2)
})


# ---- union subset gaps -------------------------------------------------

.cbind_pair <- function() {
    m1 <- Matrix::sparseMatrix(
        i = c(1, 2, 3), j = c(1, 2, 1), x = c(11, 12, 13),
        dims = c(3, 2),
        dimnames = list(c("g1", "g2", "g3"), c("c1", "c2"))
    )
    m2 <- Matrix::sparseMatrix(
        i = c(1, 3), j = c(1, 2), x = c(21, 22),
        dims = c(3, 2),
        dimnames = list(c("g1", "g2", "g3"), c("c3", "c4"))
    )
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m1)
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m2)
    list(m1 = m1, m2 = m2, pe1 = pe1, pe2 = pe2, u = cbind2(pe1, pe2))
}

# Reconstruct a sparse Matrix from union storeRead output, resolving
# (source_id, row_id_local) -> global cell position via per-substore offsets.
.reconstruct_from_union <- function(u) {
    df <- as.data.frame(dplyr::collect(storeRead(u)))
    uids <- vapply(u@stores, function(s) s@uid, character(1L))
    offsets <- c(0L, cumsum(vapply(u@stores, function(s) s@n_cells,
        numeric(1L))))
    uid_to_idx <- stats::setNames(seq_along(uids), uids)
    df$global_row <- df$row_id + offsets[uid_to_idx[df$source_id]]
    Matrix::sparseMatrix(
        i = df$col_id, j = df$global_row, x = df$value,
        dims = c(u@n_genes, u@n_cells),
        dimnames = list(u@feat_ids, u@cell_ids)
    )
}


test_that("union [-subset: gene-only subset reads correctly", {
    s <- .cbind_pair()
    sub <- s$u["g1", ]
    expect_equal(sub@n_genes, 1L)
    expect_equal(sub@n_cells, 4L)
    expect_equal(sub@feat_ids, "g1")
    df <- as.data.frame(dplyr::collect(storeRead(sub)))
    # g1 corresponds to col_id 1 in originals; after subset that's still
    # the only col_id present
    expect_true(all(df$col_id == 1L))
    # cells c1 (val 11, src pe1), c3 (val 21, src pe2) have g1
    expect_setequal(df$value, c(11, 21))
})

test_that("union [-subset: combined gene + cell subset reads correctly", {
    s <- .cbind_pair()
    sub <- s$u["g1", c("c1", "c3")]
    expect_equal(sub@n_genes, 1L)
    expect_equal(sub@n_cells, 2L)
    df <- as.data.frame(dplyr::collect(storeRead(sub)))
    expect_equal(nrow(df), 2L)
    expect_setequal(df$value, c(11, 21))
})

test_that("union [-subset: cell selection that zeroes a substore drops it", {
    s <- .cbind_pair()
    sub <- s$u[, c("c1", "c2")]  # only pe1's cells
    expect_equal(length(sub@stores), 1L)
    expect_equal(sub@stores[[1L]]@uid, s$pe1@uid)
    expect_equal(sub@n_cells, 2L)
})

test_that("duckdb carrier: union read matches Acero, subset and not", {
    # The union's per-substore subset state is one composite source_id-aware
    # expression, used unchanged on both carriers.
    skip_if_no_duckdb()
    s <- .cbind_pair()
    .expect_dd_parity(s$u)
    .expect_dd_parity(s$u[, c("c1", "c3", "c4")])
})

test_that("duckdb carrier: a union-level multiply op matches Acero", {
    # Payload is keyed by substore uid, so this exercises the composite
    # (source_id, row_id) join across both arms of the UNION ALL.
    skip_if_no_duckdb()
    s <- .cbind_pair()
    set.seed(21)
    s$u@ops <- list(list(type = "multiply", axis = "cell",
        factors = stats::setNames(
            list(runif(as.integer(s$pe1@n_cells)),
                 runif(as.integer(s$pe2@n_cells))),
            c(s$pe1@uid, s$pe2@uid))))
    .expect_dd_parity(s$u)
})


# ---- storeWrite from a (possibly subset) union -----------------------------

test_that("storeWrite from full union round-trips to a new flat store", {
    s <- .cbind_pair()
    out <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), s$u)
    expect_equal(out@n_cells, 4L)
    expect_equal(out@cell_ids, c("c1", "c2", "c3", "c4"))
    df <- as.data.frame(dplyr::collect(storeRead(out)))
    rt <- Matrix::sparseMatrix(
        i = df$col_id, j = df$row_id, x = df$value,
        dims = c(out@n_genes, out@n_cells),
        dimnames = list(out@feat_ids, out@cell_ids)
    )
    expect_equal(as.matrix(rt), as.matrix(cbind(s$m1, s$m2)))
})

test_that("storeWrite from union subset (cross-substore) round-trips correctly", {
    s <- .cbind_pair()
    u_sub <- s$u[, c("c1", "c3")]
    out <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), u_sub)
    df <- as.data.frame(dplyr::collect(storeRead(out)))
    rt <- Matrix::sparseMatrix(
        i = df$col_id, j = df$row_id, x = df$value,
        dims = c(out@n_genes, out@n_cells),
        dimnames = list(out@feat_ids, out@cell_ids)
    )
    expect_equal(as.matrix(rt), as.matrix(cbind(s$m1, s$m2)[, c("c1", "c3")]))
})

test_that("storeWrite from union with combined gene+cell subset", {
    s <- .cbind_pair()
    u_sub <- s$u[c("g1", "g3"), c("c1", "c3", "c4")]
    out <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), u_sub)
    df <- as.data.frame(dplyr::collect(storeRead(out)))
    rt <- Matrix::sparseMatrix(
        i = df$col_id, j = df$row_id, x = df$value,
        dims = c(out@n_genes, out@n_cells),
        dimnames = list(out@feat_ids, out@cell_ids)
    )
    expect_equal(as.matrix(rt),
        as.matrix(cbind(s$m1, s$m2)[c("g1", "g3"), c("c1", "c3", "c4")]))
})


# ---- saveRDS roundtrip of a union store ----------------------------------

# Samples with different panels are each narrowed to the shared genes, so a
# gene sits at a different on-disk col_id in each substore.
.mixed_panel_union <- function() {
    mk <- function(genes, prefix, seed) {
        set.seed(seed)
        m <- Matrix::rsparsematrix(length(genes), 6L, density = 0.6,
            rand.x = function(n) as.double(sample.int(50L, n)))
        dimnames(m) <- list(genes, paste0(prefix, seq_len(6L)))
        m
    }
    ma <- mk(paste0("g", 1:5), "a", 1L)
    mb <- mk(c("g0", "g5", "g3", "g1", "g6", "g2", "g4"), "b", 2L)
    shared <- paste0("g", 1:5)
    pa <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        ma)
    pb <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")),
        mb)
    list(u = cbind2(pa[shared, ], pb[shared, ]),
        m = cbind(ma[shared, ], mb[shared, ]))
}

test_that("union reads place genes per substore when on-disk layouts differ", {
    x <- .mixed_panel_union()
    u <- x$u
    m <- x$m
    expect_false(identical(u@stores[[1L]]@gene_idx, u@stores[[2L]]@gene_idx))
    dg <- function(s) as.matrix(as(s, "dgCMatrix"))
    expect_equal(dg(u), as.matrix(m))
    expect_equal(dg(u[c("g4", "g1"), ]), as.matrix(m[c("g4", "g1"), ]))
    cells <- c("a2", "b3", "b6")
    expect_equal(dg(u[c("g4", "g1"), cells]),
        as.matrix(m[c("g4", "g1"), cells]))
    expect_equal(dg(u[, cells]), as.matrix(m[, cells]))
})

test_that("storeWrite from a union with differing on-disk layouts", {
    x <- .mixed_panel_union()
    for (g in list(NULL, c("g4", "g1"))) {
        src <- if (is.null(g)) x$u else x$u[g, ]
        exp <- if (is.null(g)) x$m else x$m[g, ]
        out <- storeWrite(parquetExprStore(
            path = tempfile(fileext = ".parquet")), src)
        expect_equal(as.matrix(as(out, "dgCMatrix")), as.matrix(exp))
        # the union remap the write path does not reach on its own
        q <- dplyr::collect(.pestore_remap_query(src))
        got <- Matrix::sparseMatrix(i = q$col_id, j = q$row_id, x = q$value,
            dims = dim(exp), dimnames = dimnames(exp))
        expect_equal(as.matrix(got), as.matrix(exp))
    }
})

test_that("saveRDS roundtrip of unionParquetExprStore preserves slots + read", {
    s <- .cbind_pair()
    tmp <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(s$u, tmp)
    rt <- readRDS(tmp)
    expect_s4_class(rt, "unionParquetExprStore")
    expect_equal(rt@n_cells, s$u@n_cells)
    expect_equal(rt@cell_ids, s$u@cell_ids)
    expect_equal(rt@feat_ids, s$u@feat_ids)
    # storeRead post-roundtrip yields same matrix
    expect_equal(
        as.matrix(.reconstruct_from_union(rt)),
        as.matrix(cbind(s$m1, s$m2))
    )
})


# ---- error path: duplicate cell_ids across substores --------------------

test_that("union construction rejects substores with duplicate cell_ids", {
    mat <- Matrix::sparseMatrix(i = 1, j = 1, x = 1, dims = c(1, 2),
        dimnames = list("g1", c("c1", "c2")))
    pe1 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    pe2 <- storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), mat)
    # Both have cell_ids c("c1", "c2") -- union must reject
    expect_error(cbind2(pe1, pe2), "duplicate cell_ids")
})


# ---- op chain (@ops / @post_ops) on a union --------------------------------
#   * substores must be ops-clean at union construction time
#   * processData on union builds a single (source_id, orig_row_id, scalef)
#     table spanning substores
#   * storeRead on union applies @post_ops via composite-key join, identical to
#     the single-store arrow path
#   * cell subset on union slices the scalef table along (source_id, row_id);
#     works for within-substore and cross-substore subsets
#   * gene subset preserves @post_ops unchanged (current op kind is cell-axis only)

.tiny_substore <- function(n_genes = 10L, n_cells = 8L, prefix = "a",
                            seed = 1L) {
    m <- .rand_counts(n_genes, n_cells, seed = seed, lambda = 4L,
        cell_prefix = paste0(prefix, "_c"), pad = c(3L, 0L))
    storeWrite(parquetExprStore(path = tempfile(fileext = ".parquet")), m)
}


test_that("unionParquetExprStore: substores with queued ops are rejected", {
    skip_if_not_installed("Giotto")
    pe1 <- .tiny_substore(prefix = "a", seed = 1)
    pe2 <- .tiny_substore(prefix = "b", seed = 2)
    # Pre-normalize pe1 so it has ops queued
    pe1n <- GiottoClass::processData(pe1,
        Giotto::normParam("library", scalefactor = 1e4))
    expect_length(pe1n@ops, 1L)

    expect_error(
        unionParquetExprStore(list(pe1n, pe2)),
        "queued @ops or @post_ops"
    )
})


test_that("processData(unionParquetExprStore, libNorm) builds union-spanning scalef", {
    skip_if_not_installed("Giotto")
    pe1 <- .tiny_substore(prefix = "a", seed = 11, n_cells = 6L)
    pe2 <- .tiny_substore(prefix = "b", seed = 12, n_cells = 4L)
    u <- unionParquetExprStore(list(pe1, pe2))
    u2 <- GiottoClass::processData(u,
        Giotto::normParam("library", scalefactor = 1e4))

    expect_length(u2@ops, 1L)
    expect_equal(u2@ops[[1]]$type, "multiply")

    # One vector per substore, each indexed by that substore's on-disk row_id.
    factors <- u2@ops[[1]]$factors
    expect_setequal(names(factors), c(pe1@uid, pe2@uid))
    expect_length(factors[[pe1@uid]], 6L)
    expect_length(factors[[pe2@uid]], 4L)
    # every cell in the union view has a factor (6 + 4 = 10)
    expect_equal(sum(vapply(factors, function(v) sum(!is.na(v)), numeric(1L))),
                 10)
})


test_that("storeRead on union with norm @post_ops mutates value in place", {
    skip_if_not_installed("Giotto")
    pe1 <- .tiny_substore(prefix = "a", seed = 21, n_cells = 5L)
    pe2 <- .tiny_substore(prefix = "b", seed = 22, n_cells = 4L)
    u <- unionParquetExprStore(list(pe1, pe2)) |>
        GiottoClass::processData(Giotto::normParam("library",
            scalefactor = 1e4))

    # tibble output applies @post_ops R-side; value is now normalized.
    out <- data.table::as.data.table(storeRead(u, output = "tibble"))
    expect_true("source_id" %in% names(out))
    # both substores present in output
    expect_setequal(unique(out$source_id), c(pe1@uid, pe2@uid))
    # No NA value — every triplet's post-op join succeeded.
    expect_false(anyNA(out$value))
    # No v_norm sidecar column — value is mutated in place.
    expect_false("v_norm" %in% names(out))
})


test_that("within-substore cell subset on union leaves the payload intact", {
    skip_if_not_installed("Giotto")
    pe1 <- .tiny_substore(prefix = "a", seed = 31, n_cells = 6L)
    pe2 <- .tiny_substore(prefix = "b", seed = 32, n_cells = 5L)
    u <- unionParquetExprStore(list(pe1, pe2)) |>
        GiottoClass::processData(Giotto::normParam("library",
            scalefactor = 1e4))
    before <- u@ops[[1]]$factors

    # Subset to cells 1..3 (all in substore A). Factors are keyed by on-disk
    # id, so narrowing the view cannot misalign them -- the payload is carried
    # through untouched, and the dropped substore's vector simply goes unread.
    u_a <- u[, 1:3]
    expect_identical(u_a@ops[[1]]$factors[[pe1@uid]], before[[pe1@uid]])
})


test_that("cross-substore cell subset on union keeps both vectors", {
    skip_if_not_installed("Giotto")
    pe1 <- .tiny_substore(prefix = "a", seed = 41, n_cells = 6L)
    pe2 <- .tiny_substore(prefix = "b", seed = 42, n_cells = 5L)
    u <- unionParquetExprStore(list(pe1, pe2)) |>
        GiottoClass::processData(Giotto::normParam("library",
            scalefactor = 1e4))

    # cells 3 (from A) and 9 (= position 3 of B, since A has 6)
    u_x <- u[, c(3L, 9L)]
    factors <- u_x@ops[[1]]$factors
    expect_setequal(names(factors), c(pe1@uid, pe2@uid))
    # The surviving B cell reads its factor at on-disk id 3, its position in B
    expect_equal(factors[[pe2@uid]][3L],
                 u@ops[[1]]$factors[[pe2@uid]][3L])
})


test_that("gene subset on union leaves the op chain unchanged (cell-axis op)", {
    skip_if_not_installed("Giotto")
    pe1 <- .tiny_substore(prefix = "a", seed = 51, n_cells = 4L)
    pe2 <- .tiny_substore(prefix = "b", seed = 52, n_cells = 3L)
    u <- unionParquetExprStore(list(pe1, pe2)) |>
        GiottoClass::processData(Giotto::normParam("library",
            scalefactor = 1e4))
    before <- u@ops[[1]]$factors

    u_g <- u[1:5, ]   # narrow to 5 features
    # cell-axis payload, so a gene subset cannot touch it
    expect_identical(u_g@ops[[1]]$factors, before)
})


test_that("union with norm + log chain records two ops in chain order", {
    skip_if_not_installed("Giotto")
    pe1 <- .tiny_substore(prefix = "a", seed = 61, n_cells = 4L)
    pe2 <- .tiny_substore(prefix = "b", seed = 62, n_cells = 4L)
    u <- unionParquetExprStore(list(pe1, pe2)) |>
        GiottoClass::processData(Giotto::normParam("library",
            scalefactor = 1e4)) |>
        GiottoClass::processData(Giotto::normParam("log", base = 2,
            offset = 1))

    # Two independent records in chain order, not one fused record.
    expect_equal(vapply(u@ops, function(o) o$type, character(1L)),
                 c("multiply", "log"))
    expect_equal(u@ops[[2]]$base, 2)
})
