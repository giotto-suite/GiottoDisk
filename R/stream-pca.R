#' @include class-parquetExprStore.R
#' @include utils-pestore-ops.R
NULL

# stream-pca ####
# Streaming randomized SVD (Halko, Martinsson & Tropp 2011) with streaming
# Cholesky-QR for parquetExprBase-backed expression (single or union).
# Plugs into GiottoClass's reduceData(x, randomPcaParam) dispatch via:
#
#   reduceData(parquetExprBase, randomPcaParam)
#       -> list(u, d, v, sdev, eigenvalues)
#
# Algorithm:
#   omega ~ Gaussian(P_hvg x (k + p))
#   Y     <- (A_norm - 1*means^T) * omega          # forward pass
#   for q power iterations:
#       Z <- A_norm^T * Y                           # backward
#       Q <- chol-QR(Z)                             # streaming
#       Y <- (A_norm - 1*means^T) * Q               # forward
#   Z      <- A_norm^T * Y                          # final backward
#   B      <- chol-QR(Z) -> Q^T A
#   svd(B) -> recover U, d, V; sign-correct V
#
# Centering is implicit: the per-gene means of the normalized data are
# accumulated during the first forward pass and subtracted analytically inside
# the forward / backward passes, so nothing is ever densified and no pass
# exists solely to compute them.
#
# Single (`parquetExprStore`) and union (`unionParquetExprStore`) collapse
# to one implementation via `.exprbase_substores()`: forward/backward
# iterate substores, reading per-substore cell chunks, and place results
# into the union-axis Y matrix at the substore's cumulative cell offset.
# For a single store the iterator yields one entry (offset 0) and the
# loop runs once — same behavior as before.
#
# irlbaPcaParam / exactPcaParam are NOT supported on parquetExprBase;
# they require Lanczos-style iteration on the full sparse matrix and have
# no streaming advantage.

# ---- randomPcaParam: streaming Halko ---------------------------------------

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "randomPcaParam"),
    function(x, param, ...) {
        # No normalization requirement and no feats_to_use requirement: PCA of
        # whatever the store currently holds is the caller's business, and
        # Halko is the large-feature-space fallback, so demanding an HVF
        # selection is backwards. Matches the gram-eigen method, which has
        # always allowed both. `feats_to_use = NULL` means every feature.
        .stream_random_svd(
            pe            = x,
            k             = param$ncp,
            n_oversamples = param$n_oversamples,
            n_power_iter  = param$n_power_iter,
            feats_to_use  = param$feats_to_use,
            scale         = isTRUE(param$scale),
            center        = isTRUE(param$center),
            set_seed      = isTRUE(param$set_seed),
            seed_number   = param$seed_number
        )
    }
)


# ---- Other pcaParam variants on parquet: clear error ----------------------

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "irlbaPcaParam"),
    function(x, param, ...) {
        stop("[reduceData(parquetExprBase, irlbaPcaParam)] ",
             "method = \"irlba\" is not supported for streaming. ",
             "Use method = \"random\" (Halko randomized SVD) instead.",
             call. = FALSE)
    }
)

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "exactPcaParam"),
    function(x, param, ...) {
        stop("[reduceData(parquetExprBase, exactPcaParam)] ",
             "method = \"exact\" is not supported for streaming. ",
             "Use method = \"random\" (Halko randomized SVD) instead.",
             call. = FALSE)
    }
)


# gramEigenPcaParam: streaming exact PCA via AᵀA. See .stream_gram_svd
# for the algorithm; delegates to Halko when the condition-squared
# blowup exceeds param$fallback_relerr. Works on parquetExprBase
# (single store or union) via per-substore chunk iteration.

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "gramEigenPcaParam"),
    function(x, param, ...) {
        args <- as.list(param@param)
        args$method <- NULL
        do.call(.stream_gram_svd, c(list(pe = x), args))
    }
)


# autoPcaParam on parquetExprBase: gram-eigen if P²·8 fits the budget
# (default 5 GB → P ≤ ~25k, covers all realistic scRNA / imaging /
# multi-omic RNA regimes), Halko otherwise. Fixed budget rather than
# %-of-RAM: cache/TLB effects make Halko faster before large machines'
# RAM runs out. Override via option("giottodisk.pca_auto_budget_gb").
# dry_run = TRUE returns the resolved param without running PCA.

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "autoPcaParam"),
    function(x, param, ...) {
        # P estimate: feats_to_use if set (HVG-restricted), else full store
        n_feat <- if (!is.null(param$feats_to_use)) {
            length(param$feats_to_use)
        } else {
            length(x@feat_ids)
        }
        knobs <- as.list(param@param)
        knobs$method  <- NULL   # strip auto sentinel
        knobs$dry_run <- NULL   # not a concrete-flavor arg
        resolved <- if (.pca_gram_fits(n_feat)) {
            do.call(gramEigenPcaParam, knobs)
        } else {
            do.call(Giotto::pcaParam,
                c(list(method = "random"), knobs))
        }
        if (isTRUE(param$dry_run)) return(resolved)
        reduceData(x, resolved, ...)
    }
)


# Whether the features x features gram of `n_feat` features fits the
# `giottodisk.pca_auto_budget_gb` budget (default 5 GB, P <= ~25k): the one
# rule auto PCA uses to pick gram-eigen, for stores and matrices alike.
.pca_gram_fits <- function(n_feat) {
    budget_gb <- getOption("giottodisk.pca_auto_budget_gb", 5)
    as.numeric(n_feat)^2 * 8 < budget_gb * 1e9
}


# ---- Streaming Halko core --------------------------------------------------

# Demote a value-transform chain to the R side for the band readers.
#
# The band loops read a narrow slice per chunk and apply the chain over a
# collected triplet frame. For a `multiply` that is a positional vector index;
# in Acero it is a hash join against a rebuilt table, once per chunk. The
# R side measured 2-3x faster on that hot path (fa3ee64), which is why these
# ops were originally parked on @post_ops -- a placement that broke every
# other consumer. Expressing it as a chain edit instead keeps @ops meaning
# "the prefix that runs in Acero" while letting this one consumer opt out.
#
# The cascade is not optional and comes from .pe_demote_ops(): once the
# multiply runs R-side, everything after it must too.
#
# No-op when there is nothing to demote (raw store, or a chain already
# materialized by the transient bake).
.pe_pca_demote_chain <- function(pe) {
    i <- .pe_find_op_type(pe@ops, "multiply")
    if (is.na(i)) return(pe)
    .pe_demote_ops(pe, i)
}


.stream_random_svd <- function(pe, k, n_oversamples = 10L, n_power_iter = 2L,
                                feats_to_use = NULL, center = TRUE,
                                scale = FALSE,
                                set_seed = TRUE, seed_number = 1234L) {
    if (set_seed) set.seed(seed_number)

    pe <- .pe_pca_demote_chain(pe)
    n_cells <- as.integer(pe@n_cells)
    # chunk_size lives on parquetExprStore; the union doesn't carry one,
    # so fall back to the first substore's value (or a sane default).
    chunk_size <- as.integer(.exprbase_chunk_size(pe))

    # Map HVG feature IDs to integer col_ids on the union/feat axis.
    # feat_ids align across substores (union invariant), so this lookup
    # is unambiguous. feats_to_use = NULL -> every feature, same as the
    # gram-eigen path.
    hvg_idx <- if (is.null(feats_to_use)) {
        seq_along(pe@feat_ids)
    } else {
        idx <- match(feats_to_use, pe@feat_ids)
        if (anyNA(idx)) {
            bad <- feats_to_use[is.na(idx)]
            stop("[stream PCA] feats_to_use has IDs not in pe@feat_ids: ",
                 toString(head(bad, 5L)), call. = FALSE)
        }
        idx
    }
    P_hvg <- length(hvg_idx)
    k     <- as.integer(k)
    if (k >= P_hvg) {
        warning("[stream PCA] ncp (", k, ") >= n_HVG (", P_hvg,
                "), setting ncp = ", P_hvg - 1L, call. = FALSE)
        k <- P_hvg - 1L
    }
    k_total <- k + as.integer(n_oversamples)

    # ---- Optional transient bake, gated on how much the HVG set narrows ----
    # Halko makes `3 + 2 * n_power_iter` reads (6 at the default q = 2). Baking
    # a normalized, HVG-narrowed, union-collapsed copy once turns all of them
    # into reads of a small store with values already computed -- no per-chunk
    # @post_ops apply and no `col_id` predicate, which cannot prune row groups
    # because col_id is not the sort key.
    #
    # But it only pays when the HVG set is actually a narrowing. `autoPcaParam`
    # routes to Halko when P is LARGE (P^2*8 over the budget, so P > ~25k),
    # which is exactly the regime where feats_to_use approaches the full gene
    # axis and the bake degenerates into copying the store to save nothing.
    # Hence the ratio gate rather than baking unconditionally as the gram path
    # does -- gram is only ever chosen when P is small.
    #
    # Threshold is deliberately an option: the crossover depends on write
    # throughput and on `n_power_iter` (more power iterations amortize the
    # write over more reads), so a single hard-coded constant would be wrong
    # for some configurations.
    #
    # The gate is the FEATURE ratio alone, deliberately. Other "is there
    # anything to collapse" tests were considered and rejected:
    #
    #   * op-chain presence does not discriminate -- a norm recipe is present in
    #     essentially every real pipeline, so `length(@post_ops) > 0` is always
    #     TRUE and carrying it in the condition changes nothing.
    #   * a cell-axis subset is a weak signal either way: `row_id` is the sort
    #     key, so an un-baked read already prunes row groups. Any cell-side
    #     threshold would need its own empirical value, not this one.
    #   * a union is handled by the ratio like anything else: a narrowing union
    #     bakes (cheap write, collapses substores too), a wide one does not, and
    #     running un-baked keeps the disk footprint down at little cost.
    #
    # So the only question asked is whether the HVG set is a real narrowing.
    bake_ratio <- P_hvg / max(as.numeric(pe@n_genes), 1)
    bake_max   <- getOption("giottodisk.pca_bake_max_ratio", 0.5)
    do_bake    <- bake_ratio <= bake_max

    cell_ids_final <- pe@cell_ids
    feat_ids_final <- pe@feat_ids[hvg_idx]

    if (do_bake) {
        pe_mat_path <- tempfile("gd_halko_mat_", fileext = ".parquet")
        pe_mat <- storeWrite(parquetExprStore(path = pe_mat_path),
                             pe[hvg_idx, ])
        on.exit(unlink(pe_mat_path, recursive = TRUE), add = TRUE)
        # The baked store is a fresh single-store parquetExprStore with empty
        # @ops / @post_ops whose gene axis IS the HVG set, so the parent-op
        # projection and the gene narrowing below both become identities.
        pe         <- pe_mat
        chunk_size <- as.integer(.exprbase_chunk_size(pe))
        hvg_idx    <- seq_len(P_hvg)
    }

    # Build per-substore record list: each entry carries the substore
    # (with both op chains projected on the union path), its cumulative cell
    # offset into the union axis, and n_sub. For a single store -- including
    # the baked one -- the list has one entry at offset 0.
    #
    # The gene narrowing is applied ONCE here rather than per chunk: every
    # chunked pass below reads the same HVG set, so `sub[hvg_idx, ]` hoists
    # that work out of the loop and leaves the per-chunk `[` to slice only
    # the cell axis. `hvg_idx` is positions on `pe@feat_ids`, which is also
    # each substore's gene axis (feat_ids align across substores by the union
    # invariant), and `[` composes it onto any existing @gene_idx. On the baked
    # path this is a no-op subset, kept so both paths share one shape.
    #
    # `hvg_idx` is HVG-RANKED, so it is deliberately unsorted. `[` preserves
    # caller order (`x@gene_idx[i_int]`) and `.pe_remap_col` maps back by
    # `match()` against @gene_idx, so the rows of every chunk come out in
    # HVG-rank order -- which is what `rownames(V)` below assumes.
    parent_ops <- if (inherits(pe, "unionParquetExprStore")) pe@ops else list()
    post_ops <- pe@post_ops
    sub_infos <- lapply(.exprbase_substores(pe), function(se) {
        sub <- .exprbase_inject_parent_ops(se$store, parent_ops, post_ops)
        # hvg_orig / scalef_vecs are vestigial: the reader below no longer
        # reads either, because `[` narrows the gene axis and slices the
        # scalef payload, and `storeRead` applies it. Kept (empty, as on the
        # gram path) so `info` is one shape across all readers.
        list(sub         = sub[hvg_idx, ],
             offset      = as.integer(se$cell_offset),
             n_sub       = as.integer(sub@n_cells),
             hvg_orig    = seq_len(P_hvg),
             scalef_vecs = list())
    })

    # Cell windows from the shared seam, built once and reused by every pass:
    # `.forward` / `.backward` are called `3 + 2 * n_power_iter` times, and the
    # walk does not change between calls.
    #
    # `inject_ops = FALSE` because `sub_infos` above already transplanted both
    # chains AND narrowed the gene axis (`sub[hvg_idx, ]`). The descriptor's own
    # `$sub` is therefore the wrong store to read -- take the walk, the offset
    # and `$index` from the descriptor, and the store from `sub_infos`. Cell
    # counts agree because narrowing genes does not change `n_cells`.
    windows <- .pe_windows(pe, chunk_size, inject_ops = FALSE)

    # ---- Per-HVG-gene means and sds ---------------------------------------
    # Centering enters the forward product as a rank-1 term --
    # Y = AᵀM - 1·(μᵀM) -- so the correction can be applied to Y AFTER a pass
    # instead of having to be known before it. The first `.forward` therefore
    # accumulates per-gene sums from chunks it is already holding, publishes
    # `means`, and subtracts once at the end; later calls reuse it. That saves
    # one full read out of the `3 + 2 * n_power_iter` this algorithm makes.
    #
    # Scaling cannot be deferred the same way: σ sits INSIDE the product,
    # A·(D⁻¹M), so it has to be known before the first chunk is touched. When
    # `scale = TRUE` a dedicated stats pass runs first and the fusion above is
    # switched off. That pass reads the (usually baked, HVG-narrowed) store
    # once, so it is the cheapest read in the algorithm -- but it is a real
    # extra pass, and the only cost of asking for scaling.
    means <- numeric(P_hvg)
    sds   <- rep(1, P_hvg)

    # ---- Per-substore chunk reader (cell-major within substore) ----------
    # The shared framework reader: `[` narrows the cell axis and `storeRead`
    # does the filtering, the sparse build and the @post_ops apply. Two
    # things follow from that which the hand-rolled query did not get:
    # a contiguous chunk is the gapless case in `.pe_axis_pred()`, so the
    # cell predicate is a `row_id >= lo & row_id <= hi` range that prunes
    # parquet row groups instead of an `is_in` over the chunk's ids; and `[`
    # slices @post_ops to the chunk's cells, so no separate scalef-vector
    # bookkeeping is needed. The gene axis stays an `is_in` either way --
    # col_id is not the sort key, so no row group can be skipped on it.
    #
    # Returns genes x cells, the transpose of the old hand-rolled build, so
    # `.forward` / `.backward` below use `crossprod(A, .)` / `A %*% .`.
    .read_chunk_sub <- function(info, sub_cs, sub_ce) {
        .pe_read_chunk_sub(info, sub_cs, sub_ce, post_ops, P_hvg)
    }

    # ---- Forward: Y = (A_norm - 1·means^T) · M  --------------------------
    # Y is sized to the UNION cell axis; per-substore reads fill the
    # appropriate row band at `offset + sub_cs:sub_ce`.
    # `init_means = TRUE` (first call only, and only when centering) means μ
    # is not known yet, so per-gene sums are accumulated here and the rank-1
    # centering term is deferred to a single sweep after the loop. Cells whose
    # chunk read back empty land on `-correction` either way: their Y rows stay
    # zero through the loop and the deferred sweep supplies the same value the
    # per-chunk branch would have written.
    if (scale) {
        # Reuse the HVF stats verb rather than hand-rolling a chunked read: it
        # already returns per-gene mean and sd, and takes a single pushed-down
        # Acero aggregate whenever the store is a single parquetExprStore with
        # either an empty op chain (the baked case here) or one norm recipe.
        # That makes this the cheapest read in the algorithm rather than a
        # full extra chunked pass. `pe` is post-bake, so its gene axis is
        # already the HVG set in the order the passes below expect.
        st    <- .stream_gene_stats(pe)
        sds   <- st$sd
        sds[!is.finite(sds) | sds <= 0] <- 1  # constant genes: avoid /0
        means <- if (center) st$mean_expr else numeric(P_hvg)
    }

    .forward <- function(M, init_means = FALSE) {
        m <- ncol(M)
        # Absorb σ into M once per call (M is P_hvg x m, so dividing by a
        # length-P_hvg vector scales rows): A_std·M == A·(D⁻¹M), which keeps
        # every per-chunk product identical for scale on/off. Same trick the
        # gram path uses for its coordinate pass.
        M_use      <- if (scale) M / sds else M
        apply_now  <- center && !init_means
        correction <- if (apply_now) as.numeric(means %*% M_use) else numeric(m)
        g_sum <- numeric(P_hvg)
        Y <- matrix(0.0, nrow = n_cells, ncol = m)
        for (d in windows) {
            A <- .read_chunk_sub(sub_infos[[d$index]], d$cs, d$ce)
            chunk_n <- d$ce - d$cs + 1L
            rows <- (d$offset + d$cs):(d$offset + d$ce)
            if (!is.null(A)) {
                # A is genes x cells, so Aᵀ·M is the cells x m block and
                # rowSums(A) is this chunk's contribution to the per-gene
                # totals -- free, given the chunk is already in hand.
                Yc <- as.matrix(Matrix::crossprod(A, M_use))
                if (apply_now) {
                    Yc <- Yc - matrix(correction, nrow = chunk_n,
                                      ncol = m, byrow = TRUE)
                }
                Y[rows, ] <- Yc
                if (init_means) {
                    g_sum <- g_sum + as.numeric(Matrix::rowSums(A))
                }
            } else if (apply_now) {
                Y[rows, ] <- -matrix(correction, nrow = chunk_n,
                                      ncol = m, byrow = TRUE)
            }
        }
        if (init_means) {
            means <<- g_sum / n_cells
            Y <- sweep(Y, 2L, as.numeric(means %*% M_use), "-")
        }
        Y
    }

    # ---- Backward: returns Z = A_norm^T · Y  +  Gram G = Y^T Y -----------
    .backward <- function(Y_mat) {
        m <- ncol(Y_mat)
        Z <- matrix(0.0, nrow = P_hvg, ncol = m)
        G <- matrix(0.0, nrow = m,     ncol = m)
        cs_Y <- numeric(m)
        for (d in windows) {
            A <- .read_chunk_sub(sub_infos[[d$index]], d$cs, d$ce)
            rows <- (d$offset + d$cs):(d$offset + d$ce)
            Yc <- Y_mat[rows, , drop = FALSE]
            G  <- G + crossprod(Yc)
            cs_Y <- cs_Y + colSums(Yc)
            if (!is.null(A)) {
                # A is genes x cells, so A·Yc is the genes x m block.
                Z <- Z + as.matrix(A %*% Yc)
            }
        }
        if (center) Z <- Z - tcrossprod(means, cs_Y)  # implicit centering
        # Zᵀ = A_stdᵀY = D⁻¹(AᵀY - μ·1ᵀY), so σ divides the rows once the
        # centering term is in. Still no densification -- this is P x m algebra.
        if (scale) Z <- Z / sds
        list(Z = Z, G = G)
    }

    # ---- Halko algorithm -------------------------------------------------
    omega <- matrix(stats::rnorm(P_hvg * k_total), nrow = P_hvg, ncol = k_total)

    # Means ride along on the first pass only when they are not already known;
    # `scale` forces the dedicated stats pass above, which supplies both.
    Y <- .forward(omega, init_means = center && !scale)
    for (i in seq_len(n_power_iter)) {
        zg <- .backward(Y)
        R_chol <- chol(zg$G)
        Z_orth <- t(backsolve(R_chol, t(zg$Z), transpose = TRUE))
        Q_z    <- qr.Q(qr(Z_orth))
        Y      <- .forward(Q_z)
    }

    zg_final <- .backward(Y)
    R_chol   <- chol(zg_final$G)
    B        <- backsolve(R_chol, t(zg_final$Z), transpose = TRUE)

    sv <- svd(B, nu = k_total, nv = k_total)

    M_recover <- backsolve(R_chol, sv$u[, seq_len(k), drop = FALSE])
    U <- Y %*% M_recover
    D_k <- sv$d[seq_len(k)]
    V   <- sv$v[, seq_len(k), drop = FALSE]

    # Sign convention: largest |V[, j]| entry positive
    signs <- vapply(seq_len(k), function(j) {
        sign(V[which.max(abs(V[, j])), j])
    }, numeric(1L))
    signs[signs == 0] <- 1
    V <- sweep(V, 2L, signs, "*")
    U <- sweep(U, 2L, signs, "*")

    # Captured before the optional bake reassigned `pe`, so labels come from
    # the caller's store either way.
    rownames(U) <- cell_ids_final
    rownames(V) <- feat_ids_final

    eigenvalues <- D_k^2 / (n_cells - 1L)
    list(
        u           = sweep(U, 2L, D_k, "*"),    # cells × k coords (u · d)
        d           = D_k,
        v           = V,
        sdev        = sqrt(eigenvalues),
        eigenvalues = eigenvalues
    )
}


# Streaming window for readers whose chunk lands in a sparse matrix -- the
# PCA band loop and the storeWrite bake. 12 bytes per stored value (4-byte
# index + 8-byte value); see `.pe_window_cells()` for why this is derived
# rather than stored.
.exprbase_chunk_size <- function(pe) {
    .pe_window_cells(pe, bytes_per_nz = 12, k = 50L)
}


# The two gram-eigen passes through GiottoKernels when it is installed: one
# sequential scan of the materialized store each, into a compiled kernel, with
# threads inside the call instead of forked R processes -- so PCA also runs
# where forking is refused (Positron, Windows). NULL means "use the R bands".
# The store is written cell-major (adr/0018), which these kernels require;
# they check the layout and error rather than mis-sum on any other. The gate,
# reader and thread count are shared with the other kernels (utils-kernels.R).

# Pass 1: G_raw and the per-gene sums.
.gram_pass_kernel <- function(pe, P) {
    if (!.gd_kernel("gram_stream")) return(NULL)
    GiottoKernels::gram_stream(.gd_kernel_reader(pe), P,
        n_threads = .gd_kernel_threads())
}

# Pass 2: A %*% V_use, uncentered; the caller subtracts the centering term.
.coords_pass_kernel <- function(pe, V_use, n_cells) {
    if (!.gd_kernel("project_stream")) return(NULL)
    GiottoKernels::project_stream(.gd_kernel_reader(pe), V_use, n_cells,
        n_threads = .gd_kernel_threads())
}

# Gram pass over a materialized single store: G = X X^T (features x
# features) and the per-feature sums s = X 1, in one read. Through
# GiottoKernels when installed, else over cell bands in parallel, each
# chunk read genes x cells. Shared by stream PCA and featCorParam.
.pe_gram_pass <- function(pe, P, info1 = NULL, bands = NULL,
    n_workers = .par_workers(), chunk_size = .exprbase_chunk_size(pe)) {
    kern <- .gram_pass_kernel(pe, P)
    if (!is.null(kern)) return(list(G = kern$G, s = kern$s))
    if (is.null(info1)) info1 <- list(sub = .exprbase_substores(pe)[[1L]]$store)
    if (is.null(bands)) bands <- .pe_bands(as.integer(pe@n_cells), n_workers)
    chunk_size <- as.integer(chunk_size)
    gram_band <- function(rng) {
        G_local <- matrix(0.0, nrow = P, ncol = P)
        s_local <- numeric(P)
        for (w in .pe_chunk_ranges(rng[1L], rng[2L], chunk_size)) {
            M <- .pe_read_chunk_sub(info1, w[[1L]], w[[2L]], list(), P)
            if (!is.null(M)) {
                # M is genes x cells, so M M^T is the gram over genes and
                # rowSums gives the per-gene totals
                G_local <- G_local + as.matrix(Matrix::tcrossprod(M))
                s_local <- s_local + as.numeric(Matrix::rowSums(M))
            }
        }
        list(G = G_local, s = s_local)
    }
    partials <- Filter(Negate(is.null),
        .pe_band_lapply(bands, gram_band, n_workers))
    list(G = Reduce("+", lapply(partials, `[[`, "G"),
            init = matrix(0.0, nrow = P, ncol = P)),
        s = Reduce("+", lapply(partials, `[[`, "s"), init = numeric(P)))
}

# The in-memory half of gram-eigen PCA, shared by every backend that can
# accumulate the gram (parquet stores, dense DelayedMatrix): from
# G_raw = X X^T (features x features) and the per-feature sums, derive the
# means and SDs, centre and scale G, eigendecompose it and fix signs.
# Returns list(V, d, means, sds, ncp_used, pred_relerr); callers fall back
# to Halko when pred_relerr exceeds their threshold.
.gram_eigen_solve <- function(G_raw, g_sum, n_cells, ncp, center = TRUE,
    scale = FALSE) {
    P <- length(g_sum)
    # Derive the stats a dedicated pass would have read the store for.
    # `mu_true` is the actual per-gene mean and is used for σ regardless of
    # `center`, since a standard deviation is defined about the mean either way.
    nc      <- as.numeric(n_cells)
    mu_true <- g_sum / nc
    means <- if (center) mu_true else numeric(P)
    sds   <- if (scale) {
        v <- if (nc > 1) pmax(diag(G_raw) - nc * mu_true * mu_true, 0) / (nc - 1) else
            numeric(P)
        s <- sqrt(v)
        s[s <= 0] <- 1          # guard: constant genes must not divide by 0
        s
    } else rep(1, P)

    # Center: (A - 1μᵀ)ᵀ(A - 1μᵀ) = AᵀA - n·μμᵀ. Scale: divide by σσᵀ.
    G <- if (center) G_raw - nc * tcrossprod(means)
         else       G_raw
    if (scale) G <- G / tcrossprod(sds)

    # Eigendecomposition (descending)
    ei <- eigen(G, symmetric = TRUE)
    ncp_used <- min(ncp, length(ei$values))
    eigenvalues_G <- ei$values[seq_len(ncp_used)]
    V <- ei$vectors[, seq_len(ncp_used), drop = FALSE]
    eigenvalues_G[eigenvalues_G < 0] <- 0    # tiny-negative clamp
    d <- sqrt(eigenvalues_G)

    # Fallback trigger: condition-squared blowup on the trailing PCs
    eps <- .Machine$double.eps
    d1 <- d[1L]
    dk <- d[ncp_used]
    pred_relerr <- if (dk > 0) eps * (d1 / dk)^2 / 2 else Inf

    # Sign convention: largest |V[, j]| entry positive (same as Halko path)
    signs <- vapply(seq_len(ncp_used), function(j) {
        sign(V[which.max(abs(V[, j])), j])
    }, numeric(1L))
    signs[signs == 0] <- 1
    V <- sweep(V, 2L, signs, "*")
    list(V = V, d = d, means = means, sds = sds, ncp_used = ncp_used,
        pred_relerr = pred_relerr)
}

# Streaming gram-eigen core. Two passes over a materialized store:
# (1) accumulate G_raw = Σ chunkᵀchunk plus per-gene column sums, from which
# μ, σ and G = G_raw − n·μμᵀ (optionally / σσᵀ) all follow; (2) coords
# = A_c · V. AᵀA squares κ(A); when pred rel-err `ε·(d1/dk)²/2 >
# fallback_relerr`, delegate to Halko.

.stream_gram_svd <- function(pe, ncp, feats_to_use = NULL, center = TRUE,
                              scale = FALSE,
                              fallback_relerr = 0.01,
                              set_seed = TRUE, seed_number = 1234L,
                              n_oversamples = 10L, n_power_iter = 2L, ...) {
    pe <- .pe_pca_demote_chain(pe)

    # feats_to_use = NULL -> use every feature.
    hvg_idx <- if (is.null(feats_to_use)) {
        seq_along(pe@feat_ids)
    } else {
        idx <- match(feats_to_use, pe@feat_ids)
        if (anyNA(idx)) {
            bad <- feats_to_use[is.na(idx)]
            stop("[stream gram PCA] feats_to_use has IDs not in pe@feat_ids: ",
                 toString(head(bad, 5L)), call. = FALSE)
        }
        idx
    }
    P_hvg <- length(hvg_idx)
    ncp   <- as.integer(ncp)
    if (ncp >= P_hvg) {
        warning("[stream gram PCA] ncp (", ncp, ") >= n_HVG (", P_hvg,
                "), setting ncp = ", P_hvg - 1L, call. = FALSE)
        ncp <- P_hvg - 1L
    }

    # ---- Materialize: HVG-only, @post_ops baked, union collapsed ----------
    # Writes a fresh temp pestore whose value column is the normalized
    # HVG-subset triplet stream, so both passes below read it directly — no
    # per-band @post_ops apply, no per-band `%in%` HVG filter, no
    # cross-substore composition.  This is also what keeps memory flat under
    # parallelism: each worker reads the narrowed store (18M rows at Atera
    # scale) instead of re-scanning the full one (307M), where a col_id
    # predicate cannot prune row groups.  Cleaned up on function exit.
    cell_ids_final <- pe@cell_ids
    pe_narrow <- pe[hvg_idx, ]
    pe_mat_path <- tempfile("gd_pca_mat_", fileext = ".parquet")
    pe_mat <- storeWrite(
        parquetExprStore(path = pe_mat_path),
        pe_narrow
    )
    on.exit(unlink(pe_mat_path, recursive = TRUE), add = TRUE)

    # Rebuild sub_infos + related state against the materialized store.
    # pe_mat is a fresh single-store parquetExprStore with empty @ops /
    # @post_ops, so parent_ops is empty, hvg_orig is identity, and
    # scalef_vecs is empty.
    pe         <- pe_mat
    n_cells    <- as.integer(pe@n_cells)
    chunk_size <- as.integer(.exprbase_chunk_size(pe))
    hvg_idx    <- seq_len(P_hvg)          # identity on materialized axis
    post_ops   <- list()                   # baked in
    sub_infos  <- lapply(.exprbase_substores(pe), function(se) {
        sub <- se$store
        list(sub         = sub,
             offset      = as.integer(se$cell_offset),
             n_sub       = as.integer(sub@n_cells),
             hvg_orig    = seq_len(P_hvg),
             scalef_vecs = list())
    })

    # Per-substore chunk reader, on the framework verbs rather than a
    # hand-rolled query: `[` narrows the cell axis and `storeRead` does the
    # filtering, the sparse build and the @post_ops apply (the last two are
    # no-ops on the materialized store, whose ops are baked and whose gene
    # axis is already the HVG set). `[` also emits the pruning range
    # predicate, which the hand-rolled `%in%` did not.
    #
    # Returns genes x cells, so callers use `tcrossprod` / `rowSums` /
    # `crossprod(M, V)` and never materialize a `t()`. max_rows/max_cols are
    # lifted because chunk extent is set by `chunk_size` here, not by the
    # accidental-materialization guard.
    .read_chunk_sub <- function(info, sub_cs, sub_ce) {
        .pe_read_chunk_sub(info, sub_cs, sub_ce, post_ops, P_hvg)
    }

    # Pass 1 (of two): G_raw = Σ chunkᵀchunk plus the per-gene column sums,
    # accumulated in the SAME chunk visit.  There is no separate means/sds
    # pass: both are recoverable from what this pass already produces, so a
    # dedicated stats pass was a third read of the store for nothing.
    #
    #   means = Σx / n                     (the column sums below)
    #   σ²    = (diag(AᵀA) - n·μ²)/(n-1)   (the gram's own diagonal)
    #
    # This holds for `scale = TRUE` as well, which is the non-obvious part:
    # σ looks like it must be known before the gram is formed, but the raw
    # AᵀA suffices because centering and scaling are P×P algebra applied
    # afterward -- `G_std = D⁻¹(AᵀA - n·μμᵀ)D⁻¹`.  Verified against the
    # separate-stats-pass version it replaced: sds to 3.5e-14, means to
    # 1.2e-14, and singular values to 0 (scale = FALSE) / 7.5e-16 (TRUE).
    #
    # Band-parallel: n_sub splits into n_workers cell bands, each returning a
    # partial G_raw + column sums, reduced by summing — associative, so band
    # and substore boundaries don't matter.  Reading the materialized store
    # is what makes this pay: per-band arrow reads are cheap (no `%in%` HVG
    # filter, tight row-group stats), whereas the same fan-out over the
    # un-narrowed store cost 3-5 s more than serial.
    # Bands are the same range split as chunks, one size up: one band per
    # worker, then chunks within it. Same primitive, so the boundaries stay
    # identical to the hand-rolled split they replace -- which matters, because
    # each worker writes a disjoint row range derived from its band bounds.
    # Pass 2 walks the same bands whichever way pass 1 ran.
    n_workers <- .par_workers()
    info1 <- sub_infos[[1L]]
    bands <- .pe_bands(info1$n_sub, n_workers)

    gp <- .pe_gram_pass(pe, P_hvg, info1, bands, n_workers, chunk_size)
    G_raw <- gp$G
    g_sum <- gp$s

    sol <- .gram_eigen_solve(G_raw, g_sum, n_cells, ncp, center = center,
        scale = scale)
    if (sol$pred_relerr > fallback_relerr) {
        warning("[stream gram PCA] predicted rel-err on d_k = ",
            format(sol$pred_relerr, digits = 3),
            " exceeds fallback_relerr (", fallback_relerr,
            "). Delegating to streaming random SVD (Halko).",
            call. = FALSE)
        return(.stream_random_svd(
            pe = pe, k = ncp,
            n_oversamples = n_oversamples,
            n_power_iter  = n_power_iter,
            feats_to_use  = feats_to_use, center = center, scale = scale,
            set_seed = set_seed, seed_number = seed_number
        ))
    }
    V <- sol$V
    d <- sol$d
    means <- sol$means
    sds <- sol$sds
    ncp_used <- sol$ncp_used

    # Pass 2 (of two): coords = A_std · V. Absorb σ into V (V/σ, row-wise), so
    # per-chunk work is identical for scale on/off. Band-parallel on the same
    # bands as Pass 1: coords is sized to the union cell axis and each band
    # writes its own disjoint row range, so the main thread just copies the
    # partials in.
    V_use <- V / sds
    coords <- matrix(0.0, nrow = n_cells, ncol = ncp_used)
    correction <- if (center) {
        as.numeric(means %*% V_use)
    } else {
        numeric(ncp_used)
    }
    kern <- .coords_pass_kernel(pe, V_use, n_cells)
    if (!is.null(kern)) {
        coords <- if (center) sweep(kern, 2L, correction) else kern
        dimnames(coords) <- NULL
    } else {
        coords_band <- function(rng) {
            band_n <- rng[2L] - rng[1L] + 1L
            band_coords <- matrix(0.0, nrow = band_n, ncol = ncp_used)
            # Range primitive, not `.pe_windows()`: the band has already picked its
            # substore and its sub-range. `in_band` stays relative to the band's
            # own start, which is what makes the partials disjoint.
            for (w in .pe_chunk_ranges(rng[1L], rng[2L], chunk_size)) {
                M <- .read_chunk_sub(info1, w[[1L]], w[[2L]])
                chunk_n <- w[[2L]] - w[[1L]] + 1L
                in_band <- (w[[1L]] - rng[1L] + 1L):(w[[1L]] - rng[1L] + chunk_n)
                if (!is.null(M)) {
                    # M is genes × cells: crossprod(M, V) == t(M) %*% V, no t()
                    Cc <- as.matrix(Matrix::crossprod(M, V_use))
                    if (center) {
                        Cc <- Cc - matrix(correction, nrow = chunk_n,
                                           ncol = ncp_used, byrow = TRUE)
                    }
                    band_coords[in_band, ] <- Cc
                } else if (center) {
                    band_coords[in_band, ] <- -matrix(correction,
                        nrow = chunk_n, ncol = ncp_used, byrow = TRUE)
                }
            }
            list(rows = (info1$offset + rng[1L]):(info1$offset + rng[2L]),
                 band = band_coords)
        }
        coord_partials <- .pe_band_lapply(bands, coords_band, n_workers)
        for (p in coord_partials) coords[p$rows, ] <- p$band
    }

    rownames(coords) <- pe@cell_ids
    rownames(V)      <- pe@feat_ids[hvg_idx]

    eigenvalues <- d^2 / (n_cells - 1L)
    list(
        u           = coords,   # cells × k coords (= u · d in SVD notation)
        d           = d,
        v           = V,
        sdev        = sqrt(eigenvalues),
        eigenvalues = eigenvalues
    )
}
