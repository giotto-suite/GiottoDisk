#' @include stream-pca.R
NULL

# matrix-gram-pca ####
# Gram-eigen PCA for matrix-like expression that is not a parquet store:
# in-memory matrices and, the case it is for, dense DelayedArrays on disk
# such as an HDF5-backed image embedding (hundreds of thousands of cells,
# a few thousand features at most). Both passes stream blocks of cells:
#
#   pass 1: G_raw = X X^T and the per-feature sums   (features x features)
#   pass 2: coords = (X - mu)^T (V / sigma)
#
# The algebra in between is .gram_eigen_solve(), shared with the parquet
# path. Lanczos (irlba) re-reads the whole matrix on every iteration; this
# reads it twice.

# One method per matrix family. Not on GiottoClass's `allMatrix` union:
# DelayedArray joins that union only when GiottoClass loads, after this
# package's imports were resolved, so dispatch here would not see it.
.matrix_gram_method <- function(x, param, ...) {
    args <- as.list(param@param)
    args$method <- NULL
    do.call(.matrix_gram_svd, c(list(x = x), args))
}

#' @rdname reduceData
#' @export
setMethod("reduceData", signature(x = "matrix", param = "gramEigenPcaParam"),
    .matrix_gram_method)

#' @rdname reduceData
#' @export
setMethod("reduceData", signature(x = "Matrix", param = "gramEigenPcaParam"),
    .matrix_gram_method)

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "DelayedArray", param = "gramEigenPcaParam"),
    .matrix_gram_method)

# autoPcaParam on a DelayedArray (Giotto ADR 0004: the substrate registers
# its own routing). A dense on-disk matrix, such as an HDF5-backed image
# embedding, is read twice by gram-eigen where irlba reads it once per
# Lanczos iteration; taken when the gram fits the budget. Anything else
# (sparse, or too many features) gets irlba, as Giotto routes in-memory
# matrices.
# dry_run = TRUE returns the resolved param without running PCA.

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "DelayedArray", param = "autoPcaParam"),
    function(x, param, ...) {
        n_feat <- if (is.null(param$feats_to_use)) nrow(x) else
            length(param$feats_to_use)
        knobs <- as.list(param@param)
        knobs$method  <- NULL
        knobs$dry_run <- NULL
        resolved <- if (!DelayedArray::is_sparse(x) &&
                .pca_gram_fits(n_feat)) {
            do.call(gramEigenPcaParam, knobs)
        } else {
            # as Giotto routes in-memory matrices
            do.call(Giotto::pcaParam, c(list(method = "irlba"), knobs))
        }
        if (isTRUE(param$dry_run)) return(resolved)
        reduceData(x, resolved, ...)
    }
)

# cells per block: about `getOption("giottodisk.pca_block_mb", 256)` MB of
# doubles of one block, features x cells
.matrix_block_cells <- function(x) {
    mb <- getOption("giottodisk.pca_block_mb", 256)
    max(1L, as.integer(mb * 2^20 %/% (8 * max(1L, nrow(x)))))
}

.matrix_col_blocks <- function(n, block_cells) {
    starts <- seq.int(1L, n, by = block_cells)
    lapply(starts, function(s) c(s, min(n, s + block_cells - 1L)))
}

# one block of cells as a dense in-memory matrix (features x cells)
.matrix_read_cols <- function(x, rng) {
    as.matrix(x[, seq.int(rng[[1L]], rng[[2L]]), drop = FALSE])
}

.matrix_gram_svd <- function(x, ncp, feats_to_use = NULL, center = TRUE,
    scale = FALSE, fallback_relerr = 0.01, set_seed = TRUE,
    seed_number = 1234L, n_oversamples = 10L, n_power_iter = 2L, ...) {
    if (!is.null(feats_to_use)) {
        idx <- match(feats_to_use, rownames(x))
        if (anyNA(idx)) {
            stop("[gram PCA] feats_to_use has IDs not in the matrix: ",
                toString(utils::head(feats_to_use[is.na(idx)], 5L)),
                call. = FALSE)
        }
        x <- x[idx, , drop = FALSE]
    }
    P <- nrow(x)
    n <- ncol(x)
    ncp <- as.integer(ncp)
    if (ncp >= P) {
        warning("[gram PCA] ncp (", ncp, ") >= number of features (", P,
            "), setting ncp = ", P - 1L, call. = FALSE)
        ncp <- P - 1L
    }
    blocks <- .matrix_col_blocks(n, .matrix_block_cells(x))

    # pass 1
    G_raw <- matrix(0.0, P, P)
    g_sum <- numeric(P)
    for (b in blocks) {
        M <- .matrix_read_cols(x, b)
        G_raw <- G_raw + tcrossprod(M)
        g_sum <- g_sum + rowSums(M)
    }
    sol <- .gram_eigen_solve(G_raw, g_sum, n, ncp, center = center,
        scale = scale)
    if (sol$pred_relerr > fallback_relerr) {
        warning("[gram PCA] predicted rel-err on d_k = ",
            format(sol$pred_relerr, digits = 3),
            " exceeds fallback_relerr (", fallback_relerr,
            "). Delegating to random SVD.", call. = FALSE)
        return(reduceData(x, Giotto::pcaParam("random", ncp = ncp,
            center = center, scale = scale, n_oversamples = n_oversamples,
            n_power_iter = n_power_iter, set_seed = set_seed,
            seed_number = seed_number)))
    }

    # pass 2: sigma absorbed into V, the centring term subtracted per block
    V_use <- sol$V / sol$sds
    correction <- if (center) {
        as.numeric(sol$means %*% V_use)
    } else {
        numeric(sol$ncp_used)
    }
    coords <- matrix(0.0, n, sol$ncp_used)
    for (b in blocks) {
        Cc <- crossprod(.matrix_read_cols(x, b), V_use)
        if (center) Cc <- sweep(Cc, 2L, correction)
        coords[seq.int(b[[1L]], b[[2L]]), ] <- Cc
    }
    V <- sol$V
    rownames(coords) <- colnames(x)
    rownames(V) <- rownames(x)
    eigenvalues <- sol$d^2 / (n - 1L)
    list(
        u           = coords,
        d           = sol$d,
        v           = V,
        sdev        = sqrt(eigenvalues),
        eigenvalues = eigenvalues
    )
}
