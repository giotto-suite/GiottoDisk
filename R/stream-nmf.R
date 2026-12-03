#' @include pkg_imports.R class-parquetExprStore.R utils-pestore-ops.R
NULL

# stream-nmf ####
# Streaming non-negative matrix factorization of an expression store
# (features x cells) for Giotto's nmfParam family:
#
#   reduceData(parquetExprBase, alsNmfParam)  -> list(coords, loadings, d, ...)
#   reduceData(parquetExprBase, autoNmfParam)   -> rcppml if the store fits
#                                                  the memory budget, else als
#   reduceData(parquetExprBase, rcppmlNmfParam) -> reads the store, RcppML
#
# Alternating least squares, one pass over cell windows per iteration. With
# feature loadings F (features x k), each window X_w gets its coefficients
# C_w (RcppML::project), and adds C_w C_w' and X_w C_w' to two small
# accumulators; after the pass F = nnls(CC', XC')' (RcppML::nnls), scaled,
# and checked for convergence. A last pass writes the cell coordinates.
# Memory: one window plus features x k and k x k, whatever the number of
# cells. Windows run one after the other: RcppML already uses every core for
# each window's solve.
#
# The arithmetic is Giotto's (nmf_als_pass/_step/_result), the same as the
# in-memory alsNmfParam method, so both give the same factorization; only
# the order of the floating-point sums differs.

#' @rdname reduceData
#' @importClassesFrom Giotto nmfParam alsNmfParam autoNmfParam rcppmlNmfParam
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "autoNmfParam"),
    function(x, param, ...) {
        method <- if (.pe_nmf_fits_memory(x, param$k)) "rcppml" else "als"
        knobs <- as.list(param@param)
        knobs$method <- NULL
        knobs$dry_run <- NULL
        resolved <- do.call(Giotto::nmfParam, c(list(method = method), knobs))
        if (isTRUE(param$dry_run)) return(resolved)
        # within the budget, so read without the explicit-read warning
        if (method == "rcppml") {
            x <- storeRead(x, output = "dgcmatrix", max_rows = Inf,
                max_cols = Inf)
        }
        reduceData(x, resolved, ...)
    }
)

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "rcppmlNmfParam"),
    function(x, param, ...) {
        reduceData(methods::as(x, "dgCMatrix"), param, ...)
    }
)

# Whether RcppML on the store read into memory fits the memory budget
# (`giottodisk.chunk_ram_frac` of free RAM). The read into a dgCMatrix peaks
# at about 80 bytes per stored value, above what RcppML then holds (the
# matrix, a transposed copy, the factors); the factors are added for wide k.
# Unknown free RAM or density: stream.
.pe_nmf_fits_memory <- function(x, k, bytes_per_nz = 80) {
    dens <- tryCatch(.pe_view_density(x), error = function(e) NA_real_)
    nnz <- dens * as.numeric(x@n_cells) * as.numeric(x@n_genes)
    free <- tryCatch(.sc_free_ram(), error = function(e) NA_real_)
    if (!isTRUE(is.finite(nnz)) || !isTRUE(is.finite(free))) return(FALSE)
    factors <- (as.numeric(x@n_cells) + as.numeric(x@n_genes)) * k * 8
    nnz * bytes_per_nz + factors <= .ram_frac() * free
}

#' @rdname reduceData
#' @export
setMethod("reduceData",
    signature(x = "parquetExprBase", param = "alsNmfParam"),
    function(x, param, ...) {
        p <- param@param
        feat_ids <- x@feat_ids
        cell_ids <- x@cell_ids
        k <- min(p$k, length(feat_ids), length(cell_ids))
        windows <- .pe_windows(x, .pe_window_cells(x, bytes_per_nz = 150,
            k = k))
        f <- Giotto::nmf_als_init(length(feat_ids), k, p$seed)
        step <- list(change = Inf)
        iter <- 0L
        while (iter < p$maxit) {
            iter <- iter + 1L
            acc <- .pe_nmf_pass(windows, f, feat_ids)
            step <- Giotto::nmf_als_step(f, acc$CtC, acc$XC)
            f <- step$F
            if (step$change < p$tol) break
        }
        ct <- .pe_nmf_coords(windows, f, feat_ids, cell_ids)
        Giotto::nmf_als_result(f, ct, feat_ids, cell_ids, p$scale, iter,
            step$change)
    }
)

# One window of the store as features x cells, with the positions of its
# rows and columns in the whole store (a window drops empty rows/columns).
.pe_nmf_read_window <- function(d, feat_ids, cell_ids = NULL) {
    m <- storeRead(.pe_window_store(d), output = "dgcmatrix",
        max_rows = Inf, max_cols = Inf)
    if (!length(m@x)) return(NULL)
    cols <- if (!is.null(cell_ids)) {
        pos <- d$offset + (d$cs:d$ce)
        pos[match(colnames(m), cell_ids[pos])]
    }
    list(m = m, rows = match(rownames(m), feat_ids), cols = cols)
}

# One ALS pass: summed C C' and X C' over all windows.
.pe_nmf_pass <- function(windows, f, feat_ids) {
    ctc <- matrix(0, ncol(f), ncol(f))
    xc <- matrix(0, length(feat_ids), ncol(f))
    for (d in windows) {
        w <- .pe_nmf_read_window(d, feat_ids, NULL)
        if (is.null(w)) next
        res <- Giotto::nmf_als_pass(f[w$rows, , drop = FALSE], w$m)
        ctc <- ctc + res$CtC
        xc[w$rows, ] <- xc[w$rows, ] + res$XC
    }
    list(CtC = ctc, XC = xc)
}

# The last pass: every cell's coefficients given the final loadings, cells x k
# (cells with no counts stay 0).
.pe_nmf_coords <- function(windows, f, feat_ids, cell_ids) {
    ct <- matrix(0, length(cell_ids), ncol(f))
    for (d in windows) {
        w <- .pe_nmf_read_window(d, feat_ids, cell_ids)
        if (is.null(w)) next
        ct[w$cols, ] <- t(Giotto::nmf_als_pass(f[w$rows, , drop = FALSE],
            w$m)$C)
    }
    ct
}
