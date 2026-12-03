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
# C_w = nnls(F'F, F'X_w), and adds C_w C_w' and X_w C_w' to two small
# accumulators; after the pass F = nnls(CC', XC')', scaled, and checked for
# convergence. A last pass writes the cell coordinates. Memory: one window
# plus features x k and k x k, whatever the number of cells.
#
# The arithmetic is Giotto's (nmf_als_pass/_step/_result, nmf_nnls), the
# same as the in-memory alsNmfParam method, so both give the same
# factorization; only the order of the floating-point sums differs.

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
    nnz <- .pe_view_nnz(x)
    free <- tryCatch(.sc_free_ram(), error = function(e) NA_real_)
    if (!isTRUE(is.finite(nnz)) || !isTRUE(is.finite(free))) return(FALSE)
    factors <- (as.numeric(x@n_cells) + as.numeric(x@n_genes)) * k * 8
    nnz * bytes_per_nz + factors <= .ram_frac() * free
}

# Stored values in the current view, from the cached density (NA unknown).
.pe_view_nnz <- function(x) {
    dens <- tryCatch(.pe_view_density(x), error = function(e) NA_real_)
    dens * as.numeric(x@n_cells) * as.numeric(x@n_genes)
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
        # windows fit the memory budget, and there are at least as many as
        # workers, so parallel bands have something to share
        workers <- .pe_nmf_workers(x)
        cells <- min(.pe_window_cells(x, bytes_per_nz = 150, k = k),
            ceiling(length(cell_ids) / workers))
        windows <- .pe_windows(x, max(1L, as.integer(cells)))
        f <- Giotto::nmf_als_init(length(feat_ids), k, p$seed)
        step <- list(change = Inf)
        iter <- 0L
        while (iter < p$maxit) {
            iter <- iter + 1L
            acc <- .pe_nmf_pass(windows, f, feat_ids, cell_ids, workers)
            step <- Giotto::nmf_als_step(f, acc$CtC, acc$XC)
            f <- step$F
            if (step$change < p$tol) break
        }
        ct <- .pe_nmf_coords(windows, f, feat_ids, cell_ids, workers)
        Giotto::nmf_als_result(f, ct, feat_ids, cell_ids, p$scale, iter,
            step$change)
    }
)

# Workers for the passes: forking costs about the same every iteration, so a
# worker needs enough stored values to win it back (a few million, measured
# on 500-gene stores of 50k and 200k cells).
.pe_nmf_workers <- function(x, min_nnz = 2.5e6) {
    workers <- .par_workers()
    if (workers <= 1L) return(1L)
    nnz <- .pe_view_nnz(x)
    if (!isTRUE(is.finite(nnz))) return(workers)
    as.integer(max(1L, min(workers, floor(nnz / min_nnz))))
}

# One window of the store as features x cells, with the positions of its
# rows and columns in the whole store (a window drops empty rows/columns).
.pe_nmf_read_window <- function(d, feat_ids, cell_ids) {
    m <- storeRead(.pe_window_store(d), output = "dgcmatrix",
        max_rows = Inf, max_cols = Inf)
    if (!length(m@x)) return(NULL)
    pos <- d$offset + (d$cs:d$ce)
    list(m = m, rows = match(rownames(m), feat_ids),
        cols = pos[match(colnames(m), cell_ids[pos])])
}

# One ALS pass: summed C C' and X C' over all windows, in parallel bands.
.pe_nmf_pass <- function(windows, f, feat_ids, cell_ids, workers = 1L) {
    g <- crossprod(f)
    k <- ncol(f)
    parts <- .pe_band_lapply(windows, function(d) {
        w <- .pe_nmf_read_window(d, feat_ids, cell_ids)
        if (is.null(w)) return(NULL)
        res <- Giotto::nmf_als_pass(f[w$rows, , drop = FALSE], w$m, G = g)
        list(CtC = res$CtC, XC = res$XC, rows = w$rows)
    }, n_workers = workers)
    ctc <- matrix(0, k, k)
    xc <- matrix(0, length(feat_ids), k)
    for (pt in parts) {
        if (is.null(pt)) next
        ctc <- ctc + pt$CtC
        xc[pt$rows, ] <- xc[pt$rows, ] + pt$XC
    }
    list(CtC = ctc, XC = xc)
}

# The last pass: every cell's coefficients given the final loadings, cells x k
# (cells with no counts stay 0).
.pe_nmf_coords <- function(windows, f, feat_ids, cell_ids,
    workers = 1L) {
    g <- crossprod(f)
    parts <- .pe_band_lapply(windows, function(d) {
        w <- .pe_nmf_read_window(d, feat_ids, cell_ids)
        if (is.null(w)) return(NULL)
        res <- Giotto::nmf_als_pass(f[w$rows, , drop = FALSE], w$m, G = g)
        list(C = res$C, cols = w$cols)
    }, n_workers = workers)
    ct <- matrix(0, length(cell_ids), ncol(f))
    for (pt in parts) {
        if (is.null(pt)) next
        ct[pt$cols, ] <- t(pt$C)
    }
    ct
}
