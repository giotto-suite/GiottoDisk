#' @include class-parquetExprStore.R
#' @include stream-spatialSmooth.R
NULL

# stream-localMoran ####
#
# analyzeData(parquetExprBase, localMoranParam) -- streaming local Moran's I.
#
# The statistic is Giotto's (local_moran_values()), not a re-implementation.
# It needs, per cell, the cell's values and its neighbour mean, and per
# feature, power sums over all cells:
#
#   pass 1  the power sums: featStatsParam with one group (sum .. sum4)
#   pass 2  the windows of the spatial smoothing walk (.pe_smooth_prepare,
#           smoothing = 1): each window's neighbour means (.pe_smooth_block)
#           and the window's own values, read with the same reader; the
#           statistic and its z-score per window, written with
#           .pe_write_triplets()
#
# The neighbour-mean matrix is never stored. The writer takes one output per
# walk, so the statistic and the z-score are two walks over the same windows.
# Both outputs are dense (a feature that is zero in a cell still has a value
# there): narrow the store to the features of interest first (`x[feats, ]`),
# as runLocalMoran() does. Cells without neighbours and features without
# variation hold NA, as in memory.

#' @name analyzeData-localMoranParam
#' @rdname analyzeData-localMoranParam
#' @title Streaming local Moran's I
#' @description
#' [GiottoClass::analyzeData()] method for a [Giotto::localMoranParam-class]
#' on a disk-backed expression store: local Moran's I per cell and feature
#' and its z-score, computed window by window over the spatial network with
#' Giotto's [Giotto::local_moran_values()], so the results equal the
#' in-memory method. Usually reached through [Giotto::runLocalMoran()].
#' @param x a `parquetExprBase` store, narrowed to the features to compute.
#' @param param a [Giotto::localMoranParam-class].
#' @param network the spatial network as a `parquetEdgeStore`.
#' @param ... additional arguments (none used).
#' @returns A list of two stores with the cells and features of `x`:
#'   `statistic` (local Moran's I) and `z` (its z-score).
#' @importClassesFrom Giotto localMoranParam
#' @importFrom Giotto local_moran_values
#' @importFrom GiottoClass spatialSmoothParam
#' @export
setMethod("analyzeData",
    signature(x = "parquetExprBase", param = "localMoranParam"),
    function(x, param, ..., network) {
        feat_ids <- x@feat_ids
        cell_ids <- x@cell_ids
        n <- length(cell_ids)
        sums <- analyzeData(x, methods::new("featStatsParam", param = list()),
            groups = stats::setNames(rep("all", n), cell_ids),
            stats = c("sum", "sumsq", "sum3", "sum4"))
        sums <- as.data.frame(sums)[match(feat_ids, sums$feats), ]

        prep <- .pe_smooth_prepare(x,
            spatialSmoothParam(smoothing = 1, weighted = isTRUE(param$weighted)),
            network)
        on.exit(unlink(prep$tmp, recursive = TRUE), add = TRUE)
        # per cell, in the walk's (source) order: squared normalized weights,
        # and no neighbours (smoothing = 1 keeps such a cell's own value)
        w2 <- Matrix::colSums(prep$Mo * prep$Mo)
        isolated <- Matrix::diag(prep$Mo) == 1
        variance <- param$variance %null% "conditional"

        window <- function(i) {
            w <- prep$windows[[i]]
            tgt <- w[[1L]]:w[[2L]]
            own <- .pe_lm_dense(.pe_read_chunk_sub(prep$info, w[[1L]], w[[2L]],
                list(), length(prep$src@feat_ids)), feat_ids,
                prep$src@cell_ids[tgt])
            b <- .pe_smooth_block(prep, i)
            lag <- if (is.null(b)) {
                matrix(0, length(feat_ids), length(tgt))
            } else {
                .pe_lm_dense(b$S, feat_ids, NULL, length(tgt))
            }
            lm <- local_moran_values(own, lag, sums, n = n, w2 = w2[tgt],
                isolated = isolated[tgt], variance = variance)
            list(lm = lm, vp = prep$ord[tgt])
        }
        write_part <- function(part) {
            produce <- function(i) {
                r <- window(i)
                m <- r$lm[[part]]
                keep <- which(is.na(m) | m != 0)
                if (!length(keep)) return(NULL)
                fi <- (keep - 1L) %% nrow(m) + 1L
                ci <- (keep - 1L) %/% nrow(m) + 1L
                data.table::data.table(row_id = r$vp[ci], col_id = fi,
                    value = m[keep])
            }
            .pe_write_triplets(produce, length(prep$windows), cell_ids,
                feat_ids, density = 1)
        }
        list(statistic = write_part("statistic"), z = write_part("z"))
    }
)

# A dense feature x cell matrix in `feat_ids` order from a sparse block whose
# rows are a subset of the features. Columns are matched by cell ID when
# `cells` is given (a read only has columns for cells with values), else
# taken in order (`n_cells` of them).
.pe_lm_dense <- function(M, feat_ids, cells, n_cells = length(cells)) {
    out <- matrix(0, length(feat_ids), n_cells)
    if (is.null(M) || !length(M@x)) return(out)
    T <- methods::as(M, "TsparseMatrix")
    fi <- match(rownames(M)[T@i + 1L], feat_ids)
    ci <- if (is.null(cells)) T@j + 1L else match(colnames(M)[T@j + 1L], cells)
    ok <- !is.na(fi) & !is.na(ci)
    out[cbind(fi[ok], ci[ok])] <- T@x[ok]
    out
}
