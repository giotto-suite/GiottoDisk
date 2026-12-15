# adr/0028: a point kNN built per patch vs reading stored edges. Synthetic
# transcripts: clustered 2D points (cells of ~200 transcripts), k = 8.
#   N=5000000 Rscript bench/point_network_jit.R
suppressMessages({library(data.table); library(arrow)})
set.seed(1)
n <- as.integer(Sys.getenv("N", "5000000")); k <- 8L
nc <- n %/% 200L
cx <- runif(nc, 0, sqrt(nc) * 15); cy <- runif(nc, 0, sqrt(nc) * 15)
ci <- sample.int(nc, n, replace = TRUE)
pts <- data.table(x = cx[ci] + rnorm(n, 0, 3), y = cy[ci] + rnorm(n, 0, 3))
# Morton-ish order as a points store would be: sort by a coarse grid
g <- 50; pts <- pts[order(floor(y / g), floor(x / g))]
pts[, row_index := .I]
td <- tempfile("jit_"); dir.create(td)
write_parquet(pts, file.path(td, "points.parquet"))

# --- stored: build whole network once, write edges as the edge store would
t_build_all <- system.time(nn <- dbscan::kNN(as.matrix(pts[, .(x, y)]), k = k))[["elapsed"]]
edges <- data.table(from_id = rep(pts$row_index, each = k),
    to_id = pts$row_index[as.vector(t(nn$id))],
    distance = as.vector(t(nn$dist)))
edges[, weight := 1 / (1 + distance)]
setorder(edges, from_id, to_id)
write_parquet(edges, file.path(td, "edges.parquet"))
rm(nn)
bytes_edge <- file.size(file.path(td, "edges.parquet")) / nrow(edges)
bytes_pt <- file.size(file.path(td, "points.parquet")) / n

# --- one patch: a window holding ~1/16 of the points
ext <- c(range(pts$x), range(pts$y))
w <- diff(ext[1:2]) / 4; h <- diff(ext[3:4]) / 4
px <- ext[1] + w * 1.5; py <- ext[3] + h * 1.5
core <- function(d) d[x >= px & x < px + w & y >= py & y < py + h]
pq <- open_dataset(file.path(td, "points.parquet"))
ids <- core(pts)$row_index
reps <- 3L
t_read <- median(replicate(reps, system.time({
    e <- open_dataset(file.path(td, "edges.parquet")) |>
        dplyr::filter(from_id %in% ids) |> dplyr::collect()
})[["elapsed"]]))
halo <- 30  # > k-th neighbour distance for nearly every point here
t_jit <- median(replicate(reps, system.time({
    p <- pq |> dplyr::filter(x >= px - halo, x < px + w + halo,
        y >= py - halo, y < py + h + halo) |> dplyr::collect() |> as.data.table()
    nn <- dbscan::kNN(as.matrix(p[, .(x, y)]), k = k)
    inside <- p$x >= px & p$x < px + w & p$y >= py & p$y < py + h
    # exactness check: core points whose k-th neighbour is farther than the
    # distance to the halo's edge would need a larger halo
    db <- pmin(p$x - (px - halo), (px + w + halo) - p$x,
        p$y - (py - halo), (py + h + halo) - p$y)
    redo <<- sum(inside & nn$dist[, k] > db)
})[["elapsed"]]))
# exactness of the JIT patch against the whole build
p <- pq |> dplyr::filter(x >= px - halo, x < px + w + halo,
    y >= py - halo, y < py + h + halo) |> dplyr::collect() |> as.data.table()
nnp <- dbscan::kNN(as.matrix(p[, .(x, y)]), k = k)
inside <- p$x >= px & p$x < px + w & p$y >= py & p$y < py + h
jit <- data.table(from_id = rep(p$row_index[inside], each = k),
    to_id = p$row_index[as.vector(t(nnp$id[inside, ]))])
e <- open_dataset(file.path(td, "edges.parquet")) |>
    dplyr::filter(from_id %in% ids) |> dplyr::select(from_id, to_id) |>
    dplyr::collect() |> as.data.table()
same <- fsetequal(jit, e)
cat(sprintf(paste0("n=%s k=%d | whole build %.1fs | parquet bytes/edge %.1f, ",
    "bytes/point %.1f | patch %s core pts: read stored %.2fs, JIT %.2fs ",
    "(halo pts %s) | redo=%d | identical=%s\n"),
    format(n, big.mark = ","), k, t_build_all, bytes_edge, bytes_pt,
    format(length(ids), big.mark = ","), t_read, t_jit,
    format(nrow(p), big.mark = ","), redo, same))
unlink(td, recursive = TRUE)
