# 0028. Point networks are built per patch when read, never stored

- **Status:** Proposed
- **Date:** 2026-12-15
- **Supersedes:** —
- **Superseded by:** —

## Context

`parquetEdgeStore` keeps a second dataset beside its edges, a node file
mapping each `int_id` to a `node_id`. It is there for scale: a network over
10⁹ transcripts cannot hold its node IDs as an R character vector. Cell
networks can, as `parquetExprStore` holds `@cell_ids` in a slot. The file can
also carry per-node metadata, but no writer passes any (`node_meta` is never
set), and the only reader resolves IDs.

No point network is stored today. GiottoClass's
`createSpatialFeaturesKNNnetwork()` builds a kNN over a whole points layer in
memory into `giottoPoints@networks`, and nothing reads the result.

A points store is already laid out for local reads: tiled under
`tile_index=<n>/`, Morton-sorted within each tile, and a point is keyed by
`(source_id, tile_index, row_index)`. A spatial network's edges stay within a
bounded distance, so one patch of points plus a margin gives the exact edges
of the patch's own points. A kNN or sNN over a reduction has no such bound.

Measured on 5 M synthetic clustered transcripts, k = 8, one patch of 316 k
points (`bench/point_network_jit.R`):

| | |
|---|---|
| stored edges on disk | 19.1 bytes per edge, 153 per point; the points take 21 |
| read the patch's stored edges | 0.13 s |
| build the patch from points and a margin | 0.56 s, reading 22% more points |
| patch build against the whole network | identical edges |

At 10⁹ transcripts the stored network would be about 150 GB beside a 21 GB
points store, and a full single-threaded pass over it about 7 minutes of
reads against about 30 minutes of building.

## Decision

- A network over points is not stored. It is a recipe, its `networkParam`
  and the key of the points, and it is built when read, one patch at a time:
  read the patch and a margin, build, keep the edges of the patch's own
  points. A point whose farthest neighbour lies past the margin is rebuilt
  with a wider one, so every patch is exact.
- Its edges name points by the points store's key, `(tile_index,
  row_index)`, never through an ID file.
- `parquetEdgeStore` holds cell networks only. Its node IDs move into the
  store, as `parquetExprStore` keeps `@cell_ids`.
- Node attributes are values computed with the network, such as a kNN's
  distance to its k-th neighbour or a patch's core flag. They are fixed with
  the edges, so they are written once beside them, keyed by `int_id` under
  the same `source_id`, and read only when asked for. Annotations of the
  cells, which people revise, stay in cell metadata and are joined by ID
  where an analysis needs them.

## Consequences

- A point network costs nothing on disk, and a read costs about four times a
  stored read. The trade is disk for time: worth it while a point network is
  read rarely, against a store seven times the size of the points.
- An analysis that needs the whole graph at once, such as connected
  components, community detection or a global statistic, cannot run patch by
  patch. An additive one streams over the patches. The rest need a network
  written on request, which keys points the same way and still needs no ID
  file.
- A patch must give the same edges every time it is built: points are built
  in key order, so kNN ties break the same way.
- A kNN's margin is not known in advance. It is checked per patch and widened
  where a point's k-th neighbour lies past it. A Delaunay network is checked
  the same way, against each triangle's circumcircle.
- Node attributes are never edited. A network with other attributes is
  another network, as one with other edges would be. An attribute computed
  later from an existing network, such as degree or communities, would be
  added as a file of further columns beside the first, not by rewriting it;
  until that exists it means writing a new store.
- Combining cell networks across stores becomes a copy of
  `unionParquetExprStore`: each store keeps its own `int_id`s and resolves
  them through its own IDs, told apart by the `source_id` partition.
- Where the recipe lives on the object, and how `createNetwork()` with a
  points key returns it, is GiottoClass's call. This record settles only that
  GiottoDisk does not store point networks.
- Revisit if a consumer needs repeated whole-graph passes over a point
  network and rebuilding dominates its cost.

## Alternatives considered

- **Store point networks in `parquetEdgeStore`.** Reads are four times
  faster, at seven times the points' size on disk, and the node file exists
  only for them.
- **Keep the node file for every network.** A second dataset per store and a
  join on every read, for IDs the object already holds.
- **IDs only, refusing vertex attributes.** Simpler, but a graph store that
  drops what it is given is incomplete, and the old node file was already
  write-only: it took metadata and never returned it.
- **Node attributes in cell metadata.** They describe the network, not the
  cell: two networks over the same cells have different k-th neighbour
  distances, and cell metadata is the table people edit.
- **Cache built patches.** It brings back the storage and goes stale when the
  points change. A consumer that rereads one patch can hold it itself;
  `storeRead()` holds no state between calls.
- **Build the whole network in memory**, as `createSpatialFeaturesKNNnetwork()`
  does. It does not reach 10⁹ points.

## References

- `R/class-parquetEdgeStore.R`: the node file and its only reader,
  `.edge_nodes()`.
- GiottoClass `R/giotto_structures.R`: `createSpatialFeaturesKNNnetwork()`.
- adr/0001 (no positional row index): the point key is `(tile_index,
  row_index)`, a join key, not an offset.
- `bench/point_network_jit.R`: the measurement above (`N=` sets the point
  count).
