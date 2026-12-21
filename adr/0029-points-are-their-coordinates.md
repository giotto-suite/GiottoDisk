# 0029. A points store is its coordinates; WKB is an opt-in export column

- **Status:** Proposed
- **Date:** 2026-12-21
- **Supersedes:** —
- **Superseded by:** —

## Context

Every geometry store wrote `x_index` / `y_index` (the centroid) and a WKB `geom`
column. For points the two carry the same numbers, and the WKB is the expensive
copy:

- **Size.** 5M points, `id + x_index + y_index` with and without `geom`:
  187 → 107 MB (snappy), 145 → 83 MB (zstd). On the Atera v1 transcript store
  (3.76B points) `geom` is 9.2 of 33.4 bytes per row, the largest column.
- **terra.** `terra::vect()` on 1M points takes 0.90 s from WKB, 0.14 s from
  x/y.
- **Engines.** A predicate on a point has to build the point either way, by
  decoding WKB or by `ST_Point(x, y)`, and parquet min/max statistics on
  `x_index` / `y_index` prune row groups as well as a GeoParquet bbox does,
  since writes are Morton-sorted.
- `terra::centroids()` already read a polygon store as points from
  `x_index` / `y_index` (`use_xy_as_geom`), and the sedona view already rebuilt
  points from x/y, since sedona cannot read a one-point tile's WKB (adr/0026).
- CRS is not yet a real concept for spatial omics data (`@params$crs` is `""`).

The cost is interoperability: a parquet file with no geometry column is not
GeoParquet, so GDAL, QGIS and sedona's GeoParquet reader do not see points in it.

## Decision

Points stores write no `geom` column and no GeoParquet metadata. Every reader
builds points from `x_index` / `y_index` and ignores a `geom` column if one is on
disk. `options(giottodisk.points_wkb = TRUE)` writes `geom` again, for tools
outside the suite; the suite still never reads it.

`geom` on points is never carried over. A points store written from another
store gets no `geom` from its source; under the option its `geom` (and `geo`
metadata) is built from its own coordinates at write time, on every write path.

Points stay a `parquetGeomStore` with `@geomtype = "points"`, not a class of
their own.

## Consequences

- On points `geom` is a virtual column: callers may still name it, arrow reads
  never fetch it (even one written under the option), and the SQL engines take
  it from the base view (`.sedona_view_sql()`, `.duckdb_view_sql()`). Reading
  the WKB into memory as an attribute column, which arrow would otherwise do, is
  what this rules out.
- Stores written before this still read, and so do stores written with the
  option: `geom` is ignored on both. A points store with WKB opened from its
  path (no `@geomtype`) is still recognised from its GeoParquet metadata on
  sedona.
- Because arrow reads never see `geom`, writing a store from another drops it
  without a rule of its own; the writer only has to drop the source's `geo`
  schema metadata, which arrow carries along.
- WKB is built with `wk` (Suggests), only when the option asks for it.
- GiottoIngest's Atera zarr writer (`gi_atera_tx_cells()`) leaves `geom` out
  from builds with the `points_atera_zarr_cols` capability; an older build
  falls back to the R writer.
- No Z yet. A `z_index` column would follow the same rule, but the Morton sort
  is 2D, so it needs its own decision.

## Alternatives considered

- **A separate `parquetCoordsStore` class.** The hierarchy already varies two
  ways (single file vs union, tiled vs not), so a new class needs tiled and
  union versions, or a new virtual base. A centroid view is a points store over
  polygon files, and with one class that is just `@geomtype`; a separate class
  would need a conversion.
- **Carry an on-disk `geom` over when writing from a store.** Copies bytes the
  suite never checks against `x_index` / `y_index`, and the option would then
  mean "whatever the source had" rather than "WKB of these points".
- **Keep WKB and only speed up writing it** (GiottoDisk#110). Fixes write time;
  leaves the size and the terra read cost.
- **GeoParquet 1.1 native point encoding** (a separate x/y struct column). Keeps
  the files GeoParquet, but writes the same coordinates a second time.

## References

- `.writes_points_wkb()`, `.points_wkb()` and `.points_wkb_callback()`
  (`R/methods-storeWrite.R`); `.pgeom_xy_points()`, `.sedona_view_sql()` and
  `.duckdb_view_sql()` (`R/methods-storeRead.R`).
- Size bench layout: `id + x_index + y_index [+ geom]`, 5M uniform points,
  200k ids, arrow `write_parquet`.
