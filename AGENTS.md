# GiottoDisk

Disk-backed data storage and processing for the Giotto spatial omics suite.
Provides lazy/query-based access to tabular and spatial data in Apache Parquet format.

## Documentation map

This file is the entry point for code work — navigation, constraints,
invariants, dispatch patterns. Architectural rationale and user-facing
walkthroughs live in `vignettes/articles/`:

| Doc | Role |
|---|---|
| `AGENTS.md` (this file) | Code navigation, constraints, invariants. Read first when modifying code. |
| `vignettes/articles/design.Rmd` | Architectural rationale: class hierarchy, lazy op system, transform back-projection, manifest design, extent tracking, scale targets. |
| `vignettes/articles/gsource.Rmd` | `gDirSource` walkthrough (the directory-backed `gsource` — the only backend currently shipped): source verbs (`sourceWrite`/`sourceContains`/`sourceAdopt`/`sourcePrune`), snapshot lifecycle, deployment patterns. |
| `vignettes/articles/roadmap.Rmd` | Public-facing direction. Headline items: `parquetMutableStore`, partition hardlink utility, `gSdataSource`. |
| `vignettes/articles/parquetEdgeStore.Rmd` | Edge-store (graph) specifics. |
| `vignettes/expression_windows.Rmd` | **Installed vignette** (`vignette("expression_windows")`) — the two options, which passes window and when, what forces a window, and why it has to be the cell axis. The reference for windowing; `?storeChunkInfo` carries the options, adr/0011 the decision and the spill comparison. |
| `adr/` | Architecture Decision Records: why a choice was made, what was rejected, what it costs. Dated and immutable — read when you are about to change a decision, not to learn current behaviour. |
| `bench/` | Re-runnable regression benchmark (see *Benchmarks* below). Not part of the package — Rbuildignored, results gitignored. |
| `NEWS.md` | User-visible changes per version. Add an entry when you change behaviour, an argument, or an export. |
| `DESCRIPTION` `Remotes:` | Authoritative upstream branch pins. See *Upstream branch pins* below for why each one exists. |

When in doubt, search AGENTS.md first; for deeper "why" follow the
pointers to the relevant vignette. If a decision looks arbitrary and you
are tempted to undo it, check `adr/` before doing so — the alternatives
were often already tried. Write a new ADR when you make a call a future
reader could reasonably reverse, especially one backed by a measurement;
format, criteria and the numbering convention are in `adr/README.md`.
Each ADR carries a code pointer, which is the intended discovery path —
you should meet the relevant ADR by following it from the code.

## Upstream branch pins

GiottoDisk builds against **development branches** of the suite. `Remotes:` in
`DESCRIPTION` is the authoritative, machine-enforced list; this section is the
*why*, and the exit criterion for each pin.

| Package | Branch | Required because | Drop the pin when |
|---|---|---|---|
| `GiottoClass` | `dev` | `analyzeData`, `reduceData`, `filterData` generics (all in `NAMESPACE` imports) and `labelProportionsParam` (`R/stream-labelProportions.R`) are not on `main` yet, as are `cellStatsParam` / `featStatsParam` (moved down from Giotto in 0.7.4). Floored at `>= 0.7.27`, which exports `extract_bin_overlap()` (`R/methods-aggregate.R` runs it on bin tiles) and gives `giottoBinPoints` the bin geometry slots `.binpoints_disk()` fills; `>= 0.7.28` for `objUID()`, which `snapshotSave()` records per snapshot. | `main` catches up. |
| `Giotto` | `dev` | The whole param layer dispatched on: `pcaParam` / `autoPcaParam` / `randomPcaParam` / `irlbaPcaParam` / `exactPcaParam`, `varParam`, `covLoessParam`, `covGroupsParam`, `scranMarkersParam`, `logNormParam`, `filterParam`, `smotifParam`, `localAutoCorParam` (with `local_autocor_values()`, `R/stream-localAutoCor.R`), `nmfParam` / `alsNmfParam` / `autoNmfParam` / `rcppmlNmfParam` (with `nmf_als_*()`, `R/stream-nmf.R`). Also the `backend =` argument on `importStereoSeq()` / `createGiottoStereoSeqObjectBin()` / `createGiottoStereoSeqObjectCell()`, which `tests/testthat/test-stereoseq-gef.R` calls — its `skip_if_not_installed("Giotto")` skips on an absent Giotto but *errors* on one predating that argument. Floored at `>= 4.3.10` in `Imports:` for the NMF family and its ALS helpers (`R/stream-nmf.R`), added in 4.3.10; before that, `>= 4.3.9` was for `localAutoCorParam` and `local_autocor_values()` (`R/stream-localAutoCor.R`); an earlier floor, `>= 4.3.1`, was for `smotifParam`, which `R/stream-motif.R` dispatches on: the motif layer landed after `gsource` reached 4.3.0, so a 4.3.0 install may lack it, and loading then fails with an S4 import error rather than a version message. (The floor also covers the `AteraReader` class `R/convenience-atera.R` subclasses, added in 4.2.4, which fails the same way.) | `main` catches up. |
| `GiottoUtils` | `dev` | Suite convention; `dev` carries everything used. | `main` catches up. |
| `tilework` | default | Hard `Imports:` dependency, `drieslab/tilework`, not on CRAN. | it ships to CRAN. |

One trap worth knowing:

- `gramEigenPcaParam` looks upstream but is **GiottoDisk-owned** (`R/pca-param.R`).
  Do not go looking for it in Giotto.

Not dependencies, so not pinned: `GiottoVisuals` (not imported; arrives via
Giotto), `GiottoData` (one `skip_if_not_installed()` test — worth adding to
`Suggests:` if more tests come to need it). No branch of any package with gmulti,
`@mapping`, `giottoView`, or `giottoSpace` work is required.

**Keeping this current:** when a pin's exit criterion is met, change
`DESCRIPTION` `Remotes:` and this table in the same commit, and add a `NEWS.md`
entry — a loosened build requirement is user-visible. When you add an import
that only exists on a non-default upstream branch, add the symbol to the
"Required because" cell rather than starting a new row.

## Package Structure

```
R/
  AllGenerics.R          # S4 generic definitions
  pkg_imports.R          # roxygen import/export package-level tags
  zzz.R                  # .onLoad / .onAttach hooks
  class-dataStore.R      # fileStore, queryableStore, h5ArrayStore, etc.
  class-parquetStore.R   # parquetBase / parquetGeomBase virtuals; parquetStore /
                         # parquetGeomStore / parquetGeomTileStore; union variants
  class-parquetExprStore.R  # parquetExprStore, unionParquetExprStore (long-format
                            # expression: row_id, col_id, value, source_id)
  class-parquetEdgeStore.R  # parquetEdgeStore (graph edges) + edgeInput hierarchy
  class-fileInputs.R     # exprInput, mtxInput, tenxH5Input, cellbinGefInput, etc.
  h5ad.R                 # AnnData .h5ad inputs: h5adInput, h5adEdgeInput (obsp ->
                         # parquetEdgeStore); see "Importers vs inputs"
  class-gsource.R        # gsource, gDirSource
  methods-accessors.R    # [,j] indexing, [i, on] join, colnames, nrow, dim, ext, window
  methods-ops.R          # subset, rowSample, head, tail, unique, crop, window<-; .ptabular_apply_op()
  methods-transforms.R   # affine, spin, rescale, shear, spatShift, t, flip; transform helpers
  methods-spatRelate.R   # spat_relate op + engine dispatch (sedona/duckdb/terra)
  methods-storeRead.R    # storeRead + .pstore_to_sedona / .pstore_to_duckdb /
                         # .pgstore_to_spatial; shared SQL builders
  methods-storeWrite.R   # storeWrite methods
  methods-storeInspect.R # storeExists, storePaths methods
  methods-store_nostate.R # store-state strip for read-only checks
  methods-combine.R      # rbind2 methods (parquet + union variants)
  methods-show.R         # show methods
  methods-specialCols.R  # specialCols — columns enforced on disk per store type
  methods-expanse.R      # expanse() / centroid extraction
  methods-plot.R         # plot methods (parquetGeomBase)
  methods-aggregate.R    # calculateOverlap, overlapToMatrix, overlapPointDisk class
  methods-rasterize.R    # terra::rasterize, terra::centroids for parquetGeomBase
  methods-resolveSubobject.R  # parquetCoordinator view/space resolution: resolveKeep
                              # (the surviving set as a lazy arrow plan,
                              # .surviving_ids_query) + resolveRecipe leaf methods that
                              # queue it as one id_filter; .find_store_with_cols
  methods-giotto.R       # createGiottoPoints, createGiottoPolygon for parquetGeomBase
  methods-parquetExprStore.R  # subset / union / storeWrite / generic dispatch
                              # for parquetExprStore
  methods-fileInputs.R   # readers for the *Input file-input types
  methods-sourceWrite.R  # sourceWrite (allocate uid → write → register)
  methods-sourceAdopt.R  # sourceContains, sourceAdopt
  methods-fingerprint.R  # fingerprint_data() for stores (objManifest). Every
                         #   slot is hashed except .FP_SKIP_SLOTS: a new cache
                         #   or location slot must be added there
  methods-sourcePrune.R  # sourcePrune
  methods-sourceSchema.R # sourceSchema, sourceUpdate, schema check + upgrades
  methods-snapshotSave.R # snapshotSave (giottosave snapshot lifecycle)
  methods-snapshotLoad.R # snapshotLoad
  methods-snapshotDelete.R # snapshotDelete
  methods-snapshotSidecars.R # manifest.json / history.ndjson / snapshot.json
                         #   per snapshot; objManifest / objHistory methods
                         #   for gDirSource; snapshotInfo, snapshotMetadata
  stream-filter.R        # filterData(parquetExprStore, ...)
  stream-normalize.R     # processData(parquetExprStore, libraryNormParam/logNormParam)
  stream-markers.R       # analyzeData(parquetExprBase, markersParam) pairwise markers
  stream-pca.R           # reduceData(parquetExprStore, randomPcaParam)
  methods-analyzeData.R  # analyzeData: cellStatsParam/featStatsParam (QC, and
                         #   grouped feature stats), covLoessParam/covGroupsParam,
                         #   varParam (HVF). Absorbed the old stream-qc.R and
                         #   stream-hvf.R; both are gone.
  stream-labelProportions.R # analyzeData(parquetEdgeStore, labelProportionsParam)
  convenience-cosmx.R    # CosMx import convenience
  convenience-stereoseq.R # Stereo-seq import convenience
  convenience-xenium.R   # Xenium import convenience
  convenience-atera.R    # Atera import convenience: standalone reader
                         #   (not a Xenium subclass); reuses the shared 10x
                         #   loaders where data type and reading match
  convenience-visiumhd.R # Visium HD import convenience (binned +
                         #   segmented; several bins into one object)
  reader-shared.R        # technology-agnostic reader pieces:
                         #   parent-unit metadata
  zarr-source.R          # zarr v2 source layer: in-place .zarr.zip reads
                         #   (seek-based, STORED entries only) + dir trees;
                         #   .zarr_blosc_decompress() is the SINGLE call
                         #   site of Rarr:::.decompress_chunk
  zarr-array.R           # .zarr_array (range reads) + .zarr_chunk_reader
  zarr-xenium-workers.R  # zarr -> 10x-schema parquet workers
                         #   (cells / boundaries / transcripts)
  zarr-detect.R          # detectZarrLayout(): per-archive layout detection
  zarr-convert.R         # xeniumZarrToParquet() + .zarr_ensure_parquet()
                         #   fingerprint-keyed conversion cache
  zarr-tx-store.R        # Atera v6 transcripts -> parquetGeomTileStore
                         #   directly (tenxZarrTxInput)
  zarr-matrix.R          # Atera v6 CSR matrix input (tenxZarrCsrInput)
  utils.R                # .dplyr_nrow, .dump_tempfile, .move_path, etc.
  utils-arrow.R          # .arrow_sample_max_rows, .dplyr_ext, .dplyr_crop, etc.
  utils-spatial.R        # affine half-plane helpers, AABB, etc.
  utils-parquetExprStore.R # .pestore_* helpers (LUT remap, finalize, etc.)
  tilework.R             # tile plan integration
```

## Class Hierarchy

```
dataStore (VIRTUAL)
└── fileStore                         # path + read_fun + uid + params
    └── queryableStore                # dplyr-queryable fileStore
        └── parquetStore              # extends c("queryableStore", "parquetBase")
            └── parquetGeomStore      # extends c("parquetStore", "parquetGeomBase")
                └── parquetGeomTileStore  # adds @tiles (tilePlan) + @tile_filter (integer) slots
        └── parquetExprStore          # long-format triplet expression
                                      # (row_id, col_id, value, source_id)
        └── parquetEdgeStore          # cell-network edges; node IDs in @node_ids
            └── unionParquetEdgeStore # members' int IDs laid end to end

parquetBase (VIRTUAL)                 # @fields, @ops — shared by parquet + union
parquetGeomBase (VIRTUAL)             # @window, @crop, @geomtype

unionParquetStore                     # extends "parquetBase" — multi-store union
└── unionParquetGeomStore             # extends c("unionParquetStore", "parquetGeomBase")

unionParquetExprStore                 # multi-store union of parquetExprStores
```

`parquetBase` is used for shared dispatch (colnames, [,j], subset, rowSample, nrow, show ops)
without traversing the fileStore chain. Methods on `parquetBase` must be self-contained
and never use `callNextMethod` — storeRead is NOT defined on parquetBase for this reason.

## Standard Column Schema

Enforced via `specialCols()`:
- `parquetBase`: `row_index`, `source_id`
- `parquetGeomBase`: `x_index`, `y_index`, `geom` (WKB), `tile_index`. Points
  stores have no `geom` on disk (see below).

Special cols are hidden from `colnames()` but available in queries; injected and dropped
during materialization as needed.

`row_index`: intrinsic row ordering within a source. Points are numbered as written, after
  the Morton sort, so each tile's `row_index` is a 1..n run (delta-encoded by GiottoIngest);
  polygons keep their arrival numbering.
`source_id`: stable sort key across rbind/union stores — hive partition (`source_id=<uid>/`)
`x_index`, `y_index`: float centroid coordinates for fast spatial extent filtering
`geom`: WKB geometry column (GeoParquet spec). Polygons only by default: a points
  store *is* its `x_index`/`y_index`, and `geom` is written for points only under
  `options(giottodisk.points_wkb = TRUE)`, for outside tools — built from the coordinates
  on every write (never copied from a source store) and never read back (adr/0029). On
  points `geom` is a virtual column: it is in `.pstore_effective_schema()` (so `[, j]`
  accepts it), `.pstore_lazy_fields()` drops it from every arrow projection -- including
  the read-everything case -- so an on-disk WKB is never read into memory, and SQL
  projections take it from the view.
`tile_index`: tile membership — hive partition (`tile_index=<n>/`). Flat `parquetGeomStore`
  writes use `tile_index=000` so joins always work on a uniform `(tile_index, row_index)` key.

## Key Design Decisions

### Importers vs inputs: raw technology output only
`import*Disk()` readers read a spatial technology's raw output (Xenium,
CosMx, MERSCOPE, Visium, Stereo-seq, Atera). Objects processed in another
ecosystem -- AnnData `.h5ad`, Seurat, SCE, SpatialData -- are interoperability
and belong to GiottoConnect's mapping engine (one adapter + mapping per
ecosystem). GiottoDisk's part is the file-format **inputs** that stream a
matrix or graph into a store (`h5adInput`, `h5adEdgeInput`, like
`tenxH5Input`), which the engine calls when it builds a backed object.

Decoding obs/var, obsm and uns, and assembling the object, is GiottoConnect's
AnnData adapter (`anndataToGiotto()`); do not add AnnData loaders here.

### No row indexing
Positional row indexing not supported — parquet is not row-addressable, and a 2B-row index
costs ~16GB. Use `subset()` for value-based filtering, `rowSample()` for downsampling.

### nrow() returns numeric (double)
Handles counts up to 2^53. Arrow COUNT(*) returns int64 → `as.numeric()` converts cleanly.
Always queries via COUNT(*) — no caching.

### Bounded passes over expression values window the CELL axis
Every streaming pass over a `parquetExprBase` — the statistic accumulators, the
PCA passes, the `storeWrite` bake — takes its windows from `.pe_windows()` /
`.pe_chunk_ranges()` (`R/utils-pestore-ops.R`). Do not hand-roll the walk.

The axis is not a free choice. Stores are written cell-major
(`setorder(row_id, col_id)`) — each file sorted, files covering disjoint cell
ranges, by both parquet → parquet write paths (the lazy one windows and sorts
per window, adr/0018) — so a contiguous cell range is the gapless case in
`.pe_axis_pred()` and lowers to a `row_id` range predicate that prunes parquet
row groups. Windowing the **feature** axis prunes nothing — every batch rescans
the store in full, and the cost is linear in batch count rather than in features
per batch. If a new statistic seems to want feature batching, it wants a cell
window instead.

Every importer writes that layout: each part file covers one ascending range of
cells. A source stored gene-major is reordered before it is written — the
cellbin GEF reader reads the cell-major `cellExp`, the bin GEF reader spills to
y-stripes (adr/0017). A new input must do the same.

Windows are exact rather than approximate only because the accumulators are
additive over cells. A statistic that is not — anything needing a global order
along the gene axis, e.g. a rank or a median — cannot be windowed this way.
Its streaming path is the per-feature value histogram (`.pe_value_hist()`),
which is additive; the order statistic is solved on the histogram, exact up to
the bin width (adr/0020).

**Windowing is not opt-in, and `giottodisk.chunk_size` does not switch it on.**
There is no chunked mode and no unchunked mode. The window loop always runs; a
budget that covers the view simply yields one window, which is one plan over the
whole store. The option *pins* the window — an escape hatch for a constrained
machine and for tests that need to force several — and pinning it large restores
the single-plan shape but also removes the memory bound. Do not document or
present it as a performance dial: it changes a bound, not a mode.

The consequence to know: window count is derived from free RAM at call time, so
it is not part of any output contract. Reassociating an additive fold is exact
for integer accumulators (`nnz`) but not for float ones — measured 2-3 ULP on
grouped statistics across window counts (`.pe_fold_partial`). So a windowed
float statistic is **tolerance-reproducible, not bitwise-reproducible**, even on
one machine. Never build a bitwise hash or snapshot test on one.

Windowing and folding are **not** the same set, and conflating them is the easy
mistake. Several passes window — both PCA flavours, both `storeWrite()` paths
(the bake and the lazy-chain write), and both accumulator paths. Only the two
accumulator paths *fold*, and only folding reassociates, so only folding is
exposed to the ULP note above. PCA and the writes put each window into a slice
nothing else touches, so they have no partials to combine and stay bitwise
reproducible. With GiottoKernels installed, pass 1 sums per-thread Gram
partials, so it is bitwise reproducible for a fixed thread count, not across
counts — the same property the R bands already had across worker counts; pass 2
builds each cell's row in one thread and is bitwise reproducible at any count.

Of the two that fold, one is `by_cell` (grouped statistics) and the other is any
statistic whose chain landed on `@post_ops`. In the current pipeline only the
first arises, because normalization lowers to `@ops` — which is what keeps
ungrouped statistics, including the variance feature selection ranks on, on the
single-plan branch. Traced with the window pinned small: 0 windows for
normalization and for ungrouped statistics on a lowerable chain; windows for
grouped statistics, for ungrouped-with-`@post_ops`, for both PCA paths and for
the bake. Grouped statistics are also downstream of clustering, so nothing
propagates into kNN / Leiden / UMAP.

That line moves if an op ever lands on `@post_ops` (the stubbed `add`, or a
z-score/scale op). A post-op chain is a different computation anyway, so its
*values* are expected to differ — the thing to notice is structural: the
ungrouped accumulator would become windowed, which makes HVG variance
window-count dependent, and HVG selection is a discrete top-N cut **upstream**
of PCA. That is the one route by which a last-bit difference could become a
visibly different clustering. If you add such an op, check HVG selection
stability across window counts before assuming it does not matter.

### Edge statistics: one contract, statistics upstream
`analyzeData(parquetExprBase, edgeStatsParam, network = <parquetEdgeStore>,
groups =)` returns GiottoClass's edge-statistics contract; Giotto computes
Moran's I, Geary's C and binSpect from it (adr/0020). Do not compute a test
statistic here — add a sum to the contract instead. The pieces are generic:
`.edge_symmetrise`, `.edge_self_loops`, `.edge_vertex_lookup`,
`.edge_join_vertex`, `.edge_degree`, `.edge_view_pairs`, `.edge_to_cell_map`,
`.edge_group_tables` (`R/utils-edge.R`) and `.pe_edge_products` (the one
expression x edge kernel). Network nodes match cells by ID, never by
`int_id == row_id`. Only edges with both ends in the view count.

### Lazy ops via @ops slot
Operations recorded lazily as a list of steps. User-facing op types:
`filter`, `head`, `tail`, `sample`, `distinct`, `join`, `spat_relate`. Applied
in order at `storeRead()` time. `arrange` deferred to `.pstore_to_tibble()` to
avoid breaking sample/count ops.

`crop` and `window` are NOT ops — they use dedicated slots on `parquetGeomBase`.

Most ops are arrow-evaluable via `.ptabular_apply_op()` (filter / head / tail / sample /
distinct / join / id_filter). Two ops route through specialized handlers:

- **`spat_relate`** is engine-evaluated (sedona / duckdb / terra) — see
  *spat_relate op + engine dispatch* below. `.pbase_storeread_processing()`
  intercepts spat_relate ops in the op loop and calls `.spat_relate_narrow()`,
  which returns an arrow Table of surviving ids; arrow then `semi_join`s the
  main query. Never reaches `.ptabular_apply_op`.
- **`id_filter`** is an internal op type created ephemerally by the spat_relate
  narrow path to cache surviving ids across chained spat_relate ops. Has both
  an arrow handler (`.ptabular_apply_op` "id_filter" → `semi_join`) and a SQL handler
  (`.pstore_sql_inner` "id_filter" → correlated `EXISTS` subquery).

`@post_ops` holds R-level post-materialization ops with no Arrow equivalent.
Currently one type: `"transform"` (affine2d).

`crop()`/`window<-` may inject a `"filter"` half-plane op into `@ops` when
rotation/shear is pending — a plain Arrow filter op injected by
`.pgeom_resolve_extent()`, not a post-op.

### Lazy spatial transforms (`@post_ops` `"transform"` type on `parquetGeomBase`)

`affine(store, affine2d)` records the transform lazily; `.apply_post_ops()`
applies it at `storeRead(output = "tibble"/"terra"/"sf")`. `output = "query"`
is unaffected. Composition auto-collapses to one `affine2d`; convention is
pre-multiply, as GiottoClass stores it (`xy_out = xy_in %*% t(A) + t`). When a transform is pending,
`crop()`/`window<-` back-project the query extent through the inverse affine
into intrinsic space and inject a half-plane filter op for rotation/shear.

Helpers: `.pgeom_pending_transform`, `.affine_halfplane_expr`, `.apply_post_ops`
(in `utils-spatial.R` / `methods-transforms.R`). See **design.Rmd:
Spatial Transforms are Post-Ops** for the affine composition convention,
`@anchor` semantics, and the full back-projection algorithm.

### @crop vs @window (parquetGeomBase)
- `@crop`: permanent composable spatial subset (numeric(4): xmin, xmax, ymin, ymax)
- `@window`: temporary spatial filter (same format, numeric(0) = unset)
- `storeRead` uses `.pstore_active_extent()`: window takes priority over crop
- `show()` display priority: `ext(x, exact = FALSE)` — fast metadata path, no scan

### ext() semantics and fast path

Three helpers, picked by `exact` and call site:

- `ext(x, exact = TRUE)` (default) — **scans** with all Arrow-phase filters
  applied. `.dplyr_ext` for no-transform; `.dplyr_ext_affine` for pending
  transform (scans affine-projected coords).
- `ext(x, exact = FALSE)` — no scan; returns `.pgeom_ext_estimate` (tightest
  metadata bound from `@crop`/`disk_extent` ∩ `@window`, projected through
  any pending affine). `show()` uses this.
- `.pgeom_ext_intrinsic(x)` — internal helper that always live-scans
  intrinsic (on-disk) space, ignoring any pending transform. Used by
  `crop()`, `window<-`, `affine()` where intrinsic bounds are required.

See **design.Rmd: Spatial Extent Tracking** for the layered cache /
runtime / live-query rationale and edge cases.

### Spatial param provenance (`@params` on `parquetGeomBase`)

| Field | Set where | Consumed where |
|-------|-----------|----------------|
| `@params$disk_extent` | `storeWrite(,SpatVector)` → `ext(data)`; tile stores → tile plan bounds | GeoParquet `bbox` metadata; `show()` fast path |
| `@params$crs` | `storeWrite(,SpatVector)` → `terra::crs(data)`; tile stores → propagated from first written tile | `as.terra`/`as.sf` output; GeoParquet metadata |
| `@params$max_poly_radius` | `storeWrite(,SpatVector)` polygons → `sqrt(max_expanse/pi)`; tile stores → max over tiles | `calculateOverlap` `pad_y` |
| `@params$use_xy_as_geom` | `terra::centroids()` → `TRUE` | `.pgeom_xy_points()` — makes a polygon store read as points |

`@geomtype` slot — set by: `storeWrite(,SpatVector)`, `storeWrite(TileStore,*)` from `type` param,
`storeWrite(,parquetGeomStore)` (copied), `terra::centroids()` (forced `"points"`),
`initialize()` (`"points"` when unset and no `geom` on disk — only points lack it).
Consumed by: `.pgeom_xy_points()`, GeoParquet metadata, `show()`.

### @datatype — on-disk type overrides

`@datatype` is a named list mapping column names to R type strings (`"character"`, `"raw"`,
`"integer"`, etc.). Intended as a mechanism for callers to signal that certain columns need
to be read as a different Arrow type than what is physically in the file — e.g. when a
writer uses a type that Arrow R cannot execute compute kernels on. Callers set `@datatype`
manually before calling `initialize()`. The storeRead hook that applies the override schema
is not yet wired; see roadmap.

### storeRead shared implementation
`parquetStore::storeRead` and `unionParquetStore::storeRead` share post-dataset logic via
`.pbase_storeread_processing()`, splitting after `atab` is obtained.

### terra output: WKB direct path
`output = "terra"` uses `terra::vect(as.list(geom_col))` directly — avoids sf intermediate
(~6x faster at scale). `output = "sf"` still routes through sf.

### Points are their coordinates (`.pgeom_xy_points()`)
A store reads as points when `@geomtype == "points"`, when `use_xy_as_geom` is set
(`terra::centroids()`), or when `@geomtype` is unset and there is no `geom` on disk. Every
reader then builds geometry from `x_index`/`y_index` and ignores any `geom` column:
terra/sf/vertex_dt in R, the terra `spatRelate` engine, and the SQL engines, whose base
views gain `ST_Point(x_index, y_index) AS geom` (`.sedona_view_sql()`,
`.duckdb_view_sql()`). That view is what lets `ST_<pred>(geom, …)`, `ST_Affine(geom, …)`
and the overlap join run unchanged.

### storeRead field injection: `.pstore_fields_requested` + `.pstore_lazy_fields`
Dispatch chain changes `output` to `"query"` via `callNextMethod`, so special column
injection must happen at the **topmost** level before the first `callNextMethod`.

- `.pstore_fields_requested(store, fields)` — resolves user fields; no-ops if already expanded
- `.pstore_lazy_fields(store, fields, output)` — expands to include required special cols;
  returns `NULL` if `fields = NULL` (fetch all)
- Required injections: `x_index`/`y_index` always (geom stores); `tile_index` (tileStore);
  `source_id`/`row_index` for materialized outputs; `geom` for `"terra"`/`"sf"`
  (not for points)

### [i, on] join op
`x[y, on = c(...)]` records a join against `y` (`parquetBase`) as a `"join"` op
in `x@ops`. `x` drives the result; `y` provides columns.

- `on`: named character vector — names are `x` columns, values are `y` columns
- `nomatch` follows data.table convention: default (or `NA`) = left join (preserve
  `x`, NA fill on miss); `NULL` = inner (drop unmatched). Any other value errors.
  Stored as `"inner"`/`"left"` strings — `NULL` is lost in R lists.
- `rbind2`/`storeWrite` blocked while join pending

### spat_relate op + engine dispatch
`spatRelate(x, y, relation, engine = NULL)` records a `"spat_relate"` op carrying
the predicate (`"intersects"`/`"within"`/etc.), the query geometry (as `y_wkt` or
`y_store`), and an optional per-call `engine`. The op is evaluated at
`storeRead()` time by one of three engines:

- **`sedona`** — DataFusion via `{sedonadb}`; emits `ST_<pred>(geom, ...)` SQL.
- **`duckdb`** — DuckDB spatial extension via `{duckdb}` + `{dbplyr}`; same SQL
  shape, no SRID (DuckDB has no CRS concept).
- **`terra`** — deps-free fallback. Tile stores stream per-tile via
  `tilework::tileApply`; non-tile stores materialize the trim and run
  `terra::relate`.

Engine selection precedence: per-call `engine` arg > option
`giottodisk.spatial_query_engine` > `"auto"` (sedona > duckdb > terra). When
"auto" falls through to terra, `rlang::inform` fires once per session.

**Narrow path** (`.spat_relate_narrow`): builds a trim store of ops *before* this
spat_relate (any earlier spat_relate ops swapped for internal `id_filter` ops
carrying cached surviving ids), runs the engine to collect surviving
`(source_id, row_index[, tile_index])` as an arrow Table, then `semi_join`s the
main arrow query — arrow stays lazy past the spatial step.

**`id_filter` is an internal op type** (`.ptabular_apply_op` "id_filter" + `.pstore_sql_inner`
"id_filter") used only inside the trim store during narrow eval; never reaches
the user's `@ops`. SQL form is a correlated `EXISTS` subquery against a temp
view registered from the cached id arrow Table — DataFusion doesn't support
tuple-IN subqueries.

### subset() NSE
Uses `rlang::enquo()`. `.inline_local_vars()` walks AST inlining non-column symbols.
When calling `subset()` programmatically (e.g. from within `mapply`), S4 dispatch may
fall through to `base::subset.default` — append to `@ops` directly instead:
```r
store@ops <- c(store@ops, list(list(type = "filter", expr = my_call)))
```

### GeoParquet metadata
`.arrow_meta_add_geoparquet()` attaches GeoParquet-compliant `"geo"` metadata. Uses
`store@params$disk_extent` as bounding box, `store@params$crs %||% ""` for CRS.
A points store written without `geom` gets none (it strips any passed in).
Tiled stores write the top-level extent to each tile file (intentional — files are internal).

### Sedona CRS: a planar engineering frame, set at read time
Files of a store with no CRS say `crs: null`. The sedona base view
(`.sedona_view_sql()`) puts every such store in `.SEDONA_PLANAR_CRS`, a PROJJSON
engineering CRS, and a store with a CRS in its own: `ST_SetCrs(geom, …)` for polygons,
`ST_Point(x_index, y_index, …)` for points (the 3-arg form — `ST_SetCrs(ST_Point())`
fails to plan over multi-file scans). Whether a store has a CRS comes from
`.pgeom_store_crs()` (`@params$crs`, else the files' GeoParquet `crs`), never from
asking sedona. Query geometries copy it via `ST_Crs(geom)`; geometry built inside a join
takes the constant from `.sedona_crs_sql()`. Do not write the planar CRS into files, and
do not make it per-row: a constant on both sides is what keeps the overlap a spatial
join rather than a nested loop. adr/0026.

## Output Formats

**`storeRead` holds no engine-side state between calls.** Its job is to derive
a scan from the store's own state — `@ops`, the subset slots, `fields` — and
hand back a lazy handle. The engine is a executor, not an orchestrator: any
view or table `storeRead` creates belongs to that one call, and nothing in the
signature lets a caller name, address, or carry one across calls. `conn` is the
sole exception, and only because the caller already owns it.

This is why there is no parameter for the intermediate scan view, and why one
should not be added. A consumer that wants a prepared table it modifies
iteratively — a coordinator caching a narrowed scan, say — owns that itself
against a connection it controls, as a contained optimization inside that
consumer. Pushing it into `storeRead` would make every reader a participant in
somebody else's session lifetime.

- `"query"`: Arrow lazy dataset (default)
- `"tibble"`: collected data.table, arranged by source_id/tile_index/row_index
- `"duckdb"`: lazy `tbl_dbi` over a duckdb `TEMP VIEW` of the parquet dataset.
  Native compile path via `.pstore_to_duckdb` — `read_parquet` SQL over hive
  discovery on each store root (`.pstore_hive_base_sql`), `@ops` translated to
  WHERE/SELECT/LIMIT/EXISTS, spatial
  extension's `ST_*` for any pending transforms or spat_relate ops. User-
  supplied connection honoured via `duckdb_params$conn`; otherwise an
  ephemeral in-memory connection is created and kept alive by the returned
  `tbl_dbi`.
- `"sedona"`: lazy `sedonadb_dataframe` (DataFusion via sedonadb >= 0.4) —
  same shape as duckdb path: one scan per store root over hive discovery,
  never a per-tile UNION ALL (it overflows DataFusion's planner stack at a few
  hundred tiles), `@ops` translated, `ST_*` for
  spatial. Built by `.pstore_to_sedona`. Shares the @ops translation
  builder `.pstore_sql_inner` with the duckdb path.

### `"duckdb"` on expression stores
`parquetExprStore` / `unionParquetExprStore` compile via `.pestore_to_duckdb`,
not `.pstore_to_duckdb`, and the two work differently on purpose.

The tabular path emits SQL text because its ops have no form both engines
accept, which costs it a second implementation of the op registry — that is why
its SQL side drops `join` / `tail` / `sample` with a warning and flattens op
order. An expression store's subset predicates and op chain are already dplyr,
and dplyr lowers to Acero and dbplyr alike, so `.pestore_to_duckdb` only swaps
the carrier: it builds a `tbl_dbi` over `read_parquet` and then runs the *same*
`.pe_apply_axis_pred()` / `.pe_apply_ops()` as the arrow path. `"query"` and
`"duckdb"` therefore return the same values by construction.

Consequences worth knowing:
- Writing a new op means one dplyr branch in `.pe_apply_op`, serving both
  carriers. Reach for a carrier test only where an engine cannot accept the
  other's data (`.pe_payload_carrier` is the sole case).
- `log1p` is unusable — DuckDB has no such function and dbplyr does not
  translate it. `.op_transform_log` uses `log(value + 1)`.
- Axis membership sets above
  `getOption("giottodisk.duckdb_in_subquery_threshold")` (1000) are registered
  and semi/anti-joined rather than inlined as a literal `IN` list.
- `.arrow_to_duckdb` is no longer reachable from the expression stores.
- `"terra"`: SpatVector (`parquetGeomBase` only)
- `"sf"`: sf object (`parquetGeomBase` only)

`omit_internals = TRUE` (default): strips `row_index`/`source_id` from materialized output.

`tile_idx` on `storeRead(parquetGeomTileStore)`: explicit tile partition filter (integer vector).
When `tile_idx = NULL`, falls through to `@tile_filter` if non-empty. Explicit `tile_idx`
always takes precedence.

`@tile_filter` on `parquetGeomTileStore`: set by `crop()` to the indices of tiles whose
padded bounds intersect `@crop` (computed via `tilework::intersect(x@tiles, ext(x@crop))`).
Applied as an Arrow hive-partition filter at `storeRead` time — eliminates irrelevant tile
directories before any row-level filtering. Overwritten (not accumulated) on each `crop()`
call; `integer(0L)` means no tile pruning. For rotated crops the tile set may be slightly
over-inclusive (AABB overestimate); exact filtering is handled by the half-plane op in `@ops`.

## GiottoClass Integration

### Remapping IDs
IDs in a store's files are never rewritten. `remapIDs()` queues an
`id_prefix` (namespace) or `id_rename` op on the ID column; a store with no
op chain (the overlap carrier) keeps them in `@params$prefix_cols` /
`@params$rename_cols`. Ops before them match the stored IDs, ops after them
the changed ones. Code that reads the files directly (the duckdb overlap
aggregation) maps its IDs back with `.stored_ids()`. Stores that keep IDs in
memory (`@cell_ids`, `@feat_ids`, `@node_ids`) are rewritten instead.

### as.data.frame / as.terra
`as.data.frame(parquetBase)` → `storeRead(output = "tibble")` → `as.data.frame()`.
`as.data.frame(parquetGeomBase, geom = "XY")` → tibble with `x`/`y` centroid columns (points only).
`as.terra(parquetGeomBase)` → `storeRead(output = "terra")`.

### unique / as.vector
`unique(parquetBase)` records a `"distinct"` lazy op on `@ops` (deduplicates by all user
columns at read time, ignoring special cols). Compose with `[, j]` for column-scoped distinct.

`as.vector(parquetBase)` materializes a single-column store as `list(col = c(...))` — matches
base R's `as.vector()` on a data.frame, keeping pipelines interchangeable with in-memory objects.
Errors if more than one column is selected.

```r
unique(x[, "feat_ID"]) |> as.vector()  # list(feat_ID = c(...))
```

### createGiottoPoints / createGiottoPolygon
Store is placed directly in the `spatVector` slot (`ANY`) — nothing materialized.
`unique_ID_cache` populated via single Arrow `DISTINCT` query at construction (avoids broken
behavior when GiottoClass code calls `featIDs()`/`spatIDs()`).

`createGiottoPoints` supports `split_keyword`: IDs matched via `grepl` on the cached IDs,
each split gets a lazily filtered store via direct `@ops` append. Cache reused for both
grepl matching and per-split caching — no extra file reads.

`feat_ID_colname` / `poly_ID_colname` default to `"feat_ID"` / `"poly_ID"`. No rename applied.

### terra::rasterize (parquetGeomStore)
Bins points into raster cells using `x_index`/`y_index` — no geometry materialization.
Aggregation (`"count"`, `"sum"`, `"mean"`, `"min"`, `"max"`) in Arrow; only summary table
pulled into R. Returns `SpatRaster` with template extent and CRS.

### terra::centroids (parquetGeomBase)
Sets `@geomtype = "points"` and `@params$use_xy_as_geom = TRUE`. No data read or rewritten.
The result is a points store over the polygon files (see *Points are their coordinates*).

## gsource / Project Directory System

`gDirSource` manages a project directory with vault, manifest, and snapshot
lifecycle. See `vignettes/articles/gsource.Rmd` for the user-facing walkthrough
of the verbs (`sourceWrite`/`sourceContains`/`sourceAdopt`/`sourcePrune`,
`snapshotSave`/`snapshotLoad`/`snapshotDelete`) and deployment patterns;
`vignettes/articles/design.Rmd` "Project Management" for architectural
rationale (manifest design, dump lifecycle, multi-analysis guarantees).

```
<project_dir>/
  registry/<n>/        # registry, one folder per version (highest current, two kept)
  giottodir.json       # stub: schema version only
  artifacts/<uid>/...  # vault
  _pending/            # queued registry edits, one folder per edit
  _tmp/                # temp files and folders before they are renamed in
  giottosave/<name>.<id>/  # one folder per snapshot; folder name = tag
    gobject.RDS            # the object (or gobject.qs2); removed on delete
    manifest.json          # what it holds (giotto snapshots only)
    history.ndjson         # how it was produced (giotto snapshots only)
    snapshot.json          # what the save records: creator, session, object,
                           #   parents, keep, description, labels (adr/0024);
                           #   deleted_at once deleted (adr/0025)
```

Manifest access: `src["uid"]`, `src["uid", "field"]`, `src[, "field"]`,
`as.data.frame(src)`. Reads fold pending edits into the next registry version
(adr/0023): commit = rename a complete folder onto `registry/<top+1>`, which
fails if another writer got there first (a folder holding a file is never
replaced, adr/0027); the loser re-reads and retries. No lock.

### Implementation constraints (for code work)

- **`sourceContains` dispatch**: uid-based for `fileStore`; path-prefix
  for `SpatRaster`; path-prefix over `@file_path` (`.img_source_file()`)
  for `giottoLargeImage`; all-substores for union; path-prefix over
  `.im_leaf_dirs(x)` for `IterableMatrix` (ANY fallback).
- **`sourceAdopt` dispatch**: `fileStore` preserves `@uid` + moves
  files; `SpatRaster` fresh uid (`file.copy` on-disk, COG write
  in-memory, error on a VRT source); `giottoLargeImage` copies
  `@file_path` then `reconnect()`s (no `@file_path`: adopts the raster;
  a `.vrt` `@file_path` outside the vault errors); union delegates per substore;
  `IterableMatrix` walks leaves via `.im_map_leaves(x, f)`.
- **Images: `@file_path` is the image, never `terra::sources()`.** A
  JPEG-2000 image is read through a VRT under `tempdir()` (GiottoClass
  adr/0005), so `sources()` names a pointer, not the image. Image code that
  copies, tags or tests containment goes through `.img_source_file()`
  (`@file_path`; the raster's file only when there is none), and
  `snapshotSave()` adopts the `giottoLargeImage`, never its raster. A VRT
  in the vault is already broken: redo the image, do not repair around it.
- **External-path guard**: adoption only proceeds for dump-resident
  paths or when `giottodisk.adopt_external = TRUE`.
- **Session cache** (`.adopt_session_map`): records old → new path per
  leaf within one `snapshotSave` so shared leaves (`raw`/`normalized`
  with same `@dir`) only move once. Reset at the start of each
  `snapshotSave` via `.adopt_session_reset()`.
- **Vault-resident unregistered**: when `setArtifactDumpDir(src)` is
  active, artifacts land in the vault directly. `sourceAdopt` extracts
  uid via `basename(dirname(path))`, checks `src[uid]`, writes the
  manifest entry if missing — no file movement.
- **`snapshotSave` lifecycle**: session-reset → mint the tag
  (`<name>.<id>`, new every save) → adopt external images / matrices /
  stores, tagging what they adopt → queue tags for every referenced vault
  artifact (uid for stores, hash for BPCells/HDF5, vault path for images) →
  set `@versions$snapshot` to the new tag, the old value(s) being `parents` →
  write via a staging folder (object, manifest, history, `snapshot.json`) →
  drop older snapshots of the name. Tags are queued before the folder
  appears. Deleting or dropping a snapshot removes only its object file
  (`.gdsrc_snapshot_remove_object`), never the folder: a folder without an
  object is not a snapshot, so its tag protects nothing and `sourcePrune`
  drops it, while children keep a parent that exists. See design.Rmd
  "Snapshots and tags".
- **Schema version** (`methods-sourceSchema.R`): manifest writes, vault
  allocation and the snapshot verbs refuse a project outside
  `[.GDSRC_SCHEMA_MIN, .GDSRC_SCHEMA_VERSION]`. Only `sourceUpdate()` raises
  the stamped version. A layout change bumps `.GDSRC_SCHEMA_VERSION` and adds
  an entry to `.GDSRC_SCHEMA_UPGRADES`.
- **Registry edits** (`.gdsrc_json_edit`): only `create` (fields written
  once) and `add` (into `giottosave` / `depends`). An artifact must mean the
  same thing to every snapshot referencing it, so records are fixed for
  users: no public setter, ever; a replace operation, if one is ever needed,
  is internal bookkeeping invisible to snapshots (adr/0023). Never write a field after
  creation, and never queue a full tag list: both break the order- and
  replay-independence commits rely on. One file per edit, never reused.
  There is no `[<-` on purpose (R reads it as "replace"); tag through
  `.gdsrc_json_add_tags()`. Do not add one back.
- **Commits** go through `.gdsrc_registry_update(p, step)`: `step(reg,
  edits)` returns the content to commit, and the loop owns retries, backoff
  and read-only projects. Do not write a second loop. It commits above
  `reg$top`, the highest version on disk when the content was read. Treat
  only a read *error* as an unreadable version, never a warning: basing a
  commit on the version below drops the newest's edits.
- **Registry I/O** goes only through `.gdsrc_store_list/read/create/delete`
  (keys relative to the project), the seam a remote backend replaces. No
  `list.files()` / `file.exists()` / `unlink()` on registry or `_pending`
  records elsewhere. Locally a key is a folder holding `record.json`; never
  empty one in place (a rename onto an empty folder succeeds), which is why
  `.gdsrc_store_delete` renames it into `_tmp/` first (adr/0027).
- **`sourcePrune`**: removes untagged artifacts; protection transitive
  via BFS over `depends`. Commits first, deletes vault folders after, drops
  dead tags. A snapshot deleted within the grace period (`grace =`,
  `giottodisk.grace`, 24 h) counts as live, and its tags stay
  (adr/0025): `.gdsrc_snapshot_remove_object` records `deleted_at` before
  removing the object, so every deletion goes through it. Returns a table
  (`dry_run = TRUE` commits and deletes nothing). Not safe while another
  process saves (by discipline).

### Tiled geometry write planning
`storeWrite(parquetGeomTileStore)` uses `tilework::quadtreePlan()`. `dry_run = TRUE` plots
layout and returns `freeTilePlan` for reuse. Auto-threshold via `.auto_threshold(n, type)`.

### parquetGeomStore params
- `.pgeom_max_poly_radius`: max polygon radius for `pad_y` in `calculateOverlap`
- `.gdsrc_allocate_artifact_dir(p, uid, create)`: returns **named** character (name = uid)
- `.move_path(from, to)`: `file.rename` with cross-device fallback

## calculateOverlap / overlapToMatrix

### overlapPointDisk class
Inherits `overlapInfo`. Wraps overlap `parquetStore` with metadata:
- `poly_id_col`, `feat_id_col`: column names for polygon/feature IDs
- `spat_ids`, `feat_ids`: full ID universes (Arrow `DISTINCT` at `calculateOverlap` time)
  — ensures zero-overlap rows/cols appear in the output matrix
- `poly_uids`, `feat_uids`: UID(s) of the polygon and feature source stores captured at
  `calculateOverlap` time — provenance tracking; also intended for future `depends` BFS
  walk in `sourcePrune` (not yet wired). Use `storeUID(overlap)` to access as a named list.

`storeUID()` dispatch:
- `fileStore` → `store@uid` (single string)
- `unionParquetStore` → character vector, one per substore
- `overlapPointDisk` → `list(poly = ..., feat = ...)` named list of UID vectors

### Unified overlap result schema
Every engine produces a `queryableStore` (`.overlap_store()`) over parquet
files, not a `parquetStore` (adr/0019):
- `poly_ID`, `feat_ID` (character) — polygon and feature IDs, always these
  names whatever the input columns were called
- `keep_cols` (optional) — extra columns from point store
- `count` (if present in point store)
- `pt_tile_index`, `pt_row_index` — join keys back to point store

A row is keyed by `(pt_tile_index, pt_row_index, poly_ID)`. There is no
`row_index`: do not add one (a global `row_number()` serialises the DuckDB
join). A run with no hits still writes one zero-row file.

### calculateOverlap dispatches
- `(parquetGeomStore, parquetGeomTileStore)`: `tileApply` with `pad_y` padding
- `(parquetGeomStore, parquetGeomStore)`: `quadtreePlan` + `tileApply`

Both are the `engine = "terra"` paths. `engine = "duckdb"` / `"sedona"` take
`.calculate_overlap_sql()` from either signature: one `ST_Intersects` join over
the two stores' `storeRead()` scans, so pending ops on either store apply.
All paths return `overlapPointDisk`.

`engine = NULL` resolves through `.resolve_overlap_engine()`, which wraps the
spat_relate resolver (`.resolve_spatial_engine()`: per-call > option
`giottodisk.spatial_query_engine` > auto sedona > duckdb > terra). One extra
rule: under auto, any terra tiling arg supplied picks terra, since the SQL
engines ignore those args.

### overlapToMatrix
The ID universes (`@feat_ids` / `@spat_ids`, or `all_feat_ids` / `all_cell_ids`)
define the matrix axes, sorted via `GiottoUtils::mixedsort()` when `sort = TRUE`.
Overlap rows are **inner**-joined onto them, so IDs with no overlaps keep empty
rows/columns and rows outside them are dropped — narrowing the universes is how
an overlap is subset.

`overlapPointDisk` method, `engine` (`.resolve_matrix_engine()`): `NULL` takes
duckdb when installed and `store_type = "parquetExpr"`, else arrow; an explicit
`"duckdb"` with another `store_type` errors. duckdb is
`.overlap_to_pestore_duckdb()`, one query (integer LUT joins, `GROUP BY`,
`ORDER BY row_id, col_id`, `COPY` to one file). sedona was measured for this
step and left out (Atera: 40 s, 32-36 GB vs duckdb 7 s, 10-11 GB). arrow goes
to the `queryableStore` method below: string→int LUTs joined onto raw batches
*before* aggregation — aggregating strings first leaves dangling utf8_view
buffers at scale.

**Destination branches on `store_type`** (default: `getOption("giotto.gdsrc_sparsematrix_format", "parquetExpr")`):
- `"bpcells"` / `"hdf5"`: COO → `.write_overlap_mtx()` (streamed Matrix Market) →
  `.mtx_to_store()` → BPCells or HDF5Array.
- `"parquetexpr"`: COO → `.coo_to_parquetexpr()` directly. Transmutes
  `(i, j, n)` → `(col_id, row_id, value)`, arranges by `row_id` for row-group skipping,
  streams record batches to a `parquetExprStore` — **no MTX intermediate, no dgCMatrix
  materialization**.

## Binned-grid readers (Visium HD / Stereo-seq)

Both give one object shape: bin spat_units named as the in-memory readers
name them (`bin008`, `bin100`, `cell`), `rna`/`raw` expression in a
`parquetExprStore`, `raw` spatlocs, and the finest bins (2 um / bin1) as the
in-memory `giottoBinPoints` -- GiottoClass keeps it in memory on a backed
object, since it has no disk representation yet.

- Readers subclass the Giotto reader and override only what goes to disk.
  Polygons keep the inherited in-memory loader; drop its terra centroids and
  attach it to the backed object, whose setter writes it to the vault.
- A multi-unit `create_gobject()` loops per-unit readers into one `gobject`;
  it does not merge objects. The unit hierarchy is cell metadata
  (`.add_parent_units`, `R/reader-shared.R`): one column per parent unit,
  kept only where the relation is one-to-one. Visium HD reads it from
  `barcode_mappings.parquet`; Stereo-seq derives it from bin coordinates,
  which SAW writes as multiples of N for binN.
- The disk `create_gobject()` accepts every argument of the parent's, so the
  Giotto `createGiotto*Object*()` wrappers can call either.

## More than one expression feature type (CosMx RNA + protein)

- **GiottoClass does not check that a second feature type has the object's
  cells, nor their order**: the cells come from the first expression set,
  and a protein store with extra, missing or reordered cells is accepted
  silently. A reader that loads several modalities matches the cell ids
  itself (`@helpers$match_cells()`, `keep_cells = "intersect"`) and puts every
  feature type in one order before `setGiotto()` (on a `parquetExprStore`
  the reorder is a `cell_idx` view, not a rewrite).
- Vendor metadata that reuses one modality's column names for another
  (CosMx protein: `nCount_RNA` = protein intensity total) is renamed and set
  on its own feat_type, never merged by name.
- `fovs` filters while reading, on every input. The `cosmxscan` route filters
  each chunk in R (`storeRead(cosmxScanInput)`) and renumbers the kept rows.
  The polygon CSV is line-filtered in file order into a temporary CSV before
  the conversion (an arrow filter would reorder rows and scatter vertices).
  The `tx_file` conversion cache (`.cosmx_ensure_parquet()`) keys a FOV
  subset with its FOVs, so it converts only those, unless a whole-file
  conversion is already cached.
- Decimal matrices do not stay on `cosmxscan` (integer-only):
  `.cosmx_values_are_integer()` checks the first data row; when an automatic
  choice of `cosmxscan` meets a decimal further down, the reader falls back
  to `csvWideInput`. A matrix with interior columns to drop (`Channel-*`)
  takes `csvWideInput` directly.

## Zarr input (Xenium / Atera)

The disk readers accept zarr-only output directories (Atera ships zarr
only). Detection lives upstream in Giotto's `.xenium_detect_paths`
(filetype `"zarr"`, plus automatic fallback when nothing else matches);
GiottoDisk owns the reading. Invariants:

- **Converter output is unfiltered and unflipped 10x-schema parquet.**
  qv filtering and the y flip stay lazy in the readers' `read_fun`s, so
  the conversion cache is parameter-independent and comparable
  column-for-column against 10x-shipped parquet.
- **Boundary conversion writes a SINGLE parquet file in cell order.**
  The polygon ingest locks vertex order via its `row_index` intermediate;
  a multi-file dataset does not guarantee scan order.
- **`transcript_id` packs `(2^16 + fov_index)` in the high 32 bits and
  the within-FOV decode counter in the low 32 bits** (verified against
  shipped parquet). Feature names and instrument FOV names come from the
  transcripts root `.zattrs` (`gene_names`, `fov_names`) with
  gene_panel.json / synthetic `FOV%03d` as fallbacks.
- **Expression never materializes an intermediate**: `tenxZarrInput`
  (an `exprInput`) streams cell-ordered `(row_id, col_id, value)` batches
  into the universal `storeWrite(parquetExprStore, exprInput)` consumer.
  The zarr matrix is CSC by FEATURE, so the iterator reorders: two-pass
  cell-major placement when buffers fit the chunk-sizing budget, bounded
  per-cell-block rescans otherwise (rescans over spill, cf. adr/0011;
  forced when nnz > int32).
- **Conversion cache**: `<artifact dump>/zarr_cache/<fingerprint>/` where
  the fingerprint digests (path, size, mtime, layout version, converter
  version — `.zarr_fingerprint`). One archive = one fingerprint; the
  cells archive converts cellmeta + both boundary sets in one pass.
- **`Rarr:::.decompress_chunk` is an internal API**, wrapped exactly once
  (`.zarr_blosc_decompress`), existence-checked at `.zarr_open()` time.
  Rarr and zip live in Suggests.
- `.zarr.zip` entries must be STORED (zip method 0) — the seek-based
  reader refuses deflated entries; unzip the archive instead. All layout
  assumptions sit behind `.zarr_layout_specs` / `.zarr_detect_product()`,
  one layout id per archive; zarr v3 and unknown structures fail loudly
  there.
- **Two layouts.** `xenium-zarr-v1` (Xenium: `grids/0` transcript tiles,
  CSC-by-feature `cell_features`) and `atera-zarr-v6` (Atera v1: `grid/<i,j>`
  cells of `grid_size` microns, gene-sorted, with per-row `cell_id` and
  `overlaps_nucleus`; AnnData CSR-by-cell matrix). The cells archive is the
  same in both. v6 adds `f2`, `i8` and vlen-utf8 decoding.
- **Atera v6 transcripts skip the conversion cache**: `tenxZarrTxInput` +
  `storeWrite(parquetGeomTileStore, tenxZarrTxInput)` (`R/zarr-tx-store.R`)
  write tile partitions directly, one worker per grid cell. Each cell is
  cut into s x s tiles by x/y quantiles of a location sample, s from its row
  count and `.auto_threshold()`. qv filter and y flip are applied at write,
  as the reader's `read_fun` does. `row_index` stays contiguous per tile;
  the plan's metadata must carry a `tile` column or `crop()` cannot prune.
  Workers, window and buffer come from the ingest budget
  (`.atera_tx_sizes()`, `.ingest_budget()`), using the measured per-worker
  cost in `.atera_tx_mem` -- re-measure it if the kernel changes.
- **Atera v6 expression** is `tenxZarrCsrInput` (from `tenxZarrInput()`):
  already cell-major, streamed in cell windows with no reorder.
- **`AteraDiskReader` is standalone**, not a `XeniumDiskReader`: own path
  detection by exact file name (`.atera_detect_paths`; the folder also holds
  `binned_transcripts`, `csc_cell_feature_matrix` and `panel_config.json`,
  which it does not read), pixel size from `experiment.spatial`, own
  `create_gobject`. It reuses a lower-level loader only where the data type
  and its reading are the same as Xenium's: `.tenx_poly_disk` (cells
  archive), `.tenx_expression_disk`, `.tx_points_out`, and Giotto's 10x
  cells / OME-TIFF image readers.

## Metadata

Cell/feature metadata is currently stored as in-memory `data.table`. This is sufficient
for typical cell metadata sizes (up to ~1M cells × many cols). At transcript/feature scale
(~50M rows) it becomes heavier but remains workable.

## Roadmap

High-level public-facing direction is in `vignettes/articles/roadmap.Rmd`. Headline items:

- **`parquetMutableStore`**: disk-backed metadata with main file + named sidecar files per
  column group. Sidecars joined lazily on `[, col]`; consolidated at `snapshotSave()`.
  Join key: `(source_id, row_index)` — stable for the lifetime of the main file.
- **Partition hardlink utility**: creates hardlinks to existing parquet files under a new
  hive partition layout (e.g. `sample_id=s1/`) without copying data. Enables partition
  pushdown for logical groupings (e.g. per-sample blanket ops) added after initial write.
- **`gSdataSource` (SpatialData adapter)**: read-only adapter over a published sdata Zarr
  store. Implementation notes when starting work:
  - sdata points/shapes are GeoParquet — `parquetGeomStore` already reads/writes
    GeoParquet (`.arrow_meta_add_geoparquet()`). The points/shapes adapter is likely a
    thin schema-conformance + column-rename layer, not a new store class.
  - sdata coordinate transforms are 2D affine (translate/scale/rotate/affine). Map them
    onto `parquetGeomBase @post_ops "transform"` via `affine2d` — the existing
    composition path covers it; no new transform machinery needed.
  - sdata tables (AnnData/Zarr) and OME-NGFF image pyramids are the heavier mappings;
    points/shapes are the cheap wins to land first.

## Benchmarks

`bench/` is a re-runnable regression benchmark, not part of the package
(Rbuildignored; `bench/results/` gitignored).

```sh
Rscript bench/regress.R                        # every dataset, every case
Rscript bench/regress.R --cases=PCA --reps=5   # one slice (regex)
Rscript bench/regress.R --ref=A --now=B        # pin both ends
```

It reports the **ratio** between two trees measured back to back, never absolute
times — **below 1.00 means slower than the ref**. `--ref` compares against your
working tree; `--now` replaces the working-tree side with a second worktree, so
pin both ends for any number that lands in an issue, commit message or ADR,
since otherwise the comparison drifts as the branch moves. `--data=atera` needs
`GD_BENCH_H5` pointing at a `cell_feature_matrix.h5`; without it the default run
does synthetic only and says so. Reasoning and the full flag list are in
`bench/README.md`.

## Conventions
- Internal helpers: `.` prefix, snake_case
- `parquetStore` internals: `.pstore_*` / `parquetBase` internals: `.pbase_*`
- Arrow utilities: `.arrow_*`, `.dplyr_*` / gsource internals: `.gdsrc_*`
- Zarr layer internals: `.zarr_*` (fixture writers in tests: `.zf_*`)
- Public store verbs: `storeCreate`, `storeRead`, `storeWrite`, `storeExists`, `storePaths`
- Public source verbs: `sourceWrite`, `sourceContains`, `sourceAdopt`, `sourcePrune`
