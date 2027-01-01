# GiottoDisk 0.0.0.33

## changes
- Requires GiottoClass 0.8.30, whose verb generics and param families come from GiottoGenerics. Reinstall GiottoDisk after upgrading GiottoClass: its methods are not found until it is rebuilt.
- The verbs are imported from GiottoGenerics, which GiottoClass no longer re-exports.
- Its verb methods are no longer exported: exporting them also exported the generics, which put them back in what `library(GiottoDisk)` attaches. Dispatch is unchanged.

# GiottoDisk 0.0.0.32

## changes
- A store created in the artifact dump is written at `<dump>/<uid>/data`, the vault's layout. With the dump pointed at a project (`setArtifactDumpDir(gsrc)`), saving registers the store where it is instead of moving it, so its path does not change.

# GiottoDisk 0.0.0.31

## changes
- `parquetEdgeStore` no longer has a `type`: a store holds edges and whether they are directed, and the network object holding it says what kind it is. Writing one takes no `type`, and existing projects load as before.
- `h5adEdgeInput()` takes `weight_fun`, as the network params do. By default a graph whose distances are named "spatial" is weighted `1 / distance` and others `1 / (1 + distance)`, which the `type` of the write used to choose.

# GiottoDisk 0.0.0.29

## changes
- Snapshots are written with `qs2` when the qs2 package is installed (`method = "auto"`, the default), several times faster to write and read than gzip RDS, and as RDS otherwise. `method = "qs2"` or `"rds"` chooses, and both read as before. qs2 uses `GiottoUtils::determine_cores()` threads, set with `options(giotto.cores =)`.
- A `giottoMulti` snapshot no longer holds a second copy of its samples: each sourced sample is read back from its own `<name>_<sample>` snapshot when the multi loads. Older multi snapshots load as before. A sample snapshot that a multi in the same project still holds can only be deleted with the multi.

# GiottoDisk 0.0.0.28

## bug fixes
- A `giottoMulti` snapshot tags the multi's own network stores, which GiottoClass 0.8.24 writes to the multi's project when they are set, so `sourcePrune()` keeps them; one from outside the project is adopted, as a `giotto` snapshot does. Their networks used to stay in memory and in the snapshot file, over 1 GB for a 654k-cell multi.

# GiottoDisk 0.0.0.27

## changes
- A `giottoMulti` snapshot records the snapshots of its samples saved with it as `members` in `snapshot.json`, listed by `snapshotInfo()`, apart from the snapshots it was made from (`parents`).

# GiottoDisk 0.0.0.26

## bug fixes
- Renaming a transposed expression store takes names in the order `dimnames()` gives them, rows first, so its rows (cells) and columns (features) get the right names. It applied the first element to features whatever the orientation: an error, or swapped names on a store with as many cells as features.

# GiottoDisk 0.0.0.25

## changes
- Writing Atera transcripts straight to a store (`storeWrite()` / `sourceWrite()` on a `tenxZarrTxInput`) and converting them with `xeniumZarrToParquet()` also leave out `transcript_id` unless `transcript_ids = TRUE`, as `importAteraDisk()` already does.

# GiottoDisk 0.0.0.24

## changes
- Points are numbered (`row_index`) in the order they are written, after the spatial sort, so points within a tile read back in spatial order. GiottoIngest stores the column in almost no space.

# GiottoDisk 0.0.0.23

## changes
- Atera transcripts no longer get a made-up `transcript_id` (Atera ships none); `importAteraDisk(transcript_ids = TRUE)` adds one.

# GiottoDisk 0.0.0.22

## breaking changes
- Points stores no longer write a WKB `geom` column, so their files are not GeoParquet; points are read from `x_index`/`y_index`, and older stores still read. `options(giottodisk.points_wkb = TRUE)` writes the column for outside tools, built from the coordinates on every write.

## bug fixes
- `spatRelate()` on `centroids()` of a polygon store tested the polygons instead of their centroids.

# GiottoDisk 0.0.0.21

## bug fixes
- Renaming the rows or columns of a union expression store renames its samples too. Reads that look features or cells up by name, such as `rowSums()`, statistics, filtering and slicing by name, found nothing after a rename and returned zeros.

# GiottoDisk 0.0.0.20

## bug fixes
- `storeRead(output = "dbmatrix")` on a union expression store places each sample's values under the right genes when the samples store genes in different on-disk order, as a `giottoMulti` of samples with different panels does. Values from samples after the first were dropped or put under other genes.

# GiottoDisk 0.0.0.19

## changes
- `sourceInfo()` and `snapshotInfo(sizes = TRUE)` size a project's folders about 5x faster: a vault with a 60k-file store went from 2 s to 0.4 s per call.

# GiottoDisk 0.0.0.18

## bug fixes
- A `giottoMulti` snapshot is saved with its own `manifest.json` and `history.ndjson`, so `objManifest()` and `objHistory()` read it from the project directory as they do a `giotto` snapshot. They were written only for each sample's snapshot.

# GiottoDisk 0.0.0.17

## bug fixes
- `normalizeGiotto()` runs on a `giottoMulti` of disk-backed samples (with GiottoClass 0.8.20). The union store holding the multi's joint expression now takes new row and column names, as a single expression store does.

# GiottoDisk 0.0.0.16

## bug fixes
- Reading a union expression store into a `dgCMatrix` places each sample's values under the right genes when the samples store genes in different on-disk order, as a `giottoMulti` of samples with different panels does. Values from every sample after the first were silently dropped or put under other genes.

# GiottoDisk 0.0.0.15

## new
- `spatValues(output =)` on a disk-backed object returns its values as a lazy `"duckdb"` table or `"arrow"` query (GiottoClass 0.8.18). A polygon store's geometry (`"geom"`, as WKB) stays lazy and is joined with in-memory values in the engine; `"duckdb"` applies a pending transform, and `"arrow"` refuses geometry with one pending. `"data.table"` reads the geometry of at most `giottodisk.geom_max_rows` (1e6) polygons into memory. `"sedona"` is not available yet.

# GiottoDisk 0.0.0.14

## changes
- Store methods for GiottoClass's `remapCellIDs()` are now methods for `remapIDs()`, which also renames (`rename =`). Stores holding IDs in memory (edge, expression) rewrite them; stores whose IDs are in their files (polygons, points, overlaps, cell and feature tables) apply the namespace or rename as they are read, in order with their other ops, and their files are not changed. `overlapToMatrix()` gives a renamed overlap's matrix the new names.

## bug fixes
- `storeRead(output = "duckdb")` and `output = "sedona"` on a store narrowed by a view, such as a polygon store: the view's cells are matched on the store's own key (`poly_ID`). The SQL matched them against a `cell_ID` column the store does not have, and failed.
- `storeRead(output = "sedona")` applies a pending rotation or shear correctly
  again; sedonadb 0.5 changed `ST_Affine`'s argument order, which transposed
  them. A pending transform on the sedona engine now needs sedonadb 0.5.
- `storeRead(output = "sf")` on a `centroids()` store returns an `sf` of
  points. It returned a `SpatVector` unless a transform was pending.
- `storeRead(output = "duckdb")` on a union of geometry stores compiles the
  same native scan as a single store: `geom` reads as `GEOMETRY`, a pending
  transform is applied, and no connection has to be supplied. It returned raw
  WKB with the transform skipped.

# GiottoDisk 0.0.0.13

## new features
- `unionParquetEdgeStore()`, also reached by `rbind2()` on two edge stores,
  reads several networks as one, the disjoint union of their graphs, without
  rewriting them. It narrows, reads and is adopted into a project like any
  edge store, and a multi's networks of several samples merge into one.

## bug fixes
- A crop view on a `giottoMulti` reads each sample's locations in its own
  frame, as GiottoClass 0.8.10 requires (one sample per spatial read). It
  was silently skipped with "crop step skipped: no spatial locations".

# GiottoDisk 0.0.0.12

## changes
- `remapCellIDs()` on an edge store rewrites `@node_ids`, as it does an
  expression store's `@cell_ids`, instead of recording a prefix applied on
  every read. A store saved with a recorded prefix has it folded in on load.

# GiottoDisk 0.0.0.11

## breaking changes
- An edge store keeps its node IDs in the object (`@node_ids`), as an
  expression store keeps `@cell_ids`, and no longer writes a `nodes/` file.
  Stores saved before are converted when their snapshot loads.
- `edgeDTInput()` takes `nodes =` (IDs, or a table with `node_id` and
  attribute columns) in place of `node_meta =`, and `nnSearchInput()` drops
  `node_meta`.

## new features
- Edge stores keep node attributes, values computed with the network, and
  return them: `storeRead(output = "nodes")`, and as vertex attributes with
  `output = "igraph", minimal = FALSE`. An igraph's vertex attributes are kept
  when it is written. Before, node metadata was written and never read back.

# GiottoDisk 0.0.0.10

## breaking changes
- Project directories move to schema v5: an edge store writes its edges and
  nodes under `source_id=<uid>/`, like the other parquet stores, so networks
  can later be combined across stores. Run `sourceUpdate()` on an existing
  project, which only moves files; afterwards an older GiottoDisk refuses it.

# GiottoDisk 0.0.0.9

## breaking changes
- Project directories move to schema v4: manifest versions move to
  `registry/`, and each version and pending edit is a folder, published by
  rename instead of hard link. Several
  processes can now share a project on FAT and exFAT drives too. Run
  `sourceUpdate()` on an existing project; afterwards an older GiottoDisk
  refuses it. See adr/0027.
- The `giottodisk.commit_by_rename` option is gone: no filesystem needs it.

## new features
- `storeWrite()` to a `parquetGeomTileStore` takes `scale`, per-axis factors
  multiplied into the coordinates as they are written.
- `storeRead(output = "dbmatrix")` returns an expression store as a lazy
  `dbMatrix` view over its parquet files, so `dbMatrix` arithmetic runs on it
  without copying the data into DuckDB.
- `storeRead(output = "dbspatial")` returns a geometry store as a lazy
  `dbSpatial` view over its parquet files, so `dbSpatial`'s sf-style verbs run
  on it without copying the data into DuckDB.

## bug fixes
- Motif enrichment on a backed network (`analyzeData()` with a `smotifParam`):
  `set_seed = FALSE` now gives a new seed every run. The seed was always
  set before, so repeated runs were identical.
- `importCosMxDisk(micron = TRUE)` and `createGiottoCosMxObject(micron = TRUE,
  backend =)` write the polygons, cell centers and transcripts in microns
  (`px2um`, 0.12028 by default), as the images already were. `micron` and
  `px2um` were ignored, so a CosMx object stayed in pixels with its images in
  microns. `load_polys()` and `load_transcripts()` take `micron` and `px2um`
  per call.
- `storeRead(output = "vertex_dt")` and `as.data.table(geom = "XY")` apply a
  pending transform. They returned `NULL` for a geometry store after
  `rescale()`, `spatShift()`, `flip()` or `affine()`, so polygon plots of a
  transformed disk object stopped.

# GiottoDisk 0.0.0.8

## breaking changes
- Project directories move to schema v3: the manifest is a series of
  versioned files, `giottodir.<n>.json`, and `giottodir.json` only carries the
  layout version. Run `sourceUpdate()` on an existing project; afterwards an
  older GiottoDisk refuses it, so upgrade every process sharing a project
  first. With `options(giottodisk.schema_check = FALSE)` an older project can
  still be read, but no longer written.
- The `[<-` methods for `gDirSource` are removed: manifest records can no
  longer be assigned (`src[uid, field] <- value`); GiottoDisk writes them
  itself. Reading with `src[uid]`,
  `src[uid, field]` and `as.data.frame(src)` is unchanged.
- `filelock` is no longer used, and the `giottodisk.use_locking` option is
  gone.
- `snapshotDelete()` removes a snapshot's object but keeps its folder and
  the files describing it, so snapshots made from it keep their parent.
  Protection ends as before.
- `sourcePrune()` returns a `data.frame` of the artifacts it removed (uid,
  store, created, bytes), not a vector of uids.
- `sourcePrune()` keeps what a snapshot reached for 24 hours after the
  snapshot is deleted or replaced, so another session using it does not lose
  its data. `sourcePrune(grace = FALSE)` frees the space at once; the
  `giottodisk.grace` option sets the period. See adr/0025.
- Pending transforms on backed stores follow GiottoClass 0.8.0's
  pre-multiply `affine()` convention. Snapshots saved earlier are converted
  by `snapshotLoad()` and place their geometry as before.

## changes
- A view resolved on a `giottoMulti` with disk-backed samples narrows each
  sample to the cells the multi decided, bounded by the multi's subset,
  rather than evaluating the view again inside each sample. The multi's set
  is computed once into an Arrow table and each sample's share is read from
  it in Arrow. Requires GiottoClass 0.8.3.
- Disk-backed polygons read through a `giottoMulti` carry `sample::` IDs. The
  prefix is an `id_prefix` op in the store's chain: ops queued before it match
  the stored IDs, later ones the prefixed IDs, in the Arrow reads and in the
  duckdb and sedona queries alike. Backed overlaps keep
  theirs in `params` and cannot be aggregated with `overlapToMatrix()`.
  Requires GiottoClass 0.8.4.
- `importCosMxDisk(protein_dir =)` reads the protein export of a CosMx
  multiomic run: `$load_protein()` stores the raw intensities as
  `"protein"` (targets) and `"protein_neg"` (isotype controls, from the plex
  file) without the `Channel-*` columns, and `$create_gobject()` loads RNA,
  protein and polygons for the cells present in all three
  (`keep_cells = "intersect"`), in one cell order, with the protein metadata
  renamed (`nCount_protein`, ...) under the protein feat_type.
- CosMx disk reader: `load_transcripts()` writes the `tx_file` into the
  vault as a tiled points store, split into `rna`, `negprobes` and
  `falsecode`; `create_gobject(load_transcripts = TRUE)` adds them. The CSV
  is converted once to parquet split by FOV, in a cache under
  `getArtifactDumpDir()` that later imports reuse, and each FOV is written by
  one worker, cut into tiles of about `threshold` detections (1 M by default)
  and read in windows, so memory follows one FOV instead of the whole slide.
  The number of workers, the window and the write buffer come from the free
  memory (`giottodisk.chunk_ram_frac`), as for Atera transcripts; on a
  358 M-detection breast slide the largest worker used 4.7 GB. Detections
  outside any cell (`cell_ID == 0`) and the vendor's own cell assignment are
  kept. With fewer than 2 arrow IO threads, which hang parquet reads, the
  write raises them to 2 for its duration.
- CosMx disk reader: with `fovs`, the `tx_file` conversion keeps only those
  FOVs, under a cache of its own, unless the whole file is already cached.
  Reading 3 of the 108 FOVs of the breast slide caches 68 MB instead of
  2.6 GB. When none of the FOVs is in the `tx_file`, it stops and names the
  file and the FOVs.
- CosMx disk reader: `create_gobject()` takes the in-memory reader's
  arguments, in the same order, so `createGiottoCosMxObject(backend =)`
  passes them unchanged. Images load through `load_images` /
  `image_negative_y` as in memory (read lazily from the image files); image
  folders that are not found are skipped with a warning. Mask polygons
  (`CellLabels`) are not read on disk: `cell_labels_dir` must be the
  polygons CSV.
- `importCosMxDisk(fovs =)` is applied to every input: the `cosmxscan` route
  (which read the whole slide before), polygons and cell metadata as well as
  the CSV route and transcripts. The `cosmxscan` route also drops background
  rows (`cell_ID == 0`) as the CSV route does.
- A gzipped CosMx matrix whose first data row holds a decimal value (e.g. the
  protein export) goes through the CSV reader instead of stopping in
  `cosmxscan`; a decimal after the first row stops with a message to read the
  file with `scanner = "csv"`.
- The CosMx CSV route leaves out a cell with NA values in the matrix (RNA or
  protein) as a cell missing from it, with a warning naming it, instead of
  reading the NA as 0.
- With `fovs`, the CosMx polygon CSV is filtered line by line, in file order,
  before it is converted, so only the selected FOVs' polygons are written to
  the vault (the whole file was converted and then subset).
- 10x expression split by feature type names repeated features within each
  type, as Giotto's readers do: a gene keeps its name when an antibody shares
  it (CytAssist protein runs gave `CD4--1` for the gene). Inputs record their
  names before disambiguation in `params$raw_feat_ids`.
- `sourceInfo()` summarizes a project's disk use: bytes in the vault, in
  images and in snapshot folders, snapshot counts, and what `sourcePrune()`
  would free now or keeps for recently deleted snapshots.
- `snapshotInfo(sizes = TRUE)` adds each snapshot's bytes: its folder, the
  artifacts only it keeps (what deleting it and pruning frees) and those it
  shares with other snapshots.
- Each snapshot records what the save was: who made it, the session and the
  snapshot it came from, whether to keep it, a description and labels
  (`snapshotSave(keep =, creator =, session =, parents =, description =,
  labels =, extra =)`). `snapshotInfo()` lists them without loading
  anything; `snapshotMetadata()` changes `keep`, the description, labels and
  `extra`. See adr/0024.
- A snapshot records the uid of the object it saved (`object`), and its
  `parents` default to the snapshots the object was last loaded from or saved
  as: `snapshotLoad()` and `snapshotSave()` set `@versions$snapshot`, and a
  joined object or `giottoMulti` carries all of its inputs'. Save as
  `g <- saveGiotto(g)` to keep the chain. Requires GiottoClass 0.7.28.
- Sessions and workers saving into one project no longer lose each other's
  snapshot tags, which could let `sourcePrune()` delete artifacts a snapshot
  still used. Writers that fold edits into the manifest at the same time no
  longer overwrite each other either. See adr/0023.
- `sourcePrune()` drops tags left by deleted snapshots, and removes vault
  folders only after the manifest no longer lists them. Run it while no other
  session is saving into the project.
- On a filesystem without hard links (FAT, some network shares), manifest
  writes stop with an explanation; `options(giottodisk.commit_by_rename =
  TRUE)` lets a single process write anyway.
- A project that cannot be written can still be read.
- A dense matrix writes to a project again: an `h5ArrayStore` keeps the name
  of its dataset when read for its hash (#157).
- `sourcePrune(dry_run = TRUE)` reports what a prune would remove, and its
  size, without changing anything.
- `snapshotInfo(deleted = TRUE)` shows when each snapshot was deleted
  (`deleted_at`).
- `sourceContains(src, <giotto>)` tells whether a `snapshotSave()` would move
  any of the object's stores into the project, and names them if so.
## new
- NMF streams over disk-backed expression: `reduceData(<store>,
  nmfParam("als"))` runs Giotto's alternating least squares (RcppML's
  solvers) one pass over cell windows per iteration, so memory stays at one
  window plus the small factor matrices.
  `nmfParam("auto")` on a store reads it and runs RcppML when that fits the
  memory budget (`giottodisk.chunk_ram_frac`), and streams otherwise;
  `runNMF()` on a disk-backed object uses it by default. Needs Giotto 4.3.10.
- The Stereo-seq disk reader's `create_gobject()` takes `load_transcripts`, and
  the reader has `$load_transcripts()`: the bin1 spots of the bin GEF as a
  tiled points store of feature type `"rna"`, one point per spot and gene at
  the spot's center, with the spot's count of that gene as `count`. The GEF
  is read in gene chunks of about `giottodisk.gef_batch_rows` records. It
  cannot be combined with `load_binpoints`.
- `as(<store>, "dgCMatrix")` reads the store into memory without the size
  guard of `storeRead(output = "dgcmatrix")` (`giottodisk.dgc_max_rows` /
  `_cols`): coercing is an explicit request for the values. Code written for
  in-memory matrices can call `as(x[feats, , drop = FALSE], "dgCMatrix")` on
  either kind of input; narrow the store first.
- `analyzeData(<store>, localAutoCorParam, network =)`: local Moran's I,
  Getis-Ord Gi or Gi* and their z-scores, streamed over the windows of the
  spatial smoothing walk with Giotto's `local_autocor_values()`, written to two
  stores; equals Giotto's in-memory method, so `Giotto::runLocalAutoCor()`
  runs on disk-backed objects. The neighbour means are never stored.
  Requires Giotto 4.3.9.
- `analyzeData(<store>, featStatsParam, groups =, stats =)` takes `"sum3"`
  and `"sum4"` (sums of cubes and fourth powers), streamed in the same pass
  as the other accumulators, matching GiottoClass's in-memory method. The
  default accumulators are unchanged.
- `processData(<store>, normParam("library", scalefactor = "median"))`
  scales each cell to the median library size of the cells, as Giotto's
  in-memory methods do (needs a Giotto with the same option).
- AnnData `.h5ad` inputs, without python: `h5adInput()` streams `X`,
  `raw/X` or a layer (CSR, CSC or dense) into a `parquetExprStore`, and
  `h5adEdgeInput()` streams obsp graphs into a `parquetEdgeStore`. A graph
  with distances is weighted as Giotto weights its own networks,
  `1 / (1 + distance)` for kNN and `1 / distance` for spatial; the file's
  connectivities are kept as a separate `connectivity` column. Needs hdf5r
  (Suggests). Converting a whole AnnData object is GiottoConnect's
  `anndataToGiotto()`, which uses these inputs for GiottoDisk targets.
- `importVisiumDisk()` reads standard Visium Space Ranger `outs` directories
  into a project: the feature-barcode matrix (mtx directory or `.h5`) is
  written as a store; spot locations, spot metadata, the image and the
  circular spot polygons come from Giotto's in-memory `VisiumReader`.
  `$create_gobject()` takes the same arguments as Giotto's in-memory reader,
  so `Giotto::createGiottoVisiumObject(backend =)` uses it. The micron scale
  and spot polygons come from Giotto's `load_micron_scale()` /
  `load_polygon()`. Requires `Giotto (>= 4.3.6)`.

## bug fixes
- duckdb and sedona reads of a store filtered by a long ID list are fast
  again. Above 100 IDs the list is registered with the engine instead of
  written into the query, which made every read of the atera polygons,
  saved with a 169k-ID filter, take 5 s on duckdb and 1 s on sedona; they
  now take 0.05-0.08 s. The `giottodisk.*_in_subquery_threshold` defaults
  move from 1000 to 100.
- A crop view on a disk-backed `giottoMulti` keeps the cells it covers. The
  cells were prefixed with their sample twice, so the crop matched nothing;
  a polygon crop over disk-backed polygons failed outright.
- Readers and PCA no longer fail with `unable to find an inherited method for
  function '.store_nostate'` (or a later, unrelated error) when a forked worker
  dies. Forked steps run `gc()` first, so leftover mirai contexts are not
  finalized in a child, where they abort it, and a child that exits without a
  result now stops with an error saying so.
- `importCosMxDisk()` and `createGiottoCosMxObject(backend = )` with
  `version = "default"` (the default) failed to load transcripts
  (`'arg' should be one of "v6", "legacy"`). `"default"` now reads them as `"v6"`.
- `importStereoSeqDisk()` places square bins (`type = "bin"`) at their center: the
  GEF's coordinates, the bin's lowest x and y, plus half the bin size. They were placed at
  that corner, half a bin off the image. Their cell metadata gets `array_row` and
  `array_col`, the bin's position in the grid. Parent bins (`load_bin_mapping`) are found
  from the centers.
- `importCosMxDisk()` and `createGiottoCosMxObject(backend = )` with protein
  and the RNA read only as transcripts (`load_expression = FALSE,
  load_transcripts = TRUE`) left the RNA cell metadata empty: `meta_cols`
  went to the protein metadata only. They are now read for RNA as well.
- The same readers with RNA only, read as transcripts, kept every polygon,
  including cells with no row in the RNA metadata (their metadata NA). They
  now keep the RNA metadata's cells and drop the other polygons with a
  warning, as with protein.
- With protein and the RNA read only as transcripts, the object's default
  feat_type was the protein, so calls without `feat_type` looked for genes
  among the proteins. The transcripts are now set before the expression, as
  in the in-memory reader, and RNA stays the default.
- SedonaDB queries read a store with a CRS in that CRS, including one opened
  from its path, and geometry the bin-points area rule builds against it
  takes it too.
- SedonaDB queries put stores without a CRS (all Giotto data) in a planar
  engineering CRS, whatever sedona version is installed, instead of the
  lng/lat CRS sedona 0.4 assumes. Files are unchanged. This fixes
  `calculateOverlap(engine = "sedona")` on bin points with the area rule.
- `calculateOverlap(engine = "terra")`, including on store-backed bin points,
  and the terra engine of `spatRelate()` on tile stores sent about 200 MB to
  each parallel task: the per-tile function called an imported function
  unqualified, so future shipped the package's whole imports environment with
  it, serialized one task at a time (about 3 s per task). Each task now sends
  a few MB. The cost scaled with the number of tasks, so the default of one
  task per worker mostly hid it.
- `storeRead(output = "duckdb")` and `output = "sedona"` dropped the
  translation of a pending transform, so a shifted store, or one spun or
  scaled about a point other than the origin, was queried in the wrong place.
- `snapshotSave()` put a small VRT pointer into the vault instead of the image
  for JPEG-2000 OME-TIFFs (every vendor-original Xenium and Atera morphology
  image), so the project broke once the original files moved. It now copies
  the image file; with `export_image = FALSE` the image keeps pointing at the
  original. Vaulted images now record a content fingerprint, where every image
  used to record the same hash. An image whose file is itself a VRT (such as a
  tile mosaic) cannot be copied and errors; save it with
  `export_image = FALSE` or create it from an image file.
- CosMx disk reader: a polygon CSV with a round coordinate written in
  scientific notation (`1e+05`) after the first megabyte failed to read
  ("CSV conversion error to int64"), because arrow typed the coordinate
  columns from the head of the file. They are now read as double. AtoMx
  writes such values; the breast multiomic export has 82, the colon WTx
  export 205.
- CosMx disk reader: polygons of cells with no expression (cells removed by
  the vendor's QC, with no row in the expression matrix or metadata) made
  `create_gobject()` fail the gobject check ("Number of entries ... != number
  of gobject IDs"). They are now dropped, with one warning giving the count
  and examples of the cells left out per reason.
- CosMx expression splits: a split keyword that matches no feature no longer
  shifts the later feature types (one became `""` and its features were
  lost).

# GiottoDisk 0.0.0.7

Requires GiottoClass 0.7.27.

## changes
- `calculateOverlap()` on store-backed bin points takes `bin_overlap = "area"`
  (with `bin_width`, `bin_offset`): each bin goes to the one polygon holding
  its centre or, failing that, covering most of it. The terra, DuckDB and
  SedonaDB engines give the same assignment as in memory. Without arguments
  the bin points' own setting applies; the Stereo-seq disk reader sets `"area"`
  and the DNB geometry. See adr/0022.
- `binPointsTable(bin_id = TRUE)` adds each row's bin, and `binOverlapsTable()`
  gives each bin's polygon; GiottoClass's `as.data.table()` and `binOverlaps()`
  call them for store-backed bins.
- Polygons written from tables follow GiottoClass's `giotto.make_valid` option
  instead of always repairing invalid geometries.

# GiottoDisk 0.0.0.6

## breaking changes
- A snapshot is a folder, `giottosave/<name>.<id>/gobject.RDS` (or
  `gobject.qs2`), instead of `giottosave/<name>.rds`. Artifacts are tagged
  with the folder name, `<name>.<id>`, which is new on every save: deleting
  or overwriting a snapshot ends the protection it gave, and saving again
  under the same name no longer revives tags a deleted snapshot left behind.
  `snapshotLoad()` and `snapshotDelete()` still take the name.
- Project directories are versioned (schema v2 with this release). Writing
  to, pruning, or saving and loading snapshots in a project written by an
  older GiottoDisk errors until it is upgraded with `sourceUpdate()`.
  `options(giottodisk.schema_check = FALSE)` proceeds with a warning instead.
- Snapshot names may not contain a path separator or start with `.`.

## changes
- MERSCOPE images (`importMerscopeDisk()`, `load_images`) are converted once to a
  tiled COG with overviews in the project, so tile viewers such as GiottoLens
  can show them; `convert_images = FALSE` keeps the mosaic. A 24139 x 23884
  mosaic converts in about 8 s, to under half its size, and is reused on later
  imports.
- Zarr archives (Xenium and Atera `.zarr.zip`) are decoded with the
  `blosc` package (CRAN) instead of Rarr (Bioconductor), which was used
  through an internal function. One dependency with no R dependencies
  replaces Rarr's ~50; the bytes decoded are the same, and decoding is no
  slower (12% faster over the Xenium and Atera archives tested, up to 25%
  for lz4). On Linux, `blosc` builds against the c-blosc system
  library (`libblosc-dev` / `blosc-devel`); `pak::pak("blosc")` installs
  it, and a binary of the package, on every platform.
- A missing *sedonadb* or *smotif* now points at its r-universe
  (`install.packages(..., repos = ...)`), which serves binaries, instead of
  `devtools::install_github()`, which compiles Rust from source.
- Steps that GiottoKernels speeds up (gram-eigen PCA, edge statistics) say
  once per session when it is missing or older than 0.3.0, with the
  r-universe install. They still fall back to R, as before.
  `options(giottodisk.use_kernels = FALSE)` skips the check. Requires
  GiottoUtils >= 0.2.9.
- `Remotes:` installs tilework from its `dev` branch until tilework 1.0.1 is
  on CRAN. `main` lacks the tile-edge fix (drieslab/tilework#5), without which
  a point or polygon on the top or right edge of the data can be dropped from a
  tiled store.
- `storeRead(output = "dgcmatrix")` needs less than half the memory and less
  time. It no longer reads the `source_id` partition column unless post-ops
  need it, and builds the CSC matrix directly instead of through
  `Matrix::sparseMatrix()`. On an 87M-value window, transient memory falls
  from 10.2 to 4.2 GB and read time from 11.5 to 7.3 s; the matrix is
  identical. Streaming passes that read windows this way (PAGE and
  hypergeometric enrichment, deconvolution) inherit it: PAGE on 400,000
  cells, with 8 GB free, peaks at 8.8 instead of 10.4 GB and runs in 65
  instead of 82 s.
- The floors of the window derivation are options:
  `giottodisk.chunk_min_rows` (smallest window, default 10,000 cells) and
  `giottodisk.chunk_min_frac` (smallest budget, default 5% of free RAM).
- The Atera reader has its own cell metadata, centroid and image loaders
  (`.atera_cellmeta()`, `.atera_spatlocs()`, `.atera_image()`), adapted from
  the Xenium ones, and the Visium HD reader its own tar extraction, so no
  GiottoDisk code calls Giotto internals. Output is unchanged.
- 10x `.h5` expression ingest sizes its batches from the measured cost per
  stored value (about twice the earlier estimate), so a load stays within
  `giottodisk.chunk_ram_frac`.
- The Visium HD and Stereo-seq disk readers no longer drop polygon centroids
  themselves; `GiottoClass (>= 0.7.18)`'s setter does it for every polygon set
  on a backed object.

## new
- Tiled transcript and bin point writes use GiottoIngest, an optional Rust
  backend, when it is installed: Xenium, Atera (preview parquet and v1
  zarr), MERSCOPE, VisiumHD and Stereo-seq bin points. The stores are the
  same as the R writer's (plan, tiles, rows and their types, geoparquet
  metadata); the R writer's row order within a tile was never reproducible.
  Measured on an M2 Ultra against the R readers (8 workers): MERSCOPE colon
  24 s and 10 GB instead of 5.7 min and 32 GB, Atera breast 3.7 min and
  4.3 GB instead of 9.7 min and 34 GB, Atera kidney 2.6 min and 4 GB instead
  of 4.2 min and 31 GB. `options(giottodisk.use_ingest = FALSE)` forces the
  R path; a missing GiottoIngest is mentioned once per session. Writes the
  Rust path does not reproduce (`write_param`, a `dry_run`, a compression
  other than snappy, Atera `dropcols`) and inputs it reports as unsupported
  stay in R.
- `importMerscopeDisk()` reads Vizgen MERSCOPE region directories into a
  project: transcripts, cell boundaries and the cell by gene matrix are
  written as stores; cell metadata, cell centers and images stay in memory.
  `$create_gobject()` takes the same arguments as Giotto's in-memory reader,
  so `Giotto::createGiottoMerscopeObject(backend =)` uses it.
  - Transcripts may be parquet or csv; a csv is converted to parquet once and
    cached.
  - Boundaries may be `cell_boundaries.parquet` or the per-FOV HDF5 files;
    replicated z-planes load one plane, true 3D stops with an error.
  - `FOVs` applies to every data type, the expression matrix included.
  - Cell IDs (64-bit `EntityID`) are kept exact as character.
- `storeChunkProbe()` measures one streaming window on the current machine --
  time, peak memory and bytes per stored value -- and reports the window that
  fits the budget and the time for one pass over the store.
- Atera v1 output (zarr only) imports with `importAteraDisk()` (or
  `Giotto::createGiottoAteraObject(backend = )`), now a reader of its own
  rather than a Xenium subclass. Transcripts are written
  from the zarr grid straight into a tiled store, with no intermediate
  table; the expression matrix streams in cell order; the `morphology_2d`
  images load by default. The pixel size is read from `experiment.spatial`.
  `xeniumZarrToParquet()` also converts Atera v1 folders. Atera output in
  the Xenium layout (preview data) reads with `importXeniumDisk()`.

- `sourceSchema()` reports a project directory's schema version and whether
  this GiottoDisk supports it. `sourceUpdate()` migrates an older project in
  place: flat snapshot files move into snapshot folders and their artifacts
  are retagged. `.qs` snapshots, which are no longer read, are moved too, so
  their artifacts stay protected from `sourcePrune()`.
- PAGE (now with `p_value = TRUE`) and hypergeometric enrichment run on a
  store: one pass for the per-feature reference level, then Giotto's own
  method scores one window of cells at a time.
- With `p_value = TRUE`, PAGE and hypergeometric on a store return the scores
  beside the p-values, as Giotto 4.3.5 stores both.
- Rank enrichment runs on a store too. Each feature's ranks across all cells
  are approximated from a histogram of its values, so scores agree closely
  with the in-memory method rather than exactly; rank `p_value = TRUE` is
  not supported on a store.
- Stores have a fingerprint in `objManifest()` (GiottoClass >= 0.7.21), so
  `manifestDiff()` sees a store being replaced, subset or given new ops. It
  is built from the handle and never reads data, and it survives saving into
  a project.
- `snapshotSave()` writes `manifest.json` and `history.ndjson` into each
  `giotto` snapshot's folder. `objManifest(src, name)` and
  `objHistory(src, name)` read them back without loading the snapshot, in the
  same form as for the live object, so snapshots can be compared with
  `manifestDiff()`. A project directory path works too:
  `objManifest("my_project", name = "clustered")`. A failed write warns and
  never fails the save. Requires GiottoClass >= 0.7.24.

## bug fixes
- An image already in the project vault keeps its placement through a
  snapshot save and load. Its extent was recorded only when the image was
  first adopted, so a later `rescale()` or `spatShift()` was lost on load.
- Tiled writes (`storeWrite()` of points or polygons into a
  `parquetGeomTileStore`, and `calculateOverlap()`) failed when the data's
  extent had zero width or height, such as a single point or points all on
  one line: the starting grid's tile count was `Inf` or `NaN`. They now
  start from one tile there. Other extents plan as before. Needs tilework
  `dev` with the same fix (`fix/seed-grid-zero-extent`).
- Xenium and Atera disk readers: genomic control probes named
  `Intergenic_Region_*` (Atera WTA panels) and `DeprecatedCodeword_*`
  features were loaded as `rna` transcripts. The defaults now put them in
  `GenomicControl` and a new `DeprecatedCodeword` feature type, matching the
  split of the 10x expression matrix.
- With sedonadb 0.5, spatial queries on a store written without a CRS (all
  Giotto data) failed with "Mismatched CRS arguments: None vs ogc:crs84", for
  example in cropped or zoomed plots. The query geometry now takes the CRS of
  the store's `geom` column, which works with sedonadb 0.4 and 0.5.
- Backed Xenium and Atera readers: an output folder without
  `morphology_focus/` no longer fails with "invalid 'path' argument" after
  reading everything else; the focus images are skipped with a warning.
- PAGE on a store follows Giotto's in-memory method again: the per-feature
  reference level is logged in `logbase` (it was base e), a feature marks a
  type where its sign-matrix value is > 0, and cells come back in the
  store's order. Needs `Giotto (>= 4.3.5)`.
- A second `snapshotSave()` of an object holding images copied every image
  into the vault again: after adoption the image still read from the
  original file. It now reads from the vault copy.
- Images were protected only by the snapshot that first adopted them, so
  deleting that snapshot and running `sourcePrune()` deleted images a later
  snapshot still referenced. Every save now tags the vault images it holds.

# GiottoDisk 0.0.0.5

## new
- Spatial co-expression on disk-backed objects: `processData()` for
  GiottoClass's `spatialSmoothParam` writes a smoothed store (windowed over
  cells, in network order when the stored order is not local), and
  `analyzeData()` for `featCorParam` correlates the features of a store in
  one pass -- with `smooth =`, window by window over the smoothed values,
  which are never written. `crossprod(W, store)` gives weighted feature sums
  per cell in one pass, which `createMetafeats()` uses for module scores.
  With them Giotto's `spatialCoexpression()` runs on backed objects within a
  laptop memory budget. Needs `GiottoClass (>= 0.7.16)`.
- Bin points on disk: the Visium HD reader's `load_transcripts()` and the
  Stereo-seq reader's `load_binpoints()` return a `giottoBinPoints` whose
  slots hold stores -- one point per bin with counts, and the bins' counts as
  a `parquetExprStore` -- instead of loading the bins into memory. The finest
  bins stay the default; both take the bin size. `calculateOverlap()` with
  polygons intersects the bins only and `overlapToMatrix()` sums their counts
  per polygon in one DuckDB query; crops, feature selection, subsetting,
  in-situ plots and snapshots work on them. In-memory bin points set on a
  backed object are written to stores. Needs `GiottoClass (>= 0.7.13)`.
- Spatial autocorrelation on disk-backed objects: `analyzeData()` for
  GiottoClass's `edgeStatsParam` on a `parquetExprBase` with a
  `parquetEdgeStore` network, so Giotto's `spatAutoCorParam()` (Moran's I,
  Geary's C, binSpect, with or without the covariate null) and
  `binSpect(implementation = "fast")` run on backed objects. Needs the
  matching GiottoClass and Giotto.
- `thresholdParam("binarize")` on a `parquetExprBase`: one threshold, one per
  feature, or a rule (`"kmeans"`, `"rank"`) solved per feature on a streamed
  value histogram. Lazy, like the other comparisons.
- `x > v` on an expression store takes one threshold per row.
- With GiottoKernels (>= 0.3.0) installed, the edge sums behind the spatial
  autocorrelation statistics run in its `edge_products_stream()` kernel,
  streaming the features in blocks sized to the memory budget, so the stored
  cell order no longer matters. Without it, or for a union store, the R path
  runs.
- The Stereo-seq disk reader's `create_gobject()` takes several bin sizes
  (`bin_size = c("bin50", "bin100")`), each its own spat_unit in one object, and
  a `gobject` to add into. `load_bin_mapping = TRUE` records each bin's parent
  bins as cell metadata, from the bin coordinates (SAW writes binN coordinates
  as multiples of N); with one bin size there are no parents, and it says so.
- `analyzeData()` for a `dwlsDeconvParam` on a `parquetExprBase`: spatialDWLS
  deconvolution of a disk-backed store, so `runDWLSDeconv()` works on backed
  objects. The store is narrowed to the signature features and read one
  window of cells at a time through `spatialDWLS::dwls_stream()`; results
  match the in-memory method to ~1e-15. Needs the suggested spatialDWLS
  package and `Giotto (>= 4.3.2)`.
- Motif enrichment on a backed spatial network:
  `analyzeData(<parquetEdgeStore>, <smotifParam>)`, reached from
  `cellProximityMotifs()` at the default `method = "auto"`. The edges cross
  into smotif's `motif_enrichment_stream()` through
  `storeRead(output = "arrowstream")`, so a pending subset is honoured and the
  network is never read into an `igraph`; whether smotif runs that in R or in
  its Rust backend is smotif's choice. Labels are expected named by node ID.
  `strata` and `anchored_on` are not supported on a backed network yet and
  error rather than falling back. Needs smotif >= 0.2.0 (Suggests).

## changes
- Snapshots use qs2 instead of qs, which is archived on CRAN and no longer
  builds: `snapshotSave(method = "qs2")` writes `<name>.qs2`. The `"qs"`
  method is removed and `.qs` snapshots are no longer read. qs2 replaces qs in
  Suggests.
- The DuckDB memory limit follows the memory budget
  (`giottodisk.chunk_ram_frac` of free RAM) when `giottodisk.duckdb_memory_limit`
  is unset, instead of a fixed 8 GB.
- Parallel workers from a `future::plan()` are capped by the memory budget
  (about three times the session's R heap each), so a small machine runs the
  forked steps (10x `.h5` ingest, PCA bands, zarr conversion) with fewer
  workers. `options(giottodisk.par_workers =)` is still used as given.
- Points are written to a geometry store straight from their coordinate
  columns: the WKB is built with *wk* instead of through a terra SpatVector,
  which made up most of the write time (e.g. transcripts, bin points). The
  files hold the same rows, geometry and metadata.
- `tenxH5Input` sizes its batches by stored values from free memory, as the
  Stereo-seq GEF readers do, instead of a fixed 250,000 cells, so a matrix with
  many values per cell no longer loads in one oversized batch. In the parallel
  path the workers share the budget. `batch_cells = <n>` still pins a cell
  count; `options(giottodisk.h5_batch_rows =)` pins the record count.
- Requires `Giotto (>= 4.3.1)`, up from 4.3.0. The motif enrichment method
  imports `smotifParam`, which a `gsource` install reporting 4.3.0 may predate;
  against one, loading failed with an S4 import error instead of a version
  message.
- `overlapToMatrix()` to a `parquetExprStore` takes an `engine` argument
  (`"duckdb"` or `"arrow"`) to pick one explicitly; the default `NULL` takes
  duckdb and falls back to arrow.
- `importVisiumHDDisk()` reads `NNNum_outputs.tar` bin outputs, extracting
  them next to the tar (or into `outdir`) on first use as the in-memory reader
  does; `force_untar = TRUE` re-extracts. It required extracted directories
  before.
- Requires `GiottoClass (>= 0.7.10)`, so `calculateOverlap(feat_count_column =
  FALSE)` on store-backed points reaches the disk method.

## bug fixes
- The disk Xenium reader names focus images from Xenium Onboard Analysis
  2.x (`morphology_focus_0000.ome.tif`, ...) by their channel, read from the
  OME header: `dapi`, `18s`, `atp1a1_cd45_e-cadherin`, `alphasma_vimentin`,
  as the files of later versions are named. They were `bound1`-`bound4`,
  which named the DAPI image `bound1`.
- `saveGiotto()` no longer fails on a project where an overlap that is in more
  than one snapshot depends on several stores: `as.data.frame()` of a
  `gDirSource` keeps `depends` as one list cell per artifact.
- `saveGiotto()` / `loadGiotto()` on a backed object holding `giottoBinPoints`
  (for example from `load_transcripts = TRUE`) failed with "object of type
  'S4' is not subsettable": the snapshot steps read every points object as a
  store. Bin points stay in memory and are saved by GiottoClass.
- The disk Visium HD reader took a binned directory without the 2 um output
  (for example a single `008um_outputs.tar`) for segmented outputs and failed
  loading polygons. It now uses the in-memory reader's own decision.
- `overlapToMatrix()` on a disk overlap sums a `count` column by default, as
  GiottoClass does for in-memory overlaps; `count_col = FALSE` counts rows.
  It also takes `feat_count_column`, the name GiottoClass passes, which was
  ignored before. `calculateOverlap(feat_count_column = FALSE)` leaves `count`
  out of the overlap, as in memory.

# GiottoDisk 0.0.0.4

## breaking changes
- `calculateOverlap()` on disk stores picks its engine the way `spatRelate()`
  does: `engine = NULL` (the new default) reads
  `options(giottodisk.spatial_query_engine)`, and unset or `"auto"` takes the
  first installed of sedona, duckdb and terra. It was always terra before. A
  call that supplies a terra tiling argument (`threshold`, `tiles`, `pad_y`,
  `poly_buf_factor`, `tile_idx`, `prune_tiles`) still gets terra under auto.
- `calculateOverlap()` on disk stores returns its overlap in a
  `queryableStore` instead of a `parquetStore`. The files no longer carry a
  `row_index` column; a row is keyed by `(pt_tile_index, pt_row_index,
  poly_ID)`. Projects saved with an older GiottoDisk drop their disk overlaps
  on load, with a warning; rerun `calculateOverlap()` to rebuild them.

## new
- `calculateOverlap(engine = "sedona")` (sedonadb >= 0.4): one spatial join
  over both stores. On a 624M-point, 170k-cell Atera sample it takes 39 s,
  against about 12 minutes for `engine = "terra"`.

## changes
- `calculateOverlap(engine = "duckdb")` reads both stores through
  `storeRead()`, so filters pending on either store now apply (it used to
  read the raw files and count filtered-out cells and features). It no
  longer numbers the rows in a single pass, which ran the whole join on one
  thread: about 4 minutes on the Atera sample instead of about 12.
- `overlapToMatrix()` to a `parquetExprStore` runs as one DuckDB query when
  duckdb is installed: 17.5 s for the Atera sample's 300M values, against
  80 s through Arrow, which remains the path without duckdb.
- `overlapToMatrix()` drops overlap rows outside the feature and cell ID
  universes instead of writing them with missing keys, so narrowing an
  overlap's `@spat_ids` / `@feat_ids` narrows the matrix.

## bug fixes
- `calculateOverlap(engine = "terra", tile_idx = )` on a point tile store
  failed for any `tile_idx`: it widened the outermost tiles' bounds on the
  tile selection, which exposes no bounds, instead of on the plan (#92).
- `overlapToMatrix()` on an `overlapPointDisk` read the overlap with the
  input stores' ID column names. The overlap files always name them
  `poly_ID` and `feat_ID`, so non-default `poly_id_col` / `feat_id_col`
  failed.

# GiottoDisk 0.0.0.3

## new
- `importVisiumHDDisk()`: disk-backed Visium HD reader (binned and segmented
  outputs), also reached through `backend =` on `Giotto::importVisiumHD()`
  and `createGiottoVisiumHDObjectBin()` / `createGiottoVisiumHDObjectCell()`. It
  gives the same barcodes, features, spatial locations and counts as the
  in-memory reader; the 2 um bin points stay an in-memory `giottoBinPoints`.
  `create_gobject()` takes several `bin`s, a `gobject` to add into, and
  `load_bin_mapping = TRUE` to record each unit's parent units (from
  `barcode_mappings.parquet`) as cell metadata. Only extracted output
  directories are read.
- Gram-eigen PCA (`gramEigenPcaParam`, and `method = "auto"` when it resolves
  to it) runs both of its passes in the compiled `GiottoKernels` package when
  that is installed (optional, in `Suggests`): one scan of the HVF store each,
  with threads inside the call rather than forked R processes, so PCA no
  longer forks and runs in Positron and on Windows. On a 169,420-cell x
  2,000-feature store, 50 components, the whole call takes 7.3 s on one
  thread and 6.2 s on eight, against 16.9 s serial and 8.0 s on eight forked
  workers before. Threads follow
  `giottodisk.par_workers` / the future plan when above one, else
  `options(gkernels.n_threads)`. Without the package, or with
  `options(giottodisk.use_kernels = FALSE)`, the R path runs as before.
- `Compare` methods (`>`, `>=`, `<`, `<=`, `==`, `!=`) for `parquetExprBase`
  against a numeric scalar. `x >= t` queues a lazy indicator on the op chain
  -- stored entries that pass read back as 1, the rest are dropped -- so
  `rowSums(x >= 1)` and `colSums(x > 0)` stream through the existing margin
  methods, and code written for an in-memory matrix (`rowSums_flex(x >= t)`)
  runs unchanged on a backed one. The comparison sees values after anything
  already queued. A comparison that is `TRUE` at 0 (`x >= 0`, `x < 1`) would
  be dense and is an error; so is comparing two stores.
- `storeRead(<parquetEdgeStore>, output = "arrowstream")` returns a
  `nanoarrow_array_stream` over the same query `output = "arrow"` builds,
  with `@ops` already applied. It exists for readers outside R: the batches
  can be pulled across the Arrow C Data Interface, so a consumer holding
  only the stream still observes a pending subset. The alternative a caller
  otherwise reaches for -- taking `@path` and opening the parquet directly --
  reads the files as they sit on disk, which a pending subset is not, and
  also assumes one file per subdirectory. Respects `minimal`, because a
  stream cannot be reshaped once handed over. The stream reads once;
  narrow the store before asking for it. {nanoarrow} moves to Imports.

## changes
- `storeRead(output = "duckdb")` and `storeRead(output = "sedona")` read
  `source_id` and `tile_index` from hive partition discovery on the store
  root instead of reading each tile directory separately and injecting the
  values as SQL literals. Tile selection (`tile_idx`, `@tile_filter`) becomes
  a partition predicate that both engines prune files on. The partition
  columns keep their types (`source_id` string, `tile_index` int32). The
  per-tile reads crashed sedona on stores with a few hundred tiles or more.
- sedonadb >= 0.4.0 is required, for its hive partition discovery. An older
  install is passed over by `"auto"` spatial engine selection, and
  `storeRead(output = "sedona")` errors on it.

## bug fixes
- The Stereo-seq GEF readers now write cell-major stores, like every other
  input. `cellbinGefInput` reads the cell-major `cellExp` copy; `binGefInput`
  reorders through a temporary spill and positions bins in grid order, keeping
  their first-appearance `bin_<id>` names. Before, each part file held one
  gene batch across all cells, so cell-windowed passes (markers, grouped
  `featStats`, PCA) rescanned the store once per window. Stores written earlier
  keep the old layout until re-imported.
- Parquet writes no longer store data.table's `sorted` / `index` attributes.
  arrow restores R attributes on read; restored onto a store read back from
  several files or after a filter they were stale, and keyed or indexed
  subsets of the collected table could return wrong rows.
- `storeWrite()` of a `parquetExprStore` or `unionParquetExprStore` into a
  `parquetExprStore`, the last expression-store writer that was not
  cell-major, now writes that layout: each file sorted by cell then feature,
  files covering disjoint cell ranges. The sort
  was computed and then discarded by the parallel dataset writer, so the
  layout differed on every run. The write is also windowed by cell, so memory
  is bounded by the window rather than by the whole output (17.9 GB peak ->
  10.8 GB writing a 300M-value store). Stores already written keep their
  layout until rewritten.
- Tile stores written from a `queryableStore` or `parquetStore` (the disk
  readers' transcript and polygon paths) no longer nest a second
  `tile_index=000/` level inside every tile directory. Each tile took the flat
  geom store's `tile_idx = 0L` default on top of its own `tile_index=<NNN>/`.
  That broke `storeRead(output = "duckdb")` ("No files found") and, with
  sedonadb >= 0.4, which discovers hive partitions, `output = "sedona"`
  (ambiguous `tile_index`). `.write_parquet()` now errors instead of nesting a
  `tile_index` level. Stores already written keep the nested layout until they
  are rewritten (#74).
- `gDirSource()` given a relative path for a directory that did not exist yet
  kept the relative path, as did every artifact written to it. Reading those
  artifacts from a different working directory (a knitted document, a
  parallel worker, after `setwd()`) then pointed at the wrong place. The path
  is now made absolute once the directory has been created. Objects created
  before this fix keep the relative paths they were saved with.

## changes
- `cellStatsParam` and `featStatsParam` are imported from GiottoClass, where
  they moved from Giotto. Requires GiottoClass >= 0.7.4. No change in behaviour.
- **View resolution follows GiottoClass 0.7.3's `resolveRecipe()`** (the
  former `materialize()` / `resolveSubobject()`), which now requires
  GiottoClass >= 0.7.3. A view is evaluated once per resolve op into the
  surviving cell set by a `resolveKeep()` method, and each backed subobject
  queues that set as one `id_filter` without being handed the gobject.
  - **The set is a lazy arrow plan**, not a collected table: a backed filter
    owner contributes `subset(owner, pred)` as a query, crops contribute
    their cell_IDs, and the steps are chained with semi-joins, so nothing is
    read until a target is collected. Backed getters (`getCellMetadata(g,
    view = )` and friends) stay lazy this way; previously they took a
    separate per-target pushdown path, and `resolveRecipe()` collected an ID
    table up front. The in-memory `vector` form is collected only if an
    in-memory subobject inside a backed object asks for it.
  - A filter whose owner is a backed store now works: the old path called
    `store[, key, drop = FALSE]`, which no store method accepts.
  - A polygon store's own attributes can be filtered on (`region ==
    "tumor"`), with `poly_ID` answering for the cell axis, as `spatValues()`
    allows in memory.
  - Backed transcript points skip filter steps, as the in-memory leaf does;
    a crop still clips their own geometry. A crop drawn in a named space now
    clips in that frame: the region projection dropped translation (it put
    it in the affine's row 3, which `affine()` ignores), so a shifted space
    clipped the wrong area. It now uses GiottoClass's `project_region()`.
  - Feature metadata and dimension reductions inherit the in-memory leaf.
    Backed feature metadata used to be given a cell_ID `id_filter` it has no
    column for.
- Dropped the `prepareIds` import. GiottoClass removed the generic in 0.7.3:
  it was an exported identity transform with no call sites here or anywhere
  else, and `parquetCoordinator`'s own methods already promote an ID set to
  the form each store wants.

# GiottoDisk 0.0.0.2

## new
- `analyzeData(parquetExprBase, scranMarkersParam)` accepts
  `comparison = "nodes"`, the streaming half of Giotto's `findNodeMarkers()`.
  A `sets` list names the clusters on each side of every branch point of a
  cluster tree; the method takes its **one** grouped moment pass and folds each
  node out of it with the existing `.pe_pool_moments()`, exactly as
  `"one_vs_rest"` already does. The accumulators are additive, so every node
  after the first costs arithmetic rather than another scan -- 35 nodes on
  169,528 cells in 5.2 s, against ~35 s for one `findMarkers()` call per node,
  and sub-linear in node count.
- `parquetCoordinator`: view + space recipe resolution for gobjects whose
  subobjects are `parquetStore`-backed. Recipe steps are pushed onto each
  store's lazy-op queue via the existing `subset()` / `crop()` /
  `spatRelate()` dispatch, so no I/O happens at coordinator time and the
  engine (arrow / duckdb / sedona) is chosen per call.
  Inherits `dataTableCoordinator`, so in-memory subobjects inside an
  otherwise-backed gobject fall through to the in-memory path. Selected
  automatically for any gobject whose `@source` inherits `gsource`.
  Cross-storage narrowing is covered: a predicate whose columns live on a
  different subobject than the target resolves through a lazy `[`-join
  when the owner is backed, and an eager `id_filter` when it is in memory.
  Requires GiottoClass >= 0.7.0.
- `snapshotSave(gDirSource, giottoMulti)` and a `snapshotDelete` cascade
  to per-child snapshots.
- `spatIDs()` / `featIDs()` methods for `parquetGeomBase`, so a backed
  geometry answers the ID question through one dispatch rather than a
  column-forcing idiom at each call site.
- `spatRelate()` methods for `parquetGeomBase`, and
  `as.data.table(parquetGeomBase, geom = c("", "wkb", "XY"))` — the `"XY"`
  vertex expansion goes through `wk::wk_coords`, with no terra
  `SpatVector` intermediate.
- Zarr input for the Xenium/Atera disk readers. `importXeniumDisk()` /
  `importAteraDisk()` now work on zarr-only output directories (the only
  format Atera will ship): transcripts, boundaries and cell metadata are
  converted from the `.zarr.zip` archives to 10x-schema parquet in a
  fingerprint-keyed cache (convert once, reuse on later imports), and
  expression streams straight from the zarr into the vault
  `parquetExprStore` with no intermediate file. Requires `Rarr` and `zip`
  (Suggests). Unzipped `.zarr` directory trees are also accepted.
- `tenxZarrInput()`: `exprInput` over `cell_feature_matrix.zarr.zip`.
  Cell-ordered batch iterator over the feature-major CSC arrays; switches
  to bounded per-cell-block rescans when the triplet buffers exceed the
  RAM budget (or nnz exceeds int32, e.g. Atera whole-transcriptome runs).
- `xeniumZarrToParquet()`: standalone zarr -> parquet converter producing
  the 10x-shipped schemas (verified column-exact against 10x parquet,
  including `transcript_id` packing and instrument FOV names), plus the
  expression triplet layout. Transcripts convert in parallel over tile
  groups (`giottodisk.par_workers` / future plan).
- `detectZarrLayout()`: versioned layout detection for zarr output
  directories; unsupported layouts (zarr v3, unknown structure) fail with
  an actionable message.
- `analyzeData(parquetExprBase, pageEnrichParam)` runs PAGE enrichment on a
  disk-backed store without densifying it, so `Giotto::runPAGEEnrich()` works
  on a backed project. It used to fail outright.

  PAGE streams because its statistic is a function of moments rather than of
  the matrix. In memory it builds a dense `geneFold = expr - mean_gene_expr`
  and then only ever asks it for a per-cell mean, a per-cell sd, and a per-cell
  mean over each cell type's marker rows -- all three recoverable from per-cell
  sums of the stored sparse values plus the per-gene reference vector, so the
  dense matrix never has to exist. Three full passes plus one per cell type,
  each of the latter reading that type's marker rows only.

  Scores match the in-memory method to ~1e-12 relative. The per-cell sd is the
  only term not bit-identical: recovering it from raw moments sums in a
  different order than `stats::sd`.

  `p_value = TRUE` is refused with an explanation -- its permutation branch is
  `n_times` x cell-types extra marker-set means, thousands of passes rather
  than one heavier one. `rankEnrichParam` and `hyperEnrichParam` are refused
  too: rank ranks each gene across every cell, so no cell chunk can be scored
  in isolation, and the hypergeometric per-cell quantile shares nothing with
  the accumulators PAGE uses.
- A `expm1` op, the inverse of the existing `log` transform: `value ->
  base^value - 1`. Sparsity-preserving, so it lowers to Acero. Written as
  `base^value - 1` rather than `expm1(value * log(base))` because the
  in-memory backends compute the former and the two are not bit-identical in
  general; arrow's `^` agrees with R's elementwise, which is what makes the
  streamed PAGE reference level exact rather than merely close.

## bug fixes
- Streaming PAGE works on a store that already carries a `@post_ops` record.
  It pushed its `expm1` and `multiply` records with `phase = "lazy"`
  unconditionally, and per adr/0002 a lazy push is refused once `@post_ops` is
  non-empty, so any such store failed with *cannot queue a lazy op after a post
  op*. The records are now appended at the end of the chain, wherever that end
  is; both have executors for the R-side carrier, so either placement computes
  the same thing.
- `createGiottoXeniumObject(backend =)` no longer errors on Xenium-format
  directories that ship no panel json. Feature metadata is generated from the
  expression matrix when the panel is absent.

## changes
- A view step now narrows every cell-keyed subobject by the same
  `cell_ID` set, backed polygon stores included, so a recipe gives the
  same answer whichever slot you read it through. A crop's `geom` picks
  what represents a cell and `engine` picks what evaluates it. Backed
  polygons previously ignored `geom = "poly"`. See `adr/0015`.
- `storeRead(x, output = "duckdb")` on a `parquetExprStore` /
  `unionParquetExprStore` now rebuilds the scan from DuckDB's own
  `read_parquet` rather than registering an Arrow scanner. DuckDB owns the
  scan, so axis ranges prune parquet row groups in the engine and reads honour
  `giottodisk.duckdb_memory_limit`, which the Arrow bridge never saw. The
  subset predicates and the `@ops` chain are applied by the same functions the
  `"query"` path uses — they are dplyr, which lowers to Acero and DuckDB
  alike — so the two outputs return the same values by construction.
  - `storeRead(pe, output = "duckdb")` with no `duckdb_params$conn` now works;
    it previously errored. An ephemeral connection is created and kept alive by
    the returned `tbl_dbi`, matching the tabular stores.
  - `callback` is now applied on this path. A callback written against Arrow
    rather than plain dplyr will error here instead of being ignored.
- `duckdb_params$name` is now honoured by the tabular and geometry stores. It
  was documented but never read by `.pstore_to_duckdb`, which always generated
  its own view name.
- `storeRead(output = "duckdb")` errors when `conn` or `name` is passed
  directly rather than inside `duckdb_params`. Both previously landed in `...`,
  which no duckdb path reads, so the setting was dropped and the caller got a
  valid `tbl_dbi` on a connection they had not chosen. Applies to the tabular
  and geometry stores as well.
  - New option `giottodisk.duckdb_in_subquery_threshold` (default 1000):
    membership predicates larger than this are registered and joined rather
    than inlined by dbplyr as a literal `IN` list.
- `.op_transform_log` computes `log(value + 1)` rather than `log1p(value)`.
  DuckDB has no `log1p` and dbplyr does not translate it, so one expression now
  serves Acero, DuckDB and the data.table executor alike. Values are unchanged
  to within one ulp.
- New vignette, *Cell windows* (`vignette("expression_windows")`): the two options that steer the window, which passes window and when, what forces one, and why it has to be the cell axis. The package's first installed vignette, so `DESCRIPTION` gains `VignetteBuilder: knitr`. Decision recorded in adr/0011; `storeChunkInfo()` carries the options.
- `Giotto (>= 4.2.4)` in `Imports:`, for the `AteraReader` class `R/convenience-atera.R` subclasses. Below that the failure is an S4 inheritance error at load rather than a version message.
- Grouped expression statistics — `analyzeData(x, featStatsParam, groups =)` and
  everything riding it, including scran marker detection — now window the scan
  by cells instead of running one arrow plan over the whole store. The aggregate
  is O(groups) either way, but a grouping puts a join in front of it whose output
  is O(nonzeros), and Acero does not spill; at atlas scale that was the failure.
  Windows are exact rather than approximate because the accumulators are
  additive, they are folded as they arrive so the retained state does not grow
  with window count, and a contiguous cell range prunes row groups (the store is
  sorted cell-major). Sized by `.recommend_chunk_size()` against free RAM, so a
  store the budget already covers is one window and behaves exactly as before.
  Ungrouped statistics are unchanged. Callers batching the **feature** axis to
  work around the old memory cost should stop: gene ids are not the sort key, so
  every batch rescanned the store in full and the cost was linear in batch
  count, not in genes per batch.
- Internal refactor, no user-visible behaviour change: cell-window
  streaming now has one seam — `.pe_windows()` (substores x their cell
  ranges), `.pe_chunk_ranges()` (a sub-range of one substore, for the parallel
  PCA band workers) and `.pe_window_store()`. The walk had been hand-rolled in
  nine places — both statistic accumulators, the `storeWrite` bake, four PCA
  passes and the band split — and the copies had drifted. All now route through
  it, and the seam is recorded in `AGENTS.md` and the `giottodisk-method` seam
  table so the next windowed verb attaches instead of copying. Verified against
  the previous implementation at every site: bitwise for PCA (`u`, `d`, `v`,
  `sdev`, `eigenvalues` and per-column magnitudes — a correlation check cannot
  see a scale change) and for the `storeWrite` bake, and to within 1 ULP for the
  float statistic accumulators, where eager folding reassociates the summation
  (see below). Integer accumulators are exact.
- One behaviour change comes with it: the R-side accumulator
  (`.pe_accum_chunked_dt()`, the path taken when `@post_ops` cannot be lowered)
  now folds each window's partial as it arrives instead of collecting one per
  window and reducing at the end. Held state drops from `O(groups x windows)` to
  `O(groups)`, so tightening the window no longer costs memory. The Acero path
  already did this.

  The one visible consequence: folding on arrival reassociates the summation, so
  a float accumulator can differ from the old reduce-at-the-end result by ~1 ULP
  (measured 1.0-1.2 ULP, max relative 2.7e-16). Counts are unaffected. Results
  are equal to tolerance, not bitwise, and comparisons across different window
  counts should be written that way.
- `analyzeData(x, featStatsParam, groups =)` resolves a grouping by `cell_ID`
  when it is named or factored by one. A per-cell vector is a payload, and
  adr/0003 keys those by on-disk id: keyed by view position it reads the wrong
  entries once `[` has narrowed the store. Cells the grouping does not name now
  drop, matching `.pe_axis_pos_map()`; no overlap at all errors. An unnamed
  vector stays positional against the current view, with a warning.
- Stereo-seq is reachable from the public entry points. `Giotto`'s
  `importStereoSeq()`, `createGiottoStereoSeqObjectBin()` and
  `createGiottoStereoSeqObjectCell()` gained a `backend =` argument that routes
  to `importStereoSeqDisk()`, mirroring what `createGiottoXeniumObject()`
  already did. `StereoSeqDiskReader` and the GEF inputs existed before this but
  had no caller. Requires `Giotto@gsource` at or past the matching commit.
- `binGefInput()` addresses `geneExp/<bin_size>/` with the group key **as
  given** (`bin100`), where it previously stripped the `bin` prefix and looked
  under `geneExp/100/`. Real GEFs carry the prefix — Giotto's in-memory reader
  hardcodes `geneExp/bin1/expression` — so the old key found nothing on an
  actual file. Callers passing a bare `"50"` must now pass `"bin50"`.
- `importStereoSeqDisk()` defaults now match `Giotto::importStereoSeq()`:
  `bin_size` is `"bin100"` (was `"bin50"`) and `gef_type` for `type = "cell"`
  is `"adjusted_cellbin"` (was `"cellbin"`). Adding `backend =` to a working
  call no longer changes which file is read.
- `StereoSeqDiskReader`'s `create_gobject()` took `gef_path` and `mask_path`
  through recursive default argument references (`gef_path = gef_path`), so
  neither auto-detected path ever reached the loader and ingest failed with
  "no .gef path provided". Both now resolve.
- `StereoSeqDiskReader`'s `load_expression()` returns `list(exprObj)`, matching
  the in-memory `StereoSeqReader`. It previously returned a bare `exprObj`.
  Both work through `setGiotto()`, so assembled objects were unaffected, but a
  reader driven piecewise — as the Stereo-seq importer vignette does — has to
  be substitutable with `backend =` set or unset.
- upstream (`Giotto@gsource`): cellBorder polygons from
  `.stereoseq_build_polygons_from_border()` now populate `unique_ID_cache`, as
  every other polygon constructor does. Left at the prototype `NA_character_`,
  the IDs get recomputed downstream with `unique(<spatVector>$poly_ID)`, which
  fails on a backend-managed giotto because `setGiotto()` has by then swapped
  the `SpatVector` for a `parquetGeomStore`. This is what made
  `createGiottoStereoSeqObjectCell(load_polygons = TRUE, backend = ...)` — the
  vignette's recommended default — error with "unique() applies only to
  vectors".
- both GEF inputs now sum records for duplicate gene names that sit in
  different chunks. A gene table is ordered by geneID, so two rows sharing a
  geneName scatter arbitrarily (a mouse `tissue.gef` has 16 such names, up to
  25400 rows apart), and `.gef_safe_chunks()` only keeps *consecutive* runs
  together. Their records were aggregated per chunk and written separately,
  so the store held two rows for one `(cell, gene)` pair — 753 of them on that
  file, inflating nnz and every marginal derived from it. Records for
  duplicated columns are now held back and flushed as one aggregated batch at
  end of stream, bounded by the duplicated genes rather than the matrix.
- for `type = "bin"`, spatial locations are built from the `(x, y) -> bin_ID`
  map accumulated during the expression stream rather than by re-reading the
  gef. Bin coordinates live inside the expression records, so the inherited
  in-memory closure had to pull the whole `geneExp/<bin>/expression` dataset
  into memory — the exact read the disk backend exists to avoid. Cellbin is
  unchanged; its coordinates come from the small `cellBin/cell` table.
- `analyzeData(parquetExprBase, varParam)` now evaluates the same Pearson
  residual as `Giotto`'s in-memory path: negative-binomial denominator
  `sqrt(mu + mu^2/theta)` with `theta = 100` (was Poisson, `sqrt(mu)`) and
  clipping to `±sqrt(n)` (was unclipped). Both omissions inflated the
  variances, so **the features selected by `calculateHVF(method =
  "var_p_resid")` change**: on a Stereo-seq cellbin sample the streaming and
  in-memory results now agree exactly, where before they shared 3% of their
  selections. Verified against an independent dense reference at
  `theta = 100`, `10` and `1e6` to 6e-15. `theta` is settable through
  `analyzeParam("var", theta = )`.
- the result gains a `mean_expr` column, for the mean-versus-variance
  diagnostic in `calculateHVF()`'s plot. Free: the gene totals are already
  computed.
- with a finite `theta` the all-zero block no longer collapses to a per-gene
  scalar (`sum_j z^2 = g_i` held only for Poisson), so it is summed over cells
  explicitly. To keep that affordable the cell totals are collapsed to their
  **unique values with multiplicities**, since the term depends on a cell only
  through `mu_ij = g_i c_j / T`. Measured on `C04687E314.tissue.gef`: bin1 has
  60 unique totals across 5,043,144 bins, turning a 1.3e11 product into 1.6e6.
  The gene axis is chunked so the intermediate stays bounded when a dataset
  has many distinct totals (cellbin: 2,789 across 7,527 cells).
- `DESCRIPTION` now carries a `Remotes:` field pinning the upstream development
  branches this package builds against (`GiottoClass@gsource`, `Giotto@gsource`,
  `GiottoUtils@dev`, `drieslab/tilework`), so `remotes::install_github()` and
  `pak` resolve them without a manual install order. Note that Giotto's general
  integration branch is `suite_dev`, not `dev`, and does not satisfy this
  package. Why each pin exists, and what has to land upstream before it can be
  dropped, is in *Upstream branch pins* in `AGENTS.md`.
- `parquetExprStore` no longer has a `@chunk_size` slot. The streaming window is
  derived per read instead of stored, because it depends on free RAM — a
  property of the machine doing the reading, so a value baked in at write time
  was stale as soon as the store moved. Two options steer it:
  `giottodisk.chunk_ram_frac` scales the RAM budget every streaming pass works
  from (default 0.25), and `giottodisk.chunk_size` pins an absolute window.
- new `@stats` slot on `parquetExprStore`: per-axis marginal nonzero counts,
  keyed by on-disk id and filled by `storeWrite()`. Invariant under `[`, so a
  view's nonzero count is exact on either axis without touching the data.
  `parquetExprStore(scan_stats = TRUE)` fills them for a handle attached to
  Parquet written elsewhere; without them, consumers fall back to counting.
- `analyzeData(featStatsParam)` and `analyzeData(cellStatsParam)` now apply the
  store's op chain. They previously read the stored Parquet directly and
  ignored any queued normalization, so **results change for a normalized
  store** — they were reporting statistics on unnormalized values.
- on those same verbs, `detection_threshold` no longer reduces `total_expr` or
  `mean_expr`. It gates `nr_cells` / `nr_feats` and `mean_expr_det` only,
  matching Giotto, where the threshold selects which entries count as detected
  and never modifies a magnitude that participates.
- `processData(x, libraryNormParam(...))` appends a scaling record rather than
  rewriting an earlier one. Re-running now composes: the same `scalefactor` is a
  no-op, and a new one applies the ratio. Previously it replaced in place, which
  rewrote the earlier record underneath any intervening step.
- op records renamed: `norm_libsize` is now `multiply`, carrying an `axis`
  (`"cell"` / `"feat"` / `"all"`). The old name described the verb that produced
  it rather than the operation. `norm_libsize_log` was earlier split into
  independent `norm_libsize` and `log` records — either can be used alone, in
  either order.
- `sc_recommend_chunk()` is no longer exported. Its value had no user-facing
  destination once `@chunk_size` was removed; use `storeChunkInfo()` to see what
  a store's windows come out to.

## new
- `storeChunkInfo()` reports how a store's streaming windows are chosen — the
  view's shape and density, whether marginals are cached, detected free RAM, and
  the resulting window across RAM budgets for both read shapes (a chunk landing
  in a sparse matrix versus a collected triplet frame, which differ ~4x in
  bytes per stored value).
- Halko PCA accepts `scale = TRUE`, applied without densifying.
- an `add` op is registered as a refused stub for a future centred-display path;
  both executors reject it, and nothing emits one.
- `adr/` — architecture decision records, for why a choice was made and what was
  rejected. See `adr/README.md`.

## bug fixes
- library normalization derived its scale factors from raw column sums even when
  a `log` preceded the norm in the chain, so the factors were for the wrong
  quantity and normalized columns did not sum to the scale factor. They are now
  taken from the values the record actually multiplies.
- the gram-eigen to Halko fallback passed `ncp` where `k` was expected and
  errored for every input, so the fallback never worked.
- `analyzeData(featStatsParam / cellStatsParam)` on a `unionParquetExprStore`
  ignored the parent's op chain entirely, since union substores carry no ops by
  constraint.
- stores produced by `calculateOverlap()`'s COO path were returned without
  cached marginals, because they write Parquet directly rather than through
  `storeWrite()`.

## enhancements
- the per-axis statistic verbs (QC feature/cell stats, HVF) share one grouped
  accumulator pass instead of three near-duplicate aggregates, and a union runs
  as a single Acero plan rather than one plan per substore. Measured 2.1x at
  four substores and 5.1x at sixteen; 11.3x end to end on union `cov_loess`.
- the R-side statistics path reads in cell windows rather than collecting a
  whole store, so it is bounded by the window instead of by the data.
- `filterData()` routes through the same accumulator, picking up the union
  speedup and dropping its serial per-substore loop.
- Halko and gram-eigen PCA no longer require a normalization recipe or
  `feats_to_use`; both run on whatever the store holds.
