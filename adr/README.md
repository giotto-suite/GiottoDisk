# Architecture Decision Records

One file per architectural decision, dated and immutable. An ADR records *why a
choice was made at a point in time*, including what was rejected and what the
choice costs. It is history, not documentation of current behaviour.

## Why these exist alongside the other docs

GiottoDisk already documents architecture in three places. ADRs answer a
question none of them do, so keep the boundary sharp:

| Doc | Answers | Tense |
|---|---|---|
| `AGENTS.md` | What invariants hold right now, and where the code is | present, terse |
| `vignettes/articles/design.Rmd` | How the architecture works and hangs together | present, narrative |
| `vignettes/articles/roadmap.Rmd` | What we intend to change | future |
| `adr/` (here) | Why we chose this over the alternatives, and when | past, immutable |

Practical test for where something belongs:

- "`nrow()` returns a double" → AGENTS.md (invariant a code change must respect).
- "The lazy op system composes ops in order at read time" → design.Rmd.
- "We plan to move the norm ops back onto `@ops`" → roadmap.Rmd.
- "We rejected a positional row index because a 2B-row index costs ~16GB" → ADR.

The overlap is intentional and one-directional: AGENTS.md and design.Rmd state
the *outcome* of an ADR without rehearsing the argument; the ADR is where the
argument and the discarded options live. When they disagree, AGENTS.md wins for
current behaviour and the ADR wins for intent — and the disagreement is itself a
signal that a superseding ADR is owed.

## Writing one

1. Copy `0000-template.md` to `NNNN-short-kebab-title.md`, taking the next free
   number. Numbers are record order, not decision order — an ADR backfilled
   today for a 2025 decision still takes the next number and carries the older
   date.
2. Fill it in. Keep it to a page; if it needs more, the extra belongs in
   design.Rmd and the ADR should link to it.
3. Add a row to the index below.

## Amending one

An accepted ADR is not edited, with two exceptions: its `Status` line, and links
added to it (`Superseded by`). Everything else changes by writing a new ADR that
supersedes it. A wrong ADR that got reversed is more useful than no record of
the reversal.

Statuses: **Proposed** · **Accepted** · **Superseded by NNNN** · **Reversed**
(tried, undone, nothing replaced it) · **Deprecated** (still true, no longer
load-bearing).

## Scope — what earns an ADR

Something an outsider (or you in six months) would otherwise change by accident.
Roughly: a decision that constrains future code, was contested or non-obvious,
or has a cost worth remembering.

Not: bug fixes, refactors that preserve behaviour, or naming conventions
(those go in AGENTS.md "Conventions").

## Finding these

The index below is the fallback. The primary path is a pointer **from the code
the decision constrains** — `adr/NNNN` in a comment at the site someone would
edit. That is where an ADR gets read: at the moment you are about to change the
thing, not while browsing.

So when you add one, add the pointer too, and put it where the tempting edit
would be made rather than where the topic is documented. Every ADR here has at
least one.

## Index

| # | Title | Status | Date |
|---|---|---|---|
| [0001](0001-no-positional-row-indexing.md) | No positional row indexing | Accepted | 2026-04-17 |
| [0002](0002-post-ops-phase-split.md) | Two-phase `@ops` / `@post_ops` split on `parquetExprStore` | Superseded by 0005 | 2026-07-22 |
| [0003](0003-op-payloads-keyed-by-on-disk-id.md) | Op payloads keyed by on-disk id; `[` needs no subset slicing | Accepted | 2026-07-22 |
| [0004](0004-op-machinery-roles.md) | Op machinery roles, and the invariants that connect them | Accepted | 2026-08-07 |
| [0005](0005-ops-is-the-pre-materialization-prefix.md) | `@ops` is the pre-materialization prefix, not the set of lowerable ops | Accepted | 2026-08-07 |
| [0006](0006-view-state-is-not-chain-state.md) | View state is not chain state; window-dependent ops bake at push time | Accepted | 2026-08-07 |
| [0007](0007-altrep-range-indexing.md) | HDF5 slice reads index with `lo:hi`, not `seq.int()` | Accepted | 2026-05-30 |
| [0008](0008-axis-predicate-shapes.md) | Arrow axis predicates never add a range "for good measure" | Accepted | 2026-06-12 |
| [0009](0009-threshold-selects-population.md) | Detection thresholds gate counts, not magnitudes | Accepted | 2026-08-07 |
| [0010](0010-gef-ingest-is-one-pass.md) | GEF ingest is a single pass: duplicates defer, coordinates ride out | Superseded by 0017 | 2026-08-11 |
| [0011](0011-cell-windowing-over-spill.md) | Cell windowing over spill for a large grouped join | Accepted | 2026-08-20 |
| [0012](0012-one-predicate-classifier-many-carriers.md) | Expression-store scan modifications are written once, in dplyr, for every carrier | Accepted | 2026-08-24 |
| [0013](0013-no-second-stat-accumulator-engine.md) | No second stat accumulator engine: the win is per-window overhead, and it is small | Accepted | 2026-09-03 |
| [0015](0015-view-steps-resolve-to-an-id-set.md) | A view step resolves to an ID set; the coordinator models the cell axis | Accepted | 2026-09-09 |
| [0017](0017-gef-ingest-writes-cell-major.md) | GEF ingest writes cell-major: `cellExp` for cellbin, a stripe spill for bin | Accepted | 2026-09-28 |
| [0018](0018-sorted-write-by-cell-window.md) | A parquet expression write sorts per cell window and writes each window itself | Accepted | 2026-09-28 |
| [0019](0019-overlap-carrier-is-a-queryable-store.md) | The overlap is a queryableStore carrier, built and aggregated in SQL engines | Accepted | 2026-10-06 |
| [0020](0020-edge-statistics-contract-and-histogram-thresholds.md) | Edge statistics cross backends as sufficient statistics; order statistics come from streamed histograms | Accepted | 2026-10-16 |
| [0021](0021-crop-selects-by-centroid-culls-are-optimizer-steps.md) | A crop selects by centroid; a cull is an optimizer step and never decides membership | Accepted | 2026-10-27 |
| [0022](0022-bins-go-to-the-polygon-covering-them.md) | A bin goes to one polygon: the one holding its centre, else the one covering most of it | Proposed | 2026-11-04 |
| [0023](0023-registry-versions-by-exclusive-create.md) | The registry is committed as numbered versions by exclusive create; edits only create records or add tags | Proposed | 2026-11-09 |
| [0024](0024-save-described-beside-it-delete-keeps-folder.md) | A save is described in a file beside it; deleting one keeps its folder | Proposed | 2026-11-09 |
| [0025](0025-prune-keeps-recently-deleted-snapshots.md) | A prune keeps what recently deleted snapshots reached | Proposed | 2026-11-11 |
| [0026](0026-sedona-planar-engineering-crs.md) | Sedona reads CRS-less stores in a planar engineering CRS; files stay `crs: null` | Proposed | 2026-11-23 |
| [0027](0027-registry-records-are-folders-committed-by-rename.md) | Registry records are folders, created by renaming a complete folder onto their name | Proposed | 2026-12-09 |
| [0028](0028-point-networks-built-per-patch-not-stored.md) | Point networks are built per patch when read, never stored | Proposed | 2026-12-15 |
| [0029](0029-points-are-their-coordinates.md) | A points store is its coordinates; WKB is an opt-in export column | Proposed | 2026-12-21 |

## Backfill candidates

Decisions already argued out elsewhere in the repo or in commit messages, not
yet written up. Not a queue — write one when it next comes up in conversation,
so the ADR captures the argument while it is fresh.

- **`spat_relate` engine precedence** (per-call > option > auto sedona >
  duckdb > terra) and why the narrow path caches ids as an `id_filter` op
  rather than using a tuple-IN subquery (DataFusion does not support it).
- **Manifest concurrency: compare-and-swap on a single JSON**, with the
  append-only chain deferred. Trigger for revisiting is concurrent users, not
  artifact count.
- **`overlapToMatrix` joins string ids to integers before aggregating.**
  Aggregating strings first leaves dangling `utf8_view` buffers at scale — an
  Arrow constraint, not a preference.
- **`parquetExprStore` schema is 4-column with `source_id` load-bearing**, and
  union `storeRead` uses one composite `source_id`-aware filter rather than
  wrapping per substore.
- **Tabular growth is column-add only** (row set fixed at ingest;
  re-segmentation is a new dataset), which is why sidecar + compact was chosen
  over Iceberg/DuckLake.
- **Transpose is view state, not a chain step** (`@transposed` slot, flipped by
  `t()`). Safe because ops name semantic axes bound to on-disk columns, never
  logical positions — the same guarantee that makes `@cell_idx` / `@gene_idx`
  slots. Holds only while the expression chain has no positional op.
