# 0027. Registry records are folders, created by renaming a complete folder onto their name

- **Status:** Proposed
- **Date:** 2026-12-09
- **Supersedes:** the commit by hard link in 0023, and its "Left open"
- **Superseded by:** —

## Context

adr/0023 commits a registry version by hard-linking a complete temp file to
`giottodir.<n>.json`, which fails if the name is taken. FAT, exFAT, many SMB
shares and synced folders have no hard links, so commits there stopped with an
explanation, and `options(giottodisk.commit_by_rename = TRUE)` let one process
write. Its "Left open" proposed `mkdir` claims for several writers, at the
cost of a claim visible before its content and a `base` chain to cover it.

A rename onto a folder that has a file in it fails: POSIX `rename()` requires
the target folder to be empty, and `MoveFileExW`, which R's `file.rename()`
calls on Windows with `MOVEFILE_REPLACE_EXISTING`, reports an error whenever
the target is an existing folder. So a folder renamed onto a name is
create-if-absent for complete content, without hard links.

Measured on macOS, 2026-12-09: eight processes renaming staged folders onto
the same 300 names gave exactly one winner per name, with the winner's
content, on exFAT, FAT32 and APFS; hard links failed on exFAT and FAT32. The
registry tests and the two-process tagging race pass with the project on
exFAT and FAT32. On Windows (CI, NTFS and exFAT) the same race of four
processes over 100 names gave one winner per name.

## Decision

Every registry key, a version `registry/<n>` or an edit
`_pending/edit_<host>_<pid>_<id>`, is a folder holding one file,
`record.json`. A record is staged complete in `_tmp/` and renamed onto its
key; it is removed by renaming it into `_tmp/` first. Versions live in
`registry/`, not beside the stub as `giottodir.<n>`, where they read as
versions of `giottodir.json`. This is schema v4. Hard links and
`giottodisk.commit_by_rename` are gone.

## Consequences

- One mechanism on every filesystem, and several writers are safe on FAT and
  exFAT. A name appears only with its content, so the `base` chain 0023 left
  open is not needed.
- Every writer of a project must use the same mechanism: a writer creating
  `giottodir.5.json` and one creating `registry/5/` both succeed. Schema v4
  keeps v3 writers out. Never choose the mechanism per machine or per
  filesystem.
- A rename onto an *empty* folder succeeds (POSIX, and Windows with POSIX
  rename semantics). A key must never be emptied in place, which is why
  deletion renames it away first. Anything else that removes registry
  records — GiottoLens' import undo does — must do the same.
- R on Windows retries an access-denied rename ten times, 500 ms apart. A
  taken name is checked before renaming, so only a writer losing a race in
  that instant waits the 5 s.
- NFS can report a retried rename as failed after it went through. The staged
  folder is unique to the call, so if it is gone, the commit counts.
- Each record costs a folder and a file. On exFAT with large clusters each
  takes a cluster; edits are removed one version after they are applied.
- macOS writes `._` files beside entries on FAT and exFAT. Listings use
  anchored patterns and never see them; orphans are harmless.
- Not covered: synced folders shared between machines, durability without
  `fsync`, and exFAT's lack of a journal.
- The storage seam is unchanged: folders are how the local backend stores a
  key, and a remote backend still maps a key to one object.

## Alternatives considered

- **Keep hard links, fall back to folders where they fail:** two mechanisms
  on one project commit the same version under two names; it would need the
  choice recorded per project, for no gain over one mechanism.
- **`mkdir` claims with a recorded base (0023 "Left open"):** the claim is
  visible before its content, so a writer can build on an older version and
  every version must name its base.
- **A lock (`filelock`, `fcntl`, a `mkdir` lock):** rejected in 0023; a lock
  serialized the fold but not the stale reads, and leaves stale locks.
- **A rename that refuses an existing file (`renamex_np`, `renameat2`):**
  compiled code per OS, and not on NFS.

## References

`R/class-gsource.R` (storage functions), `R/methods-sourceSchema.R`
(`.gdsrc_upgrade_3_to_4`), `tests/testthat/test-registry-commits.R`,
`.github/workflows/registry-rename.yml`; Microsoft's `MoveFileExW`
documentation; R's `src/gnuwin32/extra.c` (`Rwin_wrename`).
