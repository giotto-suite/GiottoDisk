# Checks the filesystem behaviour registry commits rely on (adr/0027): a
# folder renamed onto a name that already holds a full folder is refused, so
# of writers racing for one name exactly one wins. Base R only. The folder
# under test is RACE_DIR, else tempdir().

root <- Sys.getenv("RACE_DIR", tempdir())
dir.create(root, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(root)
cat("R", as.character(getRversion()), "on", R.version$platform, "\n")
cat("folder under test:", root, "\n")

stage <- function(name, who) {
    d <- file.path(root, name)
    dir.create(d)
    writeLines(as.character(who), file.path(d, "record.json"))
    d
}

# a rename onto a full folder is refused, and its contents stay
taken <- stage("taken", "first")
t0 <- Sys.time()
moved <- suppressWarnings(file.rename(stage("second", "second"), taken))
waited <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("rename onto a full folder: %s (%.1f s)\n",
    if (moved) "REPLACED" else "refused", waited))
stopifnot(!moved, readLines(file.path(taken, "record.json")) == "first")

# informational: a rename onto an empty folder
dir.create(file.path(root, "empty"))
cat("rename onto an empty folder:", if (suppressWarnings(file.rename(
    stage("third", "third"), file.path(root, "empty")))) "replaced" else
    "refused", "\n")

cat("hard links:", if (suppressWarnings(file.link(
    file.path(taken, "record.json"), file.path(root, "link.json")))) "yes" else
    "no", "\n")

# Writers race for the same names, checking the name first as the package
# does; the rename decides when two pass the check together.
writers <- 4L
rounds <- 100L
cl <- parallel::makeCluster(writers)
on.exit(parallel::stopCluster(cl), add = TRUE)
won <- parallel::parLapply(cl, seq_len(writers), function(who, root, rounds) {
    vapply(seq_len(rounds), function(r) {
        st <- file.path(root, sprintf("stage_%d_%d", who, r))
        dir.create(st)
        writeLines(as.character(who), file.path(st, "record.json"))
        target <- file.path(root, sprintf("v%03d", r))
        ok <- !dir.exists(target) && suppressWarnings(file.rename(st, target))
        if (!ok) unlink(st, recursive = TRUE)
        ok
    }, logical(1L))
}, root = root, rounds = rounds)
winners <- Reduce(`+`, lapply(won, as.integer))
owner <- vapply(seq_len(rounds), function(r) {
    as.integer(readLines(file.path(root, sprintf("v%03d", r), "record.json")))
}, integer(1L))
right <- vapply(seq_len(rounds), function(r) won[[owner[r]]][r], logical(1L))
cat(sprintf("race: %d writers, %d names; winners per name: %s; content is the winner's: %s\n",
    writers, rounds, paste(sort(unique(winners)), collapse = ","), all(right)))
stopifnot(all(winners == 1L), all(right))
cat("OK\n")
