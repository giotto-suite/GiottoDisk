# Tests for snapshotSave/snapshotLoad on giottoMulti.
#
# A multi save writes one .rds at the multi vault and one per-child .rds in
# each child's vault, named "<multi_name>_<child_name>". The multi .rds
# carries the entire reconstituted topology — load is one readRDS().
#
# These tests require a build of GiottoClass that carries @source on
# giottoMulti (gmulti branch).

skip_if_not_installed("GiottoClass")
skip_if_not_installed("GiottoData")

skip_if(
    !"source" %in% methods::slotNames("giottoMulti"),
    "GiottoClass lacks @source on giottoMulti (pre-gmulti build)"
)

.mk_test_multi <- function(td) {
    g1 <- GiottoData::loadGiottoMini("visium", verbose = FALSE)
    g2 <- GiottoData::loadGiottoMini("visium", verbose = FALSE)

    src_multi <- gDirSource(file.path(td, "multi_proj"))
    src1 <- gDirSource(file.path(td, "sample1_proj"))
    src2 <- gDirSource(file.path(td, "sample2_proj"))
    g1@source <- src1
    g2@source <- src2

    GiottoClass::createGiottoMulti(
        list(s1 = g1, s2 = g2),
        source = src_multi
    )
}


test_that("snapshotSave(gDirSource, giottoMulti) writes multi + per-child snapshots", {
    td <- tempfile("multi_snap_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    snapshotSave(mg@source, mg, verbose = FALSE)

    # Multi vault gets one snapshot
    multi_name <- .gdsrc_snapshot_names(.snap_gsdir(mg@source@path))
    expect_length(multi_name, 1L)

    # Each child vault gets <multi_name>_<child_name>
    for (child_name in names(mg@objects)) {
        expect_identical(
            .gdsrc_snapshot_names(.snap_gsdir(mg@objects[[child_name]]@source@path)),
            paste0(multi_name, "_", child_name)
        )
    }
})


test_that("a giottoMulti snapshot carries its own manifest and history", {
    td <- tempfile("multi_sidecars_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    mg <- GiottoClass::recordGiottoStep(mg, fn = "multiStep")
    mg <- snapshotSave(mg@source, mg, name = "snap_v1", verbose = FALSE)

    snap_dir <- dirname(.snap_file(mg@source@path, "snap_v1"))
    expect_true(all(file.exists(file.path(snap_dir,
        c("manifest.json", "history.ndjson", "snapshot.json")))))

    m <- objManifest(mg@source, "snap_v1")
    expect_false(GiottoClass::manifestDiff(objManifest(mg), m)$changed)
    h <- objHistory(mg@source, "snap_v1")
    expect_identical(h[[length(h)]]$fn, "multiStep")
})


test_that("a giottoMulti snapshot records its samples' snapshots as members", {
    td <- tempfile("multi_members_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    mg <- snapshotSave(mg@source, mg, name = "snap_v1", verbose = FALSE)
    child_tags <- vapply(mg@objects, .gdsrc_obj_snapshot, "")
    row <- snapshotInfo(mg@source, name = "snap_v1")
    expect_identical(row$members[[1]], child_tags)
    expect_length(row$parents[[1]], 0L)
    expect_identical(child_tags[["s1"]],
        snapshotInfo(mg@objects$s1@source, name = "snap_v1_s1")$tag)

    # the next save follows the multi's own line; members are the new ones
    mg <- snapshotSave(mg@source, mg, name = "snap_v2", verbose = FALSE)
    row2 <- snapshotInfo(mg@source, name = "snap_v2")
    expect_identical(row2$parents[[1]], row$tag)
    expect_identical(row2$members[[1]],
        vapply(mg@objects, .gdsrc_obj_snapshot, ""))
    expect_false(any(row2$members[[1]] %in% child_tags))
})


test_that("a giottoMulti's own networks go to its project, tagged by its snapshot", {
    td <- tempfile("multi_nets_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    all_ids <- GiottoClass::spatIDs(mg)
    coords <- matrix(seq_len(2L * length(all_ids)), ncol = 2L,
        dimnames = list(all_ids, c("Dim.1", "Dim.2")))
    mg <- GiottoClass::setDimReduction(mg, GiottoClass::createDimObj(
        coordinates = coords, name = "pca", method = "pca",
        spat_unit = "cell", feat_type = "rna"), verbose = FALSE)
    ids <- all_ids[1:40]
    g <- igraph::graph_from_data_frame(data.frame(from = ids[-40],
        to = ids[-1], distance = 1, weight = 1), directed = TRUE)
    nn <- GiottoClass::createNearestNetObj(name = "sNN.joint", network = g,
        nn_type = "sNN", spat_unit = "cell", feat_type = "rna")
    # written to the multi's project when set
    mg <- GiottoClass::setNearestNetwork(mg, nn, verbose = FALSE)
    expect_true(inherits(mg@nn_network$cell$rna$sNN$sNN.joint@network,
        "dataStore"))

    mg <- snapshotSave(mg@source, mg, name = "snap_v1", verbose = FALSE)
    net <- mg@nn_network$cell$rna$sNN$sNN.joint@network
    expect_true(inherits(net, "dataStore"))
    expect_true(sourceContains(mg@source, net))

    # tagged by the multi snapshot, so a prune keeps it
    tag <- snapshotInfo(mg@source, name = "snap_v1")$tag
    reg <- as.data.frame(mg@source)
    expect_true(tag %in% unlist(reg$giottosave[reg$uid == net@uid]))
    sourcePrune(mg@source)
    mg2 <- snapshotLoad(mg@source, name = "snap_v1")
    back <- GiottoClass::getNearestNetwork(mg2, nn_type = "sNN",
        name = "sNN.joint", output = "data.table")
    expect_identical(nrow(back), 39L)
})


test_that("snapshotLoad reconstitutes the giottoMulti with children intact", {
    td <- tempfile("multi_load_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    snapshotSave(mg@source, mg, verbose = FALSE)

    mg2 <- snapshotLoad(mg@source)
    expect_s4_class(mg2, "giottoMulti")
    expect_identical(names(mg2@objects), c("s1", "s2"))

    # children retain their own sources (compare basenames — macOS
    # /var/folders is a symlink to /private/var/folders so absolute
    # paths differ post-normalize).
    expect_identical(basename(mg2@objects$s1@source@path), "sample1_proj")
    expect_identical(basename(mg2@objects$s2@source@path), "sample2_proj")
    expect_identical(basename(mg2@source@path), "multi_proj")
})


test_that("snapshotSave on a multi with in-memory child writes only the multi snapshot", {
    td <- tempfile("multi_inmem_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    g1 <- GiottoData::loadGiottoMini("visium", verbose = FALSE)
    src_multi <- gDirSource(file.path(td, "multi_proj"))
    # No child source — child is in-memory only
    mg <- GiottoClass::createGiottoMulti(
        list(only = g1),
        source = src_multi
    )

    snapshotSave(mg@source, mg, verbose = FALSE)

    expect_length(.gdsrc_snapshot_names(.snap_gsdir(mg@source@path)), 1L)
    expect_length(snapshotInfo(mg@source)$members[[1]], 0L)

    # No per-child vault created since child has no @source
    expect_false(dir.exists(file.path(td, "only_proj")))
})


test_that("snapshotDelete on a giottoMulti cascades to per-child snapshots", {
    td <- tempfile("multi_delete_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    snapshotSave(mg@source, mg, name = "snap_v1", verbose = FALSE)

    # Pre-condition: multi + per-child snapshots all exist on disk
    multi_rds <- .snap_file(mg@source@path, "snap_v1")
    s1_rds <- .snap_file(mg@objects$s1@source@path, "snap_v1_s1")
    s2_rds <- .snap_file(mg@objects$s2@source@path, "snap_v1_s2")
    expect_true(all(file.exists(c(multi_rds, s1_rds, s2_rds))))

    # Delete the multi → per-child snapshots are removed too
    snapshotDelete(mg@source, "snap_v1")
    expect_false(file.exists(multi_rds))
    expect_false(file.exists(s1_rds))
    expect_false(file.exists(s2_rds))
})


test_that("snapshotDelete cascade is best-effort: parent removed even if a child fails", {
    td <- tempfile("multi_delete_be_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    snapshotSave(mg@source, mg, name = "snap_v1", verbose = FALSE)

    # Pre-emptively delete one child snapshot to force a cascade failure
    s1_rds <- .snap_file(mg@objects$s1@source@path, "snap_v1_s1")
    unlink(dirname(s1_rds), recursive = TRUE)
    multi_rds <- .snap_file(mg@source@path, "snap_v1")
    s2_rds <- .snap_file(mg@objects$s2@source@path, "snap_v1_s2")
    expect_true(file.exists(multi_rds))
    expect_true(file.exists(s2_rds))

    # Best-effort: warn on missing s1 cascade, still delete multi + s2
    expect_warning(snapshotDelete(mg@source, "snap_v1"),
                   "child snapshot 'snap_v1_s1'.*failed")
    expect_false(file.exists(multi_rds))
    expect_false(file.exists(s2_rds))
})


test_that("multi snapshotSave overwrite gate fires on name collision", {
    td <- tempfile("multi_overwrite_"); dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    mg <- .mk_test_multi(td)
    snapshotSave(mg@source, mg, name = "snap_v1", verbose = FALSE)

    expect_error(
        snapshotSave(mg@source, mg, name = "snap_v1", verbose = FALSE),
        "already exists"
    )

    expect_no_error(
        snapshotSave(mg@source, mg, name = "snap_v1",
            overwrite = TRUE, verbose = FALSE)
    )
})
