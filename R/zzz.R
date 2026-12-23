# Run on library loading


.onAttach <- function(libname, pkgname) {
    # check_ver <- getOption("giotto.check_version", TRUE)
    # if (isTRUE(check_ver)) {
    #     GiottoUtils::check_github_suite_ver("GiottoDisk")
    #     options("giotto.check_version" = FALSE)
    # }

    # initialize options
    # -- file testing
    init_option("giottodisk.uri_test_exists", FALSE)
    # -- default formats
    init_option("giotto.gdsrc_sparsematrix_format", "parquetExpr")
    init_option("giotto.gdsrc_densematrix_format",  "h5")
    init_option("giotto.gdsrc_spatvector_format",   "parquetGeom")
    init_option("giotto.gdsrc_dataframe_format",    "parquet")
    # -- random IDs
    init_option("giottodisk.uid_include_node", FALSE)
    init_option("giottodisk.uid_include_pid", TRUE)
    # -- arrow schema
    init_option("giottodisk.arrow_timestamp_locale", "us")
    # -- parquet writer compression. See .parquet_compression() in
    #    utils-arrow.R. Snappy default keeps reads fast; switch to
    #    "zstd" for ~30-40% smaller files at a small CPU cost.
    init_option("giottodisk.parquet_compression", "snappy")
    # -- threads qs2 uses to write and read a snapshot; NULL is up to 8,
    #    leaving one core free.
    init_option("giottodisk.snapshot_threads", NULL)
    # -- points are their x_index/y_index; TRUE also writes a WKB `geom`
    #    column (GeoParquet) for outside tools. Never read back. adr/0029.
    init_option("giottodisk.points_wkb", FALSE)
    # -- dump management
    init_option("giottodisk.artifact_dump", file.path(tempdir(), "gdisk_dump"))
    init_option("giottodisk.adopt_external", FALSE)
    # -- duckdb: giottodisk.duckdb_memory_limit is left unset, so the limit
    #    follows the memory budget (see .duckdb_connect())
    # Above this many ids, an axis membership predicate is registered and
    # joined rather than inlined by dbplyr as a literal IN list. Distinct from
    # the sedona threshold below, which covers the tabular stores' SQL on
    # both engines; both are set at the measured crossover.
    init_option("giottodisk.duckdb_in_subquery_threshold", 100L)
    # -- plot
    init_option("giottodisk.plot_sample_max", 1e5)
    # -- sedona SQL translation
    # above this many ids, a SQL `%in%` is registered and matched by subquery
    init_option("giottodisk.sedona_in_subquery_threshold", 100L)
    # -- compiled kernels (GiottoKernels, Suggests). Used when installed;
    #    FALSE forces the R implementation.
    init_option("giottodisk.use_kernels", TRUE)
    # -- Rust ingest backend (GiottoIngest, Suggests). Used when installed
    #    for tiled transcript writes; FALSE forces the R implementation.
    init_option("giottodisk.use_ingest", TRUE)
}
