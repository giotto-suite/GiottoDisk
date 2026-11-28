# .fork_safely(): the guard around every forked map.

skip_on_os("windows")

test_that("NULL results from live children pass through", {
    res <- GiottoDisk:::.fork_safely(parallel::mclapply(1:2,
        function(i) NULL, mc.cores = 2L, mc.preschedule = FALSE))
    expect_identical(res, list(NULL, NULL))
})

test_that("a child that dies stops with an error", {
    die <- function(i) {
        if (i == 2L) tools::pskill(Sys.getpid(), tools::SIGKILL)
        i
    }
    expect_error(
        GiottoDisk:::.fork_safely(parallel::mclapply(1:2, die,
            mc.cores = 2L, mc.preschedule = FALSE)),
        "exited without a result"
    )
    expect_error(
        GiottoDisk:::.fork_safely(
            parallel::mccollect(parallel::mcparallel(die(2L)))),
        "exited without a result"
    )
})

test_that("garbage nanonext contexts are finalized before the fork", {
    skip_if_not_installed("nanonext")
    local({
        ctx <- nanonext::context(nanonext::socket("req"))
        NULL
    })
    res <- GiottoDisk:::.fork_safely(parallel::mclapply(1:2, function(i) {
        gc()
        i
    }, mc.cores = 2L, mc.preschedule = FALSE))
    expect_identical(res, list(1L, 2L))
})
