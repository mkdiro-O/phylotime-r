# ── Helper to generate random input data of any size ──
random_input <- function(n_subjects = 3, n_otus = 5, n_times = 2,
                         n_samples_per = 1, seed = 42) {
    set.seed(seed)
    n_rows <- n_subjects * n_times * n_samples_per
    x <- matrix(
        rpois(n_rows * n_otus, lambda = 10),
        nrow = n_rows, ncol = n_otus,
        dimnames = list(NULL, paste0("OTU", seq_len(n_otus)))
    )
    subjects <- paste0("S", seq_len(n_subjects))
    time_labels <- paste0("T", seq_len(n_times))

    subject_id <- rep(rep(subjects, each = n_samples_per), n_times)
    timepoint <- rep(time_labels, each = n_subjects * n_samples_per)

    list(x = x, subject_id = subject_id, timepoint = timepoint,
         subjects = subjects, time_labels = time_labels)
}

# ── build_array ──

test_that("build_array dimensions match inputs", {
    for (ns in c(1, 3, 10)) {
        for (nt in c(1, 2, 7)) {
            for (no in c(1, 5, 20)) {
                d <- random_input(n_subjects = ns, n_otus = no, n_times = nt)
                arr <- phylotime:::build_array(
                    d$x, d$subject_id, d$timepoint, d$subjects, d$time_labels
                )
                expect_equal(dim(arr), c(ns, no, nt))
            }
        }
    }
})

test_that("build_array preserves dimnames", {
    d <- random_input(n_subjects = 4, n_otus = 8, n_times = 3)
    arr <- phylotime:::build_array(
        d$x, d$subject_id, d$timepoint, d$subjects, d$time_labels
    )
    expect_equal(dimnames(arr)[[1]], d$subjects)
    expect_equal(dimnames(arr)[[2]], colnames(d$x))
    expect_equal(dimnames(arr)[[3]], d$time_labels)
})

test_that("build_array values are non-negative when input is non-negative", {
    d <- random_input(n_subjects = 5, n_otus = 10, n_times = 4)
    arr <- phylotime:::build_array(
        d$x, d$subject_id, d$timepoint, d$subjects, d$time_labels
    )
    expect_true(all(arr >= 0))
})

test_that("build_array averages replicates correctly", {
    x <- matrix(c(10, 20, 30, 1, 2, 3), nrow = 3, ncol = 2,
                dimnames = list(NULL, c("OTU1", "OTU2")))
    arr <- phylotime:::build_array(
        x, c("S1", "S1", "S2"), c("T1", "T1", "T1"),
        c("S1", "S2"), c("T1")
    )
    # S1 has two replicates at T1: (10,1) and (20,2) -> mean = (15, 1.5)
    expect_equal(arr["S1", "OTU1", "T1"], 15)
    expect_equal(arr["S1", "OTU2", "T1"], 1.5)
})

test_that("build_array fills zeros for missing subject-timepoint pairs", {
    x <- matrix(c(10, 1), nrow = 1, ncol = 2,
                dimnames = list(NULL, c("OTU1", "OTU2")))
    arr <- phylotime:::build_array(
        x, "S1", "T1",
        c("S1", "S2"), c("T1", "T2")
    )
    # S2 at T1 and both subjects at T2 have no data -> zeros
    expect_equal(arr["S2", "OTU1", "T1"], 0)
    expect_equal(arr["S1", "OTU1", "T2"], 0)
    expect_equal(arr["S2", "OTU2", "T2"], 0)
    # S1 at T1 has data
    expect_equal(arr["S1", "OTU1", "T1"], 10)
})

# ── extract_otu_values ──

test_that("extract_otu_values returns one vector per OTU with correct length", {
    for (ns in c(2, 5)) {
        for (no in c(1, 3, 10)) {
            for (nt in c(1, 2, 4)) {
                set.seed(42)
                arr <- array(
                    rpois(ns * no * nt, 10),
                    dim = c(ns, no, nt),
                    dimnames = list(paste0("S", 1:ns), paste0("OTU", 1:no),
                                   paste0("T", 1:nt))
                )
                vals <- phylotime:::extract_otu_values(arr)
                expect_equal(length(vals), no)
                expect_named(vals, paste0("OTU", 1:no))
                expect_true(all(sapply(vals, length) == ns * nt))
            }
        }
    }
})

test_that("extract_otu_values is subject-major ordered", {
    # With known values, verify the ordering:
    # subject-major means S1_T1, S1_T2, S2_T1, S2_T2
    arr <- array(c(10, 20, 30, 40), dim = c(2, 1, 2),
                 dimnames = list(c("S1", "S2"), "OTU1", c("T1", "T2")))
    vals <- phylotime:::extract_otu_values(arr)
    expect_equal(vals[["OTU1"]], c(10, 30, 20, 40))
})

# ── flatten_array ──

test_that("flatten_array dimensions are correct for any input shape", {
    for (ns in c(1, 3, 8)) {
        for (no in c(2, 5, 15)) {
            for (nt in c(1, 2, 6)) {
                set.seed(42)
                arr <- array(runif(ns * no * nt), dim = c(ns, no, nt),
                             dimnames = list(paste0("S", 1:ns), paste0("O", 1:no),
                                             paste0("T", 1:nt)))
                mat <- phylotime:::flatten_array(arr)
                expect_equal(nrow(mat), ns * nt)
                expect_equal(ncol(mat), no)
            }
        }
    }
})

test_that("flatten_array stacks time slices in order", {
    arr <- array(1:12, dim = c(3, 2, 2),
                 dimnames = list(c("S1", "S2", "S3"),
                                 c("OTU1", "OTU2"), c("T1", "T2")))
    mat <- phylotime:::flatten_array(arr)
    # First n_subjects rows = T1 slice, next = T2 slice
    expect_equal(mat[1:3, ], arr[, , 1])
    expect_equal(mat[4:6, ], arr[, , 2])
})

test_that("flatten_array preserves column names", {
    set.seed(42)
    otu_names <- c("Lacto", "Bifido", "Strepto")
    arr <- array(runif(12), dim = c(2, 3, 2),
                 dimnames = list(c("S1", "S2"), otu_names, c("T1", "T2")))
    mat <- phylotime:::flatten_array(arr)
    expect_equal(colnames(mat), otu_names)
})
