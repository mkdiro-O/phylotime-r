# ── Helper ──
random_pca_input <- function(n_subjects = 3, n_otus = 5, n_times = 2, seed = 42) {
    set.seed(seed)
    arr <- array(
        abs(rnorm(n_subjects * n_otus * n_times, mean = 10, sd = 5)),
        dim = c(n_subjects, n_otus, n_times),
        dimnames = list(paste0("S", seq_len(n_subjects)),
                        paste0("OTU", seq_len(n_otus)),
                        paste0("T", seq_len(n_times)))
    )
    list(arr = arr,
         subjects = paste0("S", seq_len(n_subjects)),
         time_labels = paste0("T", seq_len(n_times)))
}

# ── run_pca ──

test_that("run_pca returns correct dimensions for any input size", {
    for (ns in c(2, 5, 10)) {
        for (nt in c(1, 3)) {
            d <- random_pca_input(n_subjects = ns, n_otus = 8, n_times = nt,
                                  seed = ns * 10 + nt)
            result <- phylotime:::run_pca(d$arr)
            expect_equal(ncol(result$scores), 2)
            expect_equal(nrow(result$scores), ns * nt)
        }
    }
})

test_that("run_pca variance percentages are valid", {
    d <- random_pca_input(n_subjects = 5, n_otus = 10, n_times = 3)
    result <- phylotime:::run_pca(d$arr)
    expect_true(all(result$var_pct >= 0))
    expect_true(sum(result$var_pct) <= 100)
    expect_equal(length(result$var_pct), 2)
})

test_that("run_pca drops zero-variance columns", {
    # One OTU has constant values everywhere -> var = 0
    arr <- array(0, dim = c(3, 3, 2),
                 dimnames = list(c("S1", "S2", "S3"),
                                 c("OTU1", "OTU2", "OTU3"), c("T1", "T2")))
    set.seed(42)
    arr[, 1:2, ] <- abs(rnorm(12, 10, 5))
    arr[, 3, ] <- 5  # constant -> zero variance
    result <- phylotime:::run_pca(arr)
    expect_equal(nrow(result$scores), 6)
    expect_equal(ncol(result$scores), 2)
})

test_that("run_pca is deterministic", {
    d <- random_pca_input()
    result1 <- phylotime:::run_pca(d$arr)
    result2 <- phylotime:::run_pca(d$arr)
    expect_identical(result1$scores, result2$scores)
    expect_identical(result1$var_pct, result2$var_pct)
})

# ── build_pca_data ──

test_that("build_pca_data output has correct shape and columns", {
    d <- random_pca_input(n_subjects = 4, n_otus = 6, n_times = 3)
    groups <- rep(c("A", "B"), length.out = length(d$subjects))
    pca_result <- phylotime:::run_pca(d$arr)
    pca_data <- phylotime:::build_pca_data(
        d$subjects, d$time_labels, groups, pca_result
    )
    pts <- pca_data$points
    expect_equal(nrow(pts), length(d$subjects) * length(d$time_labels))
    expect_true(all(c("sample_id", "x", "y", "subject",
                      "timepoint", "group") %in% names(pts)))
    expect_named(pca_data$var_explained, c("PC1", "PC2"))
})

test_that("build_pca_data preserves all subjects and timepoints", {
    d <- random_pca_input(n_subjects = 5, n_otus = 8, n_times = 4)
    groups <- rep("all", length(d$subjects))
    pca_result <- phylotime:::run_pca(d$arr)
    pca_data <- phylotime:::build_pca_data(
        d$subjects, d$time_labels, groups, pca_result
    )
    pts <- pca_data$points
    expect_equal(sort(unique(pts$subject)), sort(d$subjects))
    expect_equal(sort(unique(pts$timepoint)), sort(d$time_labels))
})

test_that("build_pca_data assigns groups correctly", {
    d <- random_pca_input(n_subjects = 4, n_otus = 6, n_times = 2)
    groups <- c("A", "A", "B", "B")
    pca_result <- phylotime:::run_pca(d$arr)
    pca_data <- phylotime:::build_pca_data(
        d$subjects, d$time_labels, groups, pca_result
    )
    pts <- pca_data$points
    # All rows for S1 and S2 should be group A
    expect_true(all(pts$group[pts$subject %in% c("S1", "S2")] == "A"))
    expect_true(all(pts$group[pts$subject %in% c("S3", "S4")] == "B"))
})

test_that("build_pca_data sample_ids contain subject and timepoint", {
    d <- random_pca_input(n_subjects = 3, n_otus = 5, n_times = 2)
    groups <- rep("all", 3)
    pca_result <- phylotime:::run_pca(d$arr)
    pca_data <- phylotime:::build_pca_data(
        d$subjects, d$time_labels, groups, pca_result
    )
    pts <- pca_data$points
    # Every sample_id should contain the subject name and timepoint
    for (i in seq_len(nrow(pts))) {
        expect_true(grepl(pts$subject[i], pts$sample_id[i], fixed = TRUE))
        expect_true(grepl(pts$timepoint[i], pts$sample_id[i], fixed = TRUE))
    }
})
