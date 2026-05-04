# ── Helper to generate valid phylotime inputs of any size ──
random_inputs <- function(n_subjects = 2, n_otus = 6, n_times = 2,
                          n_groups = 2, seed = 42) {
    set.seed(seed)
    n_rows <- n_subjects * n_times
    subjects <- paste0("S", seq_len(n_subjects))
    time_labels <- paste0("T", seq_len(n_times))
    otu_names <- paste0("OTU", seq_len(n_otus))

    x <- matrix(
        rpois(n_rows * n_otus, lambda = 10),
        nrow = n_rows, ncol = n_otus,
        dimnames = list(NULL, otu_names)
    )
    taxonomy <- matrix(
        c(rep("Bacteria", n_otus),
          rep(c("Firmicutes", "Proteobacteria"), length.out = n_otus)),
        nrow = n_otus, ncol = 2,
        dimnames = list(otu_names, c("Kingdom", "Phylum"))
    )
    subject_id <- rep(subjects, n_times)
    timepoint <- rep(time_labels, each = n_subjects)

    if (n_groups > 1) {
        group_labels <- paste0("G", seq_len(n_groups))
        group <- rep(group_labels, length.out = n_subjects)
        group <- rep(group, n_times)
    } else {
        group <- NULL
    }

    list(x = x, taxonomy = taxonomy, subject_id = subject_id,
         timepoint = timepoint, group = group)
}

# ── Input validation ──

test_that("check_inputs rejects non-matrix x", {
    d <- random_inputs()
    expect_error(phylotime:::check_inputs(
        as.data.frame(d$x), d$taxonomy, d$subject_id, d$timepoint, NULL
    ))
})

test_that("check_inputs rejects mismatched taxonomy rownames", {
    d <- random_inputs()
    bad_tax <- d$taxonomy
    rownames(bad_tax) <- paste0("WRONG", seq_len(nrow(bad_tax)))
    expect_error(phylotime:::check_inputs(
        d$x, bad_tax, d$subject_id, d$timepoint, NULL
    ))
})

test_that("check_inputs rejects wrong-length subject_id", {
    d <- random_inputs()
    expect_error(phylotime:::check_inputs(
        d$x, d$taxonomy, c("S1"), d$timepoint, NULL
    ))
})

test_that("check_inputs rejects wrong-length timepoint", {
    d <- random_inputs()
    expect_error(phylotime:::check_inputs(
        d$x, d$taxonomy, d$subject_id, c("T1"), NULL
    ))
})

test_that("check_inputs rejects wrong-length group", {
    d <- random_inputs()
    expect_error(phylotime:::check_inputs(
        d$x, d$taxonomy, d$subject_id, d$timepoint, c("A", "B")
    ))
})

test_that("check_inputs accepts valid inputs without error", {
    d <- random_inputs()
    expect_no_error(phylotime:::check_inputs(
        d$x, d$taxonomy, d$subject_id, d$timepoint, d$group
    ))
    expect_no_error(phylotime:::check_inputs(
        d$x, d$taxonomy, d$subject_id, d$timepoint, NULL
    ))
})

# ── Widget creation ──

test_that("phylotime creates a widget with all expected payload fields", {
    d <- random_inputs(n_subjects = 3, n_otus = 8, n_times = 3)
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint, group = d$group)
    expect_s3_class(w, "phylotime")
    expect_true(all(c("tree_data", "pca_data", "subjects", "time_labels",
                      "groups", "palette", "color_mode", "opts") %in% names(w$x)))
})

test_that("phylotime works without group for any size", {
    for (ns in c(2, 5)) {
        d <- random_inputs(n_subjects = ns, n_otus = 6, n_times = 2,
                           n_groups = 1, seed = ns)
        w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint)
        expect_s3_class(w, "phylotime")
        expect_equal(names(w$x$groups), "all")
    }
})

test_that("subjects and time_labels are derived from input", {
    d <- random_inputs(n_subjects = 4, n_otus = 5, n_times = 3)
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint)
    expect_equal(w$x$subjects, paste0("S", 1:4))
    expect_equal(w$x$time_labels, paste0("T", 1:3))
})

test_that("groups split subjects correctly", {
    d <- random_inputs(n_subjects = 4, n_groups = 2)
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint, group = d$group)
    expect_true(all(c("G1", "G2") %in% names(w$x$groups)))
    # Each subject appears in exactly one group
    all_grouped <- unlist(w$x$groups, use.names = FALSE)
    expect_equal(sort(all_grouped), sort(unique(d$subject_id)))
})

# ── Color parameter ──

test_that("color parameter flows through as color_mode", {
    d <- random_inputs()
    for (mode in c("scatter brush", "tree", "timepoint")) {
        w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint, color = mode)
        expect_equal(w$x$color_mode, mode)
    }
})

test_that("color defaults to NULL", {
    d <- random_inputs()
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint)
    expect_null(w$x$color_mode)
})

test_that("invalid color value is rejected", {
    d <- random_inputs()
    expect_error(
        phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint, color = "invalid"),
        "arg"
    )
})

# ── Options passthrough ──

test_that("custom palette is passed through", {
    d <- random_inputs()
    pal <- c("#ff0000", "#00ff00", "#0000ff")
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint, palette = pal)
    expect_equal(w$x$palette, pal)
})

test_that("tree_width, tree_height, and time_label flow into opts", {
    d <- random_inputs()
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint,
                   tree_width = 700, tree_height = 400, time_label = "Phase")
    expect_equal(w$x$opts$tree_width, 700)
    expect_equal(w$x$opts$tree_height, 400)
    expect_equal(w$x$opts$time_label, "Phase")
})

# ── End-to-end structural checks ──

test_that("tree_data in payload has valid structure", {
    d <- random_inputs(n_subjects = 3, n_otus = 10, n_times = 4)
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint)
    tree <- w$x$tree_data
    expect_true(!is.null(tree$name))
    expect_true(!is.null(tree$summary))
    expect_true(!is.null(tree$value))
    expect_true(!is.null(tree$children))
})

test_that("pca_data in payload has valid structure", {
    d <- random_inputs(n_subjects = 3, n_otus = 10, n_times = 4)
    w <- phylotime(d$x, d$taxonomy, d$subject_id, d$timepoint)
    pca <- w$x$pca_data
    expect_true(all(c("var_explained", "points") %in% names(pca)))
    expect_equal(nrow(pca$points), 3 * 4)  # n_subjects * n_times
    expect_true(all(c("sample_id", "x", "y", "subject", "timepoint", "group")
                    %in% names(pca$points)))
})
