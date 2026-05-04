# ── Helpers ──

# Recursively collect all node names in a finalized tree
get_names <- function(node) {
    nms <- node$name
    if (!is.null(node$children)) {
        nms <- c(nms, unlist(lapply(node$children, get_names)))
    }
    nms
}

# Recursively collect all leaf nodes
get_leaves <- function(node) {
    if (is.null(node$children)) return(list(node))
    unlist(lapply(node$children, get_leaves), recursive = FALSE)
}

# Build a simple tree from random data with a given taxonomy shape
build_test_tree <- function(n_otus = 4, n_subjects = 2, n_times = 2,
                            n_ranks = 3, seed = 42) {
    set.seed(seed)
    otu_names <- paste0("OTU", seq_len(n_otus))

    arr <- array(
        rpois(n_subjects * n_otus * n_times, lambda = 10),
        dim = c(n_subjects, n_otus, n_times),
        dimnames = list(paste0("S", seq_len(n_subjects)), otu_names,
                        paste0("T", seq_len(n_times)))
    )

    rank_names <- c("Kingdom", "Phylum", "Class", "Order", "Family")[seq_len(n_ranks)]
    tax_mat <- matrix(NA_character_, nrow = n_otus, ncol = n_ranks,
                      dimnames = list(otu_names, rank_names))
    tax_mat[, 1] <- "Bacteria"
    phyla <- c("Firmicutes", "Proteobacteria")
    tax_mat[, 2] <- rep(phyla, length.out = n_otus)
    if (n_ranks >= 3) {
        classes <- c("Bacilli", "Clostridia", "Gamma", "Alpha")
        tax_mat[, 3] <- rep(classes, length.out = n_otus)
    }

    list(taxonomy = tax_mat, arr = arr)
}

# ── Root node ──

test_that("tree root is named after the single broadest rank value", {
    d <- build_test_tree(n_otus = 6, n_ranks = 3)
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
    expect_equal(tree$name, "Bacteria")
    expect_true(!is.null(tree$children))
})

test_that("tree root is 'root' when multiple kingdoms exist", {
    d <- build_test_tree(n_otus = 4, n_ranks = 2)
    d$taxonomy[1:2, 1] <- "Bacteria"
    d$taxonomy[3:4, 1] <- "Archaea"
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
    expect_equal(tree$name, "root")
})

# ── Summary and value aggregation ──

test_that("root summary equals total abundance for any data size", {
    for (no in c(2, 5, 20)) {
        for (ns in c(1, 3)) {
            d <- build_test_tree(n_otus = no, n_subjects = ns, seed = no + ns)
            tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
            expect_equal(tree$summary, sum(d$arr))
        }
    }
})

test_that("internal node value equals sum of child values", {
    d <- build_test_tree(n_otus = 6, n_ranks = 3)
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)

    # Check every internal node
    check_node <- function(node) {
        if (is.null(node$children)) return(TRUE)
        child_values <- lapply(node$children, `[[`, "value")
        child_summaries <- sapply(node$children, `[[`, "summary")
        expect_equal(node$value, Reduce(`+`, child_values))
        expect_equal(node$summary, sum(child_summaries))
        for (ch in node$children) check_node(ch)
    }
    check_node(tree)
})

# ── Leaf properties ──

test_that("all OTU names appear in the tree", {
    d <- build_test_tree(n_otus = 8, n_ranks = 3)
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
    all_names <- get_names(tree)
    otu_names <- dimnames(d$arr)[[2]]
    for (otu in otu_names) {
        expect_true(any(grepl(otu, all_names, fixed = TRUE)),
                    info = paste(otu, "not found in tree"))
    }
})

test_that("leaf value vectors have length = n_subjects * n_timepoints", {
    for (ns in c(1, 3, 5)) {
        for (nt in c(1, 2, 4)) {
            d <- build_test_tree(n_otus = 3, n_subjects = ns, n_times = nt,
                                 seed = ns * 10 + nt)
            tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
            leaves <- get_leaves(tree)
            expected_len <- ns * nt
            for (leaf in leaves) {
                expect_equal(length(leaf$value), expected_len,
                             info = paste("leaf", leaf$name))
            }
        }
    }
})

# ── Taxonomy with missing data ──

test_that("NAs in taxonomy are skipped without error", {
    d <- build_test_tree(n_otus = 4, n_ranks = 3)
    d$taxonomy[1, 3] <- NA
    d$taxonomy[3, 2] <- NA
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
    # Total abundance still preserved
    expect_equal(tree$summary, sum(d$arr))
    # All OTUs still present
    all_names <- get_names(tree)
    for (otu in dimnames(d$arr)[[2]]) {
        expect_true(any(grepl(otu, all_names, fixed = TRUE)))
    }
})

test_that("empty strings in taxonomy are skipped without error", {
    d <- build_test_tree(n_otus = 3, n_ranks = 3)
    d$taxonomy[1, 2] <- ""
    d$taxonomy[2, 3] <- ""
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
    expect_equal(tree$summary, sum(d$arr))
})

# ── Duplicate name disambiguation ──

test_that("all node names are unique after finalization", {
    d <- build_test_tree(n_otus = 4, n_ranks = 3)
    # Force duplicate: two phyla both have a class called "Bacilli"
    d$taxonomy[, 3] <- c("Bacilli", "Bacilli", "Bacilli", "Bacilli")
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
    all_names <- get_names(tree)
    expect_equal(length(all_names), length(unique(all_names)))
})

test_that("display_name preserves original name for duplicates", {
    d <- build_test_tree(n_otus = 4, n_ranks = 3)
    d$taxonomy[, 3] <- c("Bacilli", "Bacilli", "Bacilli", "Bacilli")
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)

    get_display_names <- function(node) {
        nms <- node$display_name
        if (!is.null(node$children)) {
            nms <- c(nms, unlist(lapply(node$children, get_display_names)))
        }
        nms
    }
    displays <- get_display_names(tree)
    # "Bacilli" should still appear as a display_name
    expect_true("Bacilli" %in% displays)
})

# ── Edge cases ──

test_that("single OTU produces a valid tree", {
    arr <- array(c(5, 10), dim = c(1, 1, 2),
                 dimnames = list("S1", "OTU1", c("T1", "T2")))
    taxonomy <- matrix("Bacteria", nrow = 1, ncol = 1,
                       dimnames = list("OTU1", "Kingdom"))
    tree <- phylotime:::phylotime_tree_data(taxonomy, arr)
    expect_equal(tree$name, "Bacteria")
    expect_equal(tree$summary, sum(arr))
})

test_that("many taxonomy ranks produce a deep tree without error", {
    d <- build_test_tree(n_otus = 4, n_ranks = 5)
    tree <- phylotime:::phylotime_tree_data(d$taxonomy, d$arr)
    expect_equal(tree$summary, sum(d$arr))
    expect_true(length(get_leaves(tree)) > 0)
})

# ── phylo object input ──

test_that("phylo_to_tree_data produces valid tree with correct summary", {
    skip_if_not_installed("ape")
    library(ape)

    set.seed(42)
    n_tips <- 6
    phylo_tree <- rtree(n_tips)
    phylo_tree$node.label <- paste0("node", seq_len(phylo_tree$Nnode))

    arr <- array(
        rpois(2 * n_tips * 3, lambda = 10),
        dim = c(2, n_tips, 3),
        dimnames = list(c("S1", "S2"), phylo_tree$tip.label, paste0("T", 1:3))
    )

    tree <- phylotime:::phylo_to_tree_data(phylo_tree, arr)
    expect_equal(tree$summary, sum(arr))
    expect_true(!is.null(tree$children))
})

test_that("phylo_to_tree_data leaves match tip labels", {
    skip_if_not_installed("ape")
    library(ape)

    set.seed(123)
    phylo_tree <- rtree(8)
    phylo_tree$node.label <- paste0("node", seq_len(phylo_tree$Nnode))

    arr <- array(
        rpois(3 * 8 * 2, lambda = 5),
        dim = c(3, 8, 2),
        dimnames = list(paste0("S", 1:3), phylo_tree$tip.label, c("T1", "T2"))
    )

    tree <- phylotime:::phylo_to_tree_data(phylo_tree, arr)
    leaves <- get_leaves(tree)
    leaf_names <- sapply(leaves, `[[`, "name")
    expect_true(all(phylo_tree$tip.label %in% leaf_names))
})

test_that("phylo_to_tree_data internal node values equal sum of children", {
    skip_if_not_installed("ape")
    library(ape)

    set.seed(42)
    phylo_tree <- rtree(5)
    phylo_tree$node.label <- paste0("node", seq_len(phylo_tree$Nnode))

    arr <- array(
        rpois(2 * 5 * 2, lambda = 10),
        dim = c(2, 5, 2),
        dimnames = list(c("S1", "S2"), phylo_tree$tip.label, c("T1", "T2"))
    )

    tree <- phylotime:::phylo_to_tree_data(phylo_tree, arr)

    check_node <- function(node) {
        if (is.null(node$children)) return(TRUE)
        child_values <- lapply(node$children, `[[`, "value")
        expect_equal(node$value, Reduce(`+`, child_values))
        for (ch in node$children) check_node(ch)
    }
    check_node(tree)
})

test_that("phylo_to_tree_data generates node labels when missing", {
    skip_if_not_installed("ape")
    library(ape)

    set.seed(42)
    phylo_tree <- rtree(4)
    phylo_tree$node.label <- NULL  # no labels

    arr <- array(
        rpois(2 * 4 * 2, lambda = 10),
        dim = c(2, 4, 2),
        dimnames = list(c("S1", "S2"), phylo_tree$tip.label, c("T1", "T2"))
    )

    tree <- phylotime:::phylo_to_tree_data(phylo_tree, arr)
    expect_equal(tree$summary, sum(arr))
    # Root should have an auto-generated name
    expect_true(grepl("^node", tree$name))
})

test_that("phylotime works with phylo input end-to-end", {
    skip_if_not_installed("ape")
    library(ape)

    set.seed(42)
    phylo_tree <- rtree(6)
    phylo_tree$node.label <- paste0("node", seq_len(phylo_tree$Nnode))

    x <- matrix(rpois(24, 10), nrow = 4, ncol = 6,
                dimnames = list(NULL, phylo_tree$tip.label))
    subject_id <- c("S1", "S2", "S1", "S2")
    timepoint <- c("T1", "T1", "T2", "T2")

    w <- phylotime(x, phylo_tree, subject_id, timepoint)
    expect_s3_class(w, "phylotime")
    expect_true(!is.null(w$x$tree_data$children))
    expect_equal(w$x$tree_data$summary, sum(x))
})
