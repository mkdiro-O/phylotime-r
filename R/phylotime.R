#' Validate phylotime inputs
#' @noRd
check_inputs <- function(x, taxonomy, subject_id, timepoint, group) {
    stopifnot(
        "x must be a matrix" = is.matrix(x),
        "length(subject_id) must equal nrow(x)" =
            length(subject_id) == nrow(x),
        "length(timepoint) must equal nrow(x)" =
            length(timepoint) == nrow(x)
    )
    if (!is.null(group)) {
        stopifnot(
            "length(group) must equal nrow(x)" = length(group) == nrow(x)
        )
    }

    if (inherits(taxonomy, "phylo")) {
        stopifnot(
            "tree tip.label must match colnames(x)" =
                all(colnames(x) %in% taxonomy$tip.label)
        )
    } else {
        stopifnot(
            "taxonomy must be a matrix, data.frame, or phylo object" =
                is.matrix(taxonomy) || is.data.frame(taxonomy),
            "taxonomy rownames must match colnames(x)" =
                all(colnames(x) %in% rownames(taxonomy))
        )
        # Ensure taxonomy is a character matrix aligned to x columns
        taxonomy <- as.matrix(taxonomy[colnames(x), , drop = FALSE])
    }

    list(x = x, taxonomy = taxonomy)
}

#' @export
phylotime <- function(
    x,
    taxonomy,
    subject_id,
    timepoint,
    group = NULL,
    color = NULL,
    palette = NULL,
    width = NULL,
    height = NULL,
    tree_width = 350,
    tree_height = 200,
    time_label = "Time",
    element_id = NULL
) {
    if (is.null(palette)) {
        palette <- c(
            "#9c7bbaff", "#6eb8acff", "#ce7b7bff",
            "#7b9cc4ff", "#c47ba0ff", "#e1d07eff"
        )
    }

    if (!is.null(color)) {
        color <- match.arg(color, c("scatter brush", "tree", "timepoint"))
    }

    checked <- check_inputs(x, taxonomy, subject_id, timepoint, group)
    x <- checked$x
    taxonomy <- checked$taxonomy

    subjects <- unique(subject_id)
    time_labels <- unique(timepoint)

    if (!is.null(group)) {
        subj_group <- group[match(subjects, subject_id)]
    } else {
        subj_group <- rep("all", length(subjects))
    }

    arr <- build_array(x, subject_id, timepoint, subjects, time_labels)

    # Build tree from either a phylo object or a taxonomy matrix
    if (inherits(taxonomy, "phylo")) {
        tree_json <- phylo_to_tree_data(taxonomy, arr)
    } else {
        tree_json <- phylotime_tree_data(taxonomy, arr)
    }

    pca_result <- run_pca(arr)
    pca_data <- build_pca_data(subjects, time_labels, subj_group, pca_result)

    group_info <- split(subjects, subj_group)

    # Compute a default height that fits the layout:
    #   Left column: tree SVG + PCA SVG stacked vertically
    #   Right column: timesearcher SVG (full height)
    #   Height = max(left column, timesearcher) + chrome
    if (is.null(height)) {
        tree_svg_h <- tree_height + 120L
        pca_svg_h  <- 300L
        ts_svg_h   <- 380L
        left_h     <- tree_svg_h + pca_svg_h + 16L  # 16px gap
        height     <- max(left_h, ts_svg_h) + 60L
    }

    createWidget(
        name = "phylotime",
        x = list(
            tree_data = tree_json,
            pca_data = pca_data,
            subjects = subjects,
            time_labels = time_labels,
            groups = group_info,
            palette = palette,
            color_mode = color,
            opts = list(
                tree_width = tree_width,
                tree_height = tree_height,
                time_label = time_label
            )
        ),
        width = width,
        height = height,
        package = "phylotime",
        elementId = element_id
    )
}
