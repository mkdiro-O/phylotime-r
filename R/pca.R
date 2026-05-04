#' Run PCA on a 3D abundance array
#'
#' Flattens the array to a 2D matrix (subjects*timepoints x OTUs), removes
#' zero-variance columns, and runs scaled PCA.
#'
#' @param arr 3D array [subjects, OTUs, timepoints].
#' @return A list with:
#'   \item{scores}{n x 2 matrix of PC1 and PC2 scores.}
#'   \item{var_pct}{Length-2 numeric with percent variance explained.}
#' @importFrom stats prcomp var
#' @noRd
run_pca <- function(arr) {
    mat <- flatten_array(arr)
    keep <- apply(mat, 2, var) > 0
    mat <- mat[, keep]
    pca <- prcomp(mat, scale. = TRUE)
    var_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 2)
    list(scores = pca$x[, 1:2], var_pct = var_pct[1:2])
}

#' Build PCA data for the JavaScript visualization
#'
#' @param subjects Character vector of unique subject IDs (ordered).
#' @param time_labels Character vector of unique timepoint labels (ordered).
#' @param subject_groups Character vector of group assignments, one per subject.
#' @param pca_result List returned by \code{run_pca}.
#' @return A list with \code{var_explained} and \code{points} (data.frame).
#' @noRd
build_pca_data <- function(subjects, time_labels, subject_groups, pca_result) {
    n_sub <- length(subjects)
    n_times <- length(time_labels)

    points <- data.frame(
        sample_id = paste0(
            rep(subjects, n_times), "_",
            rep(time_labels, each = n_sub)
        ),
        x = round(pca_result$scores[, 1], 4),
        y = round(pca_result$scores[, 2], 4),
        subject = rep(subjects, n_times),
        timepoint = rep(time_labels, each = n_sub),
        group = rep(subject_groups, n_times),
        stringsAsFactors = FALSE
    )

    list(
        var_explained = c(PC1 = pca_result$var_pct[1], PC2 = pca_result$var_pct[2]),
        points = points
    )
}
