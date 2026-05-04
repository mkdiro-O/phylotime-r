#' Build a 3D abundance array from flat data
#'
#' Constructs a subjects x OTUs x timepoints array, averaging multiple samples
#' that fall within the same subject-timepoint cell.
#'
#' @param x Numeric matrix of abundances (samples x OTUs).
#' @param subject_id Character vector of subject IDs, length == nrow(x).
#' @param timepoint Character vector of timepoint labels, length == nrow(x).
#' @param subjects Ordered character vector of unique subject IDs.
#' @param time_labels Ordered character vector of unique timepoint labels.
#' @return A 3D array with dimensions [subjects, OTUs, timepoints].
#' @noRd
build_array <- function(x, subject_id, timepoint, subjects, time_labels) {
    n_subjects <- length(subjects)
    n_otus <- ncol(x)
    n_times <- length(time_labels)
    otu_names <- colnames(x)

    arr <- array(
        0,
        dim = c(n_subjects, n_otus, n_times),
        dimnames = list(subjects, otu_names, time_labels)
    )

    for (si in seq_along(subjects)) {
        for (ti in seq_along(time_labels)) {
            mask <- subject_id == subjects[si] & timepoint == time_labels[ti]
            if (!any(mask)) next
            arr[si, , ti] <- colMeans(x[mask, , drop = FALSE])
        }
    }

    arr
}

#' Extract per-OTU value vectors from a 3D array
#'
#' For each OTU, produces a flat numeric vector ordered as:
#' [subject1_time1, subject1_time2, ..., subject2_time1, ...].
#' This is the format expected by the d3 tree visualization.
#'
#' @param arr 3D array [subjects, OTUs, timepoints].
#' @return A named list of numeric vectors, one per OTU.
#' @noRd
extract_otu_values <- function(arr) {
    otu_names <- dimnames(arr)[[2]]
    n_otus <- length(otu_names)
    values <- vector("list", n_otus)
    names(values) <- otu_names

    for (j in seq_len(n_otus)) {
        values[[j]] <- as.numeric(t(arr[, j, ]))
    }

    values
}

#' Flatten a 3D array to a 2D matrix
#'
#' Stacks time slices vertically: rows become subjects*timepoints, columns
#' stay as OTUs. Row order is: all subjects at time 1, all subjects at time 2,
#' etc.
#'
#' @param arr 3D array [subjects, OTUs, timepoints].
#' @return A 2D matrix [subjects*timepoints, OTUs].
#' @noRd
flatten_array <- function(arr) {
    do.call(rbind, lapply(seq_len(dim(arr)[3]), function(t) arr[, , t]))
}
