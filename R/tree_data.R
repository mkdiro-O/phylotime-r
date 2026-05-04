#' Insert an OTU into the tree hierarchy
#'
#' Walks down the taxonomy ranks, creating intermediate nodes as needed,
#' and inserts the OTU as a leaf at the deepest rank.
#'
#' @param node Current node (named list with \code{name} and \code{cd}).
#' @param ranks Character vector of remaining taxonomy ranks.
#' @param otu OTU identifier string.
#' @param values Numeric vector of abundance values for this OTU.
#' @return Updated node with the OTU inserted.
#' @noRd
insert_otu <- function(node, ranks, otu, values) {
    if (length(ranks) == 0) {
        node$cd[[otu]] <- list(
            name = otu, value = values,
            summary = sum(values), cd = list()
        )
        return(node)
    }
    r <- ranks[1]
    if (is.null(node$cd[[r]])) {
        node$cd[[r]] <- list(name = r, cd = list())
    }
    node$cd[[r]] <- insert_otu(node$cd[[r]], ranks[-1], otu, values)
    node
}

#' Collect all node names in the tree (pre-finalization)
#' @noRd
collect_names <- function(node) {
    names_out <- node$name
    for (child in node$cd) {
        names_out <- c(names_out, collect_names(child))
    }
    names_out
}

#' Finalize a tree node
#'
#' Converts the named children dictionary (\code{cd}) into an unnamed
#' \code{children} list, and computes \code{value} and \code{summary}
#' bottom-up by summing child values.  Stores the original display name
#' in \code{display_name} and disambiguates duplicate names by appending
#' a parent-path prefix so that every node has a unique \code{name}.
#'
#' @param node A node list with \code{name} and \code{cd}.
#' @param dup_names Character vector of names that appear more than once.
#' @param parent_path Character string of ancestor names joined by "/".
#' @return A finalized node with unique \code{name}, \code{display_name},
#'   \code{value}, \code{summary}, and optionally \code{children}.
#' @noRd
finalize_node <- function(node, dup_names = character(0),
                          parent_path = "") {
    cd <- node$cd
    node$cd <- NULL

    # Always store the original name for display
    node$display_name <- node$name

    # Disambiguate if the name appears more than once in the tree
    if (node$name %in% dup_names && nzchar(parent_path)) {
        node$name <- paste0(parent_path, "/", node$name)
    }

    if (length(cd) == 0) return(node)

    cur_path <- if (nzchar(parent_path)) {
        paste0(parent_path, "/", node$display_name)
    } else {
        node$display_name
    }

    node$children <- unname(lapply(cd, finalize_node,
                                   dup_names = dup_names,
                                   parent_path = cur_path))
    node$summary <- sum(vapply(
        node$children, `[[`, numeric(1), "summary"
    ))
    node$value <- Reduce(`+`, lapply(node$children, `[[`, "value"))
    node
}

#' Build tree hierarchy from a phylo object
#'
#' Walks the edge matrix of a \code{phylo} tree to build the nested list
#' structure expected by the d3 visualization. Tip values come from the
#' abundance array; internal node values are computed bottom-up by summing
#' descendant values.
#'
#' @param tree An object of class \code{phylo} with \code{tip.label} matching
#'   \code{dimnames(arr)[[2]]} and \code{node.label} for internal nodes.
#' @param arr A 3D array [subjects, OTUs, timepoints].
#' @return A nested list ready for JSON serialization.
#' @noRd
phylo_to_tree_data <- function(tree, arr) {
    otu_values <- extract_otu_values(arr)
    n_tips <- length(tree$tip.label)

    # Ensure internal nodes have labels
    if (is.null(tree$node.label)) {
        tree$node.label <- paste0("node", seq_len(tree$Nnode))
    }

    # Build children lookup from edge matrix
    children_of <- function(node_id) {
        tree$edge[tree$edge[, 1] == node_id, 2]
    }

    # Get name for any node (tip or internal)
    node_name <- function(node_id) {
        if (node_id <= n_tips) trimws(tree$tip.label[node_id])
        else trimws(tree$node.label[node_id - n_tips])
    }

    # Recursive builder
    build_node <- function(node_id) {
        name <- node_name(node_id)

        if (node_id <= n_tips) {
            # Leaf node
            vals <- otu_values[[name]]
            if (is.null(vals)) vals <- rep(0, dim(arr)[1] * dim(arr)[3])
            return(list(
                name = name, display_name = name,
                value = vals, summary = sum(vals)
            ))
        }

        # Internal node
        child_ids <- unname(children_of(node_id))
        children <- unname(lapply(child_ids, build_node))
        value <- Reduce(`+`, lapply(children, `[[`, "value"))
        list(
            name = name, display_name = name,
            value = value, summary = sum(value),
            children = children
        )
    }

    # Root is always n_tips + 1
    root <- build_node(n_tips + 1)

    # Disambiguate duplicate names (same logic as taxonomy path)
    all_names <- collect_names_nested(root)
    dup_names <- unique(all_names[duplicated(all_names)])
    if (length(dup_names) > 0) {
        root <- disambiguate_node(root, dup_names)
    }

    root
}

#' Collect all names from a finalized nested list
#' @noRd
collect_names_nested <- function(node) {
    nms <- node$name
    if (!is.null(node$children)) {
        nms <- c(nms, unlist(lapply(node$children, collect_names_nested)))
    }
    nms
}

#' Disambiguate duplicate names by prepending parent path
#' @noRd
disambiguate_node <- function(node, dup_names, parent_path = "") {
    node$display_name <- node$name
    if (node$name %in% dup_names && nzchar(parent_path)) {
        node$name <- paste0(parent_path, "/", node$name)
    }
    if (!is.null(node$children)) {
        cur_path <- if (nzchar(parent_path)) {
            paste0(parent_path, "/", node$display_name)
        } else {
            node$display_name
        }
        node$children <- lapply(node$children, disambiguate_node,
                                dup_names = dup_names, parent_path = cur_path)
    }
    node
}

#' Build tree hierarchy from taxonomy
#'
#' Constructs the nested list structure expected by the d3 tree
#' visualization directly from a taxonomy matrix and abundance array.
#'
#' @param taxonomy A matrix or data.frame of taxonomy ranks. Rows correspond
#'   to OTUs (rownames must match \code{dimnames(arr)[[2]]}). Columns are
#'   taxonomy ranks from broadest (e.g. Kingdom) to most specific (e.g.
#'   Species). \code{NA} or empty strings indicate missing ranks.
#' @param arr A 3D array [subjects, OTUs, timepoints].
#' @return A nested list ready for JSON serialization.
#' @noRd
phylotime_tree_data <- function(taxonomy, arr) {
    otu_names <- dimnames(arr)[[2]]
    otu_values <- extract_otu_values(arr)

    # Root = unique value of the first column (broadest rank)
    root_vals <- unique(taxonomy[, 1])
    root_vals <- root_vals[!is.na(root_vals) & root_vals != ""]
    root_name <- if (length(root_vals) == 1) unname(root_vals) else "root"
    rank_start <- if (length(root_vals) == 1) 2L else 1L

    root <- list(name = root_name, cd = list())

    for (otu in otu_names) {
        if (rank_start > ncol(taxonomy)) {
            ranks <- character(0)
        } else {
            ranks <- taxonomy[otu, seq(rank_start, ncol(taxonomy)), drop = TRUE]
            ranks <- unname(ranks[!is.na(ranks) & ranks != ""])
        }
        root <- insert_otu(root, ranks, otu, otu_values[[otu]])
    }

    all_names <- collect_names(root)
    dup_names <- unique(all_names[duplicated(all_names)])
    finalize_node(root, dup_names = dup_names)
}
