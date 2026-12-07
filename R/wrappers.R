
##### Wrappers

# =============================================================================
# S3 generic definitions
# =============================================================================

#' @rdname Maple
#' @export
Maple <- function(x, ...) UseMethod("Maple")

#' @rdname grow_Maple
#' @export
grow_Maple <- function(x, ...) UseMethod("grow_Maple")

#' @rdname cut_Maple
#' @export
cut_Maple <- function(x, ...) UseMethod("cut_Maple")

# =============================================================================
# Helpers
# =============================================================================

# Error on arguments that no method uses (a misspelled 'nrep' would otherwise be
# ignored silently and the defaults used).
.check_dots <- function(...) {
  n <- ...length()
  if (n > 0L) {
    nm <- names(list(...))
    if (is.null(nm)) nm <- rep("", n)
    nm[!nzchar(nm)] <- "<unnamed>"
    stop("Unused argument", if (n > 1L) "s", ": ", paste(nm, collapse = ", "), ".",
         call. = FALSE)
  }
}

# Remove from colData the columns of a previous run that match 'pattern'
.drop_maple_columns <- function(x, pattern) {
  drop <- grep(pattern, colnames(SummarizedExperiment::colData(x)), value = TRUE)
  for (nm in drop) x[[nm]] <- NULL
  if (length(drop)) {
    message("Removed ", length(drop), " colData column(s) of a previous Maple run.")
  }
  x
}

# =============================================================================
# MapleResult constructor and print method
# =============================================================================

#' Create a MapleResult object
#'
#' Constructs a \code{MapleResult} S3 object from the output of
#' \code{calculate_stability()}. This is the base object used by the Maple
#' pipeline for non-SCE workflows. It is also stored internally in
#' \code{metadata(sce)$Maple} for SCE workflows.
#'
#' @param reference Numeric (integer-valued) matrix (n_obs x n_grid + 1) of
#'   reference partition labels, with a prepended column of 1s for the virtual
#'   root.
#' @param scores Numeric matrix (n_obs x n_grid + 1) of per-cell Jaccard
#'   stability scores, with a prepended column of 1s for the virtual root.
#' @param grid Numeric vector of resolution values.
#' @param grid_info \code{NULL} or the output of \code{make_grid()} (without
#'   \code{reference}) when the grid was searched from \code{K_max}.
#'
#' @return A \code{MapleResult} object.
#'
#' @keywords internal
MapleResult <- function(reference, scores, grid, grid_info = NULL) {
  structure(
    list(
      reference      = reference,
      scores         = scores,
      grid           = grid,
      grid_info      = grid_info,
      tree           = NULL,
      pruned_tree    = NULL,
      labels         = NULL,
      path_stability = NULL
    ),
    class = "MapleResult"
  )
}

#' Print method for MapleResult
#'
#' @param x A \code{MapleResult} object.
#' @param ... Further arguments (ignored).
#'
#' @export
print.MapleResult <- function(x, ...) {
  cat("MapleResult object\n")
  cat("  Cells:        ", nrow(x$scores), "\n")
  cat("  Grid:         ", length(x$grid), "resolutions:",
      paste(.fmt_res(x$grid), collapse = ", "), "\n")
  if (!is.null(x$grid_info)) {
    cat("  Grid search:  ", "K from", min(x$grid_info$K), "to",
        max(x$grid_info$K), "-", nrow(x$grid_info$probes), "Leiden runs,",
        "stopped:", x$grid_info$stop_reason, "\n")
  }
  cat("  Tree:         ",
      if (!is.null(x$tree)) "computed" else "not yet computed", "\n")
  cat("  Pruned tree:  ",
      if (!is.null(x$pruned_tree)) "computed" else "not yet computed", "\n")
  cat("  Labels:       ",
      if (!is.null(x$labels)) "computed" else "not yet computed", "\n")
  invisible(x)
}

# =============================================================================
# Maple()
# =============================================================================

#' Compute multi-resolution stability scores for single-cell clustering
#'
#' Runs the first step of the Maple pipeline by computing per-cell stability
#' scores across a resolution grid via repeated subsampling and Leiden
#' clustering.
#'
#' The grid is either supplied (\code{grid}) or found automatically from the
#' expected range of the number of clusters (\code{K_max}, and optionally
#' \code{K_min}); see \code{\link{make_grid}}. The automatic search runs on the
#' same reference graph used by the stability step, and its partitions are used
#' as reference partitions, so no Leiden run is repeated.
#'
#' Accepts a \code{SingleCellExperiment} object, a numeric matrix, or a
#' data frame of reduced dimensions. Returns the same type as the input —
#' a \code{SingleCellExperiment} with results stored in
#' \code{metadata(sce)$Maple}, or a \code{MapleResult} object. Running
#' \code{Maple()} again on a \code{SingleCellExperiment} replaces the stored
#' result and removes the \code{colData} columns of the previous run
#' (\code{Maple_labels}, \code{Maple_path_stability} and
#' \code{Maple_stability_R*}).
#'
#' \strong{Reproducibility.} Leiden and the subsampling are random and run
#' through BiocParallel: \code{set.seed()} alone does not make the result
#' reproducible, not even with \code{SerialParam()}. Set \code{RNGseed} in
#' \code{BPPARAM}, e.g. \code{SerialParam(RNGseed = 1)}. With the automatic
#' grid, the reference partitions are controlled by \code{grid_control$seed}
#' (default 42).
#'
#' \strong{Memory.} Each worker builds the SNN graph of its subsample, so the
#' peak memory is roughly the number of workers times the per-worker peak. A
#' large \code{SingleCellExperiment} already in memory counts against the
#' limit: with big datasets, extract the reduced dimensions as a matrix and
#' remove the object before running \code{Maple()}.
#'
#' @param x A \code{SingleCellExperiment} object, a numeric matrix, or a
#'   data frame of dimensions (n_obs x dims).
#' @param dimred Character. Name of the reduced dimension to use. Required
#'   when \code{x} is a \code{SingleCellExperiment}.
#' @param dims Integer. Number of dimensions to use. Required when \code{x}
#'   is a \code{SingleCellExperiment}.
#' @param grid \code{NULL} or a numeric vector of strictly positive, distinct
#'   resolution values at which Leiden clustering is run. Exactly one of
#'   \code{grid} and \code{K_max} must be given. If \code{reference} is
#'   provided, \code{grid} must give the resolutions at which the reference
#'   clusterings were obtained, in the same order. \code{grid} is sorted
#'   increasingly, together with \code{reference}.
#' @param nrep Integer. Number of subsampling iterations. Default 25.
#' @param split_prop Numeric in (0, 1). Proportion of cells to subsample.
#'   Default 0.8.
#' @param graph_neighbors Integer. Number of neighbours used to build the SNN
#'   graph and for the k-NN majority vote of held-out cells. Default 25.
#' @param global_neighbors Integer, at least \code{graph_neighbors}. Number of
#'   neighbours in the global KNN index, from which the neighbours of each
#'   subsample are taken. A warning is given if it is too small for
#'   \code{graph_neighbors} and \code{split_prop} (see
#'   \code{\link{calculate_stability}}). Default 50.
#' @param prune_threshold Numeric between 0 and 1. SNN edge weight threshold.
#'   Default \code{1/15}.
#' @param BPPARAM A \code{BiocParallelParam} object. Default
#'   \code{SerialParam()}. Pass \code{MulticoreParam(workers = 4)} for
#'   parallel execution on Linux/macOS, \code{SnowParam(workers = 4)} on
#'   Windows, or
#'   \code{MulticoreParam(workers = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))}
#'   on SLURM. Set \code{RNGseed} for reproducible runs (also with
#'   \code{SerialParam()}); see Reproducibility and Memory above.
#' @param reference \code{NULL} (default), a character vector of
#'   \code{colData(sce)} column names (one per resolution in \code{grid},
#'   SCE input only), or partitions given as a list of vectors, or a matrix or
#'   data frame with one column per resolution in \code{grid}. Cluster ids can
#'   be any non-missing labels. Requires \code{grid}.
#' @param add_scores Logical. If \code{TRUE} and \code{x} is a
#'   \code{SingleCellExperiment}, per-cell stability scores are written to
#'   \code{colData(sce)} as \code{Maple_stability_R<resolution>}.
#'   Default \code{FALSE}.
#' @param K_max \code{NULL} (default) or a single integer greater than
#'   \code{K_min}. Largest number of clusters expected. If given, the grid is
#'   found automatically.
#' @param K_min Single integer, at least 2. Smallest number of clusters
#'   expected, for the automatic grid. Default 2.
#' @param grid_control Named list of further arguments for \code{make_grid()}
#'   (e.g. \code{list(n_levels = 15, seed = 1)}). Default \code{list()}.
#' @param ... Not used; unknown arguments raise an error.
#'
#' @return A \code{SingleCellExperiment} with results in
#'   \code{metadata(sce)$Maple} (and, with \code{add_scores = TRUE}, the
#'   per-resolution scores in \code{colData}), or a \code{MapleResult} object.
#'   A \code{MapleResult} is a list with \code{reference} and \code{scores}
#'   (matrices with one column per resolution of \code{grid}, preceded by the
#'   virtual root), \code{grid}, \code{grid_info}, and the elements filled by
#'   the next steps: \code{tree}, \code{pruned_tree}, \code{labels} and
#'   \code{path_stability}. When the grid was searched, the search is stored in
#'   \code{$grid_info} and can be plotted with \code{plotGrid()}.
#'
#' @seealso \code{\link{grow_Maple}}, \code{\link{cut_Maple}},
#'   \code{\link{calculate_stability}}, \code{\link{make_grid}},
#'   \code{\link{plotGrid}}
#'
#' @name Maple
#' @export
Maple.matrix <- function(x,
                         grid             = NULL,
                         nrep             = 25,
                         split_prop       = 0.8,
                         graph_neighbors  = 25,
                         global_neighbors = 50,
                         prune_threshold  = 1/15,
                         BPPARAM          = BiocParallel::SerialParam(),
                         reference        = NULL,
                         K_max            = NULL,
                         K_min            = 2,
                         grid_control     = list(),
                         ...) {

  # --- Input checks ---
  .check_dots(...)
  if (is.character(reference)) {
    stop("Character vector 'reference' (colData column names) is only ",
         "supported for SingleCellExperiment input.")
  }
  # all other checks are done in calculate_stability()

  # --- Compute stability ---
  stability_res <- calculate_stability(
    X                = x,
    grid             = grid,
    nrep             = nrep,
    split_prop       = split_prop,
    graph_neighbors  = graph_neighbors,
    global_neighbors = global_neighbors,
    prune_threshold  = prune_threshold,
    BPPARAM          = BPPARAM,
    reference        = reference,
    K_max            = K_max,
    K_min            = K_min,
    grid_control     = grid_control
  )

  return(MapleResult(
    reference = stability_res$reference,
    scores    = stability_res$scores,
    grid      = stability_res$grid,
    grid_info = stability_res$grid_info
  ))
}

#' @rdname Maple
#' @export
Maple.data.frame <- function(x, ...) {
  Maple.matrix(as.matrix(x), ...)
}

#' @rdname Maple
#' @export
Maple.default <- function(x, ...) {
  .unsupported_input("Maple", x)
}

#' @rdname Maple
#' @export
Maple.SingleCellExperiment <- function(x,
                                       dimred,
                                       dims,
                                       grid             = NULL,
                                       nrep             = 25,
                                       split_prop       = 0.8,
                                       graph_neighbors  = 25,
                                       global_neighbors = 50,
                                       prune_threshold  = 1/15,
                                       BPPARAM          = BiocParallel::SerialParam(),
                                       reference        = NULL,
                                       add_scores       = FALSE,
                                       K_max            = NULL,
                                       K_min            = 2,
                                       grid_control     = list(),
                                       ...) {

  # --- Input checks ---
  .check_dots(...)
  if (!.is_flag(add_scores)) {
    stop("'add_scores' must be TRUE or FALSE.")
  }
  if (!is.character(dimred) || length(dimred) != 1L) {
    stop("'dimred' must be a single reducedDim name.")
  }
  if (!dimred %in% SingleCellExperiment::reducedDimNames(x)) {
    stop("'dimred' = '", dimred, "' not found in reducedDimNames(sce). ",
         "Available: ",
         paste(SingleCellExperiment::reducedDimNames(x), collapse = ", "),
         ".")
  }
  if (!.is_count(dims)) {
    stop("'dims' must be a positive integer.")
  }
  if (dims > ncol(SingleCellExperiment::reducedDim(x, dimred))) {
    stop("'dims' = ", dims, " exceeds the number of available dimensions (",
         ncol(SingleCellExperiment::reducedDim(x, dimred)), ").")
  }

  # --- Extract reduced dimensions ---
  X <- SingleCellExperiment::reducedDim(x, dimred)[, seq_len(dims),
                                                   drop = FALSE]

  # --- Convert colData column names to list of integer vectors ---
  if (is.character(reference)) {
    if (is.null(grid)) {
      stop("'reference' requires 'grid': give the resolutions at which the ",
           "reference partitions were obtained.")
    }
    missing_cols <- setdiff(reference,
                            names(SummarizedExperiment::colData(x)))
    if (length(missing_cols) > 0) {
      stop("The following 'reference' column names were not found in ",
           "colData(sce): ",
           paste(missing_cols, collapse = ", "), ".")
    }
    if (length(reference) != length(grid)) {
      stop("'reference' must have the same length as 'grid'.")
    }
    reference <- lapply(reference, function(col) {
      SummarizedExperiment::colData(x)[[col]]
    })
    # coercion to integer ids is done in calculate_stability()
  }

  # --- Run core method on matrix ---
  result <- Maple.matrix(
    x                = X,
    grid             = grid,
    nrep             = nrep,
    split_prop       = split_prop,
    graph_neighbors  = graph_neighbors,
    global_neighbors = global_neighbors,
    prune_threshold  = prune_threshold,
    BPPARAM          = BPPARAM,
    reference        = reference,
    K_max            = K_max,
    K_min            = K_min,
    grid_control     = grid_control
  )

  # --- Remove results of a previous run (they refer to another grid or tree) ---
  x <- .drop_maple_columns(x, "^Maple_(labels|path_stability|stability_R)")

  # --- Store MapleResult in metadata ---
  S4Vectors::metadata(x)$Maple <- result

  # --- Optionally write per-resolution scores to colData ---
  if (add_scores) {
    col_names <- paste0("Maple_stability_R", .fmt_res(result$grid))
    for (i in seq_along(result$grid)) {
      x[[col_names[i]]] <- result$scores[, i + 1L]
    }
  }

  return(x)
}

# =============================================================================
# grow_Maple()
# =============================================================================

#' Build the Maple partition tree
#'
#' Runs the second step of the Maple pipeline by constructing a
#' stability-weighted partition tree. Accepts either a
#' \code{SingleCellExperiment} or a \code{MapleResult} object.
#'
#' @param x A \code{SingleCellExperiment} or \code{MapleResult} object on
#'   which \code{Maple()} has been run.
#' @param in_prop_threshold Numeric between 0 and 1. Minimum proportion of a child
#'   cluster's cells that must come from a single parent cluster for the
#'   edge to be retained. Default 0.1.
#' @param qlevel Numeric between 0 and 1. Quantile of per-cell stability scores
#'   used to assign a stability value to each node. Default 0.2.
#' @param verbose Logical. If \code{TRUE}, prints a summary of the tree.
#'   Default \code{TRUE}.
#' @param ... Not used; unknown arguments raise an error.
#'
#' @return The same type as the input with the tree added. The results of a
#'   previous \code{cut_Maple()} (labels, path stability, pruned tree) are
#'   removed, as they refer to the previous tree.
#'
#' @seealso \code{\link{Maple}}, \code{\link{cut_Maple}},
#'   \code{\link{plotTree}}, \code{\link{plotDiagnostics}}
#'
#' @name grow_Maple
#' @export
grow_Maple.MapleResult <- function(x,
                                   in_prop_threshold = 0.1,
                                   qlevel            = 0.2,
                                   verbose           = TRUE,
                                   ...) {

  # --- Input checks ---
  .check_dots(...)
  if (!.is_flag(verbose)) {
    stop("'verbose' must be TRUE or FALSE.")
  }
  if (is.null(x$reference)) {
    stop("Maple() must be run before grow_Maple().")
  }
  if (!.is_scalar_num(in_prop_threshold) || in_prop_threshold < 0 ||
      in_prop_threshold > 1) {
    stop("'in_prop_threshold' must be a single value between 0 and 1.")
  }
  if (!.is_scalar_num(qlevel) || qlevel < 0 || qlevel > 1) {
    stop("'qlevel' must be a single value between 0 and 1.")
  }

  # --- Build tree ---
  tree   <- create_tree(x$reference, x$scores, x$grid,
                        in_prop_threshold, qlevel)
  x$tree <- tree
  # A new tree makes the pruning of the previous one obsolete
  x["pruned_tree"]    <- list(NULL)
  x["labels"]         <- list(NULL)
  x["path_stability"] <- list(NULL)

  if (verbose) {
    message("Maple tree built: ", igraph::vcount(tree), " nodes, ",
            igraph::ecount(tree), " edges.")
  }

  return(x)
}

#' @rdname grow_Maple
#' @export
grow_Maple.default <- function(x, ...) .unsupported_input("grow_Maple", x)

#' @rdname grow_Maple
#' @export
grow_Maple.SingleCellExperiment <- function(x,
                                            in_prop_threshold = 0.1,
                                            qlevel            = 0.2,
                                            verbose           = TRUE,
                                            ...) {

  # --- Input checks ---
  .check_dots(...)
  if (is.null(S4Vectors::metadata(x)$Maple)) {
    stop("Maple() must be run before grow_Maple(). ",
         "No Maple results found in metadata(sce)$Maple.")
  }

  # --- Run core method on MapleResult ---
  S4Vectors::metadata(x)$Maple <- grow_Maple.MapleResult(
    S4Vectors::metadata(x)$Maple,
    in_prop_threshold = in_prop_threshold,
    qlevel            = qlevel,
    verbose           = verbose
  )
  x <- .drop_maple_columns(x, "^Maple_(labels|path_stability)$")

  return(x)
}

# =============================================================================
# cut_Maple()
# =============================================================================

#' Prune the Maple tree to obtain the optimal multi-resolution partition
#'
#' Runs the third step of the Maple pipeline by pruning the
#' stability-weighted partition tree. Accepts either a
#' \code{SingleCellExperiment} or a \code{MapleResult} object.
#'
#' @param x A \code{SingleCellExperiment} or \code{MapleResult} object on
#'   which \code{Maple()} and \code{grow_Maple()} have been run.
#' @param stability_threshold Numeric between 0 and 1 or \code{"adaptive"}.
#'   Minimum stability score for a node to be considered valid. If
#'   \code{"adaptive"}, set to the median stability score across all cells
#'   and resolutions (excluding the virtual root). Use
#'   \code{plotDiagnostics()} to inspect the stability distribution before
#'   choosing a threshold. Default 0.8.
#' @param min_size Integer. Minimum number of cells for a node to be
#'   considered valid. Default 100.
#' @param verbose Logical. If \code{TRUE}, prints a pruning summary.
#'   Default \code{TRUE}.
#' @param ... Not used; unknown arguments raise an error.
#'
#' @return The same type as the input with labels and path stability added.
#'   For \code{MapleResult}, results are stored in \code{x$labels} (a factor
#'   whose levels follow the label numbering, with \code{"unresolved"} last),
#'   \code{x$path_stability} and \code{x$pruned_tree}. For
#'   \code{SingleCellExperiment}, labels and path stability are stored in
#'   \code{colData(sce)$Maple_labels} and
#'   \code{colData(sce)$Maple_path_stability}. Cells that belong to no stable
#'   cluster are \code{"unresolved"} and have \code{NA} path stability.
#'
#' @seealso \code{\link{Maple}}, \code{\link{grow_Maple}},
#'   \code{\link{plotPruning}}, \code{\link{plotDiagnostics}}
#'
#' @name cut_Maple
#' @export
cut_Maple.MapleResult <- function(x,
                                  stability_threshold = 0.8,
                                  min_size            = 100,
                                  verbose             = TRUE,
                                  ...) {

  # --- Input checks ---
  .check_dots(...)
  if (!.is_flag(verbose)) {
    stop("'verbose' must be TRUE or FALSE.")
  }
  if (is.null(x$tree)) {
    stop("grow_Maple() must be run before cut_Maple().")
  }
  if (!.is_count(min_size)) {
    stop("'min_size' must be a positive integer.")
  }
  if (length(stability_threshold) != 1L) {
    stop("'stability_threshold' must be a single value between 0 and 1 or 'adaptive'.")
  }

  # --- Adaptive threshold ---
  if (is.character(stability_threshold) &&
      stability_threshold == "adaptive") {
    stability_threshold <- median(x$scores[, -1], na.rm = TRUE)
    if (verbose) {
      message("Using adaptive stability threshold: ",
              round(stability_threshold, 3), ".")
    }
  } else if (!.is_scalar_num(stability_threshold) ||
             stability_threshold < 0 ||
             stability_threshold > 1) {
    stop("'stability_threshold' must be a numeric value between 0 and 1 ",
         "or 'adaptive'.")
  }

  # --- Prune tree ---
  final_res <- stability_pruning(
    reference           = x$reference,
    grid                = x$grid,
    scores              = x$scores,
    tree                = x$tree,
    stability_threshold = stability_threshold,
    min_size            = min_size
  )

  # --- Store results ---
  # Pruned tree stored separately to preserve original for plotTree()
  x$pruned_tree    <- final_res$tree
  x$labels         <- final_res$final_labels
  x$path_stability <- final_res$path_stability

  # --- Verbose summary ---
  if (verbose) {
    n_clusters   <- length(levels(final_res$final_labels)) -
      as.integer("unresolved" %in% levels(final_res$final_labels))
    n_unresolved <- sum(final_res$final_labels == "unresolved",
                        na.rm = TRUE)
    message("Maple pruning complete: ", n_clusters, " clusters found ",
            "(stability_threshold = ", round(stability_threshold, 3),
            ", min_size = ", min_size, "). ",
            n_unresolved, " unresolved cells.")
  }

  return(x)
}

#' @rdname cut_Maple
#' @export
cut_Maple.default <- function(x, ...) .unsupported_input("cut_Maple", x)

#' @rdname cut_Maple
#' @export
cut_Maple.SingleCellExperiment <- function(x,
                                           stability_threshold = 0.8,
                                           min_size            = 100,
                                           verbose             = TRUE,
                                           ...) {

  # --- Input checks ---
  .check_dots(...)
  if (is.null(S4Vectors::metadata(x)$Maple)) {
    stop("Maple() must be run before cut_Maple(). ",
         "No Maple results found in metadata(sce)$Maple.")
  }
  if (is.null(S4Vectors::metadata(x)$Maple$tree)) {
    stop("grow_Maple() must be run before cut_Maple(). ",
         "No tree found in metadata(sce)$Maple$tree.")
  }

  # --- Run core method on MapleResult ---
  result <- cut_Maple.MapleResult(
    S4Vectors::metadata(x)$Maple,
    stability_threshold = stability_threshold,
    min_size            = min_size,
    verbose             = verbose
  )

  # --- Store results back in SCE ---
  S4Vectors::metadata(x)$Maple     <- result
  x$Maple_labels                    <- result$labels
  x$Maple_path_stability            <- result$path_stability

  return(x)
}
