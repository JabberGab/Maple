
##### Core functions

#' Compute per-cell stability scores across a resolution grid
#'
#' Estimates the stability of each cell's cluster assignment by repeatedly
#' subsampling the data, running Leiden clustering on the subsampled graph,
#' projecting labels back to held-out cells via k-NN majority vote, and
#' computing per-cell Jaccard scores against a reference partition. Scores
#' are averaged across \code{nrep} iterations.
#'
#' The stability-via-subsampling framework follows Yu et al. (2019). A global
#' KNN index is built once with \code{global_neighbors} neighbours per cell and
#' filtered to each subsample via \code{.remap_knn()}, avoiding repeated index
#' construction.
#'
#' By a Binomial argument, the number of valid neighbours of a cell after
#' filtering to a subsample is Binomial(\code{global_neighbors},
#' \code{split_prop}). \code{global_neighbors = graph_neighbors / split_prop}
#' only gives \code{graph_neighbors} valid neighbours on average, so a large
#' fraction of the cells (about 40\% for the defaults of 25 and 0.8) would fall
#' short; a margin is needed. The probability that a cell has fewer than
#' \code{graph_neighbors} valid neighbours is
#' \code{pbinom(graph_neighbors - 1, global_neighbors, split_prop)}: about
#' 5e-5 for \code{global_neighbors = 45} and 5e-7 for the default 50. A warning
#' is given before the run if this probability exceeds 1e-4 (for the defaults,
#' \code{global_neighbors < 45}). Cells that still fall short repeat themselves
#' as neighbours (their own index fills the missing slots) and are counted; a
#' second warning is given at the end if they exceed 0.01\% of all
#' cell-iterations.
#'
#' The resolution grid is given in one of two ways:
#' \itemize{
#'   \item \code{grid}: a user-supplied vector of resolutions (optionally with
#'     pre-computed \code{reference} partitions);
#'   \item \code{K_max} (and optionally \code{K_min}): the grid is found by
#'     \code{make_grid()} on the reference SNN graph, i.e. the same graph built
#'     from the global KNN index that is used for the subsamples, and the
#'     partitions found by the search are used as reference partitions.
#' }
#'
#' \strong{Reproducibility.} Leiden and the subsampling are random and run
#' through BiocParallel, which draws its own random streams:
#' \code{set.seed()} alone does not make the result reproducible, not even
#' with \code{SerialParam()}. Set \code{RNGseed} in the
#' \code{BiocParallelParam}, e.g. \code{SerialParam(RNGseed = 1)} or
#' \code{MulticoreParam(4, RNGseed = 1)}; the result is then identical for the
#' serial and the multicore backends. With the automatic grid, the reference
#' partitions come from \code{make_grid()} and are controlled by
#' \code{grid_control$seed} (default 42), independently of \code{RNGseed}.
#'
#' \strong{Memory.} Each worker builds the SNN graph of its subsample, so peak
#' memory is roughly the number of workers times the per-worker peak. On large
#' datasets choose \code{workers} according to the available memory. The
#' returned score and reference matrices have \code{n_obs x (n_grid + 1)}
#' entries each.
#'
#' @param X Numeric matrix of dimensions (n_obs x dims) containing the reduced
#'   dimension representation of the data.
#' @param grid \code{NULL} or a numeric vector of strictly positive, distinct
#'   resolutions at which Leiden clustering is run. It is sorted increasingly
#'   (together with \code{reference} if given; a message reports the
#'   reordering). Exactly one of \code{grid} and \code{K_max} must be given.
#' @param nrep Integer. Number of subsampling iterations. Default 25.
#' @param split_prop Numeric in (0, 1). Proportion of cells to subsample at
#'   each iteration. Default 0.8.
#' @param graph_neighbors Integer. Number of neighbours used to build the SNN
#'   graph and for the k-NN majority vote of held-out cells. Default 25.
#' @param global_neighbors Integer, at least \code{graph_neighbors}. Number of
#'   neighbours in the global KNN index, from which the neighbours of each
#'   subsample are taken. See Details for how to choose it. Default 50.
#' @param prune_threshold Numeric between 0 and 1. SNN edge weight threshold.
#'   Default \code{1/15}.
#' @param BPPARAM A \code{BiocParallelParam} object controlling parallelisation.
#'   Default is \code{SerialParam()} for serial execution, which works on all
#'   platforms. For parallel execution pass \code{MulticoreParam(workers = 4)}
#'   on Linux/macOS, \code{SnowParam(workers = 4)} on Windows, or
#'   \code{MulticoreParam(workers = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))}
#'   on a SLURM HPC cluster. Set \code{RNGseed} for reproducible runs (also with
#'   \code{SerialParam()}); see the Reproducibility and Memory paragraphs in
#'   Details.
#' @param reference \code{NULL} or partitions at each resolution of \code{grid}
#'   (same order): a list of vectors, or a matrix or data frame with one column
#'   per resolution, each of length \code{n_obs}. Cluster ids must be
#'   non-missing. If \code{NULL}, they are computed by Leiden clustering on the
#'   full graph (or taken from the grid search when \code{K_max} is given).
#'   Requires \code{grid}.
#' @param K_max \code{NULL} or a single integer greater than \code{K_min}.
#'   Largest number of clusters wanted; if given, the grid is found
#'   automatically with \code{make_grid()}.
#' @param K_min Single integer, at least 2. Smallest number of clusters wanted
#'   for the automatic grid. Ignored (with a warning if not 2) when
#'   \code{grid} is given. Default 2.
#' @param grid_control Named list of further arguments for \code{make_grid()}
#'   (e.g. \code{n_levels}, \code{seed}, \code{warm_start}). Ignored when
#'   \code{grid} is given. Default \code{list()}.
#'
#' @return A list with four elements:
#'   \describe{
#'     \item{scores}{Numeric matrix, \code{n_obs x (n_grid + 1)}: mean per-cell
#'       Jaccard stability over the \code{nrep} subsamples. Column 1 is the
#'       virtual root (resolution 0, all 1). Columns are named by resolution
#'       (display only).}
#'     \item{reference}{Numeric (integer-valued) matrix,
#'       \code{n_obs x (n_grid + 1)}: reference cluster ids per resolution;
#'       column 1 is the virtual root (all 1).}
#'     \item{grid}{The resolutions used, in increasing order.}
#'     \item{grid_info}{\code{NULL} if \code{grid} was supplied, otherwise the
#'       output of \code{make_grid()} without its \code{reference} element.}
#'   }
#'
#' @references
#' Yu, H., Chapman, B., Di Florio, A. et al. (2019). Bootstrapping estimates
#' of stability for clusters, observations and model selection.
#' \emph{Computational Statistics}, \strong{34}, 349--372.
#' \doi{10.1007/s00180-018-0830-y}
#'
#' @seealso \code{\link{make_grid}}
#'
#' @export
calculate_stability <- function(X,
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
                                grid_control     = list()) {

  # --- Input checks ---
  checked   <- .check_stability_inputs(X, grid, nrep, split_prop,
                                       graph_neighbors, global_neighbors,
                                       prune_threshold, BPPARAM, reference,
                                       K_max, K_min, grid_control)
  grid      <- checked$grid
  reference <- checked$reference
  rm(checked)

  # --- Setup ---
  n_obs <- nrow(X)

  # Build global KNN index once
  nn_global <- BiocNeighbors::findKNN(X,
                                      k            = global_neighbors,
                                      BNPARAM      = BiocNeighbors::AnnoyParam(),
                                      get.distance = FALSE)$index

  ref_graph <- NULL
  grid_info <- NULL

  # --- Automatic grid: search on the same reference graph ---
  if (is.null(grid)) {
    if (!isFALSE(grid_control$verbose)) {
      message("Searching the resolution grid (K_min = ", K_min,
              ", K_max = ", K_max, ")...")
    }
    ref_graph <- .create_graph(nn_global[, seq_len(graph_neighbors), drop = FALSE],
                               prune_threshold)
    # The graph is passed as a symbol, so that it is not copied into the call
    # (an error inside make_grid() would otherwise deparse the whole graph).
    grid_info <- do.call(make_grid,
                         c(list(g = quote(ref_graph),
                                K_max = K_max, K_min = K_min),
                           grid_control),
                         envir = environment())
    grid      <- grid_info$grid
    reference <- unname(grid_info$reference)
    grid_info$reference <- NULL     # kept once, in the reference matrix
  }

  # --- Reference partitions ---
  if (is.null(reference)) {
    message("Computing reference partitions via Leiden...")
    if (is.null(ref_graph)) {
      ref_graph <- .create_graph(nn_global[, seq_len(graph_neighbors), drop = FALSE],
                                 prune_threshold)
    }
    ref_labels <- BiocParallel::bplapply(grid, function(r) {
      igraph::cluster_leiden(ref_graph,
                             resolution = r,
                             objective_function = "modularity")$membership
    }, BPPARAM = BPPARAM)
  } else {
    ref_labels <- reference
  }

  # The reference graph is not needed any more: free it before the subsampling
  # (it is the largest object of the master process).
  rm(ref_graph, reference)
  invisible(gc())

  # --- Subsampling loop ---
  # The worker is an internal function (not a closure over this frame), so that
  # only the objects passed below are sent to the workers.
  message("Computing stability scores...")
  results <- BiocParallel::bplapply(
    seq_len(nrep), .stability_rep,
    emb             = X,
    nn_global       = nn_global,
    ref_labels      = ref_labels,
    grid            = grid,
    split_prop      = split_prop,
    graph_neighbors = graph_neighbors,
    prune_threshold = prune_threshold,
    BPPARAM         = BPPARAM)

  # --- Accumulate fallback warning ---
  total_fallbacks <- sum(vapply(results, function(x) x$n_fallback, numeric(1)))
  frac_fallbacks  <- total_fallbacks / (n_obs * nrep)
  if (frac_fallbacks > .max_short_fraction) {
    warning(sprintf(paste0(
      "%d of %d cell-iterations (%.2g%%) had fewer than graph_neighbors = %d ",
      "valid neighbours after filtering to the subsample. Consider increasing ",
      "global_neighbors (see Details)."),
      as.integer(total_fallbacks), as.integer(n_obs) * as.integer(nrep),
      100 * frac_fallbacks, as.integer(graph_neighbors)),
      call. = FALSE)
  }

  # --- Average scores across iterations ---
  scores <- Reduce("+", lapply(results, function(x) x$scores)) / nrep
  rm(results)

  # --- Format reference and score matrices ---
  # Column names are display labels only; the pipeline indexes columns by
  # position (column j + 1 <-> grid[j]), never by name.
  res_labels           <- .fmt_res(grid)
  ref_matrix           <- do.call(cbind, ref_labels)
  colnames(ref_matrix) <- res_labels
  colnames(scores)     <- res_labels

  # --- Prepend virtual root (resolution 0): all cells in cluster 1, stability 1 ---
  virtual_ref    <- matrix(1L, nrow = n_obs, ncol = 1,
                           dimnames = list(NULL, "0"))
  virtual_scores <- matrix(1,  nrow = n_obs, ncol = 1,
                           dimnames = list(NULL, "0"))

  ref_matrix <- cbind(virtual_ref,    ref_matrix)
  scores     <- cbind(virtual_scores, scores)

  return(list(scores    = scores,
              reference = ref_matrix,
              grid      = grid,
              grid_info = grid_info))
}

#' Build a stability-weighted partition tree
#'
#' Constructs a directed tree where nodes are (resolution, cluster) pairs and
#' edges connect parent clusters to child clusters across adjacent resolutions,
#' filtered by a minimum cell overlap proportion. Each node is weighted by its
#' stability score, computed as the \code{qlevel}-th quantile of its cells'
#' stability scores. A virtual root node at resolution 0 containing all cells
#' with stability 1 is prepended to the tree, guaranteeing a valid fallback
#' for every cell during pruning.
#'
#' Nodes are named \code{"<level>_<cluster>"}, where \code{level} is the
#' position of the resolution in \code{grid} (0 for the virtual root, so the
#' root is always \code{"0_1"}). Naming by position rather than by resolution
#' value makes the tree independent of how many decimals the resolutions have.
#' The exact resolution is stored in the \code{resolution} node attribute.
#'
#' Edges are kept only if \code{in_prop >= in_prop_threshold}. A node whose
#' candidate parents all fall below the threshold has no parent and is
#' unreachable from the root; \code{stability_pruning()} never visits it, so
#' its cells are \dQuote{unresolved} unless another frontier node covers them.
#' A node can have several parents when \code{in_prop_threshold < 0.5}.
#'
#' @param reference Numeric (integer-valued) matrix of dimensions
#'   (n_obs x n_grid + 1) as returned by \code{calculate_stability()}, with the
#'   first column being the virtual root (all 1s) and subsequent columns
#'   containing Leiden partition labels at each resolution in \code{grid}. Must
#'   not contain \code{NA}.
#' @param scores Numeric matrix of dimensions (n_obs x n_grid + 1) as
#'   returned by \code{calculate_stability()}, with the first column being
#'   the virtual root stability scores (all 1s) and subsequent columns
#'   containing per-cell Jaccard stability scores at each resolution.
#' @param grid Numeric vector of resolution values, not including resolution 0
#'   (the virtual root). Must match the columns of \code{reference} and
#'   \code{scores} excluding the first column.
#' @param in_prop_threshold Numeric between 0 and 1. Minimum proportion of a child
#'   cluster's cells that must come from a single parent cluster for the
#'   edge to be retained. Higher values produce a cleaner tree with fewer
#'   cross-resolution connections.
#' @param qlevel Numeric between 0 and 1. Quantile of per-cell stability scores
#'   used to assign a stability value to each node. Lower values are more
#'   conservative.
#'
#' @return A directed \code{igraph} object. Node attributes: \code{name},
#'   \code{level} (integer; 0 = virtual root), \code{resolution},
#'   \code{cluster} (character), \code{size} and \code{stability}. Edge
#'   attributes: \code{overlap} (number of shared cells), \code{in_prop}
#'   (overlap divided by the size of the child) and \code{out_prop} (overlap
#'   divided by the size of the parent).
#'
#' @export
create_tree <- function(reference,
                        scores,
                        grid,
                        in_prop_threshold,
                        qlevel) {

  # --- Input checks ---
  if (!is.matrix(reference) || !is.matrix(scores) ||
      nrow(reference) != nrow(scores)) {
    stop("'reference' and 'scores' must be matrices with the same number of ",
         "rows.")
  }
  if (!is.numeric(grid) || anyNA(reference) || anyNA(scores)) {
    stop("'grid' must be numeric and 'reference'/'scores' must not contain NA.")
  }
  if (ncol(reference) != length(grid) + 1L || ncol(scores) != length(grid) + 1L) {
    stop("'reference' and 'scores' must have length(grid) + 1 columns ",
         "(virtual root first).")
  }
  if (!.is_scalar_num(in_prop_threshold) ||
      in_prop_threshold < 0 || in_prop_threshold > 1) {
    stop("'in_prop_threshold' must be a single number in [0, 1].")
  }
  if (!.is_scalar_num(qlevel) || qlevel < 0 || qlevel > 1) {
    stop("'qlevel' must be a single number in [0, 1].")
  }

  n_obs  <- nrow(reference)
  n_grid <- length(grid)

  # --- Virtual root node at resolution 0 ---
  virtual_node <- data.frame(
    name       = "0_1",
    level      = 0L,
    resolution = 0,
    cluster    = "1",
    size       = n_obs,
    stability  = 1,
    stringsAsFactors = FALSE
  )

  # --- Nodes for each resolution in grid ---
  # reference and scores columns: 1 = virtual root, 2..(n_grid+1) = grid
  nodes_list <- vector("list", n_grid)
  for (i in seq_len(n_grid)) {
    col         <- i + 1  # offset by 1 for virtual root column
    labels      <- reference[, col]
    clust_sizes <- table(labels)
    clust_stab  <- tapply(scores[, col], labels,
                          function(x) quantile(x, qlevel))
    nodes_list[[i]] <- data.frame(
      name       = paste0(i, "_", names(clust_sizes)),
      level      = i,
      resolution = grid[i],
      cluster    = names(clust_sizes),
      size       = as.numeric(clust_sizes),
      stability  = as.numeric(clust_stab[names(clust_sizes)]),
      stringsAsFactors = FALSE
    )
  }

  nodes_df <- rbind(virtual_node, do.call(rbind, nodes_list))

  # --- Edges from virtual root to grid[1] nodes ---
  first_col   <- reference[, 2]  # grid[1] labels
  first_sizes <- table(first_col)
  virtual_edges <- data.frame(
    from     = "0_1",
    to       = paste0("1_", names(first_sizes)),
    overlap  = as.numeric(first_sizes),
    in_prop  = 1,
    out_prop = as.numeric(first_sizes) / n_obs,
    stringsAsFactors = FALSE
  )

  # --- Edges between adjacent resolutions ---
  edges_list <- vector("list", max(n_grid - 1L, 0L))
  for (i in seq_len(n_grid - 1)) {
    col_father    <- i + 1
    col_son       <- i + 2
    father_labels <- reference[, col_father]
    son_labels    <- reference[, col_son]
    tt            <- table(father_labels, son_labels)
    overlap_df    <- as.data.frame(as.table(tt), stringsAsFactors = FALSE)
    colnames(overlap_df) <- c("father_clust", "son_clust", "overlap")
    overlap_df    <- overlap_df[overlap_df$overlap > 0, ]
    overlap_df$from     <- paste0(i,      "_", overlap_df$father_clust)
    overlap_df$to       <- paste0(i + 1L, "_", overlap_df$son_clust)
    sizes_from    <- nodes_df$size[match(overlap_df$from, nodes_df$name)]
    sizes_to      <- nodes_df$size[match(overlap_df$to,   nodes_df$name)]
    overlap_df$out_prop <- overlap_df$overlap / sizes_from
    overlap_df$in_prop  <- overlap_df$overlap / sizes_to
    overlap_df    <- overlap_df[overlap_df$in_prop >= in_prop_threshold, ]
    edges_list[[i]] <- overlap_df[, c("from", "to", "overlap",
                                      "in_prop", "out_prop")]
  }

  edges_df <- rbind(virtual_edges, do.call(rbind, edges_list))

  # --- Build igraph tree ---
  tree <- igraph::graph_from_data_frame(
    d        = edges_df,
    vertices = nodes_df,
    directed = TRUE
  )

  return(tree)
}

#' Prune the Maple tree to find the optimal multi-resolution partition
#'
#' Traverses the tree by depth-first search from the virtual root and returns
#' the frontier of valid nodes. A node is valid if its stability is at least
#' \code{stability_threshold} and its size at least \code{min_size}. A split of
#' a node is accepted if at least two of its children yield a valid frontier,
#' or if all of them do; the node is then replaced by the frontiers of its
#' children. Otherwise the node itself is kept if it is valid, and discarded
#' if not (a single valid child under a rejected split is discarded). Cells
#' that belong to no frontier node, including all cells if the split of the
#' root is rejected, are labelled \dQuote{unresolved}: the data are treated as
#' a single cluster that cannot be split.
#'
#' @param reference Numeric (integer-valued) matrix of dimensions
#'   (n_obs x n_grid + 1) as returned by \code{calculate_stability()}. Must not
#'   contain \code{NA}.
#' @param grid Numeric vector of resolution values, not including resolution 0.
#'   Used to check that \code{reference} and \code{scores} have the expected
#'   number of columns.
#' @param scores Numeric matrix of dimensions (n_obs x n_grid + 1) as
#'   returned by \code{calculate_stability()}.
#' @param tree A directed \code{igraph} object as returned by
#'   \code{create_tree()}.
#' @param stability_threshold Numeric between 0 and 1. Minimum stability score
#'   for a node to be considered valid.
#' @param min_size Integer. Minimum number of cells for a node to be
#'   considered valid.
#'
#' @return A list with three elements:
#'   \describe{
#'     \item{final_labels}{Factor of length \code{n_obs}. Labels are
#'       \code{<number>_R<resolution>}, numbered by increasing resolution and
#'       then cluster id; the levels follow this order, with
#'       \dQuote{unresolved} last.}
#'     \item{path_stability}{Numeric vector of length \code{n_obs}: the minimum
#'       of the cell's own stability scores from level 1 to the level of its
#'       assigned node. \code{NA} for unresolved cells.}
#'     \item{tree}{The input tree with node attributes \code{node_status}
#'       (\dQuote{Optimal}, \dQuote{Path}, \dQuote{Tree}) and
#'       \code{maple_label} (label of the frontier nodes, \code{NA}
#'       otherwise), and edge attribute \code{is_path}.}
#'   }
#'
#' @export
stability_pruning <- function(reference,
                              grid,
                              scores,
                              tree,
                              stability_threshold,
                              min_size) {

  # --- 0. Input checks ---
  if (!inherits(tree, "igraph") || !igraph::is_directed(tree)) {
    stop("'tree' must be a directed igraph object as returned by ",
         "create_tree().")
  }
  if (!is.matrix(reference) || !is.matrix(scores) ||
      nrow(reference) != nrow(scores) || anyNA(reference)) {
    stop("'reference' and 'scores' must be matrices with the same number of ",
         "rows; 'reference' must not contain NA.")
  }
  if (!.is_scalar_num(stability_threshold) ||
      stability_threshold < 0 || stability_threshold > 1) {
    stop("'stability_threshold' must be a single number in [0, 1].")
  }
  if (!.is_count(min_size)) {
    stop("'min_size' must be a single positive integer.")
  }

  # --- 1. Extract data structures from igraph ---
  nodes_df <- igraph::as_data_frame(tree, what = "vertices")
  edges_df <- igraph::as_data_frame(tree, what = "edges")

  if (is.null(nodes_df$level)) {
    stop("The tree has no 'level' node attribute: it was built by an older ",
         "version of create_tree(). Rebuild it with grow_Maple().")
  }
  if (ncol(reference) != length(grid) + 1L || ncol(scores) != length(grid) + 1L) {
    stop("'reference' and 'scores' must have length(grid) + 1 columns ",
         "(virtual root first).")
  }

  # --- 2. DFS setup ---
  isValid <- setNames(
    nodes_df$stability >= stability_threshold & nodes_df$size >= min_size,
    nodes_df$name
  )
  adj <- split(edges_df$to, edges_df$from)

  # Virtual root is always the single root node
  root_node   <- "0_1"
  final_nodes <- character(0)

  # Shared memoisation environment across all DFS calls
  memo_env <- new.env(hash = TRUE, parent = emptyenv())

  # --- 3. DFS pruning from virtual root ---
  res <- .dfs_prune(root_node, adj, isValid, memo_env)

  if (!is.null(res)) {
    final_nodes <- res
  } else {
    final_nodes <- root_node
  }

  # Remove duplicates
  final_nodes <- unique(final_nodes)

  # --- 4. Cluster naming ---
  name_dict <- .assign_maple_names(final_nodes, nodes_df)
  # Always ensure "0_1" maps to "unresolved"
  name_dict["0_1"] <- "unresolved"

  # --- 5. Build assignment matrix ---
  # Column of reference/scores = level + 1 (level 0 = virtual root, column 1)
  n_cells      <- nrow(reference)
  n_final      <- length(final_nodes)
  A            <- matrix(FALSE, nrow = n_cells, ncol = n_final)
  idx_node     <- match(final_nodes, nodes_df$name)
  col_idx_node <- as.integer(nodes_df$level[idx_node]) + 1L
  clust_vals   <- as.integer(nodes_df$cluster[idx_node])

  for (j in seq_len(n_final)) {
    A[, j] <- reference[, col_idx_node[j]] == clust_vals[j]
  }

  # --- 6. Conflict resolution and assignment ---
  n_total          <- rowSums(A)
  final_labels_raw <- character(n_cells)

  # Unresolved cells (no matching final node)
  final_labels_raw[n_total == 0] <- "0_1"

  # Unique assignment (one TRUE per row: "first" only removes RNG dependence)
  idx_1 <- which(n_total == 1)
  if (length(idx_1) > 0) {
    final_labels_raw[idx_1] <- final_nodes[max.col(A[idx_1, , drop = FALSE],
                                                   ties.method = "first")]
  }

  # Conflict resolution via stability scores
  idx_m <- which(n_total > 1)
  if (length(idx_m) > 0) {
    S_nodes  <- matrix(-1, nrow = length(idx_m), ncol = n_final)
    for (j in seq_len(n_final)) {
      S_nodes[, j] <- scores[idx_m, col_idx_node[j]]
    }
    S_masked <- ifelse(A[idx_m, , drop = FALSE], S_nodes, -1)
    col_win  <- max.col(S_masked, ties.method = "first")
    final_labels_raw[idx_m] <- final_nodes[col_win]
  }

  # --- 7. Path stability ---
  # NA for unresolved cells (virtual root or n_total == 0)
  path_stability <- rep(NA_real_, n_cells)

  for (j in seq_len(n_final)) {
    if (final_nodes[j] == "0_1") next
    idx_cells <- which(final_labels_raw == final_nodes[j])
    if (length(idx_cells) > 0) {
      res_max <- col_idx_node[j]
      path_stability[idx_cells] <- matrixStats::rowMins(
        scores[idx_cells, seq_len(res_max), drop = FALSE],
        na.rm = TRUE
      )
    }
  }

  # --- 8. Translate raw node names to human-readable labels ---
  final_labels <- unname(name_dict[final_labels_raw])

  # --- 9. Tree annotation ---
  if (length(final_nodes) > 0) {
    path_nodes <- final_nodes
    curr       <- final_nodes

    while (length(curr) > 0) {
      parents    <- edges_df$from[edges_df$to %in% curr]
      curr       <- unique(parents)
      path_nodes <- unique(c(path_nodes, curr))
    }

    node_names  <- igraph::V(tree)$name
    node_status <- rep("Tree", length(node_names))
    node_status[node_names %in% path_nodes]  <- "Path"
    node_status[node_names %in% final_nodes] <- "Optimal"

    igraph::V(tree)$node_status <- node_status

    maple_label <- rep(NA_character_, length(node_names))
    is_final    <- node_names %in% final_nodes
    maple_label[is_final] <- name_dict[node_names[is_final]]
    igraph::V(tree)$maple_label <- maple_label
    igraph::E(tree)$is_path     <- edges_df$to %in% path_nodes
  }

  # Levels: label order (guaranteed by .assign_maple_names), "unresolved" last
  return(list(
    final_labels   = factor(final_labels,
                            levels = intersect(c(name_dict[name_dict != "unresolved"],
                                                 "unresolved"),
                                               final_labels)),
    path_stability = path_stability,
    tree           = tree
  ))
}
