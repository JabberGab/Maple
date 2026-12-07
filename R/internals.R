
##### Internal helpers

# Largest tolerated fraction of cell-iterations in which a cell has fewer than
# `graph_neighbors` valid neighbours after filtering the global KNN index to a
# subsample. Used by the input check (predicted from the Binomial model) and by
# calculate_stability() (observed). For graph_neighbors = 25 and
# split_prop = 0.8 it corresponds to global_neighbors >= 45.
.max_short_fraction <- 1e-4

#' Classify held-out cells via k-NN majority vote
#'
#' Assigns cluster labels to held-out cells by majority vote over their
#' \code{graph_neighbors} nearest neighbours within the subsampled partition.
#' The vote is unweighted. In a tie, \code{collapse::fmode()} (default
#' \code{ties = "first"}) returns the tied label that first reaches the maximum
#' count when the neighbours are scanned from nearest to farthest; for
#' neighbours labelled 3, 1, 1, 3 (nearest first) the result is 1, not the
#' label 3 of the nearest neighbour.
#'
#' @param n_obs Integer. Total number of cells in the full dataset.
#' @param id Integer vector. Indices of the subsampled cells;
#'   \code{labels[i]} is the label of cell \code{id[i]}.
#' @param labels Numeric vector. Cluster labels for the subsampled cells,
#'   as returned by Leiden clustering on the subsampled graph.
#' @param graph_neighbors Integer. Number of nearest neighbours used for the
#'   majority vote.
#' @param nns List output of \code{BiocNeighbors::queryKNN()}, containing an
#'   \code{index} matrix of dimensions (n_held_out x graph_neighbors). Row
#'   \code{j} belongs to the \code{j}-th held-out cell in increasing order of
#'   its global index (the order of \code{seq_len(n_obs)[-id]}); its entries are
#'   local indices into the subsampled cells, sorted by increasing distance.
#'
#' @return Numeric vector of length \code{n_obs} containing cluster labels
#'   for all cells: subsampled cells retain their Leiden label, held-out
#'   cells receive the majority vote label of their nearest neighbours in the
#'   subsample.
#'
#' @keywords internal
.map_obs <- function(n_obs, id, labels, graph_neighbors, nns) {
  stopifnot(ncol(nns$index) == graph_neighbors,
            nrow(nns$index) == n_obs - length(id),
            length(labels) == length(id))
  new_labels <- numeric(n_obs)
  new_labels[id] <- labels
  # labels[nns$index] is read column by column (all first neighbours, then all
  # second neighbours, ...). With byrow = TRUE the matrix has one row per
  # neighbour rank and one COLUMN per held-out cell, which is what the
  # column-wise fmode() needs. Do not transpose.
  new_labels[-id] <- collapse::fmode(
    matrix(labels[nns$index], nrow = graph_neighbors, byrow = TRUE)
  )
  return(new_labels)
}

#' Compute per-cell Jaccard stability scores
#'
#' For each cell, computes the Jaccard similarity between its cluster in the
#' subsampled partition and its cluster in the reference partition:
#' \code{n_ij / (n_i + n_j - n_ij)}, where \code{n_i} and \code{n_j} are the
#' sizes of the two clusters and \code{n_ij} the number of cells they share.
#' The score reflects how consistently the cell is assigned across subsampling
#' iterations. The per-cell Jaccard scoring approach is based on Yu et al.
#' (2019).
#'
#' Cluster sizes and shared counts are obtained by coding the two labels and
#' counting the occupied (subsample cluster, reference cluster) pairs, so memory
#' is proportional to the number of cells and not to the product of the numbers
#' of clusters of the two partitions.
#'
#' @param star_labels Vector. Cluster labels for all cells from the
#'   subsampled partition (after majority vote for held-out cells).
#' @param ref_labels Vector. Cluster labels for all cells from the
#'   reference partition at the same resolution.
#'
#' @return Numeric vector of length \code{n_obs} containing per-cell Jaccard
#'   scores between 0 and 1, where 1 indicates perfect agreement between the
#'   subsampled and reference partitions for that cell's clusters.
#'
#' @references
#' Yu, H., Chapman, B., Di Florio, A. et al. (2019). Bootstrapping estimates
#' of stability for clusters, observations and model selection.
#' \emph{Computational Statistics}, \strong{34}, 349--372.
#' \doi{10.1007/s00180-018-0830-y}
#'
#' @keywords internal
.obs_score <- function(star_labels, ref_labels) {
  s_code <- match(star_labels, unique(star_labels))
  r_code <- match(ref_labels,  unique(ref_labels))
  size_s <- tabulate(s_code)
  size_r <- tabulate(r_code)
  pair   <- s_code + (r_code - 1) * length(size_s)   # one code per (s, r) pair
  u      <- match(pair, unique(pair))
  n_ij   <- tabulate(u)[u]
  n_ij / (size_s[s_code] + size_r[r_code] - n_ij)
}

#' Build a pruned shared nearest neighbour graph
#'
#' Constructs a Shared Nearest Neighbour (SNN) graph from a KNN index matrix,
#' weights edges by the Jaccard similarity between neighbourhood sets, and
#' removes edges whose weight falls below a pruning threshold. Called on both
#' the full KNN index (to build the reference graph, also used by the grid
#' search) and the filtered subsample KNN index (to build each subsampled
#' graph). Note that the subsampled graph is not a subgraph of the full graph:
#' both edge presence and weights change when the neighbourhood structure is
#' recomputed within the subsample.
#'
#' With larger numbers of neighbours the SNN graph becomes denser compared to
#' typical scran/bluster usage (10 neighbours). Pruning via
#' \code{prune_threshold} is therefore important to remove spurious weak
#' connections. The larger \code{global_neighbors} of
#' \code{calculate_stability()} is motivated by the subsampling design: each
#' cell needs enough neighbours to retain \code{graph_neighbors} valid
#' connections after filtering to the subsample (see
#' \code{calculate_stability()} for the Binomial argument).
#'
#' Memory: the unpruned graph is the peak of the function (it has of the order
#' of \code{n_cells * graph_neighbors} to \code{n_cells * graph_neighbors^2 / 2}
#' edges before pruning), and every worker of \code{calculate_stability()}
#' builds one. Pruning is done directly on the graph, without converting it to
#' a sparse matrix, which keeps the peak well below that of a round trip
#' through \code{as_adjacency_matrix()}.
#'
#' @param nn Integer matrix of dimensions (n_cells x neighbours) containing the
#'   indices of the nearest neighbours of each cell, as returned by
#'   \code{BiocNeighbors::findKNN()} or \code{.remap_knn()}.
#' @param prune_threshold Numeric between 0 and 1. Edges with Jaccard weight
#'   strictly below this value are removed from the SNN graph. Higher values
#'   produce sparser graphs and coarser clusters. Default in
#'   \code{calculate_stability()} is \code{1/15}, the default of Seurat's
#'   \code{prune.SNN}.
#'
#' @return An undirected weighted \code{igraph} object with SNN Jaccard weights
#'   (edge attribute \code{weight}) on the remaining edges. All cells are kept
#'   as vertices, so cells left without edges are isolated vertices.
#'
#' @keywords internal
.create_graph <- function(nn, prune_threshold) {
  graph <- bluster::neighborsToSNNGraph(nn, type = "jaccard")
  drop  <- which(igraph::edge_attr(graph, "weight") < prune_threshold)
  if (length(drop) > 0L) {
    graph <- igraph::delete_edges(graph, drop)
  }
  return(graph)
}

#' Filter and remap a global KNN index to local subsample indices
#'
#' Takes the global KNN index matrix and filters it to retain only neighbours
#' that belong to the subsample, remapping global cell indices to local
#' subsample indices (1..n_sub). This avoids rebuilding the KNN index at
#' each subsampling iteration.
#'
#' The neighbours of each cell are kept in the order of the global index
#' (nearest first), so the first \code{graph_neighbors} neighbours that belong
#' to the subsample are retained. The approach assumes that these are the
#' nearest subsampled neighbours of the cell, i.e. that the \code{graph_neighbors}
#' nearest subsampled neighbours all appear among its \code{global_neighbors}
#' global neighbours; since the Annoy index is approximate, this is the case up
#' to the approximation error of the index. By a Binomial argument, the number
#' of valid neighbours of a cell is Binomial(\code{global_neighbors},
#' \code{split_prop}); see \code{calculate_stability()} for how to choose
#' \code{global_neighbors}.
#'
#' Cells with fewer than \code{graph_neighbors} valid neighbours after
#' filtering fall back to self-assignment (the cell is its own neighbour for the
#' missing slots). The number of such cells is returned so that
#' \code{calculate_stability()} can report a summary warning to the user.
#'
#' @param nn_global Integer matrix of dimensions (n_obs x global_neighbors)
#'   containing the global KNN index for all cells, as returned by
#'   \code{BiocNeighbors::findKNN()}.
#' @param sub_id Integer vector. Global indices of the subsampled cells.
#' @param n_obs Integer. Total number of cells in the full dataset.
#' @param graph_neighbors Integer. Number of neighbours to retain after
#'   filtering.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{out_nn}{Integer matrix of dimensions (n_sub x graph_neighbors)
#'       containing the remapped KNN index for subsampled cells, with local
#'       indices into the subsample (1..n_sub).}
#'     \item{n_fallback}{Integer. Number of subsampled cells that had fewer
#'       than \code{graph_neighbors} valid neighbours after filtering and fell
#'       back to self-assignment.}
#'   }
#'
#' @keywords internal
.remap_knn <- function(nn_global, sub_id, n_obs, graph_neighbors) {
  n_sub   <- length(sub_id)
  mapping <- rep(NA_integer_, n_obs)
  mapping[sub_id] <- seq_len(n_sub)
  nn_mapped    <- matrix(mapping[nn_global[sub_id, , drop = FALSE]], nrow = n_sub)
  valid_mask   <- !is.na(nn_mapped)
  valid_counts <- rowSums(valid_mask)
  valid_vals   <- t(nn_mapped)[t(valid_mask)]
  rm(nn_mapped, valid_mask)
  col_indices <- sequence(valid_counts)
  keep        <- col_indices <= graph_neighbors
  final_vals  <- valid_vals[keep]
  final_cols  <- col_indices[keep]
  final_rows  <- rep(seq_len(n_sub), times = valid_counts)[keep]
  rm(valid_vals, col_indices, keep)
  out_nn <- matrix(seq_len(n_sub), nrow = n_sub, ncol = graph_neighbors)
  out_nn[cbind(final_rows, final_cols)] <- final_vals
  n_fallback <- sum(valid_counts < graph_neighbors)
  return(list(out_nn = out_nn, n_fallback = n_fallback))
}

#' One subsampling iteration of calculate_stability()
#'
#' Draws a subsample, clusters it with Leiden at every resolution of the grid,
#' projects the labels to the held-out cells and scores every cell against the
#' reference partitions. It is an internal function, and not a closure inside
#' \code{calculate_stability()}, so that a parallel backend sends to the workers
#' only the arguments listed below and not the whole frame of the caller (which
#' holds the reference graph).
#'
#' The random numbers are drawn in this order: the subsample (\code{sample()}),
#' then the Leiden runs. The stream of each iteration is set by the
#' BiocParallel backend (\code{RNGseed}).
#'
#' @param i Iteration index. Unused: it only identifies the iteration for
#'   \code{bplapply()}, which gives each iteration its own random stream.
#' @param emb Numeric matrix (n_obs x dims). Not named \code{X}: that would
#'   clash with the first argument of \code{bplapply()}.
#' @param nn_global Integer matrix (n_obs x global_neighbors), global KNN index.
#' @param ref_labels List with one reference partition (length n_obs) per
#'   resolution in \code{grid}.
#' @param grid Numeric vector of resolutions.
#' @param split_prop,graph_neighbors,prune_threshold As in
#'   \code{calculate_stability()}.
#'
#' @return A list with \code{scores}, a numeric matrix (n_obs x length(grid))
#'   of per-cell Jaccard scores, and \code{n_fallback}, the number of cells of
#'   the subsample with fewer than \code{graph_neighbors} valid neighbours.
#'
#' @keywords internal
.stability_rep <- function(i, emb, nn_global, ref_labels, grid,
                           split_prop, graph_neighbors, prune_threshold) {

  n_obs  <- nrow(emb)
  sub_id <- sample(seq_len(n_obs), floor(split_prop * n_obs))

  # Remap global KNN to the subsample (avoids rebuilding the index)
  remap      <- .remap_knn(nn_global, sub_id, n_obs, graph_neighbors)
  n_fallback <- remap$n_fallback
  sub_graph  <- .create_graph(remap$out_nn, prune_threshold)
  remap      <- NULL

  # Query held-out cells against the subsample
  nn_map <- BiocNeighbors::queryKNN(emb[ sub_id, , drop = FALSE],
                                    emb[-sub_id, , drop = FALSE],
                                    k       = graph_neighbors,
                                    BNPARAM = BiocNeighbors::AnnoyParam())

  res_matrix <- matrix(NA_real_, nrow = n_obs, ncol = length(grid))
  for (r in seq_along(grid)) {
    membership <- igraph::cluster_leiden(
      sub_graph,
      resolution         = grid[r],
      objective_function = "modularity")$membership
    star_labels     <- .map_obs(n_obs, sub_id, membership, graph_neighbors,
                                nn_map)
    res_matrix[, r] <- .obs_score(star_labels, ref_labels[[r]])
  }

  return(list(scores = res_matrix, n_fallback = n_fallback))
}

#' Depth-first search pruning of the Maple tree
#'
#' Traverses the partition tree post-order and returns the frontier of valid
#' nodes of the subtree rooted at \code{node}.
#'
#' The frontiers of the children are computed first. The split of a node is
#' accepted if at least two children yield a valid frontier, or if all of them
#' do (which covers nodes with a single child); the node is then replaced by
#' the union of the frontiers of its children. The cells of the children
#' without a valid frontier are left out of it: they are unresolved unless
#' another frontier node contains them. If the split is rejected, the node
#' itself is returned when it is valid and \code{NULL} otherwise; in
#' particular, a single valid child under a rejected split is discarded together
#' with its subtree. Called on the virtual root, a rejected split means that the
#' data are treated as a single cluster that cannot be divided into stable
#' groups.
#'
#' Maple therefore finds the locally appropriate resolution for each cell
#' population rather than imposing a globally uniform granularity: the same
#' split can give finer clusters for cells that resolve into valid subtypes and
#' leave other cells unresolved.
#'
#' Memoisation via a shared environment ensures each node is visited at most
#' once, which is important since a node can have several parents in the tree
#' (when \code{in_prop_threshold < 0.5}).
#'
#' @param node Character. Name of the current node being evaluated.
#' @param adj Named list. Adjacency list of the tree, mapping each node name
#'   to a character vector of its children, as produced by
#'   \code{split(edges_df$to, edges_df$from)}.
#' @param isValid Named logical vector. Whether each node meets the stability
#'   and minimum size requirements, as defined in \code{stability_pruning()}.
#' @param memo An \code{environment} used as a hash table for memoisation.
#'   Shared across all calls to avoid redundant computation.
#'
#' @return A character vector of node names forming the valid frontier of the
#'   subtree rooted at \code{node}, or \code{NULL} if no valid node exists
#'   in the subtree.
#'
#' @keywords internal
.dfs_prune <- function(node, adj, isValid, memo) {

  # Check memoisation cache first
  node_str <- as.character(node)
  if (exists(node_str, envir = memo)) {
    return(memo[[node_str]])
  }

  children <- adj[[node]]

  # Condition 1 — Leaf node: return itself if valid, NULL otherwise
  if (is.null(children) || length(children) == 0) {
    res <- if (isTRUE(isValid[node])) node else NULL
    memo[[node_str]] <- res
    return(res)
  }

  # Recurse post-order: evaluate all children before the parent
  frontier         <- character(0)
  n_children_total <- length(children)
  n_children_valid <- 0

  for (child in children) {
    child_frontier <- .dfs_prune(child, adj, isValid, memo)
    if (!is.null(child_frontier)) {
      frontier         <- c(frontier, child_frontier)
      n_children_valid <- n_children_valid + 1
    }
  }

  # Condition 2 — Accept split: at least 2 valid child subtrees (genuine new
  # substructure), or all children valid (handles single-child nodes correctly)
  if (length(frontier) > 0) {
    is_valid_split   <- n_children_valid >= 2
    is_perfect_split <- n_children_valid == n_children_total
    if (is_valid_split || is_perfect_split) {
      memo[[node_str]] <- frontier
      return(frontier)
    }
  }

  # Condition 3 — Parsimony fallback: split failed downstream, return this
  # node if valid (cells remain at the coarser level), NULL otherwise
  res <- if (isTRUE(isValid[node])) node else NULL
  memo[[node_str]] <- res
  return(res)
}

#' Format resolutions as short, unique labels
#'
#' Formats resolution values with \code{digits} significant digits (no
#' scientific notation, no trailing zeros), adding digits until distinct
#' resolutions get distinct labels. Used only for display (column names,
#' cluster labels, colData names); the pipeline never parses these labels.
#' With the default 3 digits, a grid on a 0.01 lattice below 10 is printed as
#' before (e.g. \code{"0.1"}, \code{"1.25"}).
#'
#' @param x Numeric vector of resolutions.
#' @param digits Integer. Starting number of significant digits. Default 3.
#'
#' @return Character vector of the same length as \code{x}.
#'
#' @keywords internal
.fmt_res <- function(x, digits = 3L) {
  if (!length(x)) return(character(0))
  ux <- unique(x)
  repeat {
    lab <- formatC(ux, format = "fg", digits = digits)
    lab <- trimws(lab)
    if (!anyDuplicated(lab) || digits >= 15L) break
    digits <- digits + 1L
  }
  lab[match(x, ux)]
}

#' Assign human-readable names to Maple final cluster nodes
#'
#' Generates unique cluster identifiers for the final nodes returned by the
#' DFS pruning. Each cluster is named as \code{number_Rresolution}, where
#' the number reflects the depth order (coarser clusters get lower numbers,
#' finer clusters get higher numbers) and the resolution is the Leiden
#' resolution at which the cluster was found, formatted by \code{.fmt_res()}
#' over the whole grid (so labels are unique across levels). Within the same
#' resolution, clusters are ordered by Leiden cluster index. The virtual root
#' cluster at resolution 0 is named \code{"unresolved"}.
#'
#' @param final_nodes Character vector. Names of the final nodes returned by
#'   the DFS pruning, in the format \code{"level_clusterid"}.
#' @param nodes_df Data frame. Node attributes from the Maple tree, containing
#'   at least \code{name}, \code{resolution} and \code{cluster} columns.
#'
#' @return A named character vector mapping each final node name to its
#'   human-readable cluster label, in label order (increasing resolution, then
#'   Leiden cluster index) with the virtual root (\dQuote{unresolved}) last, so
#'   that callers can use its order as the order of the factor levels.
#'
#' @keywords internal
.assign_maple_names <- function(final_nodes, nodes_df) {

  # Match final nodes to their resolution and Leiden cluster index
  idx      <- match(final_nodes, nodes_df$name)
  res_vals <- nodes_df$resolution[idx]
  clusters <- as.integer(nodes_df$cluster[idx])

  # Virtual root (resolution 0) is always named "unresolved"
  is_root   <- res_vals == 0
  name_dict <- setNames(rep(NA_character_, length(final_nodes)), final_nodes)
  name_dict[is_root] <- "unresolved"

  # For remaining nodes order by resolution ascending, then by Leiden index
  regular_nodes <- final_nodes[!is_root]
  if (length(regular_nodes) == 0) return(name_dict)

  regular_res   <- res_vals[!is_root]
  regular_cl    <- clusters[!is_root]
  ord           <- order(regular_res, regular_cl)
  regular_nodes <- regular_nodes[ord]
  regular_res   <- regular_res[ord]

  # Resolution labels formatted over the whole grid, so they are unique
  all_res  <- sort(unique(nodes_df$resolution[nodes_df$resolution > 0]))
  res_lab  <- .fmt_res(all_res)[match(regular_res, all_res)]

  name_dict[regular_nodes] <- paste0(seq_along(regular_nodes), "_R", res_lab)

  # Return in label order (1_R.., 2_R.., ..., root last): callers use the order
  # of this vector to define the factor levels.
  return(name_dict[c(regular_nodes, final_nodes[is_root])])
}


##### Input validation

# TRUE for a single finite number (rejects NA, Inf, vectors, non-numeric)
.is_scalar_num <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)

# TRUE for a single finite whole number >= 1
.is_count <- function(x) .is_scalar_num(x) && x >= 1 && x == round(x)

# TRUE for a single TRUE / FALSE (rejects NA and vectors)
.is_flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)

#' Validate the arguments of the automatic grid search
#'
#' Single source of truth for the checks on \code{K_max}, \code{K_min} and the
#' tuning arguments of \code{make_grid()}. Called by \code{make_grid()} with its
#' own arguments, and by \code{.check_stability_inputs()} with the values from
#' \code{grid_control} merged onto the defaults of \code{make_grid()}, so that
#' bad values fail before the KNN index and the graph are built.
#'
#' All arguments are required (no defaults), so that a new argument added to
#' \code{make_grid()} fails loudly here until it is given a check.
#'
#' @param K_max,K_min,n_levels,min_gap,res_tol,r0,bound_tol,warm_start,seed,r_floor,r_ceiling,verbose
#'   As in \code{make_grid()}.
#'
#' @return \code{TRUE}, invisibly; an error is raised on invalid input.
#' @keywords internal
.check_grid_args <- function(K_max, K_min, n_levels, min_gap, res_tol, r0,
                             bound_tol, warm_start, seed, r_floor, r_ceiling,
                             verbose) {

  if (!.is_count(K_max)) stop("'K_max' must be a single positive integer.")
  if (!.is_count(K_min) || K_min < 2) {
    stop("'K_min' must be a single integer of at least 2 ",
         "(K = 1 is the virtual root of Maple).")
  }
  if (K_max <= K_min) {
    stop("'K_max' (", K_max, ") must be larger than 'K_min' (", K_min, ").")
  }
  if (!is.null(n_levels) && (!.is_count(n_levels) || n_levels < 2)) {
    stop("'n_levels' must be NULL or an integer of at least 2.")
  }
  if (!.is_scalar_num(min_gap)   || min_gap < 0)   stop("'min_gap' must be 0 or larger.")
  if (!.is_scalar_num(res_tol)   || res_tol < 0)   stop("'res_tol' must be 0 or larger.")
  if (!.is_scalar_num(bound_tol) || bound_tol < 0) stop("'bound_tol' must be 0 or larger.")
  if (!.is_scalar_num(r0)        || r0 <= 0)       stop("'r0' must be a positive number.")
  if (!.is_scalar_num(r_floor) || !.is_scalar_num(r_ceiling) ||
      r_floor <= 0 || r_floor >= r_ceiling) {
    stop("'r_floor' and 'r_ceiling' must satisfy 0 < r_floor < r_ceiling.")
  }
  if (!.is_flag(warm_start)) stop("'warm_start' must be TRUE or FALSE.")
  if (!is.null(seed) && !.is_scalar_num(seed)) {
    stop("'seed' must be NULL or a single number.")
  }
  if (!.is_flag(verbose)) stop("'verbose' must be TRUE or FALSE.")

  invisible(TRUE)
}

#' Validate and normalise the inputs of calculate_stability()
#'
#' Runs every check before any expensive computation (KNN index, graph,
#' Leiden), so that invalid input fails immediately. Also normalises the
#' resolution grid and the reference partitions.
#'
#' Exactly one of \code{grid} and \code{K_max} must be given. With
#' \code{K_max} the grid is searched later by \code{make_grid()}, and
#' \code{K_min} and \code{grid_control} are validated here; with \code{grid},
#' \code{K_min} and \code{grid_control} are ignored (with a warning).
#'
#' @param X,grid,nrep,split_prop,graph_neighbors,global_neighbors,prune_threshold,BPPARAM,reference
#'   As in \code{calculate_stability()}.
#' @param K_max,K_min,grid_control Automatic-grid arguments, only used when
#'   \code{grid} is \code{NULL}.
#'
#' @return A list with \code{grid} sorted in increasing order (\code{NULL} when
#'   the grid is to be searched from \code{K_max}) and \code{reference}, a list
#'   of integer vectors of length \code{nrow(X)} reordered consistently with
#'   \code{grid} (\code{NULL} when not supplied).
#' @keywords internal
.check_stability_inputs <- function(X, grid, nrep, split_prop, graph_neighbors,
                                    global_neighbors,
                                    prune_threshold, BPPARAM, reference,
                                    K_max = NULL, K_min = 2,
                                    grid_control = list()) {

  # ---- X --------------------------------------------------------------------
  if (!is.matrix(X) || !is.numeric(X)) {
    stop("'X' must be a numeric matrix (cells x dimensions).")
  }
  if (ncol(X) < 1L) stop("'X' must have at least one column.")
  if (!all(is.finite(X))) stop("'X' contains NA or non-finite values.")
  n_obs <- nrow(X)

  # ---- grid or K_max (exactly one) ------------------------------------------
  if (is.null(grid)) {

    if (is.null(K_max)) {
      stop("Provide either 'grid' (resolutions) or 'K_max' (automatic grid).")
    }
    if (!is.null(reference)) {
      stop("'reference' requires 'grid': give the resolutions at which the ",
           "reference partitions were obtained.")
    }
    if (!is.list(grid_control)) stop("'grid_control' must be a list.")
    if (length(grid_control)) {
      nms <- names(grid_control)
      if (is.null(nms) || any(nms == "") || anyDuplicated(nms)) {
        stop("'grid_control' must be a list with unique, non-empty names.")
      }
      bad <- setdiff(nms, .grid_control_args())
      if (length(bad)) {
        stop("Unknown 'grid_control' argument(s): ", paste(bad, collapse = ", "),
             ". Allowed: ", paste(.grid_control_args(), collapse = ", "), ".")
      }
    }

    # Validate K_max, K_min and the grid_control values now, with the defaults
    # of make_grid() filled in, before the KNN index and the graph are built.
    args <- as.list(formals(make_grid))
    args$g <- NULL
    args[names(grid_control)] <- grid_control
    args["K_max"] <- list(K_max)       # list(): keeps a NULL instead of dropping
    args["K_min"] <- list(K_min)
    do.call(.check_grid_args, args)

    if (K_max >= n_obs) {
      stop("'K_max' (", K_max, ") must be smaller than the number of cells (",
           n_obs, ").")
    }

  } else {

    if (!is.null(K_max)) stop("Give either 'grid' or 'K_max', not both.")
    if (length(grid_control)) {
      warning("'grid_control' is ignored when 'grid' is given.")
    }
    if (isTRUE(K_min != 2)) {
      warning("'K_min' is ignored when 'grid' is given.")
    }
    if (!is.numeric(grid) || length(grid) < 1L || !all(is.finite(grid))) {
      stop("'grid' must be a numeric vector of finite resolution values.")
    }
    if (any(grid <= 0)) {
      stop("'grid' values must be strictly positive (0 is reserved for the ",
           "virtual root).")
    }
    if (anyDuplicated(grid)) stop("'grid' contains duplicated values.")
  }

  # ---- scalar parameters ----------------------------------------------------
  if (!.is_count(nrep))  stop("'nrep' must be a positive integer.")
  if (!.is_count(graph_neighbors)) {
    stop("'graph_neighbors' must be a positive integer.")
  }
  if (!.is_count(global_neighbors)) {
    stop("'global_neighbors' must be a positive integer.")
  }
  if (!.is_scalar_num(split_prop) || split_prop <= 0 || split_prop >= 1) {
    stop("'split_prop' must be a single value in (0, 1).")
  }
  if (!.is_scalar_num(prune_threshold) || prune_threshold < 0 ||
      prune_threshold > 1) {
    stop("'prune_threshold' must be a single value between 0 and 1.")
  }
  if (global_neighbors < graph_neighbors) {
    stop("'global_neighbors' (", global_neighbors, ") must be >= ",
         "'graph_neighbors' (", graph_neighbors, ").")
  }
  if (global_neighbors >= n_obs) {
    stop("'global_neighbors' (", global_neighbors, ") must be smaller than the ",
         "number of cells (", n_obs, ").")
  }
  n_sub <- floor(split_prop * n_obs)
  if (n_sub <= graph_neighbors || n_obs - n_sub < 1) {
    stop("'split_prop' leaves too few subsampled or held-out cells for ",
         "graph_neighbors = ", graph_neighbors, ".")
  }
  if (!methods::is(BPPARAM, "BiocParallelParam")) {
    stop("'BPPARAM' must be a BiocParallelParam object.")
  }

  # Each of the global_neighbors neighbours of a subsampled cell is in the
  # subsample with probability ~split_prop, so its number of valid neighbours is
  # Binomial(global_neighbors, split_prop). Warn, before any computation, if the
  # probability of falling short of graph_neighbors exceeds the tolerance.
  p_short <- stats::pbinom(graph_neighbors - 1, size = global_neighbors,
                           prob = split_prop)
  if (p_short > .max_short_fraction) {
    # smallest global_neighbors that meets the tolerance (searched upwards)
    cand <- seq.int(global_neighbors + 1L,
                    min(n_obs - 1L, global_neighbors + 5000L))
    hit  <- cand[stats::pbinom(graph_neighbors - 1, size = cand,
                               prob = split_prop) <= .max_short_fraction][1]
    warning(sprintf(paste0(
      "With global_neighbors = %d, graph_neighbors = %d and split_prop = %g, ",
      "a fraction %.2g of the cells is expected to have fewer than ",
      "graph_neighbors valid neighbours in each subsample (tolerance %g). ",
      "%s See the Details of calculate_stability()."),
      as.integer(global_neighbors), as.integer(graph_neighbors), split_prop,
      p_short, .max_short_fraction,
      if (is.na(hit)) "Increase 'global_neighbors'."
      else sprintf("Consider global_neighbors >= %d.", as.integer(hit))),
      call. = FALSE)
  }

  # ---- automatic grid: nothing more to normalise ------------------------------
  if (is.null(grid)) {
    return(list(grid = NULL, reference = NULL))
  }

  # ---- reference --------------------------------------------------------------
  if (!is.null(reference)) {
    if (is.data.frame(reference)) {
      reference <- unname(as.list(reference))
    } else if (is.matrix(reference)) {
      reference <- lapply(seq_len(ncol(reference)), function(j) reference[, j])
    }
    if (!is.list(reference)) {
      stop("'reference' must be NULL, a list, a matrix or a data frame ",
           "with one partition per resolution in 'grid'.")
    }
    if (length(reference) != length(grid)) {
      stop("'reference' must contain one partition per resolution in 'grid' ",
           "(got ", length(reference), ", expected ", length(grid), ").")
    }
    reference <- lapply(seq_along(reference), function(j) {
      lab <- reference[[j]]
      if (!is.atomic(lab) || !is.null(dim(lab))) {
        stop("Reference partition ", j, " must be a vector of labels.")
      }
      if (length(lab) != n_obs) {
        stop("Reference partition ", j, " has length ", length(lab),
             ", expected ", n_obs, " (number of cells).")
      }
      if (anyNA(lab) || (is.numeric(lab) && !all(is.finite(lab)))) {
        stop("Reference partition ", j, " contains NA or non-finite labels.")
      }
      # keep the original integer ids when possible; recode anything else
      if (is.numeric(lab) && all(lab == round(lab)) &&
          max(abs(lab)) <= .Machine$integer.max) {
        as.integer(lab)
      } else {
        as.integer(factor(lab))
      }
    })
  }

  # ---- sort grid; the reference is paired with it by position -----------------
  if (is.unsorted(grid)) {
    message("'grid' is not in increasing order: sorting it",
            if (!is.null(reference)) " (and 'reference' accordingly)" else "",
            ".")
    ord  <- order(grid)
    grid <- grid[ord]
    if (!is.null(reference)) reference <- reference[ord]
  }

  list(grid = grid, reference = reference)
}

#' Error out on unsupported input classes
#' @keywords internal
.unsupported_input <- function(fun, x) {
  supported <- if (fun == "Maple") {
    "SingleCellExperiment, matrix, data.frame"
  } else {
    "SingleCellExperiment, MapleResult"
  }
  stop(fun, "() does not support objects of class '",
       paste(class(x), collapse = "/"), "'. Supported: ", supported, ".",
       call. = FALSE)
}
