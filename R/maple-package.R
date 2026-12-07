# =============================================================================
# MAPLE — Multi-resolution Automated Partitioning via Leiden Ensemble
# =============================================================================
#
# ALGORITHM OVERVIEW
# ------------------
# Maple builds a quasi-hierarchical clustering of single cells by running Leiden
# clustering across a resolution grid, measuring the stability of each
# partition via subsampling, and pruning the resulting tree to find the
# optimal multi-resolution partition.
#
# The algorithm proceeds in three steps, mirroring the three user-facing
# wrapper functions:
#
# STEP 1 — Maple()  [wrappers.R]
#   Computes a stability score matrix (cells x resolutions) by:
#   (a) Building a global KNN index on the reduced dimensions using
#       global_neighbors neighbours, deliberately larger than
#       graph_neighbors so that each subsampled cell retains enough valid
#       neighbours after filtering (see Performance Design below).
#   (b) Obtaining the grid and the reference partitions, either
#       - from the user (`grid`, optionally `reference`): Leiden is run on
#         the full graph at each resolution in `grid` if no reference is
#         given; or
#       - automatically (`K_max`, `K_min`): make_grid() searches the
#         resolutions on the full graph (the same graph as above) so that
#         the number of clusters K spans [K_min, K_max], and the partitions
#         found by the search are reused as references.
#   (c) Repeating `nrep` times:
#       - Subsampling `split_prop` of cells.
#       - Filtering the global KNN index to the subsample via .remap_knn()
#         to obtain the subsampled graph without rebuilding the index.
#       - Running Leiden on the subsampled graph at each resolution.
#       - Projecting labels back to held-out cells via k-NN majority vote,
#         using a fresh queryKNN() call against the subsample (see
#         Performance Design for why this is not replaced by filtering).
#       - Computing per-cell Jaccard-based stability scores against the
#         reference partition at each resolution via .obs_score().
#   (d) Averaging scores across repetitions.
#   Calls: calculate_stability()  [core.R]
#     Calls: .create_graph()      [internals.R]
#             make_grid()         [grid.R]  (only with K_max)
#             .remap_knn()        [internals.R]
#             .map_obs()          [internals.R]
#             .obs_score()        [internals.R]
#
# STEP 2 — grow_Maple()  [wrappers.R]
#   Builds a directed tree where nodes are (resolution, cluster) pairs and
#   edges connect parent clusters to child clusters across adjacent
#   resolutions, filtered by a minimum cell overlap proportion
#   (in_prop_threshold). Each node is coloured by its stability score,
#   computed as the qlevel-th quantile of its cells' stability scores.
#   Nodes are named "<level>_<cluster>", where level is the position of the
#   resolution in the grid (0 = virtual root), so resolutions may have any
#   number of decimals; the exact resolution is a node attribute.
#   Calls: create_tree()          [core.R]
#
# STEP 3 — cut_Maple()  [wrappers.R]
#   Prunes the tree via a depth-first search to find the optimal frontier:
#   the set of nodes where stability >= stability_threshold and
#   size >= min_size, maximising resolution depth. A shared memoisation
#   environment ensures each node is visited at most once across all
#   root nodes. Returns cell labels and a per-cell path stability score
#   (minimum stability along the path from root to the assigned node),
#   which reflects the weakest link in each cell's assignment chain.
#   Calls: stability_pruning()    [core.R]
#     Calls: .dfs_prune()         [internals.R]
#             .assign_maple_names() [internals.R]
#
# PERFORMANCE DESIGN
# ------------------
# The dominant computational cost is KNN index construction. Maple builds
# this index ONCE on the full dataset using global_neighbors neighbours
# (default 50), which is deliberately larger than graph_neighbors (default 25).
# After subsampling a proportion `split_prop` of cells, the global neighbours
# of each subsampled cell are filtered to subsample members via .remap_knn(),
# a cheap O(n) operation requiring no distance computations, and the first
# graph_neighbors survivors are kept.
#
# Choosing global_neighbors (Binomial argument): each of the global_neighbors
# neighbours of a cell is retained in the subsample with probability
# split_prop, so the number of valid neighbours is
# Bin(global_neighbors, split_prop) with expectation
# global_neighbors * split_prop. Setting
# global_neighbors = graph_neighbors / split_prop only makes the EXPECTED
# number of valid neighbours equal to graph_neighbors, so a large fraction of
# the cells (about 40% for 25 and 0.8) would still fall short. The probability
# that a cell falls short is
#   P(Bin(global_neighbors, split_prop) < graph_neighbors)
# (0.43 for global_neighbors = 31, 5e-5 for 45, 5e-7 for the default 50 with
# graph_neighbors = 25 and split_prop = 0.8). calculate_stability() warns,
# before any computation, if this probability exceeds 1e-4 (internal constant
# .max_short_fraction), and again at the end if the observed fraction of
# cell-iterations that fell short exceeds it. Cells that fall short repeat
# their own index in the missing slots.
#
# This avoids rebuilding the KNN index at each of the `nrep` subsampling
# iterations for the subsampled cells, multiplying the index cost by nrep.
#
# The automatic grid search (make_grid) costs a few tens of Leiden runs on
# the full graph, i.e. roughly the cost of one or two subsampling
# iterations, and its partitions replace the reference Leiden runs.
#
# Memory: every worker builds the SNN graph of its subsample, whose unpruned
# version is the memory peak of the package (.create_graph prunes it in place,
# without a round trip through a sparse matrix). The peak memory of a parallel
# run is therefore roughly the number of workers times the per-worker peak.
# The reference graph is released before the subsampling starts, and the
# workers (.stability_rep) receive only the embedding, the global index and the
# reference partitions, not the whole calling frame.
#
# NOTE on held-out cells: an analogous filtering approach was considered
# to also replace the queryKNN() call used to project labels onto held-out
# cells. This is theoretically valid under the same assumption, but was
# deliberately not implemented: when global_neighbors is insufficient,
# filtering produces silent label corruption in the majority vote with no
# recoverable fallback, whereas queryKNN() searches the subsample directly and
# does not depend on global_neighbors (the Annoy search is approximate in both
# cases). The queryKNN() call is therefore retained for correctness and safety.
#
# NOTE ON REFERENCE CONSISTENCY
# ------------------------------
# When a pre-computed reference is provided, the stability scores measure
# how consistently cells are assigned relative to that reference across
# subsampled Leiden runs. For stability scores to be meaningful, the
# reference should ideally have been obtained using a graph built with
# the same parameters (graph_neighbors, prune_threshold) as passed to Maple(). The
# automatic grid (K_max) satisfies this by construction. Calling
# make_grid() standalone and passing its output as `reference` does not:
# the Annoy KNN index is approximate and rebuilt inside Maple().
#
# FILE STRUCTURE
# --------------
#   internals.R  — internal helper functions (not exported):
#                  .map_obs, .obs_score, .create_graph,
#                  .remap_knn, .stability_rep, .dfs_prune, .fmt_res,
#                  .assign_maple_names, .max_short_fraction, input validation
#   grid.R       — automatic resolution grid:
#                  make_grid (exported); .make_probe, .find_bound,
#                  .with_seed, .grid_control_args (internal)
#   core.R       — core algorithm functions (exported):
#                  calculate_stability, create_tree, stability_pruning
#   wrappers.R   — user-facing SCE wrappers (exported):
#                  Maple, grow_Maple, cut_Maple
#   plots.R      — visualisation functions (exported):
#                  plotTree, plotPruning, plotDiagnostics, plotGrid
#
# DEPENDENCIES
# ------------
#   BiocNeighbors  — KNN index construction and query
#                    (calculate_stability, .create_graph)
#   BiocParallel   — parallel subsampling loops (calculate_stability)
#   bluster        — SNN graph construction (.create_graph)
#   igraph         — graph operations (create_tree, stability_pruning,
#                    .dfs_prune, make_grid)
#   collapse       — fast mode computation (.map_obs)
#   matrixStats    — row minima (stability_pruning)
#   ggraph         — tree visualisation (plotTree, plotPruning)
#   ggplot2        — diagnostic plots (plotDiagnostics, plotGrid)
#   SingleCellExperiment — SCE class and accessors (wrappers.R)
#
# =============================================================================

#' Maple: Multi-resolution Automated Partitioning via Leiden Ensemble
#'
#' @description
#' Maple identifies a multi-resolution clustering of single-cell data by
#' building a stability-weighted partition tree across a Leiden resolution
#' grid and pruning it to find the optimal simultaneous partition at
#' multiple scales.
#'
#' @author Gabriele Dolfi
#'
#' @importFrom methods is
#' @importFrom stats aggregate median quantile setNames
#'
#' @keywords internal
"_PACKAGE"

# Suppress R CMD check notes for ggplot2 aes() variables
utils::globalVariables(c(
  "Metric", "Value", "resolution", "stability",
  "in_prop", "size", "cluster",
  "is_path", "node_status",
  "K", "phase", "id"
))
