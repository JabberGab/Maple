##### Plot functions
#
# Four plots, one per stage of the pipeline:
#   plotGrid()         after Maple(K_max = ...)  : the resolution search
#   plotDiagnostics()  after Maple()             : help to choose thresholds
#   plotTree()         after grow_Maple()        : the partition tree
#   plotPruning()      after cut_Maple()         : the selected clusters
#
# All of them take a SingleCellExperiment or a MapleResult and return a ggplot
# (a patchwork for the diagnostics). They have no styling arguments on purpose:
# customise the returned object with the usual ggplot2 layers, and save it with
# ggplot2::ggsave().

# =============================================================================
# Helpers to extract Maple objects from SCE or MapleResult
# =============================================================================

.get_maple_result <- function(x) {
  if (is(x, "SingleCellExperiment")) {
    result <- S4Vectors::metadata(x)$Maple
    if (is.null(result)) {
      stop("No Maple results found in metadata(sce)$Maple: run Maple() first.")
    }
    return(result)
  }
  if (inherits(x, "MapleResult")) return(x)
  stop("'x' must be a SingleCellExperiment or a MapleResult object.")
}

.get_tree <- function(x) {
  tree <- .get_maple_result(x)$tree
  if (is.null(tree)) stop("No tree found: run grow_Maple() first.")
  tree
}

.get_pruned_tree <- function(x) {
  tree <- .get_maple_result(x)$pruned_tree
  if (is.null(tree)) stop("No pruned tree found: run cut_Maple() first.")
  tree
}

.get_grid_info <- function(x) {
  if (is(x, "SingleCellExperiment") || inherits(x, "MapleResult")) {
    info <- .get_maple_result(x)$grid_info
    if (is.null(info)) {
      stop("No grid search stored: Maple() was run with a user-supplied ",
           "'grid'. Use 'K_max' to search the grid automatically.")
    }
    return(info)
  }
  if (is.list(x) && !is.null(x$probes)) return(x)
  stop("'x' must be the output of make_grid(), a MapleResult or a ",
       "SingleCellExperiment.")
}

# =============================================================================
# plotTree()
# =============================================================================

#' Plot the Maple partition tree
#'
#' Visualises the partition tree built by \code{grow_Maple()}. Each node is a
#' cluster at one resolution (top = coarse, bottom = fine): its size is the
#' number of cells and its colour the node stability. Edges join each cluster
#' to the clusters of the next resolution that overlap it, with transparency
#' given by the in-proportion. The virtual root (resolution 0) is grey: it is an
#' anchor and has no stability.
#'
#' The colours and scales can be changed by adding ggplot2 layers to the
#' returned object.
#'
#' @param x A \code{SingleCellExperiment} or \code{MapleResult} object on
#'   which \code{Maple()} and \code{grow_Maple()} have been run.
#'
#' @return A \code{ggplot} object.
#'
#' @seealso \code{\link{grow_Maple}}, \code{\link{plotPruning}},
#'   \code{\link{plotDiagnostics}}
#'
#' @export
plotTree <- function(x) {

  tree <- .get_tree(x)
  igraph::V(tree)["0_1"]$stability <- NA

  ggraph::ggraph(tree, layout = "sugiyama") +
    ggraph::geom_edge_link(ggplot2::aes(alpha = in_prop),
                           colour = "grey50") +
    ggraph::geom_node_point(ggplot2::aes(size = size, color = stability)) +
    ggraph::geom_node_text(ggplot2::aes(label = cluster, size = size * 0.6),
                           vjust    = 0.4,
                           color    = "black",
                           fontface = "bold") +
    ggplot2::scale_color_gradientn(
      colours  = c("#7A111E", "#D7263D", "#E76F51",
                   "#E9C46A", "#A3B14A", "#4C9A2A"),
      limits   = c(0, 1),
      na.value = "grey80") +
    ggplot2::labs(color = "Stability", size = "Cells",
                  edge_alpha = "In proportion") +
    ggraph::theme_graph()
}

# =============================================================================
# plotPruning()
# =============================================================================

#' Plot the Maple pruning selection
#'
#' Visualises the result of \code{cut_Maple()} on the partition tree: the nodes
#' selected as final clusters, the path that leads from the root to them, and
#' the rest of the tree.
#'
#' @param x A \code{SingleCellExperiment} or \code{MapleResult} object on
#'   which \code{Maple()}, \code{grow_Maple()} and \code{cut_Maple()} have
#'   been run.
#'
#' @return A \code{ggplot} object.
#'
#' @seealso \code{\link{cut_Maple}}, \code{\link{plotTree}}
#'
#' @export
plotPruning <- function(x) {

  tree <- .get_pruned_tree(x)

  status_cols <- c(Optimal = "#7A111E", Path = "#D7263D", Tree = "grey80")

  ggraph::ggraph(tree, layout = "sugiyama") +
    ggraph::geom_edge_link(ggplot2::aes(edge_colour = is_path),
                           show.legend = FALSE) +
    ggraph::geom_node_point(ggplot2::aes(size = size, color = node_status),
                            shape = 16) +
    ggraph::scale_edge_colour_manual(
      values = c("TRUE" = status_cols[["Path"]],
                 "FALSE" = status_cols[["Tree"]])) +
    ggplot2::scale_color_manual(
      values = status_cols,
      breaks = c("Optimal", "Path", "Tree"),
      labels = c("Final cluster", "Path to final clusters", "Not selected")) +
    ggplot2::guides(size  = "none",
                    color = ggplot2::guide_legend(
                      override.aes = list(size = 4))) +
    ggplot2::labs(color = NULL) +
    ggraph::theme_graph()
}

# =============================================================================
# plotDiagnostics()
# =============================================================================

#' Plot Maple diagnostic distributions
#'
#' Visualises key Maple metrics to inform the choice of thresholds before
#' \code{grow_Maple()} and \code{cut_Maple()}. Returns a two-panel figure:
#'
#' \itemize{
#'   \item Left: violin plots with overlaid boxplots of the in-proportion of the
#'     edges (to choose \code{in_prop_threshold}) and of the per-cell
#'     stability scores (to choose \code{stability_threshold}).
#'   \item Right: median node stability across the clusters of each resolution,
#'     with a dashed horizontal line at the adaptive threshold (the median of
#'     the per-cell scores). It shows at which resolutions the typical cluster
#'     is stable. The median is not affected by a few small unstable clusters,
#'     so it is not a guarantee that every cluster passes the threshold. The
#'     resolution axis is logarithmic when the grid spans at least a factor
#'     of 10.
#' }
#'
#' The virtual root and its edges (resolution 0) are excluded. The tree behind
#' the plot is built on the fly without in-proportion filtering, so the plot
#' can be drawn right after \code{Maple()}.
#'
#' @param x A \code{SingleCellExperiment} or \code{MapleResult} object on
#'   which \code{Maple()} has been run.
#' @param qlevel Number between 0 and 1. Quantile of the per-cell scores used
#'   as the stability of a node. Use the value you plan to pass to
#'   \code{grow_Maple()} (default 0.2, as there).
#'
#' @return A \code{patchwork} figure.
#'
#' @seealso \code{\link{Maple}}, \code{\link{grow_Maple}},
#'   \code{\link{cut_Maple}}
#'
#' @export
plotDiagnostics <- function(x, qlevel = 0.2) {

  res <- .get_maple_result(x)

  raw_tree <- create_tree(
    reference         = res$reference,
    scores            = res$scores,
    grid              = res$grid,
    in_prop_threshold = 0,
    qlevel            = qlevel
  )

  edges_df <- igraph::as_data_frame(raw_tree, what = "edges")
  nodes_df <- igraph::as_data_frame(raw_tree, what = "vertices")

  # Exclude the virtual root (resolution 0) and its edges
  edges_df <- edges_df[edges_df$from != "0_1", ]
  nodes_df <- nodes_df[nodes_df$resolution != 0, ]

  obs_scores         <- as.numeric(res$scores[, -1])   # drop the root column
  adaptive_threshold <- median(obs_scores, na.rm = TRUE)

  base_theme <- ggplot2::theme_minimal() +
    ggplot2::theme(axis.title = ggplot2::element_text(size = 11, face = "bold"),
                   plot.title = ggplot2::element_text(face = "bold",
                                                      hjust = 0.5))

  # --- Left: in-proportion and per-cell stability ---
  plot_df <- data.frame(
    Metric = factor(rep(c("In Proportion", "Obs Stability"),
                        c(nrow(edges_df), length(obs_scores))),
                    levels = c("In Proportion", "Obs Stability")),
    Value  = c(edges_df$in_prop, obs_scores)
  )
  plot_df <- plot_df[!is.na(plot_df$Value), ]

  p1 <- ggplot2::ggplot(plot_df, ggplot2::aes(x = Metric, y = Value,
                                              fill = Metric)) +
    ggplot2::geom_violin(trim = TRUE, alpha = 0.7, scale = "width",
                         color = NA) +
    ggplot2::geom_boxplot(width = 0.1, fill = "white", color = "black",
                          outlier.shape = NA, alpha = 0.8) +
    ggplot2::scale_fill_manual(values = c("#E76F51", "#457B9D")) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(y = "Score / Proportion", title = "Distributions") +
    base_theme +
    ggplot2::theme(legend.position = "none",
                   axis.title.x    = ggplot2::element_blank(),
                   axis.text.x     = ggplot2::element_text(size = 11,
                                                           face = "bold"))

  # --- Right: median node stability per resolution ---
  med_df <- aggregate(stability ~ resolution, data = nodes_df, FUN = median)
  med_df <- med_df[order(med_df$resolution), ]
  log_x  <- max(med_df$resolution) / min(med_df$resolution) >= 10

  p2 <- ggplot2::ggplot(med_df, ggplot2::aes(x = resolution, y = stability)) +
    ggplot2::geom_hline(yintercept = adaptive_threshold, linetype = "dashed",
                        color = "#D7263D", linewidth = 0.7) +
    ggplot2::geom_line(color = "#1D3557", linewidth = 0.8) +
    ggplot2::geom_point(color = "#1D3557", size = 2) +
    ggplot2::scale_y_continuous(
      limits   = c(0, 1),
      breaks   = seq(0, 1, 0.2),
      sec.axis = ggplot2::dup_axis(
        name   = NULL,
        breaks = adaptive_threshold,
        labels = sprintf("adaptive\n%.2f", adaptive_threshold))) +
    (if (log_x) ggplot2::scale_x_log10() else NULL) +
    ggplot2::labs(x     = if (log_x) "Resolution (log scale)" else "Resolution",
                  y     = "Median node stability",
                  title = "Stability across the resolution grid") +
    base_theme +
    ggplot2::theme(axis.text.y.right = ggplot2::element_text(color = "#D7263D"))

  patchwork::wrap_plots(p1, p2)
}

# =============================================================================
# plotGrid()
# =============================================================================

#' Plot the probes and the levels of a Leiden resolution grid
#'
#' Plots every Leiden run of the grid search (resolution against number of
#' clusters, both on the log scale), coloured by phase, with a ring around the
#' probes that became levels and the order of the runs as labels. To save the
#' plot use \code{ggplot2::ggsave()} on the returned object.
#'
#' @param x The list returned by \code{make_grid()}, or a
#'   \code{SingleCellExperiment} / \code{MapleResult} on which \code{Maple()}
#'   was run with \code{K_max}.
#'
#' @return A \code{ggplot} object.
#'
#' @seealso \code{\link{make_grid}}, \code{\link{Maple}}
#'
#' @export
plotGrid <- function(x) {

  p <- .get_grid_info(x)$probes

  ggplot2::ggplot(p, ggplot2::aes(x = resolution, y = K)) +
    ggplot2::geom_line(data = p[order(p$resolution), ], colour = "grey75") +
    ggplot2::geom_point(ggplot2::aes(colour = phase), size = 2.8) +
    ggplot2::geom_point(data = p[p$level, ], shape = 1, size = 6,
                        stroke = 1.1) +
    ggplot2::geom_text(ggplot2::aes(label = id), nudge_y = 0.05, size = 3,
                       check_overlap = TRUE) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = c(bounds = "#E76F51",
                                            fill   = "#457B9D")) +
    ggplot2::labs(x = "Resolution (log scale)",
                  y = "Number of clusters K (log scale)",
                  colour   = NULL,
                  title    = "Leiden resolution grid",
                  subtitle = sprintf(
                    "%d probes, %d levels (rings); labels = order of runs",
                    nrow(p), sum(p$level))) +
    ggplot2::theme_minimal() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}
