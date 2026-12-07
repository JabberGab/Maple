# =============================================================================
# R/grid.R — Leiden (modularity) resolution grid for Maple
#
# Exported:
#   make_grid()     builds the resolution grid and reference partitions
#   (plotGrid(), the visualisation of probes and levels, lives in plots.R)
#
# Internals:
#   .make_probe()   cached Leiden runner (optional warm start from finer partitions)
#   .find_bound()   gallop + log-space bisection for one bound
#   .with_seed()    fixed seed without side effects on the caller
#   .grid_control_args()  names of the make_grid() arguments allowed in grid_control
# =============================================================================


#' Find a Leiden resolution grid and reference partitions for Maple
#'
#' Finds Leiden resolutions whose partitions have a number of clusters \code{K}
#' spread from about \code{K_min} up to about \code{K_max}, and returns the
#' partition obtained at each of them, ready to be used as the \code{reference}
#' of \code{Maple()}.
#'
#' In most cases there is no need to call this function directly: calling
#' \code{Maple()} with \code{K_max} (and no \code{grid}) runs it on the same
#' graph that \code{calculate_stability()} uses for the reference partitions,
#' which guarantees that references and subsampled graphs are consistent.
#'
#' The search has two stages. First the two bounds are located: starting from
#' \code{r0}, the resolution is halved or doubled until the target \code{K} is
#' bracketed, and the bracket is then bisected (geometric mean of the two
#' resolutions) until a probe is within \code{bound_tol} of the target. This is
#' done for \code{K_min} and for \code{K_max}. \code{K_min} cannot be below the
#' number of connected components of the graph (\code{K} can never be lower), so
#' it is raised to that number if needed. Then the fill stage repeatedly splits,
#' among the neighbouring probes (in resolution) that can still be split, the
#' pair whose \code{K} values differ most on the log scale, by running Leiden at
#' the geometric mean of their resolutions.
#'
#' An interval can be split if \code{K} increases by at least 2 (nothing can lie
#' between adjacent integers, and a decrease is a Leiden inversion) and if its two
#' resolutions are at least \code{res_tol} apart on the log scale (below that,
#' \code{K} jumps there and bisecting further only wastes runs). The fill stage
#' stops when there are \code{n_levels} distinct \code{K} values, when no
#' interval that can be split has a gap of at least \code{2 * log(1 + min_gap)},
#' or after \code{2 * n_levels} runs.
#'
#' The grid has one level per distinct \code{K}. Probes whose \code{K} lies
#' between \code{K_min} and \code{K_max} are candidates, each bound widened by the
#' tolerance of the bounds search (\code{max(0.5, bound_tol * K)}); for every
#' \code{K} the candidate with the lowest resolution becomes the level, and the
#' levels are sorted by resolution. A level never has \code{K = 1}, which is the
#' virtual root of Maple. With \code{K_max = 50} and the default tolerance (2.5),
#' \code{K = 52} is kept and \code{K = 53} or \code{K = 100} is dropped. Dropped
#' probes stay in \code{probes}.
#'
#' \code{K} is the number of distinct Leiden clusters of the graph, so isolated
#' cells and very small clusters count as clusters. If a bound cannot be reached
#' (resolution limits, or \code{K} jumping over it) a note says so, or an error
#' if no range of \code{K} is left.
#'
#' Resolutions are not rounded: they are geometric means of earlier probes and
#' are used as they are throughout the Maple pipeline.
#'
#' @param g An \code{igraph} object (SNN graph), built as in
#'   \code{calculate_stability()}: from the first \code{graph_neighbors} columns
#'   of the global KNN index (which has \code{global_neighbors} columns), pruned
#'   at \code{prune_threshold}, so that the references match the graphs of the
#'   subsamples.
#' @param K_max Single integer greater than \code{K_min}. Largest number of
#'   clusters wanted.
#' @param n_levels \code{NULL} or a single integer, at least 2. Number of distinct \code{K}
#'   levels to find, between \code{K_min} and \code{K_max} (the probes of the
#'   bounds search count). If \code{NULL} (default),
#'   \code{min(max(ceiling((K_max - K_min + 2) / 2), 5), 25)}, computed after
#'   \code{K_min} has been raised to the number of connected components.
#' @param K_min Single integer, at least 2. Smallest number of clusters wanted
#'   (\code{K = 1} is the virtual root of Maple). Raised to the number of
#'   connected components of the graph if smaller. Default 2.
#' @param min_gap Numeric. Minimum relative difference in \code{K} between
#'   adjacent levels: an interval is not split if that would give levels closer
#'   than about \code{min_gap}. Default 0.05.
#' @param res_tol Numeric, 0 or larger. Minimum width of an interval on the log
#'   scale (\code{log(r_hi) - log(r_lo)}): narrower intervals are neither bisected
#'   in the bounds search nor split in the fill stage. 0.05 is about a 5\% ratio
#'   between the two resolutions. Default 0.05.
#' @param r0 Numeric. Starting resolution. Default 0.1.
#' @param bound_tol Numeric. A probe matches a bound if
#'   \code{abs(K - target) <= max(0.5, bound_tol * target)}. The same tolerance
#'   decides which probes may be levels at both ends of the grid. Default 0.05.
#' @param warm_start Logical. If \code{FALSE} (default) every Leiden run starts
#'   from scratch. If \code{TRUE}, a run starts from the partition of the nearest
#'   probe with a higher resolution, that is a finer partition, which Leiden
#'   coarsens by merging (the direction Leiden handles best). A run with no probe
#'   above it, such as the upward search for \code{K_max}, starts from scratch,
#'   and a one-cluster probe is never used as a start. Warm starts are faster,
#'   mainly for the search of \code{K_min}, but the partition at a resolution then
#'   depends on which probes ran before, so it may differ from the cold start
#'   partitions used for the subsamples in \code{calculate_stability()}.
#' @param seed \code{NULL} or integer. Seed set before every Leiden run, so that
#'   the grid and the reference partitions are reproducible, independently of the
#'   seed of the caller and of \code{RNGseed} of \code{BPPARAM}; the random number
#'   generator of the caller is restored afterwards. \code{NULL} sets no seed.
#'   Default 42.
#' @param r_floor,r_ceiling Numeric. Resolutions are limited to this range.
#'   Defaults 0.001 and 10. If the target \code{K_min} needs a resolution below
#'   \code{r_floor}, the lowest level will have a larger \code{K} (a message says
#'   so).
#' @param verbose Logical. Print notes and the final grid summary. Default
#'   \code{TRUE}.
#'
#' @return A list with \code{grid} (resolutions, increasing), \code{K},
#'   \code{reference} (list of partitions, named by resolution as the columns
#'   of \code{calculate_stability()}), \code{levels}
#'   (resolution, K and ratio to the previous K), \code{probes} (every Leiden run
#'   with \code{id}, \code{resolution}, \code{K}, \code{seconds}, \code{phase}
#'   \code{"bounds"} or \code{"fill"}, and whether it is a \code{level}),
#'   \code{stop_reason} (\code{"n_levels"}, \code{"max_fill"},
#'   \code{"gap_too_small"}, \code{"nothing_to_split"} or
#'   \code{"already_probed"}), \code{bounds} (why each bound search stopped),
#'   \code{K_min} (the value used, after the connected-components floor),
#'   \code{n_levels} (the value used) and \code{warm_start}.
#'
#' @seealso \code{\link{plotGrid}}, \code{\link{Maple}}
#'
#' @examples
#' \dontrun{
#' # Recommended: let Maple() run the search on its own graph
#' result <- Maple(X, K_max = 40)
#' plotGrid(result)
#'
#' # Standalone (the graph must match the one Maple() will build)
#' graph_neighbors <- 25
#' global_neighbors <- 50
#' nn  <- BiocNeighbors::findKNN(X, k = global_neighbors,
#'                               BNPARAM = BiocNeighbors::AnnoyParam(),
#'                               get.distance = FALSE)$index
#' g   <- Maple:::.create_graph(nn[, seq_len(graph_neighbors)], 1/15)
#' out <- make_grid(g, K_max = 40)
#' plotGrid(out)
#' result <- Maple(X, grid = out$grid, reference = out$reference)
#' }
#'
#' @export
make_grid <- function(g,
                      K_max,
                      n_levels   = NULL,
                      K_min      = 2,
                      min_gap    = 0.05,
                      res_tol    = 0.05,
                      r0         = 0.1,
                      bound_tol  = 0.05,
                      warm_start = FALSE,
                      seed       = 42,
                      r_floor    = 0.001,
                      r_ceiling  = 10,
                      verbose    = TRUE) {

  # ---- 0. Checks ------------------------------------------------------------
  if (!igraph::is_igraph(g)) stop("'g' must be an igraph object.")
  .check_grid_args(K_max, K_min, n_levels, min_gap, res_tol, r0, bound_tol,
                   warm_start, seed, r_floor, r_ceiling, verbose)

  n_comp <- igraph::components(g)$no
  if (K_min < n_comp) {                       # K can never be below the number of components
    if (verbose) message("Note: the graph has ", n_comp,
                         " connected components, so K_min is raised to ", n_comp, ".")
    K_min <- n_comp
  }
  if (K_max <= K_min)
    stop("'K_max' (", K_max, ") must be larger than K_min (", K_min, ").")

  if (is.null(n_levels)) n_levels <- min(max(ceiling((K_max - K_min + 2) / 2), 5), 25)
  n_levels <- as.integer(n_levels)

  # Levels may have K from K_floor to K_top: the bounds, each with the matching tolerance
  tol_lo  <- max(0.5, bound_tol * K_min)
  tol_hi  <- max(0.5, bound_tol * K_max)
  K_floor <- max(2, K_min - tol_lo)           # never a one-cluster level
  K_top   <- K_max + tol_hi

  probe <- .make_probe(g, r_floor = r_floor, r_ceiling = r_ceiling,
                       warm_start = warm_start, seed = seed)

  # ---- 1. Bounds: find K_min and K_max (keeping all intermediate probes) ----
  bound_low  <- .find_bound(probe, K_min, r0 = r0, bound_tol = bound_tol,
                            res_tol = res_tol, r_floor = r_floor, r_ceiling = r_ceiling)
  bound_high <- .find_bound(probe, K_max, r0 = r0, bound_tol = bound_tol,
                            res_tol = res_tol, r_floor = r_floor, r_ceiling = r_ceiling)
  tab        <- probe$table()
  n_bounds   <- nrow(tab)

  if (!any(tab$K >= K_floor))
    stop("No partition with at least ", K_min, " clusters was found (the search ",
         "for K_min stopped: ", bound_low, ").")

  K_lo <- min(tab$K[tab$K >= K_floor])
  K_hi <- tab$K[which.min(abs(log(tab$K) - log(K_max)))]
  if (K_hi <= K_lo)
    stop("No range of K found (from ", K_lo, " to ", K_hi, "). The search for ",
         "K_min stopped: ", bound_low, "; the search for K_max stopped: ",
         bound_high, ". Try a different 'K_max', 'r_floor' or 'r_ceiling'.")
  if (verbose && K_lo > K_min + tol_lo)
    message("Note: K = ", K_min, " was not reached; the lowest level has K = ", K_lo, ".")
  if (verbose && K_hi < K_max - tol_hi)
    message("Note: K = ", K_max, " was not reached (the search stopped: ", bound_high,
            "); the highest level has K = ", K_hi, ".")

  r_lo <- min(tab$resolution[tab$K == K_lo])
  r_hi <- min(tab$resolution[tab$K == K_hi])
  if (r_hi <= r_lo)
    stop("Inverted resolution bounds between K_lo (", K_lo, ") and K_hi (", K_hi, ").")

  # ---- 2. Fill: bisect largest log(K) gap until n_levels distinct K ---------
  max_fill    <- 2L * n_levels
  runs        <- 0L
  stop_reason <- "max_fill"

  while (runs < max_fill) {
    tab  <- probe$table()
    in_r <- tab[tab$resolution >= r_lo & tab$resolution <= r_hi, , drop = FALSE]
    in_r <- in_r[order(in_r$resolution), , drop = FALSE]

    if (length(unique(in_r$K[in_r$K >= K_floor & in_r$K <= K_top])) >= n_levels) {
      stop_reason <- "n_levels"; break
    }

    n         <- nrow(in_r)
    dK        <- in_r$K[-1] - in_r$K[-n]
    gap       <- log(in_r$K[-1]) - log(in_r$K[-n])
    dlr       <- log(in_r$resolution[-1]) - log(in_r$resolution[-n])
    can_split <- dK >= 2 & dlr >= res_tol           # something can lie between, not a jump
    ok        <- which(can_split & gap >= 2 * log(1 + min_gap))

    if (!length(ok)) {
      stop_reason <- if (any(can_split)) "gap_too_small" else "nothing_to_split"
      break
    }
    j <- ok[which.max(gap[ok])]

    probe$K_of(sqrt(in_r$resolution[j] * in_r$resolution[j + 1L]))
    runs <- runs + 1L

    if (nrow(probe$table()) == nrow(tab)) { stop_reason <- "already_probed"; break }
  }

  # ---- 3. Build grid and reference (all distinct K from r_lo upwards) -------
  # Only K between K_min and K_max (with tolerance): no one-cluster level (it would
  # duplicate the virtual root) and nothing far above K_max
  tab <- probe$table()
  D   <- tab[tab$resolution >= r_lo & tab$K >= K_floor & tab$K <= K_top, , drop = FALSE]
  if (!nrow(D))
    stop("No partition with K between ", K_min, " and ", K_max, " (with tolerance) was found.")
  D   <- D[order(D$resolution), , drop = FALSE]
  D   <- D[!duplicated(D$K), , drop = FALSE]

  grid      <- D$resolution
  reference <- probe$partitions()[D$id]
  names(reference) <- .fmt_res(grid)      # display only, as the column labels

  levels_tab <- data.frame(
    resolution = grid,
    K          = D$K,
    ratio      = c(NA_real_, D$K[-1] / D$K[-nrow(D)]),
    row.names  = NULL
  )
  probes <- tab
  probes$phase <- ifelse(probes$id <= n_bounds, "bounds", "fill")
  probes$level <- probes$id %in% D$id

  if (verbose) {
    message(sprintf("Grid: %d levels (K from %d to %d), %d Leiden runs (%d bounds, %d fill), stopped: %s.",
                    nrow(D), min(D$K), max(D$K), nrow(tab), n_bounds, nrow(tab) - n_bounds, stop_reason))
  }

  list(grid = grid, K = D$K, reference = reference, levels = levels_tab,
       probes = probes, stop_reason = stop_reason,
       bounds = list(low = bound_low, high = bound_high),
       K_min = K_min, n_levels = n_levels, warm_start = warm_start)
}


#' Cached Leiden runner (modularity)
#'
#' Runs Leiden at a resolution on the full graph and remembers every result; a
#' resolution already probed is not run again. Optionally each run starts from the
#' partition of the nearest probe with a higher resolution (a finer partition), and
#' each run uses a fixed seed.
#'
#' @param g An \code{igraph} object.
#' @param r_floor,r_ceiling Resolutions are clamped to this range.
#' @param warm_start Logical (see \code{make_grid()}). If \code{TRUE}, start from the
#'   nearest higher-resolution probe, if there is one; probes with a single cluster
#'   are never used as a start.
#' @param seed \code{NULL} or integer, set before every run (see \code{make_grid()}).
#'
#' @return A list of three functions: \code{K_of(r)} (runs or looks up \code{r}
#'   and returns the number of clusters), \code{table()} (\code{id},
#'   \code{resolution}, \code{K}, \code{seconds}) and \code{partitions()} (list of
#'   label vectors, element \code{i} for probe \code{i}).
#'
#' @keywords internal
.make_probe <- function(g, r_floor = 0.001, r_ceiling = 10,
                        warm_start = FALSE, seed = NULL) {
  tab   <- data.frame(id = integer(), resolution = numeric(),
                      K = integer(), seconds = numeric())
  parts <- list()

  K_of <- function(r) {
    r   <- min(max(r, r_floor), r_ceiling)
    hit <- which(abs(tab$resolution - r) <= 1e-9 * r)
    if (length(hit)) return(tab$K[hit[1]])

    init <- NULL
    if (warm_start && nrow(tab) > 0) {                   # finer partition as the start
      near <- which(tab$K > 1L & tab$resolution > r)
      if (length(near)) init <- parts[[near[which.min(tab$resolution[near])]]]
    }

    t0   <- proc.time()[["elapsed"]]
    memb <- .with_seed(seed, igraph::cluster_leiden(
      g,
      resolution         = r,
      objective_function = "modularity",
      initial_membership = init
    )$membership)
    dt   <- proc.time()[["elapsed"]] - t0
    K    <- length(unique(memb))

    tab   <<- rbind(tab, data.frame(id = nrow(tab) + 1L, resolution = r,
                                    K = K, seconds = dt))
    parts[[nrow(tab)]] <<- memb
    K
  }

  list(K_of = K_of, table = function() tab, partitions = function() parts)
}


#' Gallop + log-space bisection for a target K
#'
#' If no probe has \code{K} below the target, the lowest resolution is halved; if
#' none has \code{K} above it, the highest is doubled; otherwise the geometric mean
#' of the two resolutions bracketing the target is probed. The search stops when a
#' probe is within \code{max(0.5, bound_tol * target)} of the target
#' (\code{"matched"}), at the resolution limits (\code{"floor"}, \code{"ceiling"}),
#' when the order of \code{K} is inverted (\code{"inverted"}), when the bracket is
#' narrower than \code{res_tol} on the log scale, which means \code{K} jumps over
#' the target (\code{"jump"}), when the next resolution was already probed
#' (\code{"cached"}), or after \code{max_steps} runs (\code{"max_steps"}). An
#' unreachable target is not an error.
#'
#' @param probe The object returned by \code{.make_probe()}.
#' @param target Numeric. Target number of clusters.
#' @param r0 Numeric. Resolution of the first probe, used if no probe exists yet.
#' @param bound_tol Numeric. Relative tolerance on \code{K}.
#' @param res_tol Numeric. Minimum bracket width on the log-resolution scale.
#' @param r_floor,r_ceiling Resolution limits (as in \code{.make_probe()}).
#' @param max_steps Integer. Maximum number of runs.
#'
#' @return Invisibly, a string with the reason the search stopped.
#'
#' @keywords internal
.find_bound <- function(probe, target, r0 = 0.1, bound_tol = 0.05, res_tol = 0.05,
                        r_floor = 0.001, r_ceiling = 10, max_steps = 20L) {
  if (nrow(probe$table()) == 0) probe$K_of(r0)
  for (step in seq_len(max_steps)) {
    tab <- probe$table()
    if (any(abs(tab$K - target) <= max(0.5, bound_tol * target)))
      return(invisible("matched"))

    below <- tab$resolution[tab$K < target]
    above <- tab$resolution[tab$K > target]

    if (!length(below)) {
      r_new <- max(min(tab$resolution) / 2, r_floor)
      if (r_new >= min(tab$resolution)) return(invisible("floor"))
    } else if (!length(above)) {
      r_new <- min(max(tab$resolution) * 2, r_ceiling)
      if (r_new <= max(tab$resolution)) return(invisible("ceiling"))
    } else {
      lo <- max(below); hi <- min(above)
      if (lo >= hi) return(invisible("inverted"))
      if (log(hi) - log(lo) < res_tol) return(invisible("jump"))
      r_new <- sqrt(lo * hi)
    }

    n_before <- nrow(tab)
    probe$K_of(r_new)
    if (nrow(probe$table()) == n_before) return(invisible("cached"))
  }
  invisible("max_steps")
}


#' Evaluate an expression with a fixed seed and without side effects
#'
#' Sets the seed, evaluates \code{expr} and restores the random number generator
#' of the caller (or removes it if the caller had none). If \code{seed} is
#' \code{NULL}, \code{expr} is simply evaluated.
#'
#' @param seed \code{NULL} or integer.
#' @param expr Expression to evaluate after setting the seed.
#' @return The value of \code{expr}.
#' @keywords internal
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(force(expr))
  has <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (has) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  force(expr)
}


#' Names of the make_grid() arguments that can go in grid_control
#' @keywords internal
.grid_control_args <- function() {
  setdiff(names(formals(make_grid)), c("g", "K_max", "K_min"))
}
