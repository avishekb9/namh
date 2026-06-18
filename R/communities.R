#' Build an igraph from an HWTE Adjacency Matrix
#'
#' @param HWTE N x N HWTE matrix (row = target, col = source).
#' @param weighted Carry edge weights (default TRUE).
#' @param mode Edge direction mode (default "directed").
#' @return An igraph object.
#' @export
build_graph_from_hwte <- function(HWTE, weighted = TRUE, mode = "directed") {
  HWTE[!is.finite(HWTE)] <- 0
  igraph::graph_from_adjacency_matrix(t(HWTE), mode = mode, weighted = weighted,
                                      diag = FALSE)
}

#' Directed-Weighted Modularity for a Membership Vector
#'
#' @param g igraph object.
#' @param membership Integer vector of community memberships.
#' @return Numeric modularity Q.
#' @export
modularity_directed <- function(g, membership) {
  igraph::modularity(g, membership = membership,
                     weights = igraph::E(g)$weight)
}

#' Internal Single Leiden Run
#'
#' @keywords internal
#' @noRd
.leiden_once <- function(g, resolution = 1, n_iter = 10) {
  if (!requireNamespace("leidenAlg", quietly = TRUE))
    stop("Install the 'leidenAlg' package to use Leiden community detection.")
  gu <- igraph::as_undirected(g, mode = "collapse",
                               edge.attr.comb = list(weight = "sum"))
  leidenAlg::leiden.community(gu, resolution = resolution, n.iterations = n_iter)
}

#' Leiden Consensus over Multiple Random Restarts
#'
#' Runs Leiden \code{n_runs} times with different seeds and returns the
#' partition with the highest modularity.
#'
#' @param g igraph object.
#' @param resolution Resolution parameter (gamma).
#' @param n_runs Number of restarts.
#' @return List with elements \code{membership} and \code{modularity}.
#' @references Traag, V. A., Waltman, L., \& van Eck, N. J. (2019). From
#'   Louvain to Leiden: guaranteeing well-connected communities.
#'   \emph{Scientific Reports} 9, 5233.
#'   \doi{10.1038/s41598-019-41695-z}.
#' @export
leiden_consensus <- function(g, resolution = 1, n_runs = 20) {
  best <- NULL; best_Q <- -Inf
  for (r in seq_len(n_runs)) {
    set.seed(r * 13)
    part <- tryCatch(.leiden_once(g, resolution = resolution),
                     error = function(e) NULL)
    if (is.null(part)) next
    mem <- igraph::membership(part)
    gu <- igraph::as_undirected(g, mode = "collapse",
                                edge.attr.comb = list(weight = "sum"))
    Q <- igraph::modularity(gu, membership = mem,
                            weights = igraph::E(gu)$weight)
    if (is.finite(Q) && Q > best_Q) { best <- mem; best_Q <- Q }
  }
  list(membership = best, modularity = best_Q)
}

#' Resolution-Parameter Robustness Sweep for Leiden
#'
#' Runs \code{\link{leiden_consensus}} across a grid of resolution values
#' and reports modularity, number of communities, and the Adjusted Rand
#' Index against the \code{resolution = 1} baseline as a partition-stability
#' diagnostic (Fortunato \& Barthelemy, 2007, on the resolution limit).
#'
#' @param g igraph object.
#' @param resolution_grid Numeric vector of resolution values.
#' @param n_runs Restarts per resolution.
#' @return data.frame with one row per resolution.
#' @references Fortunato, S., \& Barthelemy, M. (2007). Resolution limit in
#'   community detection. \emph{PNAS} 104(1), 36-41.
#'   \doi{10.1073/pnas.0605965104}.
#' @export
leiden_resolution_sweep <- function(g,
                                    resolution_grid = c(0.5, 1.0, 1.5, 2.0),
                                    n_runs = 20) {
  out <- vector("list", length(resolution_grid))
  for (i in seq_along(resolution_grid)) {
    out[[i]] <- leiden_consensus(g, resolution = resolution_grid[i],
                                 n_runs = n_runs)
    out[[i]]$resolution <- resolution_grid[i]
  }
  baseline_idx <- which.min(abs(resolution_grid - 1))
  baseline_mem <- out[[baseline_idx]]$membership
  ari <- vapply(out, function(o) {
    if (is.null(o$membership) || is.null(baseline_mem)) return(NA_real_)
    if (!requireNamespace("mclust", quietly = TRUE)) return(NA_real_)
    mclust::adjustedRandIndex(o$membership, baseline_mem)
  }, numeric(1))
  data.frame(
    resolution    = resolution_grid,
    n_communities = vapply(out, function(o) length(unique(o$membership)),
                            integer(1)),
    modularity    = vapply(out, function(o) o$modularity, numeric(1)),
    ARI_vs_res1   = ari
  )
}
