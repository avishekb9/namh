#' Weighted In- and Out-Strength
#'
#' @param g igraph object.
#' @return Named list with \code{in_strength} and \code{out_strength}.
#' @export
weighted_strength <- function(g) {
  list(
    in_strength  = igraph::strength(g, mode = "in",
                                    weights = igraph::E(g)$weight),
    out_strength = igraph::strength(g, mode = "out",
                                    weights = igraph::E(g)$weight)
  )
}

#' Katz Centrality with Canonical Form
#'
#' Computes the Katz (1953) status / prestige index. The canonical formula
#' on the standard igraph-style adjacency \eqn{A_{ij}=1 \iff i\to j} is
#' \eqn{c = (I - \alpha A^\top)^{-1}\,\alpha\beta\,A^\top \mathbf{1}}: the
#' score sums weighted paths *into* each node (in-prestige).
#'
#' In this package the conventional TE / HWTE adjacency has
#' \eqn{A_{ij}=\mathrm{TE}_{j\to i}} (row = target, col = source), which is
#' already the *transpose* of the standard convention. We therefore apply
#' the formula on \eqn{A} directly without an extra transpose, which yields
#' the correct in-prestige score. (Before 2026-05-14 this function applied
#' the formula on \eqn{A^\top}, computing OUT-hub scores by mistake.)
#'
#' @param A Adjacency matrix in the row=target, col=source NAMH convention.
#' @param alpha Optional damping (must satisfy \eqn{\alpha\,\rho(A) < 1}).
#' @param beta Positive scaling of the uniform baseline.
#' @return Named numeric vector of centrality scores.
#' @references Katz, L. (1953). A new status index derived from sociometric
#'   analysis. \emph{Psychometrika} 18(1), 39-43.
#'   \doi{10.1007/BF02289026}.
#' @export
katz_centrality <- function(A, alpha = NULL, beta = 1) {
  A[!is.finite(A)] <- 0
  n <- nrow(A); rho <- max(Mod(eigen(A, only.values = TRUE)$values))
  # Edge case: no information flow (e.g., empty HWTE matrix). Return zeros.
  if (!is.finite(rho) || rho < 1e-8)
    return(stats::setNames(rep(0, n), rownames(A)))
  if (is.null(alpha)) alpha <- 0.85 / rho
  if (alpha * rho >= 1) {
    warning("alpha*rho >= 1; Katz series diverges. Setting alpha = 0.85/rho.")
    alpha <- 0.85 / rho
  }
  ones <- rep(1, n)
  # A already has row=target, col=source, i.e. A = A_std^T. Standard Katz
  # in-prestige is (I - alpha A_std^T)^{-1} alpha beta A_std^T 1, so on our
  # convention we use A directly (no extra transpose).
  c <- solve(diag(n) - alpha * A, alpha * beta * A %*% ones)
  stats::setNames(as.numeric(c), rownames(A))
}

#' Eigenvector Centrality Restricted to the Dominant Strongly-Connected Component
#'
#' Outside the dominant SCC the Perron vector is non-unique on a reducible
#' non-negative matrix, so this function returns NA for any node not in the
#' dominant SCC.
#'
#' @param g igraph object.
#' @return Named numeric vector (NA outside the dominant SCC).
#' @references Berman, A., \& Plemmons, R. J. (1994). \emph{Nonnegative
#'   Matrices in the Mathematical Sciences}. SIAM.
#' @export
eigenvector_dominant_scc <- function(g) {
  sccs <- igraph::components(g, mode = "strong")
  dom  <- which.max(sccs$csize)
  in_dom <- which(sccs$membership == dom)
  if (length(in_dom) < 2)
    return(stats::setNames(rep(NA_real_, igraph::vcount(g)),
                           igraph::V(g)$name))
  g_sub <- igraph::induced_subgraph(g, in_dom)
  ev <- igraph::eigen_centrality(g_sub, directed = TRUE,
                                 weights = igraph::E(g_sub)$weight)$vector
  out <- stats::setNames(rep(NA_real_, igraph::vcount(g)),
                         igraph::V(g)$name)
  out[igraph::V(g_sub)$name] <- ev
  out
}

#' PageRank
#'
#' @param g igraph object.
#' @param damping Damping factor (default 0.85).
#' @return Numeric vector of PageRank scores.
#' @export
pagerank_centrality <- function(g, damping = 0.85) {
  igraph::page_rank(g, directed = TRUE, damping = damping,
                    weights = igraph::E(g)$weight)$vector
}

#' Weighted-Directed Betweenness with Explicit Distance Transform
#'
#' @param g igraph object.
#' @param weight_distance \code{"log"} (default) or \code{"inverse"}; the
#'   transform applied when converting edge weights to shortest-path
#'   distances. The choice is reported as an attribute on the result.
#' @return Named numeric vector with an attached \code{weight_distance}
#'   attribute.
#' @export
betweenness_centrality <- function(g, weight_distance = c("log", "inverse")) {
  weight_distance <- match.arg(weight_distance)
  if (igraph::ecount(g) == 0) {
    bc <- stats::setNames(rep(0, igraph::vcount(g)), igraph::V(g)$name)
    attr(bc, "weight_distance") <- weight_distance
    return(bc)
  }
  w <- igraph::E(g)$weight
  w_eff <- pmax(w, 1e-9)
  d <- switch(weight_distance,
              log     = -log(w_eff / max(w_eff)),
              inverse = 1 / w_eff)
  # igraph::betweenness requires *strictly positive* distances; floor at eps.
  d <- pmax(d, 1e-9)
  bc <- igraph::betweenness(g, directed = TRUE, weights = d)
  attr(bc, "weight_distance") <- weight_distance
  bc
}

#' Compute All Centrality Measures for One HWTE Matrix
#'
#' Convenience aggregator.
#'
#' @param HWTE HWTE matrix.
#' @param weight_distance Passed to \code{\link{betweenness_centrality}}.
#' @return Named list with the spectral radius and all centrality vectors.
#' @export
all_centralities <- function(HWTE, weight_distance = "log") {
  HWTE[!is.finite(HWTE)] <- 0
  g <- igraph::graph_from_adjacency_matrix(t(HWTE), mode = "directed",
                                           weighted = TRUE, diag = FALSE)
  st <- weighted_strength(g)
  rho_A <- max(Mod(eigen(HWTE, only.values = TRUE)$values))
  list(
    rho_A        = rho_A,
    in_strength  = st$in_strength,
    out_strength = st$out_strength,
    eigenvector  = eigenvector_dominant_scc(g),
    pagerank     = pagerank_centrality(g),
    katz         = katz_centrality(HWTE),
    betweenness  = betweenness_centrality(g, weight_distance = weight_distance)
  )
}
