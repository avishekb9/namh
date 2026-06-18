#' Benjamini-Hochberg q-Values for a p-Value Matrix
#'
#' Adjusts the off-diagonal entries of an \eqn{N \times N} p-value matrix
#' using the Benjamini-Hochberg (1995) procedure.
#'
#' @param P Square p-value matrix.
#' @return Matrix of q-values with NA on the diagonal.
#' @references Benjamini, Y., \& Hochberg, Y. (1995). Controlling the false
#'   discovery rate: a practical and powerful approach to multiple testing.
#'   \emph{Journal of the Royal Statistical Society B}, 57(1), 289-300.
#'   \doi{10.1111/j.2517-6161.1995.tb02031.x}.
#' @export
bh_qvalues <- function(P) {
  n <- nrow(P); stopifnot(n == ncol(P))
  off <- which(row(P) != col(P))
  qv  <- stats::p.adjust(P[off], method = "BH")
  Q <- P; Q[, ] <- NA_real_
  Q[off] <- qv
  Q
}

#' Adjacency Mask via Multiple Gating Modes
#'
#' Builds a binary adjacency mask retaining edges that pass the chosen
#' significance / magnitude test. NA entries in either input matrix are
#' treated as failing the test. Five modes:
#' \describe{
#'   \item{\code{"bh"}}{Benjamini-Hochberg FDR-q-value on \code{TE_p},
#'     keep if q < alpha (default).}
#'   \item{\code{"p"}}{Uncorrected p-value, keep if p < alpha.}
#'   \item{\code{"magnitude"}}{Keep top-\code{alpha} quantile of
#'     positive effective-TE values. (A 70th-percentile threshold is
#'     \code{alpha = 0.30}.)}
#'   \item{\code{"top_k"}}{Keep the strongest \code{alpha} edges by
#'     effective TE, where \code{alpha} is interpreted as an integer.}
#'   \item{\code{"none"}}{Keep every edge with positive effective TE.}
#' }
#' Mode `"bh"` is preserved for the legacy name \code{fdr_adjacency()}.
#'
#' @param TE_eff Effective-TE matrix.
#' @param TE_p p-value matrix.
#' @param alpha Threshold parameter (semantics depend on mode).
#' @param min_te Minimum effective TE for retention (default 0).
#' @param mode One of \code{"bh"}, \code{"p"}, \code{"magnitude"},
#'   \code{"top_k"}, \code{"none"}.
#' @return Integer adjacency mask.
#' @export
gate_adjacency <- function(TE_eff, TE_p, alpha = 0.05, min_te = 0,
                           mode = c("bh", "p", "magnitude", "top_k", "none")) {
  mode <- match.arg(mode)
  M <- matrix(0L, nrow = nrow(TE_eff), ncol = ncol(TE_eff),
              dimnames = dimnames(TE_eff))
  if (mode == "bh") {
    Q <- bh_qvalues(TE_p)
    keep <- !is.na(Q) & !is.na(TE_eff) & (Q < alpha) & (TE_eff > min_te)
  } else if (mode == "p") {
    keep <- !is.na(TE_p) & !is.na(TE_eff) & (TE_p < alpha) & (TE_eff > min_te)
  } else if (mode == "magnitude") {
    off <- which(row(TE_eff) != col(TE_eff))
    vals <- TE_eff[off]
    pos  <- vals[is.finite(vals) & vals > min_te]
    if (length(pos) == 0) { diag(M) <- 0L; return(M) }
    thr  <- stats::quantile(pos, 1 - alpha, na.rm = TRUE)
    keep <- !is.na(TE_eff) & (TE_eff >= thr) & (TE_eff > min_te)
  } else if (mode == "top_k") {
    off <- which(row(TE_eff) != col(TE_eff))
    vals <- TE_eff[off]
    pos_idx <- off[is.finite(vals) & vals > min_te]
    if (!length(pos_idx)) { diag(M) <- 0L; return(M) }
    top <- pos_idx[order(TE_eff[pos_idx], decreasing = TRUE)[seq_len(min(as.integer(alpha), length(pos_idx)))]]
    keep <- logical(length(TE_eff)); keep[top] <- TRUE
  } else {  # "none"
    keep <- !is.na(TE_eff) & (TE_eff > min_te)
  }
  M[keep] <- 1L
  diag(M) <- 0L
  M
}

#' Legacy Alias for the Benjamini-Hochberg Mode of \code{\link{gate_adjacency}}.
#'
#' @inheritParams gate_adjacency
#' @export
fdr_adjacency <- function(TE_eff, TE_p, alpha = 0.05, min_te = 0) {
  gate_adjacency(TE_eff, TE_p, alpha = alpha, min_te = min_te, mode = "bh")
}

#' Diagnostic Summary of FDR Edge Retention
#'
#' @param TE_p p-value matrix.
#' @param alpha Significance level.
#' @return Named list with retention statistics. \code{n_edges_possible} is
#'   the total number of off-diagonal entries; \code{n_edges_tested} is the
#'   number with a finite p-value (excluding surrogate-failure NAs);
#'   \code{retention_rate} is the BH q-pass rate over tested edges.
#' @export
fdr_summary <- function(TE_p, alpha = 0.05) {
  pv <- TE_p[row(TE_p) != col(TE_p)]
  pv_finite <- pv[is.finite(pv)]
  q  <- stats::p.adjust(pv_finite, method = "BH")
  n_tested <- length(pv_finite)
  list(
    n_edges_possible = length(pv),
    n_edges_tested   = n_tested,
    n_p_below_alpha  = sum(pv_finite < alpha),
    n_q_below_alpha  = sum(q < alpha),
    retention_rate   = if (n_tested == 0) NA_real_
                       else sum(q < alpha) / n_tested
  )
}
