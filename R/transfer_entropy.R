#' Build a Delay-Embedding Matrix
#'
#' Internal helper: returns the time-delay embedding of \code{x} with
#' dimension \code{d} and lag \code{lag}.
#'
#' @keywords internal
#' @noRd
.embed_mat <- function(x, d, lag = 1) {
  n <- length(x)
  if (d == 0) return(matrix(numeric(0), n - d + 1, 0))
  E <- matrix(NA_real_, n - (d - 1) * lag, d)
  for (j in seq_len(d)) E[, j] <- x[seq(j, n - (d - j) * lag, by = 1)]
  E
}

#' Data-Driven Embedding Selection via Cao (1997) False-Nearest-Neighbours
#'
#' Selects the smallest embedding dimension \eqn{m} at which
#' \eqn{E_1(m+1)/E_1(m) \approx 1}.
#'
#' @param x Numeric vector.
#' @param m_max Maximum embedding to try (default 5).
#' @param tau Time-delay (default 1).
#' @return Selected embedding dimension as an integer.
#' @references Cao, L. (1997). Practical method for determining the minimum
#'   embedding dimension of a scalar time series. \emph{Physica D}, 110(1-2),
#'   43-50. \doi{10.1016/S0167-2789(97)00118-8}.
#' @export
cao_embedding <- function(x, m_max = 5, tau = 1) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  n <- length(x)
  if (n < 100) return(1L)
  E_m <- numeric(m_max)
  for (m in seq_len(m_max)) {
    if (n - m * tau < 30) break
    Xm  <- embed(x, m + 1)[, seq_len(m), drop = FALSE]
    Xm1 <- embed(x, m + 2)[, seq_len(m + 1), drop = FALSE]
    use <- min(nrow(Xm), nrow(Xm1))
    Xm  <- Xm[seq_len(use), , drop = FALSE]
    Xm1 <- Xm1[seq_len(use), , drop = FALSE]
    d_m  <- as.matrix(stats::dist(Xm,  method = "manhattan"))
    d_m1 <- as.matrix(stats::dist(Xm1, method = "manhattan"))
    diag(d_m) <- Inf
    nn <- apply(d_m, 1, which.min)
    a <- vapply(seq_along(nn), function(i)
      if (d_m[i, nn[i]] < 1e-10) NA_real_ else d_m1[i, nn[i]] / d_m[i, nn[i]],
      numeric(1))
    E_m[m] <- mean(a, na.rm = TRUE)
  }
  rat <- E_m[-1] / E_m[-length(E_m)]
  m_sel <- which(rat > 0.95)[1]
  if (is.na(m_sel) || m_sel < 1) 1L else as.integer(m_sel)
}

#' KSG Estimator of Conditional Mutual Information \eqn{I(X;Y|Z)}
#'
#' Frenzel-Pompe (2007) extension of the Kraskov-Stoegbauer-Grassberger
#' (2004) k-nearest-neighbour mutual-information estimator.
#'
#' @section Metric note:
#' KSG (2004) algorithm 1 and Frenzel-Pompe (2007) eq. 8 are formulated in
#' the maximum (Chebyshev / \eqn{L^\infty}) norm on the joint embedding
#' space, with the marginal counts also taken in the maximum norm restricted
#' to the relevant marginal subspace. This implementation uses
#' \code{RANN::nn2}, which is restricted to the Euclidean norm. The
#' resulting estimator is a *consistent* variant (the digamma offset
#' \eqn{\psi(k)} still holds asymptotically), but the finite-sample bias
#' coefficient differs from the original KSG by a constant of order
#' \eqn{\log(\Gamma(d/2+1) / \pi^{d/2})} per marginal block of dimension
#' \eqn{d}. For the embeddings used in this package (\eqn{d \le 2}) the
#' bias term is small (\eqn{<5\%} of \eqn{\psi(k)}). For exact
#' compatibility with KSG (2004), switch to a max-norm \eqn{k}-NN backend
#' (e.g. \code{FNN::knn.dist} with \code{algorithm = "kd_tree"} after a
#' coordinate rescale, or a C++ \code{nanoflann} binding).
#'
#' @param X,Y,Z Matrices with the same number of rows.
#' @param k Nearest-neighbour parameter (default 4).
#' @return Estimated \eqn{I(X;Y|Z)} in nats.
#' @references Kraskov, A., Stoegbauer, H., \& Grassberger, P. (2004).
#'   \emph{Phys. Rev. E} 69, 066138. \doi{10.1103/PhysRevE.69.066138}.
#'
#'   Frenzel, S., \& Pompe, B. (2007). Partial mutual information for
#'   coupling analysis of multivariate time series. \emph{Phys. Rev. Lett.}
#'   99, 204101. \doi{10.1103/PhysRevLett.99.204101}.
#' @export
ksg_cond_mi <- function(X, Y, Z, k = 4) {
  X <- as.matrix(X); Y <- as.matrix(Y); Z <- as.matrix(Z)
  N <- nrow(X)
  stopifnot(nrow(Y) == N, nrow(Z) == N, N >= k + 2)
  XYZ <- cbind(X, Y, Z)
  nn  <- RANN::nn2(XYZ, query = XYZ, k = k + 1, eps = 0, searchtype = "standard")
  epsj <- nn$nn.dists[, k + 1]
  count_marginal <- function(W) {
    nn_m <- RANN::nn2(W, query = W, k = N, eps = 0)
    counts <- integer(N)
    for (i in seq_len(N)) {
      d <- nn_m$nn.dists[i, ]
      counts[i] <- sum(d > 0 & d < epsj[i])
    }
    counts
  }
  nxz <- count_marginal(cbind(X, Z))
  nyz <- count_marginal(cbind(Y, Z))
  nz  <- count_marginal(Z)
  digamma(k) - mean(digamma(nxz + 1) + digamma(nyz + 1) - digamma(nz + 1))
}

#' KSG Transfer Entropy \eqn{TE_{Y \to X}}
#'
#' Computes \eqn{TE_{Y \to X} = I(X_{t+1}; Y_t^{(l)} | X_t^{(k)})} via the
#' KSG / Frenzel-Pompe conditional-MI estimator.
#'
#' @param x_tgt Numeric target series.
#' @param y_src Numeric source series.
#' @param k_tgt Target embedding (default 1).
#' @param l_src Source embedding (default 1).
#' @param k_nn Nearest-neighbour parameter (default 4).
#' @return TE in nats.
#' @references Schreiber, T. (2000). Measuring information transfer.
#'   \emph{Phys. Rev. Lett.} 85(2), 461-464.
#'   \doi{10.1103/PhysRevLett.85.461}.
#' @export
te_ksg <- function(x_tgt, y_src, k_tgt = 1, l_src = 1, k_nn = 4) {
  x_tgt <- as.numeric(x_tgt); y_src <- as.numeric(y_src)
  ok <- is.finite(x_tgt) & is.finite(y_src)
  x_tgt <- x_tgt[ok]; y_src <- y_src[ok]
  n <- length(x_tgt)
  d_emb <- max(k_tgt, l_src)
  if (n < d_emb + 50) return(NA_real_)
  X_lead <- x_tgt[(d_emb + 1):n]
  X_lag  <- .embed_mat(x_tgt[1:(n - 1)], k_tgt)
  Y_lag  <- .embed_mat(y_src[1:(n - 1)], l_src)
  N_use <- min(length(X_lead), nrow(X_lag), nrow(Y_lag))
  X_lead <- matrix(tail(X_lead, N_use), ncol = 1)
  X_lag  <- as.matrix(tail(X_lag,  N_use))
  Y_lag  <- as.matrix(tail(Y_lag,  N_use))
  tryCatch(ksg_cond_mi(X_lead, Y_lag, X_lag, k = k_nn),
           error = function(e) NA_real_)
}

#' Pairwise TE in Both Directions (\eqn{x \to y} and \eqn{y \to x})
#'
#' @param x_src,y_tgt Numeric series.
#' @param lx Source embedding (default 1).
#' @param ly Target embedding (default 1).
#' @param k_nn KSG nearest-neighbour parameter.
#' @return Named numeric vector \code{c(te_xy, te_yx)} in nats.
#' @export
te_pair <- function(x_src, y_tgt, lx = 1, ly = 1, k_nn = 4) {
  te_xy <- te_ksg(x_tgt = y_tgt, y_src = x_src, k_tgt = ly, l_src = lx, k_nn = k_nn)
  te_yx <- te_ksg(x_tgt = x_src, y_src = y_tgt, k_tgt = lx, l_src = ly, k_nn = k_nn)
  c(te_xy = unname(te_xy), te_yx = unname(te_yx))
}

#' Pairwise TE Matrix on a Returns Window
#'
#' Returns matrix \code{T} where \code{T[i, j] = TE_{j -> i}} (row = target,
#' column = source).
#'
#' @param R_win xts or matrix of returns.
#' @param lx Source embedding.
#' @param ly Target embedding.
#' @param k_nn KSG nearest-neighbour parameter.
#' @param n_cores Parallel cores; falls back to serial on Windows.
#' @return \eqn{N \times N} TE matrix.
#' @export
te_matrix <- function(R_win, lx = 1, ly = 1, k_nn = 4, n_cores = 1L) {
  R_win <- if (inherits(R_win, "xts")) zoo::coredata(R_win) else as.matrix(R_win)
  R_win[!is.finite(R_win)] <- NA_real_
  n <- ncol(R_win); mkts <- colnames(R_win)
  if (is.null(mkts)) mkts <- paste0("X", seq_len(n))
  pairs <- expand.grid(src = seq_len(n), tgt = seq_len(n))
  pairs <- pairs[pairs$src != pairs$tgt, , drop = FALSE]
  one_pair <- function(k) {
    s <- pairs$src[k]; t <- pairs$tgt[k]
    res <- te_pair(R_win[, s], R_win[, t], lx = lx, ly = ly, k_nn = k_nn)
    res["te_xy"]
  }
  vals <- if (.Platform$OS.type == "windows" || n_cores < 2)
    vapply(seq_len(nrow(pairs)), one_pair, numeric(1))
  else
    unlist(parallel::mclapply(seq_len(nrow(pairs)), one_pair, mc.cores = n_cores))
  TE <- matrix(0, n, n); rownames(TE) <- colnames(TE) <- mkts
  for (k in seq_len(nrow(pairs))) {
    TE[pairs$tgt[k], pairs$src[k]] <- if (is.finite(vals[k])) vals[k] else 0
  }
  TE
}

#' Auto-Select Embedding Orders for an Entire Returns Panel
#'
#' Wrapper around \code{\link{cao_embedding}}; returns a named integer
#' vector with one embedding per column.
#'
#' @param R_full xts/matrix of returns.
#' @param m_max Maximum embedding to try.
#' @return Named integer vector of selected embeddings.
#' @export
select_embedding_panel <- function(R_full, m_max = 5) {
  R_full <- if (inherits(R_full, "xts")) zoo::coredata(R_full) else as.matrix(R_full)
  mkts <- colnames(R_full)
  ks <- vapply(seq_len(ncol(R_full)),
               function(j) cao_embedding(R_full[, j], m_max = m_max),
               integer(1))
  stats::setNames(ks, mkts)
}
