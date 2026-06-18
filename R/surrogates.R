#' Iterative Amplitude-Adjusted Fourier Transform Surrogate
#'
#' Generates one IAAFT surrogate of a univariate series, preserving both the
#' empirical marginal distribution and the linear autocorrelation structure.
#'
#' @param x Numeric vector.
#' @param max_iter Maximum iterations (default 200).
#' @param tol Relative-error tolerance for convergence (default 1e-6).
#' @return A surrogate vector of the same length as \code{x}.
#' @references Schreiber, T., \& Schmitz, A. (2000). Surrogate time series.
#'   \emph{Physica D}, 142(3-4), 346-382.
#'   \doi{10.1016/S0167-2789(00)00043-9}.
#' @export
iaaft_surrogate <- function(x, max_iter = 200, tol = 1e-6) {
  x <- as.numeric(x); n <- length(x)
  if (any(!is.finite(x))) {
    okmask <- is.finite(x); xc <- x[okmask]
    s <- iaaft_surrogate(xc, max_iter = max_iter, tol = tol)
    out <- rep(NA_real_, n); out[okmask] <- s
    return(out)
  }
  amp_sorted <- sort(x)
  amp_target <- Mod(stats::fft(x))
  y <- sample(x)
  prev_err <- NA_real_
  for (it in seq_len(max_iter)) {
    Y <- stats::fft(y)
    Y_new <- amp_target * exp(1i * Arg(Y))
    y <- Re(stats::fft(Y_new, inverse = TRUE) / n)
    rk <- rank(y, ties.method = "first")
    y <- amp_sorted[rk]
    err <- sum((Mod(stats::fft(y)) - amp_target)^2)
    if (!is.na(prev_err) && is.finite(err) &&
        abs(prev_err - err) / max(prev_err, 1e-12) < tol) break
    prev_err <- err
  }
  y
}

#' Surrogate Distribution of TE for One Directed Pair
#'
#' Generates B IAAFT surrogates of the source series and recomputes TE
#' against the unchanged target. Used for both Marschinski-Kantz (2002)
#' bias correction and surrogate-based p-values.
#'
#' @param x_src,y_tgt Numeric source and target.
#' @param B Number of surrogates.
#' @param lx,ly Embedding parameters passed through to \code{\link{te_pair}}.
#' @param te_fun Optional custom TE function with signature
#'   \code{function(x_src, y_tgt) -> scalar TE} in nats. Defaults to the
#'   KSG TE in this package.
#' @return Numeric vector of length \code{B}.
#' @export
surrogate_te_distribution <- function(x_src, y_tgt, B = 200,
                                      lx = 1, ly = 1, te_fun = NULL) {
  if (is.null(te_fun))
    te_fun <- function(a, b) te_pair(a, b, lx = lx, ly = ly)["te_xy"]
  out <- numeric(B)
  for (b in seq_len(B)) {
    xs <- iaaft_surrogate(x_src)
    out[b] <- te_fun(xs, y_tgt)
  }
  out
}

#' Effective Transfer Entropy (Marschinski-Kantz Bias Correction)
#'
#' \eqn{TE_{\mathrm{eff}} = \hat{TE} - \overline{TE_{\mathrm{surr}}}}.
#'
#' @param te_hat Empirical TE estimate.
#' @param te_surr Vector of surrogate TE estimates.
#' @return Bias-corrected TE.
#' @references Marschinski, R., \& Kantz, H. (2002). Analysing the
#'   information flow between financial time series. \emph{Eur. Phys. J. B}
#'   30(2), 275-281. \doi{10.1140/epjb/e2002-00379-2}.
#' @export
effective_te <- function(te_hat, te_surr) {
  if (!length(te_surr) || all(!is.finite(te_surr))) return(NA_real_)
  te_hat - mean(te_surr, na.rm = TRUE)
}

#' Right-Tailed Surrogate p-Value for One Pair
#'
#' \eqn{p = (\#\{TE_{\mathrm{surr}} \geq \hat{TE}\} + 1)/(B + 1)}.
#'
#' @param te_hat Empirical TE estimate.
#' @param te_surr Vector of surrogate estimates.
#' @return p-value in (0, 1].
#' @export
surrogate_pvalue <- function(te_hat, te_surr) {
  te_surr <- te_surr[is.finite(te_surr)]
  if (!length(te_surr) || !is.finite(te_hat)) return(NA_real_)
  (sum(te_surr >= te_hat) + 1) / (length(te_surr) + 1)
}

#' Bias-Corrected TE Matrix with Surrogate p-Values
#'
#' Applies IAAFT-based bias correction and computes a surrogate p-value for
#' every directed pair of an \eqn{N \times N} TE matrix.
#'
#' @param TE_raw Raw TE matrix from \code{\link{te_matrix}}.
#' @param R_win Underlying returns window.
#' @param B Number of surrogates per pair (default 200).
#' @param lx,ly Embeddings (default 1).
#' @param n_cores Parallel cores.
#' @param te_fun Optional custom TE function (see
#'   \code{\link{surrogate_te_distribution}}).
#' @return List with elements \code{TE_eff} and \code{TE_p}.
#' @export
correct_te_matrix <- function(TE_raw, R_win, B = 200, lx = 1, ly = 1,
                              n_cores = 1L, te_fun = NULL) {
  R_win <- if (inherits(R_win, "xts")) zoo::coredata(R_win) else as.matrix(R_win)
  n <- ncol(R_win); mkts <- colnames(R_win)
  if (is.null(mkts)) mkts <- paste0("X", seq_len(n))
  TE_eff <- TE_raw; TE_eff[, ] <- 0
  TE_p   <- matrix(1, n, n, dimnames = dimnames(TE_raw))
  pairs <- expand.grid(src = seq_len(n), tgt = seq_len(n))
  pairs <- pairs[pairs$src != pairs$tgt, , drop = FALSE]
  one_pair <- function(k) {
    s <- pairs$src[k]; t <- pairs$tgt[k]
    surr <- surrogate_te_distribution(R_win[, s], R_win[, t], B = B,
                                      lx = lx, ly = ly, te_fun = te_fun)
    c(eff = effective_te(TE_raw[t, s], surr),
      pv  = surrogate_pvalue(TE_raw[t, s], surr))
  }
  res <- if (.Platform$OS.type == "windows" || n_cores < 2)
    lapply(seq_len(nrow(pairs)), one_pair)
  else
    parallel::mclapply(seq_len(nrow(pairs)), one_pair, mc.cores = n_cores)
  for (k in seq_len(nrow(pairs))) {
    TE_eff[pairs$tgt[k], pairs$src[k]] <- res[[k]]["eff"]
    TE_p  [pairs$tgt[k], pairs$src[k]] <- res[[k]]["pv"]
  }
  list(TE_eff = TE_eff, TE_p = TE_p)
}
