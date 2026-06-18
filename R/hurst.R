#' Detrended Fluctuation Analysis on One Time Series
#'
#' Single-window DFA-\eqn{\ell} estimator following Peng et al. (1994).
#'
#' @param x Numeric vector of returns.
#' @param order Polynomial detrending order: 1 (linear) by default; 2
#'   (quadratic) is recommended in the presence of regime breaks
#'   (Kantelhardt et al., 2001).
#' @param s_min Minimum scale (default 10).
#' @param s_max Maximum scale; defaults to \code{floor(length(x)/4)}.
#' @param n_scales Number of log-spaced scales between \code{s_min} and
#'   \code{s_max}.
#' @return Named numeric vector \code{c(H, slope_se, F_R2)}.
#' @references Peng, C.-K. et al. (1994), \emph{Phys. Rev. E} 49(2), 1685-1689.
#'   \doi{10.1103/PhysRevE.49.1685}.
#'
#' Hu, K. et al. (2001), \emph{Phys. Rev. E} 64, 011114.
#'   \doi{10.1103/PhysRevE.64.011114}.
#' @examples
#' x <- cumsum(rnorm(500))
#' dfa_hurst_window(diff(x))
#' @export
dfa_hurst_window <- function(x, order = 1, s_min = 10, s_max = NULL,
                             n_scales = 20) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (length(x) < 4 * s_min) return(c(H = NA_real_, slope_se = NA_real_,
                                      F_R2 = NA_real_))
  if (is.null(s_max)) s_max <- floor(length(x) / 4)
  s_seq <- unique(round(exp(seq(log(s_min), log(s_max), length.out = n_scales))))
  Y <- cumsum(x - mean(x))
  F_s <- numeric(length(s_seq))
  for (i in seq_along(s_seq)) {
    s <- s_seq[i]
    n_seg <- floor(length(Y) / s)
    Ys <- Y[seq_len(n_seg * s)]
    segs <- matrix(Ys, nrow = s, ncol = n_seg)
    rs <- vapply(seq_len(n_seg), function(j) {
      seg <- segs[, j]; t_idx <- seq_along(seg)
      X <- stats::poly(t_idx, degree = order, raw = TRUE)
      fit <- stats::lm.fit(cbind(1, X), seg)
      sqrt(mean(fit$residuals^2))
    }, numeric(1))
    F_s[i] <- sqrt(mean(rs^2))
  }
  ok <- is.finite(F_s) & F_s > 0
  if (sum(ok) < 4) return(c(H = NA_real_, slope_se = NA_real_, F_R2 = NA_real_))
  fit <- stats::lm(log(F_s[ok]) ~ log(s_seq[ok]))
  H  <- unname(stats::coef(fit)[2])
  se <- unname(summary(fit)$coefficients[2, "Std. Error"])
  r2 <- summary(fit)$r.squared
  c(H = H, slope_se = se, F_R2 = r2)
}

#' Rolling-Window Hurst Estimation
#'
#' Apply \code{\link{dfa_hurst_window}} on a rolling window of fixed length
#' and optionally an ADF/KPSS stationarity audit per window.
#'
#' @param x Numeric vector of returns.
#' @param window Window length in observations (default 252 = one trading year).
#' @param step Step size between successive windows (default 21).
#' @param order DFA polynomial order.
#' @param s_min,s_max,n_scales See \code{\link{dfa_hurst_window}}.
#' @param stationarity_audit Run ADF and KPSS tests per window.
#' @return A data.frame with one row per rolling window.
#' @references Hu, K. et al. (2001) on finite-sample variance.
#' @export
rolling_hurst <- function(x, window = 252, step = 21, order = 1,
                          s_min = 10, s_max = NULL, n_scales = 20,
                          stationarity_audit = TRUE) {
  x <- as.numeric(x); n <- length(x)
  # Guard against window-longer-than-series: return an empty results frame
  # rather than letting seq.int(1, n - window + 1, ...) throw on a negative
  # 'to' argument.
  if (n < window) {
    return(data.frame(
      start_idx = integer(0), end_idx = integer(0),
      H = numeric(0), H_se = numeric(0), F_R2 = numeric(0),
      adf_p = numeric(0), kpss_p = numeric(0)
    ))
  }
  starts <- seq.int(1, n - window + 1, by = step)
  out <- data.frame(
    start_idx = starts,
    end_idx   = starts + window - 1,
    H         = NA_real_,
    H_se      = NA_real_,
    F_R2      = NA_real_,
    adf_p     = NA_real_,
    kpss_p    = NA_real_
  )
  for (i in seq_along(starts)) {
    w <- x[starts[i]:(starts[i] + window - 1)]
    w <- w[is.finite(w)]
    if (length(w) < 0.8 * window) next
    h <- dfa_hurst_window(w, order = order, s_min = s_min,
                          s_max = if (is.null(s_max)) floor(length(w) * 0.25) else s_max,
                          n_scales = n_scales)
    out$H[i]     <- h["H"]
    out$H_se[i]  <- h["slope_se"]
    out$F_R2[i]  <- h["F_R2"]
    if (stationarity_audit) {
      out$adf_p[i]  <- tryCatch(tseries::adf.test(w, alternative = "stationary")$p.value,
                                error = function(e) NA_real_, warning = function(w) NA_real_)
      out$kpss_p[i] <- tryCatch(tseries::kpss.test(w, null = "Level")$p.value,
                                error = function(e) NA_real_, warning = function(w) NA_real_)
    }
  }
  out
}

#' Block-Bootstrap Standard Error for One Window of Hurst Estimates
#'
#' Resample-with-replacement block-bootstrap quantification of estimator
#' variability on a finite window.
#'
#' @param x Numeric vector of returns.
#' @param order DFA polynomial order.
#' @param B Number of bootstrap replicates.
#' @param block_len Block length (default \code{floor(sqrt(length(x)))}).
#' @param s_min,n_scales See \code{\link{dfa_hurst_window}}.
#' @return Named numeric vector \code{c(H_mean, H_sd, H_q025, H_q975)}.
#' @export
hurst_block_bootstrap <- function(x, order = 1, B = 200, block_len = NULL,
                                  s_min = 10, n_scales = 20) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  n <- length(x)
  if (is.null(block_len)) block_len <- max(10, floor(sqrt(n)))
  starts <- seq_len(n - block_len + 1)
  res <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample(starts, ceiling(n / block_len), replace = TRUE)
    xb  <- unlist(lapply(idx, function(s) x[s:(s + block_len - 1)]))[1:n]
    h <- dfa_hurst_window(xb, order = order, s_min = s_min,
                          s_max = floor(n * 0.25), n_scales = n_scales)
    res[b] <- h["H"]
  }
  c(H_mean = mean(res, na.rm = TRUE), H_sd = stats::sd(res, na.rm = TRUE),
    H_q025 = unname(stats::quantile(res, 0.025, na.rm = TRUE)),
    H_q975 = unname(stats::quantile(res, 0.975, na.rm = TRUE)))
}

#' Geweke-Porter-Hudak Hurst Estimator (via fracdiff)
#'
#' Triangulation alternative to DFA: estimates the long-memory parameter
#' \eqn{d} by Geweke and Porter-Hudak (1983) and converts to
#' \eqn{H = d + 0.5}.
#'
#' @param x Numeric vector.
#' @param bandexp Bandwidth exponent (default 0.5).
#' @return Numeric estimate of \eqn{H}, or NA if the fit fails.
#' @references Geweke, J., \& Porter-Hudak, S. (1983). \emph{J. Time Series
#'   Analysis} 4(4), 221-238. \doi{10.1111/j.1467-9892.1983.tb00371.x}.
#' @export
gph_hurst <- function(x, bandexp = 0.5) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (length(x) < 100) return(NA_real_)
  fit <- tryCatch(fracdiff::fdGPH(x, bandw.exp = bandexp),
                  error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  unname(fit$d + 0.5)
}

#' Estimate the Hurst Panel for Multiple Series
#'
#' @param returns_xts An xts/matrix of returns (rows = time, cols = series).
#' @param window,step,order See \code{\link{rolling_hurst}}.
#' @param ... Passed to \code{\link{rolling_hurst}}.
#' @return Named list with one rolling-window data.frame per series.
#' @export
estimate_hurst_panel <- function(returns_xts, window = 252, step = 21,
                                 order = 1, ...) {
  R <- if (inherits(returns_xts, "xts")) zoo::coredata(returns_xts) else as.matrix(returns_xts)
  mkts <- colnames(R); if (is.null(mkts)) mkts <- paste0("X", seq_len(ncol(R)))
  dates <- if (inherits(returns_xts, "xts")) zoo::index(returns_xts) else seq_len(nrow(R))
  panel <- vector("list", ncol(R)); names(panel) <- mkts
  for (j in seq_len(ncol(R))) {
    h <- rolling_hurst(R[, j], window = window, step = step, order = order, ...)
    h$date_start <- dates[h$start_idx]
    h$date_end   <- dates[h$end_idx]
    panel[[j]] <- h
  }
  panel
}
