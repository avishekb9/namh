#' Z-score Standardisation
#'
#' Returns the z-score of a numeric vector, robust to NAs and zero-variance
#' input.
#'
#' @param x Numeric vector.
#' @return Numeric vector of the same length as \code{x} with mean zero and
#'   unit standard deviation; returns a zero vector if the input has no
#'   finite variation.
#' @examples
#' zscore(rnorm(100))
#' @export
zscore <- function(x) {
  x <- as.numeric(x)
  m <- mean(x, na.rm = TRUE); s <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(s) || s < 1e-12) return(rep(0, length(x)))
  (x - m) / s
}

#' Build a Lagged Vector with Leading NAs
#'
#' @param x Numeric vector.
#' @param lg Positive integer lag.
#' @return Numeric vector of the same length as \code{x}.
#' @examples
#' build_lag(1:10, 3)
#' @export
build_lag <- function(x, lg) {
  c(rep(NA_real_, lg), x[seq_len(length(x) - lg)])
}

#' Subset Returns and Channel Panels by Date Range
#'
#' @param returns_xts An xts object of daily returns indexed by Date.
#' @param channels_df A data.frame with a \code{Date} column matching
#'   \code{zoo::index(returns_xts)}, or \code{NULL} if no channels are used.
#' @param period_dates A character or Date vector of length 2
#'   \code{c(start, end)}.
#' @return A list with elements \code{R} (xts subset) and \code{C}
#'   (data.frame subset, or \code{NULL}).
#' @export
period_subset <- function(returns_xts, channels_df, period_dates) {
  d1 <- as.Date(period_dates[1]); d2 <- as.Date(period_dates[2])
  idx <- which(zoo::index(returns_xts) >= d1 & zoo::index(returns_xts) <= d2)
  list(
    R = returns_xts[idx, , drop = FALSE],
    C = if (is.null(channels_df)) NULL
        else channels_df[idx, , drop = FALSE]
  )
}

#' Internal Null-Coalescing Helper
#'
#' Returns \code{a} if non-\code{NULL}, otherwise \code{b}. Provided here to
#' avoid sprinkling the same one-liner across modules.
#'
#' @keywords internal
#' @noRd
`%||%` <- function(a, b) if (is.null(a)) b else a

# Silence R CMD check NSE warnings from ggplot2 / tidyr column references in
# vignettes.
utils::globalVariables(c("Period", "value", "variable"))
