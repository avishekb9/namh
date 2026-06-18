#' Omega Weighting Matrix for the HWTE Construction
#'
#' Two kernels supported. The exponential form is the original NAMH choice:
#' \deqn{\omega_{ji} = \exp(-|H_j - 0.5|)\,\exp(-\lambda\,|H_j - H_i|).}
#' The Gaussian form is globally differentiable and avoids the non-smooth
#' seam along \eqn{H_j = 0.5} (recommended for sensitivity analysis).
#'
#' @param H Numeric Hurst vector (length N).
#' @param lambda Sensitivity parameter for the cross-Hurst factor.
#' @param kernel \code{"exponential"} (default) or \code{"gaussian"}.
#' @param sigma1,sigma2 Gaussian bandwidths when \code{kernel = "gaussian"}.
#' @return N x N omega matrix with \code{omega[i, j] = omega_{j -> i}}.
#' @export
omega_matrix <- function(H, lambda = 5,
                         kernel = c("exponential", "gaussian"),
                         sigma1 = 0.15, sigma2 = 0.15) {
  kernel <- match.arg(kernel)
  H <- as.numeric(H); n <- length(H)
  W <- matrix(0, n, n, dimnames = list(names(H), names(H)))
  if (kernel == "exponential") {
    for (i in seq_len(n)) for (j in seq_len(n)) {
      if (i == j) next
      W[i, j] <- exp(-abs(H[j] - 0.5)) * exp(-lambda * abs(H[j] - H[i]))
    }
  } else {
    for (i in seq_len(n)) for (j in seq_len(n)) {
      if (i == j) next
      W[i, j] <- exp(-(H[j] - 0.5)^2 / (2 * sigma1^2)) *
                 exp(-(H[j] - H[i])^2 / (2 * sigma2^2))
    }
  }
  W
}

#' Hurst-Weighted Transfer-Entropy Matrix
#'
#' Combines a TE matrix with omega weights derived from the Hurst vector.
#'
#' @param TE TE matrix.
#' @param H Hurst vector.
#' @param lambda,kernel,sigma1,sigma2 Passed to \code{\link{omega_matrix}}.
#' @return HWTE matrix with the same dimnames as \code{TE}.
#' @export
hwte_matrix <- function(TE, H, lambda = 5, kernel = "exponential",
                        sigma1 = 0.15, sigma2 = 0.15) {
  stopifnot(nrow(TE) == ncol(TE), nrow(TE) == length(H))
  W <- omega_matrix(H, lambda = lambda, kernel = kernel,
                    sigma1 = sigma1, sigma2 = sigma2)
  out <- W * TE
  dimnames(out) <- dimnames(TE)
  out
}

#' Apply an Adjacency Mask to an HWTE Matrix
#'
#' Sets non-significant entries to zero, and coerces NA to zero so that
#' downstream igraph calls do not error on sparse-coverage windows.
#'
#' @param HWTE HWTE matrix.
#' @param adj_mask Integer adjacency mask from \code{\link{fdr_adjacency}}.
#' @return Masked HWTE matrix.
#' @export
mask_hwte <- function(HWTE, adj_mask) {
  out <- HWTE * adj_mask
  out[!is.finite(out)] <- 0
  out
}

#' HWTE Sensitivity Sweep over Kernel and Lambda
#'
#' Generates HWTE matrices for every combination of kernel and lambda
#' specified.
#'
#' @param TE TE matrix.
#' @param H Hurst vector.
#' @param lambda_grid Numeric grid of lambda values.
#' @param kernel_grid Character vector of kernel names.
#' @return Nested named list: \code{out[[kernel]][[as.character(lambda)]]}.
#' @export
hwte_sensitivity_sweep <- function(TE, H, lambda_grid = c(1, 2, 5, 10),
                                   kernel_grid = c("exponential", "gaussian")) {
  out <- list()
  for (k in kernel_grid) {
    out[[k]] <- list()
    for (lam in lambda_grid) {
      out[[k]][[as.character(lam)]] <- hwte_matrix(TE, H, lambda = lam, kernel = k)
    }
  }
  out
}
