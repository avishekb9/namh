#' Local Efficiency Kernel \eqn{\varphi(H)}
#'
#' Three kernels supported. The linear-absolute form is the original NAMH
#' choice; quadratic and Gaussian are robustness alternatives.
#'
#' @param H Numeric Hurst vector.
#' @param kernel \code{"linear_abs"} (default), \code{"quadratic"}, or
#'   \code{"gaussian"}.
#' @param sigma Bandwidth for the Gaussian kernel.
#' @return Numeric vector in [0, 1].
#' @export
phi_kernel <- function(H, kernel = c("linear_abs", "quadratic", "gaussian"),
                       sigma = 0.15) {
  kernel <- match.arg(kernel)
  H <- as.numeric(H)
  switch(kernel,
    linear_abs = pmax(0, 1 - 2 * abs(H - 0.5)),
    quadratic  = pmax(0, 1 - 4 * (H - 0.5)^2),
    gaussian   = exp(-(H - 0.5)^2 / (2 * sigma^2))
  )
}

#' Row-Normalise a Non-Negative Matrix
#'
#' Each row is scaled to sum to 1; rows that sum to zero are left alone.
#'
#' @param A Square non-negative matrix.
#' @return Row-normalised matrix.
#' @export
row_normalise <- function(A) {
  rs <- rowSums(A); rs[rs == 0] <- 1
  A / rs
}

#' Spectral Radius of a Square Matrix
#'
#' @param A Square numeric matrix.
#' @return The spectral radius \eqn{\rho(A)}; NA entries in \code{A} are
#'   coerced to zero before the eigen decomposition.
#' @export
spectral_radius <- function(A) {
  A[!is.finite(A)] <- 0
  ev <- tryCatch(eigen(A, only.values = TRUE)$values, error = function(e) NA)
  max(Mod(ev))
}

#' Rescale a Matrix to Guarantee \eqn{\rho(A) < 1}
#'
#' If \eqn{\rho(A)} is already strictly less than \eqn{1 - \mathrm{safety\_margin}},
#' return \code{A} unchanged; otherwise scale \code{A} by
#' \eqn{(1-\mathrm{safety\_margin})/\rho(A)} so that the Neumann series for
#' \eqn{(I - A)^{-1}} converges with margin.
#'
#' @param A Square non-negative matrix.
#' @param safety_margin Safety margin (default 0.05).
#' @return List with elements \code{A}, \code{rho_in}, \code{rho},
#'   \code{rescaled}, \code{factor}.
#' @export
rescale_for_neumann <- function(A, safety_margin = 0.05) {
  rho <- spectral_radius(A)
  if (!is.finite(rho) || rho <= (1 - safety_margin))
    return(list(A = A, rho_in = rho, rho = rho, rescaled = FALSE, factor = 1))
  fac <- (1 - safety_margin) / rho
  list(A = A * fac, rho_in = rho, rho = rho * fac, rescaled = TRUE, factor = fac)
}

#' Solve the NAMH Fixed-Point \eqn{E = \varphi + A E + g \cdot 1}
#'
#' With explicit spectral-radius safety. The "spectral" normalisation
#' rescales \code{A} by \eqn{(1 - \varepsilon)/\rho(A)} so the Leontief
#' inverse is well-defined; the "row" normalisation enforces a Leontief-type
#' row-stochastic spillover operator (Hawkins-Simon condition).
#'
#' @param A Adjacency matrix.
#' @param phi Local-efficiency vector.
#' @param g Scalar community-structure term.
#' @param normalise One of \code{"spectral"} (default), \code{"row"},
#'   \code{"none"}.
#' @param safety_margin Used only when \code{normalise = "spectral"}.
#' @return Named list with the solution \code{E}, the spectral radius
#'   actually used, and the rescaling diagnostics.
#' @references Hawkins, D., \& Simon, H. A. (1949). \emph{Econometrica}
#'   17(3/4), 245-248. \doi{10.2307/1905526}.
#' @export
solve_namh <- function(A, phi, g = 0,
                       normalise = c("spectral", "row", "none"),
                       safety_margin = 0.05) {
  normalise <- match.arg(normalise)
  A[!is.finite(A)] <- 0
  phi[!is.finite(phi)] <- 0
  n <- nrow(A)
  if (normalise == "row") {
    A_use <- row_normalise(A)
    rho_use <- spectral_radius(A_use)
    rescale_info <- list(method = "row",
                         rho_in = spectral_radius(A),
                         rho = rho_use, factor = NA_real_)
  } else if (normalise == "spectral") {
    info <- rescale_for_neumann(A, safety_margin = safety_margin)
    A_use <- info$A; rho_use <- info$rho
    rescale_info <- list(method = "spectral",
                         rho_in = info$rho_in, rho = rho_use,
                         factor = info$factor)
  } else {
    A_use <- A; rho_use <- spectral_radius(A_use)
    if (rho_use >= 1)
      warning("rho(A) = ", round(rho_use, 4),
              " >= 1; Neumann series will diverge")
    rescale_info <- list(method = "none",
                         rho_in = rho_use, rho = rho_use, factor = 1)
  }
  b <- as.numeric(phi) + g
  E <- tryCatch(solve(diag(n) - A_use, b), error = function(e) NA_real_)
  list(E = E, rho = rho_use, rescale = rescale_info, A_used = A_use)
}

#' Iterative Fixed-Point via Neumann Series
#'
#' Alternative to \code{\link{solve_namh}} for large or sparse \code{A};
#' iterates \eqn{E_{k+1} = b + A E_k} until convergence.
#'
#' @param A Adjacency matrix (already rescaled to \eqn{\rho(A) < 1}).
#' @param phi Local-efficiency vector.
#' @param g Scalar community-structure term.
#' @param max_iter Maximum iterations.
#' @param tol Convergence tolerance in the max-norm.
#' @return List with elements \code{E}, \code{iter}, \code{converged}.
#' @export
neumann_iterate <- function(A, phi, g = 0, max_iter = 1000, tol = 1e-9) {
  b <- as.numeric(phi) + g
  E <- b
  for (it in seq_len(max_iter)) {
    E_new <- b + as.numeric(A %*% E)
    if (max(abs(E_new - E)) < tol)
      return(list(E = E_new, iter = it, converged = TRUE))
    E <- E_new
  }
  list(E = E, iter = max_iter, converged = FALSE)
}
