#' Run the End-to-End NAMH Pipeline
#'
#' Orchestrator that runs the v2 pipeline -- KSG transfer entropy, IAAFT
#' surrogate bias correction, Benjamini-Hochberg FDR edge gating, HWTE
#' weighting, spectral-radius-safe NAMH solve, Leiden community detection,
#' and the full centrality suite -- over a rolling-window returns panel.
#'
#' @param returns An xts of daily returns indexed by date, OR a character
#'   path to a CSV/xlsx/RDS file readable by \code{\link{load_namh_returns}}.
#' @param window Window length in trading days (default 252).
#' @param step Step size between successive windows (default 252).
#' @param scale Reserved for future MODWT-detail extension; not used in v2.
#' @param tau Reserved for future quantile extension; not used in v2.
#' @param lambda HWTE sensitivity parameter (default 5).
#' @param kernel_phi One of \code{"linear_abs"}, \code{"quadratic"},
#'   \code{"gaussian"}.
#' @param kernel_omega One of \code{"exponential"}, \code{"gaussian"}.
#' @param k_nn KSG nearest-neighbour parameter (default 4).
#' @param n_surrogates IAAFT surrogates per pair (default 200).
#' @param fdr_alpha Benjamini-Hochberg level (default 0.05).
#' @param dfa_order DFA detrending order (default 1).
#' @param normalise_method \code{"spectral"} (default), \code{"row"}, or
#'   \code{"none"} for the network solve.
#' @param safety_margin Spectral safety margin (default 0.05).
#' @param resolution_grid Leiden gamma sweep grid.
#' @param n_cores Parallel cores (default 2; raise for production).
#' @param window_index Optional integer to run only one window (debugging).
#' @param save Logical: save the result to disk.
#' @param out_dir Output directory.
#' @return A list with elements \code{config}, \code{hurst_panel},
#'   \code{embedding}, and \code{windows}.
#' @export
run_namh_pipeline <- function(returns,
                              window = 252L,
                              step = 252L,
                              scale = NULL,
                              tau = NULL,
                              lambda = 5,
                              kernel_phi   = c("linear_abs", "quadratic", "gaussian"),
                              kernel_omega = c("exponential", "gaussian"),
                              k_nn = 4L,
                              n_surrogates = 200L,
                              fdr_alpha = 0.05,
                              dfa_order = 1L,
                              normalise_method = c("spectral", "row", "none"),
                              safety_margin = 0.05,
                              resolution_grid = c(0.5, 1.0, 1.5, 2.0),
                              n_cores = 2L,
                              window_index = NULL,
                              save = FALSE,
                              out_dir = tempdir()) {
  kernel_phi       <- match.arg(kernel_phi)
  kernel_omega     <- match.arg(kernel_omega)
  normalise_method <- match.arg(normalise_method)

  R_xts <- if (is.character(returns)) load_namh_returns(returns) else returns
  if (!inherits(R_xts, "xts"))
    stop("`returns` must be an xts or a path to a file readable by load_namh_returns().")

  message("NAMH v2 pipeline: window=", window, "  step=", step,
          "  estimator=KSG  surrogates=", n_surrogates,
          "  FDR alpha=", fdr_alpha)

  in_sample <- R_xts[seq_len(min(window, nrow(R_xts))), ]
  emb <- select_embedding_panel(in_sample, m_max = 5)
  lx <- as.integer(stats::median(emb)); ly <- lx
  message("Auto-selected embedding (Cao 1997, median across series): ",
          lx, " -> using lx=ly=", lx)

  hurst_panel <- estimate_hurst_panel(R_xts, window = window, step = step,
                                      order = dfa_order)
  starts <- hurst_panel[[1]]$start_idx
  if (!is.null(window_index)) starts <- starts[window_index]

  results <- vector("list", length(starts))
  names(results) <- as.character(starts)
  for (k in seq_along(starts)) {
    s0 <- starts[k]; s1 <- s0 + window - 1
    if (s1 > nrow(R_xts)) next
    R_win <- R_xts[s0:s1, ]
    H_vec <- vapply(seq_along(hurst_panel), function(j) {
      h <- hurst_panel[[j]]; v <- h$H[h$start_idx == s0]
      if (length(v) != 1) NA_real_ else v
    }, numeric(1))
    # Guard against NA / non-finite H from short or pathological windows.
    # Replace with the asymptotic Brownian / random-walk benchmark H = 0.5
    # so the downstream phi-kernel and omega-kernel weights are well-defined.
    H_vec[!is.finite(H_vec)] <- 0.5
    H_vec <- pmin(pmax(H_vec, 0), 1)
    names(H_vec) <- colnames(R_xts)

    TE_raw <- te_matrix(R_win, lx = lx, ly = ly, k_nn = k_nn,
                        n_cores = n_cores)
    bc <- correct_te_matrix(TE_raw, R_win, B = n_surrogates,
                            lx = lx, ly = ly, n_cores = n_cores)
    adj <- fdr_adjacency(bc$TE_eff, bc$TE_p, alpha = fdr_alpha)
    HWTE <- hwte_matrix(bc$TE_eff, H_vec, lambda = lambda,
                        kernel = kernel_omega)
    HWTE <- mask_hwte(HWTE, adj)

    phi <- phi_kernel(H_vec, kernel = kernel_phi)
    sol <- solve_namh(HWTE, phi, g = 0,
                      normalise = normalise_method,
                      safety_margin = safety_margin)
    g <- build_graph_from_hwte(HWTE)
    comm <- tryCatch(leiden_resolution_sweep(g, resolution_grid),
                     error = function(e) NULL)
    cents <- all_centralities(HWTE, weight_distance = "log")

    results[[k]] <- list(
      window  = list(start = zoo::index(R_xts)[s0],
                     end   = zoo::index(R_xts)[s1]),
      H       = H_vec,
      TE_raw  = TE_raw, TE_eff = bc$TE_eff, TE_p = bc$TE_p,
      adj_FDR = adj,
      fdr_info = fdr_summary(bc$TE_p, alpha = fdr_alpha),
      HWTE    = HWTE,
      phi     = phi,
      solve   = sol,
      comm    = comm,
      cent    = cents,
      rho_HWTE_pre_rescale  = sol$rescale$rho_in,
      rho_HWTE_post_rescale = sol$rescale$rho
    )
  }

  out <- list(
    config = list(window = window, step = step, lambda = lambda,
                  kernel_phi = kernel_phi, kernel_omega = kernel_omega,
                  k_nn = k_nn, n_surrogates = n_surrogates,
                  fdr_alpha = fdr_alpha, dfa_order = dfa_order,
                  normalise = normalise_method,
                  safety_margin = safety_margin,
                  resolution_grid = resolution_grid),
    hurst_panel = hurst_panel, embedding = emb, windows = results
  )
  if (save) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    out_file <- file.path(out_dir,
                          sprintf("namh_results_w%d_%s.rds",
                                  window, format(Sys.Date())))
    saveRDS(out, out_file)
    message("Saved to: ", out_file)
  }
  invisible(out)
}
