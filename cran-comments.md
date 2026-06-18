## Test environments
* local: Linux Ubuntu 22.04, R 4.1.2
* win-builder: R-devel, R-release
* GitHub Actions: ubuntu-latest, macos-latest, windows-latest
  (R-release, R-devel, R-oldrel-1)

## R CMD check results
0 errors | 0 warnings | 1 note (NEW submission)

## Reverse dependencies
None -- first release.

## Notes
* The bundled `namh_g20` dataset contains daily log-returns for 24 assets
  (19 G20 equity indices + 5 commodity futures) covering 2001-01-03 to
  2025-10-24, sourced from Yahoo Finance via the regeneration script in
  `data-raw/namh_g20.R`. Russia and South Africa have partial coverage
  pre-2013/2012 due to Yahoo data-feed gaps; the pipeline coerces missing
  HWTE entries to zero before community detection / centrality.
* Exported pipeline functions that use `parallel::mclapply` default to
  `n_cores = 2L` per CRAN policy; users may raise this for production runs.
  On Windows the implementation falls back to single-threaded `lapply`.
* `\donttest{}` examples are used where end-to-end pipeline calls or KSG
  estimation on long windows exceed the CRAN-example time budget.
