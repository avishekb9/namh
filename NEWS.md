# namh 0.1.0 (2026-05-13)

* First release.
* Implements the Network Adaptive Market Hypothesis empirical pipeline:
  rolling-window Detrended Fluctuation Analysis for the Hurst exponent,
  the Kraskov-Stoegbauer-Grassberger nearest-neighbour estimator of
  transfer entropy, IAAFT surrogates for Marschinski-Kantz effective-TE
  bias correction, Benjamini-Hochberg FDR edge gating, Hurst-Weighted
  Transfer Entropy adjacency, NAMH fixed-point solve with explicit
  spectral-radius safety, Leiden community detection with gamma-resolution
  robustness, and canonical-form Katz / eigenvector / PageRank /
  betweenness centrality measures.
* Bundled dataset `namh_g20`: 24-asset daily log-returns panel (19 G20
  equity indices + 5 commodity futures), 2001-01-03 to 2025-10-24
  (5,085 days).
