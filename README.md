# namh

> **Network Adaptive Market Hypothesis: Detection, Attribution, and Network-Mediated Efficiency**

[![License: GPL-3](https://img.shields.io/badge/License-GPL%203-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/)

`namh` is an R package implementing the Network Adaptive Market Hypothesis (NAMH) of Bhandari and Sahu (2026) -- a network-mediated extension of Lo's (2004) Adaptive Market Hypothesis in which market efficiency is parametrised as a network-dependent quantity that evolves with the structure of cross-market information flows.

The package contains a complete v2 empirical pipeline. Each step is implemented with the estimator the literature actually recommends; nothing rests on a heuristic where a better tool exists:

* **Stage 1 -- Hurst exponent**: Detrended Fluctuation Analysis (Peng et al., 1994), with optional GPH triangulation, block-bootstrap CIs, and a per-window ADF / KPSS stationarity audit.
* **Stage 2 -- Transfer entropy**: KSG / Frenzel-Pompe k-nearest-neighbour conditional-MI estimator (Kraskov-Stoegbauer-Grassberger, 2004) with embedding orders selected from data via Cao (1997) false-nearest-neighbours.
* **Stage 3 -- Bias correction**: IAAFT surrogates (Schreiber & Schmitz, 2000) with the Marschinski-Kantz (2002) effective-TE adjustment.
* **Stage 4 -- Edge gating**: Benjamini-Hochberg FDR control over the N(N-1) directed pairs.
* **Stage 5 -- HWTE adjacency**: Hurst-Weighted Transfer Entropy with kernel-and-lambda sensitivity sweep.
* **Stage 6 -- NAMH solve**: fixed-point E\* = (I - A)^(-1)[phi + g(Q)*1] with explicit spectral-radius rescaling for Neumann-series safety.
* **Stage 7 -- Communities**: Leiden (Traag, Waltman & van Eck, 2019) with gamma-resolution robustness sweep against the Fortunato-Barthelemy (2007) resolution limit.
* **Stage 8 -- Centrality**: canonical-form Katz (1953), eigenvector on the dominant strongly-connected component only, PageRank, and weighted-directed betweenness with explicit weight-to-distance transform.

## Installation

From source:

```r
# install.packages("remotes")
remotes::install_local("namh", build_vignettes = TRUE)
```

Or from GitHub:

```r
remotes::install_github("avishekb9/namh", build_vignettes = TRUE)
```

## Quick start

```r
library(namh)
data(namh_g20)            # bundled 5,085 x 24 log-return panel
res <- run_namh_pipeline(
  returns       = namh_g20,
  window        = 252,
  step          = 252,
  lambda        = 5,
  k_nn          = 4,
  n_surrogates  = 200,
  fdr_alpha     = 0.05,
  n_cores       = 4
)
str(res, max.level = 1)
```

For a single-window dry run (~5 minutes on 8 cores) to verify the install:

```r
res <- run_namh_pipeline(namh_g20, window_index = 1, n_surrogates = 50)
```

## Bundled data

| Object       | Description |
|---            |---           |
| `namh_g20`   | xts of daily log-returns: 5,085 days x 24 series. Russia and South Africa columns are NA before 2013 and 2012 respectively (Yahoo Finance coverage gap). |

## Vignettes

```r
vignette("methodology", package = "namh")
vignette("replication",  package = "namh")
```

## Citation

```bibtex
@misc{bhandari2026namh,
  title         = {The Network Adaptive Market Hypothesis: Detection, Attribution, and Network-Mediated Efficiency},
  author        = {Bhandari, Avishek and Sahu, Hitesh Kumar},
  year          = {2026},
  note          = {Working paper, IIT Bhubaneswar}
}

@manual{namh-rpkg,
  title   = {namh: Network Adaptive Market Hypothesis: Detection, Attribution, and Network-Mediated Efficiency},
  author  = {Bhandari, Avishek and Sahu, Hitesh Kumar},
  year    = {2026},
  note    = {R package version 0.1.0},
  url     = {https://github.com/avishekb9/namh}
}
```
