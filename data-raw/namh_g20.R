# ----------------------------------------------------------------------------
# Regenerate the bundled namh_g20 returns panel.
# Requires: quantmod (for Yahoo Finance download).
# ----------------------------------------------------------------------------
library(namh)
library(quantmod)

returns <- load_namh_returns(
  path   = NULL,
  source = "yahoo",
  start  = "2001-01-02",
  end    = "2025-10-27"
)

namh_g20 <- returns
usethis::use_data(namh_g20, overwrite = TRUE, compress = "xz")
