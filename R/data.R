#' Bundled G20+commodities daily-return panel
#'
#' Daily log-returns for the 24-asset NAMH universe -- 19 G20 equity
#' indices plus 5 commodity futures -- from 2001-01-03 to 2025-10-24,
#' downloaded from Yahoo Finance via the bundled \code{data-raw} script.
#'
#' \itemize{
#'   \item \strong{Equity indices}: Argentina (^MERV), UK (^FTSE),
#'     Australia (^AXJO), Brazil (^BVSP), Canada (^GSPTSE), China
#'     (000001.SS), France (^FCHI), Germany (^GDAXI), India (^BSESN),
#'     Indonesia (^JKSE), Italy (FTSEMIB.MI), Japan (^N225), Korea
#'     (^KS11), Mexico (^MXX), Russia (IMOEX.ME), Saudi Arabia
#'     (^TASI.SR), USA (^GSPC), Turkey (XU100.IS), South Africa
#'     (^J203.JO).
#'   \item \strong{Commodity futures}: Gold (GC=F), Silver (SI=F),
#'     Natural Gas (NG=F), Crude Oil (CL=F), Copper (HG=F).
#' }
#'
#' Russia (IMOEX.ME) and South Africa (^J203.JO) have partial Yahoo
#' coverage; the panel is left-padded with NA for the missing dates and
#' the v2 pipeline coerces NA HWTE entries to zero (see
#' \code{\link{mask_hwte}}).
#'
#' @format An xts of dimension approximately 5085 x 24 (log-returns).
#' @source Yahoo Finance, retrieved via \pkg{quantmod}; see
#'   \code{data-raw/namh_g20.R} in the package source.
"namh_g20"
