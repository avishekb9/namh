#' Load the NAMH 24-Asset Return Panel
#'
#' Convenience loader for the 24-asset NAMH universe (19 G20 equity indices
#' plus 5 commodity futures). Two operating modes:
#' \itemize{
#'   \item \strong{Local file} (CSV / xlsx / RDS) -- pass \code{path}.
#'   \item \strong{Yahoo Finance redownload} via \pkg{quantmod} -- pass
#'     \code{path = NULL} or \code{source = "yahoo"}.
#' }
#'
#' Note that IMOEX (Russia) and TADAWUL (Saudi Arabia) coverage on Yahoo is
#' partial after 2022; supplement from a paid source if needed.
#'
#' @param path Path to a local file, or \code{NULL}.
#' @param source Either \code{"auto"}, \code{"local"}, or \code{"yahoo"}.
#' @param start,end Date range (defaults \code{"2001-01-02"},
#'   \code{"2025-10-27"}).
#' @param drop_zero Drop zero-return rows (typically market holidays).
#' @return An xts of daily log-returns.
#' @references
#' Yahoo Finance ticker map is documented inline in this function. The set
#' matches Bhandari and Sahu (2026) (NAMH manuscript).
#' @export
load_namh_returns <- function(path   = NULL,
                              source = c("auto", "local", "yahoo"),
                              start  = "2001-01-02",
                              end    = "2025-10-27",
                              drop_zero = TRUE) {
  source <- match.arg(source)
  if (source %in% c("auto","local") && !is.null(path) && file.exists(path)) {
    message("Reading local file: ", path)
    px <- .read_local_prices(path)
  } else {
    if (source == "local") stop("source='local' but path not provided/found")
    message("Downloading from Yahoo Finance ...")
    px <- .download_yahoo(start, end)
  }
  is_returns <- mean(abs(zoo::coredata(px)), na.rm = TRUE) < 1
  ret <- if (is_returns) {
    message("  input recognised as log-returns -- skipping diff(log())")
    ret <- px
    ret[!is.finite(ret)] <- NA_real_
    if (drop_zero) ret[ret == 0] <- NA_real_
    ret
  } else .prices_to_returns(px, drop_zero = drop_zero)
  message(sprintf("Returns matrix: %d days x %d series", nrow(ret), ncol(ret)))
  ret
}

# Canonical 24-asset Yahoo Finance ticker map.
.NAMH_TICKERS <- c(
  Argentina   = "^MERV",    UK          = "^FTSE",
  Australia   = "^AXJO",    Brazil      = "^BVSP",
  Canada      = "^GSPTSE",  China       = "000001.SS",
  France      = "^FCHI",    Germany     = "^GDAXI",
  India       = "^BSESN",   Indonesia   = "^JKSE",
  Italy       = "FTSEMIB.MI", Japan     = "^N225",
  Korea       = "^KS11",    Mexico      = "^MXX",
  Russia      = "IMOEX.ME", SaudiArabia = "^TASI.SR",
  USA         = "^GSPC",    Turkey      = "XU100.IS",
  SouthAfrica = "^J203.JO",
  Gold        = "GC=F",     Silver      = "SI=F",
  NaturalGas  = "NG=F",     CrudeOil    = "CL=F",
  Copper      = "HG=F"
)

.read_local_prices <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    if (!requireNamespace("data.table", quietly = TRUE))
      stop("Install data.table for CSV input.")
    px <- data.table::fread(path)
  } else if (ext %in% c("xlsx","xls")) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("Install readxl for xlsx input.")
    px <- as.data.frame(readxl::read_excel(path))
  } else if (ext == "rds") {
    obj <- readRDS(path)
    if (inherits(obj, "xts")) return(obj)
    px <- as.data.frame(obj)
  } else stop("Unsupported extension: ", ext)
  date_col <- grep("^date$|^Date$", names(px), value = TRUE)[1]
  if (is.na(date_col)) stop("No Date column found in ", path)
  dates <- as.Date(px[[date_col]])
  px[[date_col]] <- NULL
  xts::xts(as.matrix(px), order.by = dates)
}

.download_yahoo <- function(start, end) {
  if (!requireNamespace("quantmod", quietly = TRUE))
    stop("Install quantmod to use the Yahoo Finance loader.")
  pl <- list()
  for (nm in names(.NAMH_TICKERS)) {
    tk <- .NAMH_TICKERS[nm]
    res <- tryCatch(
      quantmod::getSymbols(tk, src = "yahoo", from = start, to = end,
                           auto.assign = FALSE),
      error = function(e) { message("  fail: ", nm, " (", tk, ")"); NULL })
    if (is.null(res)) next
    cl <- res[, grep("\\.Close$", colnames(res))]
    colnames(cl) <- nm
    pl[[nm]] <- cl
  }
  Reduce(function(a, b) merge(a, b, all = TRUE), pl)
}

.prices_to_returns <- function(px, drop_zero = TRUE) {
  ret <- diff(log(px))
  ret <- ret[-1, ]
  ret[!is.finite(ret)] <- NA_real_
  if (drop_zero) ret[ret == 0] <- NA_real_
  cov <- rowSums(!is.na(ret)) / ncol(ret)
  ret[cov >= 0.5, ]
}
