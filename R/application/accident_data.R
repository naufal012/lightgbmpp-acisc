# =============================================================
# Road-accident data on the Nganjuk network, as a reusable loader
# =============================================================
#
# Same preprocessing as sections 1-4 of application_poisson.R / _logistic.R
# (which stay untouched as the 12 Jul provenance copies), but with repository paths
# and without fitting anything. Returns a "dataset" list consumed by validate.R:
#
#   X           lpp of accidents (dataall.csv + accident_2022..2025.xlsx)
#   L           the linnet
#   features    covariates the models use (as in run_models_LPP)
#   covariates  function(coords_df with x, y, seg, tp) -> data.frame of covariates
#   scale       divisor applied to quadrature weights before fitting ('single' type:
#               the smaller side of the bounding box, as in run_models_LPP)
#
# Data file names in this repository differ from the originals:
#   "LOKASI LAKA THN <year>.xlsx" -> data/accident/accident_<year>.xlsx

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(openxlsx); library(sp)
  library(spatstat); library(spatstat.linnet); library(lubridate)
})

#' include_dataall: dataall.csv stores longitude/latitude in DEGREES, but the
#'   application scripts treat them as projected coordinates (x = Long * 0.1), so all
#'   1945 of its events fall outside the network and lpp() drops them with a
#'   warning. Table 6 is therefore fitted to the 2022-2025 events only (4077).
#'   FALSE (default) reproduces that; TRUE projects them to UTM 49 like the yearly
#'   files and adds them.
load_accident_data <- function(repo = getwd(), years = 2022:2025, include_dataall = FALSE) {
  dd <- file.path(repo, "data/accident")
  L <- readRDS(file.path(dd, "nganjuk_linnet_rescaled.rds"))

  to_utm <- function(df, lon, lat) {
    coordinates(df) <- c(lon, lat)
    proj4string(df) <- CRS("+proj=longlat +datum=WGS84")
    0.1 * spTransform(df, CRS("+proj=utm +zone=49 ellps=WGS84"))@coords
  }

  # --- events from dataall.csv ---
  ev_all <- NULL
  if (include_dataall) {
    dataall <- read_delim(file.path(dd, "dataall.csv"), delim = ";",
                          locale = locale(decimal_mark = "."), show_col_types = FALSE)
    dataall <- as.data.frame(dataall[!is.na(dataall$Long) & !is.na(dataall$Lat), c("Long", "Lat")])
    xy <- to_utm(dataall, "Long", "Lat")
    ev_all <- data.frame(x = xy[, 1], y = xy[, 2])
  }

  # --- events from the yearly files (WGS84 -> UTM 49, x0.1) ---
  ev_years <- lapply(years, function(yr) {
    raw <- openxlsx::read.xlsx(file.path(dd, sprintf("accident_%d.xlsx", yr)))
    d <- data.frame(Lat = as.numeric(raw[["Koordinat.GPS.-.Lintang"]]),
                    Long = as.numeric(raw[["Koordinat.GPS.-.Bujur"]]))
    d <- d[!is.na(d$Lat) & !is.na(d$Long), ]
    xy <- to_utm(d, "Long", "Lat")
    data.frame(x = xy[, 1], y = xy[, 2])
  })
  ev <- bind_rows(ev_all, bind_rows(ev_years))
  W <- as.owin(L)
  inside <- inside.owin(ev$x, ev$y, W)
  if (any(!inside)) cat(sprintf("--- %d of %d events lie outside the network window and are dropped ---\n",
                                sum(!inside), nrow(ev)))
  X <- lpp(ev[inside, ], L)

  # --- covariates ---
  tl <- read.csv(file.path(dd, "trafficlights.csv"), sep = ";")
  f_tl <- distfun.lpp(lpp(to_utm(tl, "Long", "Lat"), L))
  lm <- marks(L$lines)
  yesno <- function(v) factor(ifelse(v == 1, "Ada", ifelse(v == 0, "Tidak ada", as.character(v))),
                              levels = c("Tidak ada", "Ada"))
  lm$Kerb_R <- yesno(lm$Kerb_R); lm$Kerb_L <- yesno(lm$Kerb_L)
  lm$Jenis_Jalan <- factor(lm$Jenis_Jalan, levels = c("Jalan Lokal", "Jalan Kolektor", "Jalan Arteri"))

  # The original wraps each mark in linfun(function(x,y,seg,tp) z[seg]); indexing by
  # seg directly is the same thing.
  covariates <- function(co) {
    data.frame(Jarak_Lampu = f_tl(co$x, co$y, co$seg, co$tp),
               Jenis_Jalan = lm$Jenis_Jalan[co$seg],
               n_Lajur = lm$n_Lajur[co$seg], n_Jalur = lm$n_Jalur[co$seg],
               Kerb_R = lm$Kerb_R[co$seg], Kerb_L = lm$Kerb_L[co$seg])
  }

  fr <- Frame(L)
  list(name = "accident", X = X, L = L,
       features = c("n_Lajur", "n_Jalur", "Jarak_Lampu"),
       covariates = covariates,
       scale = min(diff(fr$xrange), diff(fr$yrange)))
}

#' R1.5b: how often two binary covariates are both non-zero at the quadrature
#' points. EFB may bundle two features only if this rate is <= max_conflict_rate
#' (0.1 in our runs), so this says whether the two curb indicators could share a
#' bundle.
efb_conflict_rate <- function(a, b, zero = c(0, "Tidak ada")) {
  nz <- function(v) !(as.character(v) %in% as.character(zero)) & !is.na(v)
  mean(nz(a) & nz(b))
}
