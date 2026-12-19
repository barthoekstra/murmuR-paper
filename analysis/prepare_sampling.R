# ============================================================
# Figure 2. Match hourly radar profiles to the IBM
# ============================================================

library(murmuR)
library(data.table)
library(nanoparquet)

prepare_sampling <- function(radar, season, year) {
  file <- sprintf("%s_%d_%s.parquet", radar, year, season)
  message(file)

  # Use only the local predictors from the hourly tables. Match the speed
  # to the same observed height and hour before integrating over height.
  dt <- as.data.table(read_parquet(murmuR_path("model-data", radar, file)))
  keep <- c("datetime", "year", "height", "dens", "yday", "solar_elev",
            "solar_azim", "solar_elevation_change", grep("^rdr_", names(dt), value = TRUE))
  dt <- dt[, ..keep]
  vpts <- as.data.table(read_parquet(murmuR_path("vpts", radar, year, file),
    col_select = c("t", "height", "bin_width", "source", "dens", "ff")))
  if (radar == "nldhl") stopifnot(all(vpts$source == "dhl-recipe-v1"))
  obs <- vpts[dt, on = .(t = datetime, height), .(dens, ff, bin_width)]
  stopifnot(nrow(obs) == nrow(dt), all(obs$dens == dt$dens), all(obs$bin_width == 50),
            !anyDuplicated(dt, by = c("datetime", "height")))
  dt[, ff := obs$ff]
  # ff in m/s, 50 m layers, mtr in birds/km/h
  dt[, `:=`(vid = sum(dens * 0.05),
            mtr = sum(dens * 0.05 * ff * 3.6, na.rm = TRUE),
            mtr_low = sum(dens[height < 300] * 0.05 * ff[height < 300] * 3.6, na.rm = TRUE)),
     by = datetime]
  start <- as.POSIXct(sprintf("%d-%02d-01", year, min(months_seasons[[season]])), tz = "UTC")
  dt[, `:=`(ff = NULL, mt = mtr, interpolated = FALSE,
            night_num = as.integer(as.Date(datetime - 12 * 3600, tz = "UTC")),
            tidx_orig = 1L + as.integer(difftime(datetime, start, units = "hours")))]

  # The archive has separate summaries for flights and fallback weather.
  # The latter supplies the fixed models and the hours without arrivals.
  read_hourly <- function(type) {
    filename <- sprintf("%s-%s-%s-%d.rds", type, radar, season, year)
    x <- readRDS(murmuR_path("processed/tracks/hourly", filename))
    stopifnot(x$site == radar, x$season == season, x$year == year)
    x
  }
  flights <- read_hourly("weather")
  fixed <- read_hourly("fixed")$fixed
  hourly <- merge(fixed, flights$position, by = "tidx")
  stopifnot(identical(as.integer(hourly$tidx), seq_len(nrow(fixed))), all(dt$tidx_orig %in% hourly$tidx))

  for (sims in c(FALSE, TRUE)) {
    if (sims) {
      arrivals <- flights$dynamic
      stopifnot(all(arrivals$tidx %in% hourly$tidx), !anyDuplicated(arrivals$tidx), all(arrivals$nr_birds > 0),
                sum(arrivals$nr_birds) == flights$arrival_rows)
      hourly[, nr_birds := 0L]
      cols <- setdiff(names(arrivals), "tidx")
      hourly[arrivals$tidx, (cols) := arrivals[, cols, with = FALSE]]
    }

    # Interpolate gaps in weather on the full hourly grid before selecting nights.
    filled <- copy(hourly)
    for (col in names(filled)) {
      x <- filled[[col]]
      if (anyNA(x)) set(filled, j = col, value = approx(hourly$tidx, x, xout = hourly$tidx)$y)
    }
    final_data <- filled[dt, on = .(tidx = tidx_orig)]
    file_out <- if (sims) file else sub(".parquet", "_nosims.parquet", file, fixed = TRUE)
    write_model_data(final_data, murmuR_path("processed/model_data", radar, file_out),
                     quickrun = TRUE)
  }
}

for (radar in names(radars_named)) {
  for (season in names(months_seasons)) {
    for (year in 2017:2024) prepare_sampling(radar, season, year)
  }
}
