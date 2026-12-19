# ============================================================
# Figure 2. Leave one year out during selection and fitting
# ============================================================

library(murmuR)
library(data.table)
library(mlr3)
library(mlr3extralearners)

# --- Select predictors on a balanced sample of the training years ----
select_sampling_features <- function(task, train, n = 150000L) {
  if (length(task$feature_names) <= 50L) return(task$feature_names)

  groups <- split(train, task$data(rows = train, cols = "year")$year)
  set.seed(42L, kind = "Mersenne-Twister")
  seeds <- sample.int(.Machine$integer.max, length(groups))
  rows <- lapply(seq_along(groups), function(i) {
    set.seed(seeds[i])
    ids <- groups[[i]]
    ids[sort(sample.int(length(ids), min(length(ids), ceiling(n / length(groups)))))]
  })

  # DuckDB draws a random temporary table name. Keep that draw out of the CV split.
  dt <- withr::with_preserve_seed(
    task$data(rows = unlist(rows), cols = c(task$feature_names, "dens", "year"))
  )
  dt[, year := factor(year)]
  fs_task <- as_task_regr(dt, target = "dens")
  fs_task$set_col_roles("year", roles = "group")

  learner <- lrn("regr.lightgbm", objective = "tweedie", num_iterations = 100L,
                 num_threads = 1L, verbose = -1L, seed = 42L,
                 deterministic = TRUE, force_row_wise = TRUE)
  instance <- run_rfe(fs_task, learner, keep_models = FALSE)

  # Sum importance over the ten lowest RMSEs. Always retain height.
  archive <- as.data.table(instance$archive)
  best <- head(order(archive$regr.rmse), 10)
  gain <- unlist(archive$importance[best])
  total <- tapply(gain, names(gain), sum)
  features <- names(total)[order(-total, names(total))]
  head(unique(c("height", features)), 50)
}

# Score the same predictions over the full profile and below 300 m.
score_sampling <- function(pred, task) {
  measures <- c("regr.rmse", "regr.rsq", "regr.peaknights", "regr.peakhours",
                "regr.propmigrtt", "regr.rbo")
  full <- pred$score(msrs(measures), task = task)

  heights <- task$data(rows = pred$row_ids, cols = "height")$height
  low <- pred$clone(deep = TRUE)
  low$filter(pred$row_ids[heights < 300])
  # mtr is already integrated over height, so filtering alone is insufficient.
  measures[measures == "regr.propmigrtt"] <- "regr.propmiglowaltrtt"
  below <- low$score(msrs(measures), task = task)
  names(below) <- names(full)
  rbind(as.data.table(as.list(full))[, layer := "full"],
        as.data.table(as.list(below))[, layer := "low"])
}

# --- Fit all five seeds to the full seven training years --------------
benchmark_sampling_year <- function(year, radar, season, sampling, data_path = getOption("murmuR.data_path")) {
  options(murmuR.data_path = data_path)
  task <- create_task(radar, season, sampling = sampling, dataset = "hourly")
  years <- task$data(cols = "year")$year
  stopifnot(setequal(years, 2017:2024), year %in% years)
  train <- task$row_ids[years != year]
  test  <- task$row_ids[years == year]
  features <- select_sampling_features(task, train)
  task$select(features)

  scores <- lapply(1:5, function(seed) {
    learner <- lrn("regr.lightgbm", objective = "tweedie", num_iterations = 100L,
                   num_threads = 1L, verbose = -1L, seed = seed,
                   id = paste0("lgbm_twdie_", sampling))
    set.seed(42L)
    learner$train(task, row_ids = train)
    pred <- learner$predict(task, row_ids = test)

    score <- score_sampling(pred, task)
    score[, `:=`(radar = radar, season = season, sampling = sampling, year = year,
                seed = seed, learner_id = learner$id, features = list(features))]
    score
  })
  rbindlist(scores)
}

# --- Sampling benchmark ---------------------------------------------
run_sampling_benchmarks <- function(
    env_sampling = c("dynamic", "static_stopover_enroute", "static_stopover", "radar"),
    out_path = murmuR_path) {
  dir.create(out_path("models/sampling_benchmarks"), recursive = TRUE, showWarnings = FALSE)

  for (radar in names(radars_named)) {
    for (season in names(months_seasons)) {
      for (sampling in env_sampling) {
        file_out <- sprintf(
          out_path("models/sampling_benchmarks/sampling_benchmark_tweedie_%s_%s_%s.RDS"),
          radar, season, sampling
        )

        bmr_score <- future.apply::future_lapply(
          2017:2024, benchmark_sampling_year, radar = radar, season = season,
          sampling = sampling, data_path = getOption("murmuR.data_path"),
          future.seed = TRUE, future.packages = c("murmuR", "data.table", "mlr3")
        )
        saveRDS(rbindlist(bmr_score), file_out)
      }
    }
  }
}
