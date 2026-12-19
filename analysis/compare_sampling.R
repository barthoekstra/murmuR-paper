library(murmuR)
library(dplyr)
library(tidyr)

read_sampling_scores <- function() {
  path <- getOption("murmuR.output_path", getOption("murmuR.data_path"))
  methods <- c("radar", "static_stopover", "static_stopover_enroute", "dynamic")
  scores <- Sys.glob(file.path(path, "models/sampling_benchmarks/sampling_benchmark_tweedie_nl*.RDS")) %>%
    lapply(readRDS) %>%
    bind_rows() %>%
    filter(radar %in% names(radars_named), season %in% names(months_seasons),
           sampling %in% methods, year %in% 2017:2024, seed %in% 1:5, layer %in% c("full", "low"))

  # 2 radars x 2 seasons x 4 methods x 8 years x 5 seeds, scored twice
  stopifnot(nrow(scores) == 1280,
            !anyDuplicated(select(scores, radar, season, sampling, year, seed, layer)))

  scores %>%
    select(radar, season, sampling, year, seed, layer, regr.rmse, regr.rsq,
           regr.peaknights, regr.peakhours, regr.propmigrtt, regr.rbo) %>%
    mutate(regr.propmigrtt = 100 * regr.propmigrtt) %>%
    pivot_longer(starts_with("regr."), names_to = "metric", values_to = "score")
}

# Two-sided test. Swap the methods for an entire year at once.
paired_test <- function(x) {
  stopifnot(length(x) == 8, all(is.finite(x)))
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(x))))
  mean(abs(signs %*% x) >= abs(sum(x)) - 1e-12)
}

compare_sampling <- function(scores) {
  results <- scores %>%
    rename(site = radar) %>%
    pivot_wider(names_from = sampling, values_from = score) %>%
    pivot_longer(c(radar, static_stopover, static_stopover_enroute),
                 names_to = "comparison", values_to = "other") %>%
    group_by(layer, metric, comparison, year) %>%
    summarise(difference = mean(dynamic - other), .groups = "drop_last") %>%
    summarise(p = paired_test(difference),
              years_higher = sum(difference > 0),
              difference = mean(difference), .groups = "drop") %>%
    group_by(layer, metric) %>%
    mutate(p_holm = p.adjust(p, method = "holm")) %>%
    ungroup()

  # Also adjust across the three conservation metrics and both height ranges.
  i <- results$metric %in% c("regr.peaknights", "regr.peakhours", "regr.propmigrtt")
  results$p_holm_all <- NA_real_
  results$p_holm_all[i] <- p.adjust(results$p[i], method = "holm")
  results
}
