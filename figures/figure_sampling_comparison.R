library(murmuR)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggdist)
library(ggh4x)

source("analysis/compare_sampling.R")
scores <- read_sampling_scores()
out_dir <- file.path(getOption("murmuR.output_path", getOption("murmuR.data_path")),
                     "models/plots/sampling_benchmark")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(compare_sampling(scores), file.path(out_dir, "comparisons.csv"), row.names = FALSE)

df <- scores %>%
  mutate(
    radar_human = case_when(
      radar == "nlhrw" ~ "Herwijnen",
      radar == "nldhl" ~ "Den Helder"
    ),
    season_human = str_to_sentence(season),
    sampling_human = case_when(
      sampling == "radar" ~ "Radar only",
      sampling == "static_stopover" ~ "+ Fix. Stopover",
      sampling == "static_stopover_enroute" ~ "+ Fix. Stopover + Fix. En-route",
      sampling == "dynamic" ~ "+ Dyn. Stopover + Dyn. En-route"
    ),
    sampling_human_short = case_when(
      sampling == "radar" ~ "R",
      sampling == "static_stopover" ~ "+Fix. S",
      sampling == "static_stopover_enroute" ~ "+Fix. S+E",
      sampling == "dynamic" ~ "+Dyn. S+E"
    ),
    radar_human = factor(radar_human, levels = c("Den Helder", "Herwijnen")),
    season_human = factor(season_human, levels = c("Spring", "Autumn")),
    sampling_human = factor(sampling_human, levels = c(
      "+ Dyn. Stopover + Dyn. En-route",
      "+ Fix. Stopover + Fix. En-route",
      "+ Fix. Stopover",
      "Radar only"
    )),
    sampling_human_short = factor(sampling_human_short, levels = c(
      "+Dyn. S+E", "+Fix. S+E", "+Fix. S", "R"
    )),
  ) %>%
  mutate(
    metric = case_when(
      metric == "regr.rmse" ~ "RMSE",
      metric == "regr.rsq" ~ "R2",
      metric == "regr.peaknights" ~ "Peak nights (of 10)",
      metric == "regr.peakhours" ~ "Peak hours (of 100)",
      metric == "regr.propmigrtt" ~ "Traffic ratio (%)",
      metric == "regr.rbo" ~ "RBO (of 100)"
    ),
    metric = factor(metric, levels = unique(metric))
  )
stopifnot(all(is.finite(df$score)))

# Compute best-performing model per radar × season × metric
best_df <- df %>%
  group_by(layer, radar_human, season_human, metric, sampling_human, sampling_human_short) %>%
  summarise(mean_score = mean(score, na.rm = TRUE), .groups = "drop") %>%
  group_by(layer, radar_human, season_human, metric) %>%
  filter(mean_score == if (first(metric) == "RMSE") min(mean_score) else max(mean_score))

# Plot
sampling_plot <- function(df, best_df, title) {
  ggplot(df, aes(y = sampling_human_short, x = score, color = sampling_human)) +
    stat_pointinterval(point_interval = "mean_qi", .width = c(0.66, 0.95)) +
    geom_point(data = best_df,
               aes(y = sampling_human_short, x = mean_score),
               color = "white", size = 1, inherit.aes = FALSE) +
    ggsci::scale_color_observable(name = NULL) +
    facet_grid2(
      vars(radar_human, season_human),
      vars(metric),
      strip = strip_nested(bleed = TRUE),
      scales = "free",
      labeller = labeller(metric = function(x) ifelse(x == "R2", "R²", ifelse(x == "RMSE", "RMSE (birds/km³)", x)))
    ) +
    labs(title = title, x = "Score",
         y = "Environmental sampling") +
    theme_bw(base_size = 14) +
    theme(plot.title.position = "plot",
          legend.key.size = unit(1, "cm")) +
    guides(color = guide_legend(position = "top", direction = "horizontal", reverse = TRUE))
}

for (h in c("low", "full")) {
  title <- if (h == "low") "Below 300 m" else "Full profile"
  name <- if (h == "low") "benchmark-low" else "benchmark"
  data <- filter(df, layer == h)
  best <- filter(best_df, layer == h)

  ggsave(file.path(out_dir, paste0(name, ".pdf")),
         plot = sampling_plot(filter(data, metric != "RBO (of 100)"),
                              filter(best, metric != "RBO (of 100)"), title),
         width = 12, height = 8, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, "-rbo.pdf")),
         plot = sampling_plot(data, best, title),
         width = 14, height = 8, device = cairo_pdf)
}
