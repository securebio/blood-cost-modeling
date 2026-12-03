library(ggplot2)
library(scales)
library(grid)

input_path <- "results/detectable_window_sample_access_sensitivity.tsv"
output_png <- "figures/SI_figure_2_detectable_window_sample_access.png"

if (!dir.exists("figures")) dir.create("figures")

df <- read.delim(input_path)
df$window_label <- factor(
  paste0(df$detectable_viremia_weeks, "-week"),
  levels = c("1-week", "2-week", "4-week", "12-week")
)
df$status <- ifelse(df$converged, "Converged", "Did not converge")
df$annual_cost_millions <- df$annual_cost_usd / 1e6

palette <- c(
  "1-week" = "#332288",
  "2-week" = "#AA4499",
  "4-week" = "#DDCC77",
  "12-week" = "#44AA99"
)

ref_theme <- function() {
  theme_classic(base_size = 13) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.35),
      panel.grid.minor = element_line(colour = "grey95", linewidth = 0.25),
      axis.line = element_line(colour = "grey20", linewidth = 0.6),
      axis.ticks = element_line(colour = "grey20", linewidth = 0.5),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10, colour = "grey20"),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      legend.background = element_rect(fill = alpha("white", 0.95),
                                       colour = "grey70", linewidth = 0.35),
      legend.key = element_blank(),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )
}

p_ceiling <- ggplot(
  df,
  aes(
    x = individuals_sampled_per_week,
    y = maximum_probability_from_sampling,
    colour = window_label,
    group = window_label
  )
) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey45") +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.8) +
  scale_x_log10(
    breaks = c(10000, 25000, 50000, 100000),
    labels = comma
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0.55, 1.01),
    breaks = c(0.6, 0.8, 1.0)
  ) +
  scale_colour_manual(values = palette) +
  labs(
    title = "a",
    x = "# of individuals sampled per week",
    y = "Probability of sampling a viremic donor before CI = 0.01%",
    colour = "Viremic window"
  ) +
  ref_theme() +
  theme(legend.position = c(0.78, 0.30))

p_cost <- ggplot(
  df[df$converged, ],
  aes(
    x = individuals_sampled_per_week,
    y = annual_cost_millions,
    colour = window_label,
    group = window_label
  )
) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.8) +
  scale_x_log10(
    breaks = c(10000, 25000, 50000, 100000),
    labels = comma
  ) +
  scale_y_log10(
    labels = label_dollar(suffix = "M"),
    breaks = c(5, 20, 80),
    limits = c(5, 100)
  ) +
  scale_colour_manual(values = palette) +
  guides(colour = "none") +
  labs(
    title = "b",
    x = "# of individuals sampled per week",
    y = "Annual cost ($): CI = 0.01%"
  ) +
  ref_theme()

draw_combined <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2)))
  print(p_ceiling, vp = viewport(layout.pos.row = 1, layout.pos.col = 1), newpage = FALSE)
  print(p_cost, vp = viewport(layout.pos.row = 1, layout.pos.col = 2), newpage = FALSE)
}

png(output_png, width = 10, height = 4.5, units = "in", res = 300)
draw_combined()
dev.off()
