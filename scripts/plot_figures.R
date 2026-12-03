library(ggplot2)
library(scales)
library(grid)

source("scripts/functions.R")

hiv_mu <- 1.26e-5
palette <- c("#4077AB", "#EF6677", "#1F8942", "#CCBB44")

if (!dir.exists("figures")) dir.create("figures")

ref_theme <- function() {
  theme_classic(base_size = 13) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.35),
      panel.grid.minor = element_line(colour = "grey95", linewidth = 0.25),
      axis.line = element_line(colour = "grey20", linewidth = 0.6),
      axis.ticks = element_line(colour = "grey20", linewidth = 0.5),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10, colour = "grey20"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(face = "bold", hjust = 0, size = 20,
                                margin = margin(b = -2)),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      legend.background = element_rect(fill = alpha("white", 0.95),
                                       colour = "grey70", linewidth = 0.35),
      legend.key = element_blank(),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )
}

prob_labels <- function(values) {
  do.call(expression, lapply(values, function(v) {
    if (abs(v - 1) < 1e-9) {
      quote(1)
    } else {
      denom <- 1 / v
      denom <- if (abs(denom - round(denom)) < 1e-6) {
        as.integer(round(denom))
      } else {
        round(denom, 2)
      }
      bquote(scriptstyle(""^1 * "/" * ""[.(denom)]))
    }
  }))
}

add_costs <- function(df) {
  df$annual_cost <- mapply(
    function(depth, sampled) {
      calc_total_cost_per_year_pooled(
        sequencing_depth_billion_reads_per_week = depth / 1e9,
        num_individuals_sampled_per_week = sampled
      )
    },
    df$optimal_depth,
    df$individuals_sampled
  )
  df
}

build_four_panel_plot <- function(input_tsv, output_png) {
  df <- read.delim(input_tsv)
  df <- add_costs(df)

  n_values <- sort(unique(df$individuals_sampled))
  n_labels <- comma(n_values)
  n_palette <- palette[seq_along(n_values)]
  names(n_palette) <- n_labels

  ci_breaks <- c(1e-5, 5e-5, 1e-4, 5e-4, 1e-3)
  ci_labels <- percent(ci_breaks, accuracy = 0.001)

  panel_ab <- df[
    abs(df$mu - hiv_mu) < 1e-7 &
      df$prob_infected_donates == 1 &
      df$converged,
  ]
  panel_ab$individuals_sampled <- factor(
    panel_ab$individuals_sampled,
    levels = n_values,
    labels = n_labels
  )

  p_a <- ggplot(
    panel_ab,
    aes(
      x = target_cumulative_incidence,
      y = optimal_depth,
      colour = individuals_sampled,
      group = individuals_sampled
    )
  ) +
    geom_line(linewidth = 0.95) +
    geom_point(size = 2.8) +
    scale_x_log10(breaks = ci_breaks, labels = ci_labels,
                  expand = expansion(mult = c(0.02, 0.03))) +
    scale_y_log10(labels = label_log(base = 10), breaks = 10^(9:12),
                  limits = c(7e8, 1.3e12),
                  expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = n_palette, labels = n_labels, drop = FALSE) +
    labs(title = "a", x = "Cumulative incidence",
         y = "Weekly sequencing depth", colour = "# of individuals") +
    ref_theme() +
    theme(legend.position = c(0.73, 0.80))

  p_b <- ggplot(
    panel_ab,
    aes(
      x = target_cumulative_incidence,
      y = annual_cost,
      colour = individuals_sampled,
      group = individuals_sampled
    )
  ) +
    geom_line(linewidth = 0.95) +
    geom_point(size = 2.8) +
    scale_x_log10(breaks = ci_breaks, labels = ci_labels,
                  expand = expansion(mult = c(0.02, 0.03))) +
    scale_y_log10(labels = label_log(base = 10), breaks = 10^(6:8),
                  limits = c(8e5, 1.2e8),
                  expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = n_palette, labels = n_labels, drop = FALSE) +
    labs(title = "b", x = "Cumulative incidence",
         y = "Annual cost ($)", colour = "# of individuals") +
    ref_theme() +
    theme(legend.position = "none")

  ci_target <- 1e-4
  panel_c <- df[
    df$target_cumulative_incidence == ci_target &
      abs(df$mu - hiv_mu) < 1e-7 &
      df$converged,
  ]
  panel_c$individuals_sampled <- factor(
    panel_c$individuals_sampled,
    levels = n_values,
    labels = n_labels
  )
  p_breaks <- sort(unique(panel_c$prob_infected_donates))

  p_c <- ggplot(
    panel_c,
    aes(
      x = prob_infected_donates,
      y = optimal_depth,
      colour = individuals_sampled,
      group = individuals_sampled
    )
  ) +
    geom_line(linewidth = 0.95) +
    geom_point(size = 2.8) +
    scale_x_continuous(breaks = p_breaks, labels = prob_labels(p_breaks),
                       expand = expansion(mult = c(0.02, 0.03))) +
    scale_y_log10(labels = label_log(base = 10), breaks = 10^(9:12),
                  limits = c(7e8, 1.3e12),
                  expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = n_palette, labels = n_labels, drop = FALSE) +
    labs(title = "c",
         x = "Chance of infected individual donating
relative to uninfected individual",
         y = sprintf("Weekly sequencing depth: CI = %s",
                     percent_format(accuracy = 0.01)(ci_target)),
         colour = "# of individuals") +
    ref_theme() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 15))

  panel_d <- df[
    df$target_cumulative_incidence == ci_target &
      df$prob_infected_donates == 1 &
      df$converged &
      df$individuals_sampled != 2000,
  ]
  panel_d$parameterization <- ifelse(
    abs(panel_d$mu - hiv_mu) < 1e-7,
    "HIV estimate",
    "Simulated"
  )
  panel_d$individuals_sampled <- factor(
    panel_d$individuals_sampled,
    levels = n_values,
    labels = n_labels
  )

  p_d <- ggplot(
    panel_d,
    aes(
      x = mu,
      y = annual_cost,
      colour = individuals_sampled,
      group = individuals_sampled
    )
  ) +
    geom_line(linewidth = 0.95, show.legend = FALSE) +
    geom_point(aes(shape = parameterization), size = 2.8) +
    scale_shape_manual(values = c("HIV estimate" = 16, "Simulated" = 15),
                       guide = guide_legend(override.aes = list(colour = "black", size = 3.0))) +
    scale_colour_manual(values = n_palette, labels = n_labels, drop = FALSE) +
    scale_x_log10(labels = label_log(base = 10), breaks = 10^(-6:-3),
                  limits = c(8e-7, 1.2e-3),
                  expand = expansion(mult = c(0.01, 0.03))) +
    scale_y_log10(labels = label_log(base = 10), breaks = 10^(6:8),
                  limits = c(8e5, 1.2e8),
                  expand = expansion(mult = c(0, 0.02))) +
    labs(title = "d", x = "RA of target pathogen",
         y = sprintf("Annual cost ($): CI = %s",
                     percent_format(accuracy = 0.01)(ci_target)),
         shape = "Parameterization") +
    ref_theme() +
    theme(legend.position = c(0.76, 0.84)) +
    guides(colour = "none")

  draw_four_panel <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, 2)))
    print(p_a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1), newpage = FALSE)
    print(p_b, vp = viewport(layout.pos.row = 1, layout.pos.col = 2), newpage = FALSE)
    print(p_c, vp = viewport(layout.pos.row = 2, layout.pos.col = 1), newpage = FALSE)
    print(p_d, vp = viewport(layout.pos.row = 2, layout.pos.col = 2), newpage = FALSE)
  }

  png(output_png, width = 10, height = 7.5, units = "in", res = 300)
  draw_four_panel()
  dev.off()

  invisible(df)
}

main_df <- build_four_panel_plot(
  "results/summarized_simulation_results_renewal_probdonates.tsv",
  "figures/main_figure_2_cost_model.png"
)

build_four_panel_plot(
  "results/summarized_simulation_results_renewal_probdonates_52wkSensitivity.tsv",
  "figures/SI_figure_1_52week_sensitivity.png"
)

baseline <- main_df[
  abs(main_df$mu - hiv_mu) < 1e-7 &
    main_df$individuals_sampled == 10000 &
    main_df$target_cumulative_incidence == 1e-4 &
    main_df$prob_infected_donates == 1 &
    main_df$converged,
]

components <- calc_annual_cost_components(
  sequencing_depth_billion_reads_per_week = baseline$optimal_depth / 1e9,
  num_individuals_sampled_per_week = 10000
)
cost_table <- data.frame(
  Component = c(
    "Sample access",
    "Laboratory processing",
    "Sequencing",
    "Labor",
    "Data analysis, storage, and cloud infrastructure"
  ),
  Annual_Cost = as.numeric(components)
)
cost_table$Percentage <- cost_table$Annual_Cost / sum(cost_table$Annual_Cost) * 100
cost_table <- rbind(
  cost_table,
  data.frame(
    Component = "Total",
    Annual_Cost = sum(cost_table$Annual_Cost),
    Percentage = 100
  )
)

write.table(
  cost_table,
  "results/main_cost_breakdown.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
