set.seed(20261106)

source("scripts/functions.R")

hiv_mu <- 1.26e-5
cv_squared <- 0.69
total_population_size <- 3.4e8
weekly_growth_rate <- 0.0155
doubling_time <- log(2) / weekly_growth_rate
initial_infections <- 100
read_threshold <- 100
target_cumulative_incidence <- 1e-4
infectious_weeks <- 12
R0 <- calc_R0_from_doubling_time(doubling_time, infectious_weeks)
n_sims <- 250

if (!dir.exists("results")) dir.create("results")

sampling_ceiling <- function(window, individuals_sampled) {
  tracker <- create_outbreak_tracker(
    initial_infections = initial_infections,
    R0 = R0,
    max_weeks = 1000,
    growth_model = "deterministic_renewal",
    infectious_weeks = infectious_weeks
  )

  target_week <- NA_integer_
  for (week in seq_len(1000)) {
    tracker$advance_to_week(week)
    if (tracker$get_cumulative(week) / total_population_size >= target_cumulative_incidence) {
      target_week <- week
      break
    }
  }

  probability_no_shedding_donor_sampled <- 1
  for (week in seq_len(target_week)) {
    shedding_population <- tracker$get_shedding(week, window)
    probability_no_shedding_donor_sampled <-
      probability_no_shedding_donor_sampled *
      (1 - shedding_population / total_population_size)^individuals_sampled
  }

  list(
    target_week = target_week,
    sampling_ceiling = 1 - probability_no_shedding_donor_sampled
  )
}

run_one <- function(window, individuals_sampled) {
  message(sprintf(
    "Running detectable-viremia window = %s week(s), donors/week = %s",
    window,
    format(individuals_sampled, big.mark = ",")
  ))

  result <- minimize_sequencing_depth_given_detection_constraint_using_binary_search(
    target_cumulative_incidence = target_cumulative_incidence,
    target_prob = 0.95,
    R0 = R0,
    initial_infections = initial_infections,
    individuals_sampled = individuals_sampled,
    read_detection_threshold = read_threshold,
    mu = hiv_mu,
    cv_squared = cv_squared,
    number_of_weeks_shedding = window,
    infectious_weeks = infectious_weeks,
    total_population_size = total_population_size,
    prob_infected_donates = 1,
    growth_model = "deterministic_renewal",
    n_sims = n_sims
  )

  ceiling <- sampling_ceiling(window, individuals_sampled)
  depth_billion <- result$optimal_depth / 1e9
  cost_components <- calc_annual_cost_components(
    sequencing_depth_billion_reads_per_week = depth_billion,
    num_individuals_sampled_per_week = individuals_sampled
  )

  data.frame(
    detectable_viremia_weeks = window,
    target_cumulative_incidence = target_cumulative_incidence,
    individuals_sampled_per_week = individuals_sampled,
    pathogen_relative_abundance = hiv_mu,
    weekly_growth_rate = weekly_growth_rate,
    doubling_time_weeks = doubling_time,
    target_week = ceiling$target_week,
    infectious_weeks_for_renewal_model = infectious_weeks,
    R0 = R0,
    read_detection_threshold = read_threshold,
    maximum_probability_from_sampling = ceiling$sampling_ceiling,
    optimal_weekly_reads = result$optimal_depth,
    optimal_weekly_reads_billion = depth_billion,
    annual_reads = result$optimal_depth * 52,
    annual_sample_access_cost_usd = cost_components[["sample_access"]],
    annual_laboratory_processing_cost_usd = cost_components[["laboratory_processing"]],
    annual_sequencing_cost_usd = cost_components[["sequencing"]],
    annual_labor_cost_usd = cost_components[["labor"]],
    annual_data_analysis_storage_cloud_cost_usd =
      cost_components[["data_analysis_storage_cloud"]],
    annual_cost_usd = sum(cost_components),
    achieved_probability = result$final_prob,
    converged = result$converged,
    relative_error = result$relative_error,
    attempt_number = result$attempt_number
  )
}

window_results <- do.call(
  rbind,
  lapply(c(1, 2, 4, 8, 12), function(window) {
    run_one(window, individuals_sampled = 10000)
  })
)

write.table(
  window_results,
  "results/detectable_window_sensitivity.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

sample_access_grid <- expand.grid(
  detectable_viremia_weeks = c(1, 2, 4, 12),
  individuals_sampled_per_week = c(10000, 25000, 50000, 100000)
)

sample_access_results <- do.call(
  rbind,
  lapply(seq_len(nrow(sample_access_grid)), function(i) {
    window <- sample_access_grid$detectable_viremia_weeks[i]
    individuals_sampled <- sample_access_grid$individuals_sampled_per_week[i]

    if (individuals_sampled == 10000) {
      return(window_results[
        window_results$detectable_viremia_weeks == window,
      ])
    }

    run_one(
      window,
      individuals_sampled
    )
  })
)

write.table(
  sample_access_results,
  "results/detectable_window_sample_access_sensitivity.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
