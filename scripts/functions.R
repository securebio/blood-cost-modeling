library(docstring)

# =============================================================================
# SINGLE SIMULATION FUNCTIONS
# =============================================================================

calc_total_infections_between_weeks <- function(
  week_start,
  week_end,
  initial_infections,
  weekly_growth_rate
) {
  #' Analytically calculate total infections between two weeks (inclusive)
  #' @description Uses geometric series formula to efficiently compute the cumulative
  #' number of infections over a time period without iterative simulation.
  #' Handles edge case where growth rate is near zero.
  #' @param week_start Starting week (inclusive)
  #' @param week_end Ending week (inclusive)
  #' @param initial_infections Number of infected people at week 1
  #' @param weekly_growth_rate Growth rate of the pathogen (r)
  #' @return Numeric value representing total cumulative infections from week_start to week_end

  if (abs(weekly_growth_rate) < 1e-10) {
    # Handle r ≈ 0 case to avoid numerical issues
    return(initial_infections * (week_end - week_start + 1))
  }
  # Geometric series sum: a * (r^n - 1) / (r - 1)
  # where a = I₁ * exp(r*(week_start-1)) and r = exp(r)
  exp_r <- exp(weekly_growth_rate)
  n_terms <- week_end - week_start + 1
  first_term <- initial_infections * exp(weekly_growth_rate * (week_start - 1))
  series_sum <- (exp(weekly_growth_rate * n_terms) - 1) / (exp_r - 1)
  return(first_term * series_sum)
}

calc_shedding_in_week_t <- function(
  week_t,
  initial_infections,
  weekly_growth_rate,
  number_of_weeks_shedding
) {
  #' Calculate how many people are shedding viral reads at week t
  #' @description Computes the number of actively shedding individuals at a given week
  #' by summing infections from recent weeks that are still within their shedding period.
  #' @param week_t Week number during outbreak
  #' @param initial_infections Number of infected people at week 1
  #' @param weekly_growth_rate Growth rate of the pathogen
  #' @param number_of_weeks_shedding Number of weeks an infected person sheds viral reads
  #' @details People infected in weeks [t-shedding_weeks+1, t] are still shedding at week t
  #' @return Numeric value representing the number of people actively shedding at week_t

  start_week <- max(1, week_t - number_of_weeks_shedding + 1)
  end_week <- week_t

  # Use analytical formula instead of numerical summation
  calc_total_infections_between_weeks(
    start_week,
    end_week,
    initial_infections,
    weekly_growth_rate
  )
}

simulate_single_outbreak_on_weekly_basis <- function(
  weekly_growth_rate,
  initial_infections,
  individuals_sampled,
  sequencing_depth,
  read_detection_threshold,
  mu,
  cv_squared,
  number_of_weeks_shedding,
  total_population_size,
  max_weeks = 1000
) {
  #' Simulate a single outbreak on a weekly basis
  #' @description Stochastically simulates pathogen spread week-by-week until detection
  #' or maximum weeks reached. Models sampling variation using binomial distribution
  #' and sequencing variation using negative binomial distribution.
  #' @param weekly_growth_rate Growth rate of the pathogen
  #' @param initial_infections Number of infected people at week 1
  #' @param individuals_sampled Number of people sampled each week
  #' @param sequencing_depth Sequencing depth
  #' @param read_detection_threshold Number of viral reads required to detect the pathogen
  #' @param mu Infected person to relative abundance ratio calculated using the arithmetic mean from untargeted MGS data for this pathogen
  #' @param cv_squared Coefficient of Variation Squared of relative abundance from untargeted MGS data for this pathogen (using the same data as mu)
  #' @param number_of_weeks_shedding Number of weeks an infected person sheds viral reads
  #' @param total_population_size Total population size
  #' @param max_weeks Number of weeks to run simulation for before terminating if the pathogen is not detected
  #' @return List containing:
  #'   - detected: Boolean indicating if pathogen was detected
  #'   - detection_week: Week number when detected (NA if not detected)
  #'   - cumulative_incidence: Percentage of population infected by detection (NA if not detected)
  #'   - total_pathogen_reads: Total viral reads accumulated

  # Run epidemic week by week until detection
  week_t <- 1
  total_pathogen_reads <- 0
  while (
    week_t <= max_weeks && total_pathogen_reads < read_detection_threshold
  ) {
    shedding_population <- calc_shedding_in_week_t(
      week_t,
      initial_infections,
      weekly_growth_rate,
      number_of_weeks_shedding
    )
    # Cap at 1/4 population size since exponential growth slows down much earlier
    shedding_population <- min(shedding_population, total_population_size / 4)
    if (
      shedding_population > 0 && individuals_sampled < total_population_size
    ) {
      individuals_shedding_viral_reads <- rbinom(
        1,
        individuals_sampled,
        shedding_population / total_population_size
      )
      expected_viral_reads <- (individuals_shedding_viral_reads /
        individuals_sampled) *
        mu *
        sequencing_depth
      weekly_viral_reads <- rnbinom(
        1,
        size = 1 / cv_squared,
        mu = expected_viral_reads
      )
      total_pathogen_reads <- total_pathogen_reads + weekly_viral_reads
      # Detection occurred
      if (total_pathogen_reads >= read_detection_threshold) {
        # Calculate total infections from week 1 to detection week
        total_infections <- calc_total_infections_between_weeks(
          week_start = 1,
          week_end = week_t,
          initial_infections = initial_infections,
          weekly_growth_rate = weekly_growth_rate
        )
        # Return detection results with cumulative incidence as percentage (0-100 scale)
        return(list(
          detected = TRUE,
          detection_week = week_t,
          cumulative_incidence = 100 * total_infections / total_population_size, # Percentage (0-100)
          total_pathogen_reads = total_pathogen_reads
        ))
      }
    }
    week_t <- week_t + 1
  }
  # No detection within max_weeks
  return(list(
    detected = FALSE,
    detection_week = NA,
    cumulative_incidence = NA,
    total_pathogen_reads = total_pathogen_reads
  ))
}

# =============================================================================
# ANALYSIS FUNCTIONS
# =============================================================================

run_simulations_at_given_sequencing_depth <- function(
  weekly_growth_rate,
  initial_infections,
  individuals_sampled,
  sequencing_depth,
  read_detection_threshold,
  mu,
  cv_squared,
  number_of_weeks_shedding,
  total_population_size,
  n_sims
) {
  #' Simulate many outbreaks, then calculate detection probability and summary statistics
  #' @description Runs multiple stochastic simulations at a fixed sequencing depth
  #' to estimate detection probability and cumulative incidence statistics.
  #' Non-detections are treated as 100% incidence for unconditional statistics.
  #' @param weekly_growth_rate Growth rate of the pathogen
  #' @param initial_infections Number of infected people at week 1
  #' @param individuals_sampled Number of people sampled each week
  #' @param sequencing_depth Sequencing depth
  #' @param read_detection_threshold Number of viral reads required to detect the pathogen
  #' @param mu Infected person to relative abundance ratio calculated using the arithmetic mean from untargeted MGS data for this pathogen
  #' @param cv_squared Coefficient of Variation Squared of relative abundance from untargeted MGS data for this pathogen (using the same data as mu)
  #' @param number_of_weeks_shedding Number of weeks an infected person sheds viral reads
  #' @param total_population_size Total population size
  #' @param n_sims Number of simulations to run at this sequencing depth
  #' @return List containing:
  #'   - detection_rate: Proportion of simulations with successful detection
  #'   - summary_stats: List with mean, median, quartiles, min/max of incidence
  #'   - cumulative_incidences_at_detection: Vector of incidences when detected
  #'   - n_sims: Number of simulations performed

  # Run many simulations
  results <- replicate(
    n_sims,
    {
      simulate_single_outbreak_on_weekly_basis(
        weekly_growth_rate,
        initial_infections,
        individuals_sampled,
        sequencing_depth,
        read_detection_threshold,
        mu,
        cv_squared,
        number_of_weeks_shedding,
        total_population_size,
      )
    },
    simplify = FALSE
  )
  sims_with_pathogen_detection <- results[sapply(results, function(x) {
    x$detected
  })]
  # Treat non-detections as 100% incidence for unconditional statistics
  all_incidences <- sapply(results, function(x) {
    ifelse(x$detected, x$cumulative_incidence, 100)
  })
  cumulative_incidences_at_detection <- if (
    length(sims_with_pathogen_detection) > 0
  ) {
    sapply(sims_with_pathogen_detection, function(x) x$cumulative_incidence)
  } else {
    numeric(0)
  }
  summary_stats <- list(
    detection_rate = length(sims_with_pathogen_detection) / n_sims,
    mean_incidence = mean(all_incidences),
    median_incidence = median(all_incidences),
    q25_incidence = quantile(all_incidences, 0.25),
    q75_incidence = quantile(all_incidences, 0.75),
    min_incidence = min(all_incidences),
    max_incidence = max(all_incidences)
  )
  return(list(
    detection_rate = summary_stats$detection_rate,
    summary_stats = summary_stats,
    cumulative_incidences_at_detection = cumulative_incidences_at_detection,
    n_sims = n_sims
  ))
}


calc_prob_detection_before_threshold <- function(
  detection_results,
  threshold_incidence
) {
  #' Calculate probability of detecting pathogen before cumulative incidence exceeds threshold
  #' @description Computes the fraction of simulations where detection occurred
  #' before the cumulative incidence reached the specified threshold.
  #' @param detection_results Output from run_simulations_at_given_sequencing_depth containing detection data and n_sims
  #' @param threshold_incidence Cumulative incidence threshold (as percentage 0-100, e.g., 25 for 25%)
  #' @return Numeric value between 0 and 1 representing the probability of early detection

  if (detection_results$detection_rate == 0) {
    return(0)
  }
  detected_early <- sum(
    detection_results$cumulative_incidences_at_detection <= threshold_incidence
  )
  return(detected_early / detection_results$n_sims)
}

# =============================================================================
# COVERAGE CEILING HELPERS
# =============================================================================

week_at_ci <- function(
  target_ci,
  initial_infections,
  weekly_growth_rate,
  total_population_size,
  max_weeks = 10000
) {
  #' Find the week when cumulative incidence reaches target
  #' @description Iteratively searches for the first week when cumulative
  #' incidence equals or exceeds the target threshold.
  #' @param target_ci Target cumulative incidence (%)
  #' @param initial_infections Number of infected people at week 1
  #' @param weekly_growth_rate Growth rate of the pathogen
  #' @param total_population_size Total population size
  #' @param max_weeks Maximum weeks to search
  #' @return Integer week number when target is reached, or Inf if not reached within max_weeks

  t <- 1
  repeat {
    tot <- calc_total_infections_between_weeks(
      1,
      t,
      initial_infections,
      weekly_growth_rate
    )
    if (100 * tot / total_population_size >= target_ci) {
      return(t)
    }
    t <- t + 1
    if (t > max_weeks) return(Inf)
  }
}

capture_prob_until <- function(
  individuals_sampled,
  total_population_size,
  initial_infections,
  weekly_growth_rate,
  number_of_weeks_shedding,
  week_threshold_reached
) {
  #' Calculate probability of capturing at least one infected individual by week when threshold is reached
  #' @description Computes the probability of sampling at least one infected individual
  #' across all weeks up to the threshold, assuming perfect detection if sampled.
  #' Uses log-space calculations for numerical stability with small probabilities.
  #' @param individuals_sampled Number of individuals sampled per week
  #' @param total_population_size Total population size
  #' @param initial_infections Number of infected people at week 1
  #' @param weekly_growth_rate Growth rate of the pathogen
  #' @param number_of_weeks_shedding Number of weeks an infected person sheds viral reads
  #' @param week_threshold_reached Week when incidence threshold is reached
  #' @return Numeric value between 0 and 1 representing capture probability

  # Calculate in log space for numerical stability
  if (!is.finite(week_threshold_reached) || week_threshold_reached < 1) {
    return(0)
  }
  log_no_cap <- 0
  for (t in 1:week_threshold_reached) {
    S_t <- calc_shedding_in_week_t(
      t,
      initial_infections,
      weekly_growth_rate,
      number_of_weeks_shedding
    )
    p_t <- min(1, S_t / total_population_size)
    if (p_t > 0 && individuals_sampled > 0) log_no_cap <- log_no_cap + individuals_sampled * log1p(-p_t)
  }
  return(1 - exp(log_no_cap))
}

check_sampling_coverage_feasibility <- function(
  target_cumulative_incidence,
  target_prob,
  individuals_sampled,
  total_population_size,
  initial_infections,
  weekly_growth_rate,
  number_of_weeks_shedding
) {
  #' Check if detection is feasible given sampling coverage constraints
  #' @description This function evaluates whether the target detection probability
  #' can theoretically be achieved based solely on sampling coverage, regardless
  #' of sequencing depth. It calculates the maximum possible detection probability
  #' if we could perfectly detect every sampled infected individual (infinite sequencing).
  #' @param target_cumulative_incidence Target cumulative incidence threshold (%)
  #' @param target_prob Target detection probability
  #' @param individuals_sampled Number of individuals sampled per week
  #' @param total_population_size Total population size
  #' @param initial_infections Number of infected people at week 1
  #' @param weekly_growth_rate Growth rate of the pathogen
  #' @param number_of_weeks_shedding Number of weeks an infected person sheds viral reads
  #' @return List containing:
  #'   - week_threshold_reached: Week when cumulative incidence reaches target
  #'   - max_detection_prob_from_sampling: Maximum achievable detection probability
  #'   - is_sampling_coverage_insufficient: Whether sampling alone limits detection
  
  # Find the week when cumulative incidence reaches the target threshold
  week_threshold_reached <- week_at_ci(
    target_cumulative_incidence,
    initial_infections,
    weekly_growth_rate,
    total_population_size
  )
  
  # Calculate the theoretical maximum detection probability achievable
  # This assumes perfect detection of any sampled infected individual
  max_detection_prob_from_sampling <- capture_prob_until(
    individuals_sampled,
    total_population_size,
    initial_infections,
    weekly_growth_rate,
    number_of_weeks_shedding,
    week_threshold_reached
  )
  
  # Check if sampling coverage fundamentally limits our ability to achieve target
  # Add small epsilon (1e-9) for numerical stability
  is_sampling_coverage_insufficient <- (max_detection_prob_from_sampling + 1e-9) < target_prob
  
  return(list(
    week_threshold_reached = week_threshold_reached,
    max_detection_prob_from_sampling = max_detection_prob_from_sampling,
    is_sampling_coverage_insufficient = is_sampling_coverage_insufficient
  ))
}

# =============================================================================
# MAIN FUNCTION
# =============================================================================

minimize_sequencing_depth_given_detection_constraint_using_binary_search <- function(
  target_cumulative_incidence,
  target_prob,
  weekly_growth_rate,
  initial_infections,
  individuals_sampled,
  sequencing_depth,
  read_detection_threshold,
  mu,
  cv_squared,
  number_of_weeks_shedding,
  total_population_size,
  n_sims,
  depth_precision = 1e4,
  relative_error_tolerance = 0.025,
  max_attempts = 3
) {
  #' Find minimum sequencing depth to achieve target detection probability
  #' @description Using binary search, finds the minimum sequencing depth that achieves the target
  #' detection probability before the cumulative incidence threshold. Includes retry
  #' logic with relative error tolerance to handle simulation stochasticity. Will retry
  #' up to max_attempts times with increasing simulation counts to ensure convergence.
  #' First checks if the target is theoretically achievable given sampling constraints.
  #' @param target_cumulative_incidence Cumulative incidence threshold before which we want to detect the pathogen (percentage 0-100)
  #' @param target_prob Minimum probability of detecting the pathogen before cumulative incidence reaches target_cumulative_incidence (default 0.95 for 95% detection probability)
  #' @param weekly_growth_rate Growth rate of the pathogen
  #' @param initial_infections Number of infected people at week 1
  #' @param individuals_sampled Number of people sampled each week
  #' @param sequencing_depth Sequencing depth
  #' @param read_detection_threshold Number of viral reads required to detect the pathogen
  #' @param mu Infected person to relative abundance ratio calculated using the arithmetic mean from untargeted MGS data for this pathogen
  #' @param cv_squared Coefficient of Variation Squared of relative abundance from untargeted MGS data for this pathogen (using the same data as mu)
  #' @param number_of_weeks_shedding Number of weeks an infected person sheds viral reads
  #' @param total_population_size Total population size
  #' @param n_sims Number of simulations to run at this sequencing depth
  #' @param relative_error_tolerance Relative error tolerance for accepting final probability (default 0.025 for ±2.5%)
  #' @param max_attempts Maximum number of attempts to achieve target probability within tolerance (default 3)
  #' @return List containing:
  #'   - optimal_depth: Minimum sequencing depth required
  #'   - final_prob: Achieved detection probability
  #'   - final_results: Full simulation results at optimal depth
  #'   - attempt_number: Which attempt succeeded (or max if not converged)
  #'   - relative_error: Final relative error from target
  #'   - converged: Boolean indicating if target was achieved within tolerance
  #'   - achieved_probs: Vector of probabilities from each attempt
  #'   - max_detection_prob_from_sampling: Theoretical maximum detection probability
  #'   - is_sampling_coverage_insufficient: Boolean indicating if sampling limits detection
  #'   - week_threshold_reached: Week when incidence threshold is reached

  # Check if the target detection probability is theoretically achievable given sampling constraints
  # This determines if we're fundamentally limited by how many people we sample, regardless of sequencing depth
  feasibility <- check_sampling_coverage_feasibility(
    target_cumulative_incidence,
    target_prob,
    individuals_sampled,
    total_population_size,
    initial_infections,
    weekly_growth_rate,
    number_of_weeks_shedding
  )
  
  week_threshold_reached <- feasibility$week_threshold_reached
  max_detection_prob_from_sampling <- feasibility$max_detection_prob_from_sampling
  is_sampling_coverage_insufficient <- feasibility$is_sampling_coverage_insufficient

  # Store achieved probabilities for error message if needed
  achieved_probs <- numeric(max_attempts)
  for (attempt in 1:max_attempts) {
    # Increase simulations on retry for better accuracy
    current_n_sims <- n_sims * (2^(attempt - 1))
    # Run binary search
    binary_search_lower_bound <- 1e4 # Start with very low depth
    binary_search_upper_bound <- 1e12 # Maximum reasonable depth
    curr_seq_depth <- NULL # Initialize outside loop to maintain scope
    while (
      binary_search_upper_bound - binary_search_lower_bound > depth_precision
    ) {
      curr_seq_depth <- round(
        (binary_search_lower_bound + binary_search_upper_bound) / 2
      )
      # Run simulations at this depth
      results <- run_simulations_at_given_sequencing_depth(
        weekly_growth_rate,
        initial_infections,
        individuals_sampled,
        curr_seq_depth,
        read_detection_threshold,
        mu,
        cv_squared,
        number_of_weeks_shedding,
        total_population_size,
        current_n_sims
      )
      p_detect <- calc_prob_detection_before_threshold(
        results,
        target_cumulative_incidence
      )
      if (p_detect >= target_prob) {
        binary_search_upper_bound <- curr_seq_depth # Can use less sequencing
      } else {
        binary_search_lower_bound <- curr_seq_depth # Need more sequencing
      }
    }
    # Run final simulation at selected depth to confirm
    final_results <- run_simulations_at_given_sequencing_depth(
      weekly_growth_rate,
      initial_infections,
      individuals_sampled,
      curr_seq_depth,
      read_detection_threshold,
      mu,
      cv_squared,
      number_of_weeks_shedding,
      total_population_size,
      current_n_sims * 2
    )
    final_p_detect <- calc_prob_detection_before_threshold(
      final_results,
      target_cumulative_incidence
    )
    achieved_probs[attempt] <- final_p_detect
    # Check if within tolerance
    relative_error <- abs(final_p_detect - target_prob) / target_prob
    if (relative_error <= relative_error_tolerance) {
      return(list(
        optimal_depth = curr_seq_depth,
        final_prob = final_p_detect,
        final_results = final_results,
        attempt_number = attempt,
        relative_error = relative_error,
        converged = TRUE,
        achieved_probs = achieved_probs[1:attempt],
        max_detection_prob_from_sampling = max_detection_prob_from_sampling,
        is_sampling_coverage_insufficient = is_sampling_coverage_insufficient,
        week_threshold_reached = week_threshold_reached
      ))
    }
  }
  # Return best result even if not converged
  # Use the last attempt's results as the best we could achieve
  return(list(
    optimal_depth = curr_seq_depth,
    final_prob = final_p_detect,
    final_results = final_results,
    attempt_number = max_attempts,
    relative_error = relative_error,
    converged = FALSE,
    achieved_probs = achieved_probs,
    max_detection_prob_from_sampling = max_detection_prob_from_sampling,
    is_sampling_coverage_insufficient = is_sampling_coverage_insufficient,
    week_threshold_reached = week_threshold_reached
  ))
}

# =============================================================================
# COST FUNCTIONS
# =============================================================================

calc_weekly_operational_cost <- function(
  num_individuals_sampled_per_week,
  sequencing_depth_billion_reads_per_week,
  cost_per_individual_sample,
  cost_sample_processing_per_week,
  cost_per_billion_reads_sequencing,
  cost_per_billion_reads_data_processing
) {
  #' Calculate weekly operational costs
  #' @description Computes total weekly cost including sampling, processing, sequencing,
  #' and data processing components.
  #' @param num_individuals_sampled_per_week Number of individuals sampled each week
  #' @param sequencing_depth_billion_reads_per_week Total sequencing depth per week (in billions of reads)
  #' @param cost_per_individual_sample Cost to acquire one individual sample (unit cost)
  #' @param cost_sample_processing_per_week Fixed weekly cost for sample processing
  #' @param cost_per_billion_reads_sequencing Unit cost per billion reads of sequencing
  #' @param cost_per_billion_reads_data_processing Unit cost per billion reads of data processing
  #' @return Numeric value representing total weekly operational cost

  return(
    (cost_per_individual_sample * num_individuals_sampled_per_week) +
      cost_sample_processing_per_week +
      sequencing_depth_billion_reads_per_week *
        (cost_per_billion_reads_sequencing +
          cost_per_billion_reads_data_processing)
  )
}

calc_storage_unit_cost <- function(
  sequencing_depth_billion_reads_per_week,
  cost_per_billion_reads_storage_per_week
) {
  #' Calculate cost to store one week's data for one week
  #' @description Computes the storage cost for maintaining one week's worth of
  #' sequencing data for a one-week period.
  #' @param sequencing_depth_billion_reads_per_week Weekly sequencing depth (in billions of reads)
  #' @param cost_per_billion_reads_storage_per_week Unit cost to store one billion reads for one week
  #' @return Numeric value representing storage cost for one week's data for one week

  return(
    sequencing_depth_billion_reads_per_week *
      cost_per_billion_reads_storage_per_week
  )
}

calc_cumulative_storage_cost <- function(
  cost_to_store_one_week_data_for_one_week,
  num_weeks_in_period
) {
  #' Calculate cumulative storage cost over the year
  #' @description Computes total storage cost accounting for accumulating data over time.
  #' Uses arithmetic series sum since each week's data must be stored for remaining weeks.
  #' @param cost_to_store_one_week_data_for_one_week Cost to store one week's worth of data for one week
  #' @param num_weeks_in_period Number of weeks in the period
  #' @return Numeric value representing total cumulative storage cost

  # Sum of arithmetic series
  total_storage_weeks <- num_weeks_in_period * (num_weeks_in_period + 1) / 2
  return(cost_to_store_one_week_data_for_one_week * total_storage_weeks)
}

calc_total_cost_per_year <- function(
  sequencing_depth_billion_reads_per_week,
  cost_per_billion_reads_sequencing,
  cost_sample_processing_per_week,
  cost_per_individual_sample,
  num_individuals_sampled_per_week,
  cost_per_billion_reads_data_processing,
  cost_per_billion_reads_storage_per_week,
  annual_labor_cost
) {
  #' Calculate the total cost per year of pathogen surveillance
  #' @description Computes comprehensive annual cost including operational costs
  #' (sampling, sequencing, processing), cumulative storage costs, and labor.
  #' @param sequencing_depth_billion_reads_per_week Weekly sequencing depth (in billions of reads)
  #' @param cost_per_billion_reads_sequencing Unit cost per billion reads of sequencing
  #' @param cost_sample_processing_per_week Fixed weekly cost for sample processing
  #' @param cost_per_individual_sample Unit cost to acquire one individual sample
  #' @param num_individuals_sampled_per_week Number of individuals sampled each week
  #' @param cost_per_billion_reads_data_processing Unit cost per billion reads of data processing
  #' @param cost_per_billion_reads_storage_per_week Unit cost to store one billion reads for one week
  #' @param annual_labor_cost Total annual labor cost
  #' @return Numeric value representing total annual surveillance cost

  cost_weekly_ops <- calc_weekly_operational_cost(
    num_individuals_sampled_per_week = num_individuals_sampled_per_week,
    sequencing_depth_billion_reads_per_week = sequencing_depth_billion_reads_per_week,
    cost_per_individual_sample = cost_per_individual_sample,
    cost_sample_processing_per_week = cost_sample_processing_per_week,
    cost_per_billion_reads_sequencing = cost_per_billion_reads_sequencing,
    cost_per_billion_reads_data_processing = cost_per_billion_reads_data_processing
  )
  cost_storage_unit <- calc_storage_unit_cost(
    sequencing_depth_billion_reads_per_week = sequencing_depth_billion_reads_per_week,
    cost_per_billion_reads_storage_per_week = cost_per_billion_reads_storage_per_week
  )
  cumulative_storage <- calc_cumulative_storage_cost(
    cost_to_store_one_week_data_for_one_week = cost_storage_unit,
    num_weeks_in_period = 52
  )
  cost_annual <- (cost_weekly_ops * 52) + cumulative_storage + annual_labor_cost
  return(cost_annual)
}
