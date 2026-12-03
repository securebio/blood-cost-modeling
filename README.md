# Blood supply sequencing cost model

Code for the cost model in:

Justen, L., Bhasin, H. et al. Leveraging the U.S. blood supply to detect emerging viral threats. medRxiv 2026.02.06.26345722 (2026) [doi:10.64898/2026.02.06.26345722](https://doi.org/10.64898/2026.02.06.26345722)

The model simulates a novel HIV-like pathogen spreading through the U.S. population,
finds the weekly sequencing depth of pooled blood samples needed to detect it before a
target cumulative incidence, and converts that into an annual cost.

## Setup

R 4.x with `readr`, `dplyr`, `tidyr`, `purrr`, `future`, `future.apply`, `progressr`,
`cli`, `ggplot2` and `scales`.

## Running

Run from the repository root. The simulations are slow; their results are committed in
`results/`, and the two `run_analysis_renewal` scripts skip simulations whose outputs
already exist.

| Script | Writes |
|---|---|
| `scripts/run_analysis_renewal.R` | simulation results for the main analysis and the 52-week sensitivity |
| `scripts/plot_figures.R` | Figure 2 and Supplementary Figure 1, `results/main_cost_breakdown.tsv` |
| `scripts/run_detectable_window_sensitivity.R` | detectable-window sensitivity tables |
| `scripts/plot_detectable_window_sensitivity.R` | Supplementary Figure 2 |
| `scripts/run_analysis_renewal_mu_range.R` | cost at the HIV shedding rate and one order of magnitude either side |

Model functions are in `scripts/functions.R`.

## Layout

| | |
|---|---|
| `data/` | HIV relative abundance in plasma from three individuals soon after infection (Piantadosi et al. 2019), the source of the shedding rate used in the scripts |
| `scripts/` | model and analysis scripts |
| `results/` | simulation outputs and cost tables |
| `figures/` | generated figures |
