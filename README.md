# Comparing tests in generalised linear models under complex sampling

Code for comparing the null calibration of Wald, quasi-score, working likelihood ratio,
working Wald and working score tests in survey-weighted generalised linear models.
The simulations use multistage and stratified case-cohort designs.

## Layout

- `code_multistage/`: multistage survey simulations for Figures 1 and 2.
- `code_case_cohort/`: stratified case-cohort simulations for Figure 3.
- `code_examples/`: NHANES and Wilms tumour examples for Tables 3 and 4.
  The NHANES data are in `code_examples/data/nhanes.csv`.

## Running the code

Use each code directory as the R working directory. Run its numbered scripts in order.

| Directory | Scripts |
| --- | --- |
| `code_multistage/` | `01_generate_populations.R`, `02_generate_samples.R`, `03_compute_pvalues.R`, `04_generate_figures.R` |
| `code_case_cohort/` | `01_generate_samples.R`, `02_compute_pvalues.R`, `03_generate_figures.R` |
| `code_examples/` | `01_run_examples.R` |

`00_population_functions.R` contains functions sourced by the multistage population script.
The multistage simulation generates two fixed populations and draws 1,000 samples from each
at 25 and 35 design degrees of freedom. Figure 1 uses the first population; Figure 2 shows
only the Poisson results from the population with a lower Poisson mean. The case-cohort
simulation generates a new cohort and sample in each of 1,000 replicates.

Generated populations and samples go under `data/populations/` and `data/samples/` within
the relevant code directory. P-values go under `simulations/results/`, and plots under
`simulations/figures/`. These outputs are not included in the repository. The example
script prints the table p-values; the Wilms tumour data come from the `survival` package.

## Requirements

R with `pacman` installed. The simulation scripts use `pacman::p_load()` to load or install
`sampling`, `dplyr`, `hash`, `stringr`, `mvtnorm`, `scales`, `future.apply`, `MASS`, `survey`,
`tidyverse`, `progress`, `viridis`, `hrbrthemes` and `patchwork`. The examples require
`survey` and `survival`. Population generation uses five parallel workers.

## License

MIT. See `LICENSE`.
