# Comparing tests in generalised linear models under complex sampling

Code for comparing the null calibration of Wald, quasi-score, working likelihood ratio,
working Wald, and working score tests (plus Hotelling-adjusted Wald sensitivity checks)
in survey-weighted generalised linear models. All three working tests use
`lrt.approximation = "saddlepoint"` in the `survey` package.

## Layout

- `code_multistage/`: multistage survey simulations (`00`–`06`).
- `code_case_cohort/`: stratified case-cohort simulations (`00`–`04`).
- `code_examples/`: NHANES and Wilms' tumour examples (`01_run_examples.R`, data in `code_examples/data/nhanes.csv`).

## Directory Structure

Each simulation directory follows the same `data/` and `simulations/` layout:

- `data/True/`: finite populations (`popu1.RData`, `popu2.RData` in `code_multistage/`).
- `data/params/`: saved generation parameters (`population_params.RData`).
- `data/Sample/<scenario>/`: drawn replicate samples (`0001.RData`–`1000.RData`, saved uncompressed with `compress = FALSE`).
- `simulations/<scenario>/`: per-chunk simulation outputs (`chunk_001.RData`–`chunk_100.RData`).
- `simulations/results/`: merged `.RData` outputs, diagnostic CSVs, and exported figures (`figure1a.pdf`, `figure1b.pdf`, `figure2.pdf`, `figure3.pdf`).
- `simulations/results/tables/`: rejection-rate and paired-MCSE summary CSVs.

## Execution Order

Use each code directory as the working directory and run the numbered scripts in order.
`00_functions.R` in each directory is a shared function library sourced by the numbered scripts.

### 1. Multistage simulations (`code_multistage/`)

| Step | Script | Description |
| :--- | :--- | :--- |
| 01 | `01_generate_populations.R` (`01_generate_populations.sl`) | Generate `popu1.RData` and `popu2.RData` |
| 02 | `02_check_population_null.R` | Verify census GLM null on filtered populations |
| 03 | `03_run_simulations.R` (`03_run_simulations.sl`) | Sample (`compress = FALSE`) and compute p-values across 100 array tasks |
| 04 | `04_merge_results.R` | Merge chunks with strict `1:1000` replicate coverage checks |
| 05 | `05_generate_figures.R` | Export `figure1a.pdf`, `figure1b.pdf`, and `figure2.pdf` |
| 06 | `06_summarize_results.R` | Export 5% and 1% rejection-rate tables and paired MCSEs |

HPC commands:
```bash
sbatch 01_generate_populations.sl
sbatch 03_run_simulations.sl
Rscript 04_merge_results.R 100 1000
Rscript 05_generate_figures.R
Rscript 06_summarize_results.R
```

Single-machine execution (running without arguments runs all 1,000 replicates in 1 chunk):
```bash
Rscript 01_generate_populations.R
Rscript 02_check_population_null.R
Rscript 03_run_simulations.R
Rscript 04_merge_results.R 1 1000
Rscript 05_generate_figures.R
Rscript 06_summarize_results.R
```

### 2. Case-cohort simulation (`code_case_cohort/`)

| Step | Script | Description |
| :--- | :--- | :--- |
| 01 | `01_run_simulations.R` (`01_run_simulations.sl`) | Sample (`compress = FALSE`) and compute p-values across 100 array tasks |
| 02 | `02_merge_results.R` | Merge chunks with strict `1:1000` replicate coverage checks |
| 03 | `03_generate_figures.R` | Export `figure3.pdf` |
| 04 | `04_summarize_results.R` | Export 5% and 1% rejection-rate tables and paired MCSEs |

HPC commands:
```bash
sbatch 01_run_simulations.sl
Rscript 02_merge_results.R 100 1000
Rscript 03_generate_figures.R
Rscript 04_summarize_results.R
```

Single-machine execution:
```bash
Rscript 01_run_simulations.R
Rscript 02_merge_results.R 1 1000
Rscript 03_generate_figures.R
Rscript 04_summarize_results.R
```

### 3. Data examples (`code_examples/`)

```bash
Rscript 01_run_examples.R
```

## Requirements

R with `pacman`, `dplyr`, `stringr`, `survey`, `survival`, `mvtnorm`, `ggplot2`, and `patchwork`.
No R parallel packages (`future`, `parallel`) are required.

## License

MIT. See `LICENSE`.
