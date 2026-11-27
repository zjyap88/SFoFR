# SRFoFR — reproducibility supplement

Structural regularisation for second-order function-on-function regression (SR), with SC and PLS comparisons.

## 1. Software

Install R and the following packages before running the relevant scripts. The scripts load installed packages using `require()`; they do not download or install software.

| Purpose | Packages | Versions |
|---|---|---|
| Functional data | `fda` | 6.3.0 |
| SC and Ocean data | `FRegSigCom`, `RcppEigen` | 0.3.0, 0.3.4.0.2 |
| PLS | `plsdepot`, `expm` | 0.3.1, 1.0-1 |
| Optional BLAS thread control | `RhpcBLASctl` | 0.23-42 |
| Figures | `ggplot2`, `patchwork` | 4.0.3, 1.3.2 |

The production experiments used R 4.6.1 on Rocky Linux 9.5 (x86_64), with OpenBLAS 0.3.34 and LAPACK 3.12.0. Small floating-point differences on other platforms are possible.

### Environment restoration

The file `renv.lock` records the R package versions and dependencies, while `environment.txt` records the exact Conda software environment for Linux (x86_64).

To recreate the Conda environment, run:

```bash
conda create -n SRFoFR --file environment.txt
conda activate SRFoFR
```

To restore the R packages, open R from the repository directory and run:

```r
install.packages("renv")
renv::activate()
renv::restore()
```

The Conda environment is optional if a compatible R installation is available. The lockfile was reconstructed from the original installed-package metadata; restoration has not been independently tested.

## 2. Three entry points

Set the working directory to the repository root in RStudio. Open the appropriate script and use **Source** (not just the selected lines). Alternatively, from this folder run the corresponding command:

| Script | Command | Purpose |
|---|---|---|
| `run.R` | `Rscript run.R` | Configure and fit models |
| `tables.R` | `Rscript tables.R` | Reconstruct numerical tables |
| `figures.R` | `Rscript figures.R` | Render the ten manuscript figures |

`source/` contains the scientific functions, task planning, fixed protocol, data and figure-support inputs. `results/` contains four consolidated CSVs with all 8,670 supplied fit records, two CSVs with the original application pointwise errors, and all six manuscript tables (with an additional display-format CSV for the temporal results). The original ten figure PDFs are in `source/figure_support/figures_final/`.

## 3. Run selected experiments

Edit the settings at the top of `run.R`. The initial settings select the full study (8,670 fits). Do not source `run.R` unless you intend to fit models. For a quick local check, reduce the replication and split counts, select a subset of methods and experiments, and set `temporal_partitions <- 1L` if running temporal experiments. Use `tables.R` and `figures.R` to inspect or reconstruct the supplied manuscript results without fitting models.

Select any of `SR`, `SC`, `PLS`; variants `Main`, `All`, `Select`, `True` (True is simulation-only). Set each experiment switch (`sim1`, `sim2`, `ocean`, `sapflow`) to `TRUE` or `FALSE`. The five Sapflow sampling switches are used only when `sapflow <- TRUE`. Simulation lags and replication count are ignored when both simulations are disabled. The daily split count is used only for Ocean or random-day Sapflow. Temporal partition settings are ignored when no temporal design is selected. The scientific protocol is defined in `source/experiments/protocol.R`; do not alter it to reproduce the paper.

The supplied defaults for the full study are:

```r
methods <- c("SR", "SC", "PLS")
variants <- c("Main", "All", "Select", "True")
sim1 <- TRUE
sim2 <- TRUE
lags <- c(2L, 4L)
n_replications <- 100L
ocean <- TRUE
sapflow <- TRUE
n_splits <- 100L
random_daily <- TRUE
multiple_weekly <- TRUE
multiple_monthly <- TRUE
buffered_weekly <- TRUE
buffered_monthly <- TRUE
temporal_partitions <- NULL
results_dir <- "output_full"
```

| Design | Full evaluations |
|---|---:|
| Simulation 1 and 2, lags 2 and 4 | 4,800 |
| Ocean and random-day Sapflow | 1,800 |
| Four temporal Sapflow designs | 2,070 |
| **Total** | **8,670** |

Temporal partition counts are fixed, not drawn anew or affected by `n_splits`.

Use `fit_workers` for parallel independent fits (separate R processes), or `architecture_workers` for parallel architecture candidates within one fit (macOS/Linux; not supported on Windows). Keep the other setting at `1L`. The supplied defaults use one fit worker and two architecture workers; on Windows set `architecture_workers <- 1L`. Each child fit uses the original one-thread numerical settings. Set worker counts according to available memory and processors; full fitting is computationally expensive. The original production used multiple independent allocations, each with up to 25 architecture workers.

Fresh results are written directly into `results_dir`, initially `output_full/`. Use a new directory for each independent run. A directory containing finished results is not overwritten. Progress appears in the main R console; the detailed messages are saved in `run.log` after successful completion.

The output files are created only for selected experiments:

| File | Contents |
|---|---|
| `simulation_results.csv` | All selected simulation replications |
| `ocean_results.csv` | Ocean split results |
| `sapflow_results.csv` | Random daily Sapflow split results |
| `sapflow_temporal_results.csv` | Temporal Sapflow split results, with scenario |
| `ocean_pointwise.csv` | Ocean pointwise errors |
| `sapflow_pointwise.csv` | Sapflow pointwise errors, with scenario |
| `run.log` | Detailed fit logs |

The supplied collection contains the original daily application pointwise records only (90,900 Ocean and 43,200 Sapflow rows). New runs also retain temporal pointwise metrics when temporal experiments are selected. All fit identities and numerical fields are retained; model variants use the same internal labels in supplied and fresh files (`main`, `all`, `stepwise` for SR/SC Select, `selected` for PLS Select and `oracle` for True). The table script displays the manuscript labels.

Two optional output settings default to `FALSE`:

```r
save_fits <- FALSE
keep_checkpoints <- FALSE
```

`save_fits <- TRUE` retains the selected model and prediction object under `fits/`. SR objects include the coefficient blocks and basis mapping needed for `reconstruct_sr_coefficients()`; SC stores its native package fit, and PLS stores its augmented coefficient matrix and basis mapping. These are not used to construct the manuscript tables. For example, an SR fit can be used as follows after loading `source/methods/load.R`:

```r
fit <- readRDS("output_full/fits/applications/ocean/split_001/SR/main/selected_fit.rds")
coefficients <- reconstruct_sr_coefficients(fit$fitted_model)
```

`keep_checkpoints <- TRUE` retains candidate architecture objects under `checkpoints/`. Interrupted runs can be resumed using the same settings and output directory. Use a new output directory when changing the configuration.

After all requested fits succeed and consolidated files have been checked, `.work/` is removed. If a failure occurs during final publication, preserve the working files and do not mix them with other runs.

## 4. Tables

Run `tables.R` with its default `run_directory <- NULL` to reconstruct all six tables from the supplied individual CSVs in a new `reconstructed_tables/` directory. This operation does not fit models or require R packages beyond the standard installation. Choose a different `output_directory` for subsequent reconstructions.

To summarise a fresh completed run, set `run_directory` in `tables.R` to its output directory (for example `"output_full"`), then Source. Tables are written to its `tables/` subdirectory. The same aggregation functions read the supplied and new consolidated CSVs. For a new run, the design is inferred from the result identities; do not remove rows or mix runs. Only selected designs and variants are summarised; standard deviations and Monte Carlo standard errors are NA for single-replication cells. Such subset tables are not the full manuscript results.

## 5. Figures

Run `figures.R` to reproduce all ten manuscript figures in `reconstructed_figures/`. Architecture frequencies and pointwise RMSE are calculated from the supplied application results. Predictions and coefficient surfaces use the supplied plotting objects for Ocean split 51 and Sapflow split 53. No model fitting is required.

## 6. Temporal Sapflow designs

The temporal blocking experiments consider retrospective missing-response reconstruction with contemporaneous meteorological predictors. The original random five-fold inner CV is retained in all four designs. The seven-day buffer is a fixed sensitivity design, not a guarantee of independence.

| Scenario | Design | Partitions | Evaluations |
|---|---|---:|---:|
| `multiple_weekly` | 100 frozen sets of ten calendar weeks, no buffer | 100 | 900 |
| `multiple_monthly` | All unordered pairs of distinct calendar months, no buffer | 66 | 594 |
| `buffered_weekly` | Individual calendar weeks, seven omitted calendar days each side | 52 | 468 |
| `buffered_monthly` | Individual calendar months, seven omitted calendar days each side | 12 | 108 |

Calendar weeks begin on 1 January; the final block is 24–31 December. The frozen date roles, partition sizes, seeds and archived fold design are in `source/tasks/temporal/`. Excluded days are neither training nor testing observations. Multiple and buffered individual holdouts differ in training sizes and test multiplicities, not only buffering.

Set `sapflow <- TRUE` and enable the desired sampling switches. Set `temporal_partitions <- NULL` for all partitions of the selected temporal designs, `1L` for their first partitions, or a vector such as `c(1L, 2L)` for the same partition indices in each selected design. A named list can specify different indices per design, for example `list(buffered_weekly = c(1L, 33L), buffered_monthly = 12L)`; entries for disabled designs are ignored. Indices must be valid for each enabled design. `random_daily` uses the original split count and is not listed in `temporal_partitions`.

The temporal results table pools test-day appearances. Its MSPE is total prediction SSE divided by 48 times the total number of test-day appearances; predictive R² is one minus total prediction SSE divided by total outer-training-mean baseline SSE. It does not average partition-level R² values. Both supplied and fresh results use the recorded full-precision sufficient statistics.

## 7. Data sources and attribution

Ocean: `ocean` dataset in the R package FRegSigCom, version 0.3.0 in the validated environment. The response is salinity and the predictors are potential density, temperature, oxygen and chloropigment. The 116 observations and 101-point grids are loaded by `source/experiments/data.R`.

Sapflow: SAPFLUXNET site AUS_WOM (Poyatos et al., 2021), tree AUS_WOM_Eru_Js_4 (Eucalyptus rubida), calendar year 2013. The original environmental and sapflux-density CSVs are included without modification; the preparation applies the original strict completeness rule and retains 358 days with 48 nominal half-hourly solar-time slots. Predictors: shortwave radiation, air temperature, vapour pressure deficit, wind speed and relative humidity. 
