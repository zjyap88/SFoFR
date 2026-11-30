# SFoFR — reproducibility supplement

Replication repository for **Structural Regularisation for Second-Order Function-on-Function Regression** (SR), with signal compression (SC; Luo and Qi, 2019, implemented in `FRegSigCom`) and partial least squares (PLS; Beyaztaş and Shang, 2021) comparisons.

**How to cite:** Please cite the accompanying manuscript, *Structural Regularisation for Second-Order Function-on-Function Regression*.

## 1. Software

Install R and the following packages before running the relevant scripts. The scripts load installed packages using `require()`; they do not download or install software.

| Purpose | Packages | Versions |
|---|---|---|
| Functional data | `fda` | 6.3.0 |
| SC and Ocean data | `FRegSigCom`, `RcppEigen` | 0.3.0, 0.3.4.0.2 |
| PLS | `plsdepot`, `expm` | 0.3.1, 1.0-1 |
| Optional BLAS thread control | `RhpcBLASctl` | 0.23-42 |
| Figures | `fda`, `FRegSigCom`, `ggplot2`, `patchwork` | 6.3.0, 0.3.0, 4.0.3, 1.3.2 |

The production experiments used R 4.6.1 on Rocky Linux 9.5 (x86_64), with OpenBLAS 0.3.34 and LAPACK 3.12.0 (reported by R; `environment.txt` separately records `liblapack` 3.11.0). Small floating-point differences on other platforms are possible.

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
# If RStudio restarts R, run the following command after the restart.
renv::restore()
```

If activation does not persist after the restart, run `source("renv/activate.R")` from the repository root before restoring.

The Conda environment is optional if a compatible R installation is available. The lockfile was reconstructed from the original installed-package metadata. Table and figure reconstruction was verified in an isolated macOS environment using R 4.5.3, with newer versions of two indirect dependencies (`mclust` 6.1.4 and `mvtnorm` 1.5-0) owing to platform-specific compilation issues. The original lockfile is retained; exact Linux restoration and fresh model fitting have not been verified.

## 2. Three entry points

In RStudio, open the appropriate script and click **Source** rather than running selected lines. The scripts locate the repository from their own paths. Alternatively, run the corresponding command from the repository root:

| Script | Command | Purpose |
|---|---|---|
| `run.R` | `Rscript run.R` | Configure and fit models |
| `tables.R` | `Rscript tables.R` | Reconstruct numerical tables |
| `figures.R` | `Rscript figures.R` | Render the ten manuscript figures |

`source/` contains the method code, task planning, the fixed protocol, the data and the figure inputs. `results/` contains four consolidated CSVs with all 8,670 supplied fit records, two CSVs with the original application pointwise errors, and the six manuscript tables (in `results/tables/`, with an additional display-format CSV for the temporal results). The ten figure PDFs are in `source/figure_support/figures_final/`.

## 3. Run selected experiments

Edit the settings at the top of `run.R`. The default settings run the full study (8,670 fits). Do not source `run.R` unless you intend to fit models. For a quick local check, reduce the replication and split counts, select a subset of methods and experiments, and set `temporal_partitions <- 1L` if running temporal experiments. Use `tables.R` and `figures.R` to inspect or reconstruct the supplied manuscript results without fitting models.

Choose any of the methods `SR`, `SC` and `PLS` and any of the variants `Main`, `All`, `Select` and `True` (`True` applies to the simulations only). Set each experiment switch (`sim1`, `sim2`, `ocean`, `sapflow`) to `TRUE` or `FALSE`. The five sap-flow sampling switches are used only when `sapflow <- TRUE`. The simulation lags and replication count are ignored when both simulations are disabled. The daily split count (`n_splits`) is used only for Ocean and random-day sap-flow designs. Temporal partition settings are ignored when no temporal design is selected. The scientific protocol is defined in `source/experiments/protocol.R`; do not alter it to reproduce the paper.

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
| Simulations 1 and 2, lags 2 and 4 | 4,800 |
| Ocean and random-day sap-flow | 1,800 |
| Four temporal sap-flow designs | 2,070 |
| **Total** | **8,670** |

Temporal partition counts are fixed; they are neither redrawn nor affected by `n_splits`.

Use either `fit_workers` (parallel independent fits in separate R processes) or `architecture_workers` (parallel architecture candidates within one fit on macOS/Linux; not supported on Windows), and leave the other at `1L`. The supplied defaults use one fit worker and two architecture workers; on Windows set `architecture_workers <- 1L`. Each child fit uses single-threaded numerical settings. Set worker counts according to available memory and processors; full fitting is computationally expensive. The original production runs used several independent cluster jobs, each with up to 25 architecture workers.

Fresh results are written directly into `results_dir`, by default `output_full/`. Use a new directory for each independent run. A directory containing finished results is not overwritten. Progress appears in the main R console; detailed messages are written to `run.log` after successful completion.

Output files are created only for the selected experiments:

| File | Contents |
|---|---|
| `simulation_results.csv` | All selected simulation replications |
| `ocean_results.csv` | Ocean split results |
| `sapflow_results.csv` | Random daily sap-flow split results |
| `sapflow_temporal_results.csv` | Temporal sap-flow split results, with scenario |
| `ocean_pointwise.csv` | Ocean pointwise errors |
| `sapflow_pointwise.csv` | sap-flow pointwise errors, with scenario |
| `run.log` | Detailed fit logs |

The supplied pointwise files cover only the random-day applications (90,900 Ocean and 43,200 sap-flow rows). New runs also retain temporal pointwise metrics when temporal experiments are selected. All fit identities and numerical fields are retained; model variants use the same internal labels in supplied and fresh files (`main` (Main), `all` (All), `stepwise` (SR and SC Select), `selected` (PLS Select) and `oracle` (True)). The table script displays the manuscript labels.

### Result columns and timing

`NA` indicates that a quantity is unavailable or not applicable; `ok` and `error` record fit status.

| Columns | Meaning |
|---|---|
| `study`, `setting`, `Lag`, `rep`, `split`, `scenario`, `method`, `variant` | Experiment, replication or partition, method and variant identifiers. |
| `architecture`, `L_main`, `L_int`, `L_y`, `K_x`, `K_y` | Selected architecture and method-specific basis dimensions. |
| `lambda`, `rho`, `training_criterion`, `pls_ncomp`, `sc_ncomp` | Tuning penalties, training criterion and component counts, where available. The remaining `pls_*` fields record tuning and refit diagnostics. The SC component count is not populated in the supplied results. |
| `selected_main`, `selected_interactions` | Recorded main and second-order effect supports; `NONE` denotes an empty support. |
| `MSPE`, `RMSPE`, `MAE`, `R2pred` | Test prediction errors and predictive R² using the outer-training mean response as baseline. |
| `MSEE`, `realized_test_noise_MSPE`, `main_*`, `int_*`, `exact_support` | Signal estimation error, realised test noise and support-recovery measures (simulations only). |
| `n_train`, `n_test`, `n_excluded`, seed fields, `test_SSE`, `training_mean_baseline_SSE` | Partition sizes, random seeds and, for temporal designs, sums of squared errors for pooled accuracy. |
| `elapsed_sec` | Elapsed time for the selected architecture candidate only, not the full search. |

The manuscript timing summaries use `results/runtime_full_search_select.csv`, containing 72 archived uncached Select search records. They average `wall_sec` over the first four replications of each simulation configuration or the first four partitions of each application. SR and PLS used four architecture workers; SC used its fixed basis configuration. These times describe the model-selection searches, rather than fitting costs at fixed basis resolutions. They cannot be obtained from `elapsed_sec`.

Two optional output settings default to `FALSE`:

```r
save_fits <- FALSE
keep_checkpoints <- FALSE
```

`save_fits <- TRUE` retains the selected model and prediction objects under `fits/`. SR objects include the coefficient blocks and basis mapping needed for `reconstruct_sr_coefficients()`; SC fits keep the native `FRegSigCom` object, and PLS stores its augmented coefficient matrix and basis mapping. These are not used to construct the manuscript tables. For example, an SR fit can be used as follows after loading `source/methods/load.R`:

```r
fit <- readRDS("output_full/fits/applications/ocean/split_001/SR/main/selected_fit.rds")
coefficients <- reconstruct_sr_coefficients(fit$fitted_model)
```

`keep_checkpoints <- TRUE` retains candidate architecture objects under `checkpoints/`. Interrupted runs can be resumed using the same settings and output directory. Use a new output directory when changing the configuration.

After all requested fits succeed and consolidated files have been checked, `<results_dir>/.work/` is removed. If a failure occurs during the final consolidation step, preserve the working files and do not mix them with other runs.

### Locks and restart

After an interruption, confirm that the parent process, workers and any cluster jobs have stopped before removing a stale `<results_dir>/.run_lock`. If a task lock is reported stale, remove only the matching lock folder in `<results_dir>/.work/<mode>-<fingerprint>/.task_locks/`. Preserve the working files and checkpoints; inspect interrupted initialization or consolidation before resuming.

Resume with the same source location, inputs, R environment, output directory and settings, including both worker counts, `save_fits` and `keep_checkpoints`. The fingerprint includes `architecture_workers`, `save_fits`, `keep_checkpoints` and source hashes, but not `fit_workers`. Use a fresh output directory for changed source or settings, or the matching original source snapshot for existing checkpoints.

## 4. Tables

Run `tables.R` with its default `run_directory <- NULL` to reconstruct all six tables from the supplied consolidated CSVs in a new `reconstructed_tables/` directory. This operation does not fit models or require R packages beyond base R. The script refuses an existing destination; choose a different `output_directory` for subsequent reconstructions.

To summarise a fresh completed run, set `run_directory` in `tables.R` to its output directory (for example `"output_full"`), then source it. Tables are written to its `tables/` subdirectory. The same aggregation functions read the supplied and new consolidated CSVs. For a new run, the design is inferred from the result identities; do not remove rows or mix runs. Only selected designs and variants are summarised; standard deviations and Monte Carlo standard errors are NA for single-replication cells. Such subset tables are not the full manuscript results.

## 5. Figures

Run `figures.R` to reproduce all ten manuscript figures in `reconstructed_figures/`. Architecture frequencies and pointwise RMSE are calculated from the supplied application results. Predictions and coefficient surfaces use the supplied plotting objects for Ocean partition 51 and sap-flow partition 53. No model fitting is required. The script refuses an existing destination; choose a different `output_directory` for subsequent reconstructions.

Ocean partition 51 illustrates the modal SR Select architecture `(20, 18, 20)` (49 of 100 partitions). Sap-flow partition 53 has the median MSPE among the 43 partitions selecting the modal architecture `(20, 8, 20)`.

## 6. Temporal sap-flow designs

The temporal blocking experiments consider retrospective missing-response reconstruction with contemporaneous meteorological predictors. In all four designs, the inner five-fold cross-validation remains random at the day level. The seven-day buffer is a fixed sensitivity design, not a guarantee of independence.

| Scenario | Design | Partitions | Evaluations |
|---|---|---:|---:|
| `multiple_weekly` | 100 frozen sets of ten calendar weeks, no buffer | 100 | 900 |
| `multiple_monthly` | All unordered pairs of distinct calendar months, no buffer | 66 | 594 |
| `buffered_weekly` | Each calendar week held out singly, with seven calendar days omitted on each side | 52 | 468 |
| `buffered_monthly` | Each calendar month held out singly, with seven calendar days omitted on each side | 12 | 108 |

Calendar weeks begin on 1 January; the final block is 24–31 December. The frozen date roles, partition sizes, seeds and archived fold design are in `source/tasks/temporal/`. Excluded days are neither training nor testing observations. The multiple-block and buffered single-block designs differ not only in buffering but also in training-set size and in how often each day is tested.

Set `sapflow <- TRUE` and enable the desired sampling switches. Set `temporal_partitions <- NULL` for all partitions of the selected temporal designs, `1L` for their first partitions, or a vector such as `c(1L, 2L)` for the same partition indices in each selected design. A named list can specify different indices per design, for example `list(buffered_weekly = c(1L, 33L), buffered_monthly = 12L)`; entries for disabled designs are ignored. Indices must be valid for each enabled design. `random_daily` uses `n_splits` and is not listed in `temporal_partitions`.

The temporal results table pools test-day occurrences (`test_day_occurrences`). Its MSPE is the total prediction SSE divided by 48 × (total number of test-day occurrences); predictive R² is one minus the ratio of the total prediction SSE to the total SSE of the outer-training-mean baseline. Partition-level R² values are not averaged to obtain pooled predictive R²; the separate `mean_split_R2pred` column is an unweighted descriptive mean. Both supplied and fresh results use the recorded full-precision sufficient statistics.

## 7. Data sources and attribution

Ocean: the `ocean` dataset in the R package `FRegSigCom` (version 0.3.0), sourced from the Hawaii Ocean Time-series programme (Karl and Lukas, 1996). The response is practical salinity (PSS-78) and the predictors are potential density, temperature, oxygen and chloropigment. The 116 observations and 101-point grids are loaded by `source/experiments/data.R`. `FRegSigCom` is licensed under GPL-2; its documentation does not specify a separate Ocean dataset licence.

Sap-flow: [SAPFLUXNET v0.1.5](https://doi.org/10.5281/zenodo.3971689), site AUS_WOM (Poyatos et al., 2021), tree `AUS_WOM_Eru_Js_4` (*Eucalyptus rubida*), calendar year 2013. The original environmental and sap flux density CSVs are included without modification and remain subject to the licence and attribution terms of the linked data release. A day is retained only when all 48 distinct nominal half-hourly solar-time slots are present and all five predictors and every tree at the site have complete values. This retains 358 days. Predictors: shortwave radiation, air temperature, vapour pressure deficit, wind speed and relative humidity.

### Downloading the sap-flow data

The two CSVs are included in `source/figure_support/inputs/`. To download them separately without retrieving the full database, use Python 3.10 or later and `unzip-http`. Run from the repository root on macOS or Linux (use a separate copy if the files are already present).

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install unzip-http

mkdir -p source/figure_support/inputs
(
  cd source/figure_support/inputs
  URL='https://zenodo.org/records/3971689/files/0.1.5.zip?download=1'
  unzip_http "$URL" \
    "0.1.5/csv/sapwood/AUS_WOM_env_data.csv" \
    "0.1.5/csv/sapwood/AUS_WOM_sapf_data.csv"
)
deactivate
```

### References

- Luo, R. and Qi, X. (2019). *Interaction Model and Model Selection for Function-on-Function Regression*. Journal of Computational and Graphical Statistics. [doi:10.1080/10618600.2018.1514310](https://doi.org/10.1080/10618600.2018.1514310).
- Beyaztaş, U. and Shang, H. L. (2021). *A partial least squares approach for function-on-function interaction regression*. Computational Statistics 36, 911–939. [doi:10.1007/s00180-020-01058-z](https://doi.org/10.1007/s00180-020-01058-z).
- Karl, D. M. and Lukas, R. (1996). *The Hawaii Ocean Time-series (HOT) program: Background, rationale and field implementation*. Deep-Sea Research Part II 43, 129–156. [HOT programme publication list](https://hahana.soest.hawaii.edu/hot/deepsea.html).
- Poyatos, R. et al. (2021). *Global transpiration data from sap flow measurements: the SAPFLUXNET database*. Earth System Science Data 13, 2607–2649. [doi:10.5194/essd-13-2607-2021](https://doi.org/10.5194/essd-13-2607-2021).
