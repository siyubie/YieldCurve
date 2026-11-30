# Replication Files

## Tree-Based Macroeconomic Regime Switching for Yield Curve Modeling

This package reproduces the empirical and simulation analyses in the main manuscript and Supplementary Materials. The baseline sample contains 653 monthly observations, from August 1971 through December 2025, at 13 yield maturities: 3, 6, 9, 12, 24, 36, 48, 60, 72, 84, 96, 108, and 120 months.

The paper uses `Revised2025` for the single-regime benchmark and `Revised2025_NoLag` for the two- and three-regime baseline models. The latter use contemporaneous macroeconomic rolling-quantile scores to define candidate splits. The forward-looking extension retains revised macroeconomic variables in the model and uses Blue Chip forecasts only for splitting (`RevisedModel_ForwardSplit2025`).

All commands below are run from the replication root. Paths are assumed to have been adapted to the local installation.

## 1. Software Requirements

- **R:** `coda`, `LaplacesDemon`, `MCMCpack`, `plyr`, `purrr`, `foreach`, `doParallel`, `iterators`, `MASS`, `matrixsampling`, `matrixcalc`, `dplyr`, `jsonlite`, `openxlsx`, and `ggplot2`.
- **Python/Jupyter:** `numpy`, `pandas`, `scipy`, `statsmodels`, `matplotlib`, `tqdm`, and `openpyxl`. Switching-regime IRFs additionally require `rdata`.
- **MATLAB:** Econometrics Toolbox, Statistics and Machine Learning Toolbox, and Optimization Toolbox for rebuilding initialization values; Econometrics Toolbox for fixed-regime IRFs.
- **Shell:** Linux/Bash and GNU Screen for the detached estimation commands below. The annual OOS launcher uses Bash features including `wait -n -p`.

MATLAB is not required for model estimation when using the supplied initialization JSON files. Each empirical estimation run records its R environment in `sessionInfo.txt`.

## 2. Repository Structure

```text
DataProcess/
  RawData/                    Source yields, macroeconomic vintages, and BCFF data
  *.ipynb                     Data preparation and descriptive statistics
Data/                         Prepared model inputs and splitting variables
  OOS/Annual/                 Annual training inputs and monthly OOS information
code/                         Shared estimation and forecasting code
  R/                          Samplers, marginal likelihood, and OOS functions
  Matlab_InitialValues/       Initialization code, instructions, and JSON exports
configs/                      Experiment settings read by the launch scripts
scripts/                      Empirical launchers, plots, and post-estimation analyses
logs/                         Empirical run logs
outputs/                      Selected reference results and case-specific outputs
simulation_yields_only/      Simulation generation, estimation, inputs, and logs
switching_regime_irf.log      Reference switching-IRF run log
```

The shell launchers select the corresponding experiment settings automatically; users do not need to select configuration rows manually.

## 3. Data Preparation

Prepared empirical input CSVs are supplied in `Data/`. To rebuild them from the source data, use the notebooks in the following order. The OOS, forward-looking, post-1984, and bond-return branches can be prepared after their shared inputs are available.

| Order | Notebook in `DataProcess/` | Purpose |
|---|---|---|
| 1 | [1.RealTime3Macro.ipynb](DataProcess/1.RealTime3Macro.ipynb) | Use the initial yields-processing, plotting, and descriptive-statistics sections to generate `yields_197108_202512.csv`, Figure 1, and the statistics for Table 1 from `RawData/LW_monthly.xlsx`. Later full-sample real-time and 2022 sections are not needed for the paper's baseline results. |
| 2 | [2.Revised3Macro.ipynb](DataProcess/2.Revised3Macro.ipynb) | Generate `MacroYields_197108_202512.csv` from yields and revised CU, FFR, and PCE inflation. The non-NoLag splitting file is retained for the single-regime runner; the final 2022 truncation section is not needed. |
| 3 | [6.Revised3Macro_NoLagSplit.ipynb](DataProcess/6.Revised3Macro_NoLagSplit.ipynb) | Generate `dynamic_MacroSplit_197108_202512_10y_nolag.csv`, used by the baseline two- and three-regime models, denser-cutpoint experiment, and simulations. |
| 4 | [3.Forward3Macro.ipynb](DataProcess/3.Forward3Macro.ipynb) | Process `RawData/BCFF_Macro.csv` into forward-looking split scores and an intermediate forward-macro dataset. |
| 5 | [5.RevisedModel_ForwardSplit.ipynb](DataProcess/5.RevisedModel_ForwardSplit.ipynb) | Align revised model data with the Blue Chip sample, June 1994–December 2025. The intermediate `Forward_MacroYields_199406_202512.csv` supplies the sample alignment; forecasts are not substituted for macroeconomic states in the model. |
| 6 | [8.RealTimeOOSData.ipynb](DataProcess/8.RealTimeOOSData.ipynb) | Generate the 11 annual training datasets and split files, plus monthly real-time information for forecasting, in `Data/OOS/Annual/`. |
| 7 | [prepare_revised2025_nolag_post1984.ipynb](DataProcess/prepare_revised2025_nolag_post1984.ipynb) | Restrict the baseline inputs to January 1985–December 2025, retaining 492 months. Existing rolling-quantile scores are truncated, not recomputed from a 1985 start. |
| 8 | [9.ComputeExcessBondReturns.ipynb](DataProcess/9.ComputeExcessBondReturns.ipynb) | Generate `BondExcessReturns_197108_202412.csv` for return-based spanning regressions. There are 641 purchase months with complete one-year holding periods. |

Source data are in `DataProcess/RawData/`. The real-time OOS procedure uses the supplied `CUMFNS_Real.csv`, `FEDFUNDS_Real.csv`, and `PCEPI_Real.csv`. Blue Chip replication starts from the consolidated `BCFF_Macro.csv`; extraction from upstream proprietary publications is outside this package.

### Initialization

Use the supplied initialization JSONs for estimation. Empirical and annual OOS packages are in `code/Matlab_InitialValues/exports/`; simulation packages are in `simulation_yields_only/inputs/`.

For optional reconstruction of these values, follow [MATLAB Initialization Export](code/Matlab_InitialValues/README_R_Export.md). The baseline regime counts and denser-cutpoint experiment share the full-sample initialization. The Blue Chip sample, post-1984 sample, and each annual OOS training sample have their own packages.

## 4. Run the Empirical Cases

The commands below launch detached Screen sessions. Run the full-sample estimation commands one at a time unless resources permit concurrent runs. The OOS and simulation batch launchers already manage parallel jobs; review their worker settings before running multiple batches together.

### 4.1 Single-Regime Benchmark

```bash
screen -dmS revised2025_1reg bash scripts/run_1reg_revised2025_seed1_cp13_23_min60_rho095.sh
```

Results: `outputs/Revised2025/`. This is the single-regime benchmark in Table 3 and the source of single-regime factors used in the full-sample DNS spanning regression.

### 4.2 Two-Regime Baseline

```bash
screen -dmS revised2025_nolag_2reg bash scripts/run_2reg_revised2025_nolag_seed1_cp13_23_min60_rho095.sh
```

Results: the two-regime run under `outputs/Revised2025_NoLag/`. Used for Supplementary Figure S.1 and Table S.2.

### 4.3 Three-Regime Baseline

```bash
screen -dmS revised2025_nolag_3reg bash scripts/run_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095.sh
```

Results: the three-regime run under `outputs/Revised2025_NoLag/`. The selected tree first splits on FFR at 2/3, then on CU at 1/3 within the lower-FFR branch. The saved regime counts are 205, 146, and 302 months.

### 4.4 Annual Real-Time Out-of-Sample Forecasts

First estimate the annual models:

```bash
screen -dmS oos_3reg_annual bash scripts/run_oos_3reg_annual.sh
```

The 11 training samples end in December 2014 through December 2024. Each estimated tree and parameter set is used to forecast the following calendar year, giving forecasts for 2015–2025. Annual estimates are stored in `outputs/OOS_3reg/AnnualFits/`.

After all annual estimates are available, run:

```bash
Rscript code/run_oos_forecast.R
```

Outputs in `outputs/OOS_3reg/Forecasts/`:

- `OOS_3reg_MonthlyForecasts_201501_202512.csv`
- `OOS_3reg_RMSE_201501_202512.csv`

These provide Table 6. The annual split records provide the tree structures in Figure S.3.

### 4.5 Forward-Looking Splits

```bash
screen -dmS revisedmodel_forwardsplit2025_3reg bash scripts/run_3reg_revisedmodel_forwardsplit2025_seed1_cp13_23_min60_rho095.sh
```

Results: `outputs/RevisedModel_ForwardSplit2025/`. The paper uses this three-regime specification for Figure S.2, Table S.5, and the corresponding row of Table 7. Additional one- and two-regime launchers for this case are retained but are not needed for those exhibits.

### 4.6 Denser Cutpoints

```bash
screen -dmS revised2025_nolag_deciles_3reg bash scripts/run_3reg_revised2025_nolag_seed1_cp10to90by10_min60_rho095.sh
```

Results: `outputs/Revised2025_NoLag_CutpointRobustness/`. Candidate thresholds are 0.1, 0.2, ..., 0.9. Used for Figure S.5, Table S.6, and Table 7.

### 4.7 Post-1984 Sample

```bash
screen -dmS revised2025_nolag_post1984_3reg bash scripts/run_3reg_revised2025_nolag_post1984_seed1_cp13_23_min60_rho095.sh
```

Results: `outputs/Revised2025_NoLag_Post1984/`. Used for Table S.7 and Table 7. Inputs, initialization, code, and reference logs are supplied; the parameter outputs are generated by estimation.

## 5. Simulation Study

The simulation uses the yields-only model, historical NoLag split scores, and fixed DGP parameters in `simulation_yields_only/inputs/dgp_parameters_3reg.csv`.

Generate the 50 simulated yield datasets before starting estimation:

```bash
for dgp_seed in $(seq 1001 1050); do
    DGP_SEED="$dgp_seed" Rscript simulation_yields_only/code/R/simulate_yields_only.R
done
```

Use the supplied 50 initialization JSONs. Then run these estimation batches separately, waiting for each batch to finish before starting the next unless sufficient resources are available:

```bash
screen -dmS simulation_1001 bash simulation_yields_only/scripts/run_3reg.sh
screen -dmS simulation_1002_1010 bash simulation_yields_only/scripts/run_3reg_dgp1002_1010.sh
screen -dmS simulation_1011_1020 bash simulation_yields_only/scripts/run_3reg_dgp1011_1020.sh
screen -dmS simulation_1021_1030 bash simulation_yields_only/scripts/run_3reg_dgp1021_1030.sh
screen -dmS simulation_1031_1050 bash simulation_yields_only/scripts/run_3reg_dgp1031_1050.sh
```

The first launcher runs DGP 1001 with MCMC seeds 1 and 2. The paper's 50-replication summary uses DGP seeds 1001–1050 with MCMC seed 1 only; the extra MCMC-seed-2 run is excluded.

After the 50 main replications finish:

```bash
Rscript simulation_yields_only/code/summarize_performance.R
```

This produces `simulation_yields_only/outputs/simulation_performance_50rep.csv`, including true values, mean estimates, and RMSEs. Table S.1 uses its A, H, and mu entries. Parameter recovery is summarized conditional on complete true-tree recovery: the reference log records 46 successful recoveries out of 50 (92%).

Simulation data and estimation outputs are generated by these steps rather than bundled. Reference generation, estimation, and summary logs are in `simulation_yields_only/logs/`.

## 6. Post-Estimation Analyses

### Yield Factors and Fitted Curves

```bash
Rscript scripts/plot_yield_factors_2reg.R
Rscript scripts/plot_yield_factors_3reg.R
Rscript scripts/plot_yield_factors_3reg_forward.R
```

The two-regime script targets the NoLag baseline, and the forward script targets the three-regime revised-model/forward-split case. The three-regime script contains paths for both the baseline and denser-cutpoint runs; its currently active paths select the denser-cutpoint case. Select the NoLag baseline paths for Figures 3(b) and 4, or the denser paths for Figure S.5(b). The scripts save PDFs alongside their corresponding model results.

### Contemporaneous and Return-Based Spanning

After the single- and three-regime baseline estimates are available:

```bash
Rscript scripts/run_macro_factor_spanning.R
Rscript scripts/run_return_based_spanning.R
```

The scripts generate `macro_factor_spanning.xlsx` and `return_based_spanning.xlsx` in the baseline three-regime run directory.

For Table 4, the DNS full-sample column uses single-regime factors, while the regime columns use three-regime factors. The PC regressions use a common full-sample yield PCA. These are the factor sources implemented in the supplied script and reference log.

For Table 5 and Tables S.3–S.4, the return-based script uses the prepared excess-return CSV, baseline regime assignments, three yield PCs, and Newey–West inference with 18 calendar-month lags. The average-return worksheets are `rx_avg_2_5y` and `rx_avg_2_10y`; the `Tests` worksheet contains the Wald tests.

### Pairwise Parameter Comparisons

```bash
Rscript scripts/run_regime_parameter_comparison.R
```

The script saves `pairwise_difference_intervals.pdf` for Figure 5, a comparison CSV, and an additional posterior-density figure under the baseline run's `Onetree_paraMCMCsample/RegimeComparison/` directory.

### Fixed- and Switching-Regime IRFs

In MATLAB, from the replication root:

```matlab
run('scripts/fixed_regime_irf_nolag.m')
```

For switching-regime IRFs:

```bash
python -u scripts/switching_regime_irf.py
```

Both scripts save separate PDFs by regime and response group. Use the **M2Y** panels for Figure 6 and the **Y2M** panels for Figure S.4. Fixed-regime figures are saved under the baseline run's `IRF/FixedIRF/`; switching figures are saved under `postprocessing/switching_regime_irf/figures/`, together with numerical results in the parent directory.

The parameter-comparison and IRF scripts require `Onetree_paraMCMCsample/RData/paras_MCMCsample.RData` from the baseline three-regime estimation. This full posterior file is not bundled and must be regenerated by estimation.

## 7. Tables and Figures in the Paper

Empirical parameter exports are generated within each run at `Onetree_paraMCMCsample/RegimeOutputs/regime_outputs.xlsx` and `regime_outputs_parameter_matrices.tex`. The workbook includes posterior means, standard deviations, and interval indicators. Parenthesized posterior t-ratios in the paper are mean divided by standard deviation; only the upper triangle of H is reported. The supplied TeX export contains mean matrices, not the complete typeset paper tables.

### Main Manuscript

| Exhibit | Source |
|---|---|
| Table 1: Yield descriptive statistics | Descriptive-statistics section of `DataProcess/1.RealTime3Macro.ipynb`; `Data/descri_yields_197108_202512.csv` generated by the notebook. |
| Figure 1: Yield time series | Plotting section of the same notebook; `Data/yields_des.pdf`. |
| Figure 2: Candidate second splits | Methodological illustration, not an estimated-result plot; no separate drawing source is bundled. |
| Figure 3: Baseline tree and yield factors | Three-regime NoLag `selected_splits.csv` and regime exports for panel (a); `scripts/plot_yield_factors_3reg.R` with baseline paths for panel (b). |
| Figure 4: Actual and fitted curves | Fitted-curve section of `scripts/plot_yield_factors_3reg.R` with baseline paths. |
| Table 2: Three-regime parameters | Baseline three-regime parameter exports under `outputs/Revised2025_NoLag/`. |
| Figure 5: Pairwise A and H differences | `scripts/run_regime_parameter_comparison.R`; `pairwise_difference_intervals.pdf`. |
| Table 3: Single-regime parameters | Single-regime parameter exports under `outputs/Revised2025/`. |
| Table 4: Contemporaneous spanning | `scripts/run_macro_factor_spanning.R`; adjusted R-squared rows of the DNS and PC worksheets. |
| Table 5: Average excess-return predictability | `scripts/run_return_based_spanning.R`; specification (6) of the two average-return worksheets, specification (1) adjusted R-squared, and the corresponding Wald tests. |
| Figure 6: Macro-to-yields IRFs | M2Y PDFs from `scripts/fixed_regime_irf_nolag.m` and `scripts/switching_regime_irf.py`. |
| Table 6: OOS RMSE | `code/run_oos_forecast.R`; `outputs/OOS_3reg/Forecasts/OOS_3reg_RMSE_201501_202512.csv`. |
| Table 7: Robustness comparison | Selected splits and parameter exports from the baseline, forward-looking, denser-cutpoint, and post-1984 runs; assembled across cases rather than by a separate table script. |

### Supplementary Materials

| Exhibit | Source |
|---|---|
| Table S.1: Simulation recovery | `simulation_yields_only/code/summarize_performance.R`; A, H, and mu rows of `simulation_performance_50rep.csv`. |
| Figure S.1: Two-regime tree and factors | Two-regime NoLag split records and `scripts/plot_yield_factors_2reg.R`. |
| Table S.2: Two-regime parameters | Two-regime NoLag parameter exports. |
| Table S.3: Average excess returns, 2–5 years | `scripts/run_return_based_spanning.R`; all six specifications in worksheet `rx_avg_2_5y`. |
| Table S.4: Average excess returns, 2–10 years | Same script; all six specifications in worksheet `rx_avg_2_10y`. |
| Figure S.2: Forward-looking tree and factors | Three-regime `RevisedModel_ForwardSplit2025` split records and `scripts/plot_yield_factors_3reg_forward.R`. |
| Table S.5: Forward-looking-split parameters | Three-regime parameter exports under `outputs/RevisedModel_ForwardSplit2025/`. |
| Figure S.3: Annual OOS trees | The eleven `selected_splits.csv` files under `outputs/OOS_3reg/AnnualFits/`. |
| Figure S.4: Yields-to-macro IRFs | Y2M PDFs from the fixed- and switching-regime IRF scripts. |
| Table S.6: Denser-cutpoint parameters | Parameter exports under `outputs/Revised2025_NoLag_CutpointRobustness/`. |
| Figure S.5: Denser-cutpoint tree and factors | Denser-cutpoint split records and `scripts/plot_yield_factors_3reg.R` with denser paths. |
| Table S.7: Post-1984 parameters | Parameter exports generated under `outputs/Revised2025_NoLag_Post1984/`. |

Supplementary Sections S4 and S5 describe posterior inference and marginal likelihood; their implementations are shared estimation routines in `code/` and `code/R/`, not separate experiments.

Tree split records and regime conditions are supplied or generated by estimation. Separate scripts for rendering the paper's tree-diagram layouts are not bundled. Likewise, combining individual panels into the final IRF figures and formatting exported results into the manuscript tables are presentation steps, not additional model estimates.

## 8. Reference Results, Logs, and Re-Estimation

The package includes selected reference outputs and logs, rather than every intermediate chain or checkpoint. Post-processing that only needs the supplied empirical results can use those results directly; analyses requiring full posterior draws first require re-estimation.

For a fresh estimation, preserve the reference case output directory outside its configured run location before launching that case, so that estimation starts in a fresh directory. The main empirical runner stops if `STATUS_COMPLETE` already exists, and the annual OOS launcher skips completed years. The bundled outputs are not a complete set of restart checkpoints; removing only the completion marker is not a substitute for a fresh run.

Empirical outer logs are in `logs/`, with per-run logs in the corresponding output directories. OOS logs are in `logs/OOS_3reg/`, and simulation logs are in `simulation_yields_only/logs/`. Use these logs to inspect completion status and recorded timings. No estimation, data preparation, or plotting is performed automatically when this README is opened.
