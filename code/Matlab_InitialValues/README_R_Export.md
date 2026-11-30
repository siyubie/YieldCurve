# MATLAB Initialization Export

This folder contains the MATLAB workflow for generating initialization values used in the paper. The initialization cases cover the empirical, robustness, out-of-sample, and simulation analyses.

## Structure

- `scripts/`
  - main entry: `run_matlab_init_export.m`
  - model mappings: `DieboldLi.m`, `YieldsMacro.m`
  - helpers: `read_matlab_init_run_config.m`, `write_r_init_package.m`, `compareresiduals.m`

- `config/`
  - run table: `matlab_init_runs.csv`

- `data/`
  - input CSV files for the empirical, OOS, and simulation initialization cases

- `archive/`
  - complete MATLAB workspaces saved after estimation
  - path pattern: `archive/matlab_init_workspace_<run_id>.mat`

- `exports/`
  - generated initialization packages
  - path pattern: `exports/<output_tag>/`

## How To Run

### Run a single initialization case

To generate the full-sample initialization package used in the paper, select the case explicitly using `runID`, then run the export script.

```matlab
% cd('C:\Users\bie96\Dropbox\Yield\CodeAndData97\InitialValues')
cd('code/Matlab_InitialValues') % From the repository root.

% Run from the folder containing scripts/ and config/.
runID = 'macroyields_197108_202512';
run('scripts/run_matlab_init_export.m')
```

```matlab
% Post-1984 sample.
runID = 'macroyields_198501_202512';
run('scripts/run_matlab_init_export.m')
```

```matlab
% OOS initialization using information through December 2014.
runID = 'real_macroyields_asof_201412';
run('scripts/run_matlab_init_export.m')
```

If `runID` is absent or empty, the script selects the first configuration with `active = 1`. Explicitly selecting `runID` is recommended when reproducing a case from the paper.

### Run all empirical and OOS initialization cases

The following commands sequentially generate the 14 initialization packages required for the empirical, robustness, and out-of-sample analyses in the paper. Each case performs model estimation and exports its JSON package.

```matlab
% Initialization cases used in the paper.
initRunIDs = {
    'macroyields_197108_202512'
    'macroyields_198501_202512'
    'macroyields_199406_202512'
    'real_macroyields_asof_201412'
    'real_macroyields_asof_201512'
    'real_macroyields_asof_201612'
    'real_macroyields_asof_201712'
    'real_macroyields_asof_201812'
    'real_macroyields_asof_201912'
    'real_macroyields_asof_202012'
    'real_macroyields_asof_202112'
    'real_macroyields_asof_202212'
    'real_macroyields_asof_202312'
    'real_macroyields_asof_202412'
};

% Run sequentially; each case estimates a model and exports its JSON.
for initCaseIndex = 1:numel(initRunIDs)
    runID = initRunIDs{initCaseIndex};
    run('scripts/run_matlab_init_export.m')
end
```

### Run simulation initialization cases

```matlab
run('scripts/run_yields_only_init_export.m')
```

The simulation analyses in the paper require initialization packages for DGP seeds 1001–1050. The current script has the batch range `1031:1050` enabled. Select the intended DGP range and input/output settings before running the script.

| DGP seed | Initialization JSON used by R |
|---|---|
| `1001` | `simulation_yields_only/inputs/init_package.json` |
| `1002`–`1050` | `simulation_yields_only/inputs/init_package_dgp<seed>.json` |

The two MCMC runs for DGP 1001 share the same initialization package, giving 50 distinct packages for the 51 simulation configuration rows.

## Current Config

The local run table contains 18 configurations. The empirical and out-of-sample analyses in the paper use the 14 initialization cases listed below. Simulation initialization is handled by the separate yields-only export script.

Config columns:

- `run_id`: identifies the run and names the archived MATLAB workspace.
- `active`: marks the default row used when `runID` is absent or empty.
- `data_file`: input CSV; relative names are resolved under `data/`.
- `output_tag`: names the result folder under `exports/`.
- `macro_labels`: semicolon-separated labels matching the macro column order.

### Cases used in the paper

The initialization cases below cover all cases considered in the paper. Each MATLAB initialization case produces a JSON package for a specific dataset and sample period. Multiple experiments share the same initialization package.

| Cases in the paper | MATLAB `runID` | Required packages |
|---|---|---:|
| Full-sample Revised2025, NoLag, and cutpoint robustness analyses | `macroyields_197108_202512` | 1 |
| Post-1984 sample | `macroyields_198501_202512` | 1 |
| ForwardSplit analyses | `macroyields_199406_202512` | 1 |
| Annual OOS analyses | `real_macroyields_asof_YYYY12`, `YYYY = 2014,...,2024` | 11 |
| Yields-only simulations | DGP seeds 1001–1050, using the separate simulation script | 50 |

Experiments that share the same initialization folder reuse the same JSON package across regime counts and other experiment settings.

## Input Data

| Initialization case | Input CSV |
|---|---|
| `macroyields_197108_202512` | `MacroYields_197108_202512.csv` |
| `macroyields_198501_202512` | `MacroYields_198501_202512.csv` |
| `macroyields_199406_202512` | `MacroYields_199406_202512.csv` |
| `real_macroyields_asof_YYYY12`, `YYYY = 2014,...,2024` | `Real_MacroYields_AsOf_YYYY12.csv` |
| DGP `1001` | `simulated_yields.csv` |
| DGP `1002`–`1050` | `simulated_yields_dgp<seed>.csv` |

`MacroYields_197108_202512.csv` contains monthly observations from 1971-08 through 2025-12:

- column 1: `date`
- columns 2:14: 13 yields with maturities from 3 to 120 months
- columns 15:17: `CUMFNS`, `FEDFUNDS`, `PCEPI_PC1`

The macro state labels follow the same order:

```text
Output;FEDFUNDS;Inflation
```

The full state order is:

```text
Level;Slope;Curvature;Output;FEDFUNDS;Inflation
```

## Export Format

Each run creates:

```text
exports/MacroYields_197108_202512/
  init_package.json
  README_R_INIT_PACKAGE.txt
```

Simulation DGP 1001 uses `init_package.json`; DGPs 1002–1050 use `init_package_dgp<seed>.json`.

`init_package.json` stores:

- `F0`
- `P0`
- `init_A`
- `init_H`
- `init_mu`
- `init_Q`
- `lambda0`
- `s_hat2`
- `metadata`

Arrays are written in row-major order so that R can rebuild them with `matrix(..., byrow = TRUE)`.

The current `init_Q` rule is:

```matlab
diag([diag(H0); diag(cov(Macro))])
```

## Use In R

After MATLAB finishes, point the R experiment config to the generated folder:

```text
init_source = json_dir
init_dir = code/Matlab_InitialValues/exports/MacroYields_197108_202512
```

The R side reads `init_package.json`. The archived `.mat` workspace is retained for inspecting model estimates and intermediate MATLAB variables.
