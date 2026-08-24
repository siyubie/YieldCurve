# Real-time 2025 main-results code

This directory is the self-contained implementation used to reproduce the
seed-1 two-regime and three-regime main results with real-time macro data
through 2025. It does not source code outside this project.

The complete revision layout is:

```text
code/
configs/
scripts/
outputs/
logs/
```

## Initial-state convention

`F0` and `P0` remain fixed inputs defining the prior

```text
F_pre ~ N(F0, P0).
```

The Kalman likelihood continues to integrate over this distribution. In every
full or reduced Gibbs iteration, FFBS now also draws
`F_pre | F_1, H_{z_1}` after drawing `F_{1:T}`. The first transition residual
in the complete conditional for `H` is therefore

```text
F_1 - init_A %*% F_pre,
```

and the same latent draw is retained for the Chib `H` ordinate. This replaces
the earlier mixed convention that used the fixed vector `F0` in that residual.

The focused algebra/integration check was completed in the source revision2
development directory and is not included in this production bundle. All runs
write only to `outputs/`.

## Run

From `/home/siyu/YieldCurve/Code_202608`:

```bash
Rscript code/run_experiment.R YieldsMacro_3reg_seed1_cp13_23_min60_rho095 configs/experiments_main_results.csv
```

Background run:

```bash
cd /home/siyu/YieldCurve/Code_202608 && screen -dmS revision_main scripts/run_3reg_seed1_cp13_23_min60_rho095.sh
```

## Path portability

The configuration and launch scripts use the project path
`/home/siyu/YieldCurve/Code_202608`. After cloning the project elsewhere,
update `project_path` in `configs/experiments_main_results.csv` and
`PROJECT_ROOT` in the selected `scripts/*.sh` launcher before running it.

The command is intentionally a single entry point. For each legal split
candidate it runs the full MCMC, selects `theta_star` from that candidate's
own retained draws for seed 1, computes the verified Chib marginal likelihood,
and ranks the candidates. It first selects the two-regime split and then
enumerates both current leaves when selecting the second split.

## Files

```text
code/
├── README.md
├── FUNCTION_LOGIC_GUIDE.md
├── Function.R
├── experiment_utils.R
├── run_experiment.R
├── Matlab_InitialValues/
│   └── exports/YieldsMacro_3regimes_onetree/
│       ├── README_R_INIT_PACKAGE.txt
│       └── init_package.json
└── R/
    ├── collapsed_mu_sampler.R
    ├── collapsed_lambda_sampler.R
    ├── collapsed_macro_q_sampler.R
    ├── chib_sampler.R
    ├── split_q_chib_sampler.R
    ├── tuned_split_q_sampler.R
    └── revision_pipeline.R
```

- `Function.R` contains the complete base state-space, prior, tree, parameter
  summary, and output functions.
- `experiment_utils.R` contains configuration, data, initialization, and
  output helpers.
- `collapsed_mu_sampler.R`, `collapsed_lambda_sampler.R`, and
  `collapsed_macro_q_sampler.R` are the full-chain implementations validated
  by the preceding experiments.
- `chib_sampler.R`, `split_q_chib_sampler.R`, and
  `tuned_split_q_sampler.R` implement the verified split-Q Chib factorization,
  tuned collapsed reduced chains, and complete-conditional adaptive
  quadrature for the lambda ordinate.
- `revision_pipeline.R` performs the two tree-search layers and connects each
  candidate's full chain, own-seed `theta_star`, Chib result, ranking,
  selected tree, and macro-spanning output.
- `run_experiment.R` is the only user-facing execution entry.

The configuration retains the historical
`marglik_lambda_grid_size` column because the common configuration parser
expects it. The revision execution path does not use a lambda grid: the
reported lambda ordinate is calculated by complete-conditional adaptive
quadrature with the tolerance, subdivisions, and mode-scout controls recorded
in the same configuration row.

## Inputs and outputs

The formal configuration is:

```text
configs/experiments_main_results.csv
```

All generated results remain under:

```text
outputs/main_results/<output_tag>/
```

The main log is:

```text
logs/run_3reg_seed1_cp13_23_min60_rho095.outer.log
```

The R program's internal log is:

```text
outputs/main_results/<output_tag>/log.txt
```

Candidate-specific checkpoints and logs are stored below the run output in:

```text
candidates/split_01/candidate_XX/
candidates/split_02/candidate_XX/
```

The final selected splits, tree, parameters, and regime outputs are recorded
in `selected_splits.csv`, `Onetree_paraMCMCsample/RData/`, and
`Onetree_paraMCMCsample/RegimeOutputs/`.

## Runtime and resources

The configuration allows 28 total workers, divided into four Chib workers per
candidate and at most seven simultaneous candidates. The first tree layer has
six legal candidates. Conditional on the verified first-layer winner, the
second layer has seven legal candidates. The layers are necessarily
sequential, while candidates within a layer are parallel.

Based on the completed tests, a full run is expected to take roughly five to
seven hours when the server is otherwise lightly loaded. Actual time depends
mainly on the lambda ordinate and concurrent server load. The program records
the overall and candidate start/end/elapsed times and reports iteration and
ordinate progress.

## Recovery

If the process is interrupted, run the same command again. Full-chain and
reduced-chain checkpoints are candidate-specific, so completed work is reused.
When `STATUS_COMPLETE` exists at the run root, the program refuses to overwrite
the completed result. Existing candidate files are reused only when their
saved split definition, regime assignment, data inputs, seed, MCMC settings,
prior, proposal, and lambda-ordinate settings match the current configuration.
After changing those inputs, use a new `run_id` and `output_tag`.
