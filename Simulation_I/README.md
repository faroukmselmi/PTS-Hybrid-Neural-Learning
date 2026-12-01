# Simulation I — PTS regression and quasi-likelihood

Companion repository for *Distribution-Aware Hybrid Neural Learning for Flexible Count Prediction: A Poisson–Tempered Stable Framework* (ASOC-D-26-13535), Farouk Mselmi.

## Design

Five generating mechanisms (canonical PTS, Poisson, NB2, log-mean PTS, and log-mean NB with PTS-matched moments) are crossed with three parameter pairs: (0.2, 20), (0.5, 1), (0.8, 5). The final study uses 500 replications per configuration, 1000 training and 500 test observations, and five estimators (exact canonical PTS, Euler canonical PTS, log-link PTS-type quasi-likelihood, Poisson GLM and NB2 GLM). PTS shape parameters are fixed at the generating values. The seed, Euler grid and numerical algorithms are unchanged in final mode. See Section 5.1 of the article and Section S3 of the supplement.

## MATLAB usage

Use MATLAB R2024b (the reported release). Extract the archive, set Current Folder to this repository and run:

```matlab
addpath('matlab');
A = review_saved_results();  % inspect archived final results; no fitting
plot_saved_results();       % optional: regenerate four diagnostic figures
```

To check execution on a small scale:

```matlab
test_sim1_revision();
run_simulationI_quick();    % one replication in each of the 15 configurations
```

Optional commands: `run_simulationI_pilot()` (five per configuration), `run_simulationI_final()` (500 per configuration). Quick and pilot modes retain the final sample sizes, design and Euler grid, changing only the replication count. No full rerun is necessary to inspect the archived results. No external dataset is needed. The code uses MATLAB tables, random generators, fminsearch and plotting; no external packages are intended to be required.

## Repository contents

- `matlab/`: original numerical routines, cleaned Simulation I driver and aggregation, sanity check and saved-results utilities.
- `results/`: final archived replication-level and aggregate tables, completion and estimator-validity reports, paired Monte Carlo contrasts, and publication tables. The retained values come directly from the final gridfix run, not from a new simulation.
- `generated_results/`: created locally by MATLAB, excluded from version control. Fresh runs never overwrite the archived tables. Checkpoints enable resumption; remove the corresponding generated mode directory before a fresh run after changing the code or design.

The final archive contains 7,500 datasets, 37,500 model-level records and 75 aggregate rows. MAE_Y measures observed-count absolute error; MAE_TrueMean measures recovery of the true conditional mean. DSS measures conditional mean–variance adequacy; NLS uses the reference probability law (including for quasi-likelihood predictors). Zero/tail probabilities, variance calibration, and supplementary reference interval diagnostics are retained. The four diagnostic figures can be regenerated from the archived results. Figure numbering in the script differs from the order in the manuscript: Euler accuracy corresponds to Figure 4, paired MAE to Figure 1, paired DSS/NLS to Figure 2, and variance calibration to Figure 3.

## Provenance and scope

This release retains the supplied final numerical implementation and removes unused output metrics and earlier runs. Original binary checkpoints are omitted because the complete final replication-level tables are provided. The shared utility files retain their original names for compatibility. The author subsequently executed the supplied tests and the quick run in MATLAB; see the root verification record. The archived outputs were checked for completeness and preserved without recalculating numerical values. The full Monte Carlo experiment was not repeated.

See the root `VERIFICATION.md` for the author-reported local tests and remaining limitations.
