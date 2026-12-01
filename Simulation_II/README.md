# Simulation II — distribution-aware PTS count learning

Companion to *Distribution-Aware Hybrid Neural Learning for Flexible Count Prediction: A Poisson–Tempered Stable Framework* (ASOC-D-26-13535).

## Two distinct components

- `results/`: archived final-run results supplied by the author, filtered to the nine models in the article. Contains 81,000 model–replication rows, 162 aggregate rows, completion information and paired contrasts. Retained numerical values are unchanged.
- `matlab/`: runnable-design reconstruction using recovered PTS training, probability, sampling and estimation helpers. The original replication driver and settings were absent from the supplied source archives. The reconstructed driver is not the original code that produced `results/`; exact numerical agreement is not established. New runs are saved in `reconstructed_runs/`, never over the supplied results.

## Requirements and commands

Target: MATLAB R2024b (the original run used 24.2.0.2712019, PCWIN64). Statistics and Machine Learning Toolbox recommended. No external datasets are required. From the repository root in MATLAB:

```matlab
addpath('matlab');
A = review_saved_results();   % reaggregate the archived final results
test_simulationII();         % smoke test all 18 configurations
run_simulationII_quick();     % 1 replication per configuration, 2 epochs
run_simulationII('pilot');    % 5 replications per configuration, full epochs
run_simulationII_final();     % 500 replications per configuration, full epochs
```

The full design uses 2 scenarios, 3 generating laws and 3 shape pairs (9,000 datasets). Each replication has 1,000 training, 250 validation and 500 independent test observations, shared by all nine models. All neural mean checkpoints are selected by validation MAE; PTS variance corrections are selected by validation DSS. The reference probability law defines NLS. The output includes detailed and aggregate tables, paired contrasts, completion status and restart checkpoints. Failed replications are logged. To start a fresh run, remove the corresponding reconstructed output directory. Never mix checkpoints from different source versions.

## Provenance and reconstruction decisions

The PTS cumulant, Fisher scoring, box constraint, hybrid mean and variance learning routines were recovered from the supplied source package; sampling and GLM helpers were recovered from the Simulation I archive. The scenario equations, sample sizes, architecture, main optimizer settings and replication count follow Section 5.2 and the supplementary material. The base seed follows the final manifest. The exact original seed offsets, NB2 and Poisson neural implementation, PTS cap construction and other unrecorded details could not be recovered. The reconstruction uses an explicit deterministic seed schedule, GLM-anchored log-mean neural corrections for Poisson and NB2 (fixed training-estimated NB2 size), a training-only PTS mean cap based on the 99.5th percentile, five times the mean and 3, and a small positive initialization floor. These choices are documented in the source; they may differ from the original run. The PTS-GLM in Simulation II retains the reference variance. Quintiles are rank groups, including tied fitted means, and reference coverage is computed with the recovered helper.

The author subsequently completed the design smoke tests and quick run in MATLAB. This checks executability, not numerical identity with the archived run. Recover the original replication driver and comparator routines to establish exact reproduction of the archived results. This release is an implementation of the documented experiment, not a claim of exact reproduction of the original numerical tables.

See the root `VERIFICATION.md` for the author-reported local tests and remaining limitations.
