# ASOC — Simulation II complementary study

Independent, fresh paired experiments for ASOC-D-26-13535. This package reuses the MATLAB helpers from the supplied ASOC_SimulationII.zip. The supplied archive explicitly describes its driver as reconstructed, with original seeds and comparator source unavailable. Therefore these are **new experiments**, not an exact reproduction of the archived 9,000 datasets. Archived scores are not included, modified, or mixed into paired contrasts. No numerical results are claimed until MATLAB execution succeeds.

## Run in MATLAB R2024b

Extract this ZIP, open its root in MATLAB and run:

```matlab
addpath('matlab');
test_additional;                     % numerical checks + 12-cell smoke test
run_additional('pilot','all');        % 5 replications/cell, full training
run_additional('final','oracle');     % priority: Scenario A, all shapes
run_additional('final','sensitivity');% both scenarios, central shape
% Alternatively, run_additional('final','all');
```

Requires Optimization Toolbox (fmincon) and Statistics and Machine Learning Toolbox (fitrtree, prctile). Smoke runs use two mean/variance epochs, solely to check execution. Pilot/final use recovered training settings (90 mean epochs, 55 variance epochs, patience 18/12, batch 128, learning rate .001, weight decay .00001). MATLAB and Octave were unavailable during packaging; execution has not been verified. Run the smoke test before the pilot/final. If a failure occurs, inspect `.FAILED.txt` and rerun after resolving it. Check `Completion.csv`; do not report incomplete cells as complete. Remove a mode's output folder before rerunning after source/settings changes. Do not run two processes against the same output directory.

## Experimental design

* Oracle: Scenario A, genuine PTS, three shape pairs, 500 replications, training 1000, validation 250, test 500, width 16. The exact raw and expanded canonical GLMs are fitted using a common constrained likelihood optimization (fmincon) with a conservative deterministic feature-box constraint. The expanded model receives the three known nonlinear terms separately and estimates all eight coefficients. Neither exact-support GLM uses the response-dependent hybrid cap. The existing reconstructed capped GLM is also reported separately. The oracle is an informed benchmark, not a deployable raw-feature competitor. The box constraint can be conservative, and should be disclosed. The comparison is within the fresh paired datasets.
* Sensitivity: both scenarios, genuine PTS, (alpha,lambda)=(.5,1), 100 replications, n=500/1000/5000 at width 16 and width=8/16/32 at n=1000. Two tanh hidden layers. Both mean and variance network widths change together. Training samples are nested prefixes within a replication; validation and test are independently generated and held fixed across sizes/widths. The first 100 replications of the shared Scenario A reference cell are used in sensitivity summaries. Total distinct final datasets: 2400 (1500 oracle + 1000 sensitivity - 100 shared).
* Ablation: capped canonical PTS GLM, GLM with separate variance correction, frozen/alternating/pure PTS neural mean only, and the same fitted means with variance correction. Mean-only and corrected rows reuse exactly the same fitted mean and reference probability law. The latter correction is selected using validation DSS (zero correction permitted). Reference NLS must be identical for each mean-only/full pair.
* External nonlinear models: Poisson and NB2 GLMs; pure and GLM-residual Poisson/NB2 neural models (fixed training-estimated NB2 size for neural variants); and Poisson Newton tree boosting at the reference n=1000, width=16 cells. Boosting uses weighted regression trees approximating the Newton update for Poisson loss, shrinkage .05, candidate maximum splits 3/7/15, min leaf 20, maximum 100 trees, validation Poisson NLS selection, bounded log predictions. This is an independent nonlinear count-mean benchmark, not a claim of optimal tuning. Neural models use validation response MAE, following the recovered workflow. Boosting is not run for the width/size perturbations; it has no neural width parameter.

All experiments use raw covariates except the explicitly labeled oracle. The seed schedule is new and documented in additional_one.m. Models share the same samples and no test responses enter fitting or validation selection. PTS shape parameters are fixed at the generating values. The preserved GLM/NN helpers are from the supplied reconstructed implementation and may differ from the original final run.

## Outputs

`additional_results/{smoke,pilot,final}/` contains one checkpoint per successful replication, failed-run text logs, a manifest, and:

- `Detailed.csv`: replication-level metrics and data seeds.
- `Oracle_Aggregate.csv`: model means and Monte Carlo standard errors for Scenario A at the reference configuration. In final mode check counts are 500 before reporting.
- `Sensitivity_Aggregate.csv`: first 100 replication summaries at central shape in final mode.
- `All_Aggregate.csv`: all completed rows.
- `PairedContrasts.csv`: paired model contrasts and matched-replication sensitivity contrasts, competitor minus reference; negative differences favor competitor. Confidence intervals use 1.96 Monte Carlo SE (descriptive normal approximation).
- `Completion.csv`: progress against the full planned design; rows for studies not yet run remain incomplete.

Metrics: response MAE (MAE_Y), true-mean MAE (MAE_m), true-mean RMSE (RMSE_m), DSS, reference negative log-score (NLS). All lower is better. The reference NLS excludes the separate PTS variance adjustment. Report both mean recovery and response MAE; the latter targets the conditional median under absolute loss. Sensitivity is local to the chosen shape and genuine PTS generator, not a universal robustness result. Report Monte Carlo counts and intervals, including unfavorable comparisons.

## Manuscript integration after results

Add a short Section 5.2.7 (additional benchmarks and sensitivity) and Supplement S8. Describe the fresh independent design, the oracle's known transformations, same raw inputs elsewhere, the network widths and sample sizes, paired contrasts, the boosting tuning rules, and the mean/variance ablation. Do not imply the new runs used the archived original seeds. No numerical claims or completed-experiment statements should be inserted before inspecting the output. See RESPONSE_TEMPLATE.md.
