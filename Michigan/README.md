# Michigan road-safety application — reviewer material

Companion to *Distribution-Aware Hybrid Neural Learning for Flexible Count Prediction: A Poisson–Tempered Stable Framework*, ASOC-D-26-13535.

## Contents and scope

This archive contains the original Michigan extended-grid regression and hybrid workflows, the Poisson add-on, and their archived 20-split results (seven models, 140 model-level rows). The original final NB2 Neural and Pure PTS Neural source and results were not present in the supplied archive; the two neural implementations are reconstructed and their original split-level values are unavailable. The nine-model reported comparison is provided separately with explicit evidence labels; it is not a fully verified nine-model archive. The preserved canonical PTS mean row uses the validation-selected variance adjustment for DSS. Reference logarithmic scores use the unadjusted probability law.

The workbook contains 33,970 roadway segments; predictors are Length and AADT, response Crashes. Source: [Highway Safety Analytics and Modeling, Exercise 3.1](https://dlord.engr.tamu.edu/highway-safety-analytics-and-modeling/). The included workbook is the author's supplied copy; confirm redistribution permissions before public release. The original workbook can alternatively be obtained from the source site and placed in `data/` under the same filename.

## Execution (MATLAB R2024b)

Open the repository root as the current folder. Run:

```matlab
addpath('matlab');
test_michigan_reviewer();
A = review_saved_results();
[base,extra] = run_michigan_reviewer('quick');
```

The quick mode uses 3,000 rows, one partition, reduced shape grid and reduced training epochs. It is a functionality test, not a numerical reproduction of the full application. For the original full-data protocol use `run_michigan_reviewer('final')` (20 paired splits). The Poisson add-on compares its refitted Poisson anchor to the original archived MAE per split. New results are written to `generated/`; archived results are not overwritten. Use a fresh generated directory to restart with changed settings. No full refit is needed to inspect the archived results.

To recompute seven-model calibration directly from saved predictions without model training:

```matlab
[S,B] = run_michigan_calibration(fullfile(pwd,'results'));
```

The original workflow uses training-only preprocessing, 70/15/15 partitions, seed 20261117 + 100 times split number, a 110-pair coarse grid and local refinement. MATLAB table operations, workbook import, and statistics functions are required. Original PTS hybrid early stopping uses quadratic validation error; the cleaned trainer expresses the same selection rule through the sum of squared residuals with an algebraically equivalent improvement threshold. The Poisson network selects by validation reference likelihood. Changing the hybrid selection criterion to MAE would change the original experiment. The archived numerical values are unchanged; the reformulated stopping rule is equivalent in exact arithmetic, subject to floating-point rounding. The author subsequently completed the mathematical tests and quick run in MATLAB.

## Archived results

`results/results_michigan_extended_final/`: five-model summaries, selected shapes, candidate audit tables.

`results/results_michigan_poisson_addon_final/`: seven-model aggregate and split summaries, Poisson add-on predictions and paired MAE differences.

`results/`: original final test predictions and variance histories for the five base models.

`results/results_michigan_calibration/`: original seven-model calibration results. Squared residuals are retained only where needed for variance calibration, DSS, Pearson diagnostics, or the original training selection criterion.

## Two additional neural models

The reconstructed NB2 neural model uses an intercept-only log-mean network and fixed training-only NB2 size; the reconstructed pure PTS network uses an intercept-only canonical reference, the existing domain-preserving transform, and a separate variance correction. The additional routines follow the corresponding comparator design and existing Michigan training settings; exact original code and split results are unavailable. The author subsequently completed the two additional neural smoke tests and quick run in MATLAB.

```matlab
addpath('matlab');
test_michigan_two_neural();
A = review_reported_comparison();
[R,agg] = run_michigan_two_neural_addon('quick');
```

The quick mode uses one reduced-data partition. Optional `run_michigan_two_neural_addon('final')` fits only these two models on the 20 full-data partitions, reusing the archived shape and NB2 size and checking the original test rows. Generated files are separate from archived values; no other models need to be refitted. Compare any new aggregate with the reported comparison before making claims of numerical reproduction. To verify the original nine-model results, recover the missing original split-level files.

See the root `VERIFICATION.md` for the author-reported local tests and remaining limitations.
