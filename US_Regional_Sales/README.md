# US Regional Sales — reviewer reproducibility package

Companion to Distribution-Aware Hybrid Neural Learning for Flexible Count Prediction: A Poisson–Tempered Stable Framework (ASOC-D-26-13535), Section 6.3 / Table 18.

## MATLAB execution

Extract the archive, select its root (containing this README and the data CSV) as MATLAB Current Folder, and use MATLAB R2024b with Statistics and Machine Learning Toolbox. Run:

```matlab
clear all
addpath('matlab');
test_sales_reviewer_package();
A = review_saved_results();
B = review_reported_comparison();
[base,extra,agg] = run_sales_nine_models_quick();
```

The quick run uses one paired split of 3,000 records and reduced training and search budgets. It runs the seven original models first, then the two additional neural routines using the same saved quick shapes and partitions. It is a functionality check, not the article's final experiment. No repeat of the full experiment is needed to inspect archived results.

Optional calibration from archived predictions (no refitting):

```matlab
[S,B] = run_sales_calibration(fullfile(pwd,'results'),20);
```

Optional full run: `run_sales_reviewer_final()` refits the seven models; `run_sales_two_neural_addon('final','order_time')` fits only the two additional models using archived final partitions and shapes. Outputs are written to separate generated directories. The original archived results are under `results/`. Use a clean working directory when changing settings; shape search resumes existing checkpoints in generated folders.

## Data and protocol

Source: https://www.kaggle.com/datasets/dorothyjoel/us-regional-sales (US Regional Sales, 7,991 recorded orders). Verify source redistribution permissions before public release; if necessary distribute a download instruction instead of the CSV. Response: Order Quantity. The order-time setting excludes delivery duration. Numeric inputs are clipped and standardized using training rows; categorical inputs are frequency-grouped one-hot indicators, with unseen/rare labels pooled into OTHER. Five categorical groups retain up to 20, 30, 20, 4 and 6 levels. Twenty paired 60/20/20 partitions use Twister seed 20261117 + 100*split. Full PTS shape search uses 110 initial candidates, local refinement, and validation reference log score. See `sales_joint_settings.m` for the numerical settings.

All mean networks use two hidden layers of 16 tanh units. Poisson Neural uses a frozen GLM offset; NB2 Neural uses an intercept-only initialization and training-only fitted NB2 size; Pure PTS Neural uses an intercept-only reference. Original neural validation criteria are preserved: Poisson/NB2 reference likelihood and PTS quadratic validation error. The latter is expressed in squared-error coordinates with the original absolute improvement threshold transformed algebraically. This is not a change to the training objective or a claim of identical criteria across models. The separate variance adjustment is selected on validation DSS and does not define a new PMF; reference NLS uses the corresponding probability law. The archived canonical PTS row also uses the selected variance adjustment for DSS. Repeated splits overlap; paired summaries are descriptive.

## Evidence and files

- `matlab/`: original seven-model routines and original additional neural routines recovered from the supplied nine-model source archive, with evaluation-only cleanup and wrappers. The author subsequently completed the smoke tests and nine-model quick run in MATLAB.
- `results/`: original 20-split summaries, selected shapes, shape audits, 140 prediction files, paired summaries and calibration files. Retained values are unaltered; archived MAE and DSS were independently checked against the predictions. NLS aggregates were checked against the split-level summary.
- `reported/`: rounded Table 18 values for NB2 Neural and Pure PTS Neural, not independent experimental records. Their original 40 split-level rows and prediction files were not present in the supplied archives. Do not treat this table as independently verified or infer individual splits from it. The additional routines can be run separately if desired.

The final comparison reports MAE, DSS and reference negative logarithmic score. Variance calibration retains squared residuals because they are necessary for dispersion diagnostics. No new model results have been substituted for the original archived values.

See the root `VERIFICATION.md` for the author-reported local tests and remaining limitations.
