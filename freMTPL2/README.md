# French motor third-party liability claim frequency (freMTPL2)

MATLAB companion repository for the exposure-aware nine-model comparison in the revised article.

## Data and execution

The supplied `data/freMTPL2freq.csv` is unchanged (678,013 policies). The severity file is not used and is omitted. Check the original dataset redistribution terms before public release. The reported experiment uses a fixed random subset of 100,000 policies, with 20 paired 60/20/20 splits (not the full-data alternative). Target: ClaimNb. Exposure is retained as recorded, including values above one; no count capping or outcome-based sampling.

Use MATLAB R2024b (the reported environment); no Deep Learning Toolbox is needed. Statistics and Machine Learning Toolbox may be required for `prctile`. From the repository root:

```matlab
addpath('matlab');
test_fremtpl2_reviewer();
A = review_saved_results();
[R,S] = run_fremtpl2_quick();
```

The quick mode uses 12,000 policies, one paired split and reduced training/search settings. It is a functionality check, not the reported experiment. To repeat the reported 20 splits only if desired, use `[R,S] = run_fremtpl2_sample_final();`. The default `run_fremtpl2()` now selects this reported protocol. The original pilot and full-data alternatives remain available as separate functions. New outputs are saved under `generated/`, never over the archived results. Checkpoints resume only with identical settings; remove or rename the generated mode folder before a fresh run.

## Methodology

Models: intercept-only Poisson, Poisson GLM, NB2 GLM, canonical PTS GLM,
pure Poisson neural, pure NB2 neural, pure PTS neural, frozen PTS hybrid,
alternating PTS hybrid. All use the same paired test rows and preprocessing.
Poisson Neural here is genuinely pure (intercept-only reference), unlike
the GLM-anchored Poisson neural comparator in the earlier Sales scripts.
Mean networks have two 16-neuron tanh layers, zero initialized last layer,
Adam, common NLL-based early stopping (PTS canonical loss equivalent to
NLL at fixed shape). NB2 neural fixes training-estimated NB2 size k.

Exposure model: let e_i denote observed exposure and r_i annual frequency.
Poisson/NB2: mu_i=e_i exp(eta_i), known log(e_i) offset. NB2 count variance
mu_i+mu_i^2/k with shared size k. Intercept-only rate=sum(y)/sum(e).
PTS: use the infinitely divisible exposure-scaled cumulant e_i K(eta),
K(eta)=1-[1-lambda*expm1(eta)]^alpha. Mean e_i K'(eta), variance e_i K''(eta).
This is an exposure-scaled PTS model, not simply adding log exposure to the
canonical parameter. Exact conditional log PMF uses the exposure-scaled PGF
log G(z)=e_i[K(eta_i+log z)-K(eta_i)] and coefficient recursion. A conservative
training-only rate cap and coefficient shrinkage ensure baseline domain on
all clipped covariates; neural softplus cap ensures admissible eta. This is
safeguarded estimation rather than unconstrained maximum likelihood.
Shape selected by coarse/refined grid on training and validation subsamples
(up to 40,000/20,000 in final) for speed, then baseline refit on full training
partition. Grid is finite; inspect ShapeAudit for boundary solutions.
No test labels used for training, shape selection, or early stopping.

Numeric: VehPower, VehAge, DrivAge, BonusMalus, log1p(Density), clipped at
training 1/99 percentiles, standardized with training means/SDs. Nominal:
VehBrand, VehGas, Area, Region, reference-coded training levels, unseen
mapped to reference. No artificial ordering of these identifiers. Exposure
is assumed known at scoring time; random policy splits measure conditional
within-dataset performance, not prospective temporal validation.

DSS uses corrected variance only for the three PTS neural models; PTS GLM
uses reference variance. Correction is trained separately on DSS with
validation selection including no correction. NLS and zero probabilities
always use reference PMFs, not a fictitious corrected-variance distribution.
DSS may be negative for low-count data: lower is better. MAE alone can
favor underprediction with many zeros; inspect MAE, DSS, NLS and calibration.

## Archived results

`results/` contains the original completed 100,000-policy experiment: 180 split-model rows, nine aggregate rows, descriptive standard deviations, paired differences, 180 calibration files, 20 shape-search audits and 20 preprocessing descriptions. Only excluded evaluation fields/rows have been removed; all retained CSV values are unchanged. Preliminary outputs and old binary checkpoints are omitted.

The optional separate prediction archive contains all 180 original test-prediction CSV files (20,000 observations per split and model). These were independently checked for paired row identity and agreement with archived MAE, reference/corrected DSS and Pearson dispersion. NLS is retained from the original summary; it cannot be recomputed from prediction CSVs alone because they do not store each observed-count probability. The original source routines are preserved except for reporting cleanup, repository paths and the default mode. The archived results are not newly fitted.

The author subsequently completed the smoke tests and nine-model quick run in MATLAB. The final repeated-split experiment need not be rerun to inspect the archived results.

See the root `VERIFICATION.md` for the author-reported local tests and remaining limitations.
