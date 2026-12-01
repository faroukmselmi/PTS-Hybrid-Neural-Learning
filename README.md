# Distribution-Aware Hybrid Neural Learning for Flexible Count Prediction: A Poisson–Tempered Stable Framework

**Author:** Farouk Mselmi  
**Manuscript:** ASOC-D-26-13535, revised submission to *Applied Soft Computing*  
**Repository snapshot:** 1 December 2026

MATLAB research code and archived experimental results accompanying the revised manuscript. The framework combines canonical Poisson–Tempered Stable (PTS) regression, PTS-type quasi-likelihood, domain-preserving neural mean learning and separate conditional variance correction. Evaluation uses mean absolute error (MAE), Dawid–Sebastiani score (DSS) and reference negative logarithmic score (NLS). Lower values are preferable for all three. Squared residuals are retained when required for DSS, variance diagnostics or the original validation selection rule. The separate variance adjustment does not define a new probability mass function.

## Repository layout and article correspondence

| Directory | Manuscript | Experimental design | Archived evidence |
|---|---|---|---|
| [Simulation_I](Simulation_I/) | Section 5.1, Tables 4–9, Figures 1–4 | 15 configurations × 500 replications; five estimators | 7,500 datasets; 37,500 model-level rows |
| [Simulation_II](Simulation_II/) | Section 5.2, Tables 10–16, Figure 5 | 18 configurations × 500 replications; nine models | 9,000 datasets; 81,000 model-level rows |
| [Michigan](Michigan/) | Section 6.2, Table 17 | 33,970 segments; 20 paired splits | 140 original model-level rows; two additional reported aggregates |
| [US_Regional_Sales](US_Regional_Sales/) | Section 6.3, Table 18 | 7,991 orders; 20 paired splits | 140 original model-level rows; two additional reported aggregates |
| [freMTPL2](freMTPL2/) | Section 6.4, Table 19 | 100,000 sampled policies from 678,013; 20 paired splits | 180 original model-level rows |
| [Supplementary_Material](Supplementary_Material/) | Sections S1–S7 | Derivations, numerical settings and algorithms | Original supplied PDF |

Each experiment has its own README, MATLAB directory, and archived results. The original numerical result files are preserved from the individual cleaned packages. Across the five packages, 118,960 archived model-level rows are available (excluding aggregate-only records).

## Requirements

MATLAB R2024b (24.2.0.2712019, Windows 64-bit in the reported environment). Statistics and Machine Learning Toolbox is recommended; see each directory for specific requirements. The neural routines use explicit numerical updates rather than requiring Deep Learning Toolbox. Simulations need no external dataset. The application data are supplied in their respective directories. The supplementary PDF reports the computational environment and numerical settings.

## Inspect the archived results without fitting

From the repository root in MATLAB:

```matlab
A = review_all_saved_results();
```

This convenience function calls each directory's own results reader and returns a structure with five tables. Michigan and Sales return comparisons with explicit evidence labels, distinguishing the seven archived models from the two aggregate-only rows. The wrapper is newly added and has not been locally tested in MATLAB; the individual readers were tested by the author. If needed, use the individual commands below.

## Quick execution and independent verification

**Use a fresh MATLAB session for each directory.** Several directories contain helpers with identical filenames; do not add the entire repository recursively to the MATLAB path. Set MATLAB Current Folder to the named experiment directory (not its `matlab` subdirectory), then execute the commands in the relevant block. All quick runs use reduced experimental budgets or replication counts and write new results separately. No full rerun is necessary to inspect the archived tables.

### Simulation I
```matlab
addpath('matlab');
test_sim1_revision();
A = review_saved_results();
run_simulationI_quick();
% Optional: plot_saved_results();
```

### Simulation II
```matlab
addpath('matlab');
test_simulationII();
A = review_saved_results();
run_simulationII_quick();
```

### Michigan
```matlab
addpath('matlab');
test_michigan_reviewer();
test_michigan_two_neural();
A = review_reported_comparison();
[base,extra] = run_michigan_reviewer('quick');
[R,agg] = run_michigan_two_neural_addon('quick');
```

### US Regional Sales
```matlab
addpath('matlab');
test_sales_reviewer_package();
A = review_reported_comparison();
[base,extra,agg] = run_sales_nine_models_quick();
```

### freMTPL2
```matlab
addpath('matlab');
test_fremtpl2_reviewer();
A = review_saved_results();
[R,S] = run_fremtpl2_quick();
```

Full experiment entry points are documented in each directory. Generated outputs and restart checkpoints are separate from archived results. A quick run is a functionality test, not proof of identical numerical reproduction of a full experiment.

## Reproducibility and provenance

All five individual packages passed author-reported local quick execution. Simulation I had one caught Euler grid warning in an initial smoke test; it did not recur in the quick run. Simulation II contains a reconstructed driver and settings, not the exact original driver. Michigan's additional NB2 Neural and Pure PTS Neural implementations are reconstructed; their original split-level files are missing. Sales has the original recovered additional neural routines but lacks their original split-level files. The reported aggregate values for these four model/application combinations are explicitly marked and must not be represented as independently verified split-level results. For Michigan and Sales the original quadratic validation criterion is retained algebraically to preserve the original selection rule; this is not validation MAE. The canonical PTS row uses a validation-selected variance adjustment for DSS in those two applications, but not in freMTPL2. See [VERIFICATION.md](VERIFICATION.md) and individual READMEs for further details. The full experiments were not rerun during packaging.

## Data access and distribution

- Michigan: [Highway Safety Analytics and Modeling, Exercise 3.1](https://dlord.engr.tamu.edu/highway-safety-analytics-and-modeling/).
- Sales: [US Regional Sales dataset](https://www.kaggle.com/datasets/dorothyjoel/us-regional-sales).
- Insurance: freMTPL2 claim-frequency data, supplied as `freMTPL2/data/freMTPL2freq.csv`.

The supplied datasets are included for reviewer use. Verify the original dataset redistribution terms before publishing them on an unrestricted public repository. If necessary remove the data copies and direct readers to the original sources. No blanket software or data license is asserted; a code license may be selected by the author before public distribution. The optional original insurance prediction archives are distributed separately because of their size; see [OPTIONAL_PREDICTIONS.md](OPTIONAL_PREDICTIONS.md).

## Citation

If citing this research, use the manuscript title and author above. The manuscript is under revision; no publication date, DOI or acceptance is asserted. See `CITATION.cff` for software citation metadata.
