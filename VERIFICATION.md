# Verification record — 1 December 2026

This record summarizes the author's MATLAB console reports after cleaning the five individual packages. These are author-reported local tests, not an independent rerun of the complete experiments.

| Experiment | Local test evidence | Archived results | Remaining qualification |
|---|---|---|---|
| Simulation I | Smoke test returned PASS with one caught Euler grid warning; quick run completed 15 configurations × 1 replication with all five estimators | 7,500 datasets and 37,500 model rows verified | Initial warning: Euler grid insufficient, alpha=0.5, lambda=1, rep=1; did not recur in the quick run. |
| Simulation II | All 18 design smoke tests passed; quick run processed all 18 configurations | 162 aggregate rows with R=500; 81,000 model rows in archive | Original driver/settings and some comparator routines unavailable; reconstruction tested, exact equivalence not established. |
| Michigan | Mathematical tests passed; seven base/add-on and two additional neural models completed a quick split | 20 paired splits, 140 original rows | Two neural routines reconstructed; two reported aggregates not independently verified. |
| Sales | Mathematical, encoding, calibration and neural tests passed; all nine models completed quick split | 20 paired splits, 140 original rows | Original additional neural code recovered; two reported aggregates not independently verified. |
| freMTPL2 | Exposure-aware cumulant, PMF and gradient tests passed; all nine models completed a 12,000-policy quick split | 20 paired splits, 180 original rows | Original prediction files optional; NLS cannot be recomputed from prediction CSVs alone. |

## Packaging checks

The five previously tested MATLAB source trees and archived result files are copied without changes. Only individual README provenance notes and repository-level documentation/wrapper are added or updated. No full Monte Carlo or repeated-split experiment is rerun. The combined archive and its file manifest are checked for integrity. The new root convenience function is not independently tested in MATLAB. Individual commands remain the tested fallback.

## Before public release

- Check dataset redistribution terms and choose any appropriate software license.
- Recover the original Simulation II driver/settings and Michigan neural source if available.
- Recover the original 40 split-level records for each of Michigan and Sales (two models × 20 splits).
- Ensure the revised manuscript describes the actual validation criteria and variance adjustments used in the supplied code; no undocumented harmonization is performed here.
- Do not claim exact numerical reproduction of archived results on the basis of quick tests alone.
