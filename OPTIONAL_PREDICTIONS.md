# Optional insurance test predictions

The main repository contains the complete split-level and aggregate summaries, calibration files, shape audits and code. The original 180 insurance test-prediction CSVs are distributed separately as four ZIPs, five splits per archive:

- `freMTPL2_predictions_01_05.zip`
- `freMTPL2_predictions_06_10.zip`
- `freMTPL2_predictions_11_15.zip`
- `freMTPL2_predictions_16_20.zip`

Extract each archive into the `freMTPL2/results/` directory if you want the optional predictions alongside the original results. Each ZIP contains a `predictions/` directory. The combined reviewer archive does not embed those large files. They are not required for the smoke tests, quick run, or reading archived summaries. Check redistribution terms before posting them publicly.
