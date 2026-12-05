# Reviewer response — draft to finalize only after successful runs

We thank the reviewer for identifying the need to distinguish the respective contributions of the PTS observation model, nonlinear feature learning, and additional variance flexibility. In the revised main experiment, conventional Poisson and NB2 regressions and neural competitors are evaluated on common raw covariates and paired data partitions. In addition, [after successful runs: we conducted a complementary paired Monte Carlo investigation, reported in Section 5.2.7 and Supplement S8].

[After successful runs: In Scenario A, we fitted an oracle expanded canonical PTS-GLM containing the three true nonlinear transformations, with all regression coefficients estimated from training data. We also included a matched raw-covariate canonical PTS benchmark under the same likelihood and support constraints. The oracle is intentionally supplied with knowledge of the generating structure, unlike the neural models.]

[After successful runs: We further considered a Poisson tree-boosting benchmark, compared pure and GLM-anchored Poisson and NB2 neural models, and evaluated the separate contributions of the neural mean and excess-dispersion corrections. Sensitivity to training sample size (500, 1000 and 5000) and network width (8, 16 and 32 units per layer) was investigated in both scenarios under the representative genuine PTS configuration.]

[Insert actual paired results, Monte Carlo uncertainty and any negative findings; state the actual successful replication counts. The supplemental study uses a fresh deterministic simulation design rather than the original archived samples.]
