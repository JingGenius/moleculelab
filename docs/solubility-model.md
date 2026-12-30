# Aqueous solubility model: evaluation (full edition only)

Date: 2026-12-28. Script: `tools/train-solubility.py` (reproduces every number below; counts in `models/report.json`).

## What it is
A random forest (30 trees, min leaf size 5, 30% of features per split) that estimates log10 aqueous solubility (logS, mol/L) from nine RDKit descriptors and a 1024-bit Morgan fingerprint (radius 2). It runs in the browser; the model file is `models/solubility-model.json` (445 KB). Similarity to the training set uses `models/solubility-ad.json` (2.1 MB, loaded only when the estimate is shown).
Results are always labelled "model estimate", not a measurement.

## Data
AqSolDB (Sorkun, Khetan and Er, Sci. Data 2019, 6, 143; Harvard Dataverse doi:10.7910/DVN/OVHAW8, CC0 1.0). 9,982 rows, of which 7,828 molecules remained after keeping neutral single-component organic molecules (elements H B C N O F Si P S Cl Br I), removing duplicates and dropping 20 molecules whose recorded values differ by more than 1 log unit. Details in `DATA-CHECKS.md`.

## Split
Bemis-Murcko ring-scaffold split, 80/10/10, seed 42. Train 6,241, validation 799, test 788. No ring scaffold is shared between train and test. Settings were chosen on the validation set (RMSE 1.04); the test set was used once.

## Test results (788 molecules, 2,000 bootstrap resamples)
| Model | RMSE (95% interval) | MAE | R2 |
|---|---|---|---|
| Random forest, descriptors + Morgan bits (used) | 0.98 (0.90-1.05) | 0.72 | 0.82 |
| Ridge, nine descriptors (the earlier page model type) | 1.52 (1.25-1.89) | 1.04 | 0.56 |
| ESOL equation (Delaney 2004 coefficients) | 1.55 (1.26-1.93) | 1.05 | 0.54 |
| Linear fit on Crippen LogP only | 1.55 (1.39-1.75) | 1.17 | 0.54 |

74% of the random-forest estimates are within 1 log unit (10-fold) of the recorded value.

## Why the old 0.91 was optimistic
The earlier page quoted RMSE 0.91 for the ridge model on the Huuskonen train/test split, where test molecules have close relatives in training. A random forest trained without the Huuskonen test molecules reaches RMSE 0.57 on 239 of them (ESOL equation 0.98 on the same molecules). The scaffold split is harder and closer to using the tool on a new molecule, so 0.98 is the figure to quote.

## Applicability hint
Maximum Tanimoto similarity (Morgan radius 2, 2048 bits) of each test molecule to the training set:

| Similarity | n | RMSE | within 1 log unit |
|---|---|---|---|
| < 0.4 | 209 | 1.08 | 69% |
| 0.4-0.5 | 181 | 0.99 | 76% |
| 0.5-0.6 | 210 | 0.91 | 77% |
| 0.6-0.7 | 81 | 0.77 | 78% |
| 0.7-0.8 | 46 | 0.83 | 72% |
| 0.8-1.0 | 61 | 1.14 | 72% |

Error depends only weakly on similarity (the highest bin is not the best and is small), so the page shows the molecule's own bin and a caution only below 0.4. Descriptor ranges of the training set are also checked.

## Natural-product-like molecules (report only, nothing tuned)
Validation plus test molecules: glycoside-like n=16, RMSE 0.81; steroid/terpenoid-like n=50, RMSE 0.60; flavonoid-like n=0 (no evaluation possible). These molecules come from AqSolDB itself; they were not checked against the literature one by one, so this is not an independent validation for natural products.

## Browser parity
50 test molecules: the browser (RDKit MinimalLib 2025.03.3 bundled with the site) and Python agree to a maximum difference of 0.00012 logS; nearest-neighbour similarity is identical.

## Not done
Lipophilicity (LogD) model: not built, and dropped by decision on 2026-12-29. The AstraZeneca/ChEMBL data could not be fetched from the work environment, and its CC BY-SA 3.0 licence was not judged against this repository's terms. The property page keeps only the aqueous solubility model. Basic edition unchanged.
