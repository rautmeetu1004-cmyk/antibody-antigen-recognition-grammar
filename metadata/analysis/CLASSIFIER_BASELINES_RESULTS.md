# Classifier baselines, leakage-safe CV, and calibration (Perplexity #9)

Descriptor matrix 1508 interfaces x 16 features; 5-fold GroupKFold by cluster30; StandardScaler fit **inside** each fold (leakage-safe).

| Model | AUC |
|---|---:|
| **Full (16 descriptors)** | **0.869** [0.851, 0.887] |
| interface size only | 0.690 |
| resolution only | 0.448 |
| target length only | 0.653 |
| mean min dist only | 0.688 |

Balanced accuracy (full) 0.769. Calibration curve: `figures/classifier_calibration.png`.

Each single descriptor discriminates far worse than the full model, so the separability is distributed across many interface properties rather than driven by interface size, resolution, or antigen length. Scaling is fit within folds, so the AUC is not inflated by preprocessing leakage.