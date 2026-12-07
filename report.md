# Machine Learning for Life Sciences (I003053A) — Phase 1 & 2 Report
**Dane Marc Yap Bagaoisan · 02601769 ·** (https://github.com/DaneMarc/mlls-project)

---

## Project A — Gestational Age from Maternal Blood (GSE149440)

### Main Results (Phases 1 & 2)
* **Data & Confounders (A1.1–A1.2):**  The data consists of 367 training samples from **78 women** (368 unlabeled test samples; 32830 genes I assume are already $\log_2$-normalized in `[1.14, 14.28]`, and 0 NaNs). There are four pregnancy groups consisting of Control (162), PPROM (92), sPTD (79), Early Preeclampsia (34). Complicated pregnancies tend to end earlier and are sampled more sporadically, confounding pregnancy outcome with late GA. There is also a batch variable consisting of integers. Every woman belongs to 1 batch. Most batches are equally split among groups and test/training sets except two. Batch 5 has 7 training samples (all sPTD) vs. 67 test samples (18.2% of test), and Batch 32 has 32 training samples (all Control) vs. 0 test samples. Thus, batch is excluded as a predictor.
* **Woman vs. Gestational Age Variance (A1.3):** **100.0%** of genes have $R^2_{\text{woman}} > R^2_{\text{GA}}$. The woman variable explains a median of 30.8% of variance, whereas linear gestational age explains a median of only 0.2%. Thus, Individual baseline expression dominates the transcriptome.
* **Split Leakage & Mechanism (A2.1–A2.2):** Under random 5-fold CV, **97.0%** of test samples have a same-woman sibling in training and **35.7%** have a same-woman nearest neighbour in expression space, vs. **0.0%** under woman-grouped CV. Baseline RMSE gaps stay modest because a woman's visits occur at different GAs, yet the Ridge still shows +0.27 RMSE / +0.51 MAE optimism:

| Baseline Model (5-fold CV) | Random RMSE | Woman RMSE | RMSE Gap | Woman MAE |
|---|---:|---:|---:|---:|
| Dummy (mean) | 8.402 | 8.381 | −0.020 | 7.031 |
| kNN (n=5) | 8.356 | 8.296 | −0.059 | 6.803 |
| Ridge | 10.669 | 10.939 | +0.270 | 7.508 |
| SVR (RBF) | 8.22 | 8.208 | -0.012 | 6.893 |

* **Feature-Selection Leakage (A2.3):** Selecting top-$k$ GA-correlated genes outside CV inflates Ridge regression RMSE by **+5.8%** at $k=10$, **+8.1%** at $k=25$, and **+0.6%** at $k=50$.

### Frozen Evaluation Protocol — Project A (A2.4)
* **Split:** **5-fold `GroupKFold`** grouped by `woman_id` (~15–16 held-out women/fold), matching real-world use on new patients with standardised folds when testing across models.
* **Metrics & Floor:** Primary **RMSE (weeks)**, secondary **MAE (weeks)**; floor: mean `DummyRegressor` (**RMSE 8.38, MAE 7.03**).
* **Pipeline & Nested Tuning:** scaling, filtering, and gene selection will be done inside a `Pipeline` fit on training folds only. Hyperparameters are tuned via inner **5-fold `GroupKFold`** `GridSearchCV` (`neg_root_mean_squared_error`) inside each outer fold. A fixed `RANDOM_STATE = 15` will be used for reproducibility.

---

## Project B — Active Tuberculosis Blood Signature (GSE37250)

### Main Results (Phases 1 & 2)
* **Design & Metadata Floor (B1.1–B1.2):** 429 training samples (157 active TB, 133 latent TB, 139 other disease; 190 from Malawi and 239 from South Africa. consisting of 47,323 probes) and 108 test samples. The **three smallest cells** are from Malawi non-TB controls: other disease HIV+ (**24**), other disease HIV− (**27**), and latent TB HIV− (**28**), making Malawi subgroup/specificity estimates noisier. Active TB prevalence is higher in Malawi (~43%) than South Africa (~31%), giving the `HIV + country` metadata floor **AUROC = 0.553–0.556**.
* **Preprocessing & PCA (B1.3):** Raw intensities span `[-72.6, 57967.3]` (29.1% $\le 0$). Shifting by $|\min(\text{train})| + 1$ ($\approx 73.6$) before $\log_2$ transforming compresses skew without NaNs. Performing PCA on these values reveal the following: `disease_state` drives **PC2** ($R^2 = 0.301$; latent TB clusters apart from symptomatic patients), `country` drives **PC4–PC5** ($R^2 = 0.145, 0.382$), and `hiv_status` drives **PC6** ($R^2 = 0.299$), dominated by **type-I interferon-stimulated antiviral genes** (`IFI27`, `IFI44L`, `ISG15`, `RSAD2`, `IFIT1/3`, `OAS1/3`, `USP18`, `LY6E`, `IFI6`).
* **Sweeney Score Bar & Multi-Probes Handling (B2.1):** `GBP5`, `DUSP3`, and `KLF2` each map to 1 unique expressed probe. To compress multiple probes per gene, I will select the highest-SD probe per gene inside training folds. Sweeney **AUROC = 0.912 overall** (**0.885** HIV+, **0.935** HIV−).*
* **Cross-Country & Threshold Leakage (B2.2–B2.3):** Logistic regression drops by **0.113–0.128 AUROC** across countries. Per-country scaling fixes sensitivity/specificity miscalibration without improving AUROC (`0.806`, `0.813`), while subgroup AUROC shows differing non-TB *other diseases* drive the ranking drop (Malawi to SA: **0.940** vs. latent TB vs. **0.718** vs. other disease; SA to Malawi: **0.831** vs. **0.779**). Picking the WHO 90%-sensitivity cutoff on validation folds overstates specificity by **+6.6%** and accuracy by **+3.3%**:

| Baseline Logistic Regression (B2.2 & B2.3) | AUROC | Accuracy | Sensitivity | Specificity |
|---|---:|---:|---:|---:|
| 5-fold Stratified CV (default 0.5 cutoff) | 0.934 | 0.837 | 0.797 | 0.860 |
| Train South Africa $\rightarrow$ Test Malawi (−0.128) | 0.806 | 0.705 | 0.915 | 0.546 |
| Train Malawi $\rightarrow$ Test South Africa (−0.113) | 0.821 | 0.741 | 0.613 | 0.799 |
| WHO 90% Sens — val-fold cutoff | 0.934 | 0.858 | 0.904 | 0.830 |
| WHO 90% Sens — train-fold OOF cutoff | 0.934 | 0.825 | 0.930 | 0.764 |

### Frozen Evaluation Protocol — Project B (B2.4)
* **Split:** **5-fold `StratifiedKFold`** jointly stratified on **`disease_state × hiv_status × country`** (keeping  around 5 samples/fold from the smallest Malawi cell).
* **Metrics & Benchmarks:** Primarly **AUROC** (floor: `0.556`; bar: Sweeney `0.912` [HIV+ `0.885`, HIV− `0.935`]) plus **sensitivity & specificity** against the WHO triage minimum (**90% sensitivity, $\ge 70\%$ specificity**), reported overall and separately by HIV status.
* **Leak-Free Thresholding:** Inside each outer training fold, generate 5-fold inner out-of-fold probabilities (avoiding validation leakage), pick the highest cutoff achieving $\ge 90\%$ sensitivity, and apply it to the outer test fold.
* **Pipeline & Nested Tuning:** $\log_2$ transform with an offset; scaling, feature selection, and highest-SD multi-probe collapsing run inside training folds. Inner **5-fold `StratifiedKFold`** `GridSearchCV` (`roc_auc`) tunes hyperparameters inside each outer fold. A fixed `RANDOM_STATE = 15` will be used for reproducibility.

---

## Acknowledgment of AI / LLM Usage
I used Google Gemini for clarifying project expectations and deliverables. I also used it for code debugging, help with plotting, explaining concepts, listing options for decisions, checking for any inconsistencies in the prediction and decision logs, and drafting this report.