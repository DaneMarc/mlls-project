# Decisions

---

## Project A — Gestational Age (GSE149440)

### 1. No additional log transformation of expression values
Expression values lie in the range of 1.14 and 14.28 with 0 NaNs and 0 zero-variance genes (Fig A1.2d) which suggest they are already log-normalized values.


### 2. Standard scaling genes
Fig A1.2d shows gene standard deviations vary substantially across genes. Standardizing prevents high-variance genes from dominating Euclidean distances and regularization penalties.


### 3. Excluding batch from model predictors
Even though batch is present in test set metadata, Fig A1.2e show that Batch 5 has only 7 training samples (all sPTD) and 67 test samples, and Batch 32 has 32 training samples (all in Control) vs 0 test samples which makes batch confounded with pregnancy group and indirectly with gestational age. In addtion, Fig A1.2f shows that Batch 5 and 32 did not form clusters and mix in evenly with the other batches.


### Using 5-fold Cross-Validation as a standard
Using `GroupKFold` with 5 splits instead of a single train/validation split or 10-fold/leave-one-out CV as the dataset has limited effective sample sizes e.g **78 distinct women** in Project A (`Table A1.1`). A single hold-out split would validate on very few women while discarding 20–30% of scarce training data. 5 folds hold out ~15–16 women per fold while training on ~80% of women (~62 women); $K = 10$ would validate on only ~7–8 women per fold.


### 4. Splitting strategy - Splitting by woman:
Figure A1.3a shows that 100% of genes are explained more by woman identity than gestational age. Table A2.2 also concretely shows that there is substantial leakage in randomly split sets (35.7% same-woman nearest neighbours under random split vs. 0% under grouped split).


### 5. Metrics (RMSE primary, MAE secondary):
In Table A2.1 the disparity in the Ridge regressor errors (grouped RMSE 10.94 vs. MAE 7.51) shows why reporting both matters as RMSE penalizes large outlier errors while MAE shows typical error in weeks.


### 6. Using `SelectKBest(score_func=f_regression, k=k)` for gene selection:
Ranking and selecting the top $k \in \{10, 25, 50, 100, 500\}$ genes using univariate `f_regression` inside `SelectKBest`. `f_regression` computes the univariate linear $F$-statistic $F = \frac{r^2}{1 - r^2}(n - 2)$. Because `Table A1.3` showed that woman identity dominates overall variance (`100%` of genes have $R^2_{\text{woman}} > R^2_{\text{GA}}$), an unsupervised variance filter would mostly select woman-specific genes rather than GA-informative genes. A supervised target-based filter (`f_regression`) isolates the small subset of GA-associated genes ($R^2_{\text{GA}}$ up to `0.165`) cleanly.


### 7. Preprocessing & feature selection strictly inside CV Pipeline:
Table A2.3 and Figure A2.3 show that selecting genes outside CV inflates RMSE by up to 0.61 weeks / 8.23% at k = 25


### 8. Filtering out probes/features with NaN entrez_id in gene_annotations:
Probes with NaN entrez_id values have no gene symbol or description and upon further investigation seem to be associated with background control probes and spike ins. I will filter these out as they are not real features indicative of gene expression.


### 9. Model families, preprocessing and grids for A3.1
Each model family tests an assumption about the GA signal. From Figure A1.3a we know that GA explains little of any single gene, but not whether the signal is spread over many genes or concentrated in a few. Thus, I will be testing the following:
* Ridge: many genes with small GA signal.
* Lasso: a few very informative genes with the rest set to 0.
* SVR (RBF): smooth non-linear signal.
* Random forest: to test thresholds and gene interactions.
* kNN: whether overall similarity helps when generalising to unseen women.

For preprocessing, `StandardScaler` is used in every pipeline (except Random Forest as it is scale invariant) because gene SDs vary (Figure A1.2d), which will affect distances and penalties. In addition, for each model family (except Lasso), I will also add SelectKBest as a feature filter to test how removing noisy genes affects performance. This will be tuned in each training fold.

Hyperparameter grids for A3.1 
Regularization strengths are spaced on a log scale because their effect depends on relative (multiplicative) changes rather than absolute (additive) changes.

* Ridge, alpha = 1e1 to 1e7 (`np.logspace(0, 7, 15)`; 15 values, half a power of 10 apart). alpha = 1 did worse than Dummy (Table A2.1), so I set the starting  start above it. The upper limit is at 1e7 as this is about the total variation in the scaled training data (294 samples × 32,799 genes ≈ 10^7). At that point the penalty outweighs the data and Ridge predicts close to the average GA, so there is no reason to go higher.
* Lasso, alpha = 0.16 to 3.16 (`np.logspace(-0.8, 0.5, 14)`; 14 values, 0.1 power of 10 apart). Every weight is set to 0 at alpha max = 3.4 (~10^0.53) (computed from training data). Thus, I will start the search from just below that (10^0.5) down to about 5% of it where alpha = 0.158 (~10^-0.8).
* SVR, C = 1 to 1000, gamma = 0.01 to 1 times 1/p. C = 1 barely beat Dummy (Table A2.1), so I will try larger values for C. 1/p is the natural scale for gamma as distance grows with the number fo genes.
* kNN, k = 3 to 60. k = 5 barely beat Dummy (Table A2.1), so I try averaging over more samples, up to about a fifth of the ~234 inner training samples. And previous runs hit the edge at 50
* For Random forest I will use two sets of hyperparameters. For the random forest model using all genes, I fix max features to `sqrt` because larger values were too slow. I also set max depth to (5, None) and leaf size to (1, 2, 5) to control overfitting if needed. For the random forest model using SelectKBest, I fix max depth to None as preliminary runs used it on all folds and set max features to (1/3, 2/3, 1) as, again, preliminary runs tended to use 1/3. I use a fixed 200 trees.

For SelectBestK, I set it from 25 - 4000, as previous iterations hit the upper bound I set at 2000 occasionally. For Random Forest, I limit it to 1000 to keep runtime manageable.


### 10 Reference model
I will be using the Lasso model as the reference model from here on out as it performs just as well as the other models using SelectKBest for feature selection but it does it inherently and there are less parameters to tune.


### 11. 20-gene panel model
For the 20-gene panel model, I will be testing two selectors to select the genes for a linear Ridge model as phase A3.1 showed that the model family does not matter as much once relevant genes are selected (Table A3.1a). Also, the Ridge model is used as it is the direct L2 counterpart to the Lasso model we will be using as a reference. I will test the following:
* SelectKBest (`SelectKBest(score_func=f_regression)`) which scores each gene alone
* Lasso (`SelectFromModel(Lasso())`) which chooses genes together and avoids repeating the same information.

SelectKBest keeps 5, 10, 15 or 20 genes. Lasso alpha runs from 0.40 to 2.51 (`np.logspace(-0.4, 0.4, 17)`), and the panel is capped at the 20 genes with the largest weights. To test the stability of the gene selection, I repeat the gene selection on 100 random subsets of 80% of the women. I resample women because samples from the same woman are not independent.


### 12. Residual analysis and correction
I will define residual as `true - predicted` GA. Negative means the sample is predicted to be older than it is and vice versa. From figure A4.1, we can see that the predictions are pulled towards the average GA e.g. early samples are predicted to have higher GA and late samples lower GA. The most direct fix is to undo this. In each outer training fold I fit `predicted = a + b × true` on inner out-of-fold predictions, then apply `(prediction − a) / b` to the test fold. After testing the correction, I decided to continue using the uncorrected Lasso model as the reference due to its lower RMSE (Table A4.1).


### 13. Comparing complicated and normal pregnancies
To be able to match GAs, I only use samples up to 33.4 weeks (last preeclampsia visit). I average the residuals per woman as visits from the same woman are not independent and could inflate p values. PPROM and sPTD are also combined as preterm birth, as in the brief. For the test, I will be using Mann-Whitney U as it doesn't assume a normal distribution and preeclampsia has only 6 women.


### 14. Personalising with the first visit
I only score later visits as the true GA of the first visit is given. Each test woman is fully held out, and only her first-visit GA is used. I fit a linear regression on the training women's later visits, using the Lasso prediction, the first-visit prediction and the first-visit GA and apply it to held-out test women's later visits. Using a learned linear correction rather than something like a fixed offset lets the model subtract part of a woman's baseline (first_pred ≈ −0.33) and anchor on first_ga (≈ +0.44).


---

## Project B — Active Tuberculosis (TB) (GSE37250)


### 1. $\log_2$ transforming probe intensities with an offset of the the training set value minimum + 1 (73.6) (Figure B1.3a):
Table B1.3a Raw expression intensities span `[-72.6, 57967.3]` with 29.1% negative/zero values most likely from background subtraction. Adding the offset before $\log_2$ allows us to log transform the expression values and reduce right skew without introducing `NaN`s.


### 2. Running PCA on centered (unscaled) shifted $\log_2$ expression values (`Figure B1.3b`)
All 47323 probes are already on a common shifted $\log_2$ intensity scale, so there is no unit mismatch. Also mostly-undetected probes (`raw > 0` in $<50\%$ of patients; 13,073 probes = 27.6%) and detected probes have similar median SDs (`0.333` vs. `0.326`, `Figure B1.3b`), detected probes contribute more to the high-SD. Running centered (unscaled) PCA preserves large biological $\log_2$ fold-changes instead of down-weighting them to the same variance as background probes.


### 3. Using Stratified 5-fold Cross-Validation
Using `StratifiedKFold` with 5 splits instead of a single train/validation split or 10-fold/leave-one-out CV as the dataset has limited effective sample sizes e.g. smallest Malawi control cells of **24–28 patients**(`Table B1.1a`). A single hold-out split would validate on very control patients while discarding 20–30% of scarce training data. Under joint `disease_state × hiv_status × country` stratification, $K = 5$ keeps ~5 patients from the smallest class (`24 / 5 ≈ 5`) in every validation fold while training on ~343 patients and $K = 10$ would drop the smallest cell to only 2 patients per fold.


### 3. Using AUROC as evaluation metric for no-training baseline
The Sweeney formula outputs a continuous score with no predefined decision threshold. AUROC allows us to evaluate threshold-free ranking across all possible cutoffs.


### 4. Combining multiple probes mapped to one gene by taking highes-SD probe per gene (Table B2.1c)
For B2.1, I use the single unique probe mapped to each Sweeney gene (`ILMN_2114568` for `GBP5`, `ILMN_1797522` for `DUSP3`, `ILMN_1735930` for `KLF2`). When collapsing multi-probe genes in later phases, I will select the highest-SD probe per gene computed in the training folds. Across the 6,962 multi-probe genes, 946 genes (13.6%) mix an always-detected probe (`raw intensity > 0` in 100% of samples) with a mostly-undetected probe (`raw intensity <= 0` in >50% of samples). Averaging would dilute signal with background noise across almost 1000 genes. While selecting the highest-SD probe inside training folds avoids picking dead/background probes and mostly preserves the signal when multiple probes agree.


### 5. Baseline logistic regression setup (B2.2)
Fitting `make_pipeline(StandardScaler(), LogisticRegression(max_iter=10000))` on $\log_2$-transformed probes. With 47323 features and 429 samples, unpenalized logistic regression fails due to separation, so L2 regularization is necessary. `StandardScaler` is placed inside the `Pipeline` so the L2 penalty treats probes on a comparable scale without leaking validation-fold statistics (`Table B2.2`).


### 6. Validation splitting strategy (B2.4)
Using **5-fold `StratifiedKFold`** stratified jointly on **`disease_state × hiv_status × country`**. `Table B1.1a` shows small Malawi non-TB subgroups (24–28 patients) that could become unbalanced under plain `active_tb` stratification, and `Table B2.2` shows a `0.093–0.119` AUROC drop across countries.


### 7. Leak-free decision threshold selection (B2.3 & B2.4)
Choosing the classification cutoff targeting the WHO minimum (**90% sensitivity**, $\ge 70\%$ specificity) inside each outer training fold using **5-fold inner out-of-fold probabilities**, then applying that fixed cutoff to the outer test fold. `Table B2.3` shows that choosing the threshold directly on the validation fold overstates specificity by **+4.0%** (`0.794` vs. honest `0.753`) and accuracy by **+2.6%**.


### 8. Changes to the protocol before Phase 3
* **For multi-probe genes, I will use the probe with the highest mean instead of highest SD.** I initially chose highest SD to avoid the picking noisy background probes but after log transforming, noise varies as much as real signal. For 1,721 of 6,455 genes it picked a mostly undetected probe (where raw intensity > 0 in less than half of the patients) even though a detected one was available. Highest mean does this for only 2 genes (Table B3.0a).
* **Inner folds:** I did not state if or how my inner folds were being stratified in the policy. I plan to similarly stratify them by disease × HIV × country like the other folds.
* **Sweeney:** in B2.1 I scored all patients at once. I will now score it on each outer test fold so it can be compared with my models fold by fold.
* **Threshold:** I will now rank the TB patients by score and use the score that covers 90% of them. This is because the previous version used in B2.3 skipped a higher valid cutoff in 2 of 5 folds (Table B3.0b).


### 9. Model families, preprocessing and grids for B3.1
**Families.** Each tests a different assumption about the TB signal:
* L1 logistic regression: a few informative probes with the rest set to 0.
* L2 logistic regression: many probes that each contribute a little signal.
* SVC (RBF): smooth non-linear differences between patients.
* Random forest: to test thresholds and interactions between probes.

I leave out LDA because its covariance matrix cannot be estimated reliably with 47323 probes and 429 patients.

**Preprocessing.** StandardScaler is used for all models except random forest, which is invariant to scale. SelectKBest (`f_classif`) is used as feature selection for every model except L1. This is included as in Project A, filtering mattered more than the model family when it came to performance (Table A3.1b).

**Grids.**
* **No. of probes:** 50, 200, 1000, 5000 or all. "All" lets each model decide whether filtering helps. For random forest, I limit it to 1000 to keep the runtime manageable.
* **L1, C = 0.01 to 10:** below C = 0.008 no probe is kept, so I start just above it.
* **L2, C = 0.00001 to 10:** with far more probes than patients I expect to need strong regularisation (small C), so the grid goes far below the default of 1 used in B2.2.
* **SVC, C = 0.1 to 100, gamma = 0.01 to 1 divided by the number of probes:** same rule for gamma as in A3.1, because distances between patients grow with the number of probes.
* **Random forest:** max features `sqrt` or 1/3, leaf size 1, 2 or 5, and 200 trees. Depth is not limited because leaf size already controls overfitting.

If a selected value is at the edge of a grid, I will widen it.

**Scoring.** One threshold will be selected per outer fold (chosen for 90% sensitivity on the training patients) and applied to all test patients. Results will be reported overall and for each HIV group.


