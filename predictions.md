# Predictions

---

## Project A — Gestational Age (GSE149440)

### Initial expectations about metadata (02/12/26)
* **Prediction:** On average, each woman would have around 5 samples. Maybe even closer to 4 samples per woman if there are a substantial number of spontaneous preterm births and early preeclampsia pregnancies as there is less time for them to visit.
* **Reason:** 735 samples / 149 women = ~4.9 samples/woman
* **Outcome:** `woman_id` is only present in the train set metadata so the samples in the test set cannot be attributed to a woman. In the train set however, there are 367 samples and 78 women which means around 4.7 samples per woman. This aligns closely with my prediction. Outside of the control group there are three other pregnancy groups with complications that do lead to earlier visits and thus samples with lower gestational age. These three conditions made up slightly more than half of the total train samples.

### Prediction about gene expression variance by woman vs gestational age (06/12/26)
* **Prediction:** I think the woman a sample came from will explain a larger share of expression variance than gestational age.
* **Reason:** My reasoning is two-fold. I think the biological differences between women is larger than that of gestational age and will thus affect expression more. Also, each woman belongs to one (I would assume technical) batch and thus would also capture the technical variance that carries.
* **Outcome:**
  Across all 32,830 genes, 100.0% have $R^2_{\text{woman}} > R^2_{\text{GA}}$ (Figure A1.3a). The woman variable explains a median of 30.8% of variance (min 11.8%, max 94.5%), whereas linear gestational age explains a median of only 0.2% (max 16.5%). To note though, is that `woman_id` has a higher degrees-of-freedoms and also captures technical batch effects (since every woman belongs to one batch as shown in A1.2). This confirms that individual baseline differences dominate the transcriptome, while the GA signal is weak per gene and is likely concentrated in a small fraction of genes.
* **What this means for the rest of the project:**
* **Validation (Phase 2):** Splitting by sample randomly will leak woman identity as models can likely learn to recognize which woman a sample came from instead of learning gestational age. All splits and CV should keep each woman's samples together.
* **Modelling (Phase 3):** Because number of genes > number of samples (32830 > 367) and 99% of genes have $R^2_{\text{GA}} < 0.056$, naive distance-based or unregularized models on all genes will be overwhelmed by woman-specific variation. Strong regularization and/or in-fold feature selection will be needed.


### Split by sample or woman (06/12/26)
* **Predictions and Reasons:**
  * Splitting by woman makes more sense in practical usage as the model will most likely be used to assess new patients, whose data is not in the training data, as opposed to return patients.
  * Random 5-fold CV (by sample) will produce lower errors than woman-grouped 5-fold CV for expression-based models due to leakage, while DummyRegressor will show almost no gap because it ignores expression and only predicts the training mean.
  * In particular, I think the distance-based models like the kNN regressor and SVR (RBF) will be fairly optimistic and perform poorly for woman-grouped splits as the distance across 32380 genes will be large as it is affected by individual-specific expression. In a random split, the samples that are closer to a point will very likely be from the same woman, allowing the model to learn GA from something like condition instead of genuine biological signal.
  * Ridge regression should achieve the lowest woman-grouped error among the baselines because it linearly weights the small subset of GA-correlated genes while shrinking noisy genes.
* **Outcome:**
  * Running A2.2 confirmed woman fingerprinting due to leakage. Under a random split, 97% of test samples have a same-woman sibling in training, and 35.69% have a same-woman sample as their nearest neighbour as opposed to 0% under `GroupKFold`. However, in A2.1 the error gaps were smaller than predicted. The Ridge regressor showed a **+0.270 RMSE / +0.512 MAE** optimism gap, the SVR (RBF) showed barely any gap and had the lowest errors, and the kNN regressor showed virtually no gap while barely beating the Dummy regressor.
  * To note, unlike repeated samples with a fixed label, a woman's ~5 blood draws occur at different gestational ages across pregnancy. Thus, matching another visit from the same woman does not give the same GA. On the other hand, the Ridge regressor was most likely under-regularized for 32830 features. Despite the baseline gaps, splitting by woman remains sensible as real test samples come from new patients not in the training data.


### Model family performance on gestational age (29/12/26)
* **Prediction:** I expect the sparse regularised linear models like Lasso to get the lowest woman-grouped RMSE, alongside a properly tuned Ridge model with an appropriate alpha. SVR and tree models like random forest somewhere in the middle, and kNN last.
* **Reason:** With 32,799 genes and only ~294 training samples per fold (p >> n), regularised linear models should perform better than more flexible models since there are too few samples to separate signal from noise. As shown in A1.3, GA explains very little of most genes (median R² = 0.002, max = 0.165) while woman/indentity explains more (median R² = 0.308). Thus, I expect the L1 penalty to help by setting most uninformative genes to 0. This can also be seen in the results in A2.1 and A2.3 where Ridge with alpha = 1 on all genes was the worst baseline (10.94 weeks), but dropped to 7.26 weeks with only 10 genes selected in-fold, so the problem seems to be too little regularisation rather than linearity. kNN should do the worst as its distances weight all genes equally which will suffer under the curse of dimensionality and inherent biological differences between women.
* **Outcome:**
Initially, Lasso performed the best with `6.782 ± 0.488w` RMSE and using 45–67 non-zero genes and kNN, expectedly, performed the worst with `8.101 ± 0.261w` RMSE and barely beat the Dummy regressor at `8.381 ± 0.400w`. Random forest `(7.566 ± 0.316w RMSE)`, Ridge `(7.419 ± 0.455w RMSE)`, and SVR `(7.201 ± 0.530w RMSE)` did alright. I then decided to add SelectKBest as a form of feature filtering to Random forest, Ridge, and SVR, which substantially improved their scores to `(6.775 ± 0.421w RMSE)`, `(6.807 ± 0.738w RMSE)`, and `(6.777 ± 0.395w RMSE)` respectively. This brought them practically in line with Lasso at the top of the pack.


### 20-gene panel model (31/12/26)
* **Prediction:** I expect the 20-gene panel to perform worse (higher RMSE) than the full Lasso model. However, I think the degradation in performance will only be modest as Ridge with only 10 in-fold genes already reached 7.26 weeks (Table A2.3). Since I will be testing two selectors for the gene panel, SelectKBest and a Lasso selection, I think the Lasso selection will perform better as chooses genes together, while SelectKBest chooses based on correlation to GA irrespective of any possible gene interactions
* **Reason:** The reference Lasso model uses 45-67 non-zero genes which appears to be the optimal range (Table A3.1d). Thus, limiting the number of features to 20 should remove some informative genes.
* **Outcome:**
`Lasso + Ridge` performed better and got an `7.018 ± 0.492w` RMSE (using 13–20 genes per fold) which is a rather modest loss of `+0.236 ± 0.127w` compared to the full Lasso reference model (`6.782w`). `SelectKBest + Ridge` on the otherhand, performed worse at `7.305 ± 0.511w` RMSE, which could imply that the L1 regularization does help avoid keeping redundant or correlated genes in the 20 gene panel.


### Residuals across gestational age (31/12/26)
* **Prediction:** I think the model will predict higher GA for early samples and lower for late samples, so the residual will slope upwards against true GA.
* **Reason:** I think the safest way for a model optimise is to pull estimates to the average by deafult hence the prediction.
* **Outcome:** Early samples had high predicted GA and late samples had low predicted GA. Thus, the residual slopes upwards against true GA (Figure A4.1).


### Do complicated pregnancies look older? (01/01/27)
* **Prediction and reason:** I expect complicated pregnancies to look younger in general as the normal pregnancies tend to have later samples (Figure 1.2a). At matched GA, I think complicated pregnancies will have larger residuals compared to normal pregnancies as I expect the model to model normal pregnancies better.
* **Outcome:** Both complicated pregnancy groups had more negative (`true − predicted GA`) residuals (`Table A4.2`, `Figure A4.2`).
  * Preterm births were predicted to be 1.90 weeks older at the median than Control ($p = 0.037$).
  * Early preeclampsia showed a similar median shift at 2.17 weeks older, but was not statistically significant ($p = 0.342$) due to the small number of women (`n = 6`).


---


## Project B — Active Tuberculosis (TB) (GSE37250)

### Initial expectations about metadata (02/12/26)
* **Prediction:** The presence of active TB will be skewed towards certain conditions (HIV status) and location.
* **Reason:** The brief states that "HIV status and country both change the blood transcriptome" and recommends us to try a metadata-only model first as baseline
* **Outcome:** The presence of active TB is spread out completely evenly between HIV positive and negative cases in Malawi (41 negative and 41 positive) and almost evenly in South Africa (37 negative and 38 positive). Though, there is a higher portion of active TB in Malawi for both HIV positive and negative samples (42.7% of negative and 43.6% of positive) compared to South Africa (32.5% of negative and 30.4% of positive). There are also less samples in total for Malawi (190) compare to South Africa (239).


### Prediction about what dominates variance (06/12/26)
* **Prediction:** I think country will explain a larger share of expression variance than disease and HIV status.
* **Reason:** Similar to project A, I think the biological differences between people from different countries is bigger and will superseded that from disease or HIV status and thus affect expression more.
* **Outcome:** When coloured by disease, HIV status, and country the PCA plot does not show any clear clusters or separation by disease or HIV status, but there is a distinguishable cluster formed by samples from South Africa. This is also supported by the PC scores (Table B1.3a) as country explains 0.165 of variance of PC2 which is much higher than any variance explained by any variable in both PC1 and PC2.
* **Outcome:** Contrary to my expectations, `country` did dominate the earliest components, and the PCA plots (`Figure B1.3c`) show no clustering by `country` or `hiv_status`, while **`latent TB`** forms a visible cluster along **PC2 (10.7% variance)**, where `disease_state` explains $R^2 = 0.301$ (`Table B1.3a`, separating latent TB from active TB and other diseases). `country`, however, still drives **PC4 ($R^2 = 0.145$) and PC5 ($R^2 = 0.382$)**, and **`hiv_status`** separates cleanly on **PC6 ($R^2 = 0.299$)**. Thus, disease_state drives more global variance than country, though country and HIV both remain strong confounding axes.


### Prediction on cross-country performance (06/12/26)
* **Prediction:** Cross-country performance, such as South Africa to Malawi and Malawi to South Africa, will drop noticeably compared to 5-fold random stratified CV.
* **Reason:** This is because Table B1.3a showed that `country` accounts for substantial global expression variation (16.5% of PC2 and 24.3% of PC6). Such expression differences between cohorts can shift decision boundaries and hurt transfer between countries. I expect Malawi to South Africa to drop suffer a bigger drop in performance due to its smaller training set.
* **Outcome:**
Random 5-fold stratified CV achieved **AUROC = 0.934**. Cross-country transfer dropped substantially in both directions:
  * `Train South Africa → Test Malawi`: **AUROC = 0.806** (−0.128 gap)
  * `Train Malawi → Test South Africa`: **AUROC = 0.821** (−0.113 gap)
The cross-country AUROC drop matched my prediction. However, `South Africa → Malawi` actually dropped slightly more (`−0.128`) than `Malawi → South Africa` (`−0.113`) despite South Africa having more training samples. This might be because Malawi's non-TB `other disease` signature is harder to capture to when trained on South Africa alone.

### Model family performance for active TB (02/01/27)
* **Prediction:** I think all tested models will beat the Sweeney score (0.910) but not substantially. I also expect all models to be fairly close to each other but I give the edge to L2 logistic regression.
* **Reason:** The TB signal is much stronger than the GA signal e.g disease state explains 30% of PC2 (Table B1.3a), whereas GA explained at most 16.5% of any single gene (Figure A1.3a). A relatively strong signal spread over many genes should suit L2 over L1 logistic regression. Also, an untuned logistic regression on all probes already managed to reache 0.934 (Table B2.2).


---
