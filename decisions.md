# Decisions

---

## Project A — Gestational Age (GSE149440)

### 1. No additional log transformation of expression values
Expression values lie in the range of 1.14 and 14.28 with 0 NaNs and 0 zero-variance genes (Fig A1.2d) which suggest they are already log-normalized values.


### 2. Standard scaling genes
Fig A1.2d shows gene standard deviations vary substantially across genes. Standardizing prevents high-variance genes from dominating Euclidean distances and regularization penalties.


### 3. Excluding batch from model predictors
Even though batch is present in test set metadata, Fig A1.2e show that Batch 5 has only 7 training samples (all sPTD) and 67 test samples, and Batch 32 has 32 training samples (all in Control) vs 0 test samples which makes batch confounded with pregnancy group and indirectly with gestational age. In addtion, Fig A1.2f shows that Batch 5 and 32 did not form clusters and mix in evenly with the other batches.


### 4. Splitting strategy (GroupKFold, 5 folds, grouped by woman_id):
Figure A1.3a shows that 100% of genes are explained more by woman identity than gestational age. Table A2.2 also concretely shows that there is substantial leakage in randomly split sets (35.7% same-woman nearest neighbours under random split vs. 0% under grouped split).


### 5. Metrics (RMSE primary, MAE secondary):
In Table A2.1 the disparity in the Ridge regressor errors (grouped RMSE 10.94 vs. MAE 7.51) shows why reporting both matters as RMSE penalizes large outlier errors while MAE shows typical error in weeks.


### 6. Preprocessing & feature selection strictly inside CV Pipeline:
Table A2.3 and Figure A2.3 show that selecting genes outside CV inflates RMSE by up to 0.61 weeks / 8.23% at k = 25


---

## Project B — Active Tuberculosis (TB) (GSE37250)


### 1. $\log_2$ transforming probe intensities with floor at 1.0:
Raw Illumina intensities span `[-72.6, 57967.3]` with 29.1% negative/zero values most likely from background subtraction. Flooring at `1.0` before $\log_2$ allows us to log transform the expression values and compress the right skew without introducing `NaN`s.


### 2. Running PCA on unscaled $\log_2$ expression values:
Because all probes already share common $\log_2$ intensity units and almost a third of the values are low-variance background noise, dividing every probe by its standard deviation (using StandardScaler) would amplify thousands of unexpressed noisy probes to the same weight as genuinely expressed immune genes. Thus, it seems best to run PCA directly on unscaled $\log_2$ expression values.