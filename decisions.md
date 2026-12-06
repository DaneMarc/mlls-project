# Decisions

---

## Project A — Gestational Age (GSE149440)

### [DA-01] No additional log transformation of expression values
Expression values lie in the range of 1.14 and 14.28 with 0 NaNs and 0 zero-variance genes (Fig A1.2d) which suggest they are already log-normalized values.


### [DA-02] Standard scaling genes
Fig A1.2d shows gene standard deviations vary substantially across genes. Standardizing prevents high-variance genes from dominating Euclidean distances and regularization penalties.


### [DA-03] Excluding batch from model predictors
Even though batch is present in test set metadata, Fig A1.2e show that Batch 5 has only 7 training samples (all sPTD) and 67 test samples, and Batch 32 has 32 training samples (all in Control) vs 0 test samples which makes batch confounded with pregnancy group and indirectly with gestational age. In addtion, Fig A1.2f shows that Batch 5 and 32 did not form clusters and mix in evenly with the other batches.
