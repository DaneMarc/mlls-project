# Predictions

---

## Project A — Gestational Age (GSE149440)

### Initial expectations about metadata (02/12/26)
* **Prediction:** On average, each woman would have around 5 samples. Maybe even closer to 4 samples per woman if there are a substantial number of spontaneous preterm births and early preeclampsia pregnancies as there is less time for them to visit.
* **Reason:** 735 samples / 149 women = ~4.9 samples/woman
* **Outcome:** woman_id is only present in the train set metadata so the samples in the test set cannot be attributed to a woman. In the train set however, there are 367 samples and 78 women which means around 4.7 samples per woman. This aligns closely with my prediction. Outside of the control group there are three other pregnancy groups with complications that do lead to earlier visits and thus samples with lower gestational age. These three conditions made up slightly more than half of the total train samples.

---


## Project B — Active Tuberculosis (GSE37250)

### Initial expectations about metadata (02/12/26)
* **Prediction:** The presence of active tubercolosis will be skewed towards certain conditions (HIV status) and location.
* **Reason:** The brief states that "HIV status and country both change the blood transcriptome" and recommends us to try a metadata-only model first as baseline

---
