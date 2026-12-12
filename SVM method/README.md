# SVM-based Signal Peptide Prediction

**Laboratory of Bioinformatics II | Module 2 | Group 12**  
**Task 1: Binary classification of eukaryotic proteins**

Notebook: `04_SVM_Feature_Engineering_Corrected.ipynb`

## Contents

- [1. Objective and workflow](#1-objective-and-workflow)
- [2. Dataset and input validation](#2-dataset-and-input-validation)
- [3. Feature extraction](#3-feature-extraction)
- [4. Random Forest feature ranking](#4-random-forest-feature-ranking)
- [5. SVM classifier and hyperparameter optimization](#5-svm-classifier-and-hyperparameter-optimization)
- [6. Nested cross-validation](#6-nested-cross-validation)
- [7. Final SVM hyperparameter selection and model training](#7-final-svm-hyperparameter-selection-and-model-training)
- [8. Final feature selection and biological interpretation](#8-final-feature-selection-and-biological-interpretation)
- [9. Independent SVM benchmarking](#9-independent-svm-benchmarking)
- [10. Effect of RF feature selection: k = 68 vs k = 136](#10-effect-of-rf-feature-selection-k--68-vs-k--136)
- [11. Conclusions and limitations](#11-conclusions-and-limitations)
- [12. Reproducibility and generated results](#12-reproducibility-and-generated-results)
- [13. Next steps and guideline alignment](#13-next-steps-and-guideline-alignment)

## 1. Objective and workflow

The aim is to predict whether a eukaryotic protein contains a signal peptide (SP) using its amino acid sequence. The classification is performed with a Support Vector Machine (SVM) using a Radial Basis Function (RBF) kernel. Random Forest (RF) is used as a supervised feature-ranking method, not as the final classifier.

The feature design is motivated by the typical signal peptide architecture: a positively charged N-region, a hydrophobic H-region, and a C-region near the cleavage site that frequently contains small residues. These regions are not explicitly located for individual proteins during prediction. Instead, sequence-derived characteristics of the N-terminus are used as predictors.

The workflow follows the course SVM lecture (slides 30–41) and the benchmarking lecture (slide 3). The additional feature families are part of our group's implementation.

```mermaid
flowchart TD
    A[Non-redundant dataset: 9832 proteins] --> B[Training: 7864 proteins]
    A --> C[Held-out benchmark: 1968 proteins]
    B --> D[Nested CV: 5 outer and 4 inner folds]
    D --> E[Outer test metrics: mean and SE]
    B --> F[Final 5-fold hyperparameter search]
    F --> G[Refit RF ranking, scaler and SVM on all training proteins]
    G --> H[Frozen RF-SVM: 68 features]
    H --> I[Independent benchmark evaluation]
    C --> I
    F --> J[Additional all-feature SVM: 136 features]
    B --> J
    J --> K[Supplementary benchmark comparison]
    C --> K
    I --> K
    I --> L[Biological error analysis: next stage]
```

The nested-CV scores estimate the performance of the entire model-selection procedure. The final five-fold tuning score determines the production model configuration. The independent benchmark assesses that frozen model. These three quantities must not be interpreted as interchangeable measures of performance.

## 2. Dataset and input validation

The corrected non-redundant dataset contains 9,832 proteins. Positive samples contain annotated signal peptides; negative samples do not contain annotated signal peptides under the collection criteria. The dataset was split before SVM development, and the original five training subsets were retained without reshuffling.

| Dataset | Positive (label 1) | Negative (label 0) | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Independent benchmark | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

The training negative-to-positive ratio is approximately 8.27:1. Predicting every training protein as negative would already give an accuracy of approximately 89.22%. Consequently, MCC rather than accuracy is used for model selection.

### 2.1. Predefined training folds

| Fold | Positive | Negative | Total |
|---:|---:|---:|---:|
| 0 | 170 | 1,404 | 1,574 |
| 1 | 170 | 1,403 | 1,573 |
| 2 | 170 | 1,403 | 1,573 |
| 3 | 169 | 1,403 | 1,572 |
| 4 | 169 | 1,403 | 1,572 |
| **Total** | **848** | **7,016** | **7,864** |

### 2.2. Input files

The notebook reads `corrected_dataset.zip` in Google Colab. The necessary files are:

| File | Purpose |
|---|---|
| `training_5fold_cv_master.tsv` | Training accessions, labels, CV folds and metadata |
| `positive_train.fasta` | Positive training sequences |
| `negative_train.fasta` | Negative training sequences |
| `positive_benchmark.tsv` | Positive benchmark metadata |
| `negative_benchmark.tsv` | Negative benchmark metadata, including TM annotation |
| `positive_benchmark.fasta` | Positive benchmark sequences |
| `negative_benchmark.fasta` | Negative benchmark sequences |

The code validates the expected class counts and fold counts, accession uniqueness, correspondence between FASTA and TSV records, sequence lengths, minimum sequence length of 40 residues, and availability of positive training cleavage annotations. During benchmarking, it verifies the benchmark class counts and absence of shared accessions with training. The accession check does not by itself establish absence of sequence homology; redundancy reduction belongs to the preceding data-preparation stage.

The benchmark is excluded from fitting and hyperparameter selection. Its sequences are opened for SVM prediction after final model training; previous descriptive data analysis is not used to fit the classifier.

## 3. Feature extraction

Each protein is represented by **D = 136 numerical candidate features**. The baseline amino acid composition uses a training-dependent N-terminal length `n`. All remaining features use the first 40 residues. Since all proteins contain at least 40 residues, fixed-length windows do not require padding.

### 3.1. Baseline amino acid composition (20 features)

For every fitting subset, compute the median annotated signal peptide length among positive training proteins:

$$
n = \left\lfloor \operatorname{median}(\text{SP lengths of fitting positives}) + 0.5 \right\rfloor
$$

The annotated cleavage position corresponds to SP length because the validated SP annotations begin at residue 1. The integer rounding rule is nearest integer with half-integers rounded up. The same training-derived `n` is applied to all positive and negative sequences in the corresponding fit, validation or test subset.

For amino acid $a$, calculate its frequency in the first `n` residues:

$$
f_a = \frac{N_a}{\sum_{b \in \mathcal{A}} N_b}
$$

where $\mathcal{A}$ denotes the 20 standard amino acids. With standard residues present, the 20 frequencies sum to 1. The features are named `aa_N_A`, `aa_N_R`, ..., `aa_N_V`.

`n` is recalculated in every inner fitting subset, every outer refit and every final fitting subset. It is not a searched SVM hyperparameter. In all five reported outer refits and the final full-training fit, `n = 22`. This does not imply that every SP is 22 residues long or that every inner fitting median must equal 22.

### 3.2. Regional amino acid composition (80 features)

The first 40 residues are divided into four non-overlapping blocks. Twenty amino acid frequencies are computed independently for each block.

| Region | Positions (one-based, inclusive) | Features |
|---|---|---:|
| 1 | 1–10 | 20 |
| 2 | 11–20 | 20 |
| 3 | 21–30 | 20 |
| 4 | 31–40 | 20 |
| **Total** | | **80** |

Window size = 10, step size = 10, padding = none. For example, `aa_11_20_L` is the frequency of leucine in residues 11–20. These fixed blocks describe local compositional differences but do not establish the true biological N-, H- or C-region boundaries.

### 3.3. Charge (11 features)

Charge features characterize the distribution of potentially positively charged residues near the N-terminus.

**Residue counts (3):** `count_K`, `count_R` and `count_H` are individual lysine, arginine and histidine counts in the first 40 residues.

**Estimated net charge (1):** `net_charge` is computed at pH 7 using fractional ionization. The positive side-chain pKa values used in the code are K = 10.5, R = 12.5 and H = 6.0; negative side-chain values are D = 3.9, E = 4.1, C = 8.3 and Y = 10.1. The free N-terminal contribution uses pKa = 9.

$$
Q = \sum_{a\in\{K,R,H\}} \frac{N_a}{1+10^{pH-pK_a}}
- \sum_{a\in\{D,E,C,Y\}} \frac{N_a}{1+10^{pK_a-pH}}
+\frac{1}{1+10^{pH-9}}
$$

No artificial C-terminal charge is added at residue 40. This is a sequence-based estimate of charge, not a measured value or a complete protein titration model.

**Local positive-residue fraction (7):** for each overlapping window of length 10 with step 5, calculate $(N_K+N_R+N_H)/10$. Histidine is counted as a potentially positively ionizable residue for this fraction; its actual fractional protonation is separately represented in the net-charge estimate.

| Window | Residues | Feature |
|---:|---|---|
| 1 | 1–10 | `positive_1_10` |
| 2 | 6–15 | `positive_6_15` |
| 3 | 11–20 | `positive_11_20` |
| 4 | 16–25 | `positive_16_25` |
| 5 | 21–30 | `positive_21_30` |
| 6 | 26–35 | `positive_26_35` |
| 7 | 31–40 | `positive_31_40` |

### 3.4. Hydrophobicity (5 features)

The Kyte–Doolittle (KD) hydropathy scale from Biopython is used to calculate a sliding-window profile over residues 1–40. The window size is 5, step size is 1 and no padding is applied, producing 36 profile values.

$$
h_i = \frac{1}{5}\sum_{j=0}^{4} KD(s_{i+j}),\quad i=1,\ldots,36
$$

| Feature | Definition |
|---|---|
| `hydro_mean` | Mean of the 36 window hydropathy values |
| `hydro_max` | Maximum window hydropathy |
| `hydro_max_window_start` | One-based start position of the window with maximum mean hydropathy |
| `hydro_run_length` | Length of the longest uninterrupted run of residues with KD > 0 |
| `hydro_run_start` | One-based start position of that longest run |

The hydrophobic run definition includes A, C, F, I, L, M and V. If multiple maxima or longest runs tie, the first is retained. If no hydrophobic run exists, its length and start are both zero. The run is a residue-by-residue stretch, which is distinct from the five-residue maximum-hydropathy window.

The center of the maximum window is not included because it is exactly its starting position plus two. Hydropathy standard deviation is not included in the executed model. These features capture the strength, length and location of hydrophobic regions. An N-terminal transmembrane helix can produce a similar hydrophobic signal, so hydrophobicity alone is not sufficient for perfect discrimination.

### 3.5. Small-residue fraction (7 features)

For the same seven overlapping windows described in Section 3.3, calculate:

$$
f_{small} = \frac{N_A+N_G+N_S}{10}
$$

A, G and S are used as a small-residue composition proxy. This captures potential cleavage-compatible residue patterns but is not a direct measurement of molecular volume or the location of a cleavage site. Features are named `small_1_10`, ..., `small_31_40`.

### 3.6. Proline fraction (7 features)

For the same seven windows, calculate $f_P=N_P/10$. Proline is included because of its distinctive backbone geometry and its potential to disrupt alpha-helical conformations. Features are named `proline_1_10`, ..., `proline_31_40`.

### 3.7. Secondary structure propensity (6 features)

The code uses fixed Chou–Fasman-type amino acid propensity tables for alpha-helix, beta-sheet and turn formation. For each of the three scales, a five-residue sliding-window profile is computed over the first 40 residues (step 1, no padding, 36 values).

| Feature | Definition |
|---|---|
| `helix_mean` | Mean alpha-helix propensity |
| `helix_max` | Maximum alpha-helix propensity |
| `sheet_mean` | Mean beta-sheet propensity |
| `sheet_max` | Maximum beta-sheet propensity |
| `turn_mean` | Mean turn propensity |
| `turn_max` | Maximum turn propensity |

These are sequence-derived propensities, not experimentally determined or structurally predicted secondary structure labels. The exact numerical scale tables are defined in the notebook.

### 3.8. Polarity

No separate polarity scale is included. Polarity-related information is indirectly captured by amino acid composition, charge and hydropathy. Introducing an independent polarity scale would change the feature definition and require fresh training and validation.

### 3.9. Feature count and window summary

| Feature family | N-terminal segment | Window | Step | Number of features |
|---|---|---:|---:|---:|
| Baseline AA composition | First n residues | n | N/A | 20 |
| Regional AA composition | First 40 | 10 | 10 | 80 |
| K/R/H counts | First 40 | 40 | N/A | 3 |
| Estimated net charge | First 40 | 40 | N/A | 1 |
| Positive-residue fractions | First 40 | 10 | 5 | 7 |
| KD profile statistics and run features | First 40 | 5 (profile) | 1 (profile) | 5 |
| Small-residue fractions | First 40 | 10 | 5 | 7 |
| Proline fractions | First 40 | 10 | 5 | 7 |
| Secondary structure propensity | First 40 | 5 | 1 | 6 |
| Independent polarity | Not implemented | N/A | N/A | 0 |
| **Total** | | | | **136** |

The number of complete sliding windows is $\lfloor(L-w)/s\rfloor+1$, with sequence length L, window size w and step s. A 40-residue segment with a 10-residue window and step 5 gives 7 windows; with step 1 it would give 31. The executed model uses step 5 for charge, small-residue and proline fractions, not step 1. It also uses four 10-residue composition blocks, not the previously proposed regions 1–5, 6–15 and 16–30. No alternative padding scheme is implemented.

### 3.10. Non-standard residues and leakage prevention

Two training proteins contain at least one non-standard residue in their first 40 positions. All proteins are retained using fixed rules:

- Composition: normalize over standard residues; use uniform frequencies of 1/20 if no standard residue exists in a region.
- Scale profiles: substitute the arithmetic mean of the 20 fixed scale values for an unrecognized residue.
- Counts, fractions, hydrophobic runs and charge: treat unrecognized residues as nonmatching or uncharged; fractions retain the full window denominator.

The fixed features can be precomputed because they depend only on each sequence and predefined scales, not on statistics fitted across samples. The baseline composition is recomputed using the current fitting median.

Accession, organism, kingdom, protein length, CV fold, class label, individual cleavage position and annotated TM helices are not direct SVM predictors. Labels are targets for supervised learning, cleavage annotations determine `n` from fitting positives only, and taxonomy/TM metadata are retained for downstream error analysis. The model predicts SP presence, not the precise cleavage position.

## 4. Random Forest feature ranking

Random Forest is used to rank the 136 candidate features according to their impurity-based importance (`feature_importances_`). For each fitting subset, an RF is trained using its sequence features and class labels only. The importance values are sorted in descending order, using stable sorting for ties, and the first `k` columns are retained.

| RF configuration | Value |
|---|---|
| Estimator | `RandomForestClassifier` |
| `n_estimators` | 500 |
| `random_state` | 0 |
| `n_jobs` | -1 |
| Criterion | Gini (scikit-learn default) |
| `max_features` | sqrt (default) |
| `min_samples_leaf` | 1 (default) |
| RF hyperparameter search | Not performed in this executed version |

RF hyperparameters are fixed, as permitted by the professor's guideline. `k` is a feature-selection hyperparameter, not a Random Forest tree hyperparameter. The RF itself does not make the reported SP predictions.

```python
rf.fit(X, fit.label)
ranking = X.columns[np.argsort(-rf.feature_importances_, kind="stable")].tolist()
cols = ranking[:k]
```

One RF ranking is reused for every tested `k`, `C` and gamma combination within that fitting subset. A new ranking is computed whenever the fitting data change.

| Stage | RF fits |
|---|---:|
| Nested CV inner fitting subsets (5 × 4) | 20 |
| Nested CV outer refits | 5 |
| Final five-fold optimization | 5 |
| Final full-training refit | 1 |
| **Total in the primary executed protocol** | **31** |

Grid expansion reuses existing rankings. No RF refit is required for benchmarking or for the supplementary all-feature SVM.

## 5. SVM classifier and hyperparameter optimization

### 5.1. Feature standardization

The selected features have different units and numerical ranges. A `StandardScaler` is fitted on the selected fitting data, then applied unchanged to the corresponding validation or test subset:

$$
z_j = \frac{x_j-\mu_j}{\sigma_j}
$$

The mean and scale are learned from the fitting subset only. Zero-variance features are handled by `StandardScaler` using its default behavior. Scaling is recomputed for each fitting subset and selected `k`.

### 5.2. RBF-SVM

The binary classifier is `sklearn.svm.SVC(kernel="rbf")`. The RBF kernel is:

$$
K(x,z)=\exp(-\gamma\lVert x-z\rVert^2)
$$

`C` controls the penalty for classification errors during training. Larger `C` generally places more emphasis on fitting the training labels; smaller `C` imposes stronger regularization. `gamma` controls the spatial reach of individual training examples in the RBF kernel. The classifier uses its default decision rule; no benchmark-derived threshold or class weights are applied in this implementation. The saved decision scores are SVM decision-function values, not calibrated probabilities.

### 5.3. Joint hyperparameter search

Following the lecture's minimal grid, the initial candidates are:

| Hyperparameter | Initial values | Role |
|---|---|---|
| k | 34, 68, 136 | Top RF-ranked features (25%, 50%, 100%) |
| C | 1, 4, 16 | SVM regularization |
| g | 0.5, 1, 2 | Gamma multiplier |
| gamma | g/k | Actual RBF kernel coefficient |

The initial Cartesian product contains 27 combinations (3 × 3 × 3). For each `k`, all nine initial `C` and `g` combinations are evaluated. The actual gamma depends on `k`:

| k | g = 0.5 | g = 1 | g = 2 |
|---:|---:|---:|---:|
| 34 | 0.014706 | 0.029412 | 0.058824 |
| 68 | 0.007353 | 0.014706 | 0.029412 |
| 136 | 0.003676 | 0.007353 | 0.014706 |

For each candidate, SVM is trained on the current fitting data and evaluated on the validation fold. The selection objective is the arithmetic mean of the validation MCC values for that particular combination. The best `k`, `C` and gamma are selected **jointly**, not sequentially. In case of an exact MCC tie, the code prefers smaller `k`, then smaller `C`, then smaller `g`.

The grid is extended once if the global winner lies on an expandable boundary: halve the minimum `k` (down to at least 1), divide or multiply a boundary `C` by 4, and divide or multiply a boundary `g` by 2. The maximum possible `k` is D and cannot be extended. Previously evaluated combinations are cached. `grid_edge=True` flags a remaining boundary optimum; it is not an error code or proof of poor performance. Any additional search must use training validation data only.

### 5.4. Evaluation metrics

The positive class is a protein with an SP. The confusion matrix is ordered with actual labels as rows and predicted labels as columns:

| | Predicted negative | Predicted positive |
|---|---:|---:|
| Actual negative | TN | FP |
| Actual positive | FN | TP |

| Metric | Definition |
|---|---|
| Accuracy | (TP + TN) / (TP + TN + FP + FN) |
| Precision | TP / (TP + FP) |
| Recall (sensitivity) | TP / (TP + FN) |
| F1-score | 2 × Precision × Recall / (Precision + Recall) |
| Specificity | TN / (TN + FP) |
| Balanced accuracy | (Recall + Specificity) / 2 |

$$
MCC=\frac{TP\,TN-FP\,FN}{\sqrt{(TP+FP)(TP+FN)(TN+FP)(TN+FN)}}
$$

MCC incorporates all four confusion-matrix entries and is the primary selection metric due to the class imbalance. A perfect classifier has MCC = 1; MCC = 0 indicates no correlation between predictions and labels (including constant predictions under the scikit-learn convention for a zero denominator); MCC = -1 indicates perfect disagreement.

## 6. Nested cross-validation

The nested protocol uses five predefined outer folds and four inner validation folds per outer run. It estimates the generalization performance of the model-building procedure while keeping each outer test fold out of its own model selection.

### 6.1. Outer and inner splits

| Outer run | Outer test fold | Folds available for inner CV and outer refit |
|---:|---:|---|
| 0 | 0 | 1, 2, 3, 4 |
| 1 | 1 | 0, 2, 3, 4 |
| 2 | 2 | 0, 1, 3, 4 |
| 3 | 3 | 0, 1, 2, 4 |
| 4 | 4 | 0, 1, 2, 3 |

For example, when fold 0 is the outer test set, the inner loop is:

| Inner run | Fitting folds | Validation fold | Held-out outer test |
|---:|---|---:|---:|
| 1 | 2, 3, 4 | 1 | 0 |
| 2 | 1, 3, 4 | 2 | 0 |
| 3 | 1, 2, 4 | 3 | 0 |
| 4 | 1, 2, 3 | 4 | 0 |

In every inner run: compute `n` using fitting positives, extract features, fit RF, rank features, retain top `k`, fit the scaler, train the SVM and calculate validation MCC. For a particular combination $p=(k,C,\gamma)$:

$$
\overline{MCC}_{inner}(p)=\frac{1}{4}\sum_{j=1}^{4} MCC_j(p)
$$

The winning combination maximizes this mean. The initial nested search requires 27 × 4 × 5 = 540 SVM fits, plus five outer refits and any additional grid-expansion fits. The RF is fitted once per fitting subset, not once per candidate combination.

### 6.2. How each outer test model is evaluated

After selecting the best combination, all four outer training folds are combined. The median `n`, RF ranking, selected features, scaler and SVM are refitted using only those four folds. The resulting single SVM is evaluated once on the held-out outer test fold. This is repeated for each of the five outer runs.

For outer run 0, the best observed validation performance at each `k` was:

| k | Features retained | Best mean inner validation MCC |
|---:|---:|---:|
| 34 | 25% | 0.8637 |
| 68 | 50% | 0.8709 |
| 136 | 100% | **0.8778** |

These are maxima over the tested `C` and gamma combinations at each `k`, not outer test scores. The full per-k results for all five runs are stored in the grid file and visualized in the all-fold feature-selection plots. Only the displayed fold-0 values are reproduced here; the other nonwinning per-k scores are not transcribed without the grid file.

### 6.3. Selected hyperparameters per outer run

| Outer fold | n (outer refit) | k | C | Gamma | Mean inner MCC | Outer test MCC | Grid edge |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 22 | 136 | 4 | 0.007353 | 0.8778 | 0.8873 | False |
| 1 | 22 | 68 | 16 | 0.003676 | 0.8791 | 0.8646 | True |
| 2 | 22 | 136 | 4 | 0.007353 | 0.8876 | 0.8558 | False |
| 3 | 22 | 136 | 4 | 0.003676 | 0.8735 | 0.8987 | False |
| 4 | 22 | 136 | 4 | 0.007353 | 0.8770 | 0.8874 | False |

Gamma values are shown to six decimal places, reconstructed from the tested multipliers and the displayed selected parameters. For fold 1, gamma = 0.25/68, which indicates an extended gamma multiplier. Four runs selected all 136 features; one selected 68. None selected 34 as the winner. The outer refit median was 22 in all runs. Fold 1 retains a boundary warning after the implemented extension. The results are reported as executed, not as a fully resolved search beyond that boundary.

### 6.4. Outer test performance per fold

| Fold | MCC | Accuracy | Precision | Recall | F1 | Specificity | Balanced accuracy |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.8873 | 0.9784 | 0.9048 | 0.8941 | 0.8994 | 0.9886 | 0.9414 |
| 1 | 0.8646 | 0.9746 | 0.9114 | 0.8471 | 0.8780 | 0.9900 | 0.9185 |
| 2 | 0.8558 | 0.9727 | 0.8896 | 0.8529 | 0.8709 | 0.9872 | 0.9201 |
| 3 | 0.8987 | 0.9803 | 0.8966 | 0.9231 | 0.9096 | 0.9872 | 0.9551 |
| 4 | 0.8874 | 0.9790 | 0.9416 | 0.8580 | 0.8978 | 0.9936 | 0.9258 |

Each row describes **one SVM model with the specific combination in Section 6.3**, evaluated on one outer test fold. The test metrics are not averages across the inner folds or across hyperparameter combinations. Only the `inner_MCC` column in Section 6.3 is a mean of four validation scores. For example, fold 0 uses k = 136, C = 4 and gamma = 1/136, giving mean inner MCC = 0.8778 and outer test MCC = 0.8873.

Fold 3 had the highest outer test MCC (0.8987) and recall (0.9231), while fold 4 had the highest precision (0.9416). Fold 2 had the lowest MCC (0.8558). The highest-scoring outer test fold is not used to choose the production model parameters.

### 6.5. Mean outer test performance

For each metric, the notebook calculates the unweighted arithmetic mean of the five outer test values and the sample standard error:

$$
\bar{m}=\frac{1}{5}\sum_{i=0}^{4}m_i,\qquad SE=\frac{s}{\sqrt{5}}
$$

where $s$ is the sample standard deviation (ddof = 1). The SE is the course-required descriptive measure of variability of the fold mean; because training sets overlap, it is not an independent-sample confidence guarantee.

| Metric | Mean | SE | Mean ± SE |
|---|---:|---:|---|
| **MCC** | **0.8788** | **0.0080** | **0.8788 ± 0.0080** |
| Accuracy | 0.9770 | 0.0014 | 0.9770 ± 0.0014 |
| Precision | 0.9088 | 0.0090 | 0.9088 ± 0.0090 |
| Recall | 0.8750 | 0.0145 | 0.8750 ± 0.0145 |
| F1-score | 0.8912 | 0.0072 | 0.8912 ± 0.0072 |
| Specificity | 0.9893 | 0.0012 | 0.9893 ± 0.0012 |
| Balanced accuracy | 0.9322 | 0.0070 | 0.9322 ± 0.0070 |

The outer test MCC values range from 0.8558 to 0.8987. The average accuracy is 97.70%, with higher specificity (98.93%) than recall (87.50%). The outer mean MCC summarizes five separately optimized models; it is not the MCC of the single final 68-feature model.

### 6.6. Confusion matrices

| Outer fold | TN | FP | FN | TP | Correct | Incorrect |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1,388 | 16 | 18 | 152 | 1,540 | 34 |
| 1 | 1,389 | 14 | 26 | 144 | 1,533 | 40 |
| 2 | 1,385 | 18 | 25 | 145 | 1,530 | 43 |
| 3 | 1,385 | 18 | 13 | 156 | 1,541 | 31 |
| 4 | 1,394 | 9 | 24 | 145 | 1,539 | 33 |
| **Total** | **6,941** | **75** | **106** | **742** | **7,683** | **181** |

Combined out-of-fold confusion matrix:

| Actual class | Predicted negative | Predicted positive | Total |
|---|---:|---:|---:|
| Negative | 6,941 (TN) | 75 (FP) | 7,016 |
| Positive | 106 (FN) | 742 (TP) | 848 |
| **Total** | **7,047** | **817** | **7,864** |

Every training accession appears exactly once in the saved outer test predictions, so this is a sum of the five confusion matrices, not their mean. Metrics computed from the pooled counts need not equal the unweighted mean of the fold-level metrics.

### 6.7. Nested CV plots

The additional `4.1. Plots` section reads the saved metrics and hyperparameter grids to visualize the following results without refitting any model:

| Plot file (under `svm_results/plots/`) | Interpretation |
|---|---|
| `inner_vs_outer_mcc.png` | Mean inner validation MCC vs outer test MCC for each run |
| `outer_test_mcc.png` | Test MCC by fold and mean ± SE |
| `nested_cv_mean_se.png` | Performance metrics averaged across five outer tests |
| `outer_fold_confusion_matrices.png` | Individual test confusion matrices |
| `combined_cv_confusion_matrix.png` | Pooled predictions across all 7,864 training proteins |
| `feature_selection_all_folds.png` | Separate per-k inner validation curves in one figure |
| `feature_selection_comparison.png` | All five per-k inner validation curves on a shared axis |

The shared-axis comparison figure is reconstructed from the saved per-k validation table (displayed to five decimal places).

Each per-k point is the best mean inner MCC across tested `C` and gamma values for that `k`. The plots do not contain the outer-test performance of every individual `k`. Only the winning configuration was evaluated on each outer test in this primary protocol.

![Inner vs outer mcc](svm_results/plots/inner_vs_outer_mcc.png)

![Outer test mcc](svm_results/plots/outer_test_mcc.png)

![Nested cv mean se](svm_results/plots/nested_cv_mean_se.png)

![Outer fold confusion matrices](svm_results/plots/outer_fold_confusion_matrices.png)

![Combined cv confusion matrix](svm_results/plots/combined_cv_confusion_matrix.png)

![Feature selection all folds](svm_results/plots/feature_selection_all_folds.png)

![Feature selection comparison](svm_results/plots/feature_selection_comparison.png)

## 7. Final SVM hyperparameter selection and model training

After completing nested CV, a separate five-fold model-selection procedure is performed on the complete 7,864-protein training dataset, as required by the benchmarking lecture. The former outer test folds are part of the original training dataset and may now serve as training or validation data. Their previous test scores are not used to select the final parameters. The independent benchmark remains excluded.

For each candidate combination, four folds are used for fitting and one for validation. This is repeated five times. Each fit recalculates `n`, RF importance and the scaler. The selection objective is:

$$
\overline{MCC}_{final\;CV}(p)=\frac{1}{5}\sum_{i=0}^{4}MCC_i(p)
$$

### 7.1. Best validation results for each k

| k | Features retained | Best C | Gamma | g | Mean validation MCC | Selected |
|---:|---:|---:|---:|---:|---:|---|
| 34 | 25% | 1 | 0.029412 | 1 | 0.86574 | No |
| **68** | **50%** | **4** | **0.014706** | **1** | **0.88770** | **Yes** |
| 136 | 100% | 16 | 0.007353 | 1 | 0.88564 | No |

The 68-feature configuration achieved the highest mean validation MCC among the tested combinations. The improvement relative to all features was 0.00206, and relative to 34 features was 0.02196, based on the displayed rounded scores. The effect of reducing the features to 68 is therefore a small validation improvement and a 50% reduction in dimensionality. It is not proof of statistically significant superiority.

### 7.2. Final parameters and full-training refit

| Parameter | Value |
|---|---|
| Candidate features D | 136 |
| Full-training median n | 22 residues |
| Selected k | 68 |
| C | 4 |
| Gamma | 1/68 = 0.01470588235 |
| Kernel | RBF |
| RF | 500 trees, seed 0 |
| Final tuning MCC | 0.8877032863 |
| Grid edge | False |
| Training size | 7,864 (848 positive, 7,016 negative) |

The final winning parameters do not lie on an expandable boundary of the implemented grid. This does not establish a global optimum outside the tested search space.

The final model is built by recalculating the median `n` on all 848 training positives, extracting 136 features for every training protein, fitting the RF on the complete training dataset, selecting its 68 highest-ranked features, fitting `StandardScaler` on those columns and training the RBF-SVM. The frozen `n`, feature list, scaler, SVM, tuning parameters and RF importance values are stored in `svm_final_model.joblib`.

The final tuning MCC of 0.88770 is a mean of five validation evaluations for the winning combination, not training accuracy, not the benchmark MCC and not a new independent estimate. It is not valid to claim that performance increased from 0.8788 (nested outer test mean) to 0.8877 (final validation mean), because the two quantities have different roles.

## 8. Final feature selection and biological interpretation

### 8.1. Highest-ranked features

The final RF ranking is computed using the complete training dataset. The following order is taken from the executed notebook's selected-feature list. The numeric importance values are saved in `svm_final_rf_ranking.tsv`, but are not displayed in the supplied executed output and are not invented here.

| Rank | Feature | Biological meaning |
|---:|---|---|
| 1 | `hydro_max` | Maximum five-residue hydropathy |
| 2 | `hydro_mean` | Mean N-terminal hydropathy profile |
| 3 | `hydro_run_length` | Length of longest hydrophobic stretch |
| 4 | `aa_N_L` | Leucine frequency in first n = 22 residues |
| 5 | `hydro_max_window_start` | Location of maximum hydropathy window |
| 6 | `aa_11_20_L` | Leucine frequency in residues 11–20 |
| 7 | `aa_1_10_L` | Leucine frequency in residues 1–10 |
| 8 | `hydro_run_start` | Start of longest hydrophobic stretch |
| 9 | `sheet_mean` | Mean beta-sheet propensity |
| 10 | `sheet_max` | Maximum beta-sheet propensity |
| 11 | `positive_6_15` | K/R/H fraction in residues 6–15 |
| 12 | `turn_mean` | Mean turn propensity |
| 13 | `positive_11_20` | K/R/H fraction in residues 11–20 |
| 14 | `net_charge` | Estimated N-terminal charge at pH 7 |
| 15 | `aa_11_20_A` | Alanine frequency in residues 11–20 |

All five hydrophobicity features occur within the top eight ranks, together with three leucine-composition features. This is consistent with the importance of hydrophobic amino acids in SPs. However, RF importance measures association with the target in the RF model; it does not directly measure the contribution, sign or causal effect of a feature in the nonlinear SVM. Correlated features can share or distort impurity-based importance.

### 8.2. Retained features by biological category

The following counts are derived from the exact list of 68 selected features in the executed notebook.

| Category | Candidates | Selected | Excluded | Retained |
|---|---:|---:|---:|---:|
| Baseline AA composition | 20 | 15 | 5 | 75.00% |
| Regional AA composition | 80 | 23 | 57 | 28.75% |
| Charge | 11 | 9 | 2 | 81.82% |
| Hydrophobicity | 5 | 5 | 0 | 100.00% |
| Small-residue fraction | 7 | 7 | 0 | 100.00% |
| Proline fraction | 7 | 3 | 4 | 42.86% |
| Secondary structure propensity | 6 | 6 | 0 | 100.00% |
| **Total** | **136** | **68** | **68** | **50.00%** |

Regional composition accounts for 57 of the 68 excluded features. All hydrophobicity, secondary structure propensity and small-residue fraction features were retained. This suggests that the final ranking favors these physicochemical descriptors, although retention percentage also depends on the number, redundancy and variability of candidate features in each family.

### 8.3. Complete list of selected features

The following table gives the actual final ranking (not the rankings in every individual CV fit). Fold-specific rankings may differ.

| Rank | Feature | Rank | Feature |
|---:|---|---:|---|
| 1 | `hydro_max` | 35 | `small_6_15` |
| 2 | `hydro_mean` | 36 | `aa_1_10_F` |
| 3 | `hydro_run_length` | 37 | `small_1_10` |
| 4 | `aa_N_L` | 38 | `proline_6_15` |
| 5 | `hydro_max_window_start` | 39 | `positive_1_10` |
| 6 | `aa_11_20_L` | 40 | `aa_N_V` |
| 7 | `aa_1_10_L` | 41 | `aa_1_10_W` |
| 8 | `hydro_run_start` | 42 | `aa_11_20_K` |
| 9 | `sheet_mean` | 43 | `aa_N_G` |
| 10 | `sheet_max` | 44 | `small_31_40` |
| 11 | `positive_6_15` | 45 | `proline_26_35` |
| 12 | `turn_mean` | 46 | `count_K` |
| 13 | `positive_11_20` | 47 | `aa_N_S` |
| 14 | `net_charge` | 48 | `proline_21_30` |
| 15 | `aa_11_20_A` | 49 | `small_26_35` |
| 16 | `aa_N_E` | 50 | `aa_N_I` |
| 17 | `turn_max` | 51 | `aa_21_30_P` |
| 18 | `aa_1_10_D` | 52 | `small_21_30` |
| 19 | `helix_mean` | 53 | `aa_N_K` |
| 20 | `aa_21_30_L` | 54 | `aa_11_20_E` |
| 21 | `aa_N_N` | 55 | `positive_21_30` |
| 22 | `aa_N_D` | 56 | `aa_N_C` |
| 23 | `aa_N_A` | 57 | `aa_N_P` |
| 24 | `aa_1_10_E` | 58 | `aa_21_30_I` |
| 25 | `helix_max` | 59 | `aa_21_30_E` |
| 26 | `small_16_25` | 60 | `aa_31_40_G` |
| 27 | `positive_16_25` | 61 | `aa_31_40_C` |
| 28 | `aa_11_20_R` | 62 | `aa_31_40_P` |
| 29 | `count_R` | 63 | `aa_1_10_A` |
| 30 | `small_11_20` | 64 | `aa_11_20_V` |
| 31 | `aa_N_R` | 65 | `aa_11_20_C` |
| 32 | `aa_N_W` | 66 | `aa_31_40_A` |
| 33 | `aa_31_40_L` | 67 | `positive_26_35` |
| 34 | `aa_N_F` | 68 | `aa_21_30_A` |

### 8.4. Final model plots

The `5.1. Plots` section uses the final training-derived grid and RF ranking:

| Plot file (under `svm_results/plots/final_svm/`) | Interpretation |
|---|---|
| `final_feature_selection.png` | Best five-fold validation MCC per k; optimum at 68 |
| `final_hyperparameter_heatmaps.png` | Mean validation MCC for C and gamma multiplier at each k |
| `final_rf_top20_features.png` | Top 20 RF importance values from the full training fit |
| `final_selected_features.png` | 68 selected and 68 excluded features |
| `final_feature_categories.png` | Selected and excluded counts per biological feature family |

![Final feature selection](svm_results/plots/final_svm/final_feature_selection.png)

![Final hyperparameter heatmaps](svm_results/plots/final_svm/final_hyperparameter_heatmaps.png)

![Final rf top20 features](svm_results/plots/final_svm/final_rf_top20_features.png)

![Final selected features](svm_results/plots/final_svm/final_selected_features.png)

![Final feature categories](svm_results/plots/final_svm/final_feature_categories.png)

## 9. Independent SVM benchmarking

The trained production model is evaluated on the separate held-out dataset of 1,968 proteins (213 positive and 1,755 negative). No model selection or fitting uses benchmark labels or benchmark-derived statistics.

Prediction procedure:

1. Load and validate the benchmark accessions, sequences and labels.
2. Load the frozen model from `svm_final_model.joblib`.
3. Extract the same 136 sequence-derived features using the training-derived `n = 22`.
4. Retain the exact 68 previously selected feature columns in the saved order.
5. Transform those columns using the saved training-fitted scaler, without calling `fit`.
6. Apply the saved SVM (C = 4, gamma = 1/68) to predict labels and decision scores.
7. Compare predicted labels with known labels and calculate performance metrics.
8. Save predictions, metadata and raw final-n feature matrices for later error analysis.

### 9.1. Benchmark performance

| Metric | Value | Interpretation |
|---|---:|---|
| **MCC** | **0.8513** | Overall association between predictions and labels |
| Accuracy | 0.9721 | 97.21% of all proteins correctly classified |
| Precision | 0.8990 | 89.90% of predicted positives are actual positives |
| Recall | 0.8357 | 83.57% of actual SP-containing proteins correctly identified |
| F1-score | 0.8662 | Harmonic mean of precision and recall |
| Specificity | 0.9886 | 98.86% of actual negatives correctly classified |
| Balanced accuracy | 0.9121 | Average recall and specificity |

These are single-dataset point estimates from one frozen final model, not averages over five folds. No fold-based SE is reported for this benchmark.

### 9.2. Benchmark confusion matrix

| Actual class | Predicted negative | Predicted positive | Total |
|---|---:|---:|---:|
| Negative | 1,735 (TN) | 20 (FP) | 1,755 |
| Positive | 35 (FN) | 178 (TP) | 213 |
| **Total** | **1,770** | **198** | **1,968** |

Normalized within each actual class:

| Actual class | Predicted negative | Predicted positive |
|---|---:|---:|
| Negative | 98.86% | 1.14% |
| Positive | 16.43% | 83.57% |

There are 1,913 correct predictions and 55 incorrect predictions. Among the 213 positive proteins, 35 were missed; among the 1,755 negative proteins, 20 were incorrectly assigned as positive. False negatives account for 35/55 = 63.64% of all benchmark errors. The class-normalized matrix highlights the much higher positive-class error rate (16.43%) than negative-class error rate (1.14%).

### 9.3. Comparison with nested cross-validation

| Metric | Nested CV mean ± SE | Benchmark | Difference (benchmark - CV mean) |
|---|---|---:|---:|
| MCC | 0.8788 ± 0.0080 | 0.8513 | -0.0275 |
| Accuracy | 0.9770 ± 0.0014 | 0.9721 | -0.0049 |
| Precision | 0.9088 ± 0.0090 | 0.8990 | -0.0098 |
| Recall | 0.8750 ± 0.0145 | 0.8357 | -0.0393 |
| F1-score | 0.8912 ± 0.0072 | 0.8662 | -0.0250 |
| Specificity | 0.9893 ± 0.0012 | 0.9886 | -0.0007 |
| Balanced accuracy | 0.9322 ± 0.0070 | 0.9121 | -0.0201 |

Differences use the displayed rounded values. Recall shows the largest decline (3.93 percentage points), whereas specificity remains almost unchanged. This indicates that detecting SP-positive proteins was more challenging in the benchmark than in nested CV. It does not by itself prove overfitting; differences in sequence characteristics, taxa and SP lengths could also contribute and require dedicated error analysis.

### 9.4. What each reported MCC represents

| Stage | Data used for evaluation | Model(s) evaluated | MCC | Purpose |
|---|---|---|---|---|
| Nested CV | Five outer test folds within training | One refitted model per outer fold | 0.8788 ± 0.0080 | Estimate performance of the full selection procedure |
| Final five-fold optimization | Five validation folds within training | Five fits per hyperparameter combination | 0.88770 | Choose production hyperparameters |
| Independent benchmark | 1,968 held-out proteins | One frozen production model | 0.8513 | Assess the final model on held-out data |

### 9.5. Benchmark plots

| Plot file (under `svm_results/plots/benchmark/`) | Interpretation |
|---|---|
| `benchmark_confusion_matrices.png` | Absolute and row-normalized confusion matrices |
| `benchmark_classification_by_class.png` | Correct and incorrect classifications by actual class |
| `cv_vs_benchmark_performance.png` | Nested CV mean ± SE vs single benchmark scores |

![Benchmark confusion matrices](svm_results/plots/benchmark/benchmark_confusion_matrices.png)

![Benchmark classification by class](svm_results/plots/benchmark/benchmark_classification_by_class.png)

![Cv vs benchmark performance](svm_results/plots/benchmark/cv_vs_benchmark_performance.png)

## 10. Effect of RF feature selection: k = 68 vs k = 136

### 10.1. Supplementary all-feature SVM experiment

To investigate whether RF-based dimensionality reduction contributes to SVM performance, an additional RBF-SVM is trained with all 136 candidate features. Both models use the same 7,864 training proteins and the same 1,968 benchmark proteins, the same feature definitions and `n = 22`, and training-fitted standardization. The all-feature SVM uses all columns directly without RF feature elimination.

For k = 136, the best C and gamma are retrieved from the previously completed final training-only five-fold grid. No parameters are chosen using benchmark performance. The all-feature comparison uses the best tested combination in the shared grid; a separate expanded search specifically for k = 136 was not performed. C = 16 is the upper boundary of the initial C grid, so additional training-only search could investigate that configuration further.

| Configuration | RF-SVM | All-feature SVM |
|---|---:|---:|
| Candidate features | 136 | 136 |
| Retained features | 68 | 136 |
| n | 22 | 22 |
| C | 4 | 16 |
| Gamma | 0.014706 | 0.007353 |
| Kernel | RBF | RBF |
| Final five-fold validation MCC | 0.88770 | 0.88564 |
| Training size | 7,864 | 7,864 |
| Benchmark size | 1,968 | 1,968 |

Each model uses its own best tested C and gamma. This is a comparison between two tuned feature-space configurations, not an experiment in which k alone changes while all SVM hyperparameters are held constant.

### 10.2. Benchmark comparison results

| Metric | RF-SVM (k = 68) | All-feature SVM (k = 136) | Difference (68 - 136) |
|---|---:|---:|---:|
| **MCC** | **0.8513** | 0.8505 | +0.0008 |
| Accuracy | 0.9721 | 0.9721 | 0.0000 |
| Precision | 0.8990 | **0.9072** | -0.0082 |
| Recall | **0.8357** | 0.8263 | +0.0094 |
| F1-score | **0.8662** | 0.8649 | +0.0013 |
| Specificity | 0.9886 | **0.9897** | -0.0011 |
| Balanced accuracy | **0.9121** | 0.9080 | +0.0041 |

| Confusion matrix count | RF-SVM (68) | All-feature SVM (136) | Difference (68 - 136) |
|---|---:|---:|---:|
| TN | 1,735 | 1,737 | -2 |
| FP | 20 | 18 | +2 |
| FN | 35 | 37 | -2 |
| TP | 178 | 176 | +2 |
| Correct | 1,913 | 1,913 | 0 |
| Incorrect | 55 | 55 | 0 |

The 68-feature model has 0.94 percentage points higher recall, whereas the all-feature model has 0.82 percentage points higher precision. The RF-SVM identifies two more true positives in aggregate, at the cost of two additional false positives. Both models classify exactly 1,913 proteins correctly. This does not imply that they make errors on the same accessions; a paired comparison of the saved predictions is needed to determine which individual proteins change classification.

### 10.3. Interpretation of RF contribution

| Evaluation stage | MCC (68 features) | MCC (136 features) | Difference |
|---|---:|---:|---:|
| Final training-only validation | 0.88770 | 0.88564 | +0.00206 |
| Held-out benchmark | 0.8513 | 0.8505 | +0.0008 |

RF-based feature selection reduces the feature space by **50%**, maintains identical benchmark accuracy and produces a marginally higher MCC, recall and F1-score. The main observed benefit is a more compact representation with comparable predictive performance rather than a substantial accuracy gain. No training-time or prediction-time measurements are available to establish computational speedup; the current extractor computes the candidate features before selecting columns.

The MCC difference is too small to claim statistically significant superiority without an appropriate paired analysis. The original nested CV selects all features in four of its five outer runs, so it does not establish a consistent benefit of feature elimination across outer splits. The supplementary benchmark comparison is performed on the already evaluated held-out set, not a newly unseen external test set. It must not be used to retune or replace the production model. A separate nested comparison with fixed k = 136 versus tuned top-k, using identical outer folds and training-only hyperparameter selection, would provide a stronger estimate of the contribution of RF selection.

The primary production model remains the 68-feature RF-SVM because it was selected by the final training-only validation procedure, before benchmarking. The 136-feature SVM is retained as a supplementary baseline.

### 10.4. Comparison plots

| Plot file (under `svm_results/plots/feature_selection_comparison/`) | Interpretation |
|---|---|
| `benchmark_performance_k68_vs_k136.png` | All seven benchmark metrics for both models |
| `confusion_matrix_k68_vs_k136.png` | Absolute and normalized confusion matrices for both models |
| `benchmark_errors_k68_vs_k136.png` | FP and FN counts for both models |
| `model_dimensionality_comparison.png` | Number of retained features: 68 vs 136 |

![Benchmark performance k68 vs k136](svm_results/plots/feature_selection_comparison/benchmark_performance_k68_vs_k136.png)

![Confusion matrix k68 vs k136](svm_results/plots/feature_selection_comparison/confusion_matrix_k68_vs_k136.png)

![Benchmark errors k68 vs k136](svm_results/plots/feature_selection_comparison/benchmark_errors_k68_vs_k136.png)

![Model dimensionality comparison](svm_results/plots/feature_selection_comparison/model_dimensionality_comparison.png)

## 11. Conclusions and limitations

The SVM achieved a nested-CV MCC of **0.8788 ± 0.0080**, with 97.70% mean accuracy. The final training-only grid selected 68 of the 136 candidate features, with n = 22, C = 4 and gamma = 1/68. Independent benchmarking yielded **MCC = 0.8513**, accuracy = 97.21%, recall = 83.57%, and specificity = 98.86%. Hydrophobicity was prominent in the final RF ranking, consistent with the hydrophobic H-region of signal peptides.

The all-feature comparison demonstrates that halving the retained features preserves accuracy and provides comparable MCC, with a small recall/precision trade-off. The result supports compact feature selection but not a claim of statistically established improvement.

Key limitations:

- The fixed 40-residue segment may not cover unusually long signal peptides. Regional composition blocks are approximations, not true SP boundaries.
- The implemented feature design does not contain KD standard deviation, step-1 charge/small-residue/proline windows, the proposed 1–5/6–15/16–30 composition regions or a separate polarity scale. The reported results correspond exclusively to the 136-feature implementation.
- RF hyperparameters were fixed; the later proposed RF leaf-size tuning is not part of these executed results.
- The outer run 1 grid boundary remains unresolved after one extension. Additional optimization would need to remain inside the relevant training folds, with any revised evaluation clearly distinguished from the reported run.
- RF importance is an impurity-based ranking, not a measure of SVM-specific causal importance.
- The benchmark is imbalanced, and sensitivity is lower than specificity. Accuracy alone is therefore insufficient.
- The supplementary 136-feature experiment reuses the benchmark. No significance test, paired accession-level error comparison or separate fully nested ablation has yet been reported.
- Biological causes of the remaining 20 false positives and 35 false negatives have not yet been established.

## 12. Reproducibility and generated results

### 12.1. Running the notebook

Use Google Colab with Python, NumPy, pandas, Biopython, scikit-learn, Joblib, Matplotlib and Seaborn. Upload `corrected_dataset.zip` and execute the notebook in order. The original five CV folds are used directly. The RF random state is fixed at 0. Package versions were not pinned in the supplied notebook, so exact numerical reproduction across different software versions is not guaranteed.

| Notebook section | Main code operation |
|---|---|
| 1. Load the corrected data | `table`, `fasta`, `attach_sequences` |
| 2. Define the features | `composition`, `net_charge`, `profile`, `fixed_features`, `median_n`, `features` |
| 3. RF feature selection and SVM training functions | `prepare_fit`, `select_params`, `train_model`, `predict`, `metrics` |
| 4. SVM nested cross-validation | Outer loop; training-only tuning; outer evaluation |
| 4.1. Plots | Read saved nested CV metrics and grids |
| 5. Final SVM hyperparameter selection and model training | `select_params(train, FOLDS)`, `train_model(train, params)` |
| 5.1. Plots | Read final grid, parameter and RF ranking files |
| 6. Independent SVM benchmarking | Load frozen model and predict on held-out proteins |
| 6.1. Plots | Benchmark confusion matrices and metric comparisons |
| 6.2. All-feature SVM | Fit an additional SVM with k = 136 using training data |
| 6.3. Comparison | Compare both benchmark result tables |
| 6.4. Plots | Visualize the supplementary comparison |
| 7. Export | Archive the results directory and download |

The notebook originally uploaded contains Sections 1–7 of the primary protocol; the additional plotting and all-feature sections were developed subsequently in Colab. The table describes the resulting workflow, not a claim that the earlier uploaded notebook already contains every added cell.

### 12.2. Numerical and model outputs

All paths below are relative to `svm_results/`.

| File | Contents |
|---|---|
| `svm_nested_cv_metrics.tsv` | Selected parameters and outer test metrics for each of five runs |
| `svm_nested_cv_mean_se.tsv` | Mean and standard error of seven performance metrics |
| `svm_nested_cv_predictions.tsv` | All 7,864 out-of-fold predictions, scores and metadata |
| `svm_nested_cv_grid.tsv` | Tested hyperparameters and mean inner MCC, with outer fold ID |
| `svm_nested_cv_selected_features.tsv` | Selected features and ranks by outer refit |
| `svm_best_per_k_all_folds.tsv` | Best validation combination per k and outer fold (additional plot section) |
| `svm_final_cv_grid.tsv` | Final five-fold validation hyperparameter grid |
| `svm_final_parameters.tsv` | Final n, k, C, gamma, tuning score, grid flag and training size |
| `svm_final_rf_ranking.tsv` | All 136 RF importance values and selected-feature flags |
| `svm_final_model.joblib` | Frozen RF-SVM parameters, scaler, selected features and RF importance dictionary |
| `svm_final_best_per_k.tsv` | Best final validation combination per k (additional plot section) |
| `svm_final_selected_features.tsv` | Selected feature importance table (additional plot section) |
| `svm_final_feature_category_summary.tsv` | Retained and excluded feature categories (additional plot section) |
| `svm_benchmark_metrics.tsv` | Primary benchmark parameters and metrics |
| `svm_benchmark_predictions.tsv` | Primary benchmark labels, predictions, decision scores and metadata |
| `svm_training_features_final_n.tsv` | Raw 136-feature matrix for 7,864 training proteins at final n |
| `svm_benchmark_features_final_n.tsv` | Raw 136-feature matrix for 1,968 benchmark proteins at final n |
| `svm_cv_benchmark_comparison.tsv` | Comparison of CV and benchmark metrics (additional plot section) |
| `svm_final_model_k136.joblib` | Frozen all-feature baseline SVM and scaler |
| `svm_benchmark_predictions_k136.tsv` | All-feature benchmark predictions and metadata |
| `svm_benchmark_metrics_k136.tsv` | All-feature benchmark parameters and metrics |
| `svm_feature_selection_benchmark_comparison.tsv` | Direct 68 vs 136 benchmark metric comparison |
| `plots/` | Figures saved at 300 DPI by the corresponding plotting cells |

All-feature output filenames are different from the primary model filenames, so the primary results are not overwritten. Recreate the ZIP after running all added cells to include the new outputs:

```python
import shutil
from google.colab import files

archive = shutil.make_archive("svm_results", "zip", OUT)
files.download(archive)
```

The plots listed in this README refer to the filenames produced by the additional plotting code. Commit the actual files to the repository before enabling the commented image links. The README itself does not assume the images have already been uploaded to GitHub.

## 13. Next steps and guideline alignment

| Course requirement | Status |
|---|---|
| N-terminal composition with fitting-derived median n | Completed |
| Additional sequence-derived features | Completed |
| RF feature importance and top-k selection | Completed |
| Fixed RF configuration | Completed |
| Standardization fitted on training subsets only | Completed |
| RBF-SVM and joint search of k, C and gamma | Completed, with one unresolved outer grid boundary |
| Predefined 5-fold outer / 4-fold inner CV | Completed |
| Outer performance mean ± SE | Completed |
| Final training-only five-fold optimization | Completed |
| Full-training production model refit | Completed |
| Independent benchmark evaluation | Completed |
| Supplementary all-feature benchmark comparison | Completed |
| Biological FP and FN analysis | Remaining |
| Taxonomic error analysis | Remaining |
| Comparison with von Heijne method | Remaining |

The next required stage is the qualitative error analysis described in the benchmarking lecture (slides 4–8):

1. **False positives:** among the 20 benchmark false positives of the primary model, calculate the fraction with an annotated TM helix starting within the first 90 residues. Also compare FP rates among TM-positive and TM-negative benchmark negatives, using the corresponding class-specific denominators. TM annotation is metadata, not an SVM predictor.
2. **False negatives:** compare the 848 training positives, 178 benchmark true positives and 35 benchmark false negatives in terms of actual SP length, first-n composition (n = 22 for the final model), and other adopted features. Use the saved feature matrices and metadata to investigate possible biological differences.
3. **Taxonomy:** compare prediction errors across kingdoms and species while accounting for the different sample sizes in each taxonomic group.
4. **Method comparison:** compare the primary SVM and von Heijne models using their corresponding nested/CV and independent benchmark results, and discuss their error profiles.

### Sources and documentation

- C. Savojardo, *Laboratory of Bioinformatics II: Methods, SVM*, A.Y. 2026–2027, slides 30–41 (`04-Methods-SVM-2026.pdf`).
- C. Savojardo, *Feature Extraction and Selection*, A.Y. 2026–2027 (`04-Methods-FeatureExtractionSelection-2026.pdf`).
- C. Savojardo, *Benchmarking and Analysis of Results*, A.Y. 2026–2027, slides 3–8 (`05-Benchmarking and analysis of results.pdf`).
- Executed `04_SVM_Feature_Engineering_Corrected.ipynb` and subsequent Colab outputs for final per-k validation and the k = 136 benchmark comparison.

The methodological descriptions and results document the actual executed 136-candidate-feature, fixed-RF pipeline. Alternative feature definitions and RF tuning discussed during development are not reported as completed experiments.
