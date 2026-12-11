---

## SVM Method: Signal Peptide Classification

### Task 1: Feature Extraction

The purpose of feature extraction is to convert each protein sequence into a numerical vector that captures the biological and physicochemical characteristics of signal peptides.

Features are extracted from the N-terminal region because signal peptides are located at the beginning of protein sequences.

A total of **136 candidate features** are generated for each protein.

### 1. Amino Acid Composition (100 features)

Amino acid composition describes the relative frequency of each of the 20 standard amino acids within a specified sequence region.

#### 1.1. Baseline N-terminal Composition (20 features)

- Calculate the frequency of each amino acid within the first `n` residues.
- Set `n` to the median signal peptide length of the positive proteins in the current training subset.
- Recalculate `n` independently for every cross-validation training split.
- Apply the same `n` to positive and negative proteins in the corresponding training, validation and test subsets.

The amino acid frequencies are normalized so that their sum equals 1.

This feature captures the characteristic amino acid composition of signal peptides while preventing information leakage.

#### 1.2. Regional Amino Acid Composition (80 features)

Calculate amino acid frequencies separately across four non-overlapping N-terminal regions:

| Region | Residue Positions | Features |
|---|---|---:|
| Region 1 | 1-10 | 20 |
| Region 2 | 11-20 | 20 |
| Region 3 | 21-30 | 20 |
| Region 4 | 31-40 | 20 |
| **Total** | | **80** |

- Window size: 10 residues.
- Step size: 10 residues.
- Padding: None.

Regional composition captures changes in amino acid usage along the N-terminal sequence, providing information about the different structural regions of signal peptides.

### 2. Charge (11 features)

Signal peptides frequently contain positively charged residues near their N-terminus. Charge-related features help characterize this property.

All charge features are calculated within the first 40 residues.

#### 2.1. Positively Charged Residue Counts (3 features)

Calculate the individual occurrence counts of:

- Lysine (K).
- Arginine (R).
- Histidine (H).

#### 2.2. Estimated Net Charge (1 feature)

Estimate the net charge of the N-terminal region at physiological pH (pH = 7), considering:

- Positively ionizable residues: K, R and H.
- Negatively ionizable residues: D, E, C and Y.
- The contribution of the actual N-terminal amino group.

The Henderson-Hasselbalch equation is used to estimate the fractional charge of each ionizable group.

An artificial C-terminal charge is not introduced because the extracted region is part of a longer protein.

#### 2.3. Positive-Residue Fraction (7 features)

Calculate the fraction of K, R and H residues in overlapping sliding windows.

- Sequence region: first 40 residues.
- Window size: 10 residues.
- Step size: 5 residues.
- Number of windows: 7.

| Window | Residue Positions |
|---|---|
| 1 | 1-10 |
| 2 | 6-15 |
| 3 | 11-20 |
| 4 | 16-25 |
| 5 | 21-30 |
| 6 | 26-35 |
| 7 | 31-40 |

This feature represents the spatial distribution of positively ionizable residues along the N-terminal region.

### 3. Hydrophobicity (5 features)

Hydrophobicity is one of the most informative characteristics of signal peptides because their central H-region typically contains hydrophobic amino acids.

Hydrophobicity is calculated using the **Kyte-Doolittle scale**.

- Sequence region: first 40 residues.
- Sliding window size: 5 residues.
- Step size: 1 residue.
- Hydrophobicity profile length: 36 values.

The following features are extracted:

| Feature | Description |
|---|---|
| `hydro_mean` | Mean hydrophobicity across the sliding-window profile |
| `hydro_max` | Maximum hydrophobicity across the profile |
| `hydro_max_window_start` | Starting position of the window with the highest mean hydrophobicity |
| `hydro_run_length` | Length of the longest consecutive hydrophobic residue stretch |
| `hydro_run_start` | Starting position of the longest hydrophobic stretch |

A residue is classified as hydrophobic when its Kyte-Doolittle value is greater than zero.

The corresponding amino acids are A, C, F, I, L, M and V.

All starting positions use one-based indexing. If no hydrophobic stretch exists, its length and starting position are set to zero.

The maximum-window starting position is retained instead of its center position because, for a five-residue window, the center is always equal to the starting position plus two. Including both would introduce redundant information.

These features describe the strength, length and location of hydrophobic regions.

### 4. Small-Residue Fraction (7 features)

Small amino acids are biologically relevant because they frequently occur near signal peptide cleavage sites.

The following residues are considered:

- Alanine (A).
- Glycine (G).
- Serine (S).

For each sliding window, calculate:

Small-residue fraction = Number of A, G and S residues / Window length

Parameters:

- Sequence region: first 40 residues.
- Window size: 10 residues.
- Step size: 5 residues.
- Number of windows: 7.

This feature provides information about the local abundance of small residues and potential cleavage-compatible regions.

It is a composition-based proxy for residue size rather than a direct molecular-volume measurement.

### 5. Proline Fraction (7 features)

Proline can disrupt alpha-helical structures because of its distinctive backbone geometry.

For each sliding window, calculate:

Proline fraction = Number of P residues / Window length

Parameters:

- Sequence region: first 40 residues.
- Window size: 10 residues.
- Step size: 5 residues.
- Number of windows: 7.

This feature helps characterize the distribution of potential helix-disrupting residues within the N-terminal region.

### 6. Secondary Structure Propensity (6 features)

Signal peptides often contain an alpha-helical hydrophobic region, while regions surrounding the cleavage site may exhibit different structural tendencies.

Secondary structure-related features are calculated using the **Chou-Fasman propensity scales**.

Three structural propensities are considered:

- Alpha-helix propensity.
- Beta-sheet propensity.
- Turn propensity.

For each scale, a sliding-window profile is calculated.

Parameters:

- Sequence region: first 40 residues.
- Window size: 5 residues.
- Step size: 1 residue.
- Profile length: 36 values.

Two statistical features are extracted from each profile:

| Feature | Description |
|---|---|
| `helix_mean` | Mean alpha-helix propensity |
| `helix_max` | Maximum alpha-helix propensity |
| `sheet_mean` | Mean beta-sheet propensity |
| `sheet_max` | Maximum beta-sheet propensity |
| `turn_mean` | Mean turn propensity |
| `turn_max` | Maximum turn propensity |

These features describe sequence-based structural tendencies rather than experimentally determined secondary structures.

### 7. Polarity

No independent polarity scale is currently implemented.

Polarity-related information is indirectly represented through:

- Amino acid composition.
- Hydrophobicity.
- Charge-related features.

An explicit polarity scale, such as the Grantham polarity scale, could be evaluated as an additional feature in future experiments.

### Feature Extraction Summary

| Feature Category | Number of Features |
|---|---:|
| Baseline N-terminal amino acid composition | 20 |
| Regional amino acid composition | 80 |
| K/R/H counts | 3 |
| Estimated net charge | 1 |
| Positive-residue fractions | 7 |
| Hydrophobicity | 5 |
| Small-residue fractions | 7 |
| Proline fractions | 7 |
| Secondary structure propensity | 6 |
| Independent polarity features | 0 |
| **Total** | **136** |

Each protein is represented by a 136-dimensional numerical feature vector.

### Sliding Window Parameters

| Feature | Sequence Region | Window Size | Step Size |
|---|---|---:|---:|
| Baseline AA composition | First n residues | n | Not applicable |
| Regional AA composition | First 40 residues | 10 | 10 |
| Positive-residue fraction | First 40 residues | 10 | 5 |
| Hydrophobicity profile | First 40 residues | 5 | 1 |
| Small-residue fraction | First 40 residues | 10 | 5 |
| Proline fraction | First 40 residues | 10 | 5 |
| Secondary structure propensity | First 40 residues | 5 | 1 |

### Handling Non-standard Amino Acids

Non-standard amino acids are handled without removing proteins from the predefined datasets.

- Amino acid composition is normalized over standard amino acids.
- If a composition region contains no standard amino acids, uniform frequencies are assigned.
- For physicochemical scales, unknown residues receive the mean value of the 20 standard amino acids.
- For residue counts, charge, fractions and hydrophobic runs, unknown residues are treated as nonmatching or uncharged.

These rules preserve the original training and benchmarking assignments.

### Excluded Predictor Variables

The following metadata are not used as SVM input features:

- UniProt accession.
- Organism and kingdom.
- Annotated cleavage position.
- Annotated transmembrane helices.
- Class label and CV fold assignment.

Cleavage positions are used only to estimate the median signal peptide length of the current training positives.

Transmembrane annotations and taxonomic information are retained for subsequent benchmarking error analysis.

---

## Task 2: Feature Selection

### Random Forest Feature Ranking

Random Forest is used to identify the most informative features for signal peptide classification.

The Random Forest is trained exclusively on the current training subset.

| Parameter | Value |
|---|---|
| Method | RandomForestClassifier |
| Number of trees | 500 |
| Random state | 0 |
| Feature ranking | `feature_importances_` |
| Candidate features | 136 |

The features are ranked in descending order of their importance scores.

Only the top `k` features are retained for SVM training.

The Random Forest ranking is calculated independently for every training split. The same ranking is reused when evaluating different values of `k` within that split.

This prevents feature selection from accessing validation or test data.

### Number of Selected Features

Following the professor's guideline:

k ∈ {D/4, D/2, D}

where D is the total number of candidate features.

For D = 136:

| Configuration | Selected Features |
|---|---:|
| D/4 | 34 |
| D/2 | 68 |
| D | 136 |

The optimal number of features is determined jointly with the SVM hyperparameters during cross-validation.

The actual selected features are therefore determined by the training results rather than predefined manually.

---

## Task 3: Feature Standardization

The selected features have different numerical ranges and units.

To prevent large-scale variables from dominating the SVM, the selected features are standardized using `StandardScaler` from scikit-learn.

For each feature:

z = (x - mean) / standard deviation

The mean and standard deviation are estimated exclusively from the current training subset.

The fitted scaler is then applied to the corresponding validation or test subset without refitting.

---

## Task 4: SVM Classification

A Support Vector Machine with a Radial Basis Function (RBF) kernel is used for binary signal peptide classification.

| Class | Label |
|---|---:|
| Signal peptide-containing protein | 1 |
| Non-signal peptide protein | 0 |

The RBF kernel allows the classifier to capture nonlinear relationships between the extracted features.

### Hyperparameters

Three hyperparameters are optimized jointly:

| Parameter | Description | Initial Search Space |
|---|---|---|
| k | Number of selected features | 34, 68, 136 |
| C | Regularization parameter | 1, 4, 16 |
| gamma | RBF kernel coefficient | 0.5/k, 1/k, 2/k |

The initial grid contains:

3 × 3 × 3 = 27 combinations.

The optimal combination is selected by maximizing the mean Matthews Correlation Coefficient (MCC) across the inner validation folds.

If an optimal value lies on an expandable boundary of the search grid, the grid is extended once.

If the optimum remains on an expandable boundary, it is flagged for further investigation using training data only.

The benchmarking dataset is never used for hyperparameter optimization.

---

## Task 5: Nested Cross-Validation

Nested cross-validation is implemented according to the professor's SVM guideline.

The five predefined subsets generated during data preparation are retained without reshuffling.

### Training Dataset

| Class | Number of Proteins |
|---|---:|
| Positive | 848 |
| Negative | 7,016 |
| **Total** | **7,864** |

### 5.1. Outer Cross-Validation

The outer loop consists of five runs.

In each run:

- One subset is reserved as the independent outer test fold.
- The remaining four subsets are used for training and model selection.

| Outer Run | Test Fold | Available Training Folds |
|---|---|---|
| 1 | 0 | 1, 2, 3, 4 |
| 2 | 1 | 0, 2, 3, 4 |
| 3 | 2 | 0, 1, 3, 4 |
| 4 | 3 | 0, 1, 2, 4 |
| 5 | 4 | 0, 1, 2, 3 |

Each training protein is evaluated exactly once as part of an outer test fold.

### 5.2. Inner Cross-Validation

Within each outer run, four-fold cross-validation is performed using the four available training subsets.

For each inner run:

1. Reserve one subset for validation.
2. Use the other three subsets for model fitting.
3. Calculate the median signal peptide length (n) from the fitting positives.
4. Extract features using the calculated n.
5. Train a Random Forest on the fitting subset.
6. Rank the candidate features.
7. Select the top k features.
8. Fit the StandardScaler on the selected fitting features.
9. Train the RBF-SVM using a candidate combination of k, C and gamma.
10. Evaluate the model on the validation subset using MCC.

The combination with the highest mean validation MCC across the four inner folds is selected.

For equal MCC values, the implementation prefers smaller k, followed by smaller C and a smaller gamma multiplier.

### 5.3. Outer Model Evaluation

After hyperparameter optimization:

1. Combine all four outer training subsets.
2. Recalculate the median signal peptide length.
3. Recompute the feature matrix.
4. Recalculate Random Forest feature importance.
5. Select the optimal number of features.
6. Refit the StandardScaler.
7. Retrain the SVM using the selected hyperparameters.
8. Evaluate the model once on the held-out outer test subset.

The outer test subset is never used for feature selection, standardization or hyperparameter optimization.

---

## Task 6: Performance Evaluation

The following performance metrics are calculated for each outer test fold:

| Metric | Description |
|---|---|
| MCC | Overall agreement between predicted and actual labels |
| Accuracy | Fraction of correctly classified proteins |
| Precision | Fraction of predicted positives that are true positives |
| Recall | Fraction of actual positives correctly identified |
| F1-score | Harmonic mean of precision and recall |
| Specificity | Fraction of actual negatives correctly identified |
| Balanced accuracy | Mean of recall and specificity |

The confusion matrix is also recorded:

- True Positive (TP).
- True Negative (TN).
- False Positive (FP).
- False Negative (FN).

MCC is used as the primary optimization metric because the dataset is imbalanced, containing considerably more negative than positive proteins.

### Cross-Validation Summary

For each performance metric, report the mean and standard error across the five outer runs.

SE = SD / sqrt(5)

The nested cross-validation results provide an estimate of model generalization performance without using the independent benchmarking dataset.

---

## Task 7: Final SVM Model Training

After nested cross-validation, a separate five-fold hyperparameter search is performed using the complete training dataset.

The purpose of this step is to determine the final hyperparameter configuration for the production model.

Final training procedure:

1. Perform five-fold cross-validation on all training subsets.
2. Jointly optimize k, C and gamma using mean validation MCC.
3. Calculate the median signal peptide length using all 848 training positives.
4. Extract features for all 7,864 training proteins.
5. Recalculate Random Forest feature importance.
6. Retain the final top-k features.
7. Fit the final StandardScaler.
8. Train the final RBF-SVM.
9. Save the trained model and preprocessing parameters.

The production model is trained on the complete training dataset.

The final tuning score is not treated as an additional independent performance estimate.

---

## Task 8: Independent Benchmarking

The independent benchmarking dataset is loaded only after the final model has been trained and saved.

### Benchmarking Dataset

| Class | Number of Proteins |
|---|---:|
| Positive | 213 |
| Negative | 1,755 |
| **Total** | **1,968** |

The benchmark sequences are processed using:

- The final training-derived median signal peptide length.
- The same feature extraction functions.
- The final selected features.
- The previously fitted StandardScaler.
- The frozen SVM classifier.

No model parameters are recalculated using the benchmarking dataset.

The final predictions, SVM decision scores, confusion matrix and performance metrics are saved for independent evaluation.

---

## Complete SVM Workflow

```mermaid
flowchart TD
    A[Corrected training dataset] --> B[Predefined CV subsets]
    B --> C[Nested cross-validation]
    C --> D[Calculate training median SP length]
    D --> E[Extract 136 candidate features]
    E --> F[Random Forest feature ranking]
    F --> G[Top-k feature selection]
    G --> H[Feature standardization]
    H --> I[RBF-SVM classification]
    I --> J[Joint optimization of k, C and gamma]
    J --> K[Outer test evaluation]
    K --> L[Mean and standard error]
    L --> M[Final five-fold optimization]
    M --> N[Retrain on complete training dataset]
    N --> O[Freeze and save final model]
    O --> P[Independent benchmarking]
    P --> Q[Save predictions and performance metrics]
    Q --> R[Subsequent biological error analysis]
