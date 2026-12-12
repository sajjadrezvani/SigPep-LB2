
# 🧬 Signal Peptide Prediction

## Project Objectives

- Analyze sequence and dataset characteristics.
- Extract informative sequence features.
- Implement the **von Heijne weight-matrix approach** for signal peptide and cleavage-site prediction.
- Implement a **feature-based Support Vector Machine (SVM)** approach.
- Evaluate the models using cross-validation and an independent blind test set.
- Compare the approaches and analyze their strengths and limitations.
- Discuss more recent approaches to signal peptide prediction.

The project therefore covers both:

1. **Signal peptide detection** — does the protein contain a signal peptide?
2. **Cleavage-site prediction** — where is the signal peptide cleaved?

---

## 1. 🧪 Data Collection

Protein sequences were collected from **UniProtKB/Swiss-Prot** and restricted to reviewed eukaryotic proteins.

### 1.1. Positive Dataset

Positive examples satisfy the following criteria:

- Eukaryotic proteins.
- Reviewed UniProt entries.
- No protein fragments.
- Experimental evidence for a signal peptide.
- Protein-level evidence for protein existence.
- Protein length ≥ 40 amino acids.
- Signal peptide length > 13 amino acids.
- Known signal peptide cleavage site.

The positive dataset provides experimentally annotated signal peptides and their cleavage positions.

### 1.2. Negative Dataset

Negative examples satisfy the following criteria:

- Eukaryotic proteins.
- Reviewed UniProt entries.
- No protein fragments.
- Protein-level evidence for protein existence.
- Protein length ≥ 40 amino acids.
- No annotated signal peptide at any evidence level.
- Experimental localization to selected non-secretory compartments.

The negative dataset provides proteins without annotated signal peptides for training and evaluating the classification models.

### 1.3. Dataset Filtering

Additional validation and filtering were performed before redundancy reduction.

| Dataset | Initially collected | After filtering |
|---|---:|---:|
| Positive | 2,972 | 2,961 |
| Negative | 20,975 | 19,595 |
| Total | 23,947 | 22,556 |

The datasets were stored in both **TSV** and **FASTA** formats.

---

## 2. ⚙️ Data Preparation

### 2.1. Redundancy Reduction

Redundancy reduction was performed using **MMseqs2** to reduce sequence similarity within the datasets and minimize redundancy-related bias.

The positive and negative datasets were clustered separately.

The following clustering parameters were used:

| Parameter | Value |
|---|---|
| Minimum sequence identity | 30% |
| Minimum sequence coverage | 40% |
| Coverage mode | 0 — bidirectional coverage |
| Clustering mode | 1 — connected component |

One representative sequence was retained from each cluster.

This procedure reduces the overrepresentation of highly similar sequences and improves dataset diversity.

### 2.2. Non-redundant Datasets

After clustering and representative-sequence selection, the final dataset contained:

| Dataset | Before clustering | After clustering |
|---|---:|---:|
| Positive | 2,961 | 1,061 |
| Negative | 19,595 | 8,771 |
| Total | 22,556 | 9,832 |

The final dataset consisted of **9,832 unique proteins**, including:

- 1,061 positive proteins.
- 8,771 negative proteins.

The positive-to-negative class ratio was approximately **1:8.27**.

### 2.3. Training and Benchmark Dataset Separation

The non-redundant datasets were divided into two independent partitions using an approximately **80/20 split**:

- **Training dataset (80%)** — used for model development and cross-validation.
- **Benchmark dataset (20%)** — reserved for independent model evaluation.

The class distribution was preserved as closely as possible during dataset splitting.

| Dataset | Positive | Negative | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Benchmark | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

The benchmark dataset was excluded from model training, feature selection, feature scaling, and hyperparameter optimization.

### 2.4. Five-fold Cross-validation

The training dataset was divided into five stratified subsets to preserve the positive-to-negative class ratio across folds.

| Fold | Positive | Negative | Total |
|---|---:|---:|---:|
| Fold 0 | 170 | 1,404 | 1,574 |
| Fold 1 | 170 | 1,403 | 1,573 |
| Fold 2 | 170 | 1,403 | 1,573 |
| Fold 3 | 169 | 1,403 | 1,572 |
| Fold 4 | 169 | 1,403 | 1,572 |
| **Total** | **848** | **7,016** | **7,864** |

Each fold serves as a validation set once, while the remaining four folds are used for training.

The independent benchmark dataset remains separate throughout cross-validation.

### 2.5. Sequence Similarity Verification

An additional MMseqs2 sequence-similarity verification procedure was implemented to investigate potential sequence redundancy and similarity between the training and benchmark datasets.

The verification parameters include:

- Minimum sequence identity: 30%.
- Minimum bidirectional sequence coverage: 40%.
- Sensitivity: 7.5.
- Maximum E-value: 0.001.

This procedure is intended to identify potential similarity-related data leakage between dataset partitions.

The verification results have not yet been established.

---

## 3. 📊 Data Analysis

Exploratory data analysis was performed on the non-redundant datasets and on the final training and benchmark sets.

The analysis included:

- Amino-acid composition of signal peptides.
- Comparison with reviewed eukaryotic signal peptides from SwissProt.
- Protein-length distributions.
- Positive vs. negative protein-length comparison.
- Signal-peptide-length distributions.
- Taxonomic composition at kingdom level.
- Most represented species in the training and benchmark sets.
- Sequence-logo analysis around the signal-peptide cleavage site.
- Comparison of training and benchmark distributions to evaluate whether the 80/20 split preserved the main characteristics of the dataset.

### 3.1. Amino-acid Composition

The amino-acid composition of signal peptides was analyzed and compared between the training dataset, benchmark dataset, and reviewed eukaryotic signal peptides from SwissProt.

This analysis investigates the characteristic amino-acid preferences of signal peptides, particularly the enrichment of hydrophobic residues.

![Amino-acid composition](./amino_acid_composition.png)

### 3.2. Protein Length Distribution

Protein-length distributions were analyzed to characterize the datasets and compare positive and negative protein sequences.

The comparison also helps evaluate whether the training and benchmark datasets have similar protein-length characteristics.

![Protein length distribution](./protein_length_distribution.png)

### 3.3. Signal Peptide Length Distribution

The distribution of signal peptide lengths was investigated in the positive datasets.

Training and benchmark distributions were compared to evaluate whether the dataset splitting procedure preserved signal peptide length characteristics.

![Signal peptide length distribution](./signal_peptide_length_distribution.png)

### 3.4. Kingdom Distribution

Taxonomic composition was analyzed at the kingdom level to characterize the biological diversity of the datasets.

The distributions were compared between training and benchmark datasets to investigate potential taxonomic biases introduced during dataset splitting.

![Kingdom distribution](./kingdom_distribution.png)

### 3.5. Species Distribution

The most represented species were investigated in the training and benchmark datasets.

This analysis helps identify potentially overrepresented organisms and evaluate the taxonomic representativeness of the datasets.

![Species distribution](./species_distribution.png)

### 3.6. Cleavage-site Sequence Logos

Sequence logos were generated to investigate amino-acid conservation and positional preferences around the signal peptide cleavage site.

The sequence window included:

- Positions −13 to −1 upstream of the cleavage site.
- Positions +1 to +2 downstream of the cleavage site.

This analysis provides insight into the characteristic sequence patterns associated with signal peptide cleavage and the biological basis of position-specific prediction methods.

The training and benchmark sequence logos were compared to investigate the preservation of cleavage-site characteristics.

![Cleavage-site sequence logos](./cleavage_site_logos.png)

### 3.7. Training and Benchmark Comparison

The training and benchmark datasets were compared in terms of:

- Amino-acid composition.
- Protein-length distribution.
- Signal peptide length distribution.
- Kingdom distribution.
- Species representation.
- Cleavage-site sequence characteristics.

These comparisons were performed to evaluate whether the dataset splitting procedure preserved the main biological and statistical characteristics of the original non-redundant dataset.

---

## 🚀 Links

- [UniProtKB](https://www.uniprot.org/)
- [MMseqs2](https://github.com/soedinglab/MMseqs2)
- [DeepSig — Connected Papers](https://www.connectedpapers.com/main/f5655e2d2c16774c33b17e5a151352a8dfd82255/DeepSig%3A-deep-learning-improves-signal-peptide-detection-in-proteins/graph)
