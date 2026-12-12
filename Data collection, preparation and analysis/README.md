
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

## 🧪 Dataset

Protein sequences are collected from **UniProtKB** and restricted to **eukaryotic proteins**.

### Positive Dataset

Positive examples satisfy the project criteria, including:

- Reviewed UniProt entries
- No protein fragments
- Experimental evidence for a signal peptide
- Protein-level evidence for protein existence
- Protein length ≥ 40 amino acids
- Signal peptide length > 13 amino acids
- Known signal peptide cleavage site

### Negative Dataset

Negative examples satisfy:

- Reviewed UniProt entries
- No protein fragments
- Protein-level evidence for protein existence
- Protein length ≥ 40 amino acids
- No annotated signal peptide at any evidence level
- Experimental localization to selected non-secretory compartments

The datasets are stored in both **TSV** and **FASTA** formats.

---

## 📊 Data Analysis

Exploratory data analysis was performed on the non-redundant datasets and on the final training and benchmark sets.

The analysis aimed to characterize the datasets and evaluate whether the 80/20 split preserved their main biological and statistical properties.

### 1. Amino-acid Composition

Comparison of amino-acid composition across the training dataset, benchmark dataset, and reviewed SwissProt sequences.

![Amino-acid composition](./amino_acid_composition.png)

### 2. Protein Length Distribution

Analysis and comparison of protein-length distributions in positive and negative datasets.

![Protein length distribution](./protein_length_distribution.png)

### 3. Signal Peptide Length Distribution

Comparison of signal peptide lengths across the training and benchmark datasets.

![Signal peptide length distribution](./signal_peptide_length_distribution.png)

### 4. Kingdom Distribution

Analysis of the taxonomic composition of the datasets at the kingdom level.

![Kingdom distribution](./kingdom_distribution.png)

### 5. Species Distribution

Analysis of the most represented species in the training and benchmark datasets.

![Species distribution](./species_distribution.png)

### 6. Cleavage-site Sequence Logos

Visualization of amino-acid conservation and sequence preferences around the signal peptide cleavage site.

![Cleavage-site sequence logos](./cleavage_site_logos.png)

---

## 🚀 Links

- [UniProtKB](https://www.uniprot.org/)
- [DeepSig — Connected Papers](https://www.connectedpapers.com/main/f5655e2d2c16774c33b17e5a151352a8dfd82255/DeepSig%3A-deep-learning-improves-signal-peptide-detection-in-proteins/graph)
