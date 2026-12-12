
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

### 1. Amino-acid Composition

Comparison of amino-acid frequencies between the training set, benchmark set, and reviewed SwissProt sequences.

![Amino-acid composition](aa_composition.png)

### 2. N-terminal Amino-acid Composition

Analysis of amino-acid composition in the N-terminal region of protein sequences.

![N-terminal amino-acid composition](N-Terminal%20AA%20composition_A.png)

### 3. Taxonomic Distribution

Analysis of the taxonomic composition of the datasets.

![Taxonomic distribution](taxonomic.png)

### 4. Benchmark Kingdom Distribution

Distribution of protein sequences across different taxonomic kingdoms in the benchmark dataset.

![Benchmark kingdom distribution](benchmark_kingdom.png)

### 5. Benchmark Species Distribution

Analysis of the most represented species in the benchmark dataset.

![Benchmark species distribution](benchmark_species.png)

### 6. Cluster Population Distribution

Analysis of sequence cluster sizes during dataset preparation.

![Cluster population distribution](cluster%20population%20plot.png)

### 7. Sequence Logo

Visualization of amino-acid conservation around the signal-peptide cleavage site.

![Sequence logo](Sequence%20logo.png)

---

## 🚀 Links

- [UniProtKB](https://www.uniprot.org/)
- [DeepSig — Connected Papers](https://www.connectedpapers.com/main/f5655e2d2c16774c33b17e5a151352a8dfd82255/DeepSig%3A-deep-learning-improves-signal-peptide-detection-in-proteins/graph)
