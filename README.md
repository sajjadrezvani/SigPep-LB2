# 🧬 Signal Peptide Prediction

## Laboratory of Bioinformatics II — Module 2
### Group 12: Sajjad - Sara - Roksana - Silvia

A computational study of **signal peptide prediction in eukaryotic proteins**, combining classical bioinformatics methods with machine-learning approaches.

---

## ✅ Progress Update

### Setup

- Configuration of VM, VPN, and GitHub repository.

### Data Collection

#### Common Selection Criteria

- Reviewed UniProtKB/SwissProt proteins.
- Eukaryotic organisms.
- Evidence at protein level.
- Non-fragmented sequences.
- Minimum protein length of 40 amino acids.

#### Positive Dataset

- Experimentally supported signal peptide annotations (ECO:0000269).
- Signal peptide starting at residue 1.
- Exact and known cleavage-site position.
- Minimum signal peptide length of 14 residues.
- Exclusion of non-cleaved signal peptides.
- Availability of at least two residues after the cleavage site.

> Positive: 2,972 retrieved → 2,961 initially filtered → 2,956 final validated proteins.

Five proteins annotated as `Not cleaved` were excluded. The additional post-cleavage residue availability filter did not remove any further proteins.

#### Negative Dataset

- Absence of signal peptide annotations at any evidence level.
- Experimental localization in the cytosol, nucleus, mitochondrion, plastid, peroxisome, or cell membrane.
- Conservative exclusion of secretory-pathway-related localizations.
- Boolean annotation indicating whether a transmembrane region starts within the first 90 residues.

> Negative: 20,975 retrieved (non-conservative) → 19,595 final (conservative filtering).

#### Data Collection Results

| Dataset | Initially Retrieved | Final Validated |
|---|---:|---:|
| Positive | 2,972 | 2,956 |
| Negative | 20,975 | 19,595 |
| **Total** | **23,947** | **22,551** |

---

### Data Preparation

#### Redundancy Reduction (MMseqs2)

Positive and negative sequences were clustered separately using MMseqs2 to reduce sequence redundancy.

| Parameter | Value |
|---|---|
| Clustering method | Connected components |
| Sequence identity | ≥30% |
| Alignment coverage | ≥40% |
| Coverage mode | Both query and target |
| Cluster mode | `--cluster-mode 1` |
| Coverage mode parameter | `--cov-mode 0` |
| Representative selection | One sequence per cluster |

The positive dataset was re-clustered after annotation validation, while the previously clustered negative dataset was retained.

#### Redundancy Reduction Results

| Dataset | Before Clustering | After Clustering | Reduction |
|---|---:|---:|---:|
| Positive | 2,956 | 1,061 | 64.11% |
| Negative | 19,595 | 8,771 | 55.24% |
| **Total** | **22,551** | **9,832** | **56.40%** |

#### 80/20 Training and Benchmarking Split

| Dataset | Positive | Negative | Total |
|---|---:|---:|---:|
| Training (80%) | 848 | 7,016 | 7,864 |
| Benchmarking (20%) | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

The benchmarking dataset is reserved for the final independent evaluation of the prediction models.

#### Stratified 5-Fold Cross-Validation (Training Set)

The negative-to-positive ratio was preserved across all five folds at approximately 8.27:1.

| Fold | Positive | Negative | Total |
|---|---:|---:|---:|
| Fold 0 | 170 | 1,404 | 1,574 |
| Fold 1 | 170 | 1,403 | 1,573 |
| Fold 2 | 170 | 1,403 | 1,573 |
| Fold 3 | 169 | 1,403 | 1,572 |
| Fold 4 | 169 | 1,403 | 1,572 |
| **Total** | **848** | **7,016** | **7,864** |

#### Transmembrane (TM) Annotation

Negative proteins were annotated using a Boolean feature (`tm_helix_first_90`) indicating whether an annotated transmembrane helix starts within the first 90 residues.

| TM Annotation | Training | Benchmarking | Total | Percentage |
|---|---:|---:|---:|---:|
| True | 595 | 156 | 751 | 8.56% |
| False | 6,421 | 1,599 | 8,020 | 91.44% |
| **Total** | **7,016** | **1,755** | **8,771** | **100%** |

This annotation is retained for benchmarking and false-positive analysis, since hydrophobic transmembrane regions can resemble signal peptides. It is not used as a classifier input feature.

#### Dataset Quality Control

- [x] Validation of experimental signal peptide annotations.
- [x] Exclusion of invalid cleavage-site annotations.
- [x] Verification of post-cleavage residue availability.
- [x] Verification of accession uniqueness.
- [x] Verification of consistency between TSV and FASTA files.
- [x] Verification of absence of overlapping accessions.
- [x] Verification of training and benchmarking separation.
- [x] Verification of cross-validation subset assignments.

---


---

## 📊 Data Analysis and Plots

### Amino-acid composition

The amino-acid composition of signal peptides was compared between the **training set**, **benchmark set**, and a reference collection of reviewed eukaryotic signal peptides retrieved from **SwissProt**.

The three distributions are generally similar. Hydrophobic residues are strongly represented, particularly **Leucine (L)** and **Alanine (A)**, which is consistent with the hydrophobic nature of signal peptides.

![Amino-acid composition](results/aa_composition.png)

---

### Protein length distributions

Protein-length distributions were compared across the **positive**, **negative**, **training**, and **benchmark** datasets.

The training and benchmark curves show very similar distributions, suggesting that the 80/20 split preserved the overall protein-length characteristics of the dataset.

![Protein length distributions](results/protein_lengths.png)

The positive and negative datasets were also compared separately.

Positive proteins are more concentrated at shorter protein lengths, whereas the negative dataset has a broader distribution extending toward longer proteins.

![Positive vs Negative protein lengths](results/pos_neg_lengths.png)

---

### Signal peptide length distribution

Signal peptide lengths were compared between positive sequences in the **training** and **benchmark** sets.

The two distributions strongly overlap, with most signal peptides concentrated around approximately **20–25 amino acids**. This indicates that the split preserved the signal-peptide-length distribution.

![Signal peptide length distribution](results/sp_lengths.png)

---

### Cleavage-site sequence logos

Sequence logos were generated for positive proteins to visualize amino-acid preferences around the annotated signal-peptide cleavage site.

For each positive sequence, a window around the cleavage site was extracted, covering:

- **−13 to −1**: residues upstream of the cleavage site  
- **+1 to +2**: residues downstream of the cleavage site  

Separate sequence logos were generated for the **training** and **benchmark** sets to compare positional amino-acid patterns around the cleavage region.

Both datasets show very similar patterns. **Leucine (L)** is strongly enriched in the upstream region, together with other hydrophobic residues such as **Valine (V), Isoleucine (I), and Alanine (A)**. This is expected because the central region of a signal peptide forms a **hydrophobic core**, which is important for recognition by the signal-recognition machinery and interaction with the ER membrane/translocation system.

Close to the cleavage site, **Alanine (A)** is particularly enriched, while **Glycine (G)** and **Serine (S)** are also common. These residues are small and mostly uncharged, making them favorable around the cleavage site where the signal peptidase requires relatively small residues for efficient recognition and cleavage. This pattern is consistent with the classical **−3, −1 rule**, in which small neutral residues are preferred near the signal-peptidase cleavage site.

The similarity between the training and benchmark logos also indicates that the characteristic cleavage-site sequence pattern was preserved after the dataset split.

#### Training set

![Training sequence logo](results/logo_training.jpg)

#### Benchmark set

![Benchmark sequence logo](results/logo_bench.jpg)
---

### Taxonomic distribution

The taxonomic composition of the datasets was analyzed to verify whether the training and benchmark sets retained similar biological distributions.

#### Training set

The training set is mainly composed of proteins from **Metazoa**, followed by **Fungi** and **Plants**, with a small fraction belonging to other eukaryotic groups.

![Training kingdom distribution](results/training_kingdom.png)

#### Benchmark set

The benchmark set shows a very similar kingdom-level composition, suggesting that the 80/20 split preserved the overall taxonomic distribution.

![Benchmark kingdom distribution](results/benchmark_kingdom.png)

---

### Most represented species

The ten most represented species were examined independently in the training and benchmark sets.

The major species represented in both datasets include **Homo sapiens**, **Saccharomyces cerevisiae**, **Arabidopsis thaliana**, **Mus musculus**, and **Schizosaccharomyces pombe**.

#### Training set

![Training Top 10 species](results/training_species.png)

#### Benchmark set

![Benchmark Top 10 species](results/benchmark_species.png)



---

## Other Plots

Plot1: 
![alt](https://github.com/sajjadrezvani/SigPep-LB2/blob/main/results/Rep%20seq%20plot.png)

Plot1: 
![alt](https://github.com/sajjadrezvani/SigPep-LB2/blob/main/results/cluster%20population%20plot.png)

---

---

### Analysis summary

The exploratory analysis shows that:

- Training and benchmark sets have very similar amino-acid composition patterns.
- Their overall protein-length distributions are also highly similar.
- Positive and negative proteins show different protein-length distributions.
- Signal-peptide-length distributions are strongly consistent between the training and benchmark sets.
- Kingdom-level taxonomic composition is preserved after the 80/20 split.
- The most represented species are similar in both datasets.
- Signal peptides show a strong representation of hydrophobic amino acids.
- Sequence logos were generated around the cleavage site to investigate positional amino-acid preferences in the training and benchmark positive datasets.

Overall, the training and benchmark datasets preserve the main sequence and taxonomic characteristics of the non-redundant dataset and can be used for the subsequent feature extraction, model training, cross-validation, and benchmark evaluation stages.


## 🗂️ Repository Structure

```text
LB2/
│
├── README.md
├── .gitignore
│
├── src/
│   └── collect_uniprot_data.py
│
├── data/
│   ├── raw/
│   └── processed/
│
├── notebooks/
│
├── results/
│
└── docs/
```


---

## 📌 Project Overview

Signal peptides (SPs) are short N-terminal amino-acid sequences that direct newly synthesized proteins into the **secretory pathway**, enabling their transport through the endoplasmic reticulum (ER), Golgi apparatus, and ultimately to destinations such as the cell membrane or extracellular space.

Predicting signal peptides from protein sequences is an important problem in **protein function prediction, subcellular localization, and genome/proteome annotation**.

This project investigates different computational approaches for identifying signal peptides and their cleavage sites, starting from classical statistical methods and progressing toward machine-learning approaches.

> **Main question:**  
> Can we reliably distinguish proteins containing signal peptides from proteins without signal peptides using sequence information?

---

## 🎯 Objectives

- Collect and curate a high-quality **eukaryotic protein dataset** from UniProtKB.
- Construct positive and negative datasets for signal peptide prediction.
- Analyze sequence and dataset characteristics.
- Extract informative sequence features.
- Implement the **von Heijne weight-matrix approach** for signal peptide/cleavage-site prediction.
- Implement a **feature-based Support Vector Machine (SVM)** approach.
- Evaluate the models using cross-validation and an independent/blind test set.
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

The datasets will be stored in both **TSV** and **FASTA** formats.

---
### Data analysis

Exploratory data analysis was performed on the non-redundant datasets and on the final training and benchmark sets.

The analysis included:

- Amino-acid composition of signal peptides.
- Comparison with reviewed eukaryotic signal peptides from SwissProt.
- Protein-length distributions.
- Positive vs negative protein-length comparison.
- Signal-peptide-length distributions.
- Taxonomic composition at kingdom level.
- Most represented species in the training and benchmark sets.
- Sequence-logo analysis around the signal-peptide cleavage site.
- Comparison of training and benchmark distributions to evaluate whether the 80/20 split preserved the main characteristics of the dataset.

---
## 🚀 LINKS


[DeepSig_connected](https://www.connectedpapers.com/main/f5655e2d2c16774c33b17e5a151352a8dfd82255/DeepSig%3A-deep-learning-improves-signal-peptide-detection-in-proteins/graph)
