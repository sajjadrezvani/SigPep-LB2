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

## 📊 Data Analysis and Plots

Exploratory data analysis was performed on the corrected, non-redundant dataset to characterize its biological properties and assess the consistency of the training and benchmark sets before implementing the prediction methods.

### Dataset summary and validation

The corrected dataset contains **9,832 unique eukaryotic proteins**, divided into training (80%) and benchmark (20%) sets.

| Dataset | Positive (SP) | Negative (NO_SP) | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Benchmark | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

Dataset validation confirmed that:

- All protein accessions are unique across the four subsets.
- FASTA sequences and TSV metadata contain matching accessions.
- No accession overlap exists between the training and benchmark sets.
- All five previously identified invalid accessions were excluded.
- The positive-to-negative class ratio was preserved during the 80/20 split.

The dataset is imbalanced, with approximately **10.79% positive** and **89.21% negative** proteins. This imbalance should be considered when evaluating classification performance.

---

### Amino-acid composition

The amino-acid composition of experimentally annotated signal peptides was compared between the **training set**, **benchmark set**, and the overall amino-acid composition of the **Swiss-Prot database (release 2026_04)**.

Signal peptides were extracted using their annotated cleavage positions. Relative frequencies were calculated over the 20 standard amino acids.

A total of 19,512 standard amino-acid residues were analyzed in the training set and 4,948 in the benchmark set. One non-standard residue (X) was excluded from the training composition calculation.

Amino acids were grouped according to their physicochemical properties:

- **Apolar:** G, A, V, P, L, I, M
- **Aromatic:** F, W, Y
- **Polar:** S, T, C, N, Q, H
- **Charged:** D, E, K, R

Selected amino-acid frequencies are reported below.

| Amino acid | Training (%) | Benchmark (%) | Swiss-Prot (%) |
|---|---:|---:|---:|
| Leucine (L) | 22.10 | 21.16 | 9.65 |
| Alanine (A) | 14.25 | 14.71 | 8.26 |
| Valine (V) | 8.12 | 8.59 | 6.86 |
| Methionine (M) | 6.25 | 5.80 | 2.41 |
| Phenylalanine (F) | 5.01 | 4.87 | 3.86 |
| Aspartic acid (D) | 0.84 | 0.83 | 5.47 |
| Glutamic acid (E) | 1.45 | 1.33 | 6.72 |
| Lysine (K) | 2.22 | 2.28 | 5.80 |
| Arginine (R) | 3.39 | 3.58 | 5.53 |

![Amino-acid composition](results/amino_acid_composition.png)

The training and benchmark signal peptides show similar amino-acid compositions but differ considerably from the Swiss-Prot background.

**Leucine (L)** is the most abundant residue in both datasets, with approximately 2.29-fold and 2.19-fold enrichment relative to Swiss-Prot in the training and benchmark sets, respectively.

**Alanine (A)** is also strongly enriched, consistent with its presence in both the hydrophobic region and the cleavage-site region of signal peptides.

The enrichment of methionine (M) is partly explained by the presence of the initiating methionine at the N-terminus.

Conversely, charged residues, particularly aspartic acid (D) and glutamic acid (E), are strongly depleted relative to the background.

These observations are consistent with the characteristic **hydrophobic core (h-region)** of signal peptides and support the use of N-terminal amino-acid composition and hydrophobicity as classification features.

The normalized Swiss-Prot background frequencies were also saved for subsequent implementation of the **von Heijne method**.

**Background source:** [Swiss-Prot release statistics](https://web.expasy.org/docs/relnotes/relstat.html)

---

### Protein length distributions

Full protein-length distributions were analyzed separately for positive and negative proteins in both the training and benchmark sets.

Descriptive statistics were calculated for all four subsets.

| Dataset | Mean (aa) | SD (aa) | Median (aa) | Q1–Q3 (aa) | Range (aa) |
|---|---:|---:|---:|---:|---:|
| Training Positive | 396.73 | 413.69 | 282 | 147.75–497 | 46–3,396 |
| Training Negative | 580.51 | 612.91 | 431 | 273–701 | 40–18,562 |
| Benchmark Positive | 465.20 | 580.46 | 321 | 152–503 | 46–5,263 |
| Benchmark Negative | 612.59 | 984.17 | 439 | 281.50–721.50 | 40–34,350 |

![Protein length distributions](results/protein_length_distribution.png)

In both the training and benchmark datasets, positive proteins tend to be shorter than negative proteins.

Negative proteins exhibit higher median lengths and broader distributions extending toward longer sequences.

However, the distributions overlap substantially, suggesting that full protein length alone is unlikely to provide sufficient discrimination between proteins with and without signal peptides.

Both datasets exhibit similar overall distribution patterns, although differences in mean lengths and extreme values are present.

For visualization purposes, the density plots were restricted to the first 3,000 amino acids on the horizontal axis. Longer proteins were retained in the dataset and included in the descriptive statistics.

---

### Signal peptide length distribution

Signal peptide lengths were calculated from the experimentally annotated cleavage positions of positive proteins.

Separate distributions were generated for the training and benchmark datasets using percentage-based histograms.

| Statistic | Training | Benchmark |
|---|---:|---:|
| Number of signal peptides | 848 | 213 |
| Mean (aa) | 23.01 | 23.23 |
| Standard deviation (aa) | 5.94 | 6.59 |
| Median (aa) | 22 | 22 |
| First quartile (Q1) | 19 | 19 |
| Third quartile (Q3) | 25 | 26 |
| Minimum (aa) | 14 | 14 |
| Maximum (aa) | 64 | 83 |

![Signal peptide length distribution](results/signal_peptide_length_distribution.png)

Both datasets have an identical median signal peptide length of **22 amino acids**, with similar mean values and interquartile ranges.

The distributions are right-skewed, with the majority of signal peptides concentrated around relatively short lengths and a small number of considerably longer signal peptides.

The central 50% of signal peptide lengths falls within:

- **Training:** 19–25 amino acids
- **Benchmark:** 19–26 amino acids

These observations suggest that the dataset split preserved the main characteristics of the signal peptide length distribution.

The training median provides a biologically motivated reference for selecting the N-terminal region used in SVM feature extraction.

During cross-validation, this median must be recomputed exclusively from the positive proteins in the corresponding training folds to prevent data leakage.

---

### Cleavage-site sequence logos

Sequence logos were generated using **Logomaker** to investigate positional amino-acid preferences around experimentally annotated signal peptide cleavage sites.

For each positive protein, a 15-residue window surrounding the cleavage site was extracted:

- **−13 to −1:** 13 residues upstream of the cleavage site.
- **+1 to +2:** 2 residues downstream of the cleavage site.

There is no position zero because cleavage occurs between two amino acids.

All extracted cleavage-site contexts were validated.

| Dataset | Total proteins | Complete contexts | Incomplete contexts | Non-standard contexts |
|---|---:|---:|---:|---:|
| Training | 848 | 848 | 0 | 0 |
| Benchmark | 213 | 213 | 0 | 0 |

All contexts contained exactly 15 standard amino-acid residues.

The aligned sequences were converted into position-specific count and probability matrices, which were subsequently transformed into information-content matrices for visualization.

![Cleavage-site sequence logos](results/cleavage_site_logos.png)

Both datasets exhibit similar positional amino-acid preferences.

**Hydrophobic region:**

Leucine (L) is strongly represented in the upstream region, particularly between positions −13 and −9, together with other hydrophobic residues.

This pattern reflects the characteristic hydrophobic core of signal peptides, which facilitates recognition by the signal-recognition machinery and interaction with the ER membrane and translocation system.

**Cleavage-site region:**

Alanine (A) is strongly conserved at positions **−3 and −1**, while other small residues, including Glycine (G) and Serine (S), are also represented near the cleavage site.

This pattern is consistent with the classical **−3, −1 rule**, according to which small, neutral amino acids are preferred at these positions.

The observed residue preferences are also consistent with the characteristic **A-X-A cleavage motif**.

**Downstream region:**

Positions +1 and +2 exhibit relatively low information content, indicating weaker sequence conservation in the analyzed region of the mature protein.

The similarity between the training and benchmark sequence logos suggests that the characteristic cleavage-site motif was preserved after dataset splitting.

These findings provide the biological foundation for constructing the Position-Specific Probability Matrix (PSPM) and Position-Specific Weight Matrix (PSWM) used in the von Heijne method.

---

### Taxonomic distribution

Kingdom-level taxonomic composition was analyzed independently for positive and negative proteins in both the training and benchmark datasets.

Proteins were classified into four taxonomic groups:

- Metazoa
- Fungi
- Plants
- Other Eukaryotes

Percentages were calculated within each subset to account for differences in dataset size.

| Kingdom | Training Positive (%) | Benchmark Positive (%) | Training Negative (%) | Benchmark Negative (%) |
|---|---:|---:|---:|---:|
| Metazoa | 80.31 | 74.65 | 51.97 | 49.29 |
| Fungi | 7.90 | 13.15 | 27.79 | 28.55 |
| Plants | 9.32 | 8.92 | 18.20 | 19.77 |
| Other Eukaryotes | 2.48 | 3.29 | 2.04 | 2.39 |

![Kingdom distribution](results/kingdom_distribution.png)

#### Positive proteins

Metazoa represents the dominant taxonomic group, accounting for 80.31% of training positives and 74.65% of benchmark positives.

Fungi are more represented in the benchmark positive dataset, while Plants and Other Eukaryotes exhibit relatively similar proportions across both sets.

#### Negative proteins

Negative proteins exhibit a more diverse taxonomic distribution.

Although Metazoa remains the largest group, Fungi and Plants account for substantially larger proportions than in the positive datasets.

The negative training and benchmark sets show similar kingdom-level distributions.

Overall, the training and benchmark datasets retain broadly comparable taxonomic profiles. However, the predominance of Metazoa and the different taxonomic compositions of the positive and negative classes indicate a potential taxonomic bias that should be considered during model evaluation and error analysis.

---

### Most represented species

Species-level taxonomic analysis was performed after standardizing organism names.

The ten most represented species were identified independently for each of the four subsets:

- Training positive proteins
- Training negative proteins
- Benchmark positive proteins
- Benchmark negative proteins

Species frequencies were expressed as percentages of the corresponding subset.

![Species distribution](results/species_distribution.png)

#### Positive proteins

The positive datasets are predominantly represented by mammalian species.

| Species | Training (%) | Benchmark (%) |
|---|---:|---:|
| *Homo sapiens* | 32.31 | 26.29 |
| *Rattus norvegicus* | 6.25 | 7.04 |
| *Mus musculus* | 5.42 | 3.29 |
| *Bos taurus* | 4.72 | 3.76 |
| *Sus scrofa* | 2.95 | 3.29 |

#### Negative proteins

The negative datasets contain a broader representation of model organisms, including mammals, fungi and plants.

| Species | Training (%) | Benchmark (%) |
|---|---:|---:|
| *Homo sapiens* | 27.24 | 24.73 |
| *Saccharomyces cerevisiae* | 17.36 | 18.52 |
| *Arabidopsis thaliana* | 14.22 | 16.30 |
| *Mus musculus* | 11.07 | 10.71 |
| *Schizosaccharomyces pombe* | 7.78 | 7.86 |

*Homo sapiens* is the most represented species across all four subsets.

The major species exhibit broadly similar representation between the training and benchmark sets, particularly within the negative class.

Nevertheless, the predominance of humans and other well-studied model organisms indicates a species-level sampling bias. This should be considered when assessing the generalization capabilities of the prediction methods across different eukaryotic organisms.

---

### Summary of exploratory data analysis

The exploratory analysis identified the following main findings:

- The corrected dataset contains 9,832 unique proteins with no accession overlap between subsets.
- Positive proteins generally have shorter full-length sequences than negative proteins.
- Signal peptides have a median length of 22 amino acids in both datasets.
- Signal peptides are enriched in hydrophobic residues, particularly Leucine and Alanine, relative to the overall Swiss-Prot background.
- Cleavage-site logos exhibit the characteristic −3, −1 residue preferences and A-X-A motif.
- Training and benchmark datasets show broadly comparable sequence and taxonomic characteristics.
- Taxonomic and class imbalances remain relevant considerations for model evaluation.

These findings support the subsequent implementation of two complementary prediction approaches:

| Biological characteristic | Predictive application |
|---|---|
| Cleavage-site conservation | von Heijne PSWM |
| Swiss-Prot amino-acid background | von Heijne log-odds calculation |
| Signal peptide length | N-terminal region selection for SVM |
| Amino-acid composition | SVM feature extraction |
| Hydrophobicity | SVM physicochemical features |
| Taxonomic distribution | Benchmark error analysis |

The benchmark dataset was used only for descriptive analysis at this stage and remains reserved for independent model evaluation. Model parameters, feature selection and classification thresholds must be determined exclusively using training data.

---

---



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
