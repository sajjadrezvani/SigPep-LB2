# Signal Peptide Prediction in Eukaryotic Proteins

## Laboratory of Bioinformatics II | Module 2
**Academic year: 2026–2027**  
**Group 12: Sajjad, Sara, Roksana and Silvia**  
**University of Bologna**

## Abstract

This project investigates the prediction of secretory signal peptides (SPs) in eukaryotic proteins using two computational approaches: the classical von Heijne position-specific weight matrix (PSWM) method and a support vector machine with Random Forest-based feature selection (RF-SVM).

A curated, non-redundant dataset of 9,832 proteins was constructed from UniProtKB/Swiss-Prot and divided into training and independent benchmarking sets. Both methods were optimized using training data only and evaluated on the same 1,968 held-out proteins. The final RF-SVM achieved an MCC of 0.8513 and an accuracy of 97.21%, compared with 0.6771 and 92.99% for von Heijne. Random Forest feature selection reduced the candidate feature space from 136 to 68 while maintaining comparable predictive performance to the all-feature SVM.

Biological error analysis investigated transmembrane helices, cleavage-site motifs, N-terminal amino acid composition, signal peptide length, selected numerical features and taxonomic differences. RF-SVM substantially reduced false positives, although atypical signal peptides and hydrophobic transmembrane regions remained challenging.

## Biological background and objective

Secretory signal peptides are short N-terminal sequences that direct proteins into the secretory pathway and are typically cleaved during or after translocation. A typical SP contains a positively charged N-region, a hydrophobic H-region and a C-region with cleavage-site residue preferences, often involving small neutral residues at positions -3 and -1 [1,2]. These properties vary among proteins, and N-terminal transmembrane (TM) helices can resemble the hydrophobic core of a signal peptide.

Our objective is binary classification of cleavable secretory SP presence or absence, not prediction of the exact cleavage position. We compare a classical position-specific scoring method with a nonlinear classifier based on complementary sequence-derived features.

## Repository guide

This root README provides a concise overview of the project and its principal findings. For detailed methodology, code, numerical results, figures, biological interpretations and reproducibility instructions, consult the README files and notebooks in the corresponding project folders.

| Project section | Contents |
|---|---|
| [Data collection, preparation and analysis](Data%20collection%2C%20preparation%20and%20analysis/) | UniProt filtering, redundancy reduction, data splitting and exploratory biological analysis |
| [von Heijne method](von%20Heijne%20method/) | PSWM construction, threshold optimization, cross-validation and final predictor |
| [SVM method](SVM%20method/) | Feature extraction, RF ranking, nested cross-validation, joint optimization and final RF-SVM |
| [Comparative Error Analysis](Comparative%20Error%20Analysis/) | Independent benchmarking, biological error analysis and direct model comparison |


Supporting resources are available in [`data/`](data/), [`mmseqs/`](mmseqs/), [`notebooks/`](notebooks/), [`results/`](results/).

## Project workflow

The main workflow follows the laboratory guidelines:

1. Collect and filter reviewed eukaryotic protein sequences with and without annotated signal peptides.
2. Reduce sequence redundancy using MMseqs2 (30% sequence identity, 40% bidirectional coverage).
3. Create an approximately 80/20 training/benchmark split and five stratified training folds; characterize the datasets.
4. Construct the von Heijne PSWM and optimize its decision threshold using validation F1.
5. Extract SVM features, rank them with Random Forest and jointly optimize the number of features (k), C and gamma using validation MCC in nested cross-validation.
6. Select and train the final models using training data only, then evaluate them on the same independent benchmark.
7. Investigate false positives, false negatives and taxonomic error patterns, and compare the biological limitations of both models.

## 1. Data collection and preparation

### Selection criteria

Protein sequences were retrieved from reviewed UniProtKB/Swiss-Prot entries [3]. Both classes were restricted to eukaryotes (taxonomy ID 2759), non-fragment sequences of at least 40 residues and protein existence supported at the protein level.

- **Positive class:** experimentally supported Signal feature, exact start and end coordinates, start at residue 1, SP length of at least 14 residues, a known cleavage boundary, no `Not cleaved` description and at least two residues after the cleavage site.
- **Negative class:** no Signal annotation at any evidence level, experimental subcellular localization in at least one of the six specified compartments, and conservative exclusion of four additional localization terms. An N-terminal TM annotation is retained as metadata for error analysis, not a classifier input.

<details>
<summary>UniProt query details</summary>

**Positive retrieval query**

```text
(reviewed:true) AND (taxonomy_id:2759) AND (length:[40 TO *])
AND (existence:1) AND (fragment:false) AND (ft_signal_exp:*)
```

**Conservative negative retrieval query**

```text
(existence:1) AND (taxonomy_id:2759) AND (fragment:false)
AND (reviewed:true) AND (length:[40 TO *])
AND ((cc_scl_term_exp:SL-0091) OR (cc_scl_term_exp:SL-0191)
OR (cc_scl_term_exp:SL-0173) OR (cc_scl_term_exp:SL-0209)
OR (cc_scl_term_exp:SL-0204) OR (cc_scl_term_exp:SL-0039))
NOT (ft_signal:*)
NOT ((cc_scl_term:SL-0095) OR (cc_scl_term:SL-0132)
OR (cc_scl_term:SL-0112) OR (cc_scl_term:SL-0243))
```

Positive Signal features meet the experimental evidence and cleavage-context criteria listed above. Negative entries have no Signal feature.

</details>

### Collection and redundancy reduction results

| Dataset | Filtered sequences | Non-redundant representatives |
|---|---:|---:|
| SP-positive | 2,956 | 1,061 |
| SP-negative | 19,595 | 8,771 |

Sequence redundancy was reduced using MMseqs2 [4], with a minimum sequence identity of 30%, minimum bidirectional alignment coverage of 40% (`--cov-mode 0`) and connected-component clustering (`--cluster-mode 1`). The final non-redundant dataset contains 9,832 proteins.

### Final dataset

| Dataset | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Independent benchmark | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

### Five stratified training folds

| Fold | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| S0 | 170 | 1,404 | 1,574 |
| S1 | 170 | 1,403 | 1,573 |
| S2 | 170 | 1,403 | 1,573 |
| S3 | 169 | 1,403 | 1,572 |
| S4 | 169 | 1,403 | 1,572 |
| **Total** | **848** | **7,016** | **7,864** |

The negative-to-positive ratio is approximately 8.27:1 in the training set. All four corrected dataset partitions passed accession and FASTA/TSV consistency checks; no duplicate accessions or training/benchmark accession overlap were found. Both methods use the same predefined folds and independent benchmark.

See the [data collection, preparation and analysis folder](Data%20collection%2C%20preparation%20and%20analysis/) for implementation and detailed outputs.

## 2. Exploratory data analysis

The corrected training and benchmark datasets were characterized before the final model comparison.

| Analysis | Main observation | Figure |
|---|---|---|
| Full protein length | Median negative proteins are longer than positives in both partitions | [Protein lengths](Data%20collection%2C%20preparation%20and%20analysis/protein_length_distribution.png) |
| SP length | Median annotated SP length is 22 residues in both partitions | [SP lengths](Data%20collection%2C%20preparation%20and%20analysis/signal_peptide_length_distribution.png) |
| SP amino acid composition | Leucine and alanine are enriched relative to overall Swiss-Prot composition | [AA composition](Data%20collection%2C%20preparation%20and%20analysis/amino_acid_composition.png) |
| Kingdom representation | Metazoa dominates the positive class | [Kingdom distribution](Data%20collection%2C%20preparation%20and%20analysis/kingdom_distribution.png) |
| Species representation | Human proteins are the most represented species in all four partitions | [Species distribution](Data%20collection%2C%20preparation%20and%20analysis/species_distribution.png) |
| Cleavage-site conservation | Complete 15-residue contexts were obtained for all positive proteins | [Sequence logos](Data%20collection%2C%20preparation%20and%20analysis/cleavage_site_logos.png) |
| N-terminal TM annotation | 156 of 1,755 benchmark negatives (8.89%) have an annotated TM start within residues 1-90 | [Comparative TM analysis](Comparative%20Error%20Analysis/figures/tm_fpr_comparison.png) |

### Protein and signal peptide lengths

| Statistic (residues) | Training positive | Training negative | Benchmark positive | Benchmark negative |
|---|---:|---:|---:|---:|
| Mean protein length | 396.73 | 580.51 | 465.20 | 612.59 |
| Median protein length | 282 | 431 | 321 | 439 |

| SP length statistic | Training positives | Benchmark positives |
|---|---:|---:|
| Count | 848 | 213 |
| Mean | 23.01 | 23.23 |
| Standard deviation | 5.94 | 6.59 |
| Median | 22 | 22 |
| Minimum | 14 | 14 |
| Maximum | 64 | 83 |

![Annotated signal peptide length distributions](Data%20collection%2C%20preparation%20and%20analysis/signal_peptide_length_distribution.png)

*Figure 1. Annotated signal peptide lengths in the corrected training and benchmark positive sets. Both medians are 22 residues; the maximum observed benchmark SP length is 83 residues.*

### Composition and taxonomic representation

The annotated SP sequences contain 22.10% leucine and 14.25% alanine in training, compared with 21.16% and 14.71% in benchmarking, respectively. Relative to the normalized overall Swiss-Prot amino acid background used in the notebook (9.65% L and 8.26% A), training SPs are enriched approximately 2.29-fold in leucine and 1.73-fold in alanine. These patterns are consistent with the typical hydrophobic SP core. The background used for this analysis is the composition of the complete database, not the composition of Swiss-Prot signal peptides alone. One non-standard residue was excluded from the training SP composition calculation.

| Kingdom | Training positive | Training negative | Benchmark positive | Benchmark negative |
|---|---:|---:|---:|---:|
| Metazoa | 681 | 3,646 | 159 | 865 |
| Fungi | 67 | 1,950 | 28 | 501 |
| Plants | 79 | 1,277 | 19 | 347 |
| Other | 21 | 143 | 7 | 42 |

The unequal representation of taxa and classes motivates reporting class-specific error rates, rather than relying on raw error counts alone.

![Training and benchmark cleavage-site logos](Data%20collection%2C%20preparation%20and%20analysis/cleavage_site_logos.png)

*Figure 2. Sequence logos of the annotated cleavage contexts (-13 to +2) for the 848 training and 213 benchmark positives. The cleavage boundary is marked between positions -1 and +1. Benchmark annotations are used for descriptive evaluation only, not for fitting or model selection.*

## 3. Final models

| Configuration | von Heijne | RF-SVM |
|---|---|---|
| Classifier | 20 × 15 PSWM | RBF-kernel SVM |
| Feature representation | 15-residue window, first 90 residues | 68 of 136 candidate features |
| Final parameters | Threshold = 8.468930 | n = 22, k = 68, C = 4, gamma = 0.014706 |
| Cross-validation MCC (mean ± SE) | 0.6914 ± 0.0137 | 0.8788 ± 0.0080 |

### von Heijne

The model [2] uses a 20 × 15 log2-odds matrix with a pseudocount of 1 and the overall Swiss-Prot amino acid background. In each of five cross-validation runs, three folds train the matrix, one fold selects the F1-optimal threshold and one fold is reserved for testing. The production threshold was selected on one validation fold after fitting a temporary matrix on the other four; the final matrix was then rebuilt using all five folds with the threshold frozen.

The final von Heijne PSWM was constructed from all 848 positive training proteins. The heatmap shows the log2-odds weights for each amino acid at positions -13 to +2 relative to the cleavage site. Positive weights favor a candidate cleavage context, while negative weights penalize it. The model uses the final training-derived decision threshold of 8.468930.

![Final von Heijne production weight matrix](von%20Heijne%20method/von_heijne_results/production_pswm_heatmap.png)

*Figure 3. Final von Heijne position-specific weight matrix (20 × 15). The dashed line marks the cleavage boundary between positions -1 and +1.*

### RF-SVM

The feature representation includes baseline and regional amino acid composition, charge, Kyte-Doolittle hydropathy [5], Chou-Fasman secondary-structure propensities [6], small-residue fractions and proline fractions. The baseline composition window is derived from the median SP length of the current fitting partition; additional descriptors use fixed N-terminal regions, including the first 40 residues.

Random Forest (500 trees, random state 0) ranks features [7]. The top k are standardized using the fitting partition only, then passed to an RBF-SVM [8,9]. Joint model selection tests initial values k = 34, 68, 136; C = 1, 4, 16; and gamma = 0.5/k, 1/k, 2/k. In nested cross-validation, four inner folds optimize mean validation MCC for each of five outer test folds. The final model uses a separate five-fold training-only grid search and is refitted on all 7,864 training proteins.

Random Forest is used only for feature selection; the final classification is performed by SVM. The 68-feature model was selected using training-only validation MCC (0.88770). Its benchmark MCC was 0.8513, compared with 0.8505 for the separately optimized 136-feature baseline. Both achieved 97.21% accuracy, supporting a 50% reduction in dimensionality without an appreciable performance loss.

![Final SVM feature selection](SVM%20method/svm_results/plots/final_svm/final_feature_selection.png)

*Figure 4. Best mean validation MCC for each candidate feature subset size.*

## 4. Cross-validation performance

The values below are means ± standard errors (SE) over the five held-out test folds of each method. The RF-SVM results evaluate the complete model-selection procedure, not a single fixed 68-feature model. The two CV protocols use different fitting partition sizes; the independent benchmark provides the direct final-model comparison.

| Metric | von Heijne (mean ± SE) | RF-SVM (mean ± SE) |
|---|---:|---:|
| MCC | 0.6914 ± 0.0137 | **0.8788 ± 0.0080** |
| Accuracy | 0.9420 ± 0.0018 | **0.9770 ± 0.0014** |
| Precision | 0.7533 ± 0.0213 | **0.9088 ± 0.0090** |
| Recall | 0.6981 ± 0.0379 | **0.8750 ± 0.0145** |
| F1-score | 0.7203 ± 0.0136 | **0.8912 ± 0.0072** |
| Specificity | 0.9715 ± 0.0044 | **0.9893 ± 0.0012** |
| Balanced accuracy | 0.8348 ± 0.0170 | **0.9322 ± 0.0070** |

Detailed per-fold thresholds, SVM hyperparameters, validation scores and test metrics are documented in the [von Heijne](von%20Heijne%20method/) and [SVM](SVM%20method/) sections. The final training-only validation MCC of 0.88770 is a model-selection score, not an independent performance estimate.

## 5. Independent benchmarking results

| Metric | von Heijne | RF-SVM |
|---|---:|---:|
| MCC | 0.6771 | **0.8513** |
| Accuracy | 92.99% | **97.21%** |
| Precision | 64.15% | **89.90%** |
| Recall | 79.81% | **83.57%** |
| F1-score | 0.7113 | **0.8662** |
| Specificity | 94.59% | **98.86%** |
| Balanced accuracy | 87.20% | **91.21%** |
| True positives | 170 | 178 |
| True negatives | 1,660 | 1,735 |
| False positives | 95 | **20** |
| False negatives | 43 | **35** |

![Independent benchmark confusion matrices](Comparative%20Error%20Analysis/figures/benchmark_confusion_matrices.png)

*Figure 5. Absolute and normalized confusion matrices on the common independent benchmark.*

## 6. Biological error analysis

| Key error measure | von Heijne | RF-SVM |
|---|---:|---:|
| Overall false-positive rate | 5.41% | 1.14% |
| TM-specific false-positive rate | 22.44% | 5.77% |
| FPR without qualifying TM annotation | 3.75% | 0.69% |
| Fraction of false positives with N-terminal TM annotation | 36.84% | 45.00% |
| Total classification errors | 138 | 55 |

![Transmembrane-related false-positive rates](Comparative%20Error%20Analysis/figures/tm_fpr_comparison.png)

*Figure 6. Overall and TM-stratified false-positive rates for both final models.*

- **von Heijne:** missed signal peptides show less typical cleavage-site motifs, including reduced alanine frequency at positions -3 and -1.
- **RF-SVM:** false negatives tend to exhibit weaker, shorter or later hydrophobic patterns, reduced leucine and alanine composition, higher charged-residue content and longer signal peptides.
- **Both models:** N-terminal transmembrane helices remain challenging negative examples. Kingdom- and species-level analyses also reveal differences in error rates.

For von Heijne, alanine at position -1 decreases from 55.88% in true positives to 32.56% in false negatives. For RF-SVM, the mean longest hydrophobic run decreases from 7.10 to 5.23 residues and its mean start shifts from 8.74 to 13.89. The median SP length increases from 22 to 26 residues. Charged-residue composition in the first 22 residues increases from 7.64% to 12.34%. These results support the hypothesis that atypical sequence patterns contribute to missed SPs. RF-SVM lowers FPR in all four represented kingdom categories, but FNR does not improve in every category. Small taxonomic groups require cautious interpretation.

These are descriptive biological associations, not proven causes of individual prediction errors. The full analysis, including [cleavage-site logos](Comparative%20Error%20Analysis/figures/von_heijne_three_cleavage_logos.png), [amino acid composition](Comparative%20Error%20Analysis/figures/svm_nterminal_aa_composition.png), SP length and retained-feature distributions, is available in the [comparative analysis README](Comparative%20Error%20Analysis/README.md).

![Shared and model-specific errors](Comparative%20Error%20Analysis/figures/paired_error_overlap.png)

*Figure 7. Overlap of classification errors: 117 unique to von Heijne, 34 unique to RF-SVM and 21 shared. Both models correctly classify 1,796 proteins.*

The paired comparison identifies 117 proteins correctly classified by RF-SVM but missed by von Heijne, and 34 with the opposite outcome. The exact McNemar test gives p = 7.20 × 10^-12, supporting a difference in paired classification error rates, subject to the test assumptions. It is not a test of MCC or of the significance of biological feature differences.

## 7. Conclusion

RF-SVM is the selected final machine-learning model. Compared with von Heijne, it improves benchmark MCC by 0.1742, reduces false positives by 78.95% and reduces total classification errors by 60.14%. The results support the value of combining complementary sequence-derived features for signal peptide recognition, while preserving the interpretability of the classical von Heijne baseline for comparison.

Detailed limitations, supplementary analyses and instructions for reproducing the experiments are provided in the individual project READMEs.

## 8. Reproducibility and execution order

Use the final dataset and frozen fold assignments. The following order describes the notebooks and saved results used in this project; refer to the corresponding subfolder for their current repository locations and execution details.

| Step | Notebook / script | Inputs and outputs |
|---|---|---|
| 1. Collection | `collect_uniprot_data.py` | UniProt queries, FASTA sequences and TSV metadata |
| 2. Data preparation | `corrected (1).ipynb` | Dataset validation, redundancy reduction and partitioning; `corrected_dataset.zip` |
| 3. Exploratory analysis | `02_Exploratory_Data_Analysis_Corrected (1).ipynb` | Corrected data to descriptive tables, composition background, cleavage contexts and figures |
| 4. von Heijne | `03_Von_Heijne_Corrected.ipynb` | Corrected dataset, background composition and training cleavage contexts to `von_heijne_results_corrected.zip` |
| 5. RF-SVM | `04_SVM_Feature_Engineering_Corrected(1).ipynb` | Corrected dataset to final serialized pipeline, CV results, predictions and feature matrices in `svm_results.zip` |
| 6. Comparative analysis | `05_Comparative_Error_Analysis_Von_Heijne_RF_SVM (1).ipynb` | Corrected dataset and both model result archives to `comparative_error_analysis.zip` |

The local notebook filenames above identify the executed versions inspected for this overview; repository filenames may differ. The comparative notebook reads the saved predictions and feature matrices; no classifier retraining is required for biological error analysis.

Main dependencies: Python, Requests, NumPy, pandas, Biopython, scikit-learn, Joblib, SciPy, Matplotlib, Seaborn, Logomaker and MMseqs2. Colab/Jupyter was used for notebook execution. The corrected clustering notebook records MMseqs2 build `9cb844daadc42d3d260e4dbdc38bd83fb671af4a`. Package versions are not comprehensively pinned in the executed notebooks; record the original environment when available rather than inventing version constraints.

### Limitations and verification notes

- Negative-set collection and clustering provenance should be retained for reproducibility; the original negative clustering log is unavailable for independent verification.
- The SVM outer fold S1 retained an optimum on an expandable grid boundary after one extension. This limitation is documented; resolving it would require additional training-only optimization and clearly versioned evaluation results.
- The 136-feature benchmark comparison is supplementary; no separate fully nested fixed-k ablation has been reported.
- Unequal class and taxonomic representation, fixed feature windows and annotation limitations can affect generalization. Biological error associations are descriptive, not causal proof. All 68 retained-feature distributions should remain available in the detailed or supplementary results.

## 9. References

## 9. References

1. Owji H, Nezafat N, Negahdaripour M, Hajiebrahimi A, Ghasemi Y. (2018). A comprehensive review of signal peptides: Structure, roles, and applications. *European Journal of Cell Biology*, 97, 422–441. [DOI](https://doi.org/10.1016/j.ejcb.2018.06.003).

2. von Heijne G. (1986). A new method for predicting signal sequence cleavage sites. *Nucleic Acids Research*, 14, 4683–4690. [DOI](https://doi.org/10.1093/nar/14.11.4683).

3. UniProt Consortium. (2025). UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research*, 53, D609–D617. [DOI](https://doi.org/10.1093/nar/gkae1010).
   - [UniProtKB](https://www.uniprot.org/)
   - [Swiss-Prot release statistics](https://web.expasy.org/docs/relnotes/relstat.html)

4. Steinegger M, Söding J. (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35, 1026–1028. [DOI](https://doi.org/10.1038/nbt.3988).
   - [MMseqs2](https://github.com/soedinglab/MMseqs2)

5. Kyte J, Doolittle RF. (1982). A simple method for displaying the hydropathic character of a protein. *Journal of Molecular Biology*, 157, 105–132. [DOI](https://doi.org/10.1016/0022-2836(82)90515-0).
   - [ExPASy ProtScale: Kyte-Doolittle hydrophobicity scale](https://web.expasy.org/protscale/pscale/Hphob.Doolittle.html)

6. Chou PY, Fasman GD. (1978). Prediction of the secondary structure of proteins from their amino acid sequence. *Advances in Enzymology and Related Areas of Molecular Biology*, 47, 45–148. [DOI](https://doi.org/10.1002/9780470122921.ch2).
   - [ExPASy ProtScale: Alpha-helix propensity](https://web.expasy.org/protscale/pscale/alpha-helixFasman.html)
   - [ExPASy ProtScale: Beta-sheet propensity](https://web.expasy.org/protscale/pscale/beta-sheetFasman.html)
   - [ExPASy ProtScale: Beta-turn propensity](https://web.expasy.org/protscale/pscale/beta-turnFasman.html)

7. Breiman L. (2001). Random forests. *Machine Learning*, 45, 5–32. [DOI](https://doi.org/10.1023/A:1010933404324).

8. Cortes C, Vapnik V. (1995). Support-vector networks. *Machine Learning*, 20, 273–297. [DOI](https://doi.org/10.1007/BF00994018).

9. Pedregosa F et al. (2011). Scikit-learn: Machine Learning in Python. *Journal of Machine Learning Research*, 12, 2825–2830. [Article](https://www.jmlr.org/papers/v12/pedregosa11a.html).
   - [RandomForestClassifier documentation](https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.RandomForestClassifier.html)

10. Cock PJA et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25, 1422–1423. [DOI](https://doi.org/10.1093/bioinformatics/btp163).

11. OpenStax. *Organic Chemistry*, Section 26.2. Amino Acids and the Henderson-Hasselbalch Equation: Isoelectric Points. [Reference](https://openstax.org/books/organic-chemistry/pages/26-2-amino-acids-and-the-henderson-hasselbalch-equation-isoelectric-points).

12. Tareen A, Kinney JB. (2020). Logomaker: beautiful sequence logos in Python. *Bioinformatics*, 36, 2272–2274. [DOI](https://doi.org/10.1093/bioinformatics/btz921).

13. Savojardo C, Martelli PL, Fariselli P, Casadio R. (2018). DeepSig: deep learning improves signal peptide detection in proteins. *Bioinformatics*, 34, 1690–1696. [DOI](https://doi.org/10.1093/bioinformatics/btx818).
## License

See [LICENSE](LICENSE) for the repository's GPL-3.0 license.
