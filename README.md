# Signal Peptide Prediction in Eukaryotic Proteins

## Laboratory of Bioinformatics II | Module 2
**Academic year: 2026–2027**  
**Group 12: Sajjad, Sara, Roksana and Silvia**  
**University of Bologna**

## Abstract

This project investigates the prediction of secretory signal peptides (SPs) in eukaryotic proteins using two computational approaches: the classical von Heijne position-specific weight matrix (PSWM) method and a support vector machine with Random Forest-based feature selection (RF-SVM).

A curated, non-redundant dataset of 9,832 proteins was constructed from UniProtKB/Swiss-Prot and divided into training and independent benchmarking sets. Both methods were optimized using training data only and evaluated on the same 1,968 held-out proteins. The final RF-SVM achieved an MCC of 0.8513 and an accuracy of 97.21%, compared with 0.6771 and 92.99% for von Heijne. Random Forest feature selection reduced the candidate feature space from 136 to 68 while maintaining comparable predictive performance to the all-feature SVM.

Biological error analysis investigated transmembrane helices, cleavage-site motifs, N-terminal amino acid composition, signal peptide length, selected numerical features and taxonomic differences. RF-SVM substantially reduced false positives, although atypical signal peptides and hydrophobic transmembrane regions remained challenging.

## Repository guide

This root README provides a concise overview of the project and its principal findings. For detailed methodology, code, numerical results, figures, biological interpretations and reproducibility instructions, consult the README files and notebooks in the corresponding project folders.

| Project section | Contents |
|---|---|
| [Data collection, preparation and analysis](Data%20collection%2C%20preparation%20and%20analysis/) | UniProt filtering, redundancy reduction, data splitting and exploratory biological analysis |
| [von Heijne method](von%20Heijne%20method/) | PSWM construction, threshold optimization, cross-validation and final predictor |
| [SVM method](SVM%20method/) | Feature extraction, RF ranking, nested cross-validation, joint optimization and final RF-SVM |
| [Comparative Error Analysis](Comparative%20Error%20Analysis/) | Independent benchmarking, biological error analysis and direct model comparison |

Supporting resources are available in [`data/`](data/), [`notebooks/`](notebooks/), [`results/`](results/).

## Project workflow

The main workflow follows the laboratory guidelines:

1. Collect and filter reviewed eukaryotic protein sequences with and without annotated signal peptides.
2. Reduce sequence redundancy using MMseqs2 (30% sequence identity, 40% bidirectional coverage).
3. Create an approximately 80/20 training/benchmark split and five stratified training folds; characterize the datasets.
4. Construct the von Heijne PSWM and optimize its decision threshold using validation F1.
5. Extract SVM features, rank them with Random Forest and jointly optimize the number of features (k), C and gamma using validation MCC in nested cross-validation.
6. Select and train the final models using training data only, then evaluate them on the same independent benchmark.
7. Investigate false positives, false negatives and taxonomic error patterns, and compare the biological limitations of both models.

## Final dataset

| Dataset | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Independent benchmark | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

## Final models

| Configuration | von Heijne | RF-SVM |
|---|---|---|
| Classifier | 20 × 15 PSWM | RBF-kernel SVM |
| Feature representation | 15-residue window, first 90 residues | 68 of 136 candidate features |
| Final parameters | Threshold = 8.468930 | n = 22, k = 68, C = 4, gamma = 0.014706 |
| Cross-validation MCC (mean ± SE) | 0.6914 ± 0.0137 | 0.8788 ± 0.0080 |

The final von Heijne PSWM was constructed from all 848 positive training proteins. The heatmap shows the log2-odds weights for each amino acid at positions -13 to +2 relative to the cleavage site. Positive weights favor a candidate cleavage context, while negative weights penalize it. The model uses the final training-derived decision threshold of 8.468930.

![Final von Heijne production weight matrix](von%20Heijne%20method/von_heijne_results/production_pswm_heatmap.png)

*Figure 1. Final von Heijne position-specific weight matrix (20 × 15). The dashed line marks the cleavage boundary between positions -1 and +1.*

Random Forest is used only for feature selection; the final classification is performed by SVM. The 68-feature model was selected using training-only validation MCC (0.88770). Its benchmark MCC was 0.8513, compared with 0.8505 for the separately optimized 136-feature baseline. Both achieved 97.21% accuracy, supporting a 50% reduction in dimensionality without an appreciable performance loss.

![Final SVM feature selection](SVM%20method/svm_results/plots/final_svm/final_feature_selection.png)

*Figure 2. Best mean validation MCC for each candidate feature subset size.*

## Independent benchmarking results

| Metric | von Heijne | RF-SVM |
|---|---:|---:|
| MCC | 0.6771 | **0.8513** |
| Accuracy | 92.99% | **97.21%** |
| Precision | 64.15% | **89.90%** |
| Recall | 79.81% | **83.57%** |
| F1-score | 0.7113 | **0.8662** |
| Specificity | 94.59% | **98.86%** |
| True positives | 170 | 178 |
| True negatives | 1,660 | 1,735 |
| False positives | 95 | **20** |
| False negatives | 43 | **35** |

![Independent benchmark confusion matrices](Comparative%20Error%20Analysis/figures/benchmark_confusion_matrices.png)

*Figure 3. Absolute and normalized confusion matrices on the common independent benchmark.*

## Biological error analysis

| Key error measure | von Heijne | RF-SVM |
|---|---:|---:|
| Overall false-positive rate | 5.41% | 1.14% |
| TM-specific false-positive rate | 22.44% | 5.77% |
| Fraction of false positives with N-terminal TM annotation | 36.84% | 45.00% |
| Total classification errors | 138 | 55 |

![Transmembrane-related false-positive rates](Comparative%20Error%20Analysis/figures/tm_fpr_comparison.png)

*Figure 4. Overall and TM-stratified false-positive rates for both final models.*

- **von Heijne:** missed signal peptides show less typical cleavage-site motifs, including reduced alanine frequency at positions -3 and -1.
- **RF-SVM:** false negatives tend to exhibit weaker, shorter or later hydrophobic patterns, reduced leucine and alanine composition, higher charged-residue content and longer signal peptides.
- **Both models:** N-terminal transmembrane helices remain challenging negative examples. Kingdom- and species-level analyses also reveal differences in error rates.

These are descriptive biological associations, not proven causes of individual prediction errors. The full analysis, including [cleavage-site logos](Comparative%20Error%20Analysis/figures/von_heijne_three_cleavage_logos.png), [amino acid composition](Comparative%20Error%20Analysis/figures/svm_nterminal_aa_composition.png), SP length and retained-feature distributions, is available in the [comparative analysis README](Comparative%20Error%20Analysis/README.md).

![Shared and model-specific errors](Comparative%20Error%20Analysis/figures/paired_error_overlap.png)

*Figure 5. Overlap of classification errors: 117 unique to von Heijne, 34 unique to RF-SVM and 21 shared. Both models correctly classify 1,796 proteins.*

## Conclusion

RF-SVM is the selected final machine-learning model. Compared with von Heijne, it improves benchmark MCC by 0.1742, reduces false positives by 78.95% and reduces total classification errors by 60.14%. The results support the value of combining complementary sequence-derived features for signal peptide recognition, while preserving the interpretability of the classical von Heijne baseline for comparison.

Detailed limitations, supplementary analyses and instructions for reproducing the experiments are provided in the individual project READMEs.

## License

See [LICENSE](LICENSE) for the repository's GPL-3.0 license.
