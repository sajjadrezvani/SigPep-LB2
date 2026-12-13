# von Heijne Method

**Laboratory of Bioinformatics II | Module 2 | Group 12**  
**Sajjad, Sara, Roksana and Silvia**

This section implements the von Heijne position-specific weight matrix (PSWM) method to predict the presence or absence of secretory signal peptides (SPs) in eukaryotic proteins.

- [Notebook: 03_Von_Heijne_Corrected.ipynb](03_Von_Heijne_Corrected.ipynb)
- [Results folder](von_heijne_results/)
- [Download all results](von_heijne_results_corrected.zip)
- [Main project README](../README.md)

## Dataset

The same non-redundant dataset is used for both prediction methods.

| Dataset | Positive | Negative | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Benchmark | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

See [Data collection, preparation and analysis](../Data%20collection%2C%20preparation%20and%20analysis/) for dataset preparation and the five predefined training folds.

## Method and workflow

1. Extract the 15-residue context around each annotated cleavage site (positions -13 to +2, without position zero).
2. Count the occurrences of each amino acid at each position, adding a pseudocount of 1.
3. Convert the counts into a position-specific probability matrix (PSPM), then into a log2-odds weight matrix (PSWM) using Swiss-Prot background frequencies.
4. Scan the first 90 residues of each protein with a sliding window of 15 residues. Retain the maximum window score.
5. Select the classification threshold that maximizes F1 on the validation fold. Classify a protein as SP-positive if its score is greater than or equal to this threshold.

| Setting | Value |
|---|---|
| PSWM dimensions | 20 × 15 |
| Window size | 15 residues |
| Scan length | First 90 residues |
| Pseudocount | 1 |
| Background | Swiss-Prot amino acid frequencies |
| Threshold selection | Maximum validation F1 |

The method also saves a candidate cleavage position. The performance metrics below evaluate SP detection, not cleavage-site localization accuracy.

## Cross-validation

Five runs use three folds for matrix construction, one for threshold selection and one for testing. Each training protein appears in a test fold exactly once.

| Run | Fitting folds | Validation fold | Test fold | Threshold | Validation F1 | Test MCC |
|---|---|---|---|---:|---:|---:|
| 1 | S2, S3, S4 | S1 | S0 | 9.193060 | 0.7000 | 0.7259 |
| 2 | S0, S3, S4 | S2 | S1 | 9.807914 | 0.7290 | 0.6570 |
| 3 | S0, S1, S4 | S3 | S2 | 9.889540 | 0.7524 | 0.6692 |
| 4 | S0, S1, S2 | S4 | S3 | 8.450853 | 0.7592 | 0.7207 |
| 5 | S1, S2, S3 | S0 | S4 | 10.430611 | 0.7622 | 0.6841 |

Mean CV threshold ± SE: **9.5544 ± 0.3386**. This is a descriptive summary, not the threshold used for the final model.

![Precision-recall and threshold optimization for run 1](von_heijne_results/cv_run1_threshold_optimization.png)

*Run 1: the threshold of 9.193060 maximizes validation F1 (0.7000).*

**Cross-validation results (mean ± SE):**

| Metric | Value |
|---|---:|
| Accuracy | 0.9420 ± 0.0018 |
| Precision | 0.7533 ± 0.0213 |
| Recall | 0.6981 ± 0.0379 |
| Specificity | 0.9715 ± 0.0044 |
| F1-score | 0.7203 ± 0.0136 |
| MCC | 0.6914 ± 0.0137 |
| FPR | 0.0285 ± 0.0044 |

Pooled out-of-fold predictions: **TN = 6,816, FP = 200, FN = 256, TP = 592**.

Files: [Per-run results](von_heijne_results/von_heijne_cv_results.tsv) · [CV summary](von_heijne_results/von_heijne_cv_summary.tsv) · [CV predictions](von_heijne_results/von_heijne_cv_predictions.tsv) · [Confusion matrix](von_heijne_results/von_heijne_cv_confusion_matrix.tsv) · [CV performance plot](von_heijne_results/von_heijne_cv_performance.png)

## Final model

The final threshold is selected separately from cross-validation. A temporary matrix is fitted on positive proteins from S0–S3, and S4 is used for threshold selection. The threshold is then frozen and the matrix rebuilt using all 848 positive training proteins.

| Parameter | Value |
|---|---:|
| Temporary matrix: positive contexts | 679 |
| Final matrix: positive contexts | 848 |
| Final threshold | **8.468930** |
| Threshold-selection validation F1 | 0.7559 |

![Final von Heijne production weight matrix](von_heijne_results/production_pswm_heatmap.png)

*Final PSWM. Positive weights indicate enrichment relative to Swiss-Prot background frequencies, while negative weights indicate depletion. Hydrophobic residues upstream and small residues close to cleavage reflect typical SP characteristics.*

Files: [Final PSWM](von_heijne_results/production_pswm.tsv) · [Final PSPM](von_heijne_results/production_pspm.tsv) · [Final threshold](von_heijne_results/production_threshold.tsv) · [Model configuration](von_heijne_results/production_model_config.json)

## Independent benchmark

The frozen model is evaluated on 1,968 held-out proteins.

| Metric | Benchmark result |
|---|---:|
| Accuracy | 0.9299 |
| Precision | 0.6415 |
| Recall | 0.7981 |
| Specificity | 0.9459 |
| F1-score | 0.7113 |
| MCC | **0.6771** |
| FPR | 0.0541 |

| Actual class | Predicted negative | Predicted positive |
|---|---:|---:|
| Negative | 1,660 (TN) | 95 (FP) |
| Positive | 43 (FN) | 170 (TP) |

![Final von Heijne benchmark performance](von_heijne_results/von_heijne_benchmark_performance.png)

*Benchmark score distributions, classification results and performance metrics.*

The final model correctly classifies 1,830 proteins. Compared with cross-validation, the benchmark has higher recall but lower precision. The lower production threshold may contribute to this trade-off, although the matrix and evaluation sequences also differ.

Files: [Benchmark metrics](von_heijne_results/von_heijne_benchmark_metrics.tsv) · [Predictions](von_heijne_results/von_heijne_benchmark_predictions.tsv) · [Confusion matrix](von_heijne_results/von_heijne_benchmark_confusion.tsv)

## Biological error analysis

### False positives: transmembrane helices

| Negative benchmark group | Total | FP | FPR |
|---|---:|---:|---:|
| All negatives | 1,755 | 95 | 5.41% |
| N-terminal TM | 156 | 35 | 22.44% |
| No qualifying TM annotation | 1,599 | 60 | 3.75% |

Of the 95 false positives, 35 (36.84%) have an annotated TM helix starting within the first 90 residues. The TM-specific FPR (22.44%) is approximately 4.14 times the overall FPR. Hydrophobic TM segments can resemble the hydrophobic core of cleavable signal peptides, making this subgroup difficult to classify. TM annotations are used for error analysis, not for prediction.

[TM error plot](von_heijne_results/von_heijne_tm_error_analysis.png) · [TM error summary](von_heijne_results/von_heijne_tm_error_summary.tsv) · [False-positive proteins](von_heijne_results/von_heijne_false_positives.tsv)

### False negatives: cleavage-site patterns

![Cleavage-site logos for true positives and false negatives](von_heijne_results/von_heijne_tp_fn_logos.png)

*Experimentally annotated cleavage-site contexts for 170 true positives and 43 false negatives.*

| Cleavage-site property | TP | FN |
|---|---:|---:|
| Alanine at -3 | 34.12% | 20.93% |
| Alanine at -1 | 55.88% | 32.56% |
| A-x-A motif | 25.29% | 13.95% |
| A/G/S at -1 | 84.71% | 69.77% |

Missed SPs have lower frequencies of typical cleavage-site residues. This suggests that atypical but biologically valid cleavage contexts may receive lower PSWM scores. A-x-A is a common motif, not a requirement for cleavage.

| SP length | TP | FN |
|---|---:|---:|
| Mean | 22.84 | 24.79 |
| Median | 22 | 23 |
| SD | 5.27 | 10.22 |

FN lengths show greater variability, particularly in the upper tail. This is a descriptive association, not proof that length causes misclassification.

[Motif comparison](von_heijne_results/von_heijne_tp_fn_motif_comparison.tsv) · [Positive error analysis](von_heijne_results/von_heijne_positive_error_analysis.tsv)

### Taxonomic errors

| Kingdom | FPR | FNR |
|---|---:|---:|
| Metazoa | 7.98% | 20.75% |
| Fungi | 1.20% | 14.29% |
| Plants | 4.61% | 26.32% |
| Other | 9.52% | 14.29% |

The observed error rates vary across kingdoms. Small subgroup sizes and differences in dataset representation should be considered when interpreting these results.

[Taxonomic plot](von_heijne_results/von_heijne_taxonomic_analysis.png) · [Taxonomic error rates](von_heijne_results/von_heijne_taxonomic_error_rates.tsv)

See [Comparative Error Analysis](../Comparative%20Error%20Analysis/) for the full comparison with RF-SVM, including training/TP/FN logos, species-level errors and shared misclassifications.




## References

- von Heijne G. (1986). A new method for predicting signal sequence cleavage sites. *Nucleic Acids Research*, 14, 4683–4690. [DOI](https://doi.org/10.1093/nar/14.11.4683).
- Owji H. et al. (2018). A comprehensive review of signal peptides: Structure, roles, and applications. *European Journal of Cell Biology*, 97, 422–441. [DOI](https://doi.org/10.1016/j.ejcb.2018.06.003).
- UniProtKB/Swiss-Prot. [Release statistics](https://web.expasy.org/docs/relnotes/relstat.html).
- Tareen A., Kinney J.B. (2020). Logomaker: beautiful sequence logos in Python. *Bioinformatics*, 36, 2272–2274. [DOI](https://doi.org/10.1093/bioinformatics/btz921).
