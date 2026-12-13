# von Heijne Method for Signal Peptide Detection

**Laboratory of Bioinformatics II | Module 2**  
**University of Bologna | Academic year 2026–2027**  
**Group 12: Sajjad, Sara, Roksana and Silvia**

[Main project README](../README.md) | [Data collection, preparation and analysis](../Data%20collection%2C%20preparation%20and%20analysis/) | [SVM method](../SVM%20method/) | [Comparative Error Analysis](../Comparative%20Error%20Analysis/)

## Overview

This section implements a classical position-specific weight matrix (PSWM) approach inspired by von Heijne (1986) for the detection of cleavable secretory signal peptides (SPs) in eukaryotic proteins. The method learns amino acid preferences around experimentally annotated cleavage sites, scans the N-terminal region of a protein and classifies it according to a validation-derived score threshold.

Five cross-validation runs were used to evaluate the method. A separate training-only threshold selection procedure was then used to construct the final production model. The final model achieved a Matthews correlation coefficient (MCC) of **0.6771**, an F1-score of **0.7113** and an accuracy of **92.99%** on 1,968 independent benchmarking proteins. Biological error analysis examined N-terminal transmembrane helices, cleavage-site composition, signal peptide length and taxonomic differences.

The full implementation is available in [03_Von_Heijne_Corrected.ipynb](03_Von_Heijne_Corrected.ipynb). All exported results are available in [von_heijne_results/](von_heijne_results/) and in the downloadable [von_heijne_results_corrected.zip](von_heijne_results_corrected.zip).

## 1. Dataset and input validation

The model uses the curated, non-redundant dataset generated in the preceding project stage. The positive class consists of proteins with experimentally supported, cleavable SPs; the negative class consists of proteins selected without annotated SPs and with experimentally supported localization under the dataset criteria.

| Dataset | Positive | Negative | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Independent benchmark | 213 | 1,755 | 1,968 |
| Total | 1,061 | 8,771 | 9,832 |

### Training folds

| Fold | Positive | Negative | Total |
|---|---:|---:|---:|
| S0 | 170 | 1,404 | 1,574 |
| S1 | 170 | 1,403 | 1,573 |
| S2 | 170 | 1,403 | 1,573 |
| S3 | 169 | 1,403 | 1,572 |
| S4 | 169 | 1,403 | 1,572 |
| **Total** | **848** | **7,016** | **7,864** |

### Cleavage-site representation

For each positive protein, a 15-residue context is extracted using the experimentally annotated cleavage position: the last 13 residues of the SP and the first two residues of the mature protein.

```text
-13 -12 -11 -10 -9 -8 -7 -6 -5 -4 -3 -2 -1 | +1 +2
              Signal peptide              | Mature protein
                                          ^ cleavage boundary
```

If `c` denotes the annotated SP length, the Python slice `sequence[c-13:c+2]` gives this context. There is no position zero. The notebook verifies that training contexts contain exactly 15 standard amino acids and that the FASTA accessions match the metadata. Background frequencies are obtained from the Swiss-Prot composition table `swissprot_background_2026_04.tsv` supplied by the exploratory analysis stage and sum to one.

## 2. Methodology

### 2.1. Position-specific count matrix

The 20 standard amino acids form the rows and the 15 cleavage-relative positions form the columns. For amino acid $a$ at position $j$, the count matrix is defined by

$$C_{a,j}=1+\sum_{i=1}^{N}\mathbf{1}(x_{i,j}=a).$$

A pseudocount of one is added to each cell to avoid zero probabilities. Here $N$ is the number of positive training contexts in the current fitting partition. Each column therefore sums to $N+20$.

### 2.2. Position-specific probability matrix (PSPM)

Each count column is normalized:

$$P_{a,j}=\frac{C_{a,j}}{N+20}.$$

Every column of the PSPM sums to one. The matrix describes the observed amino acid preferences at each position, with pseudocount smoothing.

### 2.3. Position-specific weight matrix (PSWM)

The probabilities are normalized against the Swiss-Prot background frequency $b_a$ of each residue:

$$W_{a,j}=\log_2\left(\frac{P_{a,j}}{b_a}\right).$$

A positive weight indicates that the residue is more frequent at that position than expected from its background abundance; a negative weight indicates relative depletion. These are statistical preferences, not direct measurements of biochemical activity or evolutionary selection.

Additional visualization: [Run 1 PSWM heatmap (PNG)](von_heijne_results/cv_run1_pswm_heatmap.png) · [PDF](von_heijne_results/cv_run1_pswm_heatmap.pdf).

Run 1 matrix files: [count matrix](von_heijne_results/cv_run1_count_matrix.tsv), [PSPM](von_heijne_results/cv_run1_pspm.tsv), [PSWM](von_heijne_results/cv_run1_pswm.tsv).

### 2.4. Sliding-window scoring

A window of length 15 scans the first 90 residues (or the full sequence if shorter than 90 residues). For a candidate window $w$:

$$s(w)=\sum_{j\in J}W_{w_j,j},\qquad J=\{-13,\ldots,-1,+1,+2\}.$$

The final protein-level score is the largest window score:

$$S(x)=\max_w s(w).$$

A protein of at least 90 residues yields 76 candidate windows. For a window starting at one-based position $u$, the predicted cleavage is after residue $u+12$. The first maximum is retained when multiple windows obtain the same score. Non-standard residues contribute zero during scanning; experimentally annotated training contexts are required to contain standard residues only.

The classification rule is:

$$\hat y=\begin{cases}1 & S(x)\geq\theta,\\0 & S(x)<\theta.\end{cases}$$

The predicted cleavage position is saved as a candidate location. The principal performance analysis in this project evaluates SP presence or absence, not cleavage-site localization accuracy.

### 2.5. Threshold optimization

For each validation protein, the maximum PSWM score is computed before classification. Precision and recall are evaluated over the candidate thresholds using `sklearn.metrics.precision_recall_curve`. The selected threshold maximizes

$$F_1=\frac{2\,\mathrm{Precision}\,\mathrm{Recall}}{\mathrm{Precision}+\mathrm{Recall}}.$$

If multiple candidate thresholds have the same maximum F1, the lowest is retained. The validation threshold is frozen before evaluating the corresponding test fold.

![Precision-recall and threshold optimization for run 1](von_heijne_results/cv_run1_threshold_optimization.png)

*Figure 1. Threshold optimization using validation fold S1 in run 1. The selected threshold is 9.193060 (validation F1 = 0.7000). [PDF](von_heijne_results/cv_run1_threshold_optimization.pdf).*

The complete curve data are stored in [cv_run1_threshold_optimization.tsv](von_heijne_results/cv_run1_threshold_optimization.tsv) and the selected operating point in [cv_run1_optimal_threshold.tsv](von_heijne_results/cv_run1_optimal_threshold.tsv).

## 3. Five-fold cross-validation

The five predefined folds are rotated through three fitting folds, one validation fold and one test fold. Only positive contexts from the fitting folds are used to construct the matrices; both classes in the validation fold are used for threshold selection. Both classes in the test fold are used exclusively for evaluation within that run. Each training protein is tested exactly once across the five runs.

### 3.1. Fold assignment and optimal thresholds

| Run | Fitting folds | Validation fold | Test fold | Fitting positives | Threshold | Validation F1 | Test MCC |
|---:|---|---|---|---:|---:|---:|---:|
| 1 | S2, S3, S4 | S1 | S0 | 508 | 9.193060 | 0.7000 | 0.7259 |
| 2 | S0, S3, S4 | S2 | S1 | 508 | 9.807914 | 0.7290 | 0.6570 |
| 3 | S0, S1, S4 | S3 | S2 | 509 | 9.889540 | 0.7524 | 0.6692 |
| 4 | S0, S1, S2 | S4 | S3 | 510 | 8.450853 | 0.7592 | 0.7207 |
| 5 | S1, S2, S3 | S0 | S4 | 509 | 10.430611 | 0.7622 | 0.6841 |

The mean of the five thresholds is **9.5544 ± 0.3386 (SE)**; the sample SD is 0.7571 and the range is 8.4509–10.4306. This is a descriptive cross-validation statistic, not the threshold used by the final production model.

### 3.2. Test performance per run

| Run | Accuracy | Precision | Recall | Specificity | F1 | MCC | FPR |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.9466 | 0.7471 | 0.7647 | 0.9687 | 0.7558 | 0.7259 | 0.0313 |
| 2 | 0.9364 | 0.7273 | 0.6588 | 0.9701 | 0.6914 | 0.6570 | 0.0299 |
| 3 | 0.9402 | 0.7676 | 0.6412 | 0.9765 | 0.6987 | 0.6692 | 0.0235 |
| 4 | 0.9421 | 0.6990 | 0.8107 | 0.9579 | 0.7507 | 0.7207 | 0.0421 |
| 5 | 0.9447 | 0.8254 | 0.6154 | 0.9843 | 0.7051 | 0.6841 | 0.0157 |

### 3.3. Mean cross-validation performance and independent benchmark comparison

Metrics are averaged over the five test folds. The standard error (SE) is the sample standard deviation divided by the square root of five. The independent benchmark is evaluated once with the final model, so no fold-based SE is assigned to it.

| Metric | CV mean ± SE | Independent benchmark |
|---|---:|---:|
| Accuracy | 0.9420 ± 0.0018 | 0.9299 |
| Precision | 0.7533 ± 0.0213 | 0.6415 |
| Recall | 0.6981 ± 0.0379 | 0.7981 |
| Specificity | 0.9715 ± 0.0044 | 0.9459 |
| F1 | 0.7203 ± 0.0136 | 0.7113 |
| MCC | 0.6914 ± 0.0137 | 0.6771 |
| FPR | 0.0285 ± 0.0044 | 0.0541 |

### 3.4. Pooled out-of-fold confusion matrix

| Actual class | Predicted negative | Predicted positive | Total |
|---|---:|---:|---:|
| Negative | 6,816 (TN) | 200 (FP) | 7,016 |
| Positive | 256 (FN) | 592 (TP) | 848 |
| Total | 7,072 | 792 | 7,864 |

The pooled counts sum the five test-fold confusion matrices; they are not mean counts. The model made 456 out-of-fold errors.

Additional visualization: [Cross-validation performance and pooled confusion matrix (PNG)](von_heijne_results/von_heijne_cv_performance.png) · [PDF](von_heijne_results/von_heijne_cv_performance.pdf).

The fold-level MCC varies from 0.6570 to 0.7259. Recall varies more than specificity, suggesting that the selected operating point and composition of the test positives affect the fraction of detected SPs. High accuracy alone is not sufficient because the dataset contains many more negatives than positives. MCC and F1 provide complementary assessments.

**Result files:** [per-run metrics](von_heijne_results/von_heijne_cv_results.tsv), [CV summary](von_heijne_results/von_heijne_cv_summary.tsv), [threshold summary](von_heijne_results/von_heijne_cv_threshold_summary.tsv), [pooled confusion matrix](von_heijne_results/von_heijne_cv_confusion_matrix.tsv), [out-of-fold predictions](von_heijne_results/von_heijne_cv_predictions.tsv).

## 4. Final production model

The final model follows a separate training-only procedure rather than averaging the five cross-validation thresholds:

1. Fit a temporary PSWM using the 679 positive proteins in folds S0–S3.
2. Score all proteins in S4 (169 positives and 1,403 negatives) and select the F1-optimal threshold.
3. Freeze the selected threshold and rebuild the PSWM using all 848 training positives (S0–S4).
4. Evaluate the final matrix and frozen threshold on the independent benchmark.

| Configuration | Value |
|---|---|
| Final positive training contexts | 848 |
| Matrix dimensions | 20 × 15 |
| Pseudocount | 1 |
| Final count matrix column sum | 868 |
| Scan length | 90 |
| Window length | 15 |
| Logarithm base | 2 |
| Final threshold | **8.468930450832472** |
| Threshold-selection validation precision | 0.6792 |
| Threshold-selection validation recall | 0.8521 |
| Threshold-selection validation F1 | 0.7559 |

The validation F1 above is used for model selection and is not an independent performance estimate. The matrix is refitted after threshold selection, so the final matrix is distinct from the temporary matrix used to determine the threshold.

![Final von Heijne production weight matrix](von_heijne_results/production_pswm_heatmap.png)

*Figure 2. Final PSWM constructed from all 848 positive training proteins. The dashed line separates positions −1 and +1. [PDF](von_heijne_results/production_pswm_heatmap.pdf).*

### Biological interpretation of the final PSWM

The matrix reflects both the hydrophobic sequence upstream of cleavage and the small-residue preferences near the cleavage site. Examples from the saved final PSWM include:

| Residue and position | Log2-odds weight | Interpretation |
|---|---:|---|
| Leucine at −10 | +2.1392 | Enrichment upstream of cleavage |
| Alanine at −3 | +1.6177 | Typical cleavage-site preference |
| Alanine at −1 | +2.5402 | Strong enrichment immediately before cleavage |
| Leucine at −1 | −2.6879 | Hydrophobic residue not favored at this particular position |
| Aspartate at −10 | −4.5682 | Depletion of a charged residue upstream |

The presence of positive hydrophobic weights upstream and strong position-specific preferences near the cleavage site illustrates why the model recognizes typical SP contexts. These weights describe residue frequencies relative to Swiss-Prot, not a mandatory consensus sequence. Functional signal peptides can exhibit alternative residue combinations.

**Production files:** [final PSWM](von_heijne_results/production_pswm.tsv), [final PSPM](von_heijne_results/production_pspm.tsv), [final count matrix](von_heijne_results/production_count_matrix.tsv), [threshold](von_heijne_results/production_threshold.tsv), [validation threshold curve](von_heijne_results/production_threshold_curve.tsv), [temporary PSWM](von_heijne_results/production_temporary_pswm.tsv), [model configuration](von_heijne_results/production_model_config.json).

## 5. Independent benchmarking

The benchmark contains 213 SP-positive and 1,755 SP-negative proteins. The executed notebook confirms no accession overlap with the training data and no overlap between the positive and negative benchmark sets. All benchmark sequences were scored with the final PSWM and the frozen production threshold.

| Actual class | Predicted negative | Predicted positive | Total |
|---|---:|---:|---:|
| Negative | 1,660 (TN) | 95 (FP) | 1,755 |
| Positive | 43 (FN) | 170 (TP) | 213 |
| Total | 1,703 | 265 | 1,968 |

The final model correctly classified 1,830 proteins and made 138 errors. Its benchmark MCC (0.6771) is close to the cross-validation mean (0.6914). Relative to cross-validation, benchmark recall is higher (79.81% versus 69.81%), while precision is lower (64.15% versus 75.33%) and FPR is higher (5.41% versus 2.85%). This is consistent with a different operating point and test-set composition; the lower production threshold is a plausible contributor, but these results do not isolate its effect because the fitted matrix and evaluation sequences also differ.

![Independent benchmark score distributions, confusion matrix and performance](von_heijne_results/von_heijne_benchmark_performance.png)

*Figure 3. Final benchmark performance, score distributions and confusion matrix. Overlap between positive and negative scores illustrates the limitations of a single threshold. [PDF](von_heijne_results/von_heijne_benchmark_performance.pdf).*

**Result files:** [benchmark predictions](von_heijne_results/von_heijne_benchmark_predictions.tsv), [benchmark metrics](von_heijne_results/von_heijne_benchmark_metrics.tsv), [benchmark confusion matrix](von_heijne_results/von_heijne_benchmark_confusion.tsv), [CV vs benchmark comparison](von_heijne_results/von_heijne_cv_benchmark_comparison.tsv).

## 6. Biological error analysis

### 6.1. False positives and N-terminal transmembrane helices

A hydrophobic transmembrane (TM) segment can resemble the hydrophobic H-region of a cleavable signal peptide. The flag `tm_helix_first_90` identifies negative proteins with an annotated TM helix starting within the first 90 residues. This annotation is used for error analysis, not as an input to the von Heijne model.

| Negative benchmark group | Total | FP | TN | FPR |
|---|---:|---:|---:|---:|
| All negatives | 1,755 | 95 | 1,660 | 5.41% |
| N-terminal TM | 156 | 35 | 121 | 22.44% |
| No qualifying TM annotation | 1,599 | 60 | 1,539 | 3.75% |

The TM-specific FPR is calculated as $35/156=22.44\%$, approximately 4.14 times the overall FPR and 5.98 times the FPR among negatives without the qualifying TM annotation. The proportion of all false positives with a qualifying TM annotation is $35/95=36.84\%$. This last quantity measures the composition of the false-positive group, not the TM-specific error rate.

![False positives and N-terminal transmembrane helices](von_heijne_results/von_heijne_tm_error_analysis.png)

*Figure 4. Group-specific false-positive rates, false-positive composition and score distributions stratified by N-terminal TM annotation. [PDF](von_heijne_results/von_heijne_tm_error_analysis.pdf).*

**Biological interpretation:** the substantially higher FPR among TM-annotated negatives supports the hypothesis that hydrophobic membrane segments represent difficult cases for the motif-based classifier. Other FP sequences lack this particular annotation, so TM similarity cannot explain every error. Absence of the qualifying annotation does not guarantee absence of all transmembrane segments.

**Result files:** [TM error summary](von_heijne_results/von_heijne_tm_error_summary.tsv), [negative error analysis](von_heijne_results/von_heijne_negative_error_analysis.tsv), [false-positive accessions](von_heijne_results/von_heijne_false_positives.tsv).

### 6.2. False negatives and cleavage-site patterns

The 213 experimentally annotated positive benchmark contexts were separated into 170 true-positive and 43 false-negative sequences. The contexts are aligned at the annotated cleavage site, rather than at the model-predicted window. Sequence logos are calculated from position-specific counts using Logomaker information-content matrices.

![Cleavage-site sequence logos for true positives and false negatives](von_heijne_results/von_heijne_tp_fn_logos.png)

*Figure 5. Information-content logos for benchmark TP and FN. Both groups are aligned at the experimentally annotated cleavage site. [PDF](von_heijne_results/von_heijne_tp_fn_logos.pdf).*

| Cleavage-site property | TP (n = 170) | FN (n = 43) |
|---|---:|---:|
| Alanine at −3 | 34.12% | 20.93% |
| Alanine at −1 | 55.88% | 32.56% |
| A-x-A motif | 25.29% | 13.95% |
| Alanine, glycine or serine at −1 | 84.71% | 69.77% |

The last two rows are calculated from the exported TP and FN context FASTA files. The position-specific composition table contains frequencies for all 20 amino acids at −3 and −1.

**Biological interpretation:** successfully recognized SPs display more frequent canonical cleavage-site patterns. The decreased abundance of alanine at −3 and −1 and the lower occurrence of the A-x-A motif in FN suggest that missed SPs may be less compatible with the learned positional weight pattern. However, A-x-A is not obligatory for cleavage, and the difference does not demonstrate the cause of each individual error. The FN sample is also smaller than the TP sample. No statistical significance test of these residue-frequency differences was performed in this notebook.

The broader training-positive vs benchmark-TP vs benchmark-FN logo comparison is provided separately in [Comparative Error Analysis](../Comparative%20Error%20Analysis/).

**Result files:** [TP/FN amino acid comparison](von_heijne_results/von_heijne_tp_fn_motif_comparison.tsv), [TP contexts](von_heijne_results/benchmark_TP_contexts.fasta), [FN contexts](von_heijne_results/benchmark_FN_contexts.fasta), [TP information matrix](von_heijne_results/tp_information_matrix.tsv), [FN information matrix](von_heijne_results/fn_information_matrix.tsv).

### 6.3. Signal peptide length

| Group | Count | Mean | SD | Median | Q1 | Q3 | Minimum | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Benchmark TP | 170 | 22.84 | 5.27 | 22 | 19 | 26 | 14 | 46 |
| Benchmark FN | 43 | 24.79 | 10.22 | 23 | 20 | 25 | 15 | 83 |

FN have a higher mean and a larger standard deviation of SP length. The median differs only by one residue, and the FN interquartile range is not broader than the TP interquartile range. The increased variability is therefore especially apparent in the tails of the distribution. Long or atypical SPs may contain unusual positional patterns, but length by itself is not a direct PSWM feature. The 83-residue SP has its annotated 15-residue context within the first 90 residues, so the scan limit alone cannot explain its misclassification.

The annotated lengths and predictions are available in [von_heijne_positive_error_analysis.tsv](von_heijne_results/von_heijne_positive_error_analysis.tsv). The joint length-distribution figure for both methods is documented in [Comparative Error Analysis](../Comparative%20Error%20Analysis/).

### 6.4. Taxonomic error analysis

The benchmark predictions were joined with organism and kingdom metadata using UniProt accessions. Error rates are calculated within the appropriate class of each kingdom, rather than using raw error counts alone.

| Kingdom | Positive | Negative | TP | FN | TN | FP | FPR | FNR | MCC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Metazoa | 159 | 865 | 126 | 33 | 796 | 69 | 7.98% | 20.75% | 0.6574 |
| Fungi | 28 | 501 | 24 | 4 | 495 | 6 | 1.20% | 14.29% | 0.8181 |
| Plants | 19 | 347 | 14 | 5 | 331 | 16 | 4.61% | 26.32% | 0.5586 |
| Other | 7 | 42 | 6 | 1 | 38 | 4 | 9.52% | 14.29% | 0.6615 |

Additional visualization: [Kingdom-level prediction performance (PNG)](von_heijne_results/von_heijne_taxonomic_analysis.png) · [PDF](von_heijne_results/von_heijne_taxonomic_analysis.pdf).

Fungi have the lowest observed FPR (1.20%) and the highest MCC (0.8181) in this benchmark, whereas plants have the highest observed FNR (26.32%). Metazoa contain the greatest number of errors in absolute terms, partly reflecting their greater representation. The Other group contains only seven positives and 42 negatives, making its error rates particularly sensitive to individual predictions. Differences could reflect sequence diversity, dataset representation or annotation characteristics; the present descriptive analysis does not establish a causal taxonomic effect.

**Result files:** [kingdom performance](von_heijne_results/von_heijne_taxonomic_performance.tsv), [kingdom error rates](von_heijne_results/von_heijne_taxonomic_error_rates.tsv), [accession-level taxonomic predictions](von_heijne_results/von_heijne_taxonomic_predictions.tsv). Detailed species-level comparisons for both models are presented in [Comparative Error Analysis](../Comparative%20Error%20Analysis/).

## 7. Reproducibility and repository organization

```text
von Heijne method/
├── README.md
├── 03_Von_Heijne_Corrected.ipynb
├── von_heijne_results_corrected.zip
└── von_heijne_results/
    ├── cv_run1_pswm_heatmap.png
    ├── cv_run1_threshold_optimization.png
    ├── von_heijne_cv_performance.png
    ├── production_pswm_heatmap.png
    ├── von_heijne_benchmark_performance.png
    ├── von_heijne_tm_error_analysis.png
    ├── von_heijne_tp_fn_logos.png
    ├── von_heijne_taxonomic_analysis.png
    └── ... (TSV, JSON, FASTA and PDF outputs)
```

### Execution instructions

The notebook is designed for Google Colab. Its first cell requests two archives generated by the preceding workflow. The filenames must begin with `corrected_dataset` and `exploratory_analysis_corrected`; the executed notebook accepted `corrected_dataset (2).zip` and `exploratory_analysis_corrected.zip`. Both archives must contain the expected input files at their top level. See the [data collection, preparation and analysis folder](../Data%20collection%2C%20preparation%20and%20analysis/) for the preceding pipeline.

| Archive | Required files used by this notebook |
|---|---|
| `corrected_dataset*.zip` | `positive_train.tsv`, `negative_train.tsv`, `positive_train.fasta`, `negative_train.fasta`, `positive_train_5fold.tsv`, `negative_train_5fold.tsv`, `positive_benchmark.tsv`, `negative_benchmark.tsv`, `positive_benchmark.fasta`, `negative_benchmark.fasta` |
| `exploratory_analysis_corrected*.zip` | `swissprot_background_2026_04.tsv`, `training_cleavage_contexts.fasta`, `benchmark_cleavage_contexts.fasta` |

Run [03_Von_Heijne_Corrected.ipynb](03_Von_Heijne_Corrected.ipynb) from top to bottom. The archives are extracted into `corrected_data/` and `analysis_results/`. Outputs are written to `von_heijne_results/`, and the final cell packages them into `von_heijne_results_corrected.zip` for download.

Dependencies include Python 3, NumPy, pandas, Biopython, scikit-learn, Matplotlib, Seaborn and Logomaker. The notebook uses `google.colab.files` for uploads and downloads; outside Colab, replace those operations with local file paths. The original notebook does not pin all dependency versions. Several validation assertions use the specific dataset counts and final threshold of this experiment, so they must be adapted if applying the notebook to a different dataset.

### Output guide

| Output family | Contents |
|---|---|
| `cv_run1_...` through `cv_run5_...` | Per-run count matrices, PSPMs, PSWMs, validation scores, threshold curves, test predictions and test metrics |
| `von_heijne_cv_...` | Combined out-of-fold predictions, performance summary, threshold summary and pooled confusion matrix |
| `production_...` | Temporary and final model matrices, validation scores, threshold, model configuration and final matrix heatmap |
| `von_heijne_benchmark_...` | Independent predictions, performance metrics and confusion matrix |
| `von_heijne_tm_...`, `von_heijne_negative_error_analysis.tsv`, `von_heijne_false_positives.tsv` | False-positive and TM subgroup analysis |
| `benchmark_TP_contexts.fasta`, `benchmark_FN_contexts.fasta`, `tp_information_matrix.tsv`, `fn_information_matrix.tsv` | Aligned contexts and information-content matrices |
| `von_heijne_positive_error_analysis.tsv`, `von_heijne_tp_fn_...` | Positive-protein error analysis and cleavage-site logos |
| `von_heijne_taxonomic_...` | Kingdom-level performance and accession-level taxonomy |

The patterns in this table describe groups of existing files. Browse the [complete results directory](von_heijne_results/) or download the [ZIP archive](von_heijne_results_corrected.zip) for the original filenames and contents.

## 8. Conclusions and limitations

The von Heijne method provides a transparent biological baseline by learning residue preferences around the cleavage site. Its final benchmark MCC of 0.6771 and F1 of 0.7113 indicate useful discriminatory ability despite the strongly imbalanced dataset.

The principal observed limitations are the relatively high error rate among negative proteins with N-terminal TM helices and the reduced representation of typical cleavage-site motifs among missed positives. The method scores positions additively, without directly modeling interactions between residues, the complete SP architecture or long-range sequence context. The 90-residue scan imposes a finite search region, and the selected threshold governs the precision–recall trade-off.

The biological error analyses identify associations, not proven molecular causes of misclassification. Generalization beyond this dataset, including across homologous proteins or underrepresented taxa, requires further evaluation. Accession separation and redundancy reduction do not establish complete absence of cross-class sequence similarity. The notebook's candidate cleavage predictions should not be interpreted as validated localization accuracy without a separate cleavage-position evaluation.

For the joint comparison with the feature-based SVM, including overall and TM-specific FPR, training/TP/FN cleavage-site logos, signal peptide length distributions, taxonomic errors and shared or method-specific misclassifications, see [Comparative Error Analysis](../Comparative%20Error%20Analysis/).

## 9. References

1. von Heijne G. (1986). A new method for predicting signal sequence cleavage sites. *Nucleic Acids Research*, 14, 4683–4690. [DOI](https://doi.org/10.1093/nar/14.11.4683).
2. Owji H, Nezafat N, Negahdaripour M, Hajiebrahimi A, Ghasemi Y. (2018). A comprehensive review of signal peptides: Structure, roles, and applications. *European Journal of Cell Biology*, 97, 422–441. [DOI](https://doi.org/10.1016/j.ejcb.2018.06.003).
3. UniProtKB/Swiss-Prot. [Release statistics](https://web.expasy.org/docs/relnotes/relstat.html). The background distribution is recorded in the upstream file `swissprot_background_2026_04.tsv`.
4. Tareen A, Kinney JB. (2020). Logomaker: beautiful sequence logos in Python. *Bioinformatics*, 36, 2272–2274. [DOI](https://doi.org/10.1093/bioinformatics/btz921).

See the [main project README](../README.md) for additional references and the project license.
