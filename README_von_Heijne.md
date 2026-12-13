

## a. Data Organization

The corrected, non-redundant dataset contains 9,832 proteins. The same predefined partitions are intended for both the von Heijne and SVM predictors.

| Dataset | SP+ | SP− | Total |
|:--|--:|--:|--:|
| Training | 848 | 7,016 | 7,864 |
| Independent benchmark | 213 | 1,755 | 1,968 |
| **Total** | **1,061** | **8,771** | **9,832** |

The input data include UniProt accessions, class labels (1 = SP+, 0 = SP−), fold labels (0–4 for training proteins), full-length sequences, and annotated cleavage positions for positives. The first 90 residues are used for scoring; 15-residue cleavage contexts are extracted from positives for matrix estimation and descriptive analysis. Taxonomic metadata and N-terminal transmembrane (TM) annotations are retained for error analysis, not used as predictor inputs.

All 848 training and 213 benchmark cleavage contexts contain 15 standard amino acids. No accessions overlap between training and benchmark sets.

## b. Training

### b.1. Position-Specific Weight Matrix (PSWM) Computation

A 15-residue fragment (positions −13 to −1 and +1 to +2) is extracted around each experimentally annotated cleavage site in the positive training partition.

- A 20 × 15 amino acid count matrix is constructed.
- A pseudocount of one is added to each cell.
- Counts are normalized by column to obtain the position-specific probability matrix (PSPM).
- Base-2 log-odds weights are calculated using the overall Swiss-Prot amino acid composition as the background model.

$$P_{a,j}=\frac{n_{a,j}+1}{N+20}$$

$$W_{a,j}=\log_2\left(\frac{P_{a,j}}{b_a}\right)$$

Here, $n_{a,j}$ is the observed count of residue $a$ at position $j$, $N$ is the number of positive training contexts, and $b_a$ is the normalized Swiss-Prot background frequency. Positive and negative weights indicate enrichment and depletion, respectively.

A separate matrix is estimated for each cross-validation run. The final production matrix is shown below.

![Final production PSWM](./von_heijne_results/production_pswm_heatmap.png)

## c. Validation

### c.1. Sequence Scoring

The first 90 N-terminal residues of each protein are scanned using a sliding window of 15 residues. For proteins containing at least 90 residues, 76 complete windows are evaluated. Shorter sequences are scanned without padding.

Each window receives the sum of its position-specific weights; the maximum score is retained as the protein score.

$$S(x)=\max_{1\leq t\leq L'-14}\sum_{j=1}^{15} W_{x_{t+j-1},j},\qquad L'=\min(L,90)$$

Matrix columns in this equation are indexed sequentially. Non-standard residues receive a neutral contribution of zero. If windows have identical maximum scores, the first is retained.

### c.2. Optimal Threshold Selection

Positive and negative proteins from the validation fold are scored using the current training matrix. Precision–recall analysis is used to select the threshold maximizing the validation F1-score. In the case of ties, the lowest threshold is selected.

Proteins with a score greater than or equal to the selected threshold are classified as SP+; all others are classified as SP−.

During the first validation run (S1), the selected threshold was **9.1931**, with precision, recall and F1 all equal to **0.7000**. This is a validation result, not a test result.

## d. Testing

### d.1. Five-Fold Cross-Validation

Each iteration uses three folds for matrix estimation, one for threshold optimization, and one for testing. The matrix and threshold are frozen before scoring the test fold.

| Run | Matrix training folds | Validation fold | Test fold | Positive training contexts |
|:--:|:--|:--:|:--:|--:|
| 1 | S2, S3, S4 | S1 | S0 | 508 |
| 2 | S0, S3, S4 | S2 | S1 | 508 |
| 3 | S0, S1, S4 | S3 | S2 | 509 |
| 4 | S0, S1, S2 | S4 | S3 | 510 |
| 5 | S1, S2, S3 | S0 | S4 | 509 |

Every training protein receives exactly one out-of-fold test prediction.

## e. Performance Evaluation

### e.1. Cross-Validation Results

| Test fold | Threshold | Accuracy | Precision | Recall | Specificity | F1 | MCC | FPR |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| S0 | 9.1931 | 0.9466 | 0.7471 | 0.7647 | 0.9687 | 0.7558 | 0.7259 | 0.0313 |
| S1 | 9.8079 | 0.9364 | 0.7273 | 0.6588 | 0.9701 | 0.6914 | 0.6570 | 0.0299 |
| S2 | 9.8895 | 0.9402 | 0.7676 | 0.6412 | 0.9765 | 0.6987 | 0.6692 | 0.0235 |
| S3 | 8.4509 | 0.9421 | 0.6990 | 0.8107 | 0.9579 | 0.7507 | 0.7207 | 0.0421 |
| S4 | 10.4306 | 0.9447 | 0.8254 | 0.6154 | 0.9843 | 0.7051 | 0.6841 | 0.0157 |

Following the course instructions, performance is summarized as **mean ± standard error of the mean (SEM)** across the five test folds, not mean ± standard deviation. SEM is calculated as the sample SD divided by the square root of five.

| Metric | Mean ± SEM |
|:--|:--:|
| Accuracy | 0.9420 ± 0.0018 |
| Precision | 0.7533 ± 0.0213 |
| Recall | 0.6981 ± 0.0379 |
| Specificity | 0.9715 ± 0.0044 |
| F1-score | 0.7203 ± 0.0136 |
| **MCC** | **0.6914 ± 0.0137** |
| FPR | 0.0285 ± 0.0044 |
| Validation threshold (descriptive) | 9.5544 ± 0.3386 |

Aggregated out-of-fold confusion matrix:

| Actual / Predicted | SP− | SP+ |
|:--|--:|--:|
| SP− | 6,816 | 200 |
| SP+ | 256 | 592 |

![Cross-validation performance and thresholds](./von_heijne_results/von_heijne_cv_performance.png)

## f. Final Production Model

A temporary PSWM was estimated from the 679 positive proteins in S0–S3. Fold S4 (169 positives and 1,403 negatives) was used to optimize the final threshold. The matrix was then rebuilt using all 848 training positives, while retaining the selected threshold unchanged.

| Parameter | Value |
|:--|--:|
| Production threshold (full precision) | 8.468930450832472 |
| Validation precision | 0.679245 |
| Validation recall | 0.852071 |
| Validation F1 | 0.755906 |
| Final matrix dimensions | 20 × 15 |
| Final count matrix column sum | 868 |
| Minimum weight | −5.6528 |
| Maximum weight | 2.5402 |

The mean CV threshold is descriptive and is **not** used as the production threshold. Benchmark proteins are excluded from matrix fitting and threshold selection.

## g. Independent Benchmarking

The frozen production matrix and threshold were applied to all 1,968 benchmark proteins.

| Metric | CV mean ± SEM | Benchmark |
|:--|:--:|--:|
| Accuracy | 0.9420 ± 0.0018 | 0.9299 |
| Precision | 0.7533 ± 0.0213 | 0.6415 |
| Recall | 0.6981 ± 0.0379 | 0.7981 |
| Specificity | 0.9715 ± 0.0044 | 0.9459 |
| F1-score | 0.7203 ± 0.0136 | 0.7113 |
| **MCC** | **0.6914 ± 0.0137** | **0.6771** |
| FPR | 0.0285 ± 0.0044 | 0.0541 |

| Actual / Predicted | SP− | SP+ |
|:--|--:|--:|
| SP− | 1,660 (TN) | 95 (FP) |
| SP+ | 43 (FN) | 170 (TP) |

A total of 1,830 proteins were correctly classified. Mean positive and negative scores were 11.1933 and 1.1753, respectively. Benchmark estimates are single values rather than five-fold means.

![Benchmark performance](./von_heijne_results/von_heijne_benchmark_performance.png)

## h. Biological Error Analysis

### h.1. False Positives and N-Terminal Transmembrane Helices

Negative benchmark proteins were grouped using the existing `tm_helix_first_90` annotation, intended to record TM helices starting within the first 90 residues.

| Negative group | Total | FP | TN | FPR |
|:--|--:|--:|--:|--:|
| All negatives | 1,755 | 95 | 1,660 | 5.41% |
| N-terminal TM annotation | 156 | 35 | 121 | 22.44% |
| No N-terminal TM annotation | 1,599 | 60 | 1,539 | 3.75% |

The TM group represents 8.89% of negatives but 36.84% (35/95) of all false positives. Its FPR is 5.98 times that of the group without the annotation. Mean scores are 6.03 and 0.70, respectively. These observations are consistent with potential confusion between hydrophobic TM regions and signal peptides.

![Transmembrane error analysis](./von_heijne_results/von_heijne_tm_error_analysis.png)

### h.2. False Negative Cleavage-Site Analysis

Information-content sequence logos were generated using experimentally annotated cleavage contexts of 170 true positives and 43 false negatives (not the model-predicted cleavage positions).

| Characteristic | TP (n = 170) | FN (n = 43) |
|:--|--:|--:|
| Alanine at −3 | 34.12% | 20.93% |
| Alanine at −1 | 55.88% | 32.56% |
| Glycine at −1 | 21.18% | 27.91% |
| Threonine at −1 | 0.59% | 9.30% |
| SP length, mean ± SD (aa) | 22.84 ± 5.27 | 24.79 ± 10.22 |
| Median SP length (aa) | 22 | 23 |

The lower alanine frequencies among false negatives are consistent with reduced compatibility with the learned motif. The groups have similar median SP lengths, despite greater length variability among false negatives.

![True positive and false negative sequence logos](./von_heijne_results/von_heijne_tp_fn_logos.png)

The training-positive logo from the exploratory analysis provides the expected motif reference:

![Training and benchmark positive sequence logos](./analysis_results/cleavage_site_logos.png)

The direct three-group comparison and joint A–X–A motif counts are planned extensions; separate alanine frequencies do not establish joint motif frequency.

### h.3. Taxonomic Analysis

| Group | SP+ | SP− | TP | FP | FN | Recall | FPR | FNR | F1 | MCC |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Metazoa | 159 | 865 | 126 | 69 | 33 | 79.25% | 7.98% | 20.75% | 0.7119 | 0.6574 |
| Fungi | 28 | 501 | 24 | 6 | 4 | 85.71% | 1.20% | 14.29% | 0.8276 | 0.8181 |
| Plants | 19 | 347 | 14 | 16 | 5 | 73.68% | 4.61% | 26.32% | 0.5714 | 0.5586 |
| Other | 7 | 42 | 6 | 4 | 1 | 85.71% | 9.52% | 14.29% | 0.7059 | 0.6615 |

Fungi achieve the highest observed MCC and F1 and the lowest FPR. Plants have the lowest MCC and F1. The unequal sample sizes and class distributions limit comparisons, especially for Other (only seven positives).

![Taxonomic performance](./von_heijne_results/von_heijne_taxonomic_analysis.png)

## Interpretation of Results

- **MCC and F1** complement accuracy in this imbalanced dataset; an always-negative classifier would achieve approximately 89.22% training accuracy while detecting no positives.
- Benchmark recall is higher and precision lower than the CV means. This is consistent with the lower production threshold, but matrix and dataset differences may also contribute.
- The PSWM shows favorable leucine weights upstream (−13 to −6), depletion of charged residues in this region, and favorable alanine weights at −3 and −1. Alanine at −1 has the highest matrix weight (+2.5402).
- N-terminal TM annotations are associated with substantially elevated false positive rates. The FN logos show differences in cleavage-site preferences, particularly alanine representation.
- The method provides a classical, interpretable baseline for subsequent comparison with the SVM; no comparative superiority is claimed before SVM evaluation.






