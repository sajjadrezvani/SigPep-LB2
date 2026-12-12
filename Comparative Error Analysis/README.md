# Comparative Benchmarking and Biological Error Analysis

**Laboratory of Bioinformatics II | Module 2 | Group 12**  
**Signal peptide prediction: von Heijne versus Random Forest-selected SVM (RF-SVM)**

## 1. Objective and evaluation design

This analysis compares the two final signal peptide (SP) classifiers and investigates the biological characteristics associated with incorrect predictions. The aim is not merely to count errors, but to explain the limitations of each approach using the sequence properties and annotations of the same held-out proteins.

Following the course instructions, the analysis first compares the quantitative performance of the two models, then investigates false positives (FP), false negatives (FN) and taxonomic error patterns. For false positives, particular attention is given to N-terminal transmembrane (TM) helices. For false negatives, the von Heijne analysis focuses on cleavage-site context, whereas the RF-SVM analysis focuses on N-terminal composition, SP length and the features actually retained in the final model. Training positives provide a biological reference, not an additional test set.

### Dataset and final model configurations

| Dataset | Positive | Negative | Total |
|---|---:|---:|---:|
| Training | 848 | 7,016 | 7,864 |
| Independent benchmark | 213 | 1,755 | 1,968 |
| Total | 1,061 | 8,771 | 9,832 |

Both models use the corrected non-redundant dataset and the same predefined training folds. Benchmark accessions, ground-truth labels, training fold assignments and relevant metadata were checked against the saved predictions; the training and benchmark sets share no accessions. The notebook also checked that the SVM feature matrices match the accession sets and feature ranking and contain finite numerical values. All implemented input checks passed.

| Configuration | von Heijne | Final RF-SVM |
|---|---|---|
| Classifier | Position-specific weight matrix (PSWM) | RBF-kernel SVM |
| Final representation | 20 amino acids × 15 positions | 68 of 136 candidate features |
| Sequence region | Sliding 15-residue window in first 90 residues | First 22 residues for baseline composition; first 40 for fixed descriptors |
| Parameter selection | Maximize validation F1 | Joint search over k, C and gamma, maximizing mean validation MCC |
| Final parameters | Threshold = 8.468930 | n = 22, k = 68, C = 4, gamma = 1/68 |
| Feature selection | Not applicable | Random Forest (500 trees, random state 0) |

The final models were trained using the training partition only. No parameters, thresholds, feature rankings or scalers were fitted to benchmark data. The analysis uses the saved predictions of the frozen models, not the supplementary SVM with 136 features. Random Forest is a feature selector, not the final classifier.

## 2. Quantitative comparison

### 2.1. Cross-validation performance

The results below are means and standard errors (SE) over the five held-out training folds. The von Heijne method uses three folds to construct the matrix, one for threshold validation and one for testing. RF-SVM uses nested cross-validation with four inner folds for model selection and one outer test fold, followed by refitting on the four outer training folds. The two CV protocols therefore differ in their effective fitting sizes. The common independent benchmark is the primary comparison of the final production models.

| Metric | von Heijne (mean ± SE) | RF-SVM (mean ± SE) |
|---|---:|---:|
| MCC | 0.6914 ± 0.0137 | 0.8788 ± 0.0080 |
| Accuracy | 0.9420 ± 0.0018 | 0.9770 ± 0.0014 |
| Precision | 0.7533 ± 0.0213 | 0.9088 ± 0.0090 |
| Recall | 0.6981 ± 0.0379 | 0.8750 ± 0.0145 |
| F1-score | 0.7203 ± 0.0136 | 0.8912 ± 0.0072 |
| Specificity | 0.9715 ± 0.0044 | 0.9893 ± 0.0012 |
| Balanced accuracy | 0.8348 ± 0.0170 | 0.9322 ± 0.0070 |

RF-SVM achieves a higher mean MCC and higher mean values for all other reported metrics. These are CV estimates of the respective model-development procedures, not the scores of the frozen production classifiers.

### 2.2. Independent benchmarking

The final classifiers were evaluated on the same 1,968 proteins. Metrics were recalculated from the paired predictions. Because only 213 benchmark proteins are SP-positive (10.82%), MCC, F1, precision and recall are especially informative alongside accuracy.

| Metric | von Heijne | RF-SVM | RF-SVM minus von Heijne |
|---|---:|---:|---:|
| MCC | 0.6771 | **0.8513** | +0.1742 |
| Accuracy | 92.99% | **97.21%** | +4.22 pp |
| Precision | 64.15% | **89.90%** | +25.75 pp |
| Recall | 79.81% | **83.57%** | +3.76 pp |
| F1-score | 0.7113 | **0.8662** | +0.1549 |
| Specificity | 94.59% | **98.86%** | +4.27 pp |
| Balanced accuracy | 87.20% | **91.21%** | +4.01 pp |

*pp = percentage points. Differences are calculated before rounding.*

| Classification outcome | von Heijne | RF-SVM |
|---|---:|---:|
| True negative (TN) | 1,660 | 1,735 |
| False positive (FP) | 95 | 20 |
| False negative (FN) | 43 | 35 |
| True positive (TP) | 170 | 178 |
| Correct predictions | 1,830 | 1,913 |
| Total errors | 138 | 55 |

![Comparative benchmark confusion matrices](figures/benchmark_confusion_matrices.png)

*Figure 1. Absolute and row-normalized confusion matrices for both final models. Each normalized row represents the proportion within the corresponding actual class.*

RF-SVM reduces the total number of errors by 83 (60.14%), with 75 fewer FP (78.95% reduction) and eight fewer FN (18.60% reduction). The largest improvement among the percentage-based metrics is precision. This is mainly associated with a substantial reduction in incorrectly predicted SPs, while sensitivity also increases. The residual error rates for RF-SVM are asymmetric: 1.14% of negatives are classified as SP, compared with 16.43% of positives that are missed.

## 3. False-positive analysis: N-terminal transmembrane helices

### Biological rationale and methodology

Both cleavable signal peptides and membrane-spanning segments can contain hydrophobic amino-acid stretches. An N-terminal TM helix may therefore resemble the SP hydrophobic H-region, making it a challenging negative example for both classifiers. Following the professor's recommendation, we evaluate not just the fraction of false positives with a TM annotation, but also the error rate within the TM-negative population.

The benchmark includes 156 negative proteins with an annotated TM helix starting within the first 90 residues (8.89% of negatives) and 1,599 without such an annotation. The latter category does not guarantee absence of all TM helices: it only means no recorded helix start meets the first-90-residue criterion. TM annotations are used for retrospective interpretation, not as classifier inputs.

The three main quantities have different denominators:

- **Overall FPR** = FP / (FP + TN).
- **TM-specific FPR** = FP_TM / (FP_TM + TN_TM).
- **Fraction of false positives with TM** = FP_TM / FP.

The non-TM FPR is calculated analogously using the non-TM-annotated negative group. Rates below are percentages.

| Negative group | N | von Heijne FP / TN | von Heijne FPR | RF-SVM FP / TN | RF-SVM FPR |
|---|---:|---:|---:|---:|---:|
| All negatives | 1,755 | 95 / 1,660 | 5.41% | 20 / 1,735 | 1.14% |
| TM start ≤ 90 | 156 | 35 / 121 | 22.44% | 9 / 147 | 5.77% |
| No annotated TM start ≤ 90 | 1,599 | 60 / 1,539 | 3.75% | 11 / 1,588 | 0.69% |

![Overall and TM-stratified false-positive rates](figures/tm_fpr_comparison.png)

*Figure 2. Overall FPR, TM-specific FPR and FPR for negatives without an annotated TM start in the first 90 residues. Denominators are the negative proteins in each group.*

| FP composition | von Heijne | RF-SVM |
|---|---:|---:|
| FP with qualifying TM annotation | 35/95 (36.84%) | 9/20 (45.00%) |
| FP without qualifying TM annotation | 60/95 (63.16%) | 11/20 (55.00%) |

### Biological interpretation

For von Heijne, the FPR for TM-annotated negatives is approximately 5.98 times that of the other negatives. This is consistent with the possibility that a local hydrophobic pattern and cleavage-like motif inside an N-terminal TM region can receive a high PSWM score even when the sequence does not have a cleavable SP.

RF-SVM reduces the TM-specific FPR from 22.44% to 5.77% (16.67 pp, or a 74.29% relative reduction). It also reduces errors in the other negatives from 60 to 11. This supports improved discrimination of hard negatives using a broader sequence-derived representation. It does not show that a particular retained feature alone is responsible for this improvement.

The fraction of FP with TM is **higher** for RF-SVM (45.00% vs. 36.84%) despite its much lower absolute TM-specific error rate. This is not a contradiction: the denominator is all false positives, and RF-SVM removes more errors overall. Its remaining errors are still enriched for TM annotations relative to the 8.89% prevalence among benchmark negatives. TM-associated confusion remains a biological limitation of both classifiers.

## 4. von Heijne false-negative analysis: cleavage-site context

### Methodology

The von Heijne method models local sequence patterns near the cleavage site. We therefore extracted experimentally annotated 15-residue cleavage contexts from training positives (848), benchmark TP (170) and benchmark FN (43). Each context includes the last 13 SP residues (positions -13 through -1) and the first two mature-protein residues (+1 and +2). There is no position 0. Contexts were validated against accession, annotated cleavage position, sequence length and the earlier exported benchmark contexts.

Sequence logos were calculated on the same information-content scale, using observed position-specific amino-acid frequencies and information R(j) = log2(20) - H(j), with H(j) the Shannon entropy of the residue distribution. Letter heights represent residue frequency multiplied by R(j). These are descriptive logos of annotated contexts, not predicted cleavage sites, and no small-sample correction was applied.

![Cleavage-site logos for training positives, benchmark TP and FN](figures/von_heijne_three_cleavage_logos.png)

*Figure 3. Three aligned von Heijne sequence logos, with a common vertical scale in bits. The dashed line marks the annotated cleavage boundary.*

### Motif comparison

| Property | Training positives (848) | Benchmark TP (170) | Benchmark FN (43) |
|---|---:|---:|---:|
| Alanine at -3 | 25.83% | 34.12% | 20.93% |
| Alanine at -1 | 49.06% | 55.88% | 32.56% |
| Complete A-x-A motif | 14.27% | 25.29% | 13.95% |
| Small residues (A, G, S) at -1 | 81.84% | 84.71% | 69.77% |
| Hydrophobic residues (A,V,I,L,M,F,W,Y), positions -13 to -4 | 70.51% | 70.59% | 62.56% |
| Mean positional information (bits) | 0.979 | 1.172 | 0.913 |

### Biological interpretation

The typical SP cleavage region often has small, neutral residues at positions -3 and -1. In benchmark TP, alanine at both positions is enriched relative to FN. The complete A-x-A motif is found in 43 of 170 TP (25.29%) but only six of 43 FN (13.95%). Alanine at -1 alone falls from 55.88% to 32.56%, and the broader A/G/S group at -1 also declines. FN contexts additionally have a lower average hydrophobic-residue fraction upstream of the cleavage region.

Together, these patterns suggest that successfully detected SPs more closely resemble the positional preferences learned by the PSWM, whereas missed SPs tend to have less typical local contexts. The A-x-A motif is not mandatory for all true SPs, and the FN logo is based on a much smaller group. The lower observed mean information content is descriptive, not a significance test. Also, the model classifies a protein using its maximum score across the first 90 residues rather than exclusively the annotated cleavage window. Therefore the logo identifies plausible biological associations but cannot establish the exact reason for every individual error.

## 5. RF-SVM false-negative analysis: N-terminal sequence features

The final RF-SVM retains 68 of 136 candidate features. Its 35 FN are compared with 178 benchmark TP and the same 848 training positives. This is the three-group analysis required for SVM. All values are evaluated in their original units, with no benchmark-fitted scaling or feature selection.

### 5.1. N-terminal amino-acid composition

The model-specific baseline composition length is n = 22, the median SP length of training positives. This is distinct from k = 68, the number of retained numerical features. The comparison uses all 20 amino acids in the first 22 residues, including the five baseline composition variables not selected by RF, for a complete biological profile. The categories are the descriptive grouping used in the notebook: apolar (G,A,V,P,L,I,M), aromatic (F,W,Y), polar (S,T,C,N,Q,H) and charged (D,E,K,R). These categories are not identical to the Kyte-Doolittle hydropathy scale.

![N-terminal amino acid composition](figures/svm_nterminal_aa_composition.png)

*Figure 4. Mean amino-acid frequencies in the first 22 residues of training positives, RF-SVM benchmark TP and RF-SVM benchmark FN, grouped by biochemical category.*

| Residue group | Training positives | Benchmark TP | Benchmark FN | FN minus TP (pp) |
|---|---:|---:|---:|---:|
| Apolar | 63.97% | 65.86% | 59.48% | -6.38 |
| Aromatic | 8.11% | 8.02% | 7.66% | -0.36 |
| Polar | 19.10% | 18.49% | 20.52% | +2.03 |
| Charged | 8.82% | 7.64% | 12.34% | +4.70 |

| Key residue | Training positives | TP | FN | FN minus TP (pp) |
|---|---:|---:|---:|---:|
| Leucine (L) | 21.78% | 22.32% | 16.88% | -5.44 |
| Alanine (A) | 13.40% | 13.97% | 11.30% | -2.67 |
| Arginine (R) | 3.36% | 2.89% | 5.84% | +2.96 |
| Threonine (T) | 4.48% | 4.65% | 6.62% | +1.98 |
| Glutamate (E) | 1.81% | 1.38% | 2.60% | +1.22 |
| Aspartate (D) | 1.24% | 1.05% | 1.56% | +0.51 |
| Valine (V) | 8.06% | 8.78% | 9.74% | +0.96 |

Missed SPs have a lower mean apolar fraction and a higher charged fraction. Leucine and alanine depletion are consistent with less typical hydrophobic SP patterns; the increase in arginine and acidic residues indicates altered charge composition. Valine increases, so the pattern is not a uniform depletion of every hydrophobic residue. A positively charged N-region is itself a normal SP characteristic; increased charge alone cannot explain misclassification. Composition over the first 22 residues also mixes SP subregions and, for short SPs, potentially part of the mature protein. We therefore inspect hydropathy and positional features directly below rather than infer a specific H-region change solely from total composition.

### 5.2. Signal peptide length distributions (both models)

SP length is taken from the experimentally annotated cleavage position because all validated SPs start at residue 1. This is an analysis variable, not a prediction input for individual benchmark proteins. The same training reference is used for both methods. Histograms use within-group percentages, allowing comparison despite different group sizes.

![Signal peptide length comparison](figures/signal_peptide_length_comparison.png)

*Figure 5. Histograms and boxplots of annotated SP lengths for training positives, benchmark TP and FN, separately for both models. The dashed line in the RF-SVM panels is n = 22, not a classification threshold.*

| Model / group | N | Mean | SD | Q1 | Median | Q3 | Min–max |
|---|---:|---:|---:|---:|---:|---:|---:|
| Training positives (shared) | 848 | 23.01 | 5.94 | 19 | 22 | 25 | 14–64 |
| von Heijne TP | 170 | 22.84 | 5.27 | 19 | 22 | 26 | 14–46 |
| von Heijne FN | 43 | 24.79 | 10.22 | 20 | 23 | 25 | 15–83 |
| RF-SVM TP | 178 | 22.53 | 4.51 | 19 | 22 | 25 | 14–34 |
| RF-SVM FN | 35 | 26.77 | 12.23 | 19 | 26 | 29 | 14–83 |

*Lengths in residues; SD is the sample standard deviation.*

The RF-SVM FN median is four residues longer than its TP median, and its FN mean is 4.24 residues higher. The central 50% of RF-SVM FN spans 19–29 residues, compared with 19–25 for TP. By contrast, the von Heijne median difference is only one residue, and its FN interquartile range is not larger than that of TP. Its greater SD is partly driven by extreme lengths.

The fixed SVM representation provides one plausible explanation: a 22-residue baseline composition window captures only part of a longer SP and may include mature-protein residues for a shorter SP. Most additional descriptors use the first 40 residues, so unusually long SPs can extend beyond those regions as well. This does not imply that n = 22 is a length cutoff or that all long SPs are missed.

For both methods, the longest benchmark SP (83 residues, accession P10040, *Drosophila melanogaster*) is missed. Its annotated cleavage context still lies within the first 90 residues, so the von Heijne scan limit alone cannot explain that error. Both models' score and feature patterns warrant further individual investigation. The protein is retained in all reported metrics.

### 5.3. Distributions of all retained numerical features

The executed notebook compared every one of the 68 selected descriptors across the three positive groups and exported 204 rows of descriptive statistics (68 features × 3 groups). The main figure shows the ten highest-ranked RF features; the remaining 58 feature distributions are stored in the original analysis export under `plots/supplementary/`. This keeps the main README focused while retaining the complete analysis required by the professor.

![Distributions of the top ten retained RF features](figures/svm_top10_feature_distributions.png)

*Figure 6. Original-unit boxplots of the ten highest-ranked selected features. The boxes represent the interquartile range and median; outliers are retained. The ordering is the RF ranking, not a ranking of SVM-specific causal effects.*

| Feature (RF rank order) | Training positives mean | TP mean | FN mean |
|---|---:|---:|---:|
| `hydro_max` | 3.402 | 3.449 | 3.047 |
| `hydro_mean` | 0.577 | 0.588 | 0.424 |
| `hydro_run_length` | 6.950 | 7.101 | 5.229 |
| `aa_N_L` | 0.218 | 0.223 | 0.169 |
| `hydro_max_window_start` | 10.461 | 10.213 | 15.343 |
| `aa_11_20_L` | 0.247 | 0.252 | 0.226 |
| `aa_1_10_L` | 0.208 | 0.210 | 0.114 |
| `hydro_run_start` | 9.343 | 8.742 | 13.886 |
| `sheet_mean` | 1.046 | 1.046 | 1.059 |
| `sheet_max` | 1.378 | 1.383 | 1.361 |

The hydropathy profile is derived from five-residue sliding-window averages of Kyte-Doolittle scores within the first 40 residues. The run features describe the longest uninterrupted stretch of residues with positive individual KD scores and its 1-based start position. Composition variables are fractions, not percentages in this table. The secondary-structure variables describe sequence-based propensity scales, not experimentally determined secondary structure.

Three complementary patterns are observed:

- **Reduced hydrophobic strength and continuity:** FN have lower mean and maximum hydropathy and a shorter mean hydrophobic run (5.23 versus 7.10 residues). The run median is four residues in FN versus seven in TP. This directly supports the composition-based hypothesis that FN often display less pronounced hydrophobic patterns.
- **Later hydrophobic segments:** the mean start of the maximum-hydropathy window shifts from 10.21 in TP to 15.34 in FN; the longest hydrophobic run starts at 13.89 versus 8.74. The earlier regional leucine fraction (`aa_1_10_L`) also decreases substantially. These findings are compatible with shifted or atypically positioned hydrophobic patterns, not necessarily a change in the true annotated N/H/C boundaries.
- **Charge and structural descriptors:** among the remaining selected features, the mean positively charged-residue fraction in positions 11–20 increases from 0.0292 to 0.0829 (2.92% to 8.29%). The mean helix propensity decreases slightly (1.0268 to 1.0175), while mean sheet propensity actually increases slightly (1.0460 to 1.0594); maximum sheet propensity decreases. Thus our data do not support claiming that every secondary-structure descriptor is lower in FN. These shifts are descriptive and the distributions overlap.

The hydrophobicity evidence, composition differences and length shift provide a coherent biological interpretation of RF-SVM errors: some missed SPs have weaker, shorter or later hydrophobic patterns and atypical N-terminal charge/composition relative to the training reference. None of these variables independently proves why the nonlinear SVM misclassified a specific protein.

## 6. Taxonomic error analysis: both models

The analysis investigates whether errors are distributed equally across kingdoms and species. Counts alone would favor heavily represented taxa, so error rates are computed using the appropriate class-specific denominators: FPR = FP / negatives and FNR = FN / positives. Missing denominators produce undefined rates, not zero error rates.

### 6.1. Kingdom-level comparison

| Kingdom | Negatives | Positives | von Heijne FP | RF-SVM FP | von Heijne FPR | RF-SVM FPR | von Heijne FN | RF-SVM FN | von Heijne FNR | RF-SVM FNR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Metazoa | 865 | 159 | 69 | 13 | 7.98% | 1.50% | 33 | 24 | 20.75% | 15.09% |
| Fungi | 501 | 28 | 6 | 3 | 1.20% | 0.60% | 4 | 5 | 14.29% | 17.86% |
| Plants | 347 | 19 | 16 | 4 | 4.61% | 1.15% | 5 | 4 | 26.32% | 21.05% |
| Other | 42 | 7 | 4 | 0 | 9.52% | 0.00% | 1 | 2 | 14.29% | 28.57% |

![Kingdom-level false-positive rates](figures/taxonomy_kingdom_fp_comparison.png)

*Figure 7. Kingdom FPR for both models, with class-specific sample sizes.*

![Kingdom-level false-negative rates](figures/taxonomy_kingdom_fn_comparison.png)

*Figure 8. Kingdom FNR for both models, with class-specific sample sizes.*

RF-SVM reduces the FPR in every kingdom represented in this benchmark. The largest absolute reduction in FP is in Metazoa (69 to 13), which also has the largest positive population. The reduction in FNR is not universal: RF-SVM misses fewer Metazoa and Plant SPs, but one more positive in Fungi and one more in Other. The Other group contains only seven positives; a single classification changes its FNR by 14.29 pp. These observations highlight variation across taxa but do not establish taxonomic bias or species-specific mechanisms without further analysis controlling for sequence composition, representation and sample size.

### 6.2. Species-level comparison

The notebook calculates rates for all 146 species-name groups represented in the benchmark. Organism names are normalized to a genus-species name where the heuristic can identify a binomial; otherwise the original name is retained. The mapping is exported for traceability. This is not a taxonomic-ID-based normalization, so the 146 groups should not be interpreted as a verified biological species count. The original species plots display up to 15 groups with at least 10 examples of the relevant class; all groups remain in the full exported table.

| Species | Negatives | Positives | von Heijne FPR | RF-SVM FPR | von Heijne FNR | RF-SVM FNR |
|---|---:|---:|---:|---:|---:|---:|
| Homo sapiens | 434 | 56 | 8.76% | 1.38% | 19.64% | 16.07% |
| Saccharomyces cerevisiae | 325 | 5 | 0.92% | 0.92% | 20.00% | 20.00% |
| Arabidopsis thaliana | 286 | 2 | 4.90% | 1.40% | 0.00% | 0.00% |
| Mus musculus | 188 | 7 | 10.64% | 2.13% | 28.57% | 14.29% |
| Schizosaccharomyces pombe | 138 | 1 | 0.72% | 0.00% | 0.00% | 0.00% |
| Drosophila melanogaster | 83 | 6 | 2.41% | 1.20% | 33.33% | 33.33% |
| Rattus norvegicus | 45 | 15 | 8.89% | 2.22% | 20.00% | 20.00% |

These examples include the six most abundant species-name groups plus *R. norvegicus*, which has 15 positives. For humans, RF-SVM reduces FP from 38 to six and FN from 11 to nine. For mice, it reduces FP from 20 to four. For yeast (*S. cerevisiae*), both models have the same counts, although this does not imply identical misclassified accessions. Several species have very few positive examples, so apparently perfect sensitivity based on one or two observations is not evidence of reliable species-wide performance. In particular, only human and rat groups meet the notebook's 10-positive threshold for the species FNR plot.

## 7. Paired error comparison (supplementary)

Because the models were evaluated on the same accessions, we can distinguish shared mistakes from model-specific ones rather than merely compare aggregate counts.

| Actual class | Both correct | Both wrong | von Heijne only wrong | RF-SVM only wrong |
|---|---:|---:|---:|---:|
| Non-SP (1,755) | 1,647 | 7 | 88 | 13 |
| SP (213) | 149 | 14 | 29 | 21 |
| All proteins (1,968) | 1,796 | 21 | 117 | 34 |

![Shared and model-specific classification errors](figures/paired_error_overlap.png)

*Figure 9. Accession-matched errors, separated by the actual class.*

RF-SVM correctly classifies 117 proteins missed by von Heijne, while von Heijne correctly classifies 34 proteins missed by RF-SVM. Twenty-one proteins are misclassified by both, including seven negative and 14 positive examples. RF-SVM fixes 88 von Heijne FP but introduces 13 FP that von Heijne avoids; it fixes 29 von Heijne FN but introduces 21 FN that von Heijne avoids. These paired results show that RF-SVM is not simply a strict superset of correct von Heijne predictions. Some local motifs recognized by the classical model may remain useful for understanding SVM-specific failures, although the accession-level biology needs individual examination.

An exact two-sided McNemar test, based on the 117 versus 34 discordant correctness outcomes, gives p = 7.20 × 10^-12. Under the usual independent-pair assumptions, this provides evidence of different marginal classification error rates on this benchmark in favor of RF-SVM. It is a test of paired correctness, not a test of the MCC difference or of the individual biological feature differences. Residual sequence relatedness or other dependence may affect its interpretation, and the analysis does not justify tuning either model on the benchmark.

## 8. Biological conclusions and limitations

| Biological challenge | von Heijne | RF-SVM |
|---|---|---|
| Hydrophobic N-terminal TM segments | High TM-specific FPR (22.44%) | Lower TM-specific FPR (5.77%), but TM errors persist |
| Cleavage-site variability | FN show weaker enrichment of typical small-residue motifs | Local cleavage motif is not the direct representation used for classification |
| Hydrophobic pattern variability | Local context statistics can fail on atypical patterns | FN exhibit lower hydropathy, shorter runs and later hydrophobic segments |
| SP length variability | FN SD is higher, with a small median shift | FN median is 26 vs. 22 in TP, consistent with limitations of fixed N-terminal windows |
| Taxonomic variation | Error rates vary between groups | FPR improves in every kingdom, but FNR does not improve in all groups |

The classical PSWM is interpretable and useful as a motif-based baseline, but the observed FP and FN patterns are consistent with its reliance on local sequence statistics. RF-SVM combines broader composition, hydrophobicity, charge and structural-propensity information, achieving substantially better benchmark MCC and precision while retaining 68 features. The remaining FN and TM-related FP demonstrate that a more flexible representation does not eliminate biological ambiguity.

Important limitations are the class imbalance, small FN groups (43 and 35), unequal taxonomic representation, imperfect TM annotations, fixed sequence windows and descriptive nature of the feature and motif comparisons. The associations reported here are not mechanistic proof. No claims of significance are made for individual amino-acid, feature, length or taxonomic differences. The paired test is supplementary and evaluates correctness only. The original SVM optimization also reported an unresolved grid boundary in one outer run; the current analysis preserves the previously selected final model rather than retuning from benchmark results.

## 9. Reproducibility and supplementary results

The executed notebook is `05_Comparative_Error_Analysis_Von_Heijne_RF_SVM (1).ipynb`. It consumes the corrected dataset ZIP and the exported final-model results for von Heijne and RF-SVM, and produces `comparative_error_analysis.zip`. The present README and its nine selected figures are based on the latest supplied archive, `comparative_error_analysis(1).zip`.

Key numerical exports in that archive:

| Output file | Purpose |
|---|---|
| `benchmark_performance_comparison.tsv` | Final benchmark metrics and counts |
| `cv_mean_se_comparison.tsv` | CV comparison |
| `tm_false_positive_rates.tsv` and `tm_fraction_of_false_positives.tsv` | Overall and TM-stratified FP rates and composition |
| `von_heijne_motif_summary.tsv` | Cleavage-motif frequencies and information content |
| `vh_*_contexts.tsv`, `vh_*_probabilities.tsv`, `vh_*_information_bits.tsv` | Reproducible logo inputs and outputs |
| `svm_nterminal_aa_composition.tsv` | All 20 baseline amino-acid frequencies |
| `svm_nterminal_aa_category_composition.tsv` | Grouped amino-acid frequencies |
| `signal_peptide_length_statistics.tsv` | SP length statistics for both models |
| `svm_selected_feature_statistics.tsv` | All 68 retained features, three groups |
| `errors_by_kingdom.tsv`, `errors_by_species.tsv`, `species_name_mapping.tsv` | Taxonomic error rates and name mapping |
| `paired_benchmark_predictions_with_errors.tsv` | Accession-level predictions and error classes |
| `paired_error_overlap.tsv`, `paired_mcnemar_test.tsv` | Paired error comparison and test |

The full export also contains five supplementary feature-distribution figures covering the remaining 58 retained features. Earlier plots and the standardized-feature-difference table from a previous version of the analysis were left in the export after the shorter feature-analysis cell was run; they are not used in this README. The selected figures are unmodified PNGs from the latest export. No new model was fitted, and no numerical result was adjusted to match an earlier group's report.

### Course guideline coverage

| Requirement | Implemented and executed |
|---|---|
| Compare the final models on the same independent benchmark | Sections 1–2 |
| Analyze overall and TM-related false positives for both models | Section 3 |
| Compare expected, TP and FN cleavage-site logos for von Heijne | Section 4 |
| Compare training-positive, TP and FN N-terminal composition and SP lengths for RF-SVM | Sections 5.1–5.2 |
| Compare distributions of all features adopted in final SVM | Section 5.3 and original supplementary export |
| Investigate FP and FN across taxa/species for both methods | Section 6 |
| Compare error profiles and discuss biological limitations | Sections 7–8 |

**Course references:** `05-Benchmarking and analysis of results.pdf`, slides 2–8; lecture of 21 October 2026 (`LB2 - 26-10-21.docx`), especially the discussion of false-positive denominators, cleavage-site logos, retained SVM features and the order of the final Results and Discussion. These materials are the basis for the required analyses. The paired comparison and McNemar test are supplementary.
