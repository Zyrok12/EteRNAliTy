# EteRNAliTy | Sequence clustering and statistical analyses

The **118-target cohort** compares AlphaFold 3 (AF3), Boltz-2 and Chai-1. The **63-target cohort** is a subset shared by all five frameworks, including Protenix and OpenFold3. The cohorts overlap. See also the [model comparisons](../comparison/final_results.md), [chemical probing analysis](../../supplementary/icshape/icshape_results.md) and [reproduction guide](../../evaluation/statistical_analysis/README.md).

Three quantities appear throughout the figures.

- **Sequence similarity** describes how closely the benchmark RNA sequences resemble each other.
- **Structural novelty** depends on the closest experimental RNA structure available before each framework's training cutoff. Its TM-score against the target is called `max_tm`. Novel means `max_tm ≤ 0.45`, Related means `0.45 < max_tm < 0.70`, and Seen means `max_tm ≥ 0.70`. A target can change category across frameworks. Availability before a cutoff does not establish actual training exposure.
- **Prediction accuracy** is the TM-score of the framework's top-ranked prediction against the experimental target. Higher values indicate closer structural agreement. The benchmark counts TM > 0.45 as correct fold recovery.

## 1. RNA composition, family and structural prediction

![Adjusted p-values for associations with sequence similarity, novelty and prediction accuracy](tables/statistical_associations.png)

**How to read the table.** Each column tests GC content, additional nucleotide composition or RNA family (Rfam) within one cohort. Green cells with an asterisk indicate a Benjamini–Hochberg (BH) adjusted p-value below 0.05. A dash means the framework was outside that comparison. The numbers quantify statistical evidence, not the magnitude or direction of an effect.

- **A. Sequence similarity.** All three factors were associated with the arrangement of sequences in both cohorts. The test used all positive principal coordinates derived from sequence distances. It did not use a discrete assignment of RNAs to branches of the tree.
- **B. Structural novelty.** Rfam was associated with Novel, Related and Seen labels for AF3, Boltz-2 and Chai-1 in both cohorts. The eligible Protenix and OpenFold3 family subset contained 6 Related and 13 Seen RNAs, with no Novel examples. Both adjusted p-values were 0.0780.
- **C. Prediction accuracy.** Rfam was associated with TM-score for AF3 and Chai-1 in both cohorts, and for OpenFold3 and Protenix in the 63-target cohort. Boltz-2 showed no significant family association. Neither GC content nor additional nucleotide composition reached the adjusted threshold for novelty or accuracy.

**Statistical tests.** One representative per 90% sequence-identity cluster was retained, giving 81 and 45 RNAs. Rfam tests included only annotated families with at least two representatives, leaving 30 RNAs in eight families and 19 in six. Every regression included centred log RNA length and its square. GC was tested first. Composition tested G−C and A−U frequency differences conditional on GC. Family was tested conditional on all three composition variables. Accuracy regressions also included model-specific `max_tm`. Novelty used one indicator per observed class.

Reduced and full models were compared by partial R² using approximate Freedman–Lane residual permutations with a plus-one correction. Sections A and C used 5,000 permutations and BH adjustment across 30 tests together. Section B used 9,999 permutations and a separate BH adjustment across 24 tests. Family estimates are exploratory. In the smaller cohort, omitting a single family could remove the adjusted model-fit improvement for AF3 or OpenFold3.

## 2. Sequence map of the 63 targets shared by five frameworks

![Principal coordinates of 63 sequences with length, novelty and accuracy](figures/pcoa_63.png)

Each point represents one RNA. The first panel colours points by length in nucleotides. The five framework panels reuse those coordinates. Orange, gold and teal represent Novel, Related and Seen. Circles indicate TM ≤ 0.45, triangles 0.45 < TM < 0.70 and squares TM ≥ 0.70. The 0.70 prediction threshold is a visual aid.

The first two principal coordinates account for 37.5% and 9.3% of the positive eigenvalue sum. RNA length follows the main arc closely. The novelty colours overlap, and only four targets are Novel for Protenix and OpenFold3. The map alone cannot establish differences in length between novelty groups.

**Analysis.** Principal coordinate analysis (PCoA) used pairwise Levenshtein edit distance divided by the longer sequence length. The absolute Spearman correlation between length and PCo1 was approximately 0.99. The neighbourhood tests below use the original distances to avoid distortion from the two-dimensional projection.

## 3. Hierarchical clustering of the 63 shared targets

![Average-linkage dendrogram and aligned novelty and TM-score tracks for five frameworks](figures/hierarchical_clustering_63.png)

Each column is a target. The dendrogram groups sequences by average linkage using the distances from Figure 2. For each framework, the upper strip shows structural novelty and the lower strip shows continuous prediction TM-score, from purple (low) to yellow (high). The horizontal numbers indicate leaf positions. Compare strips vertically to follow the same RNA across models.

**Result.** Neighbours shared novelty labels more often than expected for all five frameworks. Neighbouring TM-scores were closer than expected for four frameworks, with Chai-1 the exception. After reducing the cohort to 45 cluster representatives, none of these associations met the BH-adjusted threshold. The smaller sample and the removal of near-duplicates both affect this comparison.

## 4. Sequence map of the 118 targets shared by three frameworks

![Principal coordinates of 118 sequences for Boltz-2, AF3 and Chai-1](figures/pcoa_118.png)

The four panels show RNA length followed by Boltz-2, AF3 and Chai-1, using the same colour and shape conventions as Figure 2. PCo1 and PCo2 account for 34.6% and 8.9% of the positive eigenvalue sum. Coordinates were computed separately for each cohort, so positions should be compared only within a figure.

**Result.** The first axis again closely tracked RNA length (absolute Spearman ρ ≈ 0.99). Novel–Seen pairs had smaller median sequence distances than Related–Seen pairs for all three models. The direction reversed when the shorter RNA was at least 90% as long as the longer one. This was a descriptive length-matching check. Pairs share targets, and the comparison does not establish a biological reversal.

## 5. Hierarchical clustering of the 118 shared targets

![Average-linkage tree with novelty and continuous accuracy for three frameworks](figures/hierarchical_clustering_118.png)

The same sequence tree orders all three models. Neighbouring columns often share a novelty colour, while the TM-score strips show that similar sequences can still differ in prediction accuracy. The tree and the 90% identity clusters used for sensitivity analysis are separate analyses.

**Result.** Among the five nearest neighbours, 62.6% shared the query's novelty class for Boltz-2 and AF3, and 64.2% for Chai-1. The corresponding permutation expectations were 39.8%, 38.4% and 39.6%. Novelty enrichment persisted for all three models after retaining 81 representatives. TM-score similarity persisted for Boltz-2 and AF3. Chai-1 fell just above the adjusted threshold.

### Neighbourhood tests for Figures 2–5

Each RNA contributed equal weight. The five closest other RNAs were used, splitting weight across ties at the fifth position. Two one-sided tests assessed whether neighbours shared a novelty class more often than expected and whether their mean absolute TM-score difference was smaller than expected. Labels or scores were permuted 9,999 times within length bands of <50, 50–99, 100–199 and ≥200 nt. Broad bands can leave residual length effects.

The analysis was repeated after selecting the alphabetically first target ID in each 90% identity cluster and rebuilding neighbourhoods. BH adjustment covered all 32 tests. Values below are adjusted p-values rounded to four decimals. Bold values meet the 0.05 threshold.

| Cohort | Framework | Novelty, all | Novelty, representatives | TM, all | TM, representatives |
|---:|---|---:|---:|---:|---:|
| 118 | Boltz-2 | **0.0003** | **0.0007** | **0.0003** | **0.0056** |
| 118 | AF3 | **0.0003** | **0.0003** | **0.0003** | **0.0007** |
| 118 | Chai-1 | **0.0003** | **0.0003** | **0.0003** | 0.0556 |
| 63 | Boltz-2 | **0.0007** | 0.2862 | **0.0199** | 0.2399 |
| 63 | AF3 | **0.0003** | 0.0507 | **0.0041** | 0.2609 |
| 63 | Chai-1 | **0.0003** | 0.0590 | 0.1390 | 0.2862 |
| 63 | Protenix | **0.0032** | 0.4334 | **0.0066** | 0.2133 |
| 63 | OpenFold3 | **0.0048** | 0.4334 | **0.0294** | 0.1137 |

