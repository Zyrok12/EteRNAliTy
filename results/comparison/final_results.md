# Five co-folding models on post-cutoff RNA: final results

*Brief 1 · AF3, Boltz-2, Chai-1, Protenix, OpenFold3 · 184 targets, each model judged only on
those released after its own training cutoff · single RNA chain, no MSA, no templates · one
Tesla V100S · 2026-12-11*

**Short answer:**
- **Same pattern in every model:** accuracy depends on whether a similar fold existed before the
  model's cutoff. Across the three models with enough new folds, AF3, Boltz-2 and Chai-1, only
  2 of 137 novel targets get the right fold.
- **Best on the shared 118 targets:** Boltz-2 (median TM 0.43, 54 right folds), then AF3
  (0.37, 40), then Chai-1 (0.32, 24). Each gap is significant (paired Wilcoxon p ≤ 0.001),
  and it holds at equal similarity to each model's own training data.
- **Best on the 63 newest targets:** Protenix (median TM 0.49, 37 of 63 right). It and OpenFold3
  have closer earlier structures there, but Protenix stays ahead of AF3 at equal similarity
  (+0.09 TM, p = 0.003). OpenFold3 scores like AF3 and falls off on long RNAs.
- **Secondary structure mostly right, tertiary contacts mostly missed:** median INF 0.88–0.93
  for canonical pairs, 0.12–0.31 for non-canonical ones.
- **Confidence ranks well but means different things:** pTM follows accuracy in every model
  (ρ 0.63–0.85), but AF3 is under-confident (44 of its 56 right folds have pTM < 0.5) and
  Chai-1 over-confident (62 of its 112 targets with pTM ≥ 0.5 are wrong).
- **Cost:** on the same 63 targets OpenFold3 took 2.0 h, Protenix 3.5 h, Boltz-2 3.8 h, AF3
  4.0 h and Chai-1 7.7 h. Peak GPU memory ranged from 6.2 GB (Boltz-2) to 13.4 GB (Chai-1), so
  every model fits on a 16 GB card for this set. None of the 1,551 runs failed.
- **Intervals, lDDT, pseudoknots, breakdowns:** [robustness_results.md](robustness_results.md) gives
  both similarity curves with bootstrap intervals, bootstrap intervals for the paired differences,
  lDDT, and breakdowns by length, Rfam type, pseudoknot, cutoff rule and resolution. The structure
  axis rises for every model; the sequence axis is weaker. The deposition-date rule gives the same
  overall result for the three models trained before 2023.
- **Probing data:** AF3, Boltz-2, Protenix and OpenFold3 reproduce the crystal's agreement with
  SHAPE data in most comparisons, Chai-1 less often. No model fits the data consistently better
  than the crystal.

## How the models were judged

Each model is judged only on RNAs released after its training cutoff (Option A, with the
release-date rule of 2026-12-11, `docs/protocol_changelog.md`). Similarity is measured against
the structures released before that same cutoff, so "novel" means new to that model.

| Model | Version and weights | Training cutoff | Targets judged | Ranks its 15 samples by |
|---|---|---|---|---|
| AF3 | AlphaFold 3 v3.0.5 | 2021-09-30 | 165 (118 MVP + 47 extended) | `ranking_score` |
| Boltz-2 | `boltz` 2.2.1 | 2023-06-01 | 127 (118 MVP + 9 extended) | `confidence_score` |
| Chai-1 | `chai_lab` 0.6.1 | 2021-01-12 | 183 (118 MVP + 65 extended) | `aggregate_score` (0.2 × pTM) |
| Protenix | `protenix_base_20250630_v1.0.0` | 2025-06-30 | 63 MVP | ranking score (0.2 × pTM) |
| OpenFold3 | OpenFold3 0.5.1, OpenBind-0 weights | 2025-06-30 | 63 MVP | `sample_ranking_score` |

The 118 MVP targets were deposited on or after 2023-06-01. The 66 extended targets were deposited
before 2023-06-01 but released on or after a model's cutoff, and were selected with the same
rules. Every cutoff is a PDB release date, so a target counts for a model if it was released on
or after that model's cutoff.

| Quantity | Meaning | How |
|---|---|---|
| **Top-ranked prediction** | Each model runs with seeds 1, 2 and 3 and produces 5 structures for each, so 15 candidates per target. We keep the one the model itself ranks first; the native is never used to choose | The model's own score (table above) |
| **Accuracy (TM-score)** | How alike the prediction and the experimental structure are, from 0 to 1 (1 = identical). **Right fold** means TM > 0.45 (strictly greater) | US-align `-mol RNA -TMscore 1`, residues matched by position, normalised by the native |
| **`max_tm`** | How similar the target is to anything the model could have trained on: the best TM-score between the target and every RNA chain released before the model's cutoff. It is also a baseline: the score a predictor would get by copying the closest earlier structure | US-align against one chain per 90% sequence cluster of those chains, `python -m rnadata model-similarity` |
| **`max_seqid`** | The sequence counterpart of `max_tm`: the share of the target's nucleotides identical in its best significant alignment to an earlier RNA (0 = no significant alignment) | Local alignment against every distinct earlier sequence, E-value ≤ 0.01 (`src/rnadata/seqident.py`) |
| **Similarity group** | **novel** `max_tm` ≤ 0.45 (no earlier structure with the same fold) · **related** 0.45–0.70 · **seen** ≥ 0.70 (a near-copy exists) | 0.45 is the usual "same RNA fold" threshold (RNA-align); 0.70 is our own cutoff for near-copies |
| **90% cluster** | Targets whose sequences are at least 90% identical, counted once in the per-cluster checks | MMseqs2 (stage 6): 90% identity, 80% coverage |
| **Base-pair accuracy (INF)** | Whether the prediction pairs the same nucleotides as the native, from 0 to 1. **Canonical** = Watson–Crick and G–U pairs (the secondary structure); **non-canonical** = the other pairs, mostly tertiary contacts | RNApolis (Leontis–Westhof classes), matched by residue number and class; pairs on residues the native does not resolve are ignored (`evaluation/base_pairs.py`) |

- **Same settings for all:** single RNA chain from SEQRES, no MSA, no templates.
- **Like with like:** the models are judged on different target sets. The fair comparisons are
  the **118 MVP targets** new to AF3, Boltz-2 and Chai-1, and the **63 targets** new to all five.

## Each model in brief

- **AF3** ([report](../af3/af3_results.md)): 56 of 165 right folds (median TM 0.37). 30 of 47
  seen, 25 of 70 related, 1 of 48 novel. pTM is cautious: no target with pTM ≥ 0.5 is wrong, but
  most right folds sit below 0.5. 8.1 h, 6.5 GB.
- **Boltz-2** ([report](../boltz2/boltz2_results.md)): 57 of 127 right folds (median TM 0.42).
  23 of 31 seen (median TM 0.76), 34 of 61 related, 0 of 35 novel. The steepest gain from
  similarity of any model. 7.2 h, 6.2 GB.
- **Chai-1** ([report](../chai1/chai1_results.md)): 50 of 183 right folds (median TM 0.33).
  26 of 51 seen, 23 of 78 related, 1 of 54 novel. Fewest non-canonical pairs right (INF 0.12),
  and pTM runs high. Slowest, because every input is padded to a fixed size. 20.3 h, 13.4 GB.
- **Protenix** ([report](../protenix/protenix_results.md)): 37 of 63 right folds (median TM
  0.49). 17 of 28 seen, 20 of 31 related, 0 of 4 novel. Beats the nearest earlier structure on
  15 targets, the most in proportion. 3.5 h, 10.1 GB.
- **OpenFold3** ([report](../openfold3/openfold3_results.md)): 24 of 63 right folds (median TM
  0.36). Length matters as much as similarity: 17 of the 33 targets under 100 nt right, 4 of
  the 24 of 200 nt or more. 2.0 h, 6.5 GB.

## 1. Folding accuracy

**On each model's own judged targets** (different sets, so not directly comparable):

![Accuracy by similarity group](comparison_by_group.png)

| Model | Judged | Median TM | Right fold | Novel | Related | Seen | Beats nearest earlier structure | ρ(`max_tm`, TM) |
|---|---|---|---|---|---|---|---|---|
| AF3 | 165 | 0.37 | 56 (34%) | 1 of 48 | 25 of 70 | 30 of 47 | 16 | 0.64 |
| Boltz-2 | 127 | 0.42 | 57 (45%) | 0 of 35 | 34 of 61 | 23 of 31 | 21 | 0.67 |
| Chai-1 | 183 | 0.33 | 50 (27%) | 1 of 54 | 23 of 78 | 26 of 51 | 9 | 0.59 |
| Protenix | 63 | 0.49 | 37 (59%) | 0 of 4 | 20 of 31 | 17 of 28 | 15 | 0.40 |
| OpenFold3 | 63 | 0.36 | 24 (38%) | 0 of 4 | 11 of 31 | 13 of 28 | 5 | 0.18 |

**The 118 MVP targets new to AF3, Boltz-2 and Chai-1:**

| Model | Median TM | Right fold | Median `max_tm` | novel / related / seen |
|---|---|---|---|---|
| Boltz-2 | 0.43 | 54 | 0.54 | 30 / 58 / 30 |
| AF3 | 0.37 | 40 | 0.54 | 34 / 55 / 29 |
| Chai-1 | 0.32 | 24 | 0.53 | 35 / 56 / 27 |

- **Head to head:** Boltz-2 beats AF3 on 83 of the 118 targets and Chai-1 on 102 (paired
  Wilcoxon p = 2 × 10⁻⁸ and 5 × 10⁻¹⁵). AF3 beats Chai-1 on 72 of the 118 (p = 9 × 10⁻⁴), and
  on 101 of all 164 targets they share (p = 5 × 10⁻⁵).
- **Not a matter of similarity:** the three are about equally similar to their own training
  data on these targets (median `max_tm` 0.53–0.54). In a linear model of TM on `max_tm` and the
  model, over the same targets, Boltz-2 scores 0.071 TM above AF3 (p = 2 × 10⁻⁴) and Chai-1
  0.042 below (p = 0.03).

**The 63 targets new to all five** (released on or after 2025-06-30):

![All models on the 63 shared targets](comparison_shared.png)

| Model | Median TM | Right fold | Median `max_tm` | novel / related / seen |
|---|---|---|---|---|
| Protenix | 0.49 | 37 | 0.66 | 4 / 31 / 28 |
| Boltz-2 | 0.39 | 23 | 0.56 | 17 / 28 / 18 |
| OpenFold3 | 0.36 | 24 | 0.66 | 4 / 31 / 28 |
| AF3 | 0.33 | 18 | 0.55 | 19 / 26 / 18 |
| Chai-1 | 0.33 | 13 | 0.53 | 19 / 27 / 17 |

- **Protenix leads:** it beats each of the other four on 46 to 57 of the 63 targets
  (p = 4 × 10⁻¹⁰ to 8 × 10⁻⁶).
- **But the 2025 models had more to learn from:** trained four years later, Protenix and
  OpenFold3 have closer earlier structures for these targets (median `max_tm` 0.66 against
  0.53–0.56), and only 4 of the 63 are novel to them. At equal `max_tm` (same linear model),
  Protenix still scores 0.09 TM above AF3 (p = 0.003) and Boltz-2 0.06 above (p = 0.03); Chai-1
  (−0.04, p = 0.19) and OpenFold3 (−0.03, p = 0.40) are not distinguishable from AF3.
- **OpenFold3:** one right fold above Boltz-2 (24 against 23) and above Chai-1 (43 of 63 targets
  better, p = 8 × 10⁻⁴), but it gets most long targets wrong, even those with a near-copy.
- **Set composition:** the 63 targets form 45 clusters at 90% identity and include families of
  variants (four RhoBAST aptamers, four c-di-GMP-II riboswitches, four RNase P conformers, four
  Azoarcus intron structures, three raiA RNAs, three Anabaena tRNA-Leu intron structures, six RNA
  scaffolds), so the effective number of independent RNAs is smaller than 63.

## 2. Base pairs

Median INF:

| Model | Own targets: canonical | non-canonical | all | 118 shared: canonical | non-canonical | 63 shared: canonical | non-canonical |
|---|---|---|---|---|---|---|---|
| AF3 | 0.89 | 0.22 | 0.70 | 0.89 | 0.21 | 0.89 | 0.17 |
| Boltz-2 | 0.93 | 0.22 | 0.74 | 0.93 | 0.21 | 0.91 | 0.16 |
| Chai-1 | 0.88 | 0.12 | 0.67 | 0.87 | 0.09 | 0.77 | 0.08 |
| Protenix | 0.92 | 0.31 | 0.75 | – | – | 0.92 | 0.31 |
| OpenFold3 | 0.88 | 0.16 | 0.65 | – | – | 0.88 | 0.16 |

- **Secondary structure:** every model recovers most canonical pairs, even on wrong 3D folds. A
  wrong fold usually has the right helices, arranged wrongly.
- **Tertiary contacts:** non-canonical pairs are mostly missed by all of them. Chai-1 gets the
  fewest; Protenix the most.
- **OpenFold3 on long RNAs** also loses part of the secondary structure: canonical INF 0.65 on its
  wrong folds of 200 nt or more, against 0.89 on wrong folds under 100 nt.

## 3. Confidence

| Model | ρ(pTM, TM) | Median pTM | Targets with pTM ≥ 0.5 | of which right | Right folds with pTM < 0.5 |
|---|---|---|---|---|---|
| AF3 | 0.81 | 0.34 | 12 | 12 | 44 of 56 |
| Boltz-2 | 0.82 | 0.49 | 58 | 49 | 8 of 57 |
| Chai-1 | 0.81 | 0.55 | 112 | 50 | 0 of 50 |
| Protenix | 0.85 | 0.58 | 50 | 36 | 1 of 37 |
| OpenFold3 | 0.63 | 0.54 | 38 | 21 | 3 of 24 |

- **Every model knows which of its predictions are better:** pTM ranks them well (ρ 0.81–0.85),
  OpenFold3 less so (0.63).
- **The 0.5 threshold does not transfer:** AF3's pTM is low even when it is right, Chai-1's is
  high even when it is wrong. For Chai-1 and Protenix, pTM ≥ 0.7 is the useful cut (23 of 25 and
  20 of 21 right); OpenFold3's 8 targets above 0.7 are all right.
- **Low pTM goes with novelty** in AF3, Boltz-2, Chai-1 and Protenix: a low score usually means
  no close template. OpenFold3's pTM does not fall on its four novel targets.

## 4. Runtime, GPU memory and errors

All on one Tesla V100S 32 GB (CentraleSupélec MyDocker), 15 predictions per target.

| Model | Targets run | Total wall time | Median per target | Longest target | Peak GPU memory | Failed runs |
|---|---|---|---|---|---|---|
| AF3 | 165 | 8.1 h | 77 s | 594 s | 6.5 GB | 0 of 495 |
| Boltz-2 | 127 | 7.2 h | 161 s | 469 s | 6.2 GB | 0 of 381 |
| Chai-1 | 183 | 20.3 h | 332 s | 2,655 s | 13.4 GB | 0 of 549 |
| Protenix | 63 | 3.5 h | 148 s | 451 s | 10.1 GB | 0 of 63 |
| OpenFold3 | 63 | 2.0 h | 82 s | 294 s | 6.5 GB | 0 of 63 |

**On the same targets:**

| Model | 118 shared: total | median per target | 63 shared: total | median per target |
|---|---|---|---|---|
| AF3 | 6.6 h | 149 s | 4.0 h | 159 s |
| Boltz-2 | 6.8 h | 161 s | 3.8 h | 164 s |
| Chai-1 | 13.6 h | 332 s | 7.7 h | 333 s |
| Protenix | – | – | 3.5 h | 148 s |
| OpenFold3 | – | – | 2.0 h | 82 s |

- **Why they differ:**
  - **AF3** runs one process for all targets and reuses its compilation, so time rises with
    length in steps.
  - **Boltz-2 and Chai-1** make one call per seed, and each call reloads the model.
  - **Chai-1** time and memory jump at 256 and 384 nt instead of growing with length, which fits
    padding every input to a fixed size: a 20-nt RNA costs as much as a 250-nt one. That makes
    it about twice as slow as the others.
  - **Protenix and OpenFold3** make one call per target for all three seeds.
- **Memory:** no model needed more than 13.4 GB, so a 16 GB GPU would run this whole set.
- **Errors:** all 1,551 runs succeeded, with no out-of-memory errors or timeouts. Every workflow
  resumes after the 2-hour session limit. Two reruns on 2026-12-11 first stopped before any
  prediction because a model environment was missing or broken (AF3, Boltz-2); the model reports
  describe them.

## 5. Probing data (supplementary)

16 targets have icSHAPE or SHAPE-MaP data ([report](../../supplementary/icshape/icshape_results.md)).
The AUC measures how well reactivity separates the nucleotides a structure leaves unpaired from
those it pairs; the crystal is the reference.

| Model | Comparisons with a native | Within 0.02 of the native | Lower by more than 0.05 | Higher by more than 0.05 |
|---|---|---|---|---|
| AF3 | 18 (11 targets) | 12 | 3 | 1 |
| Boltz-2 | 16 (10 targets) | 11 | 1 | 1 |
| Chai-1 | 25 (14 targets) | 5 | 9 | 2 |
| Protenix | 4 (2 targets) | 4 | 0 | 0 |
| OpenFold3 | 4 (2 targets) | 4 | 0 | 0 |

Protenix and OpenFold3 are judged on only two of the 16 (SARS-CoV-2 SL5 and E. coli tRNA-Leu).
The clearest misses are AF3 on Zika xrRNA1 in cells (0.59 against 0.83) and Chai-1 on the three
human mascRNAs. The only clear gains over the crystal are AF3 and Boltz-2 on HIV RRE stem-loop II
and Chai-1 on Zika stem-loop A.

## Caveats

1. **Different target sets.** Only the 118 and 63 shared targets compare like with like, and the
   63 come in 45 clusters with several families of variants.
2. **Protenix and OpenFold3 have four novel targets each,** so nothing can be said about how they
   handle new folds.
3. **Release-date rule.** Targets count by PDB release date, the date every model's training data
   is cut at. This was decided on 2026-12-11 and added 15 targets for AF3, 9 for Boltz-2, 16 for
   Chai-1 and 46 for Protenix and OpenFold3 (`docs/protocol_changelog.md`). The dataset split
   (MVP, reference, grey) still uses the deposition date.
4. **Similarity is not training-set size.** `max_tm` measures the closest earlier structure. A
   later model has also seen more structures overall, which `max_tm` does not capture.
5. **Single-sequence mode.** No model used MSAs or templates. AF3's published RNA results use
   MSAs, so its numbers here may be a lower bound. Boltz-2 uses no MSA for RNA anyway.
6. **Homomers were predicted as one chain.** Several short targets are one strand of a duplex
   and cannot be right alone. They mostly fall in the novel groups.
7. **Runtime depends on the hardware and the workflow:** a V100S without bfloat16 or the fast
   kernels, and one call per seed for Boltz-2 and Chai-1. A newer GPU or a single call per
   target would change the ranking of costs.
8. **Correlation, not proof of memorisation.** Well-studied families may also simply be easier
   to fold. Few predictions beat the nearest earlier structure (5–21 per model), which is the
   closest this design gets to separating the two.

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/comparison/summary.tsv` | One row per model: judged targets, accuracy, similarity groups, confidence, runtime, GPU memory, errors |
| `results/comparison/pairwise.tsv` | Every pair of models on their shared targets: medians, right folds, paired Wilcoxon, bootstrap interval of the paired difference |
| `results/comparison/robustness_results.md` and its tables, figures | similarity curves, lDDT, breakdowns, date-rule and resolution sensitivity, case studies |
| `results/comparison/shared_targets.tsv` | TM of every model on the 63 targets new to all five |
| `results/comparison/*.png` | The two figures above |
| `results/<model>/<model>_results.md` | The full report of each model |

```
python evaluation/compare_models.py        # after each model's score, model_analysis and base_pairs
```

The base-pair, confidence, equal-similarity and same-target runtime numbers above were computed
from `results/<model>/scores.tsv`, `base_pairs.tsv` and the run logs.


<!-- BEGIN EteRNAliTy statistical supplement -->

[Sequence clustering and statistical associations](../statistical_analysis/statistical_results.md)

## 7. Total runtime and peak GPU memory

![Full-run wall time and maximum GPU memory on a Tesla V100S](figures/runtime_peak_vram.png)

Line length shows total wall time. Height shows the maximum GPU memory reported at any point in that framework's run. A horizontal segment does not imply constant memory usage. AF3 and OpenFold3 both peaked at 6.5 GB, so the shorter segment is dashed.

Chai-1 had the highest recorded peak (13.4 GB) and longest total runtime (20.3 h for 183 targets). Boltz-2 had the lowest peak (6.2 GB). The 16 GB line is a reference. Runs used a 32 GB Tesla V100S and covered different numbers of targets.

**Statistics.** Descriptive run summaries only. No time-resolved memory measurements or inferential tests are shown.

## 8. Runtime on the same 63 targets

![Total wall time for all five frameworks on identical targets](figures/runtime_shared_63.png)

All frameworks generated 15 predictions per target on the same Tesla V100S. Bars show total hours in descending order. Chai-1 took 7.7 h, AF3 4.0 h, Boltz-2 3.8 h, Protenix 3.5 h and OpenFold3 2.0 h.

**Statistics.** Descriptive totals only. Shared targets make the workloads more comparable than in Figure 7. Startup, compilation and seed handling differed between workflows, so timings apply to this setup.

## 9. Paired comparisons of folding accuracy

![Median TM-scores and paired Wilcoxon comparisons in the two cohorts](figures/wilcoxon_tm_scores.png)

**A.** Across 118 shared targets, Boltz-2 had the highest median TM-score (0.43), followed by AF3 (0.37) and Chai-1 (0.32).

**B.** Across 63 targets, Protenix had the highest median (0.49), followed by Boltz-2 (0.39), OpenFold3 (0.36), AF3 (0.33) and Chai-1 (0.33). Equal rounded medians do not establish equal performance.

**Statistical tests.** Bars summarise medians. Paired Wilcoxon signed-rank tests use the differences between predictions for the same target. The following values come from the benchmark report. The plot applies no additional correction. Three stars denote reported p < 0.001.

| Targets | Comparison | First model wins | Reported p |
|---:|---|---:|---:|
| 118 | Boltz-2 vs AF3 | 83 | 2 × 10⁻⁸ |
| 118 | Boltz-2 vs Chai-1 | 102 | 5 × 10⁻¹⁵ |
| 118 | AF3 vs Chai-1 | 72 | 9 × 10⁻⁴ |
| 63 | Protenix vs each of the other four | 46–57 | 4 × 10⁻¹⁰ to 8 × 10⁻⁶ |
| 63 | OpenFold3 vs Chai-1 | 43 | 8 × 10⁻⁴ |
| 164 | AF3 vs Chai-1, extended comparison | 101 | 5 × 10⁻⁵ |

The report supplied a range for the four Protenix comparisons. Individual values cannot be assigned from that range. The 164-target comparison uses a larger pair-specific cohort. An absent bracket does not establish equivalence. Closely related targets may reduce the effective sample size.

<!-- END EteRNAliTy statistical supplement -->
