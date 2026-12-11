# Five co-folding models on post-cutoff RNA: final results

*Brief 1 · AF3, Boltz-2, Chai-1, Protenix, OpenFold3 · 168 targets, each model judged only on
those deposited after its own training cutoff · single RNA chain, no MSA, no templates ·
one Tesla V100S · 2026-12-11*

**Short answer:**
- **Same pattern in every model:** accuracy depends on whether a similar fold existed before the
  model's cutoff. Across the three models with enough new folds, AF3, Boltz-2 and Chai-1, only
  2 of 122 novel targets get the right fold.
- **Best on the shared 118 targets:** Boltz-2 (median TM 0.43, 55 right folds), then AF3
  (0.37, 40), then Chai-1 (0.32, 24). Each gap is significant (paired Wilcoxon p < 0.001),
  and it holds at equal similarity to each model's own training data.
- **Best on the 17 newest targets:** Protenix (median TM 0.48, 9 of 17 right). It and OpenFold3
  have closer earlier structures there, but Protenix stays ahead of AF3 after accounting for
  that (+0.14 TM, p = 0.004). OpenFold3 scores like AF3 and Chai-1.
- **Secondary structure mostly right, tertiary contacts mostly missed:** median INF 0.71–0.93
  for canonical pairs, 0.11–0.32 for non-canonical ones.
- **Confidence ranks well but means different things:** pTM follows accuracy in every model
  (ρ 0.80–0.88), but AF3 is under-confident (42 of its 52 right folds have pTM < 0.5) and
  Chai-1 over-confident (56 of its 98 targets with pTM ≥ 0.5 are wrong).
- **Cost:** on the same 118 targets AF3 took 6.6 h, Boltz-2 6.8 h and Chai-1 13.6 h. Peak
  GPU memory ranged from 5.5 GB (OpenFold3) to 13.4 GB (Chai-1), so every model fits on a
  16 GB card for this set. None of the 1,339 runs failed.
- **Probing data:** AF3 and Boltz-2 reproduce the crystal's agreement with SHAPE data in most
  comparisons. Chai-1 less often. No model fits the data consistently better than the crystal.

## How the models were judged

Each model is judged only on RNAs released after its training cutoff (Option A,
`docs/protocol_changelog.md`). Similarity is measured against the structures released before
that same cutoff, so "novel" means new to that model.

| Model | Version and weights | Training cutoff | Targets judged | Ranks its 15 samples by |
|---|---|---|---|---|
| AF3 | AlphaFold 3 v3.0.5 | 2021-09-30 | 150 (118 MVP + 32 extended) | `ranking_score` |
| Boltz-2 | `boltz` 2.2.1 | 2023-06-01 | 118 MVP | `confidence_score` |
| Chai-1 | `chai_lab` 0.6.1 | 2021-01-12 | 167 (118 MVP + 49 extended) | `aggregate_score` (0.2 × pTM) |
| Protenix | `protenix_base_20250630_v1.0.0` | 2025-06-30 | 17 MVP | ranking score (0.2 × pTM) |
| OpenFold3 | OpenFold3 0.5.1, OpenBind-0 weights | 2025-06-30 | 17 MVP | `sample_ranking_score` |

The MVP targets were deposited on or after 2023-06-01. The extended targets are RNAs deposited
between a model's cutoff and 2023-06-01, selected with the same rules.

| Quantity | Meaning | How |
|---|---|---|
| **Top-ranked prediction** | Each model runs with seeds 1, 2 and 3 and produces 5 structures for each, so 15 candidates per target. We keep the one the model itself ranks first; the native is never used to choose | The model's own score (table above) |
| **Accuracy (TM-score)** | How alike the prediction and the experimental structure are, from 0 to 1 (1 = identical). **Right fold** means TM ≥ 0.45 | US-align `-mol RNA -TMscore 1`, residues matched by position, normalised by the native |
| **`max_tm`** | How similar the target is to anything the model could have trained on: the best TM-score between the target and every RNA chain released before the model's cutoff. It is also a baseline: the score a predictor would get by copying the closest earlier structure | US-align against one chain per 90% sequence cluster of those chains, `python -m rnadata model-similarity` |
| **`max_seqid`** | The sequence counterpart of `max_tm`: the share of the target's nucleotides identical in its best significant alignment to an earlier RNA (0 = no significant alignment) | Local alignment against every distinct earlier sequence, E-value ≤ 0.01 (`src/rnadata/seqident.py`) |
| **Similarity group** | **novel** `max_tm` < 0.45 (no earlier structure with the same fold) · **related** 0.45–0.70 · **seen** ≥ 0.70 (a near-copy exists) | 0.45 is the usual "same RNA fold" threshold (RNA-align); 0.70 is our own cutoff for near-copies |
| **90% cluster** | Targets whose sequences are at least 90% identical, counted once in the per-cluster checks | MMseqs2 (stage 6): 90% identity, 80% coverage |
| **Base-pair accuracy (INF)** | Whether the prediction pairs the same nucleotides as the native, from 0 to 1. **Canonical** = Watson–Crick and G–U pairs (the secondary structure); **non-canonical** = the other pairs, mostly tertiary contacts | RNApolis (Leontis–Westhof classes), matched by residue number and class; pairs on residues the native does not resolve are ignored (`evaluation/base_pairs.py`) |

- **Same settings for all:** single RNA chain from SEQRES, no MSA, no templates.
- **Like with like:** the models are judged on different target sets. The fair comparisons are
  the **118 MVP targets** new to AF3, Boltz-2 and Chai-1, and the **17 targets** new to all five.

## Each model in brief

- **AF3** ([report](../af3/af3_results.md)): 52 of 150 right folds (median TM 0.38). 27 of 42
  seen, 24 of 66 related, 1 of 42 novel. pTM is cautious: no target with pTM ≥ 0.5 is wrong, but
  most right folds sit below 0.5. 7.8 h, 6.5 GB.
- **Boltz-2** ([report](../boltz2/boltz2_results.md)): 55 of 118 right folds (median TM 0.43).
  23 of 30 seen (median TM 0.76), 32 of 58 related, 0 of 30 novel. The steepest gain from
  similarity of any model. 6.8 h, 6.2 GB.
- **Chai-1** ([report](../chai1/chai1_results.md)): 42 of 167 right folds (median TM 0.33).
  22 of 44 seen, 19 of 73 related, 1 of 50 novel. Fewest non-canonical pairs right (INF 0.11),
  and pTM runs high. Slowest, because every input is padded to a fixed size. 18.8 h, 13.4 GB.
- **Protenix** ([report](../protenix/protenix_results.md)): 9 of 17 right folds (median TM
  0.48). 4 of 6 seen, 5 of 10 related; only 1 novel target, which it gets wrong. 59 min, 8.3 GB.
- **OpenFold3** ([report](../openfold3/openfold3_results.md)): 7 of 17 right folds (median TM
  0.30). Length matters more than similarity: 7 of the 12 targets under 100 nt right, none of
  the 5 of 200 nt or more. 32 min, 5.5 GB.

## 1. Folding accuracy

**On each model's own judged targets** (different sets, so not directly comparable):

![Accuracy by similarity group](comparison_by_group.png)

| Model | Judged | Median TM | Right fold | Novel | Related | Seen | Beats nearest earlier structure | ρ(`max_tm`, TM) |
|---|---|---|---|---|---|---|---|---|
| AF3 | 150 | 0.38 | 52 (35%) | 1 of 42 | 24 of 66 | 27 of 42 | 15 | 0.62 |
| Boltz-2 | 118 | 0.43 | 55 (47%) | 0 of 30 | 32 of 58 | 23 of 30 | 19 | 0.68 |
| Chai-1 | 167 | 0.33 | 42 (25%) | 1 of 50 | 19 of 73 | 22 of 44 | 8 | 0.60 |
| Protenix | 17 | 0.48 | 9 (53%) | 0 of 1 | 5 of 10 | 4 of 6 | 4 | 0.57 |
| OpenFold3 | 17 | 0.30 | 7 (41%) | 0 of 1 | 4 of 10 | 3 of 6 | 3 | 0.33 |

**The 118 MVP targets new to AF3, Boltz-2 and Chai-1:**

| Model | Median TM | Right fold | Median `max_tm` | novel / related / seen |
|---|---|---|---|---|
| Boltz-2 | 0.43 | 55 | 0.54 | 30 / 58 / 30 |
| AF3 | 0.37 | 40 | 0.54 | 34 / 55 / 29 |
| Chai-1 | 0.32 | 24 | 0.53 | 35 / 56 / 27 |

- **Head to head:** Boltz-2 beats AF3 on 83 of the 118 targets and Chai-1 on 102 (paired
  Wilcoxon p < 0.001 for both). AF3 beats Chai-1 on 92 of the 149 targets they share
  (p = 2 × 10⁻⁴).
- **Not a matter of similarity:** the three are about equally similar to their own training
  data on these targets (median `max_tm` 0.53–0.54). With the target and `max_tm` held fixed,
  Boltz-2 scores 0.075 TM above AF3 (p = 3 × 10⁻⁶) and Chai-1 0.045 below (p = 0.005).

**The 17 targets new to all five** (deposited after 2025-06-30):

![All models on the 17 shared targets](comparison_shared.png)

| Model | Median TM | Right fold | Median `max_tm` | novel / related / seen |
|---|---|---|---|---|
| Protenix | 0.48 | 9 | 0.63 | 1 / 10 / 6 |
| Boltz-2 | 0.39 | 5 | 0.56 | 3 / 9 / 5 |
| AF3 | 0.31 | 3 | 0.55 | 3 / 9 / 5 |
| Chai-1 | 0.31 | 2 | 0.53 | 3 / 9 / 5 |
| OpenFold3 | 0.30 | 7 | 0.63 | 1 / 10 / 6 |

- **Protenix leads:** it beats each of the other four on 12 to 15 of the 17 targets
  (p = 0.0007–0.03).
- **But the 2025 models had more to learn from:** trained four years later, Protenix and
  OpenFold3 have closer earlier structures for these targets (median `max_tm` 0.63 against
  0.53–0.56). With the target and `max_tm` held fixed, Protenix still scores 0.14 TM above AF3
  (p = 0.004). Boltz-2 is +0.07 (p = 0.05), and Chai-1 and OpenFold3 are not distinguishable
  from AF3.
- **OpenFold3:** more right folds than its median suggests (7), because it does well on the
  short targets and badly on every long one.
- **Small set:** the 17 targets are mostly variants of a few RNAs (four c-di-GMP-II riboswitches,
  three RhoBAST aptamers, two dopamine aptamers, two pre-miR-6074 loops, two RNase P conformers),
  plus three group I or group II intron constructs and one duplex. Read it as a first look.

## 2. Base pairs

Median INF:

| Model | Own targets: canonical | non-canonical | all | 118 shared: canonical | non-canonical | 17 shared: canonical | non-canonical |
|---|---|---|---|---|---|---|---|
| AF3 | 0.89 | 0.23 | 0.70 | 0.89 | 0.21 | 0.75 | 0.06 |
| Boltz-2 | 0.93 | 0.21 | 0.75 | 0.93 | 0.21 | 0.91 | 0.21 |
| Chai-1 | 0.87 | 0.11 | 0.65 | 0.87 | 0.09 | 0.88 | 0.05 |
| Protenix | 0.88 | 0.32 | 0.71 | – | – | 0.88 | 0.32 |
| OpenFold3 | 0.71 | 0.15 | 0.48 | – | – | 0.71 | 0.15 |

- **Secondary structure:** every model except OpenFold3 recovers most canonical pairs, even on
  wrong 3D folds. A wrong fold usually has the right helices, arranged wrongly.
- **Tertiary contacts:** non-canonical pairs are mostly missed by all of them. Chai-1 gets the
  fewest; Protenix the most, on its 17 targets.
- **OpenFold3** also loses much of the secondary structure on its wrong folds (canonical INF
  0.62 there, against 0.98 on right ones).

## 3. Confidence

| Model | ρ(pTM, TM) | Median pTM | Targets with pTM ≥ 0.5 | of which right | Right folds with pTM < 0.5 |
|---|---|---|---|---|---|
| AF3 | 0.80 | 0.35 | 10 | 10 | 42 of 52 |
| Boltz-2 | 0.85 | 0.49 | 57 | 49 | 6 of 55 |
| Chai-1 | 0.81 | 0.54 | 98 | 42 | 0 of 42 |
| Protenix | 0.88 | 0.55 | 12 | 9 | 0 of 9 |
| OpenFold3 | 0.86 | 0.58 | 12 | 7 | 0 of 7 |

- **Every model knows which of its predictions are better:** pTM ranks them well (ρ 0.80–0.88).
- **The 0.5 threshold does not transfer:** AF3's pTM is low even when it is right, Chai-1's is
  high even when it is wrong. For Chai-1, pTM ≥ 0.7 is the useful cut (20 of 21 right).
- **Low pTM goes with novelty** in AF3, Boltz-2 and Chai-1: a low score usually means no close
  template. Protenix and OpenFold3 have too few novel targets to tell.

## 4. Runtime, GPU memory and errors

All on one Tesla V100S 32 GB (CentraleSupélec MyDocker), 15 predictions per target.

| Model | Targets run | Total wall time | Median per target | Longest target | Peak GPU memory | Failed runs |
|---|---|---|---|---|---|---|
| AF3 | 150 | 7.8 h | 79 s | 594 s | 6.5 GB | 0 of 450 |
| Boltz-2 | 118 | 6.8 h | 161 s | 469 s | 6.2 GB | 0 of 354 |
| Chai-1 | 167 | 18.8 h | 332 s | 2,655 s | 13.4 GB | 0 of 501 |
| Protenix | 17 | 59 min | 144 s | 403 s | 8.3 GB | 0 of 17 |
| OpenFold3 | 17 | 32 min | 71 s | 263 s | 5.5 GB | 0 of 17 |

**On the same targets:**

| Model | 118 shared: total | median per target | 17 shared: total | median per target |
|---|---|---|---|---|
| AF3 | 6.6 h | 149 s | 1.0 h | 149 s |
| Boltz-2 | 6.8 h | 161 s | 1.0 h | 158 s |
| Chai-1 | 13.6 h | 332 s | 2.1 h | 332 s |
| Protenix | – | – | 59 min | 144 s |
| OpenFold3 | – | – | 32 min | 71 s |

- **Why they differ:**
  - **AF3** runs one process for all targets and reuses its compilation, so time rises with
    length in steps.
  - **Boltz-2 and Chai-1** make one call per seed, and each call reloads the model.
  - **Chai-1** time and memory jump at 256 and 384 nt instead of growing with length, which fits
    padding every input to a fixed size: a 20-nt RNA costs as much as a 250-nt one. That makes
    it about twice as slow as the others.
  - **Protenix and OpenFold3** make one call per target for all three seeds.
- **Memory:** no model needed more than 13.4 GB, so a 16 GB GPU would run this whole set.
- **Errors:** all 1,339 runs succeeded on the first attempt, with no out-of-memory errors or
  timeouts. Every workflow resumes after the 2-hour session limit.

## 5. Probing data (supplementary)

16 targets have icSHAPE or SHAPE-MaP data ([report](../../supplementary/icshape/icshape_results.md)).
The AUC measures how well reactivity separates the nucleotides a structure leaves unpaired from
those it pairs; the crystal is the reference.

| Model | Comparisons with a native | Within 0.02 of the native | Lower by more than 0.05 | Higher by more than 0.05 |
|---|---|---|---|---|
| AF3 | 16 (10 targets) | 10 | 3 | 1 |
| Boltz-2 | 14 (9 targets) | 10 | 1 | 1 |
| Chai-1 | 25 (14 targets) | 5 | 9 | 2 |

Protenix and OpenFold3 are judged on none of the 16. The clearest misses are AF3 on Zika xrRNA1
in cells (0.59 against 0.83) and Chai-1 on the three human mascRNAs. The only clear gains over
the crystal are AF3 and Boltz-2 on HIV RRE stem-loop II and Chai-1 on Zika stem-loop A.

## Caveats

1. **Different target sets.** Only the 118 and 17 shared targets compare like with like, and
   the 17 are few and clustered in a few families.
2. **Protenix and OpenFold3 have one novel target each,** so nothing can be said about how they
   handle new folds.
3. **Similarity is not training-set size.** `max_tm` measures the closest earlier structure. A
   later model has also seen more structures overall, which `max_tm` does not capture.
4. **Single-sequence mode.** No model used MSAs or templates. AF3's published RNA results use
   MSAs, so its numbers here may be a lower bound. Boltz-2 uses no MSA for RNA anyway.
5. **Homomers were predicted as one chain.** Several short targets are one strand of a duplex
   and cannot be right alone. They mostly fall in the novel groups.
6. **Runtime depends on the hardware and the workflow:** a V100S without bfloat16 or the fast
   kernels, and one call per seed for Boltz-2 and Chai-1. A newer GPU or a single call per
   target would change the ranking of costs.
7. **Correlation, not proof of memorisation.** Well-studied families may also simply be easier
   to fold. Few predictions beat the nearest earlier structure (3–19 per model), which is the
   closest this design gets to separating the two.

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/comparison/summary.tsv` | One row per model: judged targets, accuracy, similarity groups, confidence, runtime, GPU memory, errors |
| `results/comparison/pairwise.tsv` | Every pair of models on their shared targets: medians, right folds, paired Wilcoxon |
| `results/comparison/shared_targets.tsv` | TM of every model on the 17 targets new to all five |
| `results/comparison/*.png` | The two figures above |
| `results/<model>/<model>_results.md` | The full report of each model |

```
python evaluation/compare_models.py        # after each model's score, model_analysis and base_pairs
```

The base-pair, confidence, equal-similarity and same-target runtime numbers above were computed
from `results/<model>/scores.tsv`, `base_pairs.tsv` and the run logs.
