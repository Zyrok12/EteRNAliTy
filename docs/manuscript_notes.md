# Manuscript notes: what to write and which numbers to use

Everything here comes from the files in this repository (the source is named in each section), as of
2026-12-23. It is a working document for the written report (Introduction / Material and Methods /
Results / Conclusion / References), not part of the benchmark. Numbers marked "check" were typed from
a report, so confirm them against the table named next to them before they go into the text.

## 1. The story in six sentences

1. We asked how well five co-folding models (AlphaFold 3, Boltz-2, Chai-1, Protenix, OpenFold3)
   predict RNA structures released after their own training cutoffs, and how accuracy depends on
   similarity to structures they could have trained on.
2. Each model was run single-sequence (no MSA, no templates) on 184 RNA chains from the PDB, and
   judged only on the chains released on or after its own cutoff (165, 127, 183, 63 and 63 targets).
3. **Accuracy falls with structural similarity to earlier structures in every model.** For the three
   models with enough novel folds, only 2 of 137 targets with no earlier structure of the same fold
   are predicted correctly.
4. Sequence identity to an earlier chain explains much less than structural similarity does.
5. Models differ clearly (Protenix best, Boltz-2 best of the three older models, Chai-1 weakest);
   they get the helices right and the tertiary contacts mostly wrong, and their own confidence scores
   mean different things.
6. This is an association with similarity, not proof of memorisation: the training data are only
   partly documented, and well-studied families may also simply be easier to fold.

## 2. Suggested structure

| Section | What goes in it | Source |
|---|---|---|
| Introduction | Co-folding models claim RNA capability; AF3 for RNA is weaker than for proteins and benchmarks are exposed to training leakage; RNA3DB-style homology splits; the gap this fills: 2026 models, post-cutoff set, documented date semantics, both sequence and structural similarity | the brief's "closest prior work" |
| Material and Methods | §3 below | `README.md`, `config/dataset.yaml`, `docs/protocol_changelog.md`, `results/comparison/final_results.md` |
| Results | §4 below, in this order: dataset; accuracy by similarity (both axes); head-to-head; base pairs and lDDT; confidence; breakdowns; sensitivity checks; case studies; runtime | `results/comparison/` |
| Discussion / Conclusion | §5 (findings worth discussing) and §6 (limitations) | |
| References | §8 | |

## 3. Methods: facts to state

**Data (RCSB, stages 1–8 of `rnadata`, `results/flow_counts.tsv`).**
- 29,852 candidate RNA chains; filters: resolution ≤ 4 Å (NMR excluded, no resolution), length
  20–500 nt, at most 10% unknown residues, at least 70% of residues modelled, hybrids and chains
  that failed to parse removed; 18,258 chains remain after quality control.
- Date semantics: both the deposition date and the release date are kept for every entry. The
  dataset split uses the deposition date: **test** 3,620 chains deposited on or after 2023-06-01,
  **reference** 13,849 chains before it, **grey** 789 (deposited before, released after).
- Sequence clusters (MMseqs2, 100/90/80% identity) and Rfam family labels (Infernal `cmscan`
  against Rfam 15.1; family types from the Rfam API, release 15.2).
- **Targets:** single RNA chains (monomers and homomers, from SEQRES). **118 MVP targets** (68
  monomers, 50 homomers) deposited on or after 2023-06-01, frozen on 2026-11-28; **66 extended
  targets** deposited earlier but released on or after a model's cutoff. 184 targets in 126
  clusters at 90% identity; length 21–495 nt (median 76); 131 X-ray, 53 cryo-EM.

**Judging rule (Option A, release-date rule).** A model is judged only on targets released on or
after its own training cutoff. Its similarity is measured against chains released before that
cutoff. Every cutoff is a PDB release date.

| Model | Version | Cutoff | Judged |
|---|---|---|---|
| AlphaFold 3 | v3.0.5 | 2021-09-30 | 165 |
| Boltz-2 | `boltz` 2.2.1 | 2023-06-01 | 127 |
| Chai-1 | `chai_lab` 0.6.1 | 2021-01-12 | 183 |
| Protenix | `protenix_base_20250630_v1.0.0` (protenix 2.0.0) | 2025-06-30 | 63 |
| OpenFold3 | 0.5.1, OpenBind-0 weights | 2025-06-30 | 63 |

**Prediction.** Single RNA chain from SEQRES, no MSA, no templates, seeds 1, 2 and 3, 5 samples per
seed (15 candidates). The model's own top-ranked candidate is kept; the native is never used to
choose. One NVIDIA Tesla V100S 32 GB (CentraleSupélec MyDocker). 1,551 runs, none failed. Boltz-2
runs without an RNA MSA by design; AF3's published RNA results use MSAs, so its numbers here are
probably a lower bound.

**Metrics.**
- TM-score: US-align, `-mol RNA -TMscore 1`, residues matched by position, normalised by the native.
  **Right fold = TM > 0.45** (strictly greater).
- RMSD (US-align), INF (RNApolis, Leontis–Westhof classes; canonical = cWW A-U, G-C, G-U), lDDT
  (our implementation of the all-atom definition, 15 Å, thresholds 0.5/1/2/4 Å, tested; RNAdvisor was
  not used), a heavy-atom clash proxy (pairs closer than 2.2 Å, residues 2 or more apart).
- Similarity: `max_tm` = best US-align TM-score against one chain per 90% cluster of the earlier
  chains (it is also the "copy the nearest structure" baseline); `max_seqid` = best MMseqs2-aligned
  identity. Groups: **novel** `max_tm` ≤ 0.45, **related** 0.45–0.70, **seen** ≥ 0.70 (0.70 is our
  own convention; moving it to 0.65 or 0.75 does not change the conclusion).
- Statistics: paired Wilcoxon; percentile bootstrap intervals that resample 90% sequence clusters
  (5,000 resamples, seed 1) because near-identical targets are not independent; Mann–Whitney and
  Kruskal–Wallis for the breakdowns (exploratory, no multiple-testing correction); linear model
  `TM ~ max_tm + model` for comparisons at equal similarity.

**Reproducibility.** `environment.yml`, `pyproject.toml`, per-model `versions.txt`, run logs with
GPU, seeds and runtime, `docs/protocol_changelog.md` (every change after the freeze, with its
reason), 113 offline tests, `HOW_TO_RUN.md`. AF3 weights are not in the repository.

## 4. Results: numbers to use

### 4.1 Headline accuracy (each model on its own targets)
Source: `results/comparison/summary.tsv`, `final_results.md` §1.

| Model | Judged | Median TM | Right fold | novel | related | seen | beats nearest earlier structure | ρ(`max_tm`, TM) |
|---|---|---|---|---|---|---|---|---|
| AF3 | 165 | 0.37 | 56 (34%) | 1 of 48 | 25 of 70 | 30 of 47 | 16 | 0.64 |
| Boltz-2 | 127 | 0.42 | 57 (45%) | 0 of 35 | 34 of 61 | 23 of 31 | 21 | 0.67 |
| Chai-1 | 183 | 0.33 | 50 (27%) | 1 of 54 | 23 of 78 | 26 of 51 | 9 | 0.59 |
| Protenix | 63 | 0.49 | 37 (59%) | 0 of 4 | 20 of 31 | 17 of 28 | 15 | 0.40 |
| OpenFold3 | 63 | 0.36 | 24 (38%) | 0 of 4 | 11 of 31 | 13 of 28 | 5 | 0.18 |

- **Novel folds are almost never solved:** 2 of 137 (AF3 1 of 48, Chai-1 1 of 54, Boltz-2 0 of 35).
  The one borderline case in the case studies (9NAK_A, `max_tm` 0.44) contains a tRNA domain.
- Few predictions beat simply copying the nearest earlier structure (5–21 per model).
- Median TM and right-fold share, with 95% cluster-bootstrap intervals, per model and per group:
  `robustness_results.md` §5 of each model report, `breakdowns.tsv`.

### 4.2 Both similarity curves (the brief's main endpoint)
Source: `results/comparison/similarity_curves.tsv`, `similarity_curves.png`; each model report §5.

- **Structure axis:** median TM rises with `max_tm` for every model. AF3 0.22 (below 0.35) to 0.50
  (0.85 and above); Boltz-2 0.22 to 0.90; Chai-1 0.18 to 0.55. The extreme bins have non-overlapping
  intervals for the three older models.
- **Sequence axis:** weaker and non-monotone. Targets with no MMseqs2 hit are the lowest bin for AF3
  (0.30 [0.27–0.31]), Chai-1 (0.30 [0.24–0.32]) and Boltz-2 (0.34 [0.27–0.42], level with the next
  bin). Sequence identity adds nothing once `max_tm` is known (Boltz-2: `max_seqid` p = 0.6 in a joint
  model).
- **The brief's own primary set** (68 monomers deposited on or after 2023-06-01; AF3, Boltz-2,
  Chai-1; the same pre-2023-06-01 reference for all): Boltz-2 median TM 0.50 and 36 of 68 right,
  AF3 0.40 and 27, Chai-1 0.32 and 18; 0 of the 10 novel targets right for any of the three
  (`robustness_results.md` §8, `primary_set_*.tsv`).

### 4.3 Head-to-head
Source: `results/comparison/pairwise.tsv`.

- **118 targets shared by AF3, Boltz-2, Chai-1:** Boltz-2 (median 0.43, 54 right) > AF3 (0.37, 40) >
  Chai-1 (0.32, 24). Boltz-2 beats AF3 on 83 of 118 (Wilcoxon p = 2 × 10⁻⁸) and Chai-1 on 102 (5 × 10⁻¹⁵);
  AF3 beats Chai-1 on 72 (p = 9 × 10⁻⁴). The gaps hold at equal `max_tm`: Boltz-2 +0.071 TM over AF3
  (p = 2 × 10⁻⁴), Chai-1 −0.042 (p = 0.03). Mean paired differences with bootstrap intervals:
  `robustness_results.md` §2.
- **63 targets new to all five:** Protenix 0.49 (37 right) > Boltz-2 0.39 (23) > OpenFold3 0.36 (24)
  > AF3 0.33 (18) > Chai-1 0.33 (13). Protenix beats each of the others on 46–57 of 63 targets
  (p = 4 × 10⁻¹⁰ to 8 × 10⁻⁶). At equal `max_tm` Protenix is still +0.09 TM over AF3 (p = 0.003);
  Chai-1 (−0.04, p = 0.19) and OpenFold3 (−0.03, p = 0.40) are not distinguishable from AF3. AF3 vs
  OpenFold3 (−0.027 [−0.097, 0.048]) and Boltz-2 vs OpenFold3 (+0.042 [−0.029, 0.118]) are not
  separated: both intervals include 0.
- **Caveat that must be stated:** Protenix and OpenFold3 were trained to 2025-06-30, so their
  targets have closer earlier structures (median `max_tm` 0.66 against 0.53–0.56) and only 4 of 63
  are novel to them.

### 4.4 Secondary structure and local geometry
Source: `final_results.md` §2, `base_pairs.tsv`, `lddt.tsv`.

| Model | INF canonical | INF non-canonical | INF all | lDDT (all atoms) | lDDT right folds | lDDT wrong folds |
|---|---|---|---|---|---|---|
| AF3 | 0.89 | 0.22 | 0.70 | 0.65 | 0.76 | 0.60 |
| Boltz-2 | 0.93 | 0.22 | 0.74 | 0.70 | 0.80 | 0.63 |
| Chai-1 | 0.88 | 0.12 | 0.67 | 0.63 | 0.78 | 0.56 |
| Protenix | 0.92 | 0.31 | 0.75 | 0.74 | 0.82 | 0.56 |
| OpenFold3 | 0.88 | 0.16 | 0.65 | 0.68 | 0.79 | 0.48 |

- **Helices mostly right even on wrong folds** (canonical INF 0.72–0.87 on wrong folds); tertiary
  contacts mostly missed (non-canonical INF 0.06–0.16 on wrong folds, 0.32–0.52 on right ones).
- ρ(lDDT, TM) = 0.71–0.82. lDDT changes less across similarity groups than TM does, because a model
  keeps local helices of an RNA it has not seen.

### 4.5 Confidence
Source: `final_results.md` §3.

- pTM ranks predictions well in every model (ρ 0.81–0.85; OpenFold3 0.63), but its meaning differs:
  AF3 is under-confident (44 of 56 right folds have pTM < 0.5, none of its 12 targets with pTM ≥ 0.5 is
  wrong); Chai-1 is over-confident (62 of 112 targets with pTM ≥ 0.5 are wrong; pTM ≥ 0.7 is the
  useful cut: 23 of 25 right).
- Low pTM goes with novelty in AF3, Boltz-2, Chai-1 and Protenix.

### 4.6 Breakdowns (exploratory)
Source: `robustness_results.md` §4, `breakdowns.tsv`, `factor_tests.tsv`.

- **Rfam type** is associated with TM for every model (Kruskal–Wallis p = 0.002–0.036). Ribozymes
  (RNase P, hammerhead) are never right (0 of 4–5); tRNAs are easiest; riboswitches differ most between
  models (Boltz-2 11 of 22 right, Chai-1 1 of 22).
- **By family:** raiA and RNase P are wrong for every model (TM ≤ 0.25); group II intron D1–D4 is right
  for every model (Boltz-2 0.98); group I introns split the models (Protenix 0.59 … Chai-1 0.20).
- **Length:** associated with TM for four models, but not as a monotone decline. 20–40 nt is the
  lowest bin for AF3 and Boltz-2; Chai-1 is worst at 151–300 nt (3 of 21 right); Boltz-2 is best at
  301–500 nt (12 of 21 right); OpenFold3 loses canonical helices on wrong folds of 200 nt or more
  (INF 0.65 against 0.89 under 100 nt).
- **Pseudoknots** (two crossing canonical helices; 46–67% of targets by model; 3% up to 40 nt and 96% above
  300 nt in AF3's set): lower TM for Chai-1 (0.30 against 0.38, p = 0.003) and OpenFold3 (0.33 against 0.46,
  p = 0.042) only, and confounded with length. Predictions contain a pseudoknot for 83–100% of the
  targets whose native has one.
- **Context/method:** monomers beat homomers for Boltz-2 (p = 0.006); Chai-1 and OpenFold3 are
  worse on cryo-EM than X-ray (p = 0.009, 0.004), but the cryo-EM targets are the long ones
  (median 264 nt against 58).

### 4.7 Sensitivity analyses
Source: `robustness_results.md` §5–6.

- **Deposition vs release rule:** for AF3, Boltz-2 and Chai-1, dropping the 15, 9 and 16 targets
  deposited before the cutoff but released after it changes the median TM by at most 0.01 and the
  right-fold share by less than 2.5 points. For Protenix and OpenFold3 the deposition rule leaves
  only 17 of 63 targets (46 were deposited before 2025-06-30).
- **Resolution filter** (≤ 2.5 / 3.0 / 3.5 / 4.0 Å): no conclusion changes; three models score
  higher at the strictest filter, with overlapping intervals, and ≤ 3 Å against > 3 Å is not
  significant for any model.
- **Threshold choices:** related/seen boundary at 0.65 or 0.75, one value per cluster, monomers only,
  OLS with length and homomer terms: the trend is unchanged (each model report §1).

### 4.8 Clashes, cost and probing data
- **Clash proxy** (`clash.tsv`, §9): every model clashes far more than the native (90–98% of
  predictions have at least one clash, against 22% of natives); Chai-1 most (median 25.5 per 1,000
  atoms on the 63 shared targets), Protenix and AF3 least (6.0, 8.1); wrong folds 1.6–2.7 times
  higher than right folds. This is a heavy-atom proxy, not MolProbity.
- **Cost** (`final_results.md` §4): wall time 2.0 h (OpenFold3, 63 targets), 3.5 h (Protenix),
  7.2 h (Boltz-2, 127), 8.1 h (AF3, 165), 20.3 h (Chai-1, 183); peak GPU memory 6.2–13.4 GB. On the
  same 63 targets: OpenFold3 2.0 h, Protenix 3.5 h, Boltz-2 3.8 h, AF3 4.0 h, Chai-1 7.7 h.
  Chai-1 pads inputs to fixed sizes, which explains its cost. V100S, no bfloat16, so the ranking of
  costs would change on newer hardware.
- **Chemical probing** (`supplementary/icshape/icshape_results.md`): on 16 targets with icSHAPE or
  SHAPE-MaP data, AF3, Boltz-2, Protenix and OpenFold3 mostly reproduce the crystal's agreement with
  the data (12 of 18, 11 of 16, 4 of 4, 4 of 4 within 0.02 AUC); Chai-1 less often (5 of 25). No model
  fits the data consistently better than the crystal.

### 4.9 Case studies
Source: `case_studies.png`, `robustness_results.md` §7. Five targets chosen by rule, TM of
AF3 / Boltz-2 / Chai-1 / Protenix / OpenFold3:

| Case | Target | Result |
|---|---|---|
| easy | 9QU7_A (396 nt group II intron) | 0.68 / 0.98 / 0.96 / 0.98 / 0.98 |
| hard | 9E75_A (165 nt raiA) | 0.15 / 0.19 / 0.18 / 0.20 / 0.18 |
| split | 9X21_A (381 nt Tetrahymena ribozyme scaffold) | 0.39 / 0.90 / 0.24 / 0.93 / 0.24 |
| novel | 9NAK_A (168 nt, tRNA domain, `max_tm` 0.44) | 0.52 / 0.42 / 0.37 / 0.72 / 0.52 |
| pseudoknot | 9G4J_A (334 nt group II intron) | 0.64 / 0.79 / 0.72 / 0.77 / 0.76 |

## 5. Findings worth a paragraph in the discussion

1. **The pattern is the same in five different models:** low similarity means low accuracy, and
   novel folds are almost never solved. This is the robust result.
2. **Structure beats sequence as the explanatory axis.** Distant relatives with no sequence hit still
   help (four c-di-GMP-II riboswitches have `max_seqid` 0 but `max_tm` 0.73–0.75).
3. **A good score on an unseen RNA is often a known fold in disguise:** only 5–21 predictions per
   model beat copying the nearest earlier structure.
4. **Right helices, wrong 3D:** most wrong folds still recover most canonical pairs, so secondary
   structure is not the bottleneck; tertiary contacts are.
5. **Models fail on the same families** (raiA, RNase P, hammerhead) and disagree on others (group I
   introns, riboswitches), so ensemble or consensus arguments are possible but untested here.
6. **Confidence scores are not interchangeable:** a pTM of 0.5 means very different things in AF3
   and Chai-1.
7. **The cutoff rule matters mostly for the newest models:** the older three are insensitive to
   deposition against release date; Protenix and OpenFold3 would have 17 targets under the
   deposition rule.
8. **Cost is not tied to accuracy:** OpenFold3 is the cheapest and Protenix the most accurate on the
   63 targets, and Chai-1 is the most expensive and weakest.

## 6. Limitations to state

- Different models are judged on different target sets; only the 118 and 63 shared targets compare
  like with like, and the 63 come in 45 clusters with families of variants.
- Protenix and OpenFold3 have only 4 novel targets each, so nothing is said about their novel folds.
- Single-sequence mode only; AF3's MSA condition and Protenix's RNA MSA were not run (and Boltz-2 has
  none for RNA).
- Homomers were predicted as one chain; several short targets are one strand of a duplex.
- `max_tm` measures the closest earlier structure, not the total training set; training data,
  templates and other inputs are partly undocumented.
- Our lDDT and clash numbers are our own implementations; they were not cross-checked with
  RNAdvisor or MolProbity. The clash numbers are a heavy-atom proxy.
- The breakdown tests are exploratory (many tests, no correction) and the factors are confounded
  (pseudoknots, cryo-EM and length go together).
- Seed-to-seed variation was not analysed (only the top-ranked of 15 candidates is kept).
- No complexes, no CASP17 targets, no RNAPro.
- The reference-set boundary: similarity uses 90% cluster representatives for US-align.

## 7. Figures

Main-text candidates first (the claim each supports is named), then figures for a supplement. Every
figure is a PNG in `results/comparison/` unless stated; the script that draws it is named under it.
Regenerate the new ones with `python evaluation/manuscript_figures.py`.

### Main text

**Figure 1. Accuracy falls with structural similarity to earlier structures** (supports finding 1, §4.2).
Median TM-score in bins of `max_tm` (bottom row) and of sequence identity (top row), with 95%
cluster-bootstrap intervals; dashed line = right fold (TM > 0.45); hollow = fewer than 5 targets.
The bottom row rises for every model and the top row does not rise as clearly.

![Both similarity curves, all models](../results/comparison/similarity_curves.png)

*(`evaluation/robustness.py`. The three-group version, `comparison_by_group.png`, is the simpler
alternative for a first figure.)*

![Median TM by similarity group](../results/comparison/comparison_by_group.png)

**Figure 2. The brief's primary analysis** (§4.2): 68 monomers deposited on or after 2023-06-01, AF3,
Boltz-2 and Chai-1, similarity against structures before 2023-06-01 for all three.

![Primary set, both curves](../results/comparison/primary_set_curves.png)

**Figure 3. Models compared on the same targets** (§4.3). Top: every model on the 63 targets new to
all five (lines join one target; black ticks = medians). Bottom: paired mean TM differences with 95%
intervals; blue = the interval excludes 0.

![All models on the 63 shared targets](../results/comparison/comparison_shared.png)

![Paired differences](../results/comparison/fig_pairwise_differences.png)

*(`evaluation/compare_models.py`, `evaluation/manuscript_figures.py`.)*

**Figure 4. Right helices, wrong fold** (§4.4). Median and interquartile range of lDDT, canonical INF
and non-canonical INF for right and wrong folds. Wrong folds keep most helices (canonical INF 0.72–0.87)
and lose almost all tertiary contacts (non-canonical INF 0.06–0.16, against 0.32–0.52 for right folds).

![Local against global accuracy](../results/comparison/fig_local_vs_global.png)

**Figure 5. Is a good prediction just copying the nearest earlier structure?** (§5, finding 3). Each
dot is a target: x = TM-score of the closest earlier structure (the copy baseline), y = the model's TM.
Blue dots are above the diagonal (the model beats the copy): 21 of 127 for Boltz-2. One panel per model
in `results/<model>/figures/<model>_vs_nearest_structure.png`; Boltz-2 and Protenix (15 of 63, the most in
proportion) are the ones to show.

![Boltz-2 against the nearest earlier structure](../results/boltz2/figures/boltz2_vs_nearest_structure.png)

![Protenix against the nearest earlier structure](../results/protenix/figures/protenix_vs_nearest_structure.png)

**Figure 6. Confidence scores are not interchangeable** (§4.5). The model's pTM against the TM-score it
earned. AF3's pTM is below 0.5 for 44 of its 56 right folds; 62 of Chai-1's 133 wrong folds have a pTM of 0.5 or more.

![pTM against TM, all models](../results/comparison/fig_confidence.png)

**Figure 7. Case studies** (§4.9). Native (grey) and each model's prediction (blue) for five targets
chosen by rule: easy, hard, split (models disagree), novel (`max_tm` 0.44) and pseudoknot.

![Case studies](../results/comparison/case_studies.png)

### Supplement or second tier

**Breakdowns** (§4.6): median TM by RNA length and by Rfam type, per model. Riboswitches and group I/II
introns split the models; ribozymes (RNase P, hammerhead) are wrong for all; length is not monotone.

![TM by length and Rfam type](../results/comparison/fig_breakdowns.png)

**Clashes** (§4.8): heavy-atom clash proxy on the 63 shared targets, with the native structures.

![Clash proxy](../results/comparison/fig_clash.png)

**Cost against accuracy** (§4.8, finding 8): wall time and right folds on the 63 shared targets.

![Cost against accuracy](../results/comparison/fig_cost_accuracy.png)

**Per-model figures** in `results/<model>/figures/`: `<model>_by_similarity.png`,
`<model>_confidence.png`, `<model>_runtime.png` (time and GPU memory against length),
`<model>_similarity_curves.png`, `max_tm_distribution.png` (how similar the targets are to earlier
structures; useful for the dataset description). Chemical probing: `supplementary/icshape/figures/<PDB>.png`
(16 targets, reactivity against each model's pairing) and the table in
`supplementary/icshape/icshape_results.md`.

### Tables to reuse

| Use | File |
|---|---|
| Summary, one row per model | `results/comparison/summary.tsv` |
| Paired tests and bootstrap differences | `results/comparison/pairwise.tsv`, `primary_set_pairwise.tsv` |
| Curves, breakdowns, factor tests | `similarity_curves.tsv`, `breakdowns.tsv`, `factor_tests.tsv` |
| Clash and lDDT per target | `results/<model>/clash.tsv`, `lddt.tsv` |
| Targets used | `results/targets_mvp.tsv`, `results/targets_extended.tsv`, `results/comparison/shared_targets.tsv` |

## 8. Reference candidates

Checked against the brief or the code comments; verify every entry (authors, year, venue) before it
goes into the bibliography.

- Abramson et al. 2024, AlphaFold 3, *Nature*.
- Passaro et al. 2025, Boltz-2 (technical report / bioRxiv); Chai Discovery 2024, Chai-1 technical
  report (cutoff stated in its section 2.1).
- Protenix (ByteDance) technical report and repository; OpenFold3 / OpenBind-0 documentation.
- The benchmarks the brief names as closest prior work, and Szikszai et al. 2024, RNA3DB (take the
  exact entries from the brief).
- Zhang et al. 2022, US-align, *Nature Methods*; Steinegger and Söding 2017, MMseqs2; Nawrocki and
  Eddy 2013, Infernal 1.1; Rfam (release 15.1).
- Parisien et al. 2009 (INF); Mariani et al. 2013 (lDDT); the RNAdvisor paper (Bernard et al.,
  2024); Leontis and Westhof 2001 (base-pair classes, used through RNApolis).

## 9. Wording to keep

- Say "accuracy is associated with similarity", never "the models memorise".
- Say "right fold (TM > 0.45)", "new to the model" or "post-cutoff", and name the date rule.
- Say "single-sequence" for every result, and that AF3 is probably a lower bound.
- Quote medians with the cluster-bootstrap interval, and the number of targets.
