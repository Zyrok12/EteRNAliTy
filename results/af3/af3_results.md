# AlphaFold 3 on post-cutoff RNA

*Brief 1 · 150 targets (118 MVP + 32 extended) · AlphaFold 3 v3.0.5 (training cutoff
2021-09-30) · no MSA, no templates · 2026-12-04*

**Short answer:**
- **Accuracy:** AF3 gets the overall fold right (TM-score ≥ 0.45) for **52 of 150** targets
  (median TM 0.38).
- **Similarity:** accuracy rises steadily with similarity to the structures AF3 could have
  trained on (Spearman ρ = 0.62). It gets **27 of 42** seen targets right, 24 of 66 related ones
  and **1 of 42** novel ones. The trend holds with one value per sequence cluster, after
  accounting for length and homomers, and on monomers only.
- **Structure, not sequence:** what predicts AF3's accuracy is whether a similar fold existed
  before its cutoff. Sequence identity to earlier RNAs (`max_seqid`) adds nothing once that is
  known.
- **New folds:** the 42 novel targets give a clear picture: AF3 almost never folds an RNA that
  resembles nothing it was trained on (median TM 0.26).
- **Base pairs:** AF3 gets most of the secondary structure right even when the 3D fold
  is wrong (median INF 0.85 for canonical pairs on wrong folds, 0.97 on right ones).
  The non-canonical pairs that hold the fold together are mostly missed (median INF
  0.23; 0.00 for novel targets, 0.36 for seen ones).
- **Nearest earlier structure:** AF3's prediction is closer to the native than the most similar
  earlier structure for only **15 of 150** targets.
- **Confidence:** pTM tracks accuracy (ρ = 0.80), and no target with pTM ≥ 0.5 has the wrong
  fold. AF3 is often under-confident: 42 of its 52 right folds have pTM < 0.5.
- **Cost:** 7.8 h for 150 targets on one V100S (median 79 s per target), peak GPU memory
  6.5 GB, 0 failed runs.

## How AF3 was judged

AF3 is judged only on targets deposited after its training cutoff, so on RNAs it cannot have
trained on (Option A, `docs/protocol_changelog.md`). For AF3 that is the 118 MVP targets
(deposited on or after 2023-06-01) and 32 extended targets deposited between 2021-09-30 and
2023-06-01, selected with the same rules.

| Quantity | Meaning | How |
|---|---|---|
| **Top-ranked prediction** | AF3 runs 3 times per target with different random starting points (seeds 1, 2, 3) and produces 5 structures each time, so 15 candidates. We keep the one AF3 itself ranks first; the native is never used to choose | AF3's ranking score |
| **Accuracy (TM-score)** | How alike the prediction and the experimental structure are, from 0 to 1 (1 = identical). **Right fold** means TM ≥ 0.45 | US-align `-mol RNA -TMscore 1`, residues matched by position, normalised by the native |
| **`max_tm`** | How similar the target is to anything AF3 could have trained on: the best TM-score between the target and every RNA chain released before 2021-09-30 | US-align against one chain per 90% sequence cluster of those chains (2,146 structures), `python -m rnadata model-similarity` |
| **`max_seqid`** | The sequence counterpart of `max_tm`: the share of the target's nucleotides that are identical in its best significant alignment to an RNA released before 2021-09-30 (0 = no significant alignment) | Local alignment against every distinct earlier sequence, E-value ≤ 0.01 (`src/rnadata/seqident.py`) |
| **Similarity group** | **novel** `max_tm` < 0.45 (no earlier structure with the same fold) · **related** 0.45–0.70 · **seen** ≥ 0.70 (a near-copy exists) | 0.45 is the usual "same RNA fold" threshold (RNA-align); 0.70 is our own cutoff for near-copies |
| **Base-pair accuracy (INF)** | Whether the prediction pairs the same nucleotides as the native, from 0 to 1: the geometric mean of the share of predicted pairs that are real and the share of real pairs that are predicted. **Canonical** = Watson–Crick and G–U pairs (the secondary structure); **non-canonical** = the other pairs, mostly tertiary contacts | Base pairs annotated with RNApolis (Leontis–Westhof classes), matched by residue number and class; predicted pairs on residues the native does not resolve are ignored (`evaluation/base_pairs.py`) |

`max_tm` is also a baseline: it is the score a predictor would get by copying the closest
earlier structure, if it knew which one to pick (section 3).

## At a glance

| Quantity | Result |
|---|---|
| Targets judged | 150 (118 MVP in 81 clusters at 90% identity, 32 extended not yet clustered) |
| Similarity groups (`max_tm` at 2021-09-30) | 42 novel · 66 related · 42 seen |
| Median TM-score | 0.38 |
| Right fold (TM ≥ 0.45) | 52 of 150 (35%) |
| Closer to the native than the nearest earlier structure | 15 of 150 |
| Base pairs, median INF | 0.89 canonical · 0.23 non-canonical · 0.70 all |
| Spearman ρ, `max_tm` vs TM | 0.62 (p < 0.001) |
| Spearman ρ, `max_seqid` vs TM | 0.45 (p < 0.001) |
| Spearman ρ, length vs TM | 0.15 (p = 0.07) |
| Spearman ρ, pTM vs TM | 0.80 |
| Spearman ρ, pLDDT vs TM | 0.51 |
| Runtime | 7.8 h for 150 targets × 3 seeds × 5 samples; median 79 s per target |
| Peak GPU memory | 6.5 GB (400 nt) |
| Failed runs | 0 of 450 (150 targets × 3 seeds) |

## 1. How new are the targets?

![Distribution of max_tm](figures/max_tm_distribution.png)

Being deposited after the cutoff does not make a structure new. Of the 150 targets, 66 are
related to an earlier fold and 42 are near-copies of an earlier structure, such as the group
II introns (`max_tm` up to 0.998 against 4FAW, a 2012 crystal structure). Only 42 are
genuinely new folds. A date split alone would mix all three.

| Set | Targets | Median AF3 TM | Right fold | Median `max_tm` | novel / related / seen |
|---|---|---|---|---|---|
| MVP (deposited ≥ 2023-06-01) | 118 | 0.37 | 40 | 0.54 | 34 / 55 / 29 |
| extended (2021-09-30 to 2023-06-01) | 32 | 0.40 | 12 | 0.58 | 8 / 11 / 13 |

The extended targets behave like the MVP. They are a little more often seen, and AF3 does a
little better on them.

**Sequence and structure.** `max_seqid` is the sequence counterpart of `max_tm`. The two
agree only in part (ρ = 0.70). The seen targets are mostly near-copies by sequence too
(median 0.93; 25 of 42 at 90% or more). But 43 of the 108 related or seen targets share less
than 30% of their sequence with anything earlier: the fold was known, the sequence was not.
Most novel targets have no sequence relative either (37 of 42 have `max_seqid` 0).

## 2. Accuracy by similarity group

![AF3 TM-score by similarity group](figures/af3_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 42 | 0.26 | 1 (2%) | 0.29 |
| related | 66 | 0.41 | 24 (36%) | 0.36 |
| seen | 42 | 0.48 | 27 (64%) | 0.42 |

The novel and seen groups differ clearly (Mann–Whitney p = 5 × 10⁻¹²). The trend is not an
artefact of the obvious confounders:

- **Near-duplicate targets.** With one value per 90% sequence cluster (the 81 MVP clusters),
  the medians are 0.27, 0.41 and 0.52. The right-fold counts are 1 of 28, 15 of 35 and
  14 of 18.
- **Length and homomers.** The groups differ in both: the novel group is two-thirds
  homomers, and the seen group is longer. In a linear model of AF3 TM on `max_tm`, log
  length and homomer status, only `max_tm` matters (coefficient 0.55, p = 1 × 10⁻¹⁴).
  Length has p = 0.09 and homomer status p = 0.82.
- **Monomers only.** The pattern holds: medians 0.26 → 0.40 → 0.49, with 0 of 15, 13 of 39
  and 23 of 33 right folds.
- **The 0.70 boundary.** Our own threshold between related and seen does not drive the
  result. At 0.65 the seen group still scores higher than the related one (median TM 0.47 against
  0.41, Mann–Whitney p = 0.01), and at 0.75 the gap is wider (0.50 against 0.41, p = 2 × 10⁻⁴).
- **Sequence identity.** Accuracy also rises with `max_seqid` (ρ = 0.45), but less than with
  `max_tm` (0.62). With both in one linear model, only `max_tm` matters (p = 3 × 10⁻⁸;
  `max_seqid` p = 0.8). Among targets with a known fold, those without a sequence relative
  score lower (median TM 0.38 against 0.47), but their nearest folds are also less similar
  (median `max_tm` 0.55 against 0.71).

**Per target:**
- **Best:** tRNAs and sarcin–ricin loop fragments, which have many earlier structures.
- **Known fold, still wrong:** five Tetrahymena group I intron conformations have
  near-copies before the cutoff (`max_tm` 0.88–0.95) but score only TM 0.33–0.49.
- **Short homomers:** fluorescent aptamers and Beetroot dimers (35–84 nt) score TM 0.18–0.35.
- **Lowest score:** a 22-nt G-quadruplex (7SXP, TM 0.12, pTM 0.08).

## 3. Is AF3 closer to the native than the nearest earlier structure?

![AF3 TM-score against max_tm](figures/af3_vs_nearest_structure.png)

Rarely. For 135 of 150 targets, AF3's prediction is further from the native than the closest
earlier structure is. The median shortfall is 0.17 TM. Points below the diagonal sit lower
when `max_tm` is lower, so AF3 recovers part of what a template would give, not more.

- **Above the line (15 targets):**
  - six mascRNA/menRNA structures;
  - the glycine riboswitch (TM 0.86);
  - an RNA device;
  - three RNA scaffolds;
  - a ZTP riboswitch;
  - three tRNAs from the extended set (an antiterminator–tRNA construct and two allo-tRNAs,
    TM 0.65–0.84).

  These are compact, well-studied folds where AF3's prediction beats any single earlier
  structure.
- **Known fold, still wrong:** the four *Geobacillus* RNase P RNA conformers score TM
  0.14–0.18, even though a related RNase P structure from 2005 exists (`max_tm` 0.63–0.66).
- **New folds:**
  - The five raiA RNAs (`max_tm` 0.32–0.37) are among the worst predictions (TM 0.14–0.22).
  - The methyltransferase ribozyme 8ZAU (TM 0.30) is new to AF3: its near-copy, 7V9E, was
    released in March 2022. Against AF3's own references its `max_tm` is 0.40.

## 4. Does AF3 know when it is guessing?

![AF3 confidence against accuracy](figures/af3_confidence.png)

- **pTM tracks accuracy well:** ρ = 0.80, and none of the 10 targets with pTM ≥ 0.5 has the
  wrong fold.
- **pTM falls with novelty:** from a median of 0.42 for seen targets to 0.29 for novel ones.
  A low pTM on an RNA should be read as "probably no close template in the training data".
- **Under-confident often:** 42 of AF3's 52 right folds have pTM < 0.5 (median pTM 0.34 over
  all targets).
- **pLDDT is less useful** (ρ = 0.51).

## 5. Are the base pairs right?

TM-score judges the whole 3D fold. INF asks a simpler question: does the prediction pair the same
nucleotides as the native? Canonical pairs (Watson–Crick and G–U) make up the secondary structure;
non-canonical pairs mostly hold the 3D fold together.

| Group | Targets | INF, all pairs | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 42 | 0.55 | 0.81 | 0.00 |
| related | 66 | 0.70 | 0.90 | 0.25 |
| seen | 42 | 0.75 | 0.94 | 0.36 |

- **Secondary structure is mostly right:** median canonical INF 0.89. On the 52 right folds it
  is 0.97; on the 98 wrong ones it is still 0.85, and 72 of those 98 have canonical
  INF ≥ 0.7. A wrong fold usually has the right helices, arranged wrongly in space.
- **Non-canonical pairs are where it fails:** median INF 0.23, 0.50 on right folds and
  0.10 on wrong ones. They follow the TM-score more closely than canonical pairs do (Spearman
  ρ = 0.76, against 0.69).
- **Single strands of a duplex:** 23JY, 9VSN, 8TSV and 8VFS (22–27 nt) have no base pair within the chain, since
  they pair with a second strand. Any pair predicted for them counts as wrong, so their INF is 0.

## 6. Workflow, runtime, GPU memory and errors

**Workflow** (`models/af3/`, run on CentraleSupélec MyDocker, Tesla V100S 32 GB, 15 CPU cores,
2-hour sessions):
- **Setup:** `setup_af3.sh` installs AlphaFold 3 v3.0.5 with Python 3.12 via uv. The weights'
  SHA-256 is recorded in `results/af3/versions.txt`.
- **Inputs:** `rnadata af3-inputs` writes one JSON per target (MVP + extended), sorted by
  length: the SEQRES sequence as one RNA chain, with no MSA and no templates. JSONs for the
  MSA condition are also written but not run yet.
- **One call for all targets:** `run_af3.sbatch` (plain bash or SLURM) starts one AF3 process
  that works through the list, running seeds 1, 2 and 3 with 5 samples each (15 predictions per
  target), and reuses the JAX compilation cache. It skips targets that already have a
  prediction, so a run cut off by the 2-hour limit resumes where it stopped. A failed target
  is retried once.
- **Top model:** `rnadata af3-collect` keeps the top-ranked of the 15 predictions, with its
  confidence summary and all ranking scores, in `results/af3/single_seq/`.
- **V100 settings:** XLA flash attention plus an XLA flag needed on compute-capability-7.x
  GPUs, and unified memory for cards under 40 GB.
- **Logging:** start and end time and exit code per target, GPU memory sampled every 0.5 s
  (`scripts/gpu_monitor.sh`) and AF3's own log, collected in `af3_runs.tsv`.

**Runtime and memory:**

![AF3 runtime by target length](figures/af3_runtime.png)

| Length | Targets | Median wall time | Longest | Median peak memory | Highest peak |
|---|---|---|---|---|---|
| 20–40 nt | 22 | 67 s | 113 s | 2,142 MiB | 2,142 MiB |
| 41–80 nt | 58 | 73 s | 155 s | 2,142 MiB | 2,270 MiB |
| 81–150 nt | 23 | 156 s | 228 s | 2,142 MiB | 2,530 MiB |
| 151–300 nt | 21 | 263 s | 428 s | 2,530 MiB | 3,812 MiB |
| 301–500 nt | 26 | 543 s | 594 s | 3,682 MiB | 6,500 MiB |

- **Total:** the 150 targets took **7.8 h** of wall time, of which 4.1 h was GPU inference;
  the rest was featurisation and writing outputs. Time rises with length in steps, not
  smoothly.
- **Memory:** it peaked at **6.5 GB** (9QU7_A, 400 nt), a fifth of the card. That target was in
  the 3-target smoke test, where each target needed its own JAX compilation. Without it the
  highest is 3.8 GB, so a 16 GB GPU would be enough for this set.

**Errors:**
- **Final runs:** all **450 runs (150 × 3 seeds) succeeded** with exit code 0 on the first
  attempt, with no out-of-memory errors. The run took four jobs: the smoke test (3 targets),
  the main run (111), a restart after the session limit (4) and the extended targets (32).
- **Problems fixed while building the workflow:**
  1. AF3 refused to start on the V100 until XLA flash attention was set.
  2. The resume check missed finished targets, because AF3 v3.0.5 keeps the job name's case
     and adds a timestamp to repeated output folders.
  3. Copying the top predictions into `results/` was a manual step until `af3-collect` took it
     over (2026-12-04).
- **Open check:** the `t_featurise_s` column adds up to more than the wall time for long
  targets, so it may count featurisation twice. Use `wall_s` and `t_inference_s` until it
  is checked against a raw AF3 log.

## Caveats

1. **What changed with AF3's own cutoff.** The first version of this report (2026-11-29)
   measured `max_tm` against everything released before 2023-06-01. Against AF3's own
   references, 4 of the 118 MVP targets became novel:
   - 8ZAU, from seen;
   - a pre-miRNA loop, a GTP aptamer and an RNA scaffold, from related.

   No target moved the other way, and the conclusions did not change.
2. **Homomers were predicted as one chain.** Several short homomers are one strand of a
   duplex, which cannot be right alone. They sit mostly in the novel and related groups,
   but the monomer-only check gives the same trend.
3. **Single-sequence mode.** AF3 ran without an MSA. Its published RNA results use MSAs, so
   these numbers are a lower bound, and the MSA condition may narrow the novel/seen gap.
4. **`max_seqid` misses distant sequence relatives.** It counts only significant local
   alignments (E-value ≤ 0.01), so the same RNA from another species can score 0 although its
   structure is a near-copy. The four c-di-GMP-II riboswitch structures from *H. halodurans*
   (22MT, 22MW, 22MX, 22MZ) have `max_seqid` 0 but `max_tm` 0.73–0.75 against 3Q3Z, the same
   riboswitch class from *C. acetobutylicum*. It is computed with our own aligner, because
   MMseqs2's nucleotide output was unreliable (`docs/protocol_changelog.md`).
5. **Extended targets have no 90% cluster yet,** so the per-cluster check covers the MVP only.
6. **Correlation, not proof of memorisation.** Well-studied families such as riboswitches,
   tRNAs and introns may also simply be easier to fold. The comparison against the nearest
   earlier structure (section 3) is the closest this design gets to separating the two.

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/af3/scores.tsv` | One row per target: target set, length, context, 90% cluster, `new_to_model`, TM, RMSD, right fold, beats nearest, ranking score, pTM, pLDDT, `max_seqid`, `max_tm`, `max_tm_ref`, similarity group |
| `results/af3/base_pairs.tsv` | One row per target: base pairs in the native and the prediction, pairs shared, INF (all, canonical, non-canonical) |
| `results/af3/af3_runs.tsv` | One row per target and seed: timings, peak GPU memory, exit code, attempt, AF3 version, weights hash |
| `results/af3/versions.txt` | AF3 version and weights hash |
| `results/af3/single_seq/` | Top-ranked prediction per target, with its confidence summary and ranking scores |
| `results/af3/figures/*.png` | The five figures above |

```
python -m rnadata af3-collect "$AF3_OUT/single_seq/runs" --condition single_seq
python -m rnadata model-similarity --models af3
python -m rnadata score af3                  # add --rescore to rerun US-align on every target
python evaluation/model_analysis.py af3
python evaluation/base_pairs.py af3          # needs: pip install rnapolis
```
