# OpenFold3 on post-cutoff RNA

*Brief 1 · 17 targets (MVP deposited on or after 2025-06-30) · OpenFold3 0.5.1 with the
OpenBind-0 weights (`of3-ob-2025-06-30-174k.pt`, training cutoff 2025-06-30) · no MSA, no
templates · 2026-12-04*

**Short answer:**
- **Accuracy:** OpenFold3 gets the overall fold right (TM-score ≥ 0.45) for **7 of 17**
  targets (median TM 0.30).
- **Similarity:** the seen targets score highest (median TM 0.44, 3 of 6 right), but the trend
  with similarity is weak (ρ = 0.33, not significant), because length cuts across it.
- **Length matters more than similarity:** OpenFold3 gets 7 of the 12 targets under 100 nt
  right and none of the 5 targets of 200 nt or more (TM 0.15–0.30), including two near-copies
  of earlier structures (ρ = −0.57 with length).
- **New folds: one target only.** 9VSN, a 23-nt IRES internal-loop duplex, is the only target
  that resembles nothing released before OpenFold3's cutoff. OpenFold3 gets it wrong (TM 0.19,
  pTM 0.43). A single target is a major limitation: this set cannot show how OpenFold3 handles
  RNA folds it has not seen.
- **Base pairs:** on right folds OpenFold3 recovers the secondary structure (median INF
  0.98 for canonical pairs); on wrong folds it loses much of it too (0.62).
  Non-canonical pairs are mostly missed (median INF 0.15).
- **Nearest earlier structure:** OpenFold3's prediction is closer to the native than the most
  similar earlier structure for **3 of 17** targets, which are one RNA.
- **Confidence:** pTM tracks accuracy (ρ = 0.86), and every target with pTM < 0.5 has the wrong
  fold. But 5 of the 12 targets with pTM ≥ 0.5 are wrong too.
- **Cost:** 32 min for 17 targets on one V100S (median 71 s per target, mostly start-up), peak
  GPU memory 5.5 GB, 0 failed runs.

## How OpenFold3 was judged

OpenFold3 is judged only on targets deposited after its training cutoff (2025-06-30), so on
RNAs it cannot have trained on (Option A, `docs/protocol_changelog.md`). That leaves 17 of the
118 MVP targets.

| Quantity | Meaning | How |
|---|---|---|
| **Top-ranked prediction** | OpenFold3 runs with 3 random starting points (seeds 1, 2, 3) and produces 5 structures for each, so 15 candidates per target. We keep the one OpenFold3 itself ranks first; the native is never used to choose | OpenFold3's `sample_ranking_score` |
| **Accuracy (TM-score)** | How alike the prediction and the experimental structure are, from 0 to 1 (1 = identical). **Right fold** means TM ≥ 0.45 | US-align `-mol RNA -TMscore 1`, residues matched by position, normalised by the native |
| **`max_tm`** | How similar the target is to anything OpenFold3 could have trained on: the best TM-score between the target and every RNA chain released before 2025-06-30 | US-align against one chain per 90% sequence cluster of those chains, `python -m rnadata model-similarity` |
| **`max_seqid`** | The sequence counterpart of `max_tm`: the share of the target's nucleotides that are identical in its best significant alignment to an RNA released before 2025-06-30 (0 = no significant alignment) | Local alignment against every distinct earlier sequence, E-value ≤ 0.01 (`src/rnadata/seqident.py`) |
| **Similarity group** | **novel** `max_tm` < 0.45 (no earlier structure with the same fold) · **related** 0.45–0.70 · **seen** ≥ 0.70 (a near-copy exists) | 0.45 is the usual "same RNA fold" threshold (RNA-align); 0.70 is our own cutoff for near-copies |
| **Base-pair accuracy (INF)** | Whether the prediction pairs the same nucleotides as the native, from 0 to 1: the geometric mean of the share of predicted pairs that are real and the share of real pairs that are predicted. **Canonical** = Watson–Crick and G–U pairs (the secondary structure); **non-canonical** = the other pairs, mostly tertiary contacts | Base pairs annotated with RNApolis (Leontis–Westhof classes), matched by residue number and class; predicted pairs on residues the native does not resolve are ignored (`evaluation/base_pairs.py`) |

`max_tm` is also a baseline: it is the score a predictor would get by copying the closest
earlier structure, if it knew which one to pick (section 3).

## At a glance

| Quantity | Result |
|---|---|
| Targets judged | 17 (11 clusters at 90% identity) |
| Similarity groups (`max_tm` at 2025-06-30) | 1 novel · 10 related · 6 seen |
| Median TM-score | 0.30 |
| Right fold (TM ≥ 0.45) | 7 of 17 (41%) |
| Closer to the native than the nearest earlier structure | 3 of 17 |
| Base pairs, median INF | 0.71 canonical · 0.15 non-canonical · 0.48 all |
| Spearman ρ, `max_tm` vs TM | 0.33 (p = 0.19) |
| Spearman ρ, `max_seqid` vs TM | −0.13 (p = 0.61) |
| Spearman ρ, length vs TM | −0.57 (p = 0.02) |
| Spearman ρ, pTM vs TM | 0.86 |
| Spearman ρ, pLDDT vs TM | 0.72 |
| Runtime | 32 min for 17 targets × 3 seeds × 5 samples; median 71 s per target |
| Peak GPU memory | 5.5 GB (442 nt) |
| Failed runs | 0 of 17 |

## 1. How new are the targets?

![Distribution of max_tm](figures/max_tm_distribution.png)

A recent cutoff leaves few targets and few of them new. Only one target, 9VSN (a 23-nt IRES
internal-loop duplex), has no earlier structure with the same fold. The others are related to
(10) or near-copies of (6) structures released before mid-2025. Several targets are variants of
the same RNA:
- four c-di-GMP-II riboswitch structures (22MT, 22MW, 22MX, 22MZ);
- three RhoBAST aptamer structures (9X9N, 9XAN, 9XAQ);
- two *Geobacillus* RNase P RNA conformers (9ZGP, 9ZGQ).

**Sequence and structure.** `max_seqid` is the sequence counterpart of `max_tm`. On this small
set the two agree poorly (ρ = 0.25). Most related targets have a sequence relative (8 of 10,
median `max_seqid` 0.68), while 4 of the 6 seen targets, the c-di-GMP-II riboswitches, have
none (caveat 5).

## 2. Accuracy by similarity group

![OpenFold3 TM-score by similarity group](figures/openfold3_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 1 | 0.19 | 0 | 0.43 |
| related | 10 | 0.22 | 4 | 0.55 |
| seen | 6 | 0.44 | 3 | 0.63 |

The seen group scores highest, but the trend with similarity is weak (ρ = 0.33), because length
cuts across it:

| Length | Targets | Median TM | Right fold |
|---|---|---|---|
| under 100 nt | 12 | 0.52 | 7 |
| 200 nt or more | 5 | 0.17 | 0 |

There are no targets between 100 and 200 nt. One value per 90% cluster gives 3 of 11 clusters
right: the pre-miR-6074 loop, RhoBAST and the c-di-GMP-II riboswitch.

**The 0.70 boundary.** Moving our own related/seen threshold to 0.65 gives exactly the same
groups. At 0.75 only 2 seen targets remain, too few to compare.

**Sequence identity.** Accuracy does not follow `max_seqid` (ρ = −0.13, p = 0.61), and only
weakly `max_tm` (0.33).

**Per target:**
- **Right:**
  - the three RhoBAST aptamers (TM 0.61–0.70);
  - three of the four c-di-GMP-II riboswitches (TM 0.48–0.63), including both A9G/U55C
    variants;
  - the pre-miR-6074 loop in complex with amiloride (23KA, TM 0.62).
- **Wrong:**
  - **the two long near-copies:** the Azoarcus pre-tRNA intron (9X6B, TM 0.30, `max_tm` 0.83)
    and the Tetrahymena-scaffolded SicX sRNA (9X21, TM 0.24, `max_tm` 0.95);
  - the other long targets: the two RNase P conformers (TM 0.15–0.17) and the CboIStron
    group I intron (9XRD, TM 0.16);
  - both dopamine aptamers (12CI, 12CJ; TM 0.20–0.21, RMSD 21–23 Å);
  - the fourth riboswitch structure (22MT, TM 0.40);
  - the two short duplexes (23JY, 9VSN; TM 0.19–0.23).

## 3. Is OpenFold3 closer to the native than the nearest earlier structure?

![OpenFold3 TM-score against max_tm](figures/openfold3_vs_nearest_structure.png)

Rarely. OpenFold3's prediction is closer to the native than the nearest earlier structure for
3 of 17 targets: the three RhoBAST structures. They are one RNA, so this is really a single
case. On the other 14 targets the median shortfall is 0.32 TM. It is largest for the long
near-copies (9X6B and 9X21, 0.53 and 0.71 TM below the nearest earlier structure).

## 4. Does OpenFold3 know when it is guessing?

![OpenFold3 confidence against accuracy](figures/openfold3_confidence.png)

- **pTM tracks accuracy well:** ρ = 0.86. All 5 targets with pTM < 0.5 have the wrong fold.
- **Over-confident often:** 5 of the 12 targets with pTM ≥ 0.5 have the wrong fold (median pTM
  0.58 over all targets):
  - DGR-1B (12CJ, pTM 0.58);
  - riboswitch 22MT (pTM 0.69);
  - the two long near-copies, 9X6B and 9X21 (pTM 0.52–0.53);
  - RNase P conformer 9ZGQ (pTM 0.52).
- **pLDDT is informative** (ρ = 0.72). It drops below 60 on all five long targets.

## 5. Are the base pairs right?

TM-score judges the whole 3D fold. INF asks a simpler question: does the prediction pair the same
nucleotides as the native? Canonical pairs (Watson–Crick and G–U) make up the secondary structure;
non-canonical pairs mostly hold the 3D fold together.

| Group | Targets | INF, all pairs | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 1 | 0.00 | 0.00 | 0.00 |
| related | 10 | 0.47 | 0.68 | 0.12 |
| seen | 6 | 0.75 | 0.90 | 0.22 |

- **Secondary structure is only partly right:** median canonical INF 0.71. On the 7 right folds
  it is 0.98. On the 10 wrong ones it is 0.62, and only 2 of them reach 0.7 (22MT, INF 0.96, and
  12CJ, 0.71).
  The five long wrong targets (201–442 nt) all sit at 0.59–0.63: OpenFold3 misses part of the
  helices as well as their arrangement.
- **Non-canonical pairs are where it fails most:** median INF 0.15, 0.27 on right folds and
  0.09 on wrong ones. Both kinds track the TM-score (Spearman ρ = 0.80 for canonical pairs,
  0.73 for non-canonical ones).
- **Single strands of a duplex:** 23JY and 9VSN (22–23 nt) have no base pair within the chain, since
  they pair with a second strand. Any pair predicted for them counts as wrong, so their INF is 0.

## 6. Workflow, runtime, GPU memory and errors

**Workflow** (`models/openfold3/`, run with `bash models/run.sh openfold3` on CentraleSupélec
MyDocker, Tesla V100S 32 GB):
- **Setup:** `models/setup.sh openfold3` installs the `openfold3` 0.5.1 package in its own venv
  and downloads the OpenBind-0 weights to `$WEIGHTS/openfold3`. It then checks that PyTorch
  runs a calculation on the GPU, and reinstalls PyTorch if it cannot (see Errors).
- **Inputs:** one JSON query per target: the SEQRES sequence as one RNA chain. There are no
  MSA paths and the MSA server is off, so OpenFold3 uses a query-only MSA. There are no
  templates.
- **One call per target:** each call runs seeds 1, 2 and 3 (set in `runner.yml`) with 5
  samples each, so 15 predictions per target.
- **Top model:** `rnadata model-collect` keeps the top-ranked of the 15 by OpenFold3's
  `sample_ranking_score`, in `models/<target>.cif.gz`.
- **V100 settings:** the `low_mem` preset (cards under 40 GB) and the Triton triangle kernels
  turned off (they need a newer GPU).
- **Logging:** the start, end and exit code of each call, GPU memory sampled every 0.5 s, and
  each call's log, collected in `openfold3_runs.tsv`.

**Runtime and memory:**

![OpenFold3 runtime by target length](figures/openfold3_runtime.png)

| Length | Targets | Median wall time | Longest | Median peak memory | Highest peak |
|---|---|---|---|---|---|
| 20–40 nt | 3 | 68 s | 69 s | 1,858 MiB | 1,900 MiB |
| 41–80 nt | 8 | 71 s | 85 s | 1,980 MiB | 1,980 MiB |
| 81–150 nt | 1 | 69 s | 69 s | 1,980 MiB | 1,980 MiB |
| 151–300 nt | 1 | 126 s | 126 s | 2,298 MiB | 2,298 MiB |
| 301–500 nt | 4 | 241 s | 263 s | 4,982 MiB | 5,522 MiB |

- **Total:** the 17 targets took **32 min** of wall time.
- **Fixed cost:** up to ~150 nt a call takes about 70 s whatever the length. Each call reloads
  the model, so this time is mostly start-up, not prediction.
- **Memory:** it peaked at **5.5 GB** (9XRD, 442 nt), a sixth of the card.

**Errors:**
- **Final runs:** all 17 targets succeeded on the first attempt, with no out-of-memory errors
  or timeouts.
- **Problems fixed during setup** (the failed jobs are not in `openfold3_runs.tsv`, which
  keeps each target's first successful job):
  1. **Disk space:** the first install stopped with "No space left on device". The uv download
     cache was on the 48 GB /home disk. Caches now go to /tmp, and setup checks for free space
     before installing.
  2. **Input format:** the first smoke test failed on all 3 targets, both attempts. OpenFold3
     0.5.1 rejects unknown fields in a chain, and the input had a `use_msas` field. Removing it
     fixed the inputs; the MSA server stays off, so OpenFold3 still uses no MSA.
  3. **No V100 kernels:** the second smoke test failed with "CUDA error: no kernel image is
     available for execution on the device". The install had pulled PyTorch 2.15.0 built for
     CUDA 12.8 or newer, which has no kernels for the V100. That PyTorch version has no
     CUDA 12.6 build, so setup now installs the newest PyTorch built for CUDA 12.6, which does
     have them. The fix lives in `models/common.sh` and protects every model.

## Caveats

1. **17 targets is a small set.** There are 11 independent clusters, one novel target and
   five targets of 200 nt or more, so the group and length medians are descriptive only.
2. **Deposition-date rule.** Targets count as new to OpenFold3 only if deposited on or after
   2025-06-30. Using the release date instead would give 63 targets; the group has not yet
   decided which rule to use. Some of the 46 extra targets may have been in OpenFold3's
   training data, since they were deposited before its cutoff.
3. **Homomers were predicted as one chain.** 23JY and 9VSN are one strand of a duplex, and they
   cannot be right alone.
4. **Single-sequence mode.** OpenFold3 ran without an MSA, so these numbers are a lower bound.
5. **`max_seqid` misses distant sequence relatives.** It counts only significant local
   alignments (E-value ≤ 0.01), so the same RNA from another species can score 0 although its
   structure is a near-copy. The four c-di-GMP-II riboswitch structures from *H. halodurans*
   (22MT, 22MW, 22MX, 22MZ) have `max_seqid` 0 but `max_tm` 0.73–0.75 against 3Q3Z, the same
   riboswitch class from *C. acetobutylicum*. It is computed with our own aligner, because
   MMseqs2's nucleotide output was unreliable (`docs/protocol_changelog.md`).
6. **Reproducibility: an older PyTorch than OpenFold3 installs by default.** OpenFold3 ran on
   the newest PyTorch built for CUDA 12.6, not on the 2.15.0 its install chose (see Errors).
   With the same seeds, another PyTorch build can give slightly different samples. It is
   unlikely to change the TM-scores at the precision reported here. The exact version was not
   recorded for this run; setup now writes it to `versions.txt` (`torch=`).

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/openfold3/scores.tsv` | One row per target: TM, RMSD, right fold, beats nearest, ranking score, pTM, pLDDT, `max_seqid`, `max_tm`, `max_tm_ref`, similarity group |
| `results/openfold3/base_pairs.tsv` | One row per target: base pairs in the native and the prediction, pairs shared, INF (all, canonical, non-canonical) |
| `results/openfold3/openfold3_runs.tsv` | One row per target: wall time, peak GPU memory, exit code, attempt, job |
| `results/openfold3/versions.txt` | Package and weights |
| `results/openfold3/predictions.tsv`, `models/` | Top-ranked prediction per target (seed, sample, scores; `.cif.gz`) |
| `results/openfold3/figures/*.png` | The five figures above |

```
bash models/run.sh openfold3                # on MyDocker; collects into results/openfold3/
python -m rnadata model-similarity --models openfold3
python -m rnadata score openfold3
python evaluation/model_analysis.py openfold3
python evaluation/base_pairs.py openfold3          # needs: pip install rnapolis
```
