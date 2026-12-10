# Protenix on post-cutoff RNA

*Brief 1 · 17 targets (MVP deposited on or after 2025-06-30) · Protenix v1.0 model with the
2025-06-30 weights (`protenix_base_20250630_v1.0.0`), run with the `protenix` 2.0.0 Python
package · no MSA, no templates · 2026-12-04*

**Short answer:**
- **Accuracy:** Protenix gets the overall fold right (TM-score ≥ 0.45) for **9 of 17** targets
  (median TM 0.48).
- **Similarity:** its best predictions are the targets closest to something it could have
  trained on (ρ = 0.57). It gets 4 of 6 seen targets right (median TM 0.61), 5 of 10 related
  ones (0.43) and none of the 1 novel target.
- **New folds: one target only.** 9VSN, a 23-nt IRES internal-loop duplex, is the only target
  that resembles nothing released before Protenix's cutoff. Protenix gets it wrong (TM 0.18,
  pTM 0.38). A single target is a major limitation: this set cannot show how Protenix handles
  RNA folds it has not seen.
- **Base pairs:** Protenix gets most of the secondary structure right, even on wrong folds
  (median INF 0.82 for canonical pairs, against 0.96 on right ones). Non-canonical
  pairs are mostly missed (median INF 0.32).
- **Nearest earlier structure:** Protenix's prediction is closer to the native than the most
  similar earlier structure for **4 of 17** targets, which are two independent RNAs.
- **Confidence:** pTM tracks accuracy (ρ = 0.88), and every target with pTM < 0.5 has the wrong
  fold. But 3 of the 12 targets with pTM ≥ 0.5 are wrong too.
- **Cost:** 59 min for 17 targets on one V100S (median 144 s per target, mostly start-up), peak
  GPU memory 8.3 GB, 0 failed runs.

## How Protenix was judged

Protenix is judged only on targets deposited after its training cutoff (2025-06-30), so on RNAs
it cannot have trained on (Option A, `docs/protocol_changelog.md`). That leaves 17 of the 118
MVP targets.

| Quantity | Meaning | How |
|---|---|---|
| **Top-ranked prediction** | Protenix runs with 3 random starting points (seeds 1, 2, 3) and produces 5 structures for each, so 15 candidates per target. We keep the one Protenix itself ranks first; the native is never used to choose | Protenix's ranking score |
| **Accuracy (TM-score)** | How alike the prediction and the experimental structure are, from 0 to 1 (1 = identical). **Right fold** means TM ≥ 0.45 | US-align `-mol RNA -TMscore 1`, residues matched by position, normalised by the native |
| **`max_tm`** | How similar the target is to anything Protenix could have trained on: the best TM-score between the target and every RNA chain released before 2025-06-30 | US-align against one chain per 90% sequence cluster of those chains, `python -m rnadata model-similarity` |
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
| Median TM-score | 0.48 |
| Right fold (TM ≥ 0.45) | 9 of 17 (53%) |
| Closer to the native than the nearest earlier structure | 4 of 17 |
| Base pairs, median INF | 0.88 canonical · 0.32 non-canonical · 0.71 all |
| Spearman ρ, `max_tm` vs TM | 0.57 (p = 0.02) |
| Spearman ρ, `max_seqid` vs TM | 0.39 (p = 0.12) |
| Spearman ρ, length vs TM | −0.09 (p = 0.72) |
| Spearman ρ, pTM vs TM | 0.88 |
| Spearman ρ, pLDDT vs TM | 0.40 |
| Runtime | 59 min for 17 targets × 3 seeds × 5 samples; median 144 s per target |
| Peak GPU memory | 8.3 GB (442 nt) |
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

![Protenix TM-score by similarity group](figures/protenix_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 1 | 0.18 | 0 | 0.38 |
| related | 10 | 0.43 | 5 | 0.62 |
| seen | 6 | 0.61 | 4 | 0.55 |

The median rises from novel to related to seen. With one novel target, though, no test between
groups is meaningful. One value per 90% cluster gives the same picture:
- 6 of 11 clusters right;
- the seen clusters have medians of 0.51–0.93;
- the novel cluster scores 0.18.

Length does not explain the results (ρ = −0.09): Protenix gets 7 of the 12 targets under 100 nt
right and 2 of the 5 of 200 nt or more.

**The 0.70 boundary.** Moving our own related/seen threshold to 0.65 gives exactly the same
groups. At 0.75 only 2 seen targets remain, too few to compare.

**Sequence identity.** Accuracy follows `max_seqid` less than `max_tm` (ρ = 0.39, p = 0.12,
against 0.57).

**Per target:**
- **Right:**
  - the Azoarcus pre-tRNA intron (9X6B, TM 0.92);
  - the Tetrahymena-scaffolded SicX sRNA (9X21, TM 0.93);
  - the three RhoBAST aptamers (TM 0.66–0.79);
  - two of the four c-di-GMP-II riboswitches (TM 0.57–0.66);
  - a pre-miR-6074 loop in complex with amiloride (23KA, TM 0.61);
  - the dopamine aptamer DGR-1B (12CJ, TM 0.48).
- **Wrong:**
  - the other two riboswitch structures, both the A9G/U55C variant (TM 0.41–0.44, RMSD 23–25 Å),
    which are near-copies of 3Q3Z (`max_tm` 0.74–0.75);
  - the two RNase P conformers (TM 0.22–0.29);
  - the CboIStron group I intron (9XRD, TM 0.22);
  - the dopamine aptamer DGR-1A (12CI, TM 0.38);
  - the two short duplexes (23JY, 9VSN; TM 0.18–0.25).

## 3. Is Protenix closer to the native than the nearest earlier structure?

![Protenix TM-score against max_tm](figures/protenix_vs_nearest_structure.png)

Sometimes. Protenix's prediction is closer to the native than the nearest earlier structure for
4 of 17 targets: the three RhoBAST structures and the Azoarcus intron (9X6B, TM 0.92 vs
`max_tm` 0.83). The three RhoBAST structures are one RNA, so this is really two independent
cases. On the other 13 targets the median shortfall is 0.20 TM.

## 4. Does Protenix know when it is guessing?

![Protenix confidence against accuracy](figures/protenix_confidence.png)

- **pTM tracks accuracy well:** ρ = 0.88. All 5 targets with pTM < 0.5 have the wrong fold.
  For a single chain, Protenix's ranking score is 0.2 × pTM, so the top-ranked sample is
  simply the one with the highest pTM.
- **Over-confident sometimes:** 3 of the 12 targets with pTM ≥ 0.5 have the wrong fold
  (median pTM 0.55 over all targets):
  - the two variant riboswitches (pTM 0.51);
  - DGR-1A (pTM 0.65).
- **pLDDT is less useful** (ρ = 0.40). The two wrong short duplexes have pLDDT 84–90.

## 5. Are the base pairs right?

TM-score judges the whole 3D fold. INF asks a simpler question: does the prediction pair the same
nucleotides as the native? Canonical pairs (Watson–Crick and G–U) make up the secondary structure;
non-canonical pairs mostly hold the 3D fold together.

| Group | Targets | INF, all pairs | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 1 | 0.00 | 0.00 | 0.00 |
| related | 10 | 0.71 | 0.86 | 0.38 |
| seen | 6 | 0.76 | 0.91 | 0.33 |

- **Secondary structure is mostly right:** median canonical INF 0.88. On the 9 right folds it
  is 0.96; on the 8 wrong ones it is still 0.82, and 5 of those 8 have canonical
  INF ≥ 0.7. A wrong fold usually has the right helices, arranged wrongly in space.
- **Non-canonical pairs are where it fails:** median INF 0.32, 0.55 on right folds and
  0.16 on wrong ones. Both kinds track the TM-score (Spearman ρ = 0.92 for canonical pairs,
  0.71 for non-canonical ones).
- **Single strands of a duplex:** 23JY and 9VSN (22–23 nt) have no base pair within the chain, since
  they pair with a second strand. Any pair predicted for them counts as wrong, so their INF is 0.

## 6. Workflow, runtime, GPU memory and errors

**Workflow** (`models/protenix/`, run with `bash models/run.sh protenix` on CentraleSupélec
MyDocker, Tesla V100S 32 GB):
- **Setup:** `models/setup.sh protenix` installs the `protenix` 2.0.0 package in its own venv
  (the inference code; the model itself is v1.0). It downloads the
  `protenix_base_20250630_v1.0.0` checkpoint and the CCD/cluster data files to
  `$WEIGHTS/protenix`, then checks that PyTorch runs a calculation on the GPU.
- **Inputs:** one JSON per target: the SEQRES sequence as one RNA chain, with no protein or RNA
  MSA and no templates.
- **One call per target:** each call runs seeds 1, 2 and 3 with 5 samples each, so 15
  predictions per target.
- **Top model:** `rnadata model-collect` keeps the top-ranked of the 15 predictions in
  `models/<target>.cif.gz`.
- **V100 settings:** fp32 (no bfloat16), plain PyTorch triangle kernels, and the PyTorch layer
  norm (`LAYERNORM_TYPE=torch`).
- **Logging:** the start, end and exit code of each call, GPU memory sampled every 0.5 s, and
  each call's log, collected in `protenix_runs.tsv`.

**Runtime and memory:**

![Protenix runtime by target length](figures/protenix_runtime.png)

| Length | Targets | Median wall time | Longest | Median peak memory | Highest peak |
|---|---|---|---|---|---|
| 20–40 nt | 3 | 139 s | 140 s | 3,298 MiB | 3,298 MiB |
| 41–80 nt | 8 | 144 s | 307 s | 3,368 MiB | 3,396 MiB |
| 81–150 nt | 1 | 148 s | 148 s | 3,376 MiB | 3,376 MiB |
| 151–300 nt | 1 | 184 s | 184 s | 4,206 MiB | 4,206 MiB |
| 301–500 nt | 4 | 372 s | 403 s | 7,624 MiB | 8,332 MiB |

- **Total:** the 17 targets took **59 min** of wall time.
- **Fixed cost:** up to ~150 nt a call takes about 140 s whatever the length. Each call
  reloads the model and data files, so this time is mostly start-up, not prediction. The 307 s
  for 22MW was the first call of its job, before the files were cached.
- **Memory:** it peaked at **8.3 GB** (9XRD, 442 nt), a quarter of the card.

**Errors:**
- **Final runs:** all 17 targets succeeded on the first attempt, with no out-of-memory errors
  or timeouts.
- **Problem fixed during setup:** the first smoke test failed twice on 22MW. Protenix's default
  layer norm compiles a CUDA extension at start-up, and that compilation failed on MyDocker.
  Setting `LAYERNORM_TYPE=torch` fixed it. The failed job is not in `protenix_runs.tsv`, which
  keeps each target's first successful job.

## Caveats

1. **17 targets is a small set.** There are 11 independent clusters and one novel target, so
   the group medians are descriptive only.
2. **Deposition-date rule.** Targets count as new to Protenix only if deposited on or after
   2025-06-30. Using the release date instead would give 63 targets; the group has not yet
   decided which rule to use. Some of the 46 extra targets may have been in Protenix's
   training data, since they were deposited before its cutoff.
3. **Homomers were predicted as one chain.** 23JY and 9VSN are one strand of a duplex, and they
   cannot be right alone.
4. **Single-sequence mode.** Protenix ran without an MSA, so these numbers are a lower bound.
5. **`max_seqid` misses distant sequence relatives.** It counts only significant local
   alignments (E-value ≤ 0.01), so the same RNA from another species can score 0 although its
   structure is a near-copy. The four c-di-GMP-II riboswitch structures from *H. halodurans*
   (22MT, 22MW, 22MX, 22MZ) have `max_seqid` 0 but `max_tm` 0.73–0.75 against 3Q3Z, the same
   riboswitch class from *C. acetobutylicum*. It is computed with our own aligner, because
   MMseqs2's nucleotide output was unreliable (`docs/protocol_changelog.md`).

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/protenix/scores.tsv` | One row per target: TM, RMSD, right fold, beats nearest, ranking score, pTM, pLDDT, `max_seqid`, `max_tm`, `max_tm_ref`, similarity group |
| `results/protenix/base_pairs.tsv` | One row per target: base pairs in the native and the prediction, pairs shared, INF (all, canonical, non-canonical) |
| `results/protenix/protenix_runs.tsv` | One row per target: wall time, peak GPU memory, exit code, attempt, job |
| `results/protenix/versions.txt` | Package and weights |
| `results/protenix/predictions.tsv`, `models/` | Top-ranked prediction per target (seed, sample, scores; `.cif.gz`) |
| `results/protenix/figures/*.png` | The five figures above |

```
bash models/run.sh protenix                 # on MyDocker; collects into results/protenix/
python -m rnadata model-similarity --models protenix
python -m rnadata score protenix
python evaluation/model_analysis.py protenix
python evaluation/base_pairs.py protenix          # needs: pip install rnapolis
```
