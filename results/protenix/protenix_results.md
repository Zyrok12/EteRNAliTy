# Protenix on post-cutoff RNA

*Brief 1 · 17 targets (MVP deposited on or after 2025-06-30) · Protenix v1.0 model with the
2025-06-30 weights (`protenix_base_20250630_v1.0.0`), run with the `protenix` 2.0.0 Python package ·
no MSA, no templates · 2026-12-04*

**Short answer:**
- **Accuracy:** Protenix gets the overall fold right (TM-score ≥ 0.45) for **9 of 17** targets
  (median TM 0.48).
- **Similarity:** its best predictions are again the targets closest to something it could
  have trained on.
- **New folds: one target, and Protenix does worse than AF3 on it.** Only 9VSN, a 23-nt IRES
  internal-loop duplex, resembles nothing released before Protenix's cutoff. Protenix scores
  TM 0.18 on it, against AF3's 0.20, and is more confident than AF3 (pTM 0.38 vs 0.21). Both
  models get it wrong. A single target is a major limitation: this set cannot show how
  Protenix handles RNA folds it has not seen.
- **The same 17 targets: Protenix scores higher than AF3 on 15** (median TM 0.48 vs 0.31,
  9 vs 3 right folds). The difference follows training data. Protenix's training data runs
  four years later (to 2025-06-30, against AF3's 2021-09-30). The gap is largest on the seen
  targets (median 0.61 vs 0.37), next on related (0.43 vs 0.31), and absent on the one novel
  target.
- **Confidence:** pTM tracks accuracy, but Protenix is confident and wrong more often than AF3.
  Three of its predictions with pTM ≥ 0.5 have the wrong fold; AF3 had none in 150 targets.
- **Small set:** 17 targets in 11 sequence clusters, so group medians are descriptive only.

Protenix is judged only on targets deposited on or after its training cutoff (2025-06-30), and
its similarity (`max_tm`) is measured against RNA chains released before that date (Option A,
`docs/protocol_changelog.md`). Scoring, groups and figures are the same as in
`results/af3/af3_results.md`.

## At a glance

| Quantity | Result |
|---|---|
| Targets judged | 17 (11 clusters at 90% identity) |
| Similarity groups (`max_tm` at 2025-06-30) | 1 novel · 10 related · 6 seen |
| Median TM-score | 0.48 |
| Right fold (TM ≥ 0.45) | 9 of 17 (53%) |
| Closer to the native than the nearest earlier structure | 4 of 17 |
| Spearman ρ, `max_tm` vs TM | 0.57 (p = 0.02) |
| Spearman ρ, pTM vs TM | 0.88 |
| Runtime | 0.98 h for 17 targets × 3 seeds × 5 samples; median 144 s per target |
| Peak GPU memory | 8.3 GB (442 nt) |
| Failed runs | 0 of 17 |

## 1. How new are the targets?

![Distribution of max_tm](figures/max_tm_distribution.png)

A four-year newer cutoff leaves few targets and few of them new. Only one target, 9VSN (a
23-nt IRES internal-loop duplex), has no earlier structure with the same fold. The others are
related to (10) or near-copies of (6) structures released before mid-2025. Several targets are
variants of the same RNA:
- four c-di-GMP-II riboswitch structures (22MT, 22MW, 22MX, 22MZ);
- three RhoBAST aptamer structures (9X9N, 9XAN, 9XAQ);
- two *Geobacillus* RNase P RNA conformers (9ZGP, 9ZGQ).

## 2. Accuracy by similarity group

![Protenix TM-score by similarity group](figures/protenix_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 1 | 0.18 | 0 | 0.38 |
| related | 10 | 0.43 | 5 | 0.62 |
| seen | 6 | 0.61 | 4 | 0.55 |

The ordering is the same as for AF3 (novel < related < seen). With one novel target, though,
no test between groups is meaningful. One value per 90% cluster gives the same picture:
- 6 of 11 clusters right;
- the seen clusters have medians of 0.51–0.93;
- the novel cluster scores 0.18.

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
  - the two RNase P conformers (TM 0.22–0.29), which AF3 also missed (TM 0.16–0.18);
  - the CboIStron group I intron (9XRD, TM 0.22);
  - the dopamine aptamer DGR-1A (12CI, TM 0.38);
  - the two short duplexes (23JY, 9VSN; TM 0.18–0.25).

## 3. Is Protenix closer to the native than the nearest earlier structure?

![Protenix TM-score against max_tm](figures/protenix_vs_nearest_structure.png)

Protenix's model is closer to the native than the nearest earlier structure for 4 of 17 targets: the three RhoBAST structures
and the Azoarcus intron (9X6B, TM 0.92 vs `max_tm` 0.83). The three RhoBAST structures are one
RNA, so this is really two independent cases. On the other 13 targets the median shortfall is
0.20 TM; for AF3 it was 0.17 over 135 targets.

## 4. Protenix and AF3 on the same 17 targets

![Shared targets, all models](../comparison/comparison_shared.png)

All 17 targets were deposited after both cutoffs, so neither model can have trained on them.
The two models differ in training data as well as in architecture. Protenix's training data
runs to 2025-06-30, almost four years past AF3's 2021-09-30. The table uses the same
similarity groups as section 2, at Protenix's cutoff:

| Group | Targets | Median TM, AF3 | Median TM, Protenix | Right folds, AF3 / Protenix |
|---|---|---|---|---|
| novel | 1 | 0.20 | 0.18 | 0 / 0 |
| related | 10 | 0.31 | 0.43 | 2 / 5 |
| seen | 6 | 0.37 | 0.61 | 1 / 4 |
| all | 17 | 0.31 | 0.48 | 3 / 9 |

- **novel (1 target):** on 9VSN, the only target with no earlier structure of the same fold,
  Protenix scores a little lower than AF3 (TM 0.18 vs 0.20) and is more confident
  (pTM 0.38 vs 0.21). One target cannot support a conclusion. It is the main limitation of the
  Protenix results: this set says almost nothing about RNA folds Protenix has not seen.
- **related (10 targets):** Protenix gets 5 right and AF3 gets 2. Both get the pre-miR-6074
  loop (23KA) right. AF3 also gets DGR-1A (12CI) right, which Protenix misses. Protenix also
  gets the three RhoBAST structures and DGR-1B (12CJ) right, which AF3 misses. Most other
  differences are between two wrong predictions, for example the RNase P conformers (TM
  0.22–0.29 vs 0.16–0.18).
- **seen (6 targets):** the gap is largest here, where Protenix has the closest earlier
  structures. Protenix gets 4 right: two c-di-GMP-II riboswitches, SicX (9X21) and the Azoarcus
  intron (9X6B). AF3 gets only the Azoarcus intron right.

**Targets that changed group between the two cutoffs.** Three targets are less similar to
anything before 2021-09-30 than to anything before 2025-06-30, so they sit in a lower group for
AF3 than for Protenix:
- two RhoBAST structures (9X9N, 9XAQ) are novel for AF3 and related for Protenix, through
  8JY0 (`max_tm` 0.42–0.44 → 0.56–0.62);
- SicX (9X21) is related for AF3 and seen for Protenix, through 8TJX (`max_tm` 0.55 → 0.95).

Protenix gets all three right (TM 0.66–0.93) and AF3 gets none (TM 0.31–0.39).

Over all 17 targets Protenix scores higher than AF3 on 15 (paired Wilcoxon p = 0.0007,
`results/comparison/pairwise.tsv`). The gap follows training data: it grows from novel to seen,
and it is largest where Protenix has seen closer structures than AF3. This is the same
dependence on training data the AF3 report found, seen here across two models.

## 5. Does Protenix know when it is guessing?

![Protenix confidence against accuracy](figures/protenix_confidence.png)

- **pTM tracks accuracy well:** ρ = 0.88. All 5 targets with pTM < 0.5 have the wrong fold.
  For a single chain, Protenix's ranking score is 0.2 × pTM, so the top-ranked sample is
  simply the one with the highest pTM.
- **More confident than AF3:** median pTM 0.55, against AF3's 0.35 on the same targets.
- **Over-confident sometimes:** 3 of the 12 targets with pTM ≥ 0.5 have the wrong fold:
  - the two variant riboswitches (pTM 0.51);
  - DGR-1A (pTM 0.65).

  AF3 had no wrong fold above pTM 0.5.
- **pLDDT is less useful** (ρ = 0.40). The two wrong short duplexes have pLDDT 84–90.

## 6. Workflow, runtime, GPU memory and errors

**Workflow** (`models/protenix/`, run with `bash models/run.sh protenix` on CentraleSupélec
MyDocker, Tesla V100S 32 GB):
- **Setup:** `models/setup.sh protenix` installs the `protenix` 2.0.0 package in its own venv
  (the inference code; the model itself is v1.0). It downloads the
  `protenix_base_20250630_v1.0.0` checkpoint and the CCD/cluster data files to `$WEIGHTS/protenix`, then checks that
  PyTorch runs on the GPU.
- **Inputs:** one JSON per target: the SEQRES sequence as one RNA chain, with no protein or RNA
  MSA and no templates, as for AF3.
- **One call per target:** each call runs seeds 1, 2 and 3 with 5 samples each, so 15
  predictions per target.
- **Top model:** `rnadata model-collect` keeps the top-ranked of the 15 predictions in
  `models/<target>.cif.gz`.
- **V100 settings:** fp32 (no bfloat16), plain PyTorch triangle kernels, and the PyTorch layer
  norm (`LAYERNORM_TYPE=torch`).
- **Logging:** the same as for every model. That is the start, end and exit code of each call,
  GPU memory sampled every 0.5 s, and each call's log, collected in `protenix_runs.tsv`.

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
- **Memory:** it peaked at **8.3 GB** (9XRD, 442 nt), a quarter of the card. Protenix in fp32
  uses more memory than AF3 (AF3's peak was 6.5 GB over 150 targets).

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
4. **Single-sequence mode.** Protenix ran without an MSA, so these numbers are a lower bound,
   as for AF3.
5. **`max_seqid` is not usable yet** (the same parsing bug as in the AF3 report). All results
   use structural similarity.

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/protenix/scores.tsv` | One row per target: TM, RMSD, right fold, beats nearest, ranking score, pTM, pLDDT, `max_tm`, `max_tm_ref`, similarity group |
| `results/protenix/predictions.tsv` | The top-ranked sample per target (seed, sample, scores, source file) |
| `results/protenix/protenix_runs.tsv` | One row per target: wall time, peak GPU memory, exit code, attempt, job |
| `results/protenix/versions.txt` | Package and weights |
| `results/protenix/models/` | Top-ranked model per target (`.cif.gz`) |
| `results/protenix/figures/*.png` | The five figures above |
| `results/comparison/` | All models side by side: `summary.tsv`, `pairwise.tsv`, `shared_targets.tsv` |

```
bash models/run.sh protenix                 # on MyDocker; collects into results/protenix/
python -m rnadata model-similarity --models protenix
python -m rnadata score protenix
python evaluation/model_analysis.py protenix
python evaluation/compare_models.py
```
