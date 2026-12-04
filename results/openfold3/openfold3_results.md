# OpenFold3 on post-cutoff RNA

*Brief 1 · 17 targets (MVP deposited on or after 2025-06-30) · OpenFold3 0.5.1 with the
OpenBind-0 weights (`of3-ob-2025-06-30-174k.pt`, training cutoff 2025-06-30) · no MSA, no
templates · 2026-12-04*

**Short answer:**
- **Accuracy:** OpenFold3 gets the overall fold right (TM-score ≥ 0.45) for **7 of 17**
  targets (median TM 0.30).
- **Length matters more than similarity:**
  - it gets 7 of the 12 targets under 100 nt right;
  - all 5 targets of 200 nt or more are wrong (TM 0.15–0.30), including two near-copies of
    earlier structures;
  - its accuracy follows length (ρ = −0.57) more than similarity to earlier structures
    (ρ = 0.33, not significant).
- **New folds: one target, and OpenFold3 does no better than AF3 on it.** Only 9VSN has no
  earlier structure of the same fold. OpenFold3 scores TM 0.19 on it, AF3 0.20 and Protenix
  0.18, and OpenFold3 is more confident than AF3 (pTM 0.43 vs 0.21). All three are wrong. A
  single target is a major limitation: this set cannot show how OpenFold3 handles RNA folds it
  has not seen.
- **Against AF3 on the same 17 targets:** similar medians (0.30 vs 0.31). OpenFold3 has more
  right folds (7 vs 3), all on targets under 100 nt. AF3 scores higher on the long targets.
- **Against Protenix (same training cutoff):** Protenix scores higher on 12 of 17 (median 0.48
  vs 0.30, 9 vs 7 right folds). Both models had data up to 2025-06-30, so this gap is not
  explained by the training window.
- **Confidence:** pTM tracks accuracy (ρ = 0.86), but 5 of the 12 predictions with pTM ≥ 0.5
  have the wrong fold.
- **Small set:** 17 targets in 11 sequence clusters, so group medians are descriptive only.

OpenFold3 is judged only on targets deposited on or after its training cutoff (2025-06-30), and
its similarity (`max_tm`) is measured against RNA chains released before that date (Option A,
`docs/protocol_changelog.md`). Scoring, groups and figures are the same as in
`results/af3/af3_results.md` and `results/protenix/protenix_results.md`.

## At a glance

| Quantity | Result |
|---|---|
| Targets judged | 17 (11 clusters at 90% identity) |
| Similarity groups (`max_tm` at 2025-06-30) | 1 novel · 10 related · 6 seen |
| Median TM-score | 0.30 |
| Right fold (TM ≥ 0.45) | 7 of 17 (41%) |
| Closer to the native than the nearest earlier structure | 3 of 17 |
| Spearman ρ, `max_tm` vs TM | 0.33 (p = 0.19) |
| Spearman ρ, length vs TM | −0.57 (p = 0.02) |
| Spearman ρ, pTM vs TM | 0.86 |
| Runtime | 32 min for 17 targets × 3 seeds × 5 samples; median 71 s per target |
| Peak GPU memory | 5.5 GB (442 nt) |
| Failed runs | 0 of 17 |

## 1. How new are the targets?

![Distribution of max_tm](figures/max_tm_distribution.png)

OpenFold3 and Protenix share the same training cutoff (2025-06-30), so they are judged on the
same 17 targets with the same similarity groups. See section 1 of the Protenix report. Only one
target, 9VSN (a 23-nt IRES internal-loop duplex), has no earlier structure with the same fold.
Ten are related to earlier structures and six are near-copies. Several targets are variants of
the same RNA:
- four c-di-GMP-II riboswitch structures (22MT, 22MW, 22MX, 22MZ);
- three RhoBAST aptamer structures (9X9N, 9XAN, 9XAQ);
- two *Geobacillus* RNase P RNA conformers (9ZGP, 9ZGQ).

## 2. Accuracy by similarity group

![OpenFold3 TM-score by similarity group](figures/openfold3_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 1 | 0.19 | 0 | 0.43 |
| related | 10 | 0.22 | 4 | 0.55 |
| seen | 6 | 0.44 | 3 | 0.63 |

The seen group scores highest, as for AF3 and Protenix. But the trend with similarity is weak
(ρ = 0.33), because length cuts across it:

| Length | Targets | Median TM | Right fold |
|---|---|---|---|
| under 100 nt | 12 | 0.52 | 7 |
| 200 nt or more | 5 | 0.17 | 0 |

There are no targets between 100 and 200 nt. One value per 90% cluster gives 3 of 11 clusters
right: the pre-miR-6074 loop, RhoBAST and the c-di-GMP-II riboswitch.

**Per target:**
- **Right:**
  - the three RhoBAST aptamers (TM 0.61–0.70);
  - three of the four c-di-GMP-II riboswitches (TM 0.48–0.63), including both A9G/U55C
    variants, which Protenix missed;
  - the pre-miR-6074 loop in complex with amiloride (23KA, TM 0.62).
- **Wrong:**
  - **the two long near-copies:** the Azoarcus pre-tRNA intron (9X6B, TM 0.30, `max_tm` 0.83)
    and the Tetrahymena-scaffolded SicX sRNA (9X21, TM 0.24, `max_tm` 0.95). Protenix got both
    right (TM 0.92–0.93);
  - the other long targets: the two RNase P conformers (TM 0.15–0.17) and the CboIStron
    group I intron (9XRD, TM 0.16), which all three models miss;
  - both dopamine aptamers (12CI, 12CJ; TM 0.20–0.21, RMSD 21–23 Å);
  - the fourth riboswitch structure (22MT, TM 0.40);
  - the two short duplexes (23JY, 9VSN; TM 0.19–0.23).

## 3. Is OpenFold3 closer to the native than the nearest earlier structure?

![OpenFold3 TM-score against max_tm](figures/openfold3_vs_nearest_structure.png)

OpenFold3's model is closer to the native than the nearest earlier structure for 3 of 17
targets: the three RhoBAST structures. They are one RNA, so this is really a single case. On
the other 14 targets the median shortfall is 0.32 TM. The figure is 0.20 for Protenix on the
same targets and 0.17 for AF3 over 135 targets. The shortfall is largest for the long
near-copies (9X6B and 9X21, 0.53 and 0.71 TM below the nearest earlier structure).

## 4. OpenFold3, AF3 and Protenix on the same 17 targets

![Shared targets, all models](../comparison/comparison_shared.png)

All 17 targets were deposited after every model's cutoff, so none of the three models can have
trained on them. OpenFold3 and Protenix have the same cutoff (2025-06-30), and AF3's is almost
four years earlier (2021-09-30). The table uses the same similarity groups as section 2, at the
2025-06-30 cutoff:

| Group | Targets | Median TM, AF3 / Protenix / OpenFold3 | Right folds, AF3 / Protenix / OpenFold3 |
|---|---|---|---|
| novel | 1 | 0.20 / 0.18 / 0.19 | 0 / 0 / 0 |
| related | 10 | 0.31 / 0.43 / 0.22 | 2 / 5 / 4 |
| seen | 6 | 0.37 / 0.61 / 0.44 | 1 / 4 / 3 |
| all | 17 | 0.31 / 0.48 / 0.30 | 3 / 9 / 7 |

- **novel (1 target):** on 9VSN the three models score TM 0.18–0.20, all wrong. OpenFold3 is
  more confident than AF3 (pTM 0.43 vs 0.21). One target cannot support a conclusion, and it is
  the main limitation of these results.
- **related (10 targets):** OpenFold3 gets 4 right: the three RhoBAST structures (which AF3
  misses) and 23KA (which all three get right). Its median is the lowest of the three because
  the related group holds three of the five long targets, and OpenFold3 misses both dopamine
  aptamers by a wide margin.
- **seen (6 targets):** OpenFold3 gets three of the four c-di-GMP-II riboswitches right but
  misses both long near-copies (9X6B, 9X21), which Protenix gets right and AF3 partly right
  (9X6B, TM 0.66).

**Against AF3** (`results/comparison/pairwise.tsv`): OpenFold3 scores higher on 9 of 17 and
AF3 on 8 (paired Wilcoxon p = 0.58). The two models fail in different places:
- **Short targets (under 100 nt):** OpenFold3 has 7 right folds, AF3 2. This includes the
  RhoBAST aptamers, whose close relative 8JY0 was released after AF3's cutoff but before
  OpenFold3's.
- **Long targets (200 nt or more):** AF3 has 1 right fold and OpenFold3 none.

The extra four years of training data show up on the short targets only.

**Against Protenix:** Protenix scores higher on 12 of 17 (p = 0.03). With the same training
cutoff, the difference comes from the models themselves, meaning architecture, training recipe
and data processing, not from the training window. Most of it is length:
- **Under 100 nt:** both models get 7 of 12 right (medians 0.52 each). They miss different
  targets: OpenFold3 gets the two A9G/U55C riboswitch variants, Protenix gets 22MT and the
  dopamine aptamer DGR-1B (12CJ).
- **200 nt or more:** Protenix gets 2 of 5 right and OpenFold3 none.

The shared cutoff makes this the cleanest model-to-model comparison in the benchmark so far.
Even so, it rests on 17 targets and only five long ones.

## 5. Does OpenFold3 know when it is guessing?

![OpenFold3 confidence against accuracy](figures/openfold3_confidence.png)

- **pTM tracks accuracy:** ρ = 0.86. All 5 targets with pTM < 0.5 have the wrong fold.
- **Confident and wrong often:** 5 of the 12 targets with pTM ≥ 0.5 have the wrong fold:
  - DGR-1B (12CJ, pTM 0.58);
  - riboswitch 22MT (pTM 0.69);
  - the two long near-copies, 9X6B and 9X21 (pTM 0.52–0.53);
  - RNase P conformer 9ZGQ (pTM 0.52).

  Protenix had 3 such targets and AF3 none in 150.
- **Median pTM 0.58,** the highest of the three models (Protenix 0.55, AF3 0.35 on the same
  targets).
- **pLDDT is informative here** (ρ = 0.72, unlike Protenix's 0.40). It drops below 60 on all
  five long targets.

## 6. Workflow, runtime, GPU memory and errors

**Workflow** (`models/openfold3/`, run with `bash models/run.sh openfold3` on CentraleSupélec
MyDocker, Tesla V100S 32 GB):
- **Setup:** `models/setup.sh openfold3` installs the `openfold3` 0.5.1 package in its own venv
  and downloads the OpenBind-0 weights to `$WEIGHTS/openfold3`. It then checks that PyTorch
  runs a calculation on the GPU, and reinstalls PyTorch if it cannot (see Errors).
- **Inputs:** one JSON query per target: the SEQRES sequence as one RNA chain. There are no
  MSA paths and the MSA server is off, so OpenFold3 uses a query-only MSA. There are no
  templates. This matches AF3 and Protenix.
- **One call per target:** each call runs seeds 1, 2 and 3 (set in `runner.yml`) with 5
  samples each, so 15 predictions per target.
- **Top model:** `rnadata model-collect` keeps the top-ranked of the 15 by OpenFold3's
  `sample_ranking_score`, in `models/<target>.cif.gz`.
- **V100 settings:** the `low_mem` preset (cards under 40 GB) and the Triton triangle kernels
  turned off (they need a newer GPU).
- **Logging:** the same as for every model. That is the start, end and exit code of each call,
  GPU memory sampled every 0.5 s, and each call's log, collected in `openfold3_runs.tsv`.

**Runtime and memory:**

![OpenFold3 runtime by target length](figures/openfold3_runtime.png)

| Length | Targets | Median wall time | Longest | Median peak memory | Highest peak |
|---|---|---|---|---|---|
| 20–40 nt | 3 | 68 s | 69 s | 1,858 MiB | 1,900 MiB |
| 41–80 nt | 8 | 71 s | 85 s | 1,980 MiB | 1,980 MiB |
| 81–150 nt | 1 | 69 s | 69 s | 1,980 MiB | 1,980 MiB |
| 151–300 nt | 1 | 126 s | 126 s | 2,298 MiB | 2,298 MiB |
| 301–500 nt | 4 | 241 s | 263 s | 4,982 MiB | 5,522 MiB |

- **Total:** the 17 targets took **32 min** of wall time. This is the fastest of the three
  models so far (Protenix 59 min on the same targets).
- **Fixed cost:** up to ~150 nt a call takes about 70 s whatever the length. That time is
  mostly start-up (loading the model), as for Protenix.
- **Memory:** it peaked at **5.5 GB** (9XRD, 442 nt), the lowest of the three models (Protenix
  8.3 GB, AF3 6.5 GB).

**Errors:**
- **Final runs:** all 17 targets succeeded on the first attempt, with no out-of-memory errors
  or timeouts.
- **Problems fixed while setting up** (the failed jobs are not in `openfold3_runs.tsv`, which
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
2. **Reproducibility: an older PyTorch than OpenFold3 installs by default.** OpenFold3 ran on
   the newest PyTorch built for CUDA 12.6, not on the 2.15.0 its install chose (see Errors).
   This matters for reproducing the exact structures: with the same seeds, another PyTorch
   build can give slightly different samples. It is unlikely to change the TM-scores at the
   precision reported here, and the run showed no sign of a problem. The exact version was not
   recorded for this run. Setup now writes it to `versions.txt` (`torch=`) for every PyTorch
   model.
3. **Deposition-date rule.** Targets count as new to OpenFold3 only if deposited on or after
   2025-06-30. Using the release date instead would give 63 targets; the group has not yet
   decided which rule to use.
4. **Homomers were predicted as one chain.** 23JY and 9VSN are one strand of a duplex, and they
   cannot be right alone.
5. **Single-sequence mode.** OpenFold3 ran without an MSA, so these numbers are a lower bound,
   as for AF3 and Protenix.
6. **`max_seqid` is not usable yet** (the same parsing bug as in the AF3 report). All results
   use structural similarity.

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/openfold3/scores.tsv` | One row per target: TM, RMSD, right fold, beats nearest, ranking score, pTM, pLDDT, `max_tm`, `max_tm_ref`, similarity group |
| `results/openfold3/predictions.tsv` | The top-ranked sample per target (seed, sample, scores, source file) |
| `results/openfold3/openfold3_runs.tsv` | One row per target: wall time, peak GPU memory, exit code, attempt, job |
| `results/openfold3/versions.txt` | Package and weights |
| `results/openfold3/models/` | Top-ranked model per target (`.cif.gz`) |
| `results/openfold3/figures/*.png` | The five figures above |
| `results/comparison/` | All models side by side: `summary.tsv`, `pairwise.tsv`, `shared_targets.tsv` |

```
bash models/run.sh openfold3                # on MyDocker; collects into results/openfold3/
python -m rnadata model-similarity --models openfold3
python -m rnadata score openfold3
python evaluation/model_analysis.py openfold3
python evaluation/compare_models.py
```
