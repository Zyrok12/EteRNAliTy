# AlphaFold 3 on post-cutoff RNA: does accuracy depend on what it has seen?

*Brief 1, Bruno's section · 118 MVP targets · AF3 v3.0.5, single-sequence mode · 2026-11-29*

**Short answer: yes, strongly.** AF3 gets the overall fold right (TM-score ≥ 0.45) for
**20 of 30** targets that closely resemble a structure released before the cutoff, but for
**1 of 30** targets that resemble nothing earlier. Accuracy rises steadily with similarity to
the pre-cutoff PDB (Spearman ρ = 0.58), and AF3 does better than simply copying the most
similar earlier structure for only **10 of 118** targets.

## Bruno's tasks at a glance

| Task | Result | Where |
|---|---|---|
| Retrieve structures from the PDB | 10,894 entries with an RNA polymer, streamed from RCSB (no local mirror) | [Dataset](#dataset) |
| Extract RNA chains | 29,852 candidate chains; cleaned chain files for all kept chains; the 118 targets in `results/natives/` | [Dataset](#dataset) |
| Apply dataset filtering criteria | Cutoff 2023-06-01; ≤ 4 Å, 20–500 nt, ≤ 10% unknown residues, ≥ 70% modelled; RNA-only contexts | [Dataset](#dataset) |
| Build the metadata table | `results/metadata.tsv`, `results/targets_mvp.tsv`, now with clusters, Rfam family and `max_tm` | [Dataset](#dataset) |
| Record exclusions and reasons | 9,527 exclusions, one reason code each, in `results/exclusions.tsv` | [Dataset](#dataset) |
| Develop the AF3 prediction workflow | `models/af3/` scripts: install, inputs, V100 settings, resume, logging | [Section 5](#5-af3-workflow-runtime-gpu-memory-and-errors) |
| Run predictions on the selected targets | 118 targets × 3 seeds, all succeeded; accuracy in sections 2–4 | [Sections 2–4](#2-af3-accuracy-by-similarity-group) |
| Record runtime, GPU memory and errors | 6.6 h on one V100S; peak memory 2.1–6.5 GB; 0 failed runs | [Section 5](#5-af3-workflow-runtime-gpu-memory-and-errors) |

## Dataset

1. **Retrieval:** one RCSB Search API query for every RNA (and DNA/RNA hybrid) polymer
   entity. Metadata comes from the GraphQL API, and each mmCIF is streamed into memory, so
   only the cleaned chains are stored.
2. **Split by date:** test means deposited on or after 2023-06-01, the latest training
   cutoff among the models. Reference means released before it. Grey-zone chains
   (deposited before, released after) are kept out of the test set.
3. **Filters (test set):** RNA only (no hybrids), resolution ≤ 4.0 Å (so no NMR), 20–500 nt,
   ≤ 10% unknown residues, ≥ 70% of residues modelled. The reference set keeps every RNA
   chain ≥ 10 nt, as the brief asks.
4. **From 29,852 chains to 118 targets:**
   - 9,527 chains were excluded, three quarters of them for length. The reasons are
     `LEN_LT_10` 3,120, `LEN_GT_500` 2,192, `LEN_LT_20` 1,786, `LOW_COVERAGE` 1,013,
     `RES_GT_4` 791, `NA_HYBRID` 485, `NO_RESOLUTION` 100 and `UNKNOWN_RES` 40.
   - 15,916 pre-cutoff chains form the reference set.
   - Of the post-cutoff chains, 3,620 are in the test split and 405 of those are RNA-only.
     Taking one chain per distinct sequence gives **118 targets** (frozen in
     `config/mvp_targets.txt`).
5. **Annotation:**
   - MMseqs2 clusters at 100/90/80% identity: the 118 targets form 81 clusters at 90%.
   - Rfam 15.1 families: 64 of 118 targets have one.
   - `max_tm`: similarity to the reference set (next section).

## What was measured

| Quantity | Meaning | How |
|---|---|---|
| **AF3 accuracy** | TM-score of AF3's top-ranked model against the experimental structure | US-align `-mol RNA -TMscore 1`, residues matched by position, normalised by the native |
| **`max_tm`** | How similar the target is to *anything* the models could have trained on: the best TM-score between the target and every RNA chain released before 2023-06-01 | US-align against one chain per 90% sequence cluster of the 15,916 reference chains |
| **Similarity group** | **novel** `max_tm` < 0.45 (no earlier structure with the same fold) · **related** 0.45–0.70 · **seen** ≥ 0.70 | 0.45 is the usual "same RNA fold" threshold |

`max_tm` is also a baseline: it is the score a predictor would get by copying the closest
earlier structure, if it knew which one to pick.

## 1. How new are the targets?

![Distribution of max_tm](figures/max_tm_distribution.png)

Being deposited after the cutoff does not make a structure new. Half of the 118 targets
(58) are related to an earlier fold. A quarter (30) are near-copies of an earlier structure,
such as the group II introns (`max_tm` up to 0.998 against 4FAW, a 2012 crystal structure).
Only a quarter (30) are genuinely new folds. A date split alone would mix all three.

## 2. AF3 accuracy by similarity group

![AF3 TM-score by similarity group](figures/af3_by_similarity.png)

| Group | Targets | Median AF3 TM | Right fold (TM ≥ 0.45) | Median pTM |
|---|---|---|---|---|
| novel | 30 | 0.26 | 1 (3%) | 0.26 |
| related | 58 | 0.40 | 19 (33%) | 0.36 |
| seen | 30 | 0.50 | 20 (67%) | 0.41 |

The novel and seen groups differ clearly (Mann–Whitney p = 3 × 10⁻⁸). The trend is not an
artefact of the obvious confounders:

- **Near-duplicate targets.** With one value per 90% sequence cluster (81 clusters), the
  medians are the same: 0.26, 0.41, 0.50. The right-fold counts are 1 of 25, 15 of 37 and
  14 of 19.
- **Length and homomers.** The groups differ in both: the novel group is two-thirds
  homomers, and the seen group is longer. In a linear model of AF3 TM on `max_tm`, log
  length and homomer status, only `max_tm` matters (coefficient 0.54, p = 4 × 10⁻¹¹).
  Length has p = 0.63 and homomer status p = 0.49.
- **Monomers only.** The pattern holds: medians 0.21 → 0.39 → 0.51, with 0 of 10, 9 of 33
  and 18 of 25 right folds.

## 3. Does AF3 do better than copying the nearest earlier structure?

![AF3 TM-score against max_tm](figures/af3_vs_nearest_structure.png)

Rarely. For 108 of 118 targets, AF3's model is further from the native than the closest
earlier structure is. The median shortfall is 0.17 TM. Points below the diagonal sit lower
when `max_tm` is lower, so AF3 recovers part of what a template would give, not more.

- **Above the line (10 targets):** six mascRNA/menRNA structures, the glycine riboswitch
  (TM 0.86), an RNA device, a tRNA scaffold and a ZTP riboswitch. These are compact,
  well-studied folds where AF3's model beats any single earlier structure.
- **Known fold, still wrong:**
  - The four *Geobacillus* RNase P RNA conformers score TM 0.14–0.18, even though a related
    RNase P structure from 2005 exists (`max_tm` 0.63–0.66).
  - The methyltransferase ribozyme 8ZAU scores 0.30, despite a near-identical earlier
    structure (`max_tm` 0.96). That match, 7V9E, was released in March 2022, *after* AF3's
    own training cutoff, so for AF3 this target was really new (see caveats).
- **New folds:** the five raiA RNAs (`max_tm` 0.32–0.37) are among the worst predictions
  (TM 0.14–0.22).

## 4. Does AF3 know when it is guessing?

![AF3 confidence against accuracy](figures/af3_confidence.png)

Yes. pTM tracks accuracy (ρ = 0.80), and no target with pTM ≥ 0.5 had the wrong fold.
pTM also falls with novelty, from a median of 0.41 for seen targets to 0.26 for novel ones.
In practice, a low pTM on an RNA should be read as "probably no close template in the
training data". AF3 is often under-confident, though: 30 of its 40 right folds had pTM < 0.5.

## 5. AF3 workflow, runtime, GPU memory and errors

**Workflow** (`models/af3/`, run on CentraleSupélec MyDocker: Tesla V100S 32 GB, 15 CPU cores, 2-hour sessions):

1. **Install** (`setup_af3.sh`): AlphaFold 3 v3.0.5 with Python 3.12 via uv. The weights'
   SHA-256 is recorded in `results/af3/versions.txt`.
2. **Inputs** (`rnadata af3-inputs`): one JSON per target, sorted by length. Each holds the
   SEQRES sequence as one RNA chain, with no MSA (single-sequence mode) and seeds 1, 2, 3, the
   same seeds as the other models. JSONs for the MSA condition are also written but not run yet.
3. **Run** (`run_af3.sbatch`, plain bash or SLURM): one AF3 process works through the list
   and reuses the JAX compilation cache. It skips targets that already have a model, so a run
   cut off by the 2-hour limit resumes where it stopped. A failed target is retried once.
4. **V100 settings:** XLA flash attention plus an XLA flag needed on compute-capability-7.x
   GPUs, and unified memory for cards under 40 GB.
5. **Logging:**
   - start and end time and exit code per target;
   - GPU memory sampled every 0.5 s (`scripts/gpu_monitor.sh`);
   - AF3's own log.

   `rnadata af3-collect` turns these into `results/af3/af3_runs.tsv`, one row per target and
   seed.
6. **Kept outputs:** the top-ranked of 15 models (3 seeds × 5 samples) per target, with its
   confidence summary and all ranking scores (`results/af3/single_seq/`, 8.5 MB).

**Runtime:**

![AF3 runtime by target length](figures/af3_runtime.png)

The 118 targets took **6.6 h** of wall time, of which 3.3 h was GPU inference; the rest was
featurisation and writing outputs. That fit in four 2-hour sessions. Time rises with length in
steps, not smoothly.

**GPU memory** (peak per target, from `nvidia-smi` sampling):

| Length | Targets | Median wall time | Longest | Median peak memory | Highest peak |
|---|---|---|---|---|---|
| 20–40 nt | 15 | 65 s | 70 s | 2,142 MiB | 2,142 MiB |
| 41–80 nt | 47 | 73 s | 155 s | 2,142 MiB | 2,270 MiB |
| 81–150 nt | 17 | 160 s | 228 s | 2,142 MiB | 2,530 MiB |
| 151–300 nt | 18 | 269 s | 428 s | 2,530 MiB | 3,812 MiB |
| 301–500 nt | 21 | 552 s | 594 s | 3,682 MiB | 6,500 MiB |

Memory never exceeded **6.5 GB**, a fifth of the 32 GB card. That peak is 9QU7_A, the first
target of its job, which includes JAX compilation. Without it the highest is 3.8 GB, so a
16 GB GPU would be enough for this set.

**Errors:**
- **Final runs:** all **354 runs (118 × 3 seeds) succeeded** with exit code 0 on the first
  attempt, with no out-of-memory errors.
- **Jobs:** the run needed three: the smoke test (3 targets), the main run (111) and a
  restart after the session limit (4).
- **Problems fixed while building the workflow:**
  1. AF3 refused to start on the V100 until XLA flash attention was set.
  2. The resume check missed finished targets, because AF3 v3.0.5 keeps the job name's case
     and adds a timestamp to repeated output folders.
- **Open check:** the `t_featurise_s` column adds up to more than the wall time for long
  targets, so it may count featurisation twice. Use `wall_s` and `t_inference_s` until it
  is checked against a raw AF3 log.

## Caveats

1. **AF3's own cutoff is earlier.** `max_tm` uses every structure released before
   2023-06-01, Boltz-2's cutoff and the latest of the models compared. AF3 was trained only
   on structures released before 2021-09-30. For 33 of the 118 targets, the closest match
   was released between those dates, so AF3 could not have seen it. Examples are 8ZAU (above)
   and the Tetrahymena ribozyme matches to 7YGA (2023). The next step is to recompute
   `max_tm` against pre-2021-09-30 structures only. That gives the AF3-specific grouping and
   probably moves some of these targets toward "novel".
2. **`max_seqid` is not usable yet.** A parsing bug in the sequence-search step set it to
   0 for every target, even where MMseqs2 found a hit. Sequence identity is being fixed; all
   results above use structural similarity, which is the stronger measure for RNA anyway.
3. **Single-sequence mode.** AF3 ran without an MSA. Its published RNA results use MSAs, so
   these numbers are a lower bound, and the MSA condition may narrow the novel/seen gap.
4. **Homomers were predicted as one chain.** Several short homomers are one strand of a
   duplex, which cannot be right alone. They sit mostly in the novel and related groups,
   but the monomer-only check above gives the same trend.
5. **Correlation, not proof of memorisation.** Well-studied families such as riboswitches
   and introns may also simply be easier to fold. The comparison against copying the nearest
   structure (section 3) is the closest this design gets to separating the two.

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/af3/af3_analysis.tsv` | One row per target: length, context, Rfam family, 90% cluster, `max_tm`, `max_tm_ref`, similarity group, AF3 TM / RMSD / pTM / ranking score / mean pLDDT |
| `results/af3/af3_scores.tsv` | US-align scores and AF3 confidences only |
| `results/af3/af3_runs.tsv` | One row per target and seed: timings, peak GPU memory, exit code, attempt, AF3 version, weights hash |
| `results/af3/figures/*.png` | The five figures in this document |

```
python evaluation/af3_analysis.py            # add --rescore to rerun US-align; --usalign PATH if not on PATH
```

The script reads `results/targets_mvp.tsv`, `results/natives/` and `results/af3/single_seq/`,
so it needs no data cache. The same script and grouping can score the Boltz-2 and Chai-1
predictions once their models are in.
