# Boltz-2 on post-cutoff RNA

*Brief 1 · 118 targets (MVP deposited on or after 2023-06-01) · Boltz-2 (`boltz` 2.2.1, training
cutoff 2023-06-01) · no MSA, no templates · 2026-12-05*

**Short answer:**
- **Accuracy:** Boltz-2 gets the overall fold right (TM-score ≥ 0.45) for **55 of 118** targets
  (median TM 0.43).
- **Similarity:** accuracy rises steeply with similarity to the structures Boltz-2 could have
  trained on (Spearman ρ = 0.68). It gets **23 of 30** seen targets right (median TM 0.76),
  32 of 58 related ones (0.47) and **none of 30** novel ones (0.27). The trend holds with one
  value per sequence cluster, after accounting for length and homomers, and on monomers only.
- **New folds:** Boltz-2 does not fold any RNA that resembles nothing it was trained on. The
  best novel predictions, two RNA scaffolds, reach TM 0.42–0.44.
- **Nearest earlier structure:** Boltz-2's prediction is closer to the native than the most
  similar earlier structure for **19 of 118** targets, mostly compact well-studied folds and
  large introns.
- **Confidence:** pTM tracks accuracy (ρ = 0.85). Of the 57 targets with pTM ≥ 0.5, 8 have the
  wrong fold, all short aptamers or scaffolds; of the 61 below 0.5, 6 are right.
- **Cost:** 6.8 h for 118 targets on one V100S (median 161 s per target, mostly start-up), peak
  GPU memory 6.2 GB, 0 failed runs.

## How Boltz-2 was judged

Boltz-2 is judged only on targets deposited after its training cutoff (2023-06-01), so on RNAs
it cannot have trained on (Option A, `docs/protocol_changelog.md`). Its cutoff is the MVP cutoff,
so that is all 118 MVP targets and no extended ones.

| Quantity | Meaning | How |
|---|---|---|
| **Top-ranked prediction** | Boltz-2 runs with 3 random starting points (seeds 1, 2, 3) and produces 5 structures for each, so 15 candidates per target. We keep the one Boltz-2 itself ranks first; the native is never used to choose | Boltz-2's `confidence_score` |
| **Accuracy (TM-score)** | How alike the prediction and the experimental structure are, from 0 to 1 (1 = identical). **Right fold** means TM ≥ 0.45 | US-align `-mol RNA -TMscore 1`, residues matched by position, normalised by the native |
| **`max_tm`** | How similar the target is to anything Boltz-2 could have trained on: the best TM-score between the target and every RNA chain released before 2023-06-01 | US-align against one chain per 90% sequence cluster of those chains; the same values as the dataset's own similarity step, since the cutoff is the same |
| **Similarity group** | **novel** `max_tm` < 0.45 (no earlier structure with the same fold) · **related** 0.45–0.70 · **seen** ≥ 0.70 (a near-copy exists) | 0.45 is the usual "same RNA fold" threshold (RNA-align); 0.70 is our own cutoff for near-copies |

`max_tm` is also a baseline: it is the score a predictor would get by copying the closest
earlier structure, if it knew which one to pick (section 3).

## At a glance

| Quantity | Result |
|---|---|
| Targets judged | 118 (81 clusters at 90% identity) |
| Similarity groups (`max_tm` at 2023-06-01) | 30 novel · 58 related · 30 seen |
| Median TM-score | 0.43 |
| Right fold (TM ≥ 0.45) | 55 of 118 (47%) |
| Closer to the native than the nearest earlier structure | 19 of 118 |
| Spearman ρ, `max_tm` vs TM | 0.68 (p < 0.001) |
| Spearman ρ, length vs TM | 0.17 (p = 0.07) |
| Spearman ρ, pTM vs TM | 0.85 |
| Spearman ρ, pLDDT vs TM | 0.59 |
| Runtime | 6.8 h for 118 targets × 3 seeds × 5 samples; median 161 s per target |
| Peak GPU memory | 6.2 GB (495 nt) |
| Failed runs | 0 of 354 (118 targets × 3 seeds) |

## 1. How new are the targets?

![Distribution of max_tm](figures/max_tm_distribution.png)

Being deposited after the cutoff does not make a structure new. Of the 118 targets, 58 are
related to an earlier fold and 30 are near-copies of an earlier structure, such as the group
II introns (`max_tm` up to 0.998 against 4FAW, a 2012 crystal structure). Only 30 are
genuinely new folds. A date split alone would mix all three.

## 2. Accuracy by similarity group

![Boltz-2 TM-score by similarity group](figures/boltz2_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 30 | 0.27 | 0 (0%) | 0.36 |
| related | 58 | 0.47 | 32 (55%) | 0.53 |
| seen | 30 | 0.76 | 23 (77%) | 0.57 |

The novel and seen groups differ clearly (Mann–Whitney p = 3 × 10⁻⁹). The trend is not an
artefact of the obvious confounders:

- **Near-duplicate targets.** With one value per 90% sequence cluster (81 clusters), the medians
  are 0.27, 0.45 and 0.76. The right-fold counts are 0 of 25, 20 of 37 and 16 of 19.
- **Length and homomers.** The groups differ in both: the novel group is two-thirds
  homomers, and the seen group is longer (median 202 nt, against 100 for novel and 70 for
  related). In a linear model of TM on `max_tm`, log length and homomer status, only `max_tm`
  matters (coefficient 0.85, p = 2 × 10⁻¹⁶). Length has p = 0.28 and homomer status p = 0.74.
- **Monomers only.** The pattern holds: medians 0.22 → 0.46 → 0.77, with 0 of 10, 18 of 33
  and 19 of 25 right folds.

Length on its own matters little (ρ = 0.17): 35 of the 69 targets under 100 nt are right, 3 of
the 14 between 100 and 199 nt, and 17 of the 35 of 200 nt or more.

**Per target:**
- **Best:** the group II introns (8RUJ, 8RUL, 9QU7, 9C6I; TM 0.98) and the Tetrahymena
  ribozyme (9CBU, 9UTI; TM 0.90–0.92). All have near-copies before the cutoff (`max_tm`
  0.95–0.998).
- **Known fold, still wrong:** 7 of the 30 seen targets.
  - the methyltransferase ribozyme mutant 8ZAU (TM 0.38, `max_tm` 0.96);
  - two class III PreQ1 riboswitch mutants (8VPV, 8TOZ; TM 0.35–0.41, `max_tm` 0.79–0.80);
  - the linear and circular T4 *td* introns (9KGG, 9KGH; TM 0.23–0.29, `max_tm` 0.72–0.73);
  - the two A9G/U55C c-di-GMP-II riboswitch variants (22MW, 22MX), just under the threshold
    (TM 0.43–0.45).
- **Related, but wrong:** the four *Geobacillus* RNase P conformers (TM 0.23–0.25) and the
  CboIStron group I intron (9XRD, TM 0.17).
- **Lowest scores:** a 21-nt West Nile virus G-quadruplex (8UTG, TM 0.14), the GOLLD RNA
  (9LEE, TM 0.16) and the raiA RNAs (TM 0.18–0.19), all novel.

## 3. Is Boltz-2 closer to the native than the nearest earlier structure?

![Boltz-2 TM-score against max_tm](figures/boltz2_vs_nearest_structure.png)

Sometimes. For 99 of 118 targets, Boltz-2's prediction is further from the native than the
closest earlier structure is; the median shortfall is 0.12 TM.

- **Above the line (19 targets):**
  - six mascRNA/menRNA structures (TM 0.56–0.67);
  - the HIV TAR RNA (9DE8), a ZTP riboswitch (9BZC), a leucine tRNA (9J4O) and an RNA device
    (8TKK);
  - three Tetrahymena-scaffolded RNAs (8TJV, 8TJX, 9X21; TM 0.80–0.91, `max_tm` 0.50–0.56);
  - four group II introns (9G4J, 9C6I, 9C6J, 9QTJ; TM 0.79–0.98);
  - two novel targets just above their low bar: the yjdF riboswitch aptamer (9EBV, TM 0.37
    vs 0.36) and an 8-oxoguanine riboswitch scaffold (9NDD, TM 0.44 vs 0.39).

  Most are compact, well-studied folds, or large RNAs whose core has close relatives.
- **Below the line:** the shortfall is largest for the seen targets Boltz-2 still gets wrong
  (section 2), such as 8ZAU (0.58 TM below its near-copy, 7V9E).

## 4. Does Boltz-2 know when it is guessing?

![Boltz-2 confidence against accuracy](figures/boltz2_confidence.png)

- **pTM tracks accuracy well:** ρ = 0.85 (median pTM 0.49 over all targets). pTM also falls with
  novelty, from a median of 0.57 for seen targets to 0.36 for novel ones.
- **Over-confident sometimes:** 8 of the 57 targets with pTM ≥ 0.5 have the wrong fold, all of
  them 160 nt or shorter: the theophylline aptamer (9JA7), two Mango aptamers (8U5J, 8U5T), two
  RhoBAST aptamers (9BUN, 9XAN), the dopamine aptamer DGR-1B (12CJ), the yjdF riboswitch
  (9EBV) and the 8-oxoguanine scaffold (9NDD). Their pTM is 0.51–0.57 and their TM 0.26–0.44,
  so they sit near both thresholds.
- **Under-confident sometimes:** 6 of the 61 targets with pTM < 0.5 are right, including the
  Tetrahymena-scaffolded 8TJX (TM 0.91, pTM 0.49).
- **pLDDT is less useful** (ρ = 0.59). Boltz-2's own ranking score leans on pLDDT, so the top
  sample is not always the one with the highest pTM.

## 5. Workflow, runtime, GPU memory and errors

**Workflow** (`models/boltz2/`, run with `bash models/run.sh boltz2` on CentraleSupélec
MyDocker, Tesla V100S 32 GB):
- **Setup:** `models/setup.sh boltz2` installs `boltz[cuda]` 2.2.1 in its own venv and
  downloads the Boltz-2 checkpoints and molecule library (about 6.2 GB) to `$WEIGHTS/boltz2`.
  It then checks that PyTorch runs a calculation on the GPU. The run used PyTorch 2.14.1 built
  for CUDA 12.6 (`versions.txt`).
- **Inputs:** one YAML per target: the SEQRES sequence as one RNA chain. Boltz-2 uses MSAs for
  proteins only, so for RNA this is its normal input. There are no templates.
- **One call per seed:** `boltz predict` takes a single seed, so each target gets three calls
  (seeds 1, 2 and 3) with 5 samples each, 15 predictions per target. Each call uses 3 recycling
  steps and 200 sampling steps.
- **Top model:** `rnadata model-collect` keeps the top-ranked of the 15 by Boltz-2's
  `confidence_score`, in `models/<target>.cif.gz`.
- **V100 settings:** `--no_kernels`, because the fast trifast/cuEquivariance kernels need
  compute capability ≥ 8. Boltz-2 computes in bfloat16, which the V100 does not support
  natively; it ran without errors.
- **Logging:** the start, end and exit code of each call, GPU memory sampled every 0.5 s, and
  each call's log, collected in `boltz2_runs.tsv` (one row per target and seed).

**Runtime and memory** (per target: the three calls added together):

![Boltz-2 runtime by target length](figures/boltz2_runtime.png)

| Length | Targets | Median wall time | Longest | Median peak memory | Highest peak |
|---|---|---|---|---|---|
| 20–40 nt | 15 | 156 s | 160 s | 2,664 MiB | 2,670 MiB |
| 41–80 nt | 47 | 158 s | 197 s | 2,768 MiB | 2,822 MiB |
| 81–150 nt | 17 | 163 s | 173 s | 2,912 MiB | 3,074 MiB |
| 151–300 nt | 18 | 213 s | 263 s | 3,510 MiB | 3,932 MiB |
| 301–500 nt | 21 | 379 s | 469 s | 5,138 MiB | 6,240 MiB |

- **Total:** the 118 targets took **6.8 h** of wall time (354 calls).
- **Fixed cost:** up to ~150 nt a call takes about 52 s whatever the length, so a target takes
  about 155 s. Each call reloads the model, so this time is mostly start-up, not prediction,
  and each target pays it three times (one call per seed).
- **Memory:** it peaked at **6.2 GB** (9C6J, 495 nt), a fifth of the card.

**Errors:**
- **Final runs:** all **354 calls (118 × 3 seeds) succeeded** on the first attempt, with no
  out-of-memory errors or timeouts. The run took two jobs: the smoke test and the main run.
- **Problems fixed during setup:**
  1. **Weights download:** Boltz's own downloader shows no progress, cannot resume, and takes
     a cut-off file for a complete one. The first setup unpacked a truncated `mols.tar`.
     Setup now downloads the files itself, resumes where it stopped, accepts a file only once
     its size matches the server's, and unpacks the molecule library again if an earlier
     unpacking did not finish.
  2. **PyTorch on the V100:** setup tests a real GPU calculation and, if it fails, installs a
     PyTorch built for CUDA 12.6, which has V100 kernels (`models/common.sh`).

## Caveats

1. **Homomers were predicted as one chain.** 50 of the 118 targets are homomers, and several
   short ones are one strand of a duplex, which cannot be right alone. They sit mostly in the
   novel group (two-thirds of it), but the monomer-only check gives the same trend.
2. **TM-score is harsh on very short RNAs.** For a 30-nt RNA a near-correct prediction can
   score below 0.45: the theophylline aptamer 9JA7 (33 nt) is 1.9 Å RMSD from the native but
   has TM 0.38. Some "wrong" short targets are closer than their TM-score suggests.
3. **No MSA.** Boltz-2 does not use MSAs for RNA, so single-sequence input is its normal mode
   for RNA, not a reduced one.
4. **`max_seqid` is not usable yet.** A parsing bug in the sequence-search step sets it to 0
   for every target. All results use structural similarity.
5. **Correlation, not proof of memorisation.** Well-studied families such as riboswitches,
   tRNAs and introns may also simply be easier to fold. The comparison against the nearest
   earlier structure (section 3) is the closest this design gets to separating the two.

## Files and how to reproduce

| File | Contents |
|---|---|
| `results/boltz2/scores.tsv` | One row per target: length, context, 90% cluster, TM, RMSD, right fold, beats nearest, ranking score, pTM, pLDDT, `max_tm`, `max_tm_ref`, similarity group |
| `results/boltz2/boltz2_runs.tsv` | One row per target and seed: wall time, peak GPU memory, exit code, attempt, job |
| `results/boltz2/versions.txt` | Package, weights and PyTorch version |
| `results/boltz2/predictions.tsv`, `models/` | Top-ranked prediction per target (seed, sample, scores; `.cif.gz`) |
| `results/boltz2/figures/*.png` | The five figures above |

```
bash models/run.sh boltz2                   # on MyDocker; collects into results/boltz2/
python -m rnadata score boltz2
python evaluation/model_analysis.py boltz2
```
