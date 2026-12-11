# Boltz-2 on post-cutoff RNA

*Brief 1 · 118 MVP targets · `boltz` 2.2.1, training cutoff 2023-06-01 · no MSA, no templates ·
definitions in [How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **55 of 118** targets, median TM 0.43.
- **Similarity decides, steeply:** 23 of 30 seen targets right (median TM 0.76), 32 of 58
  related, **0 of 30 novel** (ρ = 0.68 between `max_tm` and TM). Sequence identity adds nothing
  once structural similarity is known.
- **Sometimes beats a template:** closer to the native than the nearest earlier structure for
  19 of 118 targets, mostly compact well-studied folds and large introns.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.87 there);
  the tertiary contacts mostly are not (non-canonical INF 0.21).
- **Confidence:** pTM tracks accuracy (ρ = 0.85). 8 of the 57 targets with pTM ≥ 0.5 are wrong,
  all short.
- **Cost:** 6.8 h on one V100S, peak 6.2 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 118 (81 clusters at 90% identity) |
| Similarity groups (`max_tm` at 2023-06-01) | 30 novel · 58 related · 30 seen |
| Median TM · right folds | 0.43 · 55 (47%) |
| Base pairs, median INF | 0.93 canonical · 0.21 non-canonical · 0.75 all |
| Spearman ρ with TM | `max_tm` 0.68 · `max_seqid` 0.44 · length 0.17 (p = 0.07) · pTM 0.85 · pLDDT 0.59 |
| Runtime · peak memory · failures | 6.8 h (median 161 s per target) · 6.2 GB · 0 of 354 calls |

## 1. Accuracy by similarity

![Boltz-2 TM-score by similarity group](figures/boltz2_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 30 | 0.27 | 0 (0%) | 0.36 |
| related | 58 | 0.47 | 32 (55%) | 0.53 |
| seen | 30 | 0.76 | 23 (77%) | 0.57 |

Being deposited after the cutoff does not make an RNA new: 30 targets are near-copies of an
earlier structure ([distribution](figures/max_tm_distribution.png)). Novel and seen differ
clearly (Mann–Whitney p = 3 × 10⁻⁹), and the trend survives every check:

| Check | Result (novel → related → seen) |
|---|---|
| One value per 90% cluster (81 clusters) | median TM 0.27 → 0.45 → 0.76; right 0 of 25, 20 of 37, 16 of 19 |
| Length and homomers in one model | only `max_tm` matters (coefficient 0.85, p = 2 × 10⁻¹⁶); length p = 0.28, homomer p = 0.74 |
| Monomers only | median TM 0.22 → 0.46 → 0.77; right 0 of 10, 18 of 33, 19 of 25 |
| Related/seen boundary at 0.65 or 0.75 | seen still higher: 0.58 vs 0.44 (p = 4 × 10⁻⁴); 0.81 vs 0.47 (p = 1 × 10⁻⁶) |
| `max_seqid` and `max_tm` together | only `max_tm` matters (p = 9 × 10⁻¹³; `max_seqid` p = 0.6) |

**Per target:**
- **Best:** the group II introns (TM 0.98) and the Tetrahymena ribozyme (TM 0.90–0.92), all
  with near-copies before the cutoff.
- **Known fold, still wrong:** 7 of the 30 seen targets, among them the methyltransferase
  ribozyme 8ZAU (TM 0.38, `max_tm` 0.96) and the T4 *td* introns (TM 0.23–0.29).
- **Worst:** a 21-nt G-quadruplex (8UTG, TM 0.14), the GOLLD RNA (9LEE, 0.16) and the raiA
  RNAs (0.18–0.19), all novel.

## 2. Against the nearest earlier structure

![Boltz-2 TM-score against max_tm](figures/boltz2_vs_nearest_structure.png)

- **99 of 118** predictions are further from the native than the closest earlier structure
  (median shortfall 0.12 TM).
- **The 19 above the line:** six mascRNA/menRNA structures, three Tetrahymena-scaffolded RNAs
  (TM 0.80–0.91 against `max_tm` 0.50–0.56), four group II introns, HIV TAR, a ZTP riboswitch,
  a tRNA, an RNA device and two novel targets just above their low bar.
- **Largest shortfall:** seen targets it still gets wrong, such as 8ZAU (0.58 TM below its
  near-copy).

## 3. Confidence

![Boltz-2 confidence against accuracy](figures/boltz2_confidence.png)

- **pTM tracks accuracy:** ρ = 0.85, median pTM 0.49. It falls from 0.57 for seen targets to
  0.36 for novel ones.
- **Over-confident sometimes:** 8 of the 57 targets with pTM ≥ 0.5 are wrong, all aptamers,
  riboswitches or scaffolds of 160 nt or less, with pTM 0.51–0.57 and TM 0.26–0.44.
- **Under-confident sometimes:** 6 of the 61 targets with pTM < 0.5 are right, such as 8TJX
  (TM 0.91, pTM 0.49).
- **pLDDT is less useful** (ρ = 0.59).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 30 | 0.60 | 0.78 | 0.04 |
| related | 58 | 0.71 | 0.93 | 0.21 |
| seen | 30 | 0.82 | 0.97 | 0.52 |

- **Helices:** canonical INF 0.97 on right folds, still 0.87 on wrong ones (46 of 63 wrong folds
  ≥ 0.7).
- **Tertiary contacts:** non-canonical INF 0.51 on right folds, 0.07 on wrong ones.
- **Single strands of a duplex** (23JY, 9VSN, 8TSV, 8VFS) have no pair within the chain, so their
  INF is 0.

## 5. Runtime and errors

![Boltz-2 runtime by target length](figures/boltz2_runtime.png)

- **Time:** 6.8 h for 118 targets. Each seed is its own call and reloads the model, so up to
  ~150 nt a target takes about 155 s whatever its length (379 s median at 301–500 nt).
- **Memory:** peak 6.2 GB (9C6J, 495 nt).
- **Errors:** all 354 calls (118 × 3 seeds) succeeded first time. Setup fixes and V100 settings
  are in [models/README.md](../../models/README.md).

## Caveats

1. **Homomers were predicted as one chain.** 50 of the 118 targets are homomers, two-thirds of
   the novel group; the monomer-only check gives the same trend.
2. **TM-score is harsh on very short RNAs:** the 33-nt theophylline aptamer 9JA7 is 1.9 Å RMSD
   from the native but has TM 0.38.
3. **No MSA** is Boltz-2's normal mode for RNA, so this is not a reduced setting.
4. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches (22MT, 22MW,
   22MX, 22MZ) have `max_seqid` 0 but `max_tm` 0.73–0.75 against the same class from another
   species.
5. **Correlation, not proof of memorisation.** Well-studied families may also be easier to fold.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `boltz2_runs.tsv`, `versions.txt` | One row per target and seed: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above |

```
bash models/run.sh boltz2                   # on MyDocker; collects into results/boltz2/
python -m rnadata score boltz2
python evaluation/model_analysis.py boltz2
python evaluation/base_pairs.py boltz2
```
