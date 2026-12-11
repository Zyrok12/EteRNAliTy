# AlphaFold 3 on post-cutoff RNA

*Brief 1 · 150 targets (118 MVP + 32 extended) · AlphaFold 3 v3.0.5, training cutoff 2021-09-30 ·
no MSA, no templates · definitions in
[How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **52 of 150** targets, median TM 0.38.
- **Similarity decides:** 27 of 42 seen targets right, 24 of 66 related, **1 of 42 novel**
  (ρ = 0.62 between `max_tm` and TM). Structural similarity matters; sequence identity adds
  nothing once it is known.
- **Rarely beats a template:** closer to the native than the nearest earlier structure for only
  15 of 150 targets.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.85 there);
  the tertiary contacts mostly are not (non-canonical INF 0.23).
- **Confidence:** pTM tracks accuracy (ρ = 0.80) but is cautious: no target with pTM ≥ 0.5 is
  wrong, but 42 of the 52 right folds score below 0.5.
- **Cost:** 7.8 h on one V100S, peak 6.5 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 150 (118 MVP in 81 clusters at 90% identity, 32 extended) |
| Similarity groups (`max_tm` at 2021-09-30) | 42 novel · 66 related · 42 seen |
| Median TM · right folds | 0.38 · 52 (35%) |
| Base pairs, median INF | 0.89 canonical · 0.23 non-canonical · 0.70 all |
| Spearman ρ with TM | `max_tm` 0.62 · `max_seqid` 0.45 · length 0.15 (p = 0.07) · pTM 0.80 · pLDDT 0.51 |
| Runtime · peak memory · failures | 7.8 h (median 79 s per target) · 6.5 GB · 0 of 450 runs |

## 1. Accuracy by similarity

![AF3 TM-score by similarity group](figures/af3_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 42 | 0.26 | 1 (2%) | 0.29 |
| related | 66 | 0.41 | 24 (36%) | 0.36 |
| seen | 42 | 0.48 | 27 (64%) | 0.42 |

Being deposited after the cutoff does not make an RNA new: 42 targets are near-copies of an
earlier structure (`max_tm` up to 0.998 for the group II introns,
[distribution](figures/max_tm_distribution.png)). Novel and seen differ clearly (Mann–Whitney
p = 5 × 10⁻¹²), and the trend survives every check:

| Check | Result (novel → related → seen) |
|---|---|
| One value per 90% cluster (81 MVP clusters) | median TM 0.27 → 0.41 → 0.52; right 1 of 28, 15 of 35, 14 of 18 |
| Length and homomers in one model | only `max_tm` matters (coefficient 0.55, p = 1 × 10⁻¹⁴); length p = 0.09, homomer p = 0.82 |
| Monomers only | median TM 0.26 → 0.40 → 0.49; right 0 of 15, 13 of 39, 23 of 33 |
| Related/seen boundary at 0.65 or 0.75 | seen still higher: 0.47 vs 0.41 (p = 0.01); 0.50 vs 0.41 (p = 2 × 10⁻⁴) |
| `max_seqid` and `max_tm` together | only `max_tm` matters (p = 3 × 10⁻⁸; `max_seqid` p = 0.8) |
| MVP vs extended targets | median TM 0.37 vs 0.40; right 40 of 118 vs 12 of 32 |

**Per target:**
- **Best:** tRNAs and sarcin–ricin loop fragments, which have many earlier structures.
- **Known fold, still wrong:** five Tetrahymena group I intron conformations (`max_tm`
  0.88–0.95, TM 0.33–0.49).
- **Worst:** short homomers such as fluorescent aptamers and Beetroot dimers (TM 0.18–0.35), and
  a 22-nt G-quadruplex (7SXP, TM 0.12).

## 2. Against the nearest earlier structure

![AF3 TM-score against max_tm](figures/af3_vs_nearest_structure.png)

- **135 of 150** predictions are further from the native than the closest earlier structure
  (median shortfall 0.17 TM). AF3 recovers part of what a template would give, not more.
- **The 15 above the line** are compact, well-studied folds: six mascRNA/menRNA structures, the
  glycine riboswitch (TM 0.86), an RNA device, three RNA scaffolds, a ZTP riboswitch and three
  tRNAs from the extended set.
- **Clear failures:** the four *Geobacillus* RNase P conformers (TM 0.14–0.18, `max_tm`
  0.63–0.66) and the five raiA RNAs (novel, TM 0.14–0.22).

## 3. Confidence

![AF3 confidence against accuracy](figures/af3_confidence.png)

- **pTM tracks accuracy:** ρ = 0.80. None of the 10 targets with pTM ≥ 0.5 is wrong.
- **Under-confident:** 42 of the 52 right folds have pTM < 0.5 (median pTM 0.34 overall).
- **pTM falls with novelty:** median 0.42 for seen, 0.29 for novel. A low pTM usually means no
  close template.
- **pLDDT is less useful** (ρ = 0.51).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 42 | 0.55 | 0.81 | 0.00 |
| related | 66 | 0.70 | 0.90 | 0.25 |
| seen | 42 | 0.75 | 0.94 | 0.36 |

- **Helices:** canonical INF 0.97 on right folds, still 0.85 on wrong ones (72 of 98 wrong folds
  ≥ 0.7). A wrong fold usually has the right helices, arranged wrongly.
- **Tertiary contacts:** non-canonical INF 0.50 on right folds, 0.10 on wrong ones.
- **Single strands of a duplex** (23JY, 9VSN, 8TSV, 8VFS) have no pair within the chain, so any
  predicted pair is wrong and their INF is 0.

## 5. Runtime and errors

![AF3 runtime by target length](figures/af3_runtime.png)

- **Time:** 7.8 h for 150 targets, 4.1 h of it GPU inference. One process runs every target and
  reuses its compilation, so time rises with length in steps (median 67 s at 20–40 nt, 543 s at
  301–500 nt).
- **Memory:** peak 6.5 GB on a smoke-test target that included compilation; 3.8 GB otherwise, so
  a 16 GB GPU is enough.
- **Errors:** all 450 runs (150 × 3 seeds) succeeded first time, over four jobs. Setup and V100
  settings are in [models/af3/README.md](../../models/af3/README.md).

## Caveats

1. **Single-sequence mode.** AF3's published RNA results use MSAs, so these numbers are a lower
   bound.
2. **Homomers were predicted as one chain.** Some short targets are one strand of a duplex and
   cannot be right alone; the monomer-only check gives the same trend.
3. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches (22MT, 22MW,
   22MX, 22MZ) have `max_seqid` 0 but `max_tm` 0.73–0.75 against the same class from another
   species.
4. **Correlation, not proof of memorisation.** Well-studied families may also be easier to fold.
5. **Runtime column:** `t_featurise_s` adds up to more than the wall time on long targets; use
   `wall_s` and `t_inference_s`.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `af3_runs.tsv`, `versions.txt` | One row per target and seed: timings, GPU memory, exit code; AF3 version and weights hash |
| `single_seq/` | Top-ranked prediction per target, with its confidences |
| `figures/` | The figures above |

```
python -m rnadata af3-collect "$AF3_OUT/single_seq/runs" --condition single_seq
python -m rnadata score af3
python evaluation/model_analysis.py af3
python evaluation/base_pairs.py af3
```
