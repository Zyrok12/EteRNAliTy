# AlphaFold 3 on post-cutoff RNA

*Brief 1 · 165 targets (118 MVP + 47 extended) · AlphaFold 3 v3.0.5, training cutoff 2021-09-30 ·
no MSA, no templates · definitions in
[How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM > 0.45) for **56 of 165** targets, median TM 0.37.
- **Similarity decides:** 30 of 47 seen targets right, 25 of 70 related, **1 of 48 novel**
  (ρ = 0.64 between `max_tm` and TM). Structural similarity matters; sequence identity adds
  nothing once it is known.
- **Rarely beats a template:** closer to the native than the nearest earlier structure for only
  16 of 165 targets.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.85 there);
  the tertiary contacts mostly are not (non-canonical INF 0.22).
- **Confidence:** pTM tracks accuracy (ρ = 0.81) but is cautious: none of the 12 targets with
  pTM ≥ 0.5 is wrong, but 44 of the 56 right folds score below 0.5.
- **Cost:** 8.1 h on one V100S, peak 6.5 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 165 (118 MVP + 47 extended) in 111 clusters at 90% identity |
| Similarity groups (`max_tm` at 2021-09-30) | 48 novel · 70 related · 47 seen |
| Median TM · right folds | 0.37 · 56 (34%) |
| Base pairs, median INF | 0.89 canonical · 0.22 non-canonical · 0.70 all |
| Spearman ρ with TM | `max_tm` 0.64 · `max_seqid` 0.45 · length 0.18 (p = 0.02) · pTM 0.81 · pLDDT 0.45 |
| Runtime · peak memory · failures | 8.1 h (median 77 s per target) · 6.5 GB · 0 of 495 runs |

## 1. Accuracy by similarity

![AF3 TM-score by similarity group](figures/af3_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 48 | 0.26 | 1 (2%) | 0.28 |
| related | 70 | 0.41 | 25 (36%) | 0.36 |
| seen | 47 | 0.49 | 30 (64%) | 0.42 |

Being released after the cutoff does not make an RNA new: 47 targets are near-copies of an
earlier structure (`max_tm` up to 0.998 for the group II introns,
[distribution](figures/max_tm_distribution.png)). Novel and seen differ clearly (Mann–Whitney
p = 7 × 10⁻¹⁴), and the trend survives every check:

| Check | Result (novel → related → seen) |
|---|---|
| One value per 90% cluster (111 clusters) | median TM 0.25 → 0.41 → 0.59; right 1 of 38, 20 of 47, 19 of 26 |
| Length and homomers in one model | only `max_tm` matters (coefficient 0.56, p = 3 × 10⁻¹⁷); length p = 0.16, homomer p = 0.48 |
| Monomers only | median TM 0.24 → 0.40 → 0.49; right 0 of 21, 14 of 41, 25 of 37 |
| Related/seen boundary at 0.65 or 0.75 | seen still higher: 0.47 vs 0.41 (p = 0.004); 0.50 vs 0.42 (p = 1 × 10⁻⁴) |
| `max_seqid` and `max_tm` together | only `max_tm` matters (p = 2 × 10⁻¹⁰; `max_seqid` p = 1.0) |
| MVP vs extended targets | median TM 0.37 vs 0.39; right 40 of 118 vs 16 of 47 |

**Per target:**
- **Best:** sarcin–ricin loop fragments (7QP2, TM 0.87; 7QSH, 0.73), the glycine riboswitch
  (9N3I, 0.86) and tRNAs (0.69–0.84).
- **Known fold, still wrong:** three Tetrahymena group I intron states (`max_tm` 0.88–0.93, TM
  0.33 to just under 0.45), three class III preQ1 riboswitch mutants (`max_tm` 0.81–0.99, TM
  0.39–0.44) and the four c-di-GMP-II riboswitches (`max_tm` 0.73–0.75, TM 0.28–0.44).
- **Worst:** short repeats and G-quadruplexes, such as a 23-nt (GU)₁₁G repeat (7MKT, TM 0.10) and
  two G-quadruplexes (7SXP, 8UTG; 0.12–0.14).

## 2. Against the nearest earlier structure

![AF3 TM-score against max_tm](figures/af3_vs_nearest_structure.png)

- **149 of 165** predictions are further from the native than the closest earlier structure
  (median shortfall 0.17 TM). AF3 recovers part of what a template would give, not more.
- **The 16 above the line** are compact, well-studied folds: six mascRNA/menRNA structures, the
  glycine riboswitch (TM 0.86), a ZTP riboswitch, an RNA device, three RNA scaffolds, three
  tRNAs and a guanidine-I riboswitch from the extended set.
- **Clear failures:** the four *Geobacillus* RNase P conformers (TM 0.14–0.18, `max_tm`
  0.63–0.66) and the five raiA RNAs (novel, TM 0.14–0.22).

## 3. Confidence

![AF3 confidence against accuracy](figures/af3_confidence.png)

- **pTM tracks accuracy:** ρ = 0.81. None of the 12 targets with pTM ≥ 0.5 is wrong.
- **Under-confident:** 44 of the 56 right folds have pTM < 0.5 (median pTM 0.34 overall); no
  target reaches 0.7.
- **pTM falls with novelty:** median 0.42 for seen, 0.28 for novel. A low pTM usually means no
  close template.
- **pLDDT is less useful** (ρ = 0.45).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 48 | 0.55 | 0.81 | 0.00 |
| related | 70 | 0.70 | 0.90 | 0.25 |
| seen | 47 | 0.76 | 0.94 | 0.38 |

- **Helices:** canonical INF 0.97 on right folds, still 0.85 on wrong ones (79 of 109 wrong
  folds ≥ 0.7). A wrong fold usually has the right helices, arranged wrongly.
- **Tertiary contacts:** non-canonical INF 0.51 on right folds, 0.09 on wrong ones.
- **No pair within the chain:** seven targets are one strand of a duplex or have no
  intramolecular pair in the native (23JY, 9VSN, 8TSV, 8VFS, 7EDL, 7EDN, 7VFT), so any predicted
  pair is wrong and their INF is 0.

## 5. Local accuracy, pseudoknots and intervals

Intervals are 95% bootstrap intervals that resample 90% sequence clusters (`src/rnadata/bootstrap.py`), because near-identical targets are not independent. The curves and breakdowns describe association with similarity, not memorisation.

- **Overall:** median TM 0.37 [0.33–0.42]; right fold 56 of 165 (34%, 25–43%).

| Group | Targets | Median TM | Right fold | Median lDDT (all atoms) |
|---|---|---|---|---|
| novel | 48 | 0.26 [0.22–0.30] | 1 of 48 (2%, 0–7%) | 0.62 |
| related | 70 | 0.41 [0.34–0.45] | 25 of 70 (36%, 23–50%) | 0.64 |
| seen | 47 | 0.49 [0.44–0.64] | 30 of 47 (64%, 46–83%) | 0.69 |

- **lDDT** (our implementation, `src/rnadata/lddt.py`; RNAdvisor was not used): median 0.65 all-atom and 0.65 on C3' atoms. Right folds 0.76, wrong folds 0.60; ρ(lDDT, TM) = 0.71. lDDT credits correct local geometry that a wrong global fold hides.
- **Sequence-identity axis** (`similarity_curves.tsv`): median TM 0.30 [0.27–0.31] for the 75 targets with no MMseqs2 hit against 0.45 [0.32–0.60] for the 42 with identity ≥ 0.9; the two intervals do not overlap. Bins of 5–15 targets have wide intervals.
- **Structure axis:** the same curve against max_tm is the figure below; the table above uses its three groups.

![AF3 median TM by both similarity axes](figures/af3_similarity_curves.png)

- **Pseudoknots** (two crossing canonical helices in the native): 76 of 165 targets. Median TM 0.37 [0.31–0.42] with one, 0.38 [0.31–0.46] without. Of the 76 with one, the prediction has a pseudoknot for 83% and forms a median 90% of the native pseudoknot pairs.
- **Breakdowns by length, Rfam family and type, context, method and resolution filter** are in `results/comparison/breakdowns.tsv`, compared across models in [robustness_results.md](../comparison/robustness_results.md).

## 6. Runtime and errors

![AF3 runtime by target length](figures/af3_runtime.png)

- **Time:** 8.1 h for 165 targets, 4.3 h of it GPU inference. One process runs every target and
  reuses its compilation, so time rises with length in steps (median 67 s at 20–40 nt, 543 s at
  301–500 nt).
- **Memory:** peak 6.5 GB on 9QU7 (396 nt); 3.8 GB on every other target, so a 16 GB GPU is
  enough.
- **Errors:** all 495 runs (165 × 3 seeds) succeeded. A first attempt at the 15 targets added on
  2026-12-11 stopped before starting the model, because the AF3 Python environment was missing
  on the cluster; they ran after it was reinstalled, and the log keeps only the successful runs. Setup and V100 settings are in
  [models/af3/README.md](../../models/af3/README.md).

## Caveats

1. **Single-sequence mode.** AF3's published RNA results use MSAs, so these numbers are a lower
   bound.
2. **Homomers were predicted as one chain.** 66 of the 165 targets are homomers, over half of the
   novel group; the monomer-only check gives the same trend.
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
| `lddt.tsv` | lDDT (all atoms and C3') per target |
| `af3_runs.tsv`, `versions.txt` | One row per target and seed: timings, GPU memory, exit code; AF3 version and weights hash |
| `single_seq/` | Top-ranked prediction per target, with its confidences |
| `figures/` | The figures above, including `af3_similarity_curves.png` (both similarity axes) |

```
python -m rnadata af3-collect "$AF3_OUT/single_seq/runs" --condition single_seq
python -m rnadata score af3
python evaluation/model_analysis.py af3
python evaluation/base_pairs.py af3
python evaluation/lddt.py af3
```
