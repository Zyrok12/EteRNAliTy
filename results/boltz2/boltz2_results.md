# Boltz-2 on post-cutoff RNA

*Brief 1 · 127 targets (118 MVP + 9 extended) · `boltz` 2.2.1, training cutoff 2023-06-01 · no
MSA, no templates · definitions in
[How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **58 of 127** targets, median TM 0.42.
- **Similarity decides, steeply:** 23 of 31 seen targets right (median TM 0.76), 35 of 61
  related, **0 of 35 novel** (ρ = 0.67 between `max_tm` and TM). Sequence identity adds nothing
  once structural similarity is known.
- **Sometimes beats a template:** closer to the native than the nearest earlier structure for
  21 of 127 targets, mostly compact well-studied folds and large introns.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.87 there);
  the tertiary contacts mostly are not (non-canonical INF 0.22).
- **Confidence:** pTM tracks accuracy (ρ = 0.82). 9 of the 58 targets with pTM ≥ 0.5 are wrong,
  nearly all short.
- **Cost:** 7.2 h on one V100S, peak 6.2 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 127 (118 MVP + 9 extended) in 89 clusters at 90% identity |
| Similarity groups (`max_tm` at 2023-06-01) | 35 novel · 61 related · 31 seen |
| Median TM · right folds | 0.42 · 58 (46%) |
| Base pairs, median INF | 0.93 canonical · 0.22 non-canonical · 0.74 all |
| Spearman ρ with TM | `max_tm` 0.67 · `max_seqid` 0.45 · length 0.19 (p = 0.03) · pTM 0.82 · pLDDT 0.55 |
| Runtime · peak memory · failures | 7.2 h (median 161 s per target) · 6.2 GB · 0 of 381 calls |

## 1. Accuracy by similarity

![Boltz-2 TM-score by similarity group](figures/boltz2_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 35 | 0.28 | 0 (0%) | 0.39 |
| related | 61 | 0.49 | 35 (57%) | 0.51 |
| seen | 31 | 0.76 | 23 (74%) | 0.58 |

Being released after the cutoff does not make an RNA new: 31 targets are near-copies of an
earlier structure ([distribution](figures/max_tm_distribution.png)). Novel and seen differ
clearly (Mann–Whitney p = 1 × 10⁻⁹), and the trend survives every check:

| Check | Result (novel → related → seen) |
|---|---|
| One value per 90% cluster (89 clusters) | median TM 0.27 → 0.48 → 0.72; right 0 of 29, 23 of 40, 16 of 20 |
| Length and homomers in one model | only `max_tm` matters (coefficient 0.83, p = 7 × 10⁻¹⁷); length p = 0.36, homomer p = 0.78 |
| Monomers only | median TM 0.23 → 0.50 → 0.77; right 0 of 11, 21 of 36, 19 of 25 |
| Related/seen boundary at 0.65 or 0.75 | seen still higher: 0.58 vs 0.46 (p = 0.001); 0.81 vs 0.48 (p = 1 × 10⁻⁶) |
| `max_seqid` and `max_tm` together | only `max_tm` matters (p = 3 × 10⁻¹³; `max_seqid` p = 0.6) |
| MVP vs extended targets | median TM 0.43 vs 0.31; right 55 of 118 vs 3 of 9 |

**Per target:**
- **Best:** five group II introns (TM 0.96–0.98), all with near-copies before the cutoff, and four
  Tetrahymena ribozyme structures (0.90–0.92), two of them scaffolds with no near-copy (`max_tm`
  0.55–0.56).
- **Known fold, still wrong:** 8 of the 31 seen targets, among them the methyltransferase
  ribozyme 8ZAU (TM 0.38, `max_tm` 0.96), the T4 *td* introns (0.23–0.29), two class III preQ1
  riboswitch mutants (0.35–0.41) and a cobalamin riboswitch dimer strand from the extended set
  (8SA3, 0.31).
- **Worst:** a 21-nt G-quadruplex (8UTG, TM 0.14), the GOLLD RNA (9LEE, 0.16), the CboIStron
  intron (9XRD, 0.17) and the raiA RNAs (0.18–0.23), all novel except the intron.

## 2. Against the nearest earlier structure

![Boltz-2 TM-score against max_tm](figures/boltz2_vs_nearest_structure.png)

- **106 of 127** predictions are further from the native than the closest earlier structure
  (median shortfall 0.12 TM).
- **The 21 above the line:** six mascRNA/menRNA structures, three Tetrahymena-scaffolded RNAs
  (TM 0.80–0.91 against `max_tm` 0.50–0.56), four group II introns, HIV TAR, a ZTP riboswitch, a
  tRNA, an RNA device, two enterovirus cloverleaf RNAs from the extended set, and two novel
  targets just above their low bar.
- **Largest shortfall:** seen targets it still gets wrong, such as 8ZAU (0.58 TM below its
  near-copy).

## 3. Confidence

![Boltz-2 confidence against accuracy](figures/boltz2_confidence.png)

- **pTM tracks accuracy:** ρ = 0.82, median pTM 0.49. It falls from 0.58 for seen targets to
  0.39 for novel ones.
- **Over-confident sometimes:** 9 of the 58 targets with pTM ≥ 0.5 are wrong, with pTM
  0.51–0.58 and TM 0.26–0.44. Eight are aptamers, riboswitches or scaffolds of 160 nt or less;
  the ninth is the 210-nt cobalamin riboswitch dimer strand 8SA3.
- **Under-confident sometimes:** 9 of the 69 targets with pTM < 0.5 are right, such as 8TJX (TM
  0.91, pTM 0.49) and the coxsackievirus cloverleaf (8SP9, TM 0.70, pTM 0.49).
- **pLDDT is less useful** (ρ = 0.55).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 35 | 0.60 | 0.83 | 0.07 |
| related | 61 | 0.72 | 0.93 | 0.22 |
| seen | 31 | 0.81 | 0.97 | 0.52 |

- **Helices:** canonical INF 0.97 on right folds, still 0.87 on wrong ones (52 of 69 wrong folds
  ≥ 0.7).
- **Tertiary contacts:** non-canonical INF 0.52 on right folds, 0.07 on wrong ones.
- **Single strands of a duplex** (23JY, 9VSN, 8TSV, 8VFS) have no pair within the chain, so their
  INF is 0.

## 5. Local accuracy, pseudoknots and intervals

Intervals are 95% bootstrap intervals that resample 90% sequence clusters (`src/rnadata/bootstrap.py`), because near-identical targets are not independent. The curves and breakdowns describe association with similarity, not memorisation.

- **Overall:** median TM 0.42 [0.36–0.52]; right fold 58 of 127 (46%, 34–57%).

| Group | Targets | Median TM | Right fold | Median lDDT (all atoms) |
|---|---|---|---|---|
| novel | 35 | 0.28 [0.23–0.32] | 0 of 35 (0%, 0–0%) | 0.63 |
| related | 61 | 0.49 [0.37–0.55] | 35 of 61 (57%, 40–73%) | 0.70 |
| seen | 31 | 0.76 [0.50–0.85] | 23 of 31 (74%, 54–93%) | 0.79 |

- **lDDT** (our implementation, `src/rnadata/lddt.py`; RNAdvisor was not used): median 0.70 all-atom and 0.73 on C3' atoms. Right folds 0.80, wrong folds 0.63; ρ(lDDT, TM) = 0.82. lDDT credits correct local geometry that a wrong global fold hides.
- **Sequence-identity axis** (`similarity_curves.tsv`): median TM 0.34 [0.27–0.42] for the 59 targets with no MMseqs2 hit against 0.55 [0.33–0.81] for the 28 with identity ≥ 0.9; the two intervals overlap. Bins of 5–15 targets have wide intervals.
- **Structure axis:** the same curve against max_tm is the figure below; the table above uses its three groups.

![Boltz-2 median TM by both similarity axes](figures/boltz2_similarity_curves.png)

- **Pseudoknots** (two crossing canonical helices in the native): 66 of 127 targets. Median TM 0.42 [0.33–0.55] with one, 0.44 [0.35–0.52] without. Of the 66 with one, the prediction has a pseudoknot for 89% and forms a median 100% of the native pseudoknot pairs.
- **Breakdowns by length, Rfam family and type, context, method and resolution filter** are in `results/comparison/breakdowns.tsv`, compared across models in [robustness_results.md](../comparison/robustness_results.md).

## 6. Runtime and errors

![Boltz-2 runtime by target length](figures/boltz2_runtime.png)

- **Time:** 7.2 h for 127 targets. Each seed is its own call and reloads the model, so up to
  ~150 nt a target takes about 160 s whatever its length (379 s median at 301–500 nt).
- **Memory:** peak 6.2 GB (9C6J, 495 nt).
- **Errors:** all 381 calls (127 × 3 seeds) succeeded first time. The 9 extended targets ran on
  2026-12-11 after the environment was reinstalled with the same versions (`boltz` 2.2.1,
  PyTorch 2.14.1). A first, broken reinstall failed at import before any prediction; it was
  rebuilt from a clean cache and the log keeps only the successful runs. Setup fixes and V100
  settings are in [models/README.md](../../models/README.md).

## Caveats

1. **Homomers were predicted as one chain.** 55 of the 127 targets are homomers, two-thirds of
   the novel group; the monomer-only check gives the same trend.
2. **TM-score is harsh on very short RNAs:** the 33-nt theophylline aptamer 9JA7 is 1.9 Å RMSD
   from the native but has TM 0.38.
3. **No MSA** is Boltz-2's normal mode for RNA, so this is not a reduced setting.
4. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches (22MT, 22MW,
   22MX, 22MZ) have `max_seqid` 0 but `max_tm` 0.73–0.75 against the same class from another
   species.
5. **Few extended targets:** Boltz-2's cutoff is the MVP date, so only 9 RNAs deposited before it
   were released after it.
6. **Correlation, not proof of memorisation.** Well-studied families may also be easier to fold.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `lddt.tsv` | lDDT (all atoms and C3') per target |
| `boltz2_runs.tsv`, `versions.txt` | One row per target and seed: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above, including `boltz2_similarity_curves.png` (both similarity axes) |

```
bash models/run.sh boltz2                   # on MyDocker; collects into results/boltz2/
python -m rnadata score boltz2
python evaluation/model_analysis.py boltz2
python evaluation/base_pairs.py boltz2
python evaluation/lddt.py boltz2
```
