# Protenix on post-cutoff RNA

*Brief 1 · 63 MVP targets · `protenix_base_20250630_v1.0.0` (run with the `protenix` 2.0.0
package), training cutoff 2025-06-30 · no MSA, no templates · definitions in
[How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM > 0.45) for **37 of 63** targets, median TM 0.49.
- **Similarity helps, less steeply than for the other models:** 17 of 28 seen targets right, 20
  of 31 related (ρ = 0.40 between `max_tm` and TM). Several seen targets are long RNAs it still
  gets wrong.
- **Four novel targets only,** none right. This set cannot show how Protenix handles new folds.
- **Often beats a template:** closer to the native than the nearest earlier structure for 15 of
  63 targets, about eight distinct RNAs.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.83 there);
  the tertiary contacts mostly are not (non-canonical INF 0.31).
- **Confidence:** pTM tracks accuracy (ρ = 0.85). 12 of the 13 targets below 0.5 are wrong; 14
  of the 50 above are wrong too. Above 0.7, 20 of 21 are right.
- **Cost:** 3.5 h on one V100S, peak 10.1 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 63 MVP (released on or after 2025-06-30) in 45 clusters at 90% identity |
| Similarity groups (`max_tm` at 2025-06-30) | 4 novel · 31 related · 28 seen |
| Median TM · right folds | 0.49 · 37 (59%) |
| Base pairs, median INF | 0.92 canonical · 0.31 non-canonical · 0.75 all |
| Spearman ρ with TM | `max_tm` 0.40 (p = 0.001) · `max_seqid` 0.21 (p = 0.09) · length −0.01 · pTM 0.85 · pLDDT 0.59 |
| Runtime · peak memory · failures | 3.5 h (median 148 s per target) · 10.1 GB · 0 of 63 calls |

## 1. Accuracy by similarity

![Protenix TM-score by similarity group](figures/protenix_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 4 | 0.34 | 0 | 0.44 |
| related | 31 | 0.48 | 20 (65%) | 0.56 |
| seen | 28 | 0.60 | 17 (61%) | 0.67 |

A recent cutoff leaves few new folds: 59 of the 63 targets have an earlier structure with the same
fold ([distribution](figures/max_tm_distribution.png)). Seen targets score highest, but the
related group has as many right folds in proportion. With four novel targets, the checks below
are descriptive:

| Check | Result (novel → related → seen) |
|---|---|
| Novel against seen | Mann–Whitney p = 0.03, on 4 novel targets |
| One value per 90% cluster (45 clusters) | median TM 0.34 → 0.48 → 0.56; right 0 of 4, 14 of 21, 12 of 20 |
| Length and homomers in one model | only `max_tm` matters (coefficient 0.75, p = 1 × 10⁻⁴); length p = 0.17, homomer p = 0.87 |
| Monomers only | median TM 0.33 → 0.47 → 0.63; right 0 of 1, 9 of 16, 14 of 22 |
| Related/seen boundary at 0.65 or 0.75 | seen higher: 0.63 vs 0.48 (p = 0.07); 0.75 vs 0.47 (p = 0.001) |
| `max_seqid` and `max_tm` together | only `max_tm` matters (p = 0.002; `max_seqid` p = 0.7) |
| Length | no effect (ρ = −0.01): 22 of 33 under 100 nt right, 12 of 24 of 200 nt or more |

**Per target:**
- **Best:** the *Oceanobacillus* group II intron (9QU7, TM 0.98), the Tetrahymena ribozyme
  (9UTI, 0.98), three Azoarcus pre-tRNA intron structures (0.86–0.94), the Tetrahymena-scaffolded
  SicX sRNA (9X21, 0.93) and the 2'-dG-III riboswitch (9UW0, 0.88).
- **Known fold, still wrong:** 11 of the 28 seen targets, among them the three raiA RNAs (TM
  0.20–0.25, `max_tm` 0.74–0.96), the two GOLLD RNA structures (0.20–0.24) and the two T4 *td*
  introns (0.42).
- **Worst:** the 23-nt duplex strand 9VSN (0.18), the raiA and GOLLD RNAs, the CboIStron group I
  intron (9XRD, 0.22) and the four *Geobacillus* RNase P conformers (0.22–0.29).

## 2. Against the nearest earlier structure

![Protenix TM-score against max_tm](figures/protenix_vs_nearest_structure.png)

- **15 of 63** predictions are closer to the native than the nearest earlier structure: four
  RhoBAST aptamers (one RNA), a xanthine aptamer, the 2'-dG-III riboswitch, two RNA scaffolds,
  three Azoarcus intron structures, three Anabaena tRNA-Leu intron structures and the
  Tetrahymena ribozyme. That is about eight distinct RNAs, several of them long.
- **The other 48** fall short by a median 0.16 TM, most for the raiA RNAs and GOLLD (0.54–0.70
  TM below their near-copies).

## 3. Confidence

![Protenix confidence against accuracy](figures/protenix_confidence.png)

- **pTM tracks accuracy:** ρ = 0.85. The ranking score is 0.2 × pTM for a single chain, so the
  top sample is the one with the highest pTM. It falls with novelty (median 0.67 seen, 0.56
  related, 0.44 novel).
- **Below 0.5 means wrong:** 12 of the 13 targets with pTM < 0.5 are wrong; the exception is an
  RNA scaffold (9NAS, TM 0.53, pTM 0.49).
- **Over-confident sometimes:** 14 of the 50 targets with pTM ≥ 0.5 are wrong, mostly with pTM
  0.50–0.59: aptamers, riboswitch variants, two raiA RNAs, the T4 *td* introns and an Azoarcus
  intermediate (32–284 nt).
- **pTM ≥ 0.7 is reliable:** 20 of 21 right; the exception is the 33-nt theophylline aptamer
  (9JA7, pTM 0.71, TM 0.33), which TM-score judges harshly for its size.
- **pLDDT is less useful** (ρ = 0.59).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 4 | 0.67 | 0.83 | 0.04 |
| related | 31 | 0.74 | 0.92 | 0.27 |
| seen | 28 | 0.76 | 0.92 | 0.35 |

- **Helices:** canonical INF 0.97 on right folds, 0.83 on wrong ones (20 of 26 wrong folds
  ≥ 0.7). The long wrong targets keep most helices too (median 0.82 at 200 nt or more).
- **Tertiary contacts:** non-canonical INF 0.44 on right folds, 0.16 on wrong ones. Its overall
  median (0.31) is the highest of the five models.
- **Single strands of a duplex** (23JY, 9VSN) have no pair within the chain, so their INF is 0.

## 5. Local accuracy, pseudoknots and intervals

Intervals are 95% bootstrap intervals that resample 90% sequence clusters (`src/rnadata/bootstrap.py`), because near-identical targets are not independent. The curves and breakdowns describe association with similarity, not memorisation.

- **Overall:** median TM 0.49 [0.43–0.62]; right fold 37 of 63 (59%, 44–73%).

| Group | Targets | Median TM | Right fold | Median lDDT (all atoms) |
|---|---|---|---|---|
| novel | 4 | 0.34 (n < 5, no interval) | 0 of 4 (0%) | 0.75 |
| related | 31 | 0.48 [0.33–0.64] | 20 of 31 (65%, 41–86%) | 0.73 |
| seen | 28 | 0.60 [0.42–0.86] | 17 of 28 (61%, 39–80%) | 0.76 |

- **lDDT** (our implementation, `src/rnadata/lddt.py`; RNAdvisor was not used): median 0.74 all-atom and 0.78 on C3' atoms. Right folds 0.82, wrong folds 0.56; ρ(lDDT, TM) = 0.79. lDDT credits correct local geometry that a wrong global fold hides.
- **Sequence-identity axis** (`similarity_curves.tsv`): median TM 0.44 [0.25–0.47] for the 16 targets with no MMseqs2 hit against 0.56 [0.25–0.88] for the 19 with identity ≥ 0.9; the two intervals overlap. Bins of 5–15 targets have wide intervals.
- **Structure axis:** the same curve against max_tm is the figure below; the table above uses its three groups.

![Protenix median TM by both similarity axes](figures/protenix_similarity_curves.png)

- **Pseudoknots** (two crossing canonical helices in the native): 42 of 63 targets. Median TM 0.50 [0.41–0.64] with one, 0.49 [0.36–0.66] without. Of the 42 with one, the prediction has a pseudoknot for 100% and forms a median 100% of the native pseudoknot pairs.
- **Breakdowns by length, Rfam family and type, context, method and resolution filter** are in `results/comparison/breakdowns.tsv`, compared across models in [robustness_results.md](../comparison/robustness_results.md).

## 6. Runtime and errors

![Protenix runtime by target length](figures/protenix_runtime.png)

- **Time:** 3.5 h for 63 targets. One call per target runs all three seeds; up to ~150 nt a call
  takes about 140 s whatever the length, mostly start-up (359 s median at 301–500 nt).
- **Memory:** peak 10.1 GB (9QTJ, 481 nt); 4.9 GB or less up to 256 nt.
- **Errors:** all 63 calls succeeded first time, over three jobs. Its own CUDA layer norm failed
  to compile on MyDocker, so it runs with the PyTorch one
  ([models/README.md](../../models/README.md)).

## Caveats

1. **Four novel targets.** The 63 targets form 45 clusters and include several families of
   variants (four RhoBAST, four c-di-GMP-II riboswitches, four RNase P conformers, four Azoarcus
   intron structures, three raiA RNAs). Nothing can be said about new folds.
2. **Release-date rule.** A target counts if it was released on or after 2025-06-30, the date
   Protenix's training data is cut at (`docs/protocol_changelog.md`, 2026-12-11). 46 of the 63
   were deposited before that date but released after it.
3. **Homomers were predicted as one chain:** 23JY and 9VSN are one strand of a duplex.
4. **Single-sequence mode:** no MSA, so these numbers may be a lower bound.
5. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches have `max_seqid`
   0 but `max_tm` 0.73–0.75 against the same class from another species.
6. **Two runs:** the first 17 targets ran on 2026-12-04, before the PyTorch version was
   recorded; the other 46 ran on 2026-12-11 with PyTorch 2.7.1 (CUDA 12.6). Same package and
   weights.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `lddt.tsv` | lDDT (all atoms and C3') per target |
| `protenix_runs.tsv`, `versions.txt` | One row per target: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above, including `protenix_similarity_curves.png` (both similarity axes) |

```
bash models/run.sh protenix                 # on MyDocker; collects into results/protenix/
python -m rnadata score protenix
python evaluation/model_analysis.py protenix
python evaluation/base_pairs.py protenix
python evaluation/lddt.py protenix
```
