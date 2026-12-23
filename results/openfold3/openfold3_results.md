# OpenFold3 on post-cutoff RNA

*Brief 1 · 63 MVP targets · OpenFold3 0.5.1 with the OpenBind-0 weights
(`of3-ob-2025-06-30-174k.pt`), training cutoff 2025-06-30 · no MSA, no templates · definitions
in [How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **24 of 63** targets, median TM 0.36.
- **Length matters as much as similarity:** 17 of the 33 targets under 100 nt right, 4 of the 24
  of 200 nt or more (ρ = −0.36 with length). `max_tm` alone does not follow accuracy (ρ = 0.18),
  because many long targets with near-copies are wrong. Taken together, both matter.
- **Four novel targets only,** none right.
- **Rarely beats a template:** 5 of 63 targets, three of them one RNA.
- **Base pairs:** right folds keep the helices (canonical INF 0.98); long wrong folds lose part of
  them too (0.65). Non-canonical INF 0.16.
- **Confidence:** pTM follows accuracy less than in the other models (ρ = 0.63). 17 of the 38
  targets with pTM ≥ 0.5 are wrong; all 8 above 0.7 are right.
- **Cost:** 2.0 h on one V100S, peak 6.5 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 63 MVP (released on or after 2025-06-30) in 45 clusters at 90% identity |
| Similarity groups (`max_tm` at 2025-06-30) | 4 novel · 31 related · 28 seen |
| Median TM · right folds | 0.36 · 24 (38%) |
| Base pairs, median INF | 0.88 canonical · 0.16 non-canonical · 0.65 all |
| Spearman ρ with TM | `max_tm` 0.18 (p = 0.17) · `max_seqid` 0.08 · length −0.36 (p = 0.004) · pTM 0.63 · pLDDT 0.66 |
| Runtime · peak memory · failures | 2.0 h (median 82 s per target) · 6.5 GB · 0 of 63 calls |

## 1. Accuracy by similarity and length

![OpenFold3 TM-score by similarity group](figures/openfold3_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 4 | 0.32 | 0 | 0.56 |
| related | 31 | 0.36 | 11 (35%) | 0.50 |
| seen | 28 | 0.42 | 13 (46%) | 0.58 |

| Length | Targets | Median TM | Right fold |
|---|---|---|---|
| under 100 nt | 33 | 0.46 | 17 |
| 100–199 nt | 6 | 0.41 | 3 |
| 200 nt or more | 24 | 0.29 | 4 |

A recent cutoff leaves few new folds ([distribution](figures/max_tm_distribution.png)). The seen
group scores highest, but the long seen targets are mostly wrong, so the groups barely differ:

| Check | Result |
|---|---|
| Novel against seen | Mann–Whitney p = 0.28, on 4 novel targets |
| One value per 90% cluster (45 clusters) | median TM 0.32 → 0.40 → 0.39; right 0 of 4, 7 of 21, 10 of 20 |
| Length and homomers in one model | both matter: `max_tm` coefficient 0.54 (p = 9 × 10⁻⁴), log length −0.11 (p = 6 × 10⁻⁴); homomer p = 0.61 |
| Monomers only | median TM 0.36 → 0.34 → 0.39; right 0 of 1, 6 of 16, 10 of 22 |
| Related/seen boundary at 0.65 or 0.75 | no difference: 0.38 vs 0.37, 0.39 vs 0.37 (p = 0.47 for both) |
| `max_seqid` | does not follow accuracy (ρ = 0.08, p = 0.51) |

**Per target:**
- **Right, among others:** the *Oceanobacillus* group II introns (9QU7, TM 0.98; 9QTJ, 0.85) and a group II
  intron assembly intermediate (9G4J, 0.76), a sarcin–ricin loop (9RB4, 0.77), the 2'-dG-III
  riboswitches (0.66–0.77), the four RhoBAST aptamers (0.61–0.70), tRNA-Leu (9J4N, 0.65), three
  of the four c-di-GMP-II riboswitches (0.48–0.63) and the pre-miR-6074 loop with amiloride (23KA,
  0.62).
- **Wrong despite a near-copy:** most long seen targets, such as the Azoarcus intron structures
  (TM 0.29–0.32, `max_tm` 0.83–0.85), the SicX scaffold (9X21, 0.24, `max_tm` 0.95), the glycine
  riboswitch (9N3I, 0.27, `max_tm` 0.84), the raiA RNAs (0.18–0.23) and GOLLD (0.15–0.21).
- **Worst:** the RNase P conformers (0.15–0.21), the CboIStron intron (9XRD, 0.16), both
  dopamine aptamers (0.20–0.21) and the two short duplex strands (0.19–0.23).

## 2. Against the nearest earlier structure

![OpenFold3 TM-score against max_tm](figures/openfold3_vs_nearest_structure.png)

- **5 of 63** predictions are closer to the native than the nearest earlier structure: three
  RhoBAST structures (one RNA) and two RNA scaffolds (9NDD, 9NAK).
- **The other 58** fall short by a median 0.25 TM, most for the long near-copies: 0.71–0.75 TM
  below for GOLLD (9LEE), raiA (9E73) and the SicX scaffold (9X21).

## 3. Confidence

![OpenFold3 confidence against accuracy](figures/openfold3_confidence.png)

- **pTM follows accuracy, loosely:** ρ = 0.63, the lowest of the five models. It does not fall
  with novelty (median 0.56 for the four novel targets, 0.50 related, 0.58 seen).
- **Over-confident often:** 17 of the 38 targets with pTM ≥ 0.5 are wrong (pTM 0.52–0.69),
  among them three Azoarcus intron structures, three Anabaena tRNA-Leu intron structures, the
  glycine riboswitch, the SicX scaffold and an RNase P conformer.
- **Under-confident sometimes:** 3 of the 24 right folds have pTM < 0.5, all RNA scaffolds.
- **pTM ≥ 0.7 is reliable:** all 8 such targets are right.
- **pLDDT is slightly more informative** than pTM here (ρ = 0.66).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 4 | 0.56 | 0.76 | 0.04 |
| related | 31 | 0.71 | 0.90 | 0.13 |
| seen | 28 | 0.64 | 0.84 | 0.20 |

- **Helices only partly right on long RNAs:** canonical INF 0.98 on right folds, 0.72 on wrong
  ones (21 of 39 wrong folds ≥ 0.7). Wrong folds under 100 nt keep the helices (median 0.89);
  wrong folds of 200 nt or more lose part of them (median 0.65, range 0.48–0.88). OpenFold3 misses
  part of the long helices as well as their arrangement.
- **Tertiary contacts:** non-canonical INF 0.32 on right folds, 0.12 on wrong ones.
- **Single strands of a duplex** (23JY, 9VSN) have no pair within the chain, so their INF is 0.

## 5. Local accuracy, pseudoknots and intervals

Intervals are 95% bootstrap intervals that resample 90% sequence clusters (`src/rnadata/bootstrap.py`), because near-identical targets are not independent. The curves and breakdowns describe association with similarity, not memorisation.

- **Overall:** median TM 0.36 [0.31–0.48]; right fold 24 of 63 (38%, 23–54%).

| Group | Targets | Median TM | Right fold | Median lDDT (all atoms) |
|---|---|---|---|---|
| novel | 4 | 0.32 (n < 5, no interval) | 0 of 4 (0%) | 0.69 |
| related | 31 | 0.36 [0.25–0.49] | 11 of 31 (35%, 14–60%) | 0.70 |
| seen | 28 | 0.42 [0.29–0.56] | 13 of 28 (46%, 25–67%) | 0.62 |

- **lDDT** (our implementation, `src/rnadata/lddt.py`; RNAdvisor was not used): median 0.68 all-atom and 0.70 on C3' atoms. Right folds 0.79, wrong folds 0.48; ρ(lDDT, TM) = 0.82. lDDT credits correct local geometry that a wrong global fold hides.
- **Sequence-identity axis** (`similarity_curves.tsv`): median TM 0.37 [0.28–0.46] for the 16 targets with no MMseqs2 hit against 0.36 [0.21–0.65] for the 19 with identity ≥ 0.9; the two intervals overlap. Bins of 5–15 targets have wide intervals.
- **Structure axis:** the same curve against max_tm is the figure below; the table above uses its three groups.

![OpenFold3 median TM by both similarity axes](figures/openfold3_similarity_curves.png)

- **Pseudoknots** (two crossing canonical helices in the native): 42 of 63 targets. Median TM 0.33 [0.24–0.45] with one, 0.46 [0.32–0.62] without. Of the 42 with one, the prediction has a pseudoknot for 93% and forms a median 78% of the native pseudoknot pairs.
- **Breakdowns by length, Rfam family and type, context, method and resolution filter** are in `results/comparison/breakdowns.tsv`, compared across models in [robustness_results.md](../comparison/robustness_results.md).

## 6. Runtime and errors

![OpenFold3 runtime by target length](figures/openfold3_runtime.png)

- **Time:** 2.0 h for 63 targets, the fastest of the five. One call per target runs all three
  seeds; up to ~150 nt a call takes 70–80 s whatever the length, mostly start-up (231 s median at
  301–500 nt).
- **Memory:** peak 6.5 GB (9QTJ, 481 nt); 2.7 GB or less up to 256 nt.
- **Errors:** all 63 calls succeeded first time, over four jobs, after three setup fixes (disk
  space, input format, PyTorch without V100 kernels), described in
  [models/README.md](../../models/README.md).

## Caveats

1. **Four novel targets.** The 63 targets form 45 clusters and include several families of
   variants, so nothing can be said about new folds.
2. **Release-date rule.** A target counts if it was released on or after 2025-06-30, the date the
   OpenBind-0 training data is cut at (`docs/protocol_changelog.md`, 2026-12-11). 46 of the 63
   were deposited before that date but released after it.
3. **Homomers were predicted as one chain:** 23JY and 9VSN are one strand of a duplex.
4. **Single-sequence mode:** no MSA, so these numbers may be a lower bound.
5. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches have `max_seqid`
   0 but `max_tm` 0.73–0.75 against the same class from another species.
6. **PyTorch version:** OpenFold3 ran on the newest PyTorch built for CUDA 12.6, not the one its
   install chose. The first 17 targets ran on 2026-12-04, before the version was recorded; the
   other 46 ran on 2026-12-11 with PyTorch 2.14.1. Another build can give slightly different
   samples with the same seeds.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `lddt.tsv` | lDDT (all atoms and C3') per target |
| `openfold3_runs.tsv`, `versions.txt` | One row per target: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above, including `openfold3_similarity_curves.png` (both similarity axes) |

```
bash models/run.sh openfold3                # on MyDocker; collects into results/openfold3/
python -m rnadata score openfold3
python evaluation/model_analysis.py openfold3
python evaluation/base_pairs.py openfold3
python evaluation/lddt.py openfold3
```
