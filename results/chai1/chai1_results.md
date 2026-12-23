# Chai-1 on post-cutoff RNA

*Brief 1 · 183 targets (118 MVP + 65 extended) · `chai_lab` 0.6.1, training cutoff 2021-01-12 ·
no MSA, no templates · definitions in
[How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **50 of 183** targets, median TM 0.33.
- **Similarity decides:** 26 of 51 seen targets right, 23 of 78 related, **1 of 54 novel**
  (ρ = 0.59 between `max_tm` and TM). Sequence identity adds nothing once structural
  similarity is known.
- **Rarely beats a template:** closer to the native than the nearest earlier structure for only
  9 of 183 targets.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.78 there);
  the tertiary contacts mostly are not (non-canonical INF 0.12).
- **Confidence runs high:** pTM ranks the predictions well (ρ = 0.81), but 62 of the 112 targets
  with pTM ≥ 0.5 are wrong. Above 0.7, 23 of 25 are right.
- **Cost:** 20.3 h on one V100S, peak 13.4 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 183 (118 MVP + 65 extended) in 126 clusters at 90% identity |
| Similarity groups (`max_tm` at 2021-01-12) | 54 novel · 78 related · 51 seen |
| Median TM · right folds | 0.33 · 50 (27%) |
| Base pairs, median INF | 0.88 canonical · 0.12 non-canonical · 0.67 all |
| Spearman ρ with TM | `max_tm` 0.59 · `max_seqid` 0.43 · length 0.01 (p = 0.93) · pTM 0.81 · pLDDT 0.50 |
| Runtime · peak memory · failures | 20.3 h (median 332 s per target) · 13.4 GB · 0 of 549 calls |

## 1. Accuracy by similarity

![Chai-1 TM-score by similarity group](figures/chai1_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 54 | 0.26 | 1 (2%) | 0.49 |
| related | 78 | 0.35 | 23 (29%) | 0.57 |
| seen | 51 | 0.49 | 26 (51%) | 0.63 |

Being released after the cutoff does not make an RNA new: 51 targets are near-copies of an
earlier structure (`max_tm` up to 0.998 for the group II introns,
[distribution](figures/max_tm_distribution.png)). Novel and seen differ clearly (Mann–Whitney
p = 2 × 10⁻¹²), and the trend survives every check:

| Check | Result (novel → related → seen) |
|---|---|
| One value per 90% cluster (126 clusters) | median TM 0.26 → 0.36 → 0.59; right 0 of 44, 16 of 53, 18 of 29 |
| Length and homomers in one model | `max_tm` dominates (coefficient 0.59, p = 4 × 10⁻²¹); longer RNAs score slightly lower (p = 0.02); homomer p = 0.50 |
| Monomers only | median TM 0.28 → 0.32 → 0.50; right 0 of 23, 16 of 47, 21 of 40 |
| Related/seen boundary at 0.65 or 0.75 | seen still higher: 0.43 vs 0.35 (p = 4 × 10⁻⁴); 0.51 vs 0.36 (p = 8 × 10⁻⁶) |
| `max_seqid` and `max_tm` together | only `max_tm` matters (p = 5 × 10⁻¹⁰; `max_seqid` p = 0.4) |
| MVP vs extended targets | median TM 0.32 vs 0.38; right 24 of 118 vs 26 of 65 |

**Per target:**
- **Best:** four group II intron structures (TM 0.91–0.96), the SAM-I riboswitch (7EAF, 0.90)
  and the thiM riboswitch (7TDA and 7TZS, 0.80–0.82), all with near-copies before the cutoff.
- **Known fold, still wrong:** 25 of the 51 seen targets, among them seven Tetrahymena group I
  intron structures (`max_tm` 0.85–0.92, TM 0.34–0.41), four class III preQ1 riboswitch mutants
  (`max_tm` 0.81–0.99, TM 0.27–0.31) and three Azoarcus intron structures (0.42–0.43).
- **Worst:** a 23-nt (GU)₁₁G repeat (7MKT, TM 0.13), two G-quadruplexes (8UTG, 7SXP; 0.14), the
  GOLLD RNA (9LEE, 0.14) and the *Candida* group I intron (9MQT, 0.14).

## 2. Against the nearest earlier structure

![Chai-1 TM-score against max_tm](figures/chai1_vs_nearest_structure.png)

- **174 of 183** predictions are further from the native than the closest earlier structure
  (median shortfall 0.18 TM).
- **The 9 above the line**, mostly by small margins: HIV TAR (9DE6, TM 0.64 vs 0.53), an
  allo-tRNA in the ribosome A site (7URI, 0.68 vs 0.59), a GTP aptamer, the human pre-mascRNA,
  two RNA scaffolds, a sarcin–ricin loop mutant, the thiM riboswitch and the dengue stem-loop A.
- **Clear failures:** the four *Geobacillus* RNase P conformers (TM 0.15–0.21, `max_tm`
  0.63–0.66) and the five raiA RNAs (novel, TM 0.16–0.19).

## 3. Confidence

![Chai-1 confidence against accuracy](figures/chai1_confidence.png)

- **Ranking score is pTM:** for a single chain Chai-1's `aggregate_score` is 0.2 × pTM, so the
  top-ranked sample is the one with the highest pTM.
- **pTM ranks accuracy well** (ρ = 0.81) and falls with novelty (median 0.63 for seen, 0.49 for
  novel).
- **But it runs high:** every right fold has pTM ≥ 0.52, yet 62 of the 112 targets with
  pTM ≥ 0.5 are wrong, 23 of them novel. Most are aptamers, riboswitches, ribozymes and scaffolds
  of 32–284 nt.
- **pTM ≥ 0.7 is reliable:** 23 of 25 right; the exceptions are the SAMURI ribozyme (9FN2, pTM
  0.78, TM 0.29) and a designed RNA nanostructure (7JRR, pTM 0.76, TM 0.38).
- **pLDDT is less useful** (ρ = 0.50).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 54 | 0.56 | 0.76 | 0.00 |
| related | 78 | 0.65 | 0.87 | 0.09 |
| seen | 51 | 0.75 | 0.96 | 0.33 |

- **Helices:** canonical INF 0.96 on right folds, 0.78 on wrong ones (80 of 133 wrong folds
  ≥ 0.7).
- **Tertiary contacts:** non-canonical INF 0.42 on right folds, 0.06 on wrong ones.
- **No pair within the chain:** 23JY, 8TSV, 8VFS, 7EDN and 7VFT are one strand of a duplex or
  have no intramolecular pair in the native, so any predicted pair is wrong and their INF is 0.
  9VSN and 7EDL have no pair in either structure and no INF; the medians use 181 targets.

## 5. Local accuracy, pseudoknots and intervals

Intervals are 95% bootstrap intervals that resample 90% sequence clusters (`src/rnadata/bootstrap.py`), because near-identical targets are not independent. The curves and breakdowns describe association with similarity, not memorisation.

- **Overall:** median TM 0.33 [0.30–0.38]; right fold 50 of 183 (27%, 20–35%).

| Group | Targets | Median TM | Right fold | Median lDDT (all atoms) |
|---|---|---|---|---|
| novel | 54 | 0.26 [0.22–0.29] | 1 of 54 (2%, 0–6%) | 0.59 |
| related | 78 | 0.35 [0.31–0.41] | 23 of 78 (29%, 19–41%) | 0.63 |
| seen | 51 | 0.49 [0.38–0.62] | 26 of 51 (51%, 32–73%) | 0.69 |

- **lDDT** (our implementation, `src/rnadata/lddt.py`; RNAdvisor was not used): median 0.63 all-atom and 0.66 on C3' atoms. Right folds 0.78, wrong folds 0.56; ρ(lDDT, TM) = 0.75. lDDT credits correct local geometry that a wrong global fold hides.
- **Sequence-identity axis** (`similarity_curves.tsv`): median TM 0.30 [0.24–0.32] for the 83 targets with no MMseqs2 hit against 0.42 [0.32–0.60] for the 50 with identity ≥ 0.9; the two intervals overlap. Bins of 5–15 targets have wide intervals.
- **Structure axis:** the same curve against max_tm is the figure below; the table above uses its three groups.

![Chai-1 median TM by both similarity axes](figures/chai1_similarity_curves.png)

- **Pseudoknots** (two crossing canonical helices in the native): 84 of 183 targets. Median TM 0.30 [0.24–0.36] with one, 0.38 [0.32–0.42] without. Of the 84 with one, the prediction has a pseudoknot for 87% and forms a median 75% of the native pseudoknot pairs.
- **Breakdowns by length, Rfam family and type, context, method and resolution filter** are in `results/comparison/breakdowns.tsv`, compared across models in [robustness_results.md](../comparison/robustness_results.md).

## 6. Runtime and errors

![Chai-1 runtime by target length](figures/chai1_runtime.png)

- **Time:** 20.3 h for 183 targets. Time and memory jump in steps instead of growing with length,
  which fits padding every input to a fixed size:

  | Length | Targets | Median per target | Peak memory |
  |---|---|---|---|
  | up to 256 nt | 154 | 330 s | 8.4 GB |
  | 257–384 nt | 9 | 497 s | 13.4 GB |
  | 385–512 nt | 20 | 710 s | 11.5 GB |

- **Slow smoke test:** its three targets took 2.7–3.7 times as long as the same sizes in the main
  run (9QU7: 2,655 s). Their results are complete; the cause was not checked.
- **Errors:** all 549 calls (183 × 3 seeds) succeeded first time, over five jobs. Setup details
  are in [models/README.md](../../models/README.md).

## Caveats

1. **Homomers were predicted as one chain.** 73 of the 183 targets are homomers, over half of
   the novel group; the monomer-only check gives the same trend.
2. **TM-score is harsh on very short RNAs:** a near-correct 30-nt prediction can score below 0.45.
3. **Single-sequence mode:** no MSA and no templates, like every model here.
4. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches (22MT, 22MW,
   22MX, 22MZ) have `max_seqid` 0 but `max_tm` 0.73–0.75 against the same class from another
   species.
5. **Correlation, not proof of memorisation.** Well-studied families may also be easier to fold.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `lddt.tsv` | lDDT (all atoms and C3') per target |
| `chai1_runs.tsv`, `versions.txt` | One row per target and seed: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above, including `chai1_similarity_curves.png` (both similarity axes) |

```
bash models/run.sh chai1                    # on MyDocker; collects into results/chai1/
python -m rnadata score chai1
python evaluation/model_analysis.py chai1
python evaluation/base_pairs.py chai1
python evaluation/lddt.py chai1
```
