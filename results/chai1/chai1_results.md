# Chai-1 on post-cutoff RNA

*Brief 1 · 167 targets (118 MVP + 49 extended) · `chai_lab` 0.6.1, training cutoff 2021-01-12 ·
no MSA, no templates · definitions in
[How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **42 of 167** targets, median TM 0.33.
- **Similarity decides:** 22 of 44 seen targets right, 19 of 73 related, **1 of 50 novel**
  (ρ = 0.60 between `max_tm` and TM). Sequence identity adds nothing once structural
  similarity is known.
- **Rarely beats a template:** closer to the native than the nearest earlier structure for only
  8 of 167 targets.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.78 there);
  the tertiary contacts mostly are not (non-canonical INF 0.11).
- **Confidence runs high:** pTM ranks the predictions well (ρ = 0.81), but 56 of the 98 targets
  with pTM ≥ 0.5 are wrong. Above 0.7, 20 of 21 are right.
- **Cost:** 18.8 h on one V100S, peak 13.4 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 167 (118 MVP + 49 extended) in 114 clusters at 90% identity |
| Similarity groups (`max_tm` at 2021-01-12) | 50 novel · 73 related · 44 seen |
| Median TM · right folds | 0.33 · 42 (25%) |
| Base pairs, median INF | 0.87 canonical · 0.11 non-canonical · 0.65 all |
| Spearman ρ with TM | `max_tm` 0.60 · `max_seqid` 0.43 · length 0.04 (p = 0.58) · pTM 0.81 · pLDDT 0.48 |
| Runtime · peak memory · failures | 18.8 h (median 332 s per target) · 13.4 GB · 0 of 501 calls |

## 1. Accuracy by similarity

![Chai-1 TM-score by similarity group](figures/chai1_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 50 | 0.24 | 1 (2%) | 0.49 |
| related | 73 | 0.33 | 19 (26%) | 0.55 |
| seen | 44 | 0.46 | 22 (50%) | 0.63 |

Being deposited after the cutoff does not make an RNA new: 44 targets are near-copies of an
earlier structure (`max_tm` up to 0.998 for the group II introns,
[distribution](figures/max_tm_distribution.png)). Novel and seen differ clearly (Mann–Whitney
p = 8 × 10⁻¹²), and the trend survives every check:

| Check | Result (novel → related → seen) |
|---|---|
| One value per 90% cluster (114 clusters) | median TM 0.24 → 0.36 → 0.58; right 0 of 40, 13 of 49, 15 of 25 |
| Length and homomers in one model | `max_tm` dominates (coefficient 0.63, p = 1 × 10⁻²⁰); longer RNAs score slightly lower (p = 0.03); homomer p = 0.44 |
| Monomers only | median TM 0.25 → 0.32 → 0.46; right 0 of 22, 14 of 44, 17 of 34 |
| Related/seen boundary at 0.65 or 0.75 | seen still higher: 0.43 vs 0.33 (p = 3 × 10⁻⁴); 0.51 vs 0.35 (p = 7 × 10⁻⁶) |
| `max_seqid` and `max_tm` together | only `max_tm` matters (p = 2 × 10⁻¹⁰; `max_seqid` p = 0.4) |
| MVP vs extended targets | median TM 0.32 vs 0.38; right 24 of 118 vs 18 of 49 |

**Per target:**
- **Best:** four group II intron structures (TM 0.91–0.96), the SAM-I riboswitch (7EAF, 0.90)
  and the thiM riboswitch (7TDA, 0.82), all with near-copies before the cutoff.
- **Known fold, still wrong:** six Tetrahymena group I intron conformations (`max_tm`
  0.85–0.92, TM 0.34–0.41).
- **Worst:** a 23-nt (GU)₁₁G repeat (7MKT, TM 0.13) and two G-quadruplexes (8UTG, 7SXP; 0.14).

## 2. Against the nearest earlier structure

![Chai-1 TM-score against max_tm](figures/chai1_vs_nearest_structure.png)

- **159 of 167** predictions are further from the native than the closest earlier structure
  (median shortfall 0.17 TM).
- **The 8 above the line**, mostly by small margins: HIV TAR (9DE6, TM 0.64 vs 0.53), an
  allo-tRNA in the ribosome A site (7URI, 0.68 vs 0.59), a GTP aptamer, the human pre-mascRNA,
  two RNA scaffolds, the thiM riboswitch and the dengue stem-loop A.
- **Clear failures:** the four *Geobacillus* RNase P conformers (TM 0.15–0.21, `max_tm`
  0.63–0.66) and the five raiA RNAs (novel, TM 0.16–0.19).

## 3. Confidence

![Chai-1 confidence against accuracy](figures/chai1_confidence.png)

- **Ranking score is pTM:** for a single chain Chai-1's `aggregate_score` is 0.2 × pTM, so the
  top-ranked sample is the one with the highest pTM.
- **pTM ranks accuracy well** (ρ = 0.81) and falls with novelty (median 0.63 for seen, 0.49 for
  novel).
- **But it runs high:** every right fold has pTM ≥ 0.52, yet 56 of the 98 targets with
  pTM ≥ 0.5 are wrong, 19 of them novel. Most are aptamers, riboswitches, ribozymes and scaffolds
  of 32–168 nt.
- **pTM ≥ 0.7 is reliable:** 20 of 21 right; the exception is the SAMURI ribozyme (9FN2, pTM
  0.78, TM 0.29).
- **pLDDT is less useful** (ρ = 0.48).

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 50 | 0.53 | 0.76 | 0.00 |
| related | 73 | 0.65 | 0.86 | 0.09 |
| seen | 44 | 0.75 | 0.96 | 0.33 |

- **Helices:** canonical INF 0.96 on right folds, 0.78 on wrong ones (72 of 125 wrong folds
  ≥ 0.7).
- **Tertiary contacts:** non-canonical INF 0.43 on right folds, 0.05 on wrong ones.
- **Single strands of a duplex** (23JY, 8TSV, 8VFS, 7EDN, 7VFT) have no pair within the chain, so
  their INF is 0. 9VSN and 7EDL have no pair in either structure and no INF; the medians use 165
  targets.

## 5. Runtime and errors

![Chai-1 runtime by target length](figures/chai1_runtime.png)

- **Time:** 18.8 h for 167 targets. Time and memory jump in steps instead of growing with length,
  which fits padding every input to a fixed size:

  | Length | Targets | Median per target | Peak memory |
  |---|---|---|---|
  | up to 256 nt | 138 | 330 s | 8.4 GB |
  | 257–384 nt | 9 | 497 s | 13.4 GB |
  | 385–512 nt | 20 | 710 s | 11.5 GB |

- **Slow smoke test:** its three targets took 2.7–3.7 times as long as the same sizes in the main
  run (9QU7: 2,655 s). Their results are complete; the cause was not checked.
- **Errors:** all 501 calls (167 × 3 seeds) succeeded first time, over four jobs. Setup details
  are in [models/README.md](../../models/README.md).

## Caveats

1. **Homomers were predicted as one chain.** 67 of the 167 targets are homomers, over half of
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
| `chai1_runs.tsv`, `versions.txt` | One row per target and seed: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above |

```
bash models/run.sh chai1                    # on MyDocker; collects into results/chai1/
python -m rnadata score chai1
python evaluation/model_analysis.py chai1
python evaluation/base_pairs.py chai1
```
