# Protenix on post-cutoff RNA

*Brief 1 · 17 MVP targets · `protenix_base_20250630_v1.0.0` (run with the `protenix` 2.0.0
package), training cutoff 2025-06-30 · no MSA, no templates · definitions in
[How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **9 of 17** targets, median TM 0.48.
- **Similarity:** the best predictions are the targets closest to earlier structures (ρ = 0.57).
  4 of 6 seen targets right, 5 of 10 related.
- **One novel target only:** 9VSN, a 23-nt duplex strand, which it gets wrong (TM 0.18). This
  set cannot show how Protenix handles new folds.
- **Base pairs:** the helices are mostly right even on wrong folds (canonical INF 0.82 there);
  the tertiary contacts mostly are not (non-canonical INF 0.32).
- **Confidence:** pTM tracks accuracy (ρ = 0.88). Every target below 0.5 is wrong; 3 of the 12
  above are wrong too.
- **Cost:** 59 min on one V100S, peak 8.3 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 17 (11 clusters at 90% identity) |
| Similarity groups (`max_tm` at 2025-06-30) | 1 novel · 10 related · 6 seen |
| Median TM · right folds | 0.48 · 9 (53%) |
| Base pairs, median INF | 0.88 canonical · 0.32 non-canonical · 0.71 all |
| Spearman ρ with TM | `max_tm` 0.57 (p = 0.02) · `max_seqid` 0.39 (p = 0.12) · length −0.09 · pTM 0.88 · pLDDT 0.40 |
| Runtime · peak memory · failures | 59 min (median 144 s per target) · 8.3 GB · 0 of 17 calls |

## 1. Accuracy by similarity

![Protenix TM-score by similarity group](figures/protenix_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 1 | 0.18 | 0 | 0.38 |
| related | 10 | 0.43 | 5 | 0.62 |
| seen | 6 | 0.61 | 4 | 0.55 |

A recent cutoff leaves few targets and few of them new
([distribution](figures/max_tm_distribution.png)). Several are variants of one RNA: four
c-di-GMP-II riboswitches, three RhoBAST aptamers, two RNase P conformers. With one novel target,
no test between groups is meaningful:

| Check | Result |
|---|---|
| One value per 90% cluster (11 clusters) | 6 of 11 right; seen clusters 0.51–0.93, the novel one 0.18 |
| Length | no effect (ρ = −0.09): 7 of 12 under 100 nt right, 2 of 5 of 200 nt or more |
| Related/seen boundary at 0.65 or 0.75 | same groups at 0.65; only 2 seen targets at 0.75 |
| `max_seqid` | follows accuracy less than `max_tm` (ρ = 0.39 vs 0.57) |

**Per target:**
- **Right:** the Azoarcus pre-tRNA intron (9X6B, TM 0.92), the Tetrahymena-scaffolded SicX sRNA
  (9X21, 0.93), the three RhoBAST aptamers (0.66–0.79), two c-di-GMP-II riboswitches
  (0.57–0.66), a pre-miR-6074 loop (23KA, 0.61) and the dopamine aptamer DGR-1B (12CJ, 0.48).
- **Wrong:** the two A9G/U55C riboswitch variants (TM 0.41–0.44, near-copies of 3Q3Z), the two
  RNase P conformers (0.22–0.29), the CboIStron group I intron (9XRD, 0.22), DGR-1A (12CI, 0.38)
  and the two short duplexes (23JY, 9VSN; 0.18–0.25).

## 2. Against the nearest earlier structure

![Protenix TM-score against max_tm](figures/protenix_vs_nearest_structure.png)

- **4 of 17** predictions are closer to the native than the nearest earlier structure: the three
  RhoBAST structures (one RNA) and the Azoarcus intron (9X6B, 0.92 vs 0.83). So two independent
  cases.
- **The other 13** fall short by a median 0.20 TM.

## 3. Confidence

![Protenix confidence against accuracy](figures/protenix_confidence.png)

- **pTM tracks accuracy:** ρ = 0.88, and all 5 targets below 0.5 are wrong. The ranking score
  is 0.2 × pTM for a single chain, so the top sample is the one with the highest pTM.
- **Over-confident sometimes:** 3 of the 12 targets with pTM ≥ 0.5 are wrong (the two variant
  riboswitches, pTM 0.51, and DGR-1A, 0.65).
- **pLDDT is less useful** (ρ = 0.40): the two wrong duplexes have pLDDT 84–90.

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 1 | 0.00 | 0.00 | 0.00 |
| related | 10 | 0.71 | 0.86 | 0.38 |
| seen | 6 | 0.76 | 0.91 | 0.33 |

- **Helices:** canonical INF 0.96 on right folds, 0.82 on wrong ones (5 of 8 wrong folds ≥ 0.7).
- **Tertiary contacts:** non-canonical INF 0.55 on right folds, 0.16 on wrong ones.
- **Single strands of a duplex** (23JY, 9VSN) have no pair within the chain, so their INF is 0.

## 5. Runtime and errors

![Protenix runtime by target length](figures/protenix_runtime.png)

- **Time:** 59 min for 17 targets. One call per target runs all three seeds; up to ~150 nt a call
  takes about 140 s whatever the length, mostly start-up (372 s median at 301–500 nt).
- **Memory:** peak 8.3 GB (9XRD, 442 nt).
- **Errors:** all 17 calls succeeded first time. Its own CUDA layer norm failed to compile on
  MyDocker, so it runs with the PyTorch one ([models/README.md](../../models/README.md)).

## Caveats

1. **17 targets is a small set:** 11 independent clusters and one novel target, so the numbers
   are descriptive only.
2. **Deposition-date rule.** Targets count as new only if deposited on or after 2025-06-30. The
   release date would give 63 targets; the group has not decided which rule to use.
3. **Homomers were predicted as one chain:** 23JY and 9VSN are one strand of a duplex.
4. **Single-sequence mode:** no MSA, so these numbers may be a lower bound.
5. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches have `max_seqid`
   0 but `max_tm` 0.73–0.75 against the same class from another species.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `protenix_runs.tsv`, `versions.txt` | One row per target: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above |

```
bash models/run.sh protenix                 # on MyDocker; collects into results/protenix/
python -m rnadata score protenix
python evaluation/model_analysis.py protenix
python evaluation/base_pairs.py protenix
```
