# OpenFold3 on post-cutoff RNA

*Brief 1 · 17 MVP targets · OpenFold3 0.5.1 with the OpenBind-0 weights
(`of3-ob-2025-06-30-174k.pt`), training cutoff 2025-06-30 · no MSA, no templates · definitions
in [How the models were judged](../comparison/final_results.md#how-the-models-were-judged)*

**In short:**
- **Accuracy:** right fold (TM ≥ 0.45) for **7 of 17** targets, median TM 0.30.
- **Length matters more than similarity:** 7 of the 12 targets under 100 nt right, none of the 5
  of 200 nt or more (ρ = −0.57 with length; 0.33 with `max_tm`, not significant).
- **One novel target only:** 9VSN, a 23-nt duplex strand, which it gets wrong (TM 0.19).
- **Base pairs:** right folds keep the helices (canonical INF 0.98), wrong folds lose much of
  them too (0.62). Non-canonical INF 0.15.
- **Confidence:** pTM tracks accuracy (ρ = 0.86). Every target below 0.5 is wrong; 5 of the 12
  above are wrong too.
- **Cost:** 32 min on one V100S, peak 5.5 GB, 0 failed runs.

| At a glance | |
|---|---|
| Targets | 17 (11 clusters at 90% identity) |
| Similarity groups (`max_tm` at 2025-06-30) | 1 novel · 10 related · 6 seen |
| Median TM · right folds | 0.30 · 7 (41%) |
| Base pairs, median INF | 0.71 canonical · 0.15 non-canonical · 0.48 all |
| Spearman ρ with TM | `max_tm` 0.33 (p = 0.19) · `max_seqid` −0.13 · length −0.57 (p = 0.02) · pTM 0.86 · pLDDT 0.72 |
| Runtime · peak memory · failures | 32 min (median 71 s per target) · 5.5 GB · 0 of 17 calls |

## 1. Accuracy by similarity and length

![OpenFold3 TM-score by similarity group](figures/openfold3_by_similarity.png)

| Group | Targets | Median TM | Right fold | Median pTM |
|---|---|---|---|---|
| novel | 1 | 0.19 | 0 | 0.43 |
| related | 10 | 0.22 | 4 | 0.55 |
| seen | 6 | 0.44 | 3 | 0.63 |

| Length | Targets | Median TM | Right fold |
|---|---|---|---|
| under 100 nt | 12 | 0.52 | 7 |
| 200 nt or more | 5 | 0.17 | 0 |

A recent cutoff leaves few targets and few of them new
([distribution](figures/max_tm_distribution.png)). The seen group scores highest, but length cuts
across similarity. There are no targets between 100 and 200 nt.

| Check | Result |
|---|---|
| One value per 90% cluster (11 clusters) | 3 of 11 right: the pre-miR-6074 loop, RhoBAST and the c-di-GMP-II riboswitch |
| Related/seen boundary at 0.65 or 0.75 | same groups at 0.65; only 2 seen targets at 0.75 |
| `max_seqid` | does not follow accuracy (ρ = −0.13, p = 0.61) |

**Per target:**
- **Right:** the three RhoBAST aptamers (TM 0.61–0.70), three of the four c-di-GMP-II
  riboswitches (0.48–0.63) and the pre-miR-6074 loop with amiloride (23KA, 0.62).
- **Wrong:** every long target, including two near-copies of earlier structures (9X6B, TM 0.30,
  `max_tm` 0.83; 9X21, 0.24, `max_tm` 0.95), the RNase P conformers (0.15–0.17) and the CboIStron
  intron (0.16); both dopamine aptamers (0.20–0.21); the fourth riboswitch (22MT, 0.40); the two
  short duplexes (0.19–0.23).

## 2. Against the nearest earlier structure

![OpenFold3 TM-score against max_tm](figures/openfold3_vs_nearest_structure.png)

- **3 of 17** predictions are closer to the native than the nearest earlier structure: the three
  RhoBAST structures, which are one RNA.
- **The other 14** fall short by a median 0.32 TM, most for the long near-copies (0.53 and 0.71
  TM below for 9X6B and 9X21).

## 3. Confidence

![OpenFold3 confidence against accuracy](figures/openfold3_confidence.png)

- **pTM tracks accuracy:** ρ = 0.86, and all 5 targets below 0.5 are wrong.
- **Over-confident often:** 5 of the 12 targets with pTM ≥ 0.5 are wrong: DGR-1B (0.58),
  riboswitch 22MT (0.69), the two long near-copies (0.52–0.53) and RNase P conformer 9ZGQ (0.52).
- **pLDDT is informative** (ρ = 0.72): it drops below 60 on all five long targets.

## 4. Base pairs

| Group | Targets | INF, all | INF, canonical | INF, non-canonical |
|---|---|---|---|---|
| novel | 1 | 0.00 | 0.00 | 0.00 |
| related | 10 | 0.47 | 0.68 | 0.12 |
| seen | 6 | 0.75 | 0.90 | 0.22 |

- **Helices only partly right:** canonical INF 0.98 on right folds, 0.62 on wrong ones; only 2 of
  the 10 wrong folds reach 0.7. The five long wrong targets all sit at 0.59–0.63: OpenFold3 misses
  part of the helices as well as their arrangement.
- **Tertiary contacts:** non-canonical INF 0.27 on right folds, 0.09 on wrong ones.
- **Single strands of a duplex** (23JY, 9VSN) have no pair within the chain, so their INF is 0.

## 5. Runtime and errors

![OpenFold3 runtime by target length](figures/openfold3_runtime.png)

- **Time:** 32 min for 17 targets. One call per target runs all three seeds; up to ~150 nt a call
  takes about 70 s whatever the length, mostly start-up (241 s median at 301–500 nt).
- **Memory:** peak 5.5 GB (9XRD, 442 nt).
- **Errors:** all 17 calls succeeded first time, after three setup fixes (disk space, input
  format, PyTorch without V100 kernels), described in [models/README.md](../../models/README.md).

## Caveats

1. **17 targets is a small set:** 11 independent clusters, one novel target and five long ones,
   so the numbers are descriptive only.
2. **Deposition-date rule.** Targets count as new only if deposited on or after 2025-06-30. The
   release date would give 63 targets; the group has not decided which rule to use.
3. **Homomers were predicted as one chain:** 23JY and 9VSN are one strand of a duplex.
4. **Single-sequence mode:** no MSA, so these numbers may be a lower bound.
5. **`max_seqid` misses distant relatives:** the four c-di-GMP-II riboswitches have `max_seqid`
   0 but `max_tm` 0.73–0.75 against the same class from another species.
6. **PyTorch version:** OpenFold3 ran on the newest PyTorch built for CUDA 12.6, not the one its
   install chose. Another build can give slightly different samples with the same seeds. The
   exact version was not recorded for this run.

## Files

| File | Contents |
|---|---|
| `scores.tsv` | One row per target: TM, RMSD, right fold, confidence, `max_tm`, `max_seqid`, similarity group |
| `base_pairs.tsv` | Base pairs and INF per target |
| `openfold3_runs.tsv`, `versions.txt` | One row per target: wall time, GPU memory, exit code; versions |
| `predictions.tsv`, `models/` | Top-ranked prediction per target |
| `figures/` | The figures above |

```
bash models/run.sh openfold3                # on MyDocker; collects into results/openfold3/
python -m rnadata score openfold3
python evaluation/model_analysis.py openfold3
python evaluation/base_pairs.py openfold3
```
