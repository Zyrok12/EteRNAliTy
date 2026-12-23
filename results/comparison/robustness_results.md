# Similarity curves, breakdowns and robustness checks

Companion to [final_results.md](final_results.md). It covers what the brief asks for beyond the
headline accuracy: both similarity curves with bootstrap intervals, paired differences with
intervals, lDDT, and breakdowns by length, Rfam family, pseudoknot, cutoff rule and resolution.
Every model is judged on its own targets (released on or after its own training cutoff) and its
similarity is measured against structures released before that cutoff, so columns describe
different target sets; the pairwise table compares like with like. Section 8 runs the brief's own
primary set (monomers deposited on or after 2023-06-01). A right fold is TM > 0.45, strictly.

**How to read the intervals.** Each interval is a 95% percentile bootstrap interval that resamples
whole 90% sequence clusters (`src/rnadata/bootstrap.py`, 5,000 resamples, fixed seed), because
near-identical targets (11 group I intron chains, 6 mascRNA/menRNA, 5 raiA, …) are not independent.
A bin with fewer than 5 targets has no interval. The tests are exploratory: there are many, none is
corrected for multiple testing, and the factors overlap (pseudoknots, cryo-EM and long RNAs go
together). Everything here is association with similarity, not evidence of memorisation.

## 1. Accuracy against both similarity axes

Median TM-score of each model, with its 95% interval and the number of targets in the bin.
Figure: [similarity_curves.png](similarity_curves.png) (one row per axis, one column per model).

![Median TM by sequence identity and by TM-score to earlier structures](similarity_curves.png)

**Sequence identity** (MMseqs2 identity to the closest chain released before the cutoff; "no hit"
means MMseqs2 found no alignment):

| Max sequence identity | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| no hit | 0.30 [0.27–0.31] (n=75) | 0.34 [0.27–0.42] (n=59) | 0.30 [0.24–0.32] (n=83) | 0.44 [0.25–0.47] (n=16) | 0.37 [0.28–0.46] (n=16) |
| 0–0.3 | 0.53 [0.34–0.64] (n=15) | 0.34 [0.29–0.44] (n=11) | 0.30 [0.19–0.51] (n=17) | 0.48 [0.42–0.70] (n=5) | 0.31 [0.29–0.34] (n=5) |
| 0.3–0.5 | 0.44 [0.41–0.65] (n=13) | 0.59 [0.53–0.74] (n=11) | 0.37 [0.21–0.44] (n=13) | 0.53 (n=4) | 0.43 (n=4) |
| 0.5–0.7 | 0.49 [0.43–0.62] (n=8) | 0.75 [0.55–0.85] (n=10) | 0.48 [0.24–0.61] (n=8) | 0.46 [0.29–0.64] (n=6) | 0.25 [0.20–0.54] (n=6) |
| 0.7–0.9 | 0.57 [0.43–0.69] (n=12) | 0.51 [0.34–0.82] (n=8) | 0.48 [0.41–0.58] (n=12) | 0.67 [0.53–0.86] (n=13) | 0.49 [0.32–0.62] (n=13) |
| ≥0.9 | 0.45 [0.32–0.60] (n=42) | 0.55 [0.33–0.81] (n=28) | 0.42 [0.32–0.60] (n=50) | 0.56 [0.25–0.88] (n=19) | 0.36 [0.21–0.65] (n=19) |

**Structural similarity** (US-align TM-score to the closest structure released before the cutoff):

| Max TM-score | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| <0.35 | 0.22 [0.15–0.25] (n=15) | 0.22 [0.16–0.28] (n=8) | 0.18 [0.15–0.23] (n=15) | – | – |
| 0.35–0.45 | 0.28 [0.25–0.31] (n=33) | 0.31 [0.25–0.35] (n=27) | 0.29 [0.25–0.30] (n=39) | 0.34 (n=4) | 0.32 (n=4) |
| 0.45–0.55 | 0.40 [0.32–0.45] (n=37) | 0.44 [0.35–0.54] (n=32) | 0.35 [0.31–0.41] (n=44) | 0.46 [0.25–0.48] (n=13) | 0.30 [0.21–0.49] (n=13) |
| 0.55–0.7 | 0.42 [0.29–0.58] (n=33) | 0.55 [0.27–0.58] (n=29) | 0.35 [0.25–0.47] (n=34) | 0.59 [0.27–0.67] (n=18) | 0.41 [0.21–0.62] (n=18) |
| 0.7–0.85 | 0.47 [0.39–0.66] (n=23) | 0.51 [0.41–0.79] (n=18) | 0.43 [0.38–0.60] (n=23) | 0.54 [0.39–0.73] (n=18) | 0.42 [0.28–0.52] (n=18) |
| ≥0.85 | 0.50 [0.47–0.68] (n=24) | 0.90 [0.76–0.98] (n=13) | 0.55 [0.37–0.76] (n=28) | 0.88 [0.44–0.94] (n=10) | 0.39 [0.24–0.81] (n=10) |

- **Structure axis:** for every model the median TM rises with max_tm. AF3 goes from 0.22 below 0.35
  to 0.50 at 0.85 and above, Boltz-2 from 0.22 to 0.90, Chai-1 from 0.18 to 0.55. The lowest bin
  and the highest bin have non-overlapping intervals for AF3, Boltz-2 and Chai-1. The middle bins
  overlap and the rise is not smooth.
- **Sequence axis:** the association is weaker. Targets with no MMseqs2 hit are the lowest bin for AF3
  (0.30 [0.27–0.31]), Chai-1 (0.30 [0.24–0.32]) and, level with the 0–0.3 bin, Boltz-2 (0.34 [0.27–0.42]). Above that the bins
  are noisy (5–15 targets each) and not monotone; AF3 and Chai-1 are lower at identity ≥ 0.9 than at
  0.7–0.9. Sequence identity says less about the fold than structural similarity does.
- **Protenix and OpenFold3** have 63 targets and almost none with max_tm below 0.45, so their lowest
  bins are empty or hollow and the curves cover only the related-to-seen range.
- **Main endpoint of the brief** (median TM per tool in each similarity bin, with intervals) is the
  two tables above; the three-group version is in each model's report, section 5.

## 2. Paired comparisons between tools

Each pair is compared on the targets judged for both. The interval is a bootstrap of the paired
TM difference a − b (mean and median), resampling 90% clusters; the p-value is a paired Wilcoxon
test on targets. Positive means the first model is better.

| Pair (a − b) | Shared | Median TM a / b | Right fold a / b | Mean difference [95% interval] | Median difference [95% interval] | Wilcoxon p |
|---|---|---|---|---|---|---|
| AF3 − Boltz-2 | 127 | 0.36 / 0.42 | 42 / 57 | -0.074 [-0.107, -0.041] | -0.042 [-0.071, -0.012] | <0.001 |
| AF3 − Chai-1 | 164 | 0.37 / 0.33 | 56 / 40 | +0.038 [+0.010, +0.067] | +0.030 [+0.007, +0.058] | <0.001 |
| AF3 − Protenix | 63 | 0.33 / 0.49 | 18 / 37 | -0.144 [-0.194, -0.094] | -0.125 [-0.191, -0.074] | <0.001 |
| AF3 − OpenFold3 | 63 | 0.33 / 0.36 | 18 / 24 | -0.027 [-0.097, +0.048] | -0.027 [-0.063, -0.003] | 0.081 |
| Boltz-2 − Chai-1 | 127 | 0.42 / 0.32 | 57 / 26 | +0.118 [+0.086, +0.155] | +0.083 [+0.056, +0.108] | <0.001 |
| Boltz-2 − Protenix | 63 | 0.39 / 0.49 | 23 / 37 | -0.076 [-0.125, -0.031] | -0.047 [-0.079, -0.020] | <0.001 |
| Boltz-2 − OpenFold3 | 63 | 0.39 / 0.36 | 23 / 24 | +0.042 [-0.029, +0.118] | +0.010 [-0.022, +0.040] | 0.301 |
| Chai-1 − Protenix | 63 | 0.33 / 0.49 | 13 / 37 | -0.184 [-0.244, -0.126] | -0.135 [-0.238, -0.080] | <0.001 |
| Chai-1 − OpenFold3 | 63 | 0.33 / 0.36 | 13 / 24 | -0.067 [-0.122, -0.019] | -0.052 [-0.098, -0.005] | <0.001 |
| Protenix − OpenFold3 | 63 | 0.49 / 0.36 | 37 / 24 | +0.117 [+0.061, +0.184] | +0.080 [+0.040, +0.129] | <0.001 |

- **Clear differences** (interval excludes 0 for mean and median, Wilcoxon p < 0.001): Boltz-2 beats
  AF3 and Chai-1; AF3 beats Chai-1; Protenix beats AF3, Boltz-2, Chai-1 and OpenFold3.
- **Not separated:** AF3 against OpenFold3 (mean interval spans 0, Wilcoxon p = 0.081) and Boltz-2
  against OpenFold3 (both intervals span 0, p = 0.30), on 63 targets.
- **Chai-1 against OpenFold3:** the Wilcoxon p is below 0.001 and both intervals exclude 0, but the
  median interval ends at −0.005.

## 3. lDDT

lDDT compares inter-residue distances within 15 Å and needs no superposition (our implementation,
`src/rnadata/lddt.py`, tested in `tests/test_lddt.py`; RNAdvisor v2 is a Docker wrapper and was not
installed, so the numbers were not cross-checked against it).

| Model | Targets | lDDT all atoms | lDDT C3' | right folds | wrong folds | ρ(lDDT, TM) | novel | related | seen |
|---|---|---|---|---|---|---|---|---|---|
| AF3 | 165 | 0.65 | 0.65 | 0.76 | 0.60 | 0.71 | 0.62 | 0.64 | 0.69 |
| Boltz-2 | 127 | 0.70 | 0.73 | 0.80 | 0.63 | 0.82 | 0.63 | 0.70 | 0.79 |
| Chai-1 | 183 | 0.63 | 0.66 | 0.78 | 0.56 | 0.75 | 0.59 | 0.63 | 0.69 |
| Protenix | 63 | 0.74 | 0.78 | 0.82 | 0.56 | 0.79 | 0.75 | 0.73 | 0.76 |
| OpenFold3 | 63 | 0.68 | 0.70 | 0.79 | 0.48 | 0.82 | 0.69 | 0.70 | 0.62 |

- **Local geometry survives wrong folds:** the median lDDT of a wrong fold (TM ≤ 0.45) is 0.48–0.63,
  against 0.76–0.82 for right folds.
- **Agreement with TM:** ρ(lDDT, TM) is 0.71–0.82.
- **By similarity group**, lDDT changes less than TM does (Boltz-2: 0.63, 0.70, 0.79 against TM
  0.28, 0.49, 0.76), because a model keeps the local helices of an RNA it has not seen.

## 4. Breakdowns

Median TM [95% interval] (n). The tests at the end of this section are in the last table.

**Length.**

| Length (nt) | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| 20–40 | 0.27 [0.23–0.38] (n=29) | 0.27 [0.22–0.35] (n=18) | 0.30 [0.23–0.42] (n=32) | 0.35 [0.21–0.63] (n=6) | 0.32 [0.21–0.70] (n=6) |
| 41–80 | 0.38 [0.31–0.43] (n=62) | 0.50 [0.42–0.55] (n=49) | 0.35 [0.32–0.39] (n=68) | 0.57 [0.47–0.66] (n=21) | 0.48 [0.34–0.62] (n=21) |
| 81–150 | 0.44 [0.36–0.59] (n=27) | 0.37 [0.35–0.56] (n=18) | 0.38 [0.30–0.55] (n=36) | 0.50 [0.38–0.57] (n=8) | 0.43 [0.34–0.49] (n=8) |
| 151–300 | 0.37 [0.23–0.64] (n=21) | 0.34 [0.23–0.70] (n=21) | 0.25 [0.18–0.42] (n=21) | 0.62 [0.42–0.79] (n=15) | 0.31 [0.27–0.34] (n=15) |
| 301–500 | 0.40 [0.18–0.60] (n=26) | 0.80 [0.24–0.97] (n=21) | 0.34 [0.18–0.72] (n=26) | 0.29 [0.24–0.93] (n=13) | 0.21 [0.17–0.76] (n=13) |

Length is associated with TM for AF3, Boltz-2, Chai-1 and OpenFold3 (p = 0.046, 0.009, 0.023, 0.020)
but not Protenix (0.40), and not as a decline: Boltz-2 is best at 301–500 nt (0.80, 12 of 21 right) and Chai-1 worst at 151–300 nt (0.25, 3 of 21 right). The shortest targets
(20–40 nt) are the lowest bin for AF3 and Boltz-2.

**Rfam type** (Rfam's own family type, `results/rfam_types.tsv`; "no Rfam family" means Infernal
found none):

| Rfam type | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| riboswitch | 0.39 [0.30–0.45] (n=22) | 0.47 [0.35–0.53] (n=22) | 0.28 [0.20–0.33] (n=22) | 0.52 [0.25–0.61] (n=13) | 0.45 [0.23–0.49] (n=13) |
| intron | 0.48 [0.34–0.64] (n=18) | 0.87 [0.29–0.98] (n=18) | 0.30 [0.18–0.91] (n=18) | 0.71 [0.42–0.93] (n=11) | 0.34 [0.29–0.76] (n=11) |
| ribozyme | 0.16 [0.15–0.40] (n=5) | 0.24 [0.23–0.38] (n=5) | 0.19 [0.18–0.20] (n=5) | 0.25 (n=4) | 0.17 (n=4) |
| tRNA | 0.59 (n=4) | 0.63 (n=4) | 0.55 (n=4) | 0.66 (n=3) | 0.52 (n=3) |
| other ncRNA gene | 0.49 [0.24–0.65] (n=14) | 0.51 [0.26–0.59] (n=14) | 0.40 [0.21–0.44] (n=14) | 0.25 (n=4) | 0.32 (n=4) |
| no Rfam family | 0.33 [0.30–0.40] (n=101) | 0.37 [0.32–0.50] (n=63) | 0.35 [0.31–0.39] (n=119) | 0.55 [0.43–0.66] (n=28) | 0.34 [0.30–0.61] (n=28) |

The type is associated with TM for every model (p = 0.002–0.036). Ribozymes (RNase P, hammerhead) are
never right (0 of 5 for AF3, Boltz-2 and Chai-1; 0 of 4 for Protenix and OpenFold3). tRNAs are the
easiest (3 or 4 right of 4 for AF3, Boltz-2 and Chai-1). Chai-1 is the lowest model on riboswitches
(1 of 22 right against 11 for Boltz-2).

**Rfam family** (families with at least 3 judged targets):

| Family (Rfam type) | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| Intron_gpI (intron) | 0.34 [0.23–0.58] (n=11) | 0.34 [0.26–0.90] (n=11) | 0.20 [0.15–0.30] (n=11) | 0.59 [0.42–0.93] (n=8) | 0.31 [0.24–0.36] (n=8) |
| group-II-D1D4-3 (intron) | 0.64 [0.47–0.68] (n=7) | 0.98 [0.79–0.98] (n=7) | 0.91 [0.61–0.92] (n=7) | 0.87 (n=3) | 0.85 (n=3) |
| mascRNA-menRNA (other ncRNA gene) | 0.65 [0.58–0.67] (n=6) | 0.60 [0.56–0.63] (n=6) | 0.43 [0.39–0.48] (n=6) | – | – |
| raiA (riboswitch) | 0.17 [0.14–0.20] (n=5) | 0.19 [0.18–0.23] (n=5) | 0.17 [0.16–0.18] (n=5) | 0.20 (n=3) | 0.20 (n=3) |
| Purine (riboswitch) | 0.42 [0.37–0.48] (n=5) | 0.54 [0.44–0.59] (n=5) | 0.24 [0.24–0.30] (n=5) | 0.61 (n=3) | 0.48 (n=3) |
| RNaseP_bact_b (ribozyme) | 0.15 (n=4) | 0.23 (n=4) | 0.18 (n=4) | 0.25 (n=4) | 0.17 (n=4) |
| c-di-GMP-II (riboswitch) | 0.33 (n=4) | 0.47 (n=4) | 0.41 (n=4) | 0.51 (n=4) | 0.52 (n=4) |
| tRNA (tRNA) | 0.59 (n=4) | 0.63 (n=4) | 0.55 (n=4) | 0.66 (n=3) | 0.52 (n=3) |
| mir-TAR (other ncRNA gene) | 0.47 (n=3) | 0.46 (n=3) | 0.44 (n=3) | – | – |

- **raiA** and **RNase P** are wrong for every model (TM ≤ 0.25).
- **group II intron D1–D4** is right for every model, Boltz-2 near-perfectly (0.98).
- **Group I introns** split the models: Protenix 0.59, AF3 and Boltz-2 0.34, OpenFold3 0.31, Chai-1 0.20 (none of its 11 right).
- Within a family the targets are variants of one RNA, so each row is far fewer than n independent
  results.

**Pseudoknots.** A target has one when two canonical helices cross (`pseudoknot_pairs` in
`evaluation/base_pairs.py`; an isolated pair is not a helix). By family this reads as expected: all
the Purine, group I intron, RNase P, PreQ1-III and raiA chains have one, the mascRNA and TAR hairpins
none. It follows length: 3% of targets up to 40 nt, 31% at 41–80, 48% at 81–150, 86% at 151–300 and
96% above 300 (AF3's judged set).

| Native | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| no pseudoknot | 0.38 [0.31–0.46] (n=89) | 0.44 [0.35–0.52] (n=61) | 0.38 [0.32–0.42] (n=99) | 0.49 [0.36–0.66] (n=21) | 0.46 [0.32–0.62] (n=21) |
| pseudoknot | 0.37 [0.31–0.42] (n=76) | 0.42 [0.33–0.55] (n=66) | 0.30 [0.24–0.36] (n=84) | 0.50 [0.41–0.64] (n=42) | 0.33 [0.24–0.45] (n=42) |

| | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| Targets whose native has a pseudoknot | 76 | 66 | 84 | 42 | 42 |
| Prediction also has a pseudoknot | 83% | 89% | 87% | 100% | 93% |
| Median share of native pseudoknot pairs formed | 90% | 100% | 75% | 100% | 78% |

- **TM:** pseudoknots go with lower TM for Chai-1 (0.30 against 0.38, p = 0.003) and OpenFold3 (0.33
  against 0.46, p = 0.042), and not for AF3, Boltz-2 or Protenix. The comparison is confounded with
  length, so it does not show that a pseudoknot is what makes the fold harder.
- **Pseudoknot formation:** when the native has one, the predictions also contain a crossing pair of
  helices 83–100% of the time and form a median 75–100% of the native pseudoknot pairs.

**Context and method.**

| Context | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| rna_monomer | 0.40 [0.33–0.46] (n=99) | 0.50 [0.38–0.58] (n=72) | 0.35 [0.31–0.42] (n=110) | 0.60 [0.38–0.70] (n=39) | 0.36 [0.29–0.56] (n=39) |
| rna_homomer | 0.32 [0.30–0.41] (n=66) | 0.36 [0.31–0.44] (n=55) | 0.32 [0.28–0.37] (n=73) | 0.47 [0.40–0.56] (n=24) | 0.36 [0.30–0.48] (n=24) |

| Method | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| X-ray | 0.37 [0.31–0.42] (n=112) | 0.45 [0.38–0.52] (n=81) | 0.34 [0.31–0.39] (n=130) | 0.48 [0.41–0.63] (n=32) | 0.47 [0.34–0.61] (n=32) |
| EM | 0.39 [0.31–0.50] (n=53) | 0.35 [0.26–0.79] (n=46) | 0.30 [0.20–0.39] (n=53) | 0.53 [0.29–0.73] (n=31) | 0.31 [0.21–0.35] (n=31) |

Monomers beat homomers for Boltz-2 (p = 0.006); Chai-1 and OpenFold3 do worse on cryo-EM targets
than on X-ray ones (p = 0.009, 0.004). The cryo-EM targets are the long RNAs (median 264 nt against 58 nt for X-ray).

**Tests** (Mann-Whitney for two levels, Kruskal-Wallis for more; levels with fewer than 3 targets
left out):

| Factor | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| context | 0.126 | 0.006 | 0.212 | 0.285 | 0.724 |
| cutoff_rule | 0.546 | 0.331 | 0.048 | 0.682 | 0.314 |
| length (nt) | 0.046 | 0.009 | 0.023 | 0.402 | 0.020 |
| method | 0.760 | 0.627 | 0.009 | 0.705 | 0.004 |
| pseudoknot in native | 0.286 | 0.707 | 0.003 | 0.994 | 0.042 |
| resolution (<= 3 vs > 3 A) | 0.475 | 0.905 | 0.814 | 0.616 | 0.312 |
| rfam_type | 0.003 | 0.010 | 0.002 | 0.008 | 0.036 |
| target_set | 0.589 | 0.331 | 0.007 | – | – |

## 5. Date-rule sensitivity

The brief makes the deposition-date rule the primary analysis and the release-date rule a
sensitivity analysis. This project adopted the release-date rule for every model on 2026-12-11
([protocol_changelog.md](../../docs/protocol_changelog.md)), because every cutoff is a PDB release
date. The two rules can be compared inside the data: the deposition rule keeps only the targets
deposited on or after the cutoff, and the extra targets of the release rule were deposited earlier
and released after it. Similarity is measured against structures released before the cutoff in both.

| Cutoff rule | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| deposited on/after cutoff (deposition rule) | 0.38 [0.33–0.43] (n=150) | 0.43 [0.36–0.52] (n=118) | 0.33 [0.30–0.38] (n=167) | 0.48 [0.27–0.66] (n=17) | 0.30 [0.19–0.61] (n=17) |
| deposited before, released on/after cutoff (release rule only) | 0.33 [0.25–0.59] (n=15) | 0.31 [0.24–0.60] (n=9) | 0.42 [0.31–0.59] (n=16) | 0.50 [0.43–0.62] (n=46) | 0.36 [0.31–0.46] (n=46) |

- **AF3, Boltz-2, Chai-1:** dropping the release-only targets (15, 9 and 16) changes the overall
  median TM by at most 0.01 (0.38 against 0.37, 0.43 against 0.42, 0.33 against 0.33) and the share
  of right folds by less than 2.5 points. The two groups differ significantly only for Chai-1
  (p = 0.048: 0.33 against 0.42).
- **Protenix and OpenFold3:** the deposition rule leaves only 17 of 63 targets, with wide intervals
  (Protenix 0.48 [0.27–0.66], OpenFold3 0.30 [0.19–0.61]). 46 of the 63 were deposited before
  2025-06-30 and released after, so these two models depend on the release-date rule. A cutoff that
  was applied to deposition dates would leave them with too few targets to say much.
- **Conclusion:** the ranking and the similarity pattern do not hinge on the rule for the three
  models trained before 2023; for the two trained to 2025-06-30 the choice decides how many
  targets there are.

## 6. Resolution filter

The primary filter is resolution ≤ 4 Å (the 184 targets range from 0.86 to 3.93 Å). Each row
keeps only the targets at or below the given resolution.

| Resolution filter (Å) | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|
| <= 2.5 | 0.38 [0.31–0.44] (n=61) | 0.50 [0.39–0.55] (n=46) | 0.36 [0.32–0.41] (n=70) | 0.61 [0.49–0.67] (n=17) | 0.49 [0.40–0.66] (n=17) |
| <= 3.0 | 0.36 [0.32–0.42] (n=127) | 0.44 [0.37–0.52] (n=95) | 0.33 [0.31–0.38] (n=139) | 0.48 [0.40–0.62] (n=44) | 0.41 [0.30–0.49] (n=44) |
| <= 3.5 | 0.37 [0.32–0.42] (n=154) | 0.43 [0.35–0.52] (n=118) | 0.33 [0.30–0.37] (n=171) | 0.47 [0.40–0.61] (n=58) | 0.34 [0.30–0.46] (n=58) |
| <= 4.0 | 0.37 [0.33–0.42] (n=165) | 0.42 [0.36–0.52] (n=127) | 0.33 [0.30–0.38] (n=183) | 0.49 [0.43–0.62] (n=63) | 0.36 [0.31–0.48] (n=63) |

The median TM does not change for AF3 (0.36–0.38) or Chai-1 (0.33–0.36). It rises as the filter
tightens for Boltz-2 (0.42 to 0.50), Protenix (0.49 to 0.61) and OpenFold3 (0.36 to 0.49), but the
intervals overlap and a test of ≤ 3 Å against > 3 Å finds no difference for any model
(p = 0.31–0.91). The conclusions do not depend on the resolution filter.

## 7. Case studies

Five targets picked by rule, not by eye (`evaluation/case_studies.py`), with the top-ranked
prediction of every model drawn on the native (C3' trace, least-squares superposition).

![Native and predicted C3' traces for five targets](case_studies.png)

| Case | Target | Length | Family | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|---|---|---|
| easy | 9QU7_A | 396 | group-II-D1D4-3 | 0.68 | 0.98 | 0.96 | 0.98 | 0.98 |
| hard | 9E75_A | 165 | raiA | 0.15 | 0.19 | 0.18 | 0.20 | 0.18 |
| split | 9X21_A | 381 | Intron_gpI | 0.39 | 0.90 | 0.24 | 0.93 | 0.24 |
| novel | 9NAK_A | 168 | tRNA | 0.52 | 0.42 | 0.37 | 0.72 | 0.52 |
| pseudoknot | 9G4J_A | 334 | group-II-D1D4-3 | 0.64 | 0.79 | 0.72 | 0.77 | 0.76 |

- **easy, 9QU7_A** (396 nt group II intron D1–D5): the target whose worst model does best. Four
  models have TM 0.96–0.98; AF3 has 0.68.
- **hard, 9E75_A** (165 nt raiA RNA): the target whose best model does worst. Every model has
  TM 0.15–0.20 with the global arrangement wrong; lDDT is 0.31–0.41.
- **split, 9X21_A** (381 nt Tetrahymena ribozyme scaffolding an sRNA, with c-di-GMP): the models
  disagree most. Boltz-2 (0.90) and Protenix (0.93) get it right; AF3 (0.39), Chai-1 and OpenFold3
  (0.24) do not. Same chain, same input, a 0.7 spread in TM.
- **novel, 9NAK_A** (168 nt RNA scaffold attached to tRNA): the best prediction of a target with no
  earlier structure of the same fold. This is borderline: its max_tm is 0.44 for AF3, Boltz-2 and
  Chai-1, just under the 0.45 line, and 0.45 for Protenix and OpenFold3 (so related there). AF3 gets
  it at TM 0.52. The target contains a tRNA domain, so "no earlier structure" is only true for the
  whole chain.
- **pseudoknot, 9G4J_A** (334 nt group II intron D1–D3): all five models are right (TM 0.64–0.79).

These are single targets chosen for contrast; they illustrate the tables, they do not support
conclusions on their own. The panels are for orientation. For publication-quality renderings, load
the native and a model in ChimeraX or PyMOL and align with US-align's own superposition.

## 8. The brief's primary analysis

The brief's MVP is Boltz-2 and Chai-1 on post-cutoff **monomers**, with the primary cutoff the
latest among the models and the cutoff applied to the **deposition** date, reported against both
similarity axes. The rest of this report judges every model on its own release-date set. This
section runs the brief's version on its own: the MVP targets that are single RNA chains
(`context = rna_monomer`) and were deposited on or after 2023-06-01, 68 targets in 46 clusters.
AF3, Boltz-2 and Chai-1 have predictions for all of them. Unlike everywhere else, similarity is
measured against structures released before 2023-06-01 for all three (Boltz-2's columns), so the
three are compared on the same targets and the same reference. Protenix and OpenFold3 have no
predictions for most of these (they ran only on targets released from 2025-06-30). Tables:
`primary_set_curves.tsv`, `primary_set_pairwise.tsv`; figure: [primary_set_curves.png](primary_set_curves.png).

![Primary set: both similarity curves](primary_set_curves.png)

| Similarity group (max_tm) | AF3 | Boltz-2 | Chai-1 |
|---|---|---|---|
| novel | 0.21 [0.17–0.31] (n=10) | 0.22 [0.19–0.34] (n=10) | 0.18 [0.16–0.29] (n=10) |
| related | 0.39 [0.31–0.44] (n=33) | 0.46 [0.34–0.55] (n=33) | 0.25 [0.21–0.36] (n=33) |
| seen | 0.51 [0.44–0.62] (n=25) | 0.77 [0.50–0.85] (n=25) | 0.47 [0.33–0.61] (n=25) |

| Max sequence identity | AF3 | Boltz-2 | Chai-1 |
|---|---|---|---|
| no hit | 0.31 [0.21–0.38] (n=21) | 0.34 [0.20–0.45] (n=21) | 0.24 [0.18–0.33] (n=21) |
| 0–0.3 | 0.34 [0.21–0.64] (n=7) | 0.29 [0.26–0.37] (n=7) | 0.20 [0.15–0.22] (n=7) |
| 0.3–0.5 | 0.44 [0.31–0.65] (n=7) | 0.62 [0.53–0.91] (n=7) | 0.31 [0.18–0.50] (n=7) |
| 0.5–0.7 | 0.47 [0.39–0.62] (n=5) | 0.85 [0.70–0.96] (n=5) | 0.58 [0.21–0.66] (n=5) |
| 0.7–0.9 | 0.50 [0.43–0.69] (n=5) | 0.55 [0.50–0.83] (n=5) | 0.42 [0.38–0.47] (n=5) |
| ≥0.9 | 0.47 [0.30–0.60] (n=23) | 0.58 [0.35–0.81] (n=23) | 0.38 [0.30–0.60] (n=23) |

| Max TM-score | AF3 | Boltz-2 | Chai-1 |
|---|---|---|---|
| <0.35 | 0.18 (n=2) | 0.21 (n=2) | 0.16 (n=2) |
| 0.35–0.45 | 0.25 [0.17–0.32] (n=8) | 0.24 [0.19–0.36] (n=8) | 0.21 [0.17–0.30] (n=8) |
| 0.45–0.55 | 0.38 [0.32–0.45] (n=17) | 0.45 [0.35–0.56] (n=17) | 0.32 [0.21–0.40] (n=17) |
| 0.55–0.7 | 0.39 [0.18–0.61] (n=16) | 0.52 [0.25–0.62] (n=16) | 0.24 [0.19–0.38] (n=16) |
| 0.7–0.85 | 0.47 [0.35–0.65] (n=14) | 0.55 [0.41–0.80] (n=14) | 0.42 [0.30–0.56] (n=14) |
| ≥0.85 | 0.58 [0.47–0.68] (n=11) | 0.90 [0.67–0.98] (n=11) | 0.59 [0.38–0.91] (n=11) |

| Pair (a − b) | Shared | Median TM a / b | Right fold a / b | a better / b better | Mean difference [95% interval] | Wilcoxon p |
|---|---|---|---|---|---|---|
| AF3 − Boltz-2 | 68 | 0.40 / 0.50 | 27 / 36 | 17 / 51 | -0.104 [-0.158, -0.053] | <0.001 |
| AF3 − Chai-1 | 68 | 0.40 / 0.32 | 27 / 18 | 44 / 24 | +0.055 [+0.004, +0.106] | 0.003 |
| Boltz-2 − Chai-1 | 68 | 0.50 / 0.32 | 36 / 18 | 64 / 4 | +0.159 [+0.112, +0.215] | <0.001 |

- **Boltz-2 is best**: median TM 0.50 and 36 of 68 right folds, against AF3 0.40 and 27, and Chai-1
  0.32 and 18. It beats AF3 on 51 of 68 targets and Chai-1 on 64.
- **None of the 10 novel targets** (`max_tm` ≤ 0.45) is a right fold for any of the three.
- **The hypothesis holds on this set for the structure axis**: the median TM rises from 0.18–0.22 for
  novel targets to 0.47–0.77 for seen ones, and for Boltz-2 to 0.90 [0.67–0.98] at `max_tm` ≥ 0.85.
  The sequence axis is again weaker and non-monotone, with 5–7 targets in most bins.
- **Same ranking as the main analysis** (Boltz-2 > AF3 > Chai-1), with wider intervals on 68 targets.

## 9. Steric clashes

A heavy-atom proxy, not MolProbity's clashscore (`src/rnadata/clash.py`, `tests/test_clash.py`):
pairs of atoms from residues at least 2 apart in the numbering that lie closer than 2.2 Å.
Without hydrogens the published clashscore cannot be reproduced, so the numbers compare the models
with each other and with the experimental structure, not with other papers. Median clashes per
1,000 heavy atoms (`clash.tsv`), on the targets new to all five models:

| | Native | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|---|
| Predictions with at least one clash | 14 of 63 | 59 | 59 | 62 | 57 | 58 |
| Median clashes per 1,000 atoms | 0.0 | 8.1 | 12.3 | 25.5 | 6.0 | 9.4 |
| Right folds | – | 5.4 | 6.4 | 13.9 | 4.2 | 4.9 |
| Wrong folds | – | 8.7 | 17.0 | 28.1 | 10.8 | 11.3 |

- **Every model clashes more than the native**, and about nine in ten of their predictions have at
  least one clash against one in five of the natives.
- **Chai-1 clashes most** (25.5 per 1,000 atoms, about three times AF3 and four times Protenix), and
  **Protenix and AF3 least**.
- **Wrong folds clash 1.6 to 2.7 times as much as right folds** in every model. The clashes are mostly
  base-on-base overlaps (C2–N1, N1–N1) between residues far apart in the sequence, as in
  collapsed or interpenetrating strands.
- On each model's own judged targets Chai-1 is again highest and Protenix and AF3 lowest (`clash.tsv`).

## What was not done

- **Seeds as a robustness check.** Only the top-ranked of the 15 candidates (3 seeds × 5 samples) is
  kept in the repository, so seed-to-seed variation cannot be computed here; the raw outputs are on
  MyDocker.
- **Protenix with and without RNA MSA.** Only the single-sequence run exists. See
  [models/README.md](../../models/README.md).
- **RNAdvisor itself** (a Docker wrapper) and MolProbity's clashscore. lDDT and INF come from our own
  code and RNApolis, and the clash numbers are a heavy-atom proxy (§9).
- **Complexes with interface metrics** (the brief's stretch goal) and **CASP17 targets** (optional).

## Files

| File | Content |
|---|---|
| `similarity_curves.tsv`, `similarity_curves.png` | both curves, every model: median TM, interval, right-fold share and its interval |
| `breakdowns.tsv` | every breakdown above with intervals, median lDDT and INF |
| `factor_tests.tsv` | the tests |
| `pairwise.tsv` | paired comparisons with Wilcoxon p and bootstrap intervals |
| `primary_set_curves.tsv`, `primary_set_curves.png`, `primary_set_pairwise.tsv` | the brief's primary analysis (68 monomers, §8) |
| `clash.tsv` | steric-clash proxy per model (§9) |
| `case_studies.png`, `case_studies.tsv` | the five case studies and every model's TM and lDDT on them |
| `../rfam_types.tsv` | Rfam type of each family (Rfam REST API, release 15.2 at download; the family labels come from Rfam 15.1) |
| `../<model>/lddt.tsv`, `../<model>/base_pairs.tsv` | lDDT and INF/pseudoknot per target |

Reproduce, after `python -m rnadata score <model>` on MyDocker for each model (`PYTHONPATH=src` on a laptop without the package installed):

```
python evaluation/base_pairs.py af3 boltz2 chai1 protenix openfold3
python evaluation/lddt.py af3 boltz2 chai1 protenix openfold3
python evaluation/compare_models.py
python evaluation/robustness.py
python evaluation/case_studies.py
```
