# Do the predictions agree with chemical probing data?

*Brief 1 · supplementary · 14 targets with probing data · icSHAPE and SHAPE-MaP · 2026-12-10*

**Short answer:**
- **Coverage:** the check uses **14 of the 168 targets**: 8 with icSHAPE and 6 with SHAPE-MaP.
  AF3 is judged on 11 of the 14, Boltz-2 on 10 and Chai-1 on all 14. Protenix and OpenFold3 are
  judged on none. At least two more targets have partial data and are not included yet (see Data).
- **The check works:** the native structures agree with the data. The reactivity separates the
  nucleotides they leave unpaired from the paired ones with an AUC of 0.60–0.97 (median 0.75).
  The one exception is the E. coli tRNA-Val in the cell-free data (0.45).
- **Mostly the same as the native:** on 5 of AF3's 11 targets, and 5 of Boltz-2's 10, the
  prediction pairs exactly the same probed nucleotides as the native, so the AUC is identical:
  SL5, two of the three mascRNAs, one TAR structure and tRNA-Leu.
- **One clear miss:** AF3's Zika xrRNA1 (7U4A) pairs five nucleotides that react strongly in
  cells. Its AUC there drops from 0.83 (native) to 0.59.
- **Not better than the crystal overall:** both models score higher than the native on RRE
  stem-loop II (0.80 and 0.79 against 0.72) and on one of the three TAR structures. They tie on
  the second TAR structure and score lower on the third.
- **The cell is not the crystal:** the Zika stem-loop A top stem (8TSV) crystallises as a
  duplex of two chains, so the chain has no base pairs of its own. Both models fold it as a
  hairpin, which the in-cell data supports (AUC 1.0, though with only 2 unpaired nucleotides).
- **Scope:** a small, descriptive check on a few distinct RNAs, not a statistical test.

## How it was judged

| | Definition |
|---|---|
| **Probing data** | SHAPE-type reagents acylate the 2'-OH of flexible nucleotides, so unpaired nucleotides react more than paired ones. icSHAPE reads the modification as a reverse-transcription stop, SHAPE-MaP as a mutation. |
| **Mapping** | Each target is aligned to the probed transcript or genome (local alignment). Only nucleotides identical to it and with a reactivity value are used. |
| **Paired** | In a canonical base pair (cWW A-U, G-C, G-U) annotated by RNApolis, as for INF. Section "Why only canonical pairs" tests the alternative |
| **AUC** | The probability that a nucleotide the structure leaves unpaired is more reactive than one it pairs: 1 = reactivity separates them perfectly, 0.5 = chance |
| **Control** | The native structure, scored the same way |
| **Which structures** | The native, then each model's top-ranked prediction on the targets that model is judged on (Option A) |

## Data

The datasets come from GEO and RASP v2, the structure-probing database of the Zhang lab
(rasp2.zhanglab.net). The search was not exhaustive.

| Dataset | Method | Conditions | Source | Targets |
|---|---|---|---|---|
| SARS-CoV-2 genome | icSHAPE | in cells, refolded | Sun et al. 2021, *Cell* (GSE153984) | 9E9Q (SL5), 7MKY (frameshift element) |
| Zika genome | icSHAPE | in cells, refolded | Li et al. 2018, *Cell Host Microbe* | 7U4A (xrRNA1), 7LYG (stem-loop A), 8TSV (SLA top stem) |
| Human, K562 | icSHAPE | in cells, refolded | Chan et al. 2021, *NAR* | 8V1I, 8V1H, 8K2Z (mascRNA) |
| HIV-1 genome | SHAPE-MaP (1M7) | genomic RNA | Siegfried et al. 2014, *Nat Methods* | 9DE6, 9DE7, 9DE8 (TAR), 8UO6 (RRE SLII) |
| E. coli | SHAPE-MaP (1M7) | in cells, cell-free | Mustoe et al. 2018, *Cell* | 9J4N (tRNA-Leu), 7EQJ (tRNA-Val) |

**Data exists, not included yet:**
- **Dengue stem-loop A (7LYF):** 55 of its 139 nucleotides are probed in the ex-virion SHAPE-MaP
  data of Dethoff et al. Only Chai-1 is judged on it.
- **Tetrahymena ribozyme cryo-EM scaffold (8TJX):** 54 of its 440 nucleotides match the Zika xrRNA1
  region and are probed in the Zika icSHAPE data. AF3, Boltz-2 and Chai-1 are judged on it.

**No data found:**
- **Human menRNA (8K1E, 8VT5):** no reads in any of the 15 human icSHAPE datasets checked.
- **The E. coli riboswitches** (thiM, preQ1, yybP): no reads over them in the E. coli data.
- **The other targets:** no match in the datasets searched. Other studies may cover some of them.

**Construct differences:**
- Several constructs differ from the natural sequence: SL5, the frameshift element and the three
  TAR constructs have an engineered GAAA loop, 8TSV has a changed loop, and 7U4A is a mutant. The
  changed nucleotides are left out.
- TAR occurs at both ends of the HIV genome. The 3' copy is used, because the data covers it
  fully.

## Results

AUC per target and dataset:

| Target | RNA | Data | Probed nt | Native | AF3 | Boltz-2 |
|---|---|---|---|---|---|---|
| 9E9Q | SARS-CoV-2 SL5 | icSHAPE, in cells | 97 | 0.95 | 0.95 | 0.95 |
| | | icSHAPE, refolded | 97 | 0.82 | 0.82 | 0.82 |
| 7U4A | Zika xrRNA1 (mutant) | icSHAPE, in cells | 62 | 0.83 | **0.59** | – |
| | | icSHAPE, refolded | 62 | 0.79 | 0.73 | – |
| 8TSV | Zika SLA top stem | icSHAPE, in cells | 20 | no pairs | 1.00 | 1.00 |
| | | icSHAPE, refolded | 20 | no pairs | 1.00 | 1.00 |
| 8V1I | human mascRNA | icSHAPE, in cells | 57 | 0.72 | 0.72 | 0.72 |
| | | icSHAPE, refolded | 57 | 0.60 | 0.64 | 0.64 |
| 8V1H | human pre-mascRNA | icSHAPE, in cells | 57 | 0.72 | 0.72 | 0.72 |
| | | icSHAPE, refolded | 57 | 0.64 | 0.64 | 0.64 |
| 8K2Z | human mascRNA A2G | icSHAPE, in cells | 55 | 0.72 | 0.72 | 0.72 |
| | | icSHAPE, refolded | 55 | 0.64 | 0.64 | 0.64 |
| 9DE6 | HIV TAR | SHAPE-MaP | 53 | 0.97 | 0.97 | 0.97 |
| 9DE7 | HIV TAR G16A/A17G | SHAPE-MaP | 51 | 0.97 | 0.94 | 0.94 |
| 9DE8 | HIV TAR (CaCl₂ soak) | SHAPE-MaP | 51 | 0.83 | 0.94 | 0.94 |
| 8UO6 | HIV RRE SLII | SHAPE-MaP | 72 | 0.72 | 0.80 | 0.79 |
| 9J4N | E. coli tRNA-Leu | SHAPE-MaP, in cells | 46 | 0.77 | 0.77 | 0.77 |
| | | SHAPE-MaP, cell-free | 46 | 0.82 | 0.82 | 0.82 |
| 7MKY | SARS-CoV-2 frameshift element | icSHAPE, in cells / refolded | 60 | 0.69 / 0.74 | – | – |
| 7LYG | Zika stem-loop A | icSHAPE, in cells / refolded | 64 | 0.76 / 0.85 | – | – |
| 7EQJ | E. coli tRNA-Val | SHAPE-MaP, in cells / cell-free | 76 | 0.69 / 0.45 | – | – |

"–" means the model is not judged on that target. 7MKY, 7LYG and 7EQJ are judged by Chai-1 only.
Its predictions are added when Chai-1 is scored.

## Nucleotide by nucleotide

Each figure shows the reactivity of every nucleotide above the pairing of the native and of each
model. A structure fits the data when the tall bars sit above white or light-blue boxes, and the
dark-blue boxes have short bars above them. Shaded columns are where a model's canonical pairing
differs from the native's.

**Zika xrRNA1 (7U4A): the clear miss**

![Zika xrRNA1](figures/7U4A.png)

- AF3 differs from the native at 11 of the 62 probed nucleotides.
- It puts U29, U30, A36, A37 and A53 in canonical pairs, although they react strongly in cells
  (0.5–1.0).
- It leaves G31–G34 unpaired, although they react little. The native pairs them.
- In the refolded RNA the gap is small (0.73 against 0.79), because A36, A37 and A53 react little
  there.

**Zika SLA top stem (8TSV): the crystal is a duplex**

![Zika SLA top stem](figures/8TSV.png)

- In the crystal, two chains pair with each other, so the chain alone has no base pairs and no
  AUC.
- The models fold it as a hairpin with 18 of the 20 probed nucleotides paired. The two they leave
  unpaired are the most reactive, which suggests that the hairpin forms in the cell.
- With only two unpaired nucleotides, and a loop that differs from the natural one, this is
  suggestive at most.

**HIV RRE stem-loop II (8UO6): the models fit slightly better**

![HIV RRE stem-loop II](figures/8UO6.png)

- AF3 differs from the native at 6 probed nucleotides and Boltz-2 at 4.
- AF3 takes U37 and A91 out of canonical pairs, and Boltz-2 U65. All three are reactive.
- Both also pair A78, which is reactive, so the gain is partial.

**HIV TAR (9DE8): one open pair at the end of the helix**

![HIV TAR](figures/9DE8.png)

- The native leaves the terminal G1–C57 pair open in this structure; both models close it, and
  the two nucleotides react little. That is what raises the AUC from 0.83 to 0.94.
- In the other two TAR structures the native forms this pair too. The models then tie (9DE6) or
  score slightly lower, because they miss the pairing of A14 (9DE7).

**The other targets**
- **SL5 (9E9Q), pre-mascRNA (8V1H), mascRNA A2G (8K2Z), tRNA-Leu (9J4N):** the canonical pairing
  is identical to the native's at every probed nucleotide.
- **mascRNA (8V1I):** the models pair four nucleotides the crystal leaves open. G23 and G24 are
  unreactive, which fits the models; C28 and C29 are reactive in cells, which fits the crystal.
- **AF3 and Boltz-2:** their canonical pairing is the same at every probed nucleotide of their
  shared targets, except 4 nucleotides of 8UO6.
- Figures: [9E9Q](figures/9E9Q.png), [8V1I](figures/8V1I.png), [8V1H](figures/8V1H.png),
  [8K2Z](figures/8K2Z.png), [9DE6](figures/9DE6.png), [9DE7](figures/9DE7.png),
  [9J4N](figures/9J4N.png), and the native only for [7MKY](figures/7MKY.png),
  [7LYG](figures/7LYG.png) and [7EQJ](figures/7EQJ.png).

## Why only canonical pairs

SHAPE reagents measure how flexible a nucleotide is, not whether it is paired. A canonical pair
inside a helix holds it rigidly. A non-canonical pair may or may not: many sit in loops and
bulges that still move.

The native structures show this. Median reactivity by class, over the 22 native comparisons:

| Nucleotides | Median reactivity |
|---|---|
| in a canonical pair | 0.04 |
| only in non-canonical pairs | 0.18 |
| unpaired | 0.41 |

Nucleotides in non-canonical pairs fall in between, so neither label fits them well. Counting them
as paired (`auc_any_pair` in `auc.tsv`) does not make the test clearly better: the native AUC rises
in 12 comparisons and falls in 10 (median 0.76 instead of 0.75).

Canonical pairs stay the main definition. The other one is a robustness check:
- **Holds:** AF3's miss on Zika xrRNA1 in cells (0.61 against 0.85 for the native). In the refolded
  RNA the small gap disappears (0.76 against 0.75).
- **Holds only in part:** on RRE stem-loop II, AF3 still beats the native (0.86 against 0.74) but
  Boltz-2 does not (0.73).
- **Changes:** AF3 and Boltz-2 no longer tie with the native on SL5 (0.89 and 0.90 against 0.93
  in cells). They agree with it on the helices, not on the non-canonical pairs.

## Caveats

1. **Few RNAs.**
   - The 14 targets are 9 distinct RNAs: the three mascRNA variants count as one, and so do the
     three TAR variants and the two Zika stem-loop A constructs.
   - AF3's 11 targets include only one clear disagreement with the native.
   - Read this section as case studies, not a rate.
2. **The cell is not the crystal.**
   - Probing data reports the population of structures in cells or in solution. A crystal
     captures one conformation, held by packing and by its construct.
   - The native's AUC is therefore a reference, not a ceiling: a prediction can score higher.
3. **Reactivity is not only pairing.** Stacking, tertiary contacts, protein binding and RNA
   modifications all change it. This is one reason the natives mostly score 0.60–0.97 rather
   than 1.
   The E. coli tRNA-Val cell-free data (native 0.45) is likely affected by its modified bases.
4. **Few unpaired nucleotides.** Some targets have under 10, so one or two nucleotides can move the
   AUC by 0.1 (TAR is the example). The figures show which ones.
5. **HIV condition.** RASP lists the HIV SHAPE-MaP data as "in vivo". The study probed
   genomic RNA, so the label above says only that.

## Files and how to reproduce

| File | Content |
|---|---|
| `supplementary/icshape/reactivity.tsv` | One row per probed nucleotide: dataset, method, condition, source, target, reference and position, target position (SEQRES), nucleotide, reactivity |
| `supplementary/icshape/auc.tsv` | One row per dataset, target and structure: probed, paired and unpaired nucleotides, how many differ from the native, AUC, AUC counting every base pair |
| `supplementary/icshape/figures/` | One figure per target: reactivity and pairing of each nucleotide |
| `evaluation/icshape.py` | Download, mapping and scoring |

```powershell
$env:PYTHONPATH = "src"; python evaluation/icshape.py extract   # ~60 MB streamed, nothing kept
$env:PYTHONPATH = "src"; python evaluation/icshape.py score     # needs rnapolis and openpyxl
```

The scoring uses every model with a `results/<model>/scores.tsv`, so re-running `score` after
Chai-1 is scored adds its predictions.
