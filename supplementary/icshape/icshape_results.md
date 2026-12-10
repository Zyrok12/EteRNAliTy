# Do the predictions agree with chemical probing data?

*Brief 1 · supplementary · 16 targets with probing data · icSHAPE and SHAPE-MaP · 2026-12-10*

**Short answer:**
- **Coverage:** the check uses **16 of the 168 targets**: 9 with icSHAPE and 7 with SHAPE-MaP.
  AF3 is judged on 12 of the 16, Boltz-2 on 11 and Chai-1 on all 16. Protenix and OpenFold3 are
  judged on none.
- **The check works:** the native structures agree with the data. The reactivity separates the
  nucleotides they leave unpaired from the paired ones with an AUC of 0.59–0.98 (median 0.74).
  The one exception is the E. coli tRNA-Val in the cell-free data (0.45).
- **Mostly the same as the native:** on 5 of the 10 targets where AF3 can be compared with the
  native, and 5 of Boltz-2's 9, the prediction pairs exactly the same scored nucleotides, so the AUC
  is identical: SL5, two of the three mascRNAs, one TAR structure and tRNA-Leu.
- **One clear miss:** AF3's Zika xrRNA1 (7U4A) pairs five nucleotides that react strongly in
  cells. Its AUC there drops from 0.83 (native) to 0.59.
- **Not better than the native overall:** both models score clearly higher only on RRE stem-loop II
  (0.80 and 0.79 against 0.72). On the three TAR structures they tie once and score lower twice.
- **The cell is not the crystal:** the Zika stem-loop A top stem (8TSV) crystallises as a
  duplex of two chains, so the chain has no base pairs of its own. Both models fold it as a
  hairpin, which the in-cell data supports (AUC 1.0, though with only 2 unpaired nucleotides).
- **Scope:** a small, descriptive check on a few distinct RNAs, not a statistical test.

## How it was judged

| | Definition |
|---|---|
| **Probing data** | SHAPE-type reagents acylate the 2'-OH of flexible nucleotides, so unpaired nucleotides react more than paired ones. icSHAPE reads the modification as a reverse-transcription stop, SHAPE-MaP as a mutation. |
| **Mapping** | Each target is aligned to the probed transcript or genome (local alignment). Only nucleotides identical to it and with a reactivity value are used. |
| **Scored nucleotides** | The probed nucleotides whose base is resolved in the native, for every structure alike. A base missing from a crystal is not evidence that it is unpaired. 8TSV and 8TJX have no native control, so all their probed nucleotides are used |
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
| Zika genome | icSHAPE | in cells, refolded | Li et al. 2018, *Cell Host Microbe* | 7U4A (xrRNA1), 8TJX (xrRNA1 in a ribozyme scaffold), 7LYG (stem-loop A), 8TSV (SLA top stem) |
| Dengue virus 2 genome | SHAPE-MaP (1M7) | ex virion, in virions, refolded | Dethoff et al. 2018, *PNAS*; 2019, *Biochemistry* | 7LYF (stem-loop A) |
| Human, K562 | icSHAPE | in cells, refolded | Chan et al. 2021, *NAR* | 8V1I, 8V1H, 8K2Z (mascRNA) |
| HIV-1 genome | SHAPE-MaP (1M7) | genomic RNA | Siegfried et al. 2014, *Nat Methods* | 9DE6, 9DE7, 9DE8 (TAR), 8UO6 (RRE SLII) |
| E. coli | SHAPE-MaP (1M7) | in cells, cell-free | Mustoe et al. 2018, *Cell* | 9J4N (tRNA-Leu), 7EQJ (tRNA-Val) |

**Partial coverage:** in five targets only about half of the sequence or less is probed, mostly
because the rest is a scaffold.
- **7LYG and 7LYF** (stem-loop A on a tRNA scaffold): 64 of 142 and 55 of 139 nucleotides.
- **8UO6** (RRE on a tRNA scaffold): 72 of 134.
- **9J4N** (tRNA-Leu): 46 of 85, because of gaps in the data.
- **8TJX** (xrRNA1 attached to the Tetrahymena ribozyme): 54 of 440.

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

| Target | RNA | Data | Scored nt | Native | AF3 | Boltz-2 |
|---|---|---|---|---|---|---|
| 9E9Q | SARS-CoV-2 SL5 | icSHAPE, in cells | 95 | 0.95 | 0.95 | 0.95 |
| | | icSHAPE, refolded | 95 | 0.81 | 0.81 | 0.81 |
| 7U4A | Zika xrRNA1 (mutant) | icSHAPE, in cells | 62 | 0.83 | **0.59** | – |
| | | icSHAPE, refolded | 62 | 0.79 | 0.73 | – |
| 8TJX | Zika xrRNA1 in a ribozyme scaffold | icSHAPE, in cells | 54 | not resolved | 0.72 | 0.80 |
| | | icSHAPE, refolded | 54 | not resolved | 0.72 | 0.78 |
| 8TSV | Zika SLA top stem | icSHAPE, in cells | 20 | no pairs | 1.00 | 1.00 |
| | | icSHAPE, refolded | 20 | no pairs | 1.00 | 1.00 |
| 8V1I | human mascRNA | icSHAPE, in cells | 56 | 0.74 | 0.75 | 0.75 |
| | | icSHAPE, refolded | 56 | 0.60 | 0.65 | 0.65 |
| 8V1H | human pre-mascRNA | icSHAPE, in cells | 53 | 0.67 | 0.67 | 0.67 |
| | | icSHAPE, refolded | 53 | 0.59 | 0.59 | 0.59 |
| 8K2Z | human mascRNA A2G | icSHAPE, in cells | 55 | 0.72 | 0.72 | 0.72 |
| | | icSHAPE, refolded | 55 | 0.64 | 0.64 | 0.64 |
| 9DE6 | HIV TAR | SHAPE-MaP | 50 | 0.96 | 0.96 | 0.96 |
| 9DE7 | HIV TAR G16A/A17G | SHAPE-MaP | 48 | 0.96 | 0.90 | 0.90 |
| 9DE8 | HIV TAR (CaCl₂ soak) | SHAPE-MaP | 48 | 0.98 | 0.94 | 0.94 |
| 8UO6 | HIV RRE SLII | SHAPE-MaP | 72 | 0.72 | 0.80 | 0.79 |
| 9J4N | E. coli tRNA-Leu | SHAPE-MaP, in cells | 44 | 0.77 | 0.77 | 0.77 |
| | | SHAPE-MaP, cell-free | 44 | 0.81 | 0.81 | 0.81 |
| 7MKY | SARS-CoV-2 frameshift element | icSHAPE, in cells | 59 | 0.66 | – | – |
| | | icSHAPE, refolded | 59 | 0.72 | – | – |
| 7LYG | Zika stem-loop A | icSHAPE, in cells | 64 | 0.76 | – | – |
| | | icSHAPE, refolded | 64 | 0.85 | – | – |
| 7LYF | dengue stem-loop A | SHAPE-MaP, ex virion | 55 | 0.82 | – | – |
| | | SHAPE-MaP, in virions | 55 | 0.63 | – | – |
| | | SHAPE-MaP, refolded | 55 | 0.60 | – | – |
| 7EQJ | E. coli tRNA-Val | SHAPE-MaP, in cells | 76 | 0.69 | – | – |
| | | SHAPE-MaP, cell-free | 76 | 0.45 | – | – |

"–" means the model is not judged on that target. Only Chai-1 is judged on 7MKY, 7LYG, 7LYF
and 7EQJ. Its predictions are added when Chai-1 is scored.

## Nucleotide by nucleotide

Each figure shows the reactivity of every nucleotide above the pairing of the native and of each
model. A structure fits the data when the tall bars sit above white or light-blue boxes, and the
dark-blue boxes have short bars above them. Shaded columns are where a model's canonical pairing
differs from the native's. A cross marks a base missing from the native.

**Zika xrRNA1 (7U4A): the clear miss**

![Zika xrRNA1](figures/7U4A.png)

- AF3 differs from the native at 11 of the 62 scored nucleotides.
- It puts U29, U30, A36, A37 and A53 in canonical pairs, although they react strongly in cells
  (0.5–1.0).
- It leaves G31–G34 unpaired, although they react little. In the native they form a pseudoknot.
- In the refolded RNA the gap is small (0.73 against 0.79), because A36, A37 and A53 react little
  there.

**Zika xrRNA1 in a ribozyme scaffold (8TJX): the same RNA in another construct**

![Zika xrRNA1 in a ribozyme scaffold](figures/8TJX.png)

- The experimental structure resolves the ribozyme but not the xrRNA1, so there is no native to
  compare with. The closest reference is the 7U4A crystal.
- Boltz-2 forms the four pseudoknot pairs of that crystal. AF3 forms two of them here, and none in
  its 7U4A prediction.
- In cells Boltz-2 scores 0.80 and AF3 0.72. The gap comes from two nucleotides, G401 and G402: they
  react little, and only Boltz-2 puts them in canonical pairs.
- AF3's miss therefore depends on the construct. Boltz-2 is not judged on 7U4A, so this is the only
  place to compare the two models on this RNA.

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

- AF3 differs from the native at 6 scored nucleotides and Boltz-2 at 4.
- AF3 takes U37 and A91 out of canonical pairs, and Boltz-2 U65. All three are reactive.
- Both also pair A78, which is reactive, so the gain is partial.

**HIV TAR (9DE6, 9DE7, 9DE8): the crystals fit at least as well**

![HIV TAR](figures/9DE8.png)

- The models tie with 9DE6 (0.96) and score lower on 9DE7 (0.90 against 0.96) and 9DE8 (0.94 against
  0.98).
- Both gaps come from one nucleotide: the models leave A14 unpaired, although it reacts little.
- Only 3 to 6 scored nucleotides are unpaired in these structures, so the gaps are small evidence.

**The other targets**
- **SL5 (9E9Q), pre-mascRNA (8V1H), mascRNA A2G (8K2Z), tRNA-Leu (9J4N):** the canonical pairing
  is identical to the native's at every scored nucleotide.
- **mascRNA (8V1I):** the models pair four nucleotides the crystal leaves open. G23 and G24 are
  unreactive, which fits the models; C28 and C29 are reactive in cells, which fits the crystal.
- **Dengue stem-loop A (7LYF):** the native fits the RNA taken out of the virion well (0.82), and the
  in-virion (0.63) and refolded (0.60) data less.
- **AF3 and Boltz-2:** their canonical pairing is the same at every probed nucleotide of their
  shared targets, except 4 nucleotides of 8UO6 and 2 of 8TJX.
- Figures: [9E9Q](figures/9E9Q.png), [8V1I](figures/8V1I.png), [8V1H](figures/8V1H.png),
  [8K2Z](figures/8K2Z.png), [9DE6](figures/9DE6.png), [9DE7](figures/9DE7.png),
  [9J4N](figures/9J4N.png), and the native only for [7MKY](figures/7MKY.png),
  [7LYG](figures/7LYG.png), [7LYF](figures/7LYF.png) and [7EQJ](figures/7EQJ.png).

## Why only canonical pairs

SHAPE reagents measure how flexible a nucleotide is, not whether it is paired. A canonical pair
inside a helix holds it rigidly. A non-canonical pair may or may not: many sit in loops and
bulges that still move.

The native structures show this. Median reactivity by class, over the 25 native comparisons:

| Nucleotides | Median reactivity |
|---|---|
| in a canonical pair | 0.04 |
| only in non-canonical pairs | 0.16 |
| unpaired | 0.40 |

Nucleotides in non-canonical pairs fall in between, so neither label fits them well. Counting them
as paired (`auc_any_pair` in `auc.tsv`) does not make the test clearly better: the native AUC rises
in 14 comparisons and falls in 11 (median 0.75 instead of 0.74).

Canonical pairs stay the main definition. The other one is a robustness check:
- **Holds:** AF3's miss on Zika xrRNA1 in cells (0.61 against 0.85 for the native). In the refolded
  RNA the small gap disappears (0.76 against 0.75).
- **Holds only in part:** on RRE stem-loop II, AF3 still beats the native (0.86 against 0.74) but
  Boltz-2 does not (0.73).
- **Mostly holds:** on 8TJX in cells Boltz-2 stays ahead of AF3, by less (0.79 against 0.75).
  Refolded, they are level (0.75 and 0.76).
- **Changes:** AF3 and Boltz-2 no longer tie with the native on tRNA-Leu in cells (0.63 and 0.70
  against 0.83). They agree with it on the helices, not on the non-canonical pairs.

## Caveats

1. **Few RNAs.**
   - The 16 targets are 10 distinct RNAs: the three mascRNA variants count as one, and so do the
     three TAR variants, the two Zika stem-loop A constructs and the two xrRNA1 constructs.
   - Only one of AF3's 12 targets shows a clear miss.
   - Read this section as case studies, not a rate.
2. **The cell is not the crystal.**
   - Probing data reports the population of structures in cells or in solution. A crystal
     captures one conformation, held by packing and by its construct.
   - The native's AUC is therefore a reference, not a ceiling: a prediction can score higher.
3. **Reactivity is not only pairing.** Stacking, tertiary contacts, protein binding and RNA
   modifications all change it. This is one reason the natives mostly score 0.59–0.98 rather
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
| `supplementary/icshape/auc.tsv` | One row per dataset, target and structure: probed, scored, paired and unpaired nucleotides, how many differ from the native, AUC, AUC counting every base pair |
| `supplementary/icshape/figures/` | One figure per target: reactivity and pairing of each nucleotide |
| `evaluation/icshape.py` | Download, mapping and scoring |

```powershell
$env:PYTHONPATH = "src"; python evaluation/icshape.py extract   # ~60 MB streamed, nothing kept
$env:PYTHONPATH = "src"; python evaluation/icshape.py score     # needs rnapolis and openpyxl
```

The scoring uses every model with a `results/<model>/scores.tsv`, so re-running `score` after
Chai-1 is scored adds its predictions.
