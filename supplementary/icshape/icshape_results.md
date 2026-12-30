# Do the predictions agree with chemical probing data?

*Brief 1 · supplementary · 16 targets with probing data · icSHAPE and SHAPE-MaP · 2026-12-11*

**Short answer:**
- **Coverage:** the check uses **16 of the benchmark's targets**: 9 with icSHAPE and 7 with
  SHAPE-MaP. AF3 is judged on 13 of the 16, Boltz-2 on 12 and Chai-1 on all 16. Protenix and
  OpenFold3 are judged on 2 (SL5 and tRNA-Leu).
- **The check works:** the native structures agree with the data. The reactivity separates the
  nucleotides they leave unpaired from the paired ones with an AUC of 0.59–0.98 (median 0.74).
  The one exception is the E. coli tRNA-Val in the cell-free data (0.45).
- **AF3 and Boltz-2 mostly match the native:** on 6 of the 11 targets where AF3 can be compared
  with the native, and 5 of Boltz-2's 10, the prediction pairs exactly the same scored nucleotides,
  so the AUC is identical: SL5, two of the three mascRNAs, one TAR structure, tRNA-Leu and, for
  AF3, tRNA-Val.
- **Protenix and OpenFold3 match it too, on their two targets:** both pair the same nucleotides
  as the native on SL5, and OpenFold3 also on tRNA-Leu. Protenix differs there at 2 nucleotides
  and stays within 0.02 of the native.
- **Chai-1 differs more:** it matches the native exactly only on tRNA-Val, and differs at 1 to
  14 scored nucleotides on the other 13 targets with a native.
- **Clear misses:**
  - AF3's Zika xrRNA1 (7U4A) pairs five nucleotides that react strongly in cells. Its AUC there
    drops from 0.83 (native) to 0.59. Chai-1 misses the same RNA less (0.67), and Boltz-2 stays
    close to the native (0.79).
  - Chai-1 scores below the native on all three mascRNAs (0.55–0.60 against 0.67–0.74 in cells),
    because it leaves 8–10 nucleotides of the native's helices unpaired, nearly all of them
    unreactive.
- **Not better than the native overall:**
  - AF3 and Boltz-2 score clearly higher only on RRE stem-loop II (0.80 and 0.79 against 0.72).
  - Chai-1 scores clearly higher only on Zika stem-loop A (7LYG: 0.84 against 0.76 in cells),
    where it leaves the top of the stem open.
  - On the three TAR structures all three models tie with the crystal once at most and score
    lower otherwise.
- **The cell is not the crystal:** the Zika stem-loop A top stem (8TSV) crystallises as a
  duplex of two chains, so the chain has no base pairs of its own. All three models fold it as a
  hairpin, which the in-cell data supports (AUC 0.97–1.0, though with only 1–2 unpaired
  nucleotides).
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

| Target | RNA | Data | Scored nt | Native | AF3 | Boltz-2 | Chai-1 | Protenix | OpenFold3 |
|---|---|---|---|---|---|---|---|---|---|
| 9E9Q | SARS-CoV-2 SL5 | icSHAPE, in cells | 95 | 0.95 | 0.95 | 0.95 | 0.89 | 0.95 | 0.95 |
| | | icSHAPE, refolded | 95 | 0.81 | 0.81 | 0.81 | 0.78 | 0.81 | 0.81 |
| 7U4A | Zika xrRNA1 (mutant) | icSHAPE, in cells | 62 | 0.83 | **0.59** | 0.79 | **0.67** | – | – |
| | | icSHAPE, refolded | 62 | 0.79 | 0.73 | 0.79 | 0.79 | – | – |
| 8TJX | Zika xrRNA1 in a ribozyme scaffold | icSHAPE, in cells | 54 | not resolved | 0.72 | 0.80 | 0.77 | – | – |
| | | icSHAPE, refolded | 54 | not resolved | 0.72 | 0.78 | 0.66 | – | – |
| 8TSV | Zika SLA top stem | icSHAPE, in cells | 20 | no pairs | 1.00 | 1.00 | 0.97 | – | – |
| | | icSHAPE, refolded | 20 | no pairs | 1.00 | 1.00 | 0.97 | – | – |
| 8V1I | human mascRNA | icSHAPE, in cells | 56 | 0.74 | 0.75 | 0.75 | 0.60 | – | – |
| | | icSHAPE, refolded | 56 | 0.60 | 0.65 | 0.65 | 0.56 | – | – |
| 8V1H | human pre-mascRNA | icSHAPE, in cells | 53 | 0.67 | 0.67 | 0.67 | 0.55 | – | – |
| | | icSHAPE, refolded | 53 | 0.59 | 0.59 | 0.59 | 0.53 | – | – |
| 8K2Z | human mascRNA A2G | icSHAPE, in cells | 55 | 0.72 | 0.72 | 0.72 | 0.58 | – | – |
| | | icSHAPE, refolded | 55 | 0.64 | 0.64 | 0.64 | 0.57 | – | – |
| 9DE6 | HIV TAR | SHAPE-MaP | 50 | 0.96 | 0.96 | 0.96 | 0.93 | – | – |
| 9DE7 | HIV TAR G16A/A17G | SHAPE-MaP | 48 | 0.96 | 0.90 | 0.90 | 0.90 | – | – |
| 9DE8 | HIV TAR (CaCl₂ soak) | SHAPE-MaP | 48 | 0.98 | 0.94 | 0.94 | 0.94 | – | – |
| 8UO6 | HIV RRE SLII | SHAPE-MaP | 72 | 0.72 | 0.80 | 0.79 | 0.73 | – | – |
| 9J4N | E. coli tRNA-Leu | SHAPE-MaP, in cells | 44 | 0.77 | 0.77 | 0.77 | 0.74 | 0.79 | 0.77 |
| | | SHAPE-MaP, cell-free | 44 | 0.81 | 0.81 | 0.81 | 0.73 | 0.80 | 0.81 |
| 7MKY | SARS-CoV-2 frameshift element | icSHAPE, in cells | 59 | 0.66 | – | – | 0.63 | – | – |
| | | icSHAPE, refolded | 59 | 0.72 | – | – | 0.74 | – | – |
| 7LYG | Zika stem-loop A | icSHAPE, in cells | 64 | 0.76 | – | – | **0.84** | – | – |
| | | icSHAPE, refolded | 64 | 0.85 | – | – | **0.93** | – | – |
| 7LYF | dengue stem-loop A | SHAPE-MaP, ex virion | 55 | 0.82 | – | – | 0.79 | – | – |
| | | SHAPE-MaP, in virions | 55 | 0.63 | – | – | 0.64 | – | – |
| | | SHAPE-MaP, refolded | 55 | 0.60 | – | – | 0.64 | – | – |
| 7EQJ | E. coli tRNA-Val | SHAPE-MaP, in cells | 76 | 0.69 | 0.69 | – | 0.69 | – | – |
| | | SHAPE-MaP, cell-free | 76 | 0.45 | 0.45 | – | 0.45 | – | – |

"–" means the model is not judged on that target. Only Chai-1 is judged on 7MKY, 7LYG and 7LYF,
and only AF3 and Chai-1 on 7EQJ. Protenix and OpenFold3 are judged only on 9E9Q and 9J4N.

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
- **Boltz-2** differs from the native at one nucleotide: it forms three of the four pseudoknot
  pairs and leaves G34 unpaired, which reacts little. It ties with the native refolded (0.79) and
  is close in cells (0.79 against 0.83).
- **Chai-1** differs at 7 nucleotides. It also leaves the pseudoknot G31–G34 unpaired and pairs
  A53 (reactivity 1.0 in cells), but leaves U29–A37 as the native does. It scores 0.67 in cells
  and ties with the native refolded (0.79).

**Zika xrRNA1 in a ribozyme scaffold (8TJX): the same RNA in another construct**

![Zika xrRNA1 in a ribozyme scaffold](figures/8TJX.png)

- The experimental structure resolves the ribozyme but not the xrRNA1, so there is no native to
  compare with. The closest reference is the 7U4A crystal.
- Boltz-2 forms the four pseudoknot pairs of that crystal. AF3 forms two of them here, and none in
  its 7U4A prediction.
- **Chai-1** forms none: it pairs G400–G403 with U377–U380 instead of with their pseudoknot
  partners (C423–C426).
- In cells Boltz-2 scores 0.80, Chai-1 0.77 and AF3 0.72. The gap between Boltz-2 and AF3 comes
  from two nucleotides, G401 and G402: they react little, and AF3 leaves them unpaired.
- Refolded, Chai-1 drops to 0.66, the lowest of the three. Among other differences, it pairs U399,
  which reacts strongly in the refolded RNA (0.80).
- AF3's miss therefore depends on the construct. Boltz-2 forms the pseudoknot in both constructs
  and fits the data best of the three in both.

**Zika stem-loop A (7LYG): Chai-1 fits better than the crystal**

![Zika stem-loop A](figures/7LYG.png)

- Chai-1 differs from the native at 14 of the 64 scored nucleotides and scores higher in both
  conditions (0.84 against 0.76 in cells, 0.93 against 0.85 refolded).
- It leaves open the three pairs at the top of the stem (C59–G68, G60–C67, A61–U66). A61 and U66
  are reactive in both conditions (0.33–0.77), and G60 in the refolded RNA (0.56).
- It also pairs G46, U47 and A76–C78 with G83–C88 instead of with each other. Those new partners
  react weakly to moderately (0.0–0.4).
- Chai-1's 3D fold is still wrong (TM 0.44), and the native's top stem forms in the crystal. The
  data suggests that this end of the stem is more open in solution than in the crystal.

**Zika SLA top stem (8TSV): the crystal is a duplex**

![Zika SLA top stem](figures/8TSV.png)

- In the crystal, two chains pair with each other, so the chain alone has no base pairs and no
  AUC.
- AF3 and Boltz-2 fold it as a hairpin with 18 of the 20 probed nucleotides paired, Chai-1 with 19.
  The ones they leave unpaired are among the most reactive, which suggests that the hairpin forms
  in the cell.
- With only one or two unpaired nucleotides, and a loop that differs from the natural one, this
  is suggestive at most.

**HIV RRE stem-loop II (8UO6): AF3 and Boltz-2 fit slightly better**

![HIV RRE stem-loop II](figures/8UO6.png)

- AF3 differs from the native at 6 scored nucleotides and Boltz-2 at 4.
- AF3 takes U37 and A91 out of canonical pairs, and Boltz-2 U65. All three are reactive.
- Both also pair A78, which is reactive, so the gain is partial.
- **Chai-1** differs at 8. It leaves the reactive G38, C41 and U65 unpaired but also pairs A78,
  and leaves three weakly reactive nucleotides unpaired, so it ends level with the native (0.73
  against 0.72).

**HIV TAR (9DE6, 9DE7, 9DE8): the crystals fit at least as well**

![HIV TAR](figures/9DE8.png)

- AF3 and Boltz-2 tie with 9DE6 (0.96) and score lower on 9DE7 (0.90 against 0.96) and 9DE8 (0.94
  against 0.98). Chai-1 scores the same as them on 9DE7 and 9DE8, and lower on 9DE6 (0.93).
- On 9DE7 and 9DE8 the gaps come from one nucleotide: all three models leave A14 unpaired,
  although it reacts little. On 9DE6, Chai-1 leaves G15 and C44 unpaired, which react little
  (0.28 and 0.16).
- Only 3 to 6 scored nucleotides are unpaired in these structures, so the gaps are small evidence.

**Human mascRNA (8V1I, 8V1H, 8K2Z): Chai-1 opens part of the helices**

![Human mascRNA](figures/8V1I.png)

- AF3 and Boltz-2 pair the same nucleotides as the native on 8V1H and 8K2Z. On 8V1I they pair four
  nucleotides the crystal leaves open. G23 and G24 are unreactive, which fits the models; C28 and
  C29 are reactive in cells, which fits the crystal.
- **Chai-1** differs from the native at 8–12 nucleotides on each. Most are nucleotides the native
  pairs and Chai-1 leaves open, and nearly all of them are unreactive (for example G8–G10 and
  C16–C18 in 8V1I and 8K2Z). Its AUC is 0.12–0.14 lower than the native's in cells.
- Its 3D folds are wrong or borderline here (TM 0.32–0.48).

**The other targets**
- **SL5 (9E9Q):** AF3, Boltz-2, Protenix and OpenFold3 pair the same nucleotides as the native.
  Chai-1 pairs C16,
  which is reactive (0.58 in cells), and leaves C13, U14 and A54 unpaired, which react little in
  cells (0.89 against 0.95).
- **tRNA-Leu (9J4N):** AF3, Boltz-2 and OpenFold3 pair the same nucleotides as the native.
  Chai-1 leaves G12 and C24 unpaired, which react little; the gap is larger in the cell-free data
  (0.73 against 0.81). Protenix leaves G19 and C65 unpaired. C65 is reactive in cells (0.69), so
  Protenix scores slightly above the native there (0.79 against 0.77) and level cell-free (0.80
  against 0.81).
- **Frameshift element (7MKY):** Chai-1 differs at 3 nucleotides and stays close to the native
  (0.63 and 0.74 against 0.66 and 0.72).
- **Dengue stem-loop A (7LYF):** the native fits the RNA taken out of the virion well (0.82), and the
  in-virion (0.63) and refolded (0.60) data less. Chai-1 differs at 9 nucleotides and stays
  within 0.04 of the native in all three conditions.
- **tRNA-Val (7EQJ):** AF3 and Chai-1 pair exactly the same scored nucleotides as the native.
- **AF3 and Boltz-2:** their canonical pairing is the same at every probed nucleotide of their
  shared targets, except 4 nucleotides of 8UO6, 2 of 8TJX and 10 of 7U4A.
- Figures: [9E9Q](figures/9E9Q.png), [8V1H](figures/8V1H.png), [8K2Z](figures/8K2Z.png),
  [9DE6](figures/9DE6.png), [9DE7](figures/9DE7.png), [9J4N](figures/9J4N.png),
  [7MKY](figures/7MKY.png), [7LYF](figures/7LYF.png) and [7EQJ](figures/7EQJ.png).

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
- **Holds:** for Chai-1, the miss on Zika xrRNA1 in cells (0.71 against 0.85), the lower scores on
  the three mascRNAs in cells (0.44–0.55 against 0.59–0.73), and the higher score on Zika
  stem-loop A (0.77 and 0.86 against 0.69 and 0.79).
- **Holds only in part:** on RRE stem-loop II, AF3 still beats the native (0.86 against 0.74) but
  Boltz-2 does not (0.73), and Chai-1 stays level (0.74).
- **Mostly holds:** on 8TJX in cells Boltz-2 stays ahead of AF3, by less (0.79 against 0.75).
  Refolded, they are level (0.75 and 0.76).
- **Changes:** AF3, Boltz-2 and Protenix no longer tie with the native on tRNA-Leu in cells (0.63,
  0.70 and 0.58 against 0.83). They agree with it on the helices, not on the non-canonical pairs.
  OpenFold3 stays level (0.81).
- **Changes:** Boltz-2 falls behind the native on Zika xrRNA1 in cells (0.73 against 0.85).

## Caveats

1. **Few RNAs.**
   - The 16 targets are 10 distinct RNAs: the three mascRNA variants count as one, and so do the
     three TAR variants, the two Zika stem-loop A constructs and the two xrRNA1 constructs.
   - Only one of AF3's 13 targets shows a clear miss. Chai-1's two clear misses are two distinct
     RNAs, one of them the three mascRNA variants.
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

The scoring uses every model with a `results/<model>/scores.tsv`.


<!-- BEGIN EteRNAliTy statistical supplement -->

## 6. Chemical probing agreement on six shared RNAs

![Mean probing AUC and mean difference from the experimental reference](figures/icshape_auc_comparison.png)

**A.** AUC measures how well probing reactivity separates nucleotides classified as paired or unpaired. The dashed line marks chance discrimination (0.5). Mean AUC was 0.809 for Boltz-2, 0.804 for the experimental structure (Native), 0.789 for AF3 and 0.753 for Chai-1.

**B.** For each RNA, the native AUC was subtracted from the predicted AUC. Positive values indicate greater agreement with probing data. Mean differences were +0.004 for Boltz-2, −0.016 for AF3 and −0.051 for Chai-1. The repeated bracket represents the same comparison because subtracting a common reference preserves paired differences.

**Statistical tests.** The analysis used rounded AUCs for SL5, xrRNA1, mascRNA, TAR, RRE and tRNA-Leu. Conditions were averaged within each target, then variants within each RNA. Each RNA received equal weight. Two-sided exact paired sign tests excluded ties.

| First | Second | First wins | Ties | Second wins | Raw p |
|---|---|---:|---:|---:|---:|
| Native | AF3 | 2 | 2 | 2 | 1.00000 |
| Native | Boltz-2 | 2 | 2 | 2 | 1.00000 |
| Native | Chai-1 | 5 | 0 | 1 | 0.21875 |
| AF3 | Boltz-2 | 1 | 4 | 1 | 1.00000 |
| AF3 | Chai-1 | 5 | 0 | 1 | 0.21875 |
| Boltz-2 | Chai-1 | 6 | 0 | 0 | 0.03125 |

The figure marks raw p < 0.05. The Boltz-2 versus Chai-1 comparison gives Holm-adjusted p = 0.1875 across six tests. Grouping TAR and RRE by their shared probing dataset gives five units and raw p = 0.0625. Treat the six-RNA result as exploratory.

A separate exact Friedman permutation test compared the three prediction models only. The omnibus p-value was 0.01235 across six RNAs and 0.05556 across five probing datasets. These omnibus results are not the bracket labels.

<!-- END EteRNAliTy statistical supplement -->
