# Protocol change log

Changes made after the protocol freeze (2026-11-28), with their reason. The frozen values live in
`config/dataset.yaml`, `config/mvp_targets.txt` and `config/extended_targets.txt`.

## 2026-12-03: each model judged against its own training cutoff (Option A)

- **Change:** each model runs with its newest weights, so the training cutoffs differ:
  - Chai-1: 2021-01-12;
  - AF3: 2021-09-30;
  - Protenix: 2021-09-30 (2025-06-30 since 2026-12-04, see below);
  - Boltz-2: 2023-06-01;
  - OpenFold3 (OpenBind-0): 2025-06-30.

  A model is evaluated only on targets deposited on or after its own cutoff. Its similarity
  (`max_seqid`, `max_tm`) is measured against the RNA chains released before that cutoff
  (`results/similarity_by_model.tsv`).
- **Reason:** with one shared cutoff, a model trained later would be scored on structures it may
  have trained on, and the similarity of a model trained earlier would count structures it never
  saw.
- **Unchanged:** `primary_cutoff` stays 2023-06-01. It defines the dataset split, stage 7 and
  the frozen 118 MVP targets.

## 2026-12-03: extended target sets for the models trained before 2023-06-01

- **Change:** the MVP selection was run again at the cutoffs of Chai-1 (2021-01-12) and of AF3
  and Protenix (2021-09-30 at the time). The rules are unchanged:
  - RNA monomer or homomer;
  - stage 4 filters;
  - stage 5 extraction and coverage check;
  - one chain per identical SEQRES sequence.

  Targets whose sequence is not already an MVP target form each model's extended set.
- **Result:** 50 targets (`config/extended_targets.txt`, `results/targets_extended.tsv`):
  - Chai-1: 49;
  - AF3 and Protenix: 32 (Protenix's 32 were dropped on 2026-12-04, see below).

  They were deposited between 2021-03 and 2023-05. Re-running the selection at 2023-06-01
  reproduces the frozen 118 exactly.
- **Reason:** these RNAs are new to the three models trained in 2021 but older than the MVP. They
  add statistical power for those models, and a span of 0 to 1.7 years after the cutoff. That
  makes it possible to separate time since the cutoff from similarity.
- **What is not affected:**
  - The frozen 118 and their similarity values.
  - Boltz-2 and OpenFold3, whose training data contain these structures.
  - The comparison across all models, which stays on the targets new to every model.

## 2026-12-04: Protenix runs with protenix_base_20250630_v1.0.0 (cutoff 2025-06-30)

- **Change:** Protenix runs with `protenix_base_20250630_v1.0.0`.
  - It is the open Protenix model trained on the most data: same architecture as
    `protenix_base_default_v1.0.0`, with a training cutoff of 2025-06-30 instead of 2021-09-30.
  - `protenix-v2` cannot be used: the README says its weights are proprietary and not released
    under an open licence.
- **Reason:** like every other model, Protenix runs with its newest available weights (Option A).
- **Effect:**
  - Protenix's cutoff equals OpenFold3's, so it is judged on the same 17 MVP targets deposited
    after 2025-06-30.
  - Re-running the MVP selection at 2025-06-30 adds no new sequence, so Protenix has no extended
    set. The extended sets are now Chai-1: 49 and AF3: 32.
  - Its similarity values are the ones already computed at 2025-06-30, reused by
    `model-similarity` without recomputing.
- **Cutoffs re-checked against primary sources** (all by PDB release date):
  - Chai-1: 2021-01-12 (technical report, section 2.1);
  - AF3: 2021-09-30;
  - Boltz-2: 2023-06-01 (paper, section 2);
  - Protenix `protenix_base_20250630_v1.0.0`: 2025-06-30 (README);
  - OpenFold3 OpenBind-0 `of3-ob-2025-06-30-174k`: 2025-06-30 (OpenFold3 parameters reference
    and OpenBind-0 announcement).

## 2026-12-04: models run only the targets they are judged on; AF3 analysis uses AF3's cutoff

- **Change:**
  - `bash models/run.sh <model>` and `rnadata model-inputs` now write and run only the targets
    the model is judged on (`new_to_model`). OpenFold3 and Protenix run 17 targets instead of
    118; Boltz-2, Chai-1 and AF3 are unchanged. `--all` restores the full MVP.
  - `evaluation/af3_analysis.py` covers AF3's 150 judged targets (118 MVP + 32 extended) and
    groups them by `max_tm` against structures released before 2021-09-30 (AF3 rows of
    `results/similarity_by_model.tsv`), not stage 7 (before 2023-06-01). On the 118 MVP
    targets the groups move from 30/58/30 to 34/55/29 (novel/related/seen).
- **Reason:** the 101 MVP targets OpenFold3 and Protenix may have trained on are not scored, so
  running them only costs GPU time. The AF3 analysis now follows Option A.
- **Unchanged:** the targets, the scoring and the similarity rules.

## 2026-12-04: AF3 collection and setup fixes (no protocol change)

- `af3-collect` now copies the new top-ranked models and confidences into
  `results/af3/single_seq/` and writes `results/af3/af3_runs.tsv` itself. Before, this was a
  manual step, and the 32 extended targets were missing from the analysis.
- The analysis packages (matplotlib, SciPy, statsmodels) are part of the setup (`.[analysis]`).
- uv and pip download caches moved from `/home` to `/tmp` after they filled the 48 GB disk;
  `setup.sh` and `run.sh` check free space first.
- The similarity progress log no longer counts failed chunks as done.
- `setup.sh` now downloads the Protenix and Chai-1 weights too (Boltz-2 and OpenFold3 already
  did), so the first prediction's runtime does not include a download.
- Protenix runs with `LAYERNORM_TYPE=torch`: its CUDA layer norm fails to compile on MyDocker.
  Plain PyTorch layer norm gives the same results, a little slower.

## 2026-12-04: one scoring and analysis pipeline for every model (no protocol change)

- `rnadata score <model>` writes the complete per-model table, `results/<model>/scores.tsv`:
  - accuracy;
  - the model's own confidence;
  - similarity and group at the model's own cutoff;
  - whether it beats copying the nearest earlier structure.

  US-align runs only for targets not scored yet (`--rescore` for all).
- `evaluation/model_analysis.py <model>` replaces `evaluation/af3_analysis.py`: the same
  figures and statistics for any model, plus its runtime, GPU memory and errors.
  `results/af3/af3_analysis.tsv` and `af3_scores.tsv` are gone; `scores.tsv` holds the same
  values, checked identical for all 150 AF3 targets.
- `evaluation/compare_models.py` puts every model side by side in `results/comparison/`:
  - accuracy by similarity group;
  - runtime, peak GPU memory and failed runs;
  - paired comparisons on the targets judged for both models.

## 2026-12-04: PyTorch on the V100 (no protocol change)

- **Change:** PyTorch builds for CUDA 12.8 or newer have no kernels for the V100 (compute
  capability 7.0). Model setup now runs a calculation on the GPU, and if that fails it
  reinstalls PyTorch built for CUDA 12.6: the same version if one exists, otherwise the newest
  one that does. Setup also records the installed PyTorch in `versions.txt` (`torch=`).
- **Affected:** OpenFold3 0.5.1 asked for PyTorch 2.15.0, which has no CUDA 12.6 build, so it
  ran on an older PyTorch. Its version was not recorded for that run. Protenix already had a
  CUDA 12.6 build and was not changed.
- **Reason:** without it OpenFold3 cannot run on MyDocker at all; the effect on predictions is
  expected to be limited to floating-point differences between PyTorch versions.

## 2026-12-09: `max_seqid` computed without MMseqs2

- **Change:** `max_seqid` (stage 7 and `model-similarity`) is now computed by our own code,
  `src/rnadata/seqident.py`, instead of an MMseqs2 search:
  1. **Shortlist:** for each target, the 20 references sharing the most distinct 12-nt words
     (plus any exact copy).
  2. **Align:** Smith–Waterman local alignment (match +2, mismatch −3, gap −5), counting the
     identical nucleotides.
  3. **Significance:** only alignments with E-value ≤ 0.01 count (blastn's constants for these
     scores). A target with no significant alignment gets 0, as with no MMseqs2 hit before.

  `max_seqid` keeps its definition: identical nucleotides / target length. The step stops with an
  error if a target whose exact sequence is among the references does not get identity 1 (or the
  share of its letters that are A, C, G or U, since an unknown nucleotide matches nothing).
- **Reason:** MMseqs2 20's nucleotide search output was unreliable here:
  - `nident` was 0 for every hit, so `max_seqid` was 0 for every target;
  - `taln` printed the wrong reference sequence. Checked on 8RUL: the search aligned it end to
    end with its exact 2012 copy (4FAW, `394M`), but `taln` was another sequence;
  - in the pipeline, some hits were labelled with the wrong reference, even with a fresh
    temporary folder: 3 targets with an exact copy among the references got identity well
    below 1 (8RUL, 8SA3, 8YAM at 2023-06-01).
- **Why local alignment with a significance cut:** aligning a whole target end to end with an
  unrelated RNA already pairs about half the letters (53–60% for random sequences), so without
  it every target would look half-identical to something.
- **Check:** on the laptop, for the 118 MVP targets at 2023-06-01: every exact copy at 1.0, no
  random sequence with a hit, and median `max_seqid` 0.00 (novel), 0.27 (related) and 0.92
  (seen). The MyDocker run gives the same values. Across cutoffs, a target's `max_seqid` never
  drops at a later cutoff except 8K0Y_B (0.34 at 2021-09-30, 0 at 2023-06-01): the same 19-nt
  alignment has E-value 0.009 against the smaller reference set and 0.011 against the larger
  one, just either side of the cut.
- **Affected:** only `max_seqid` and `seq_hit` in `results/targets_*.tsv`,
  `results/similarity_by_model.tsv` and each model's `scores.tsv`. MMseqs2 is still used for
  the sequence clusters (stage 6). The similarity groups, every prediction and every result use
  `max_tm`, which is unchanged.

## 2026-12-09: probing-data check added (no protocol change)

- **Change:** a supplementary check compares each structure with chemical probing data:
  - icSHAPE: SARS-CoV-2, Zika, human K562;
  - SHAPE-MaP: HIV-1, E. coli.

  It covers 14 targets with probed sequences (`evaluation/icshape.py`,
  `supplementary/icshape/`). The score is the AUC with which reactivity separates the
  nucleotides a structure leaves unpaired from those it pairs. The native structure is the
  control.
- **Reason:** an independent, non-crystallographic test of the predicted secondary structure.
- **Unchanged:** targets, cutoffs and every score in the model reports.

## 2026-12-10: modified residues counted as their parent base in base pairs (no protocol change)

- **Change:** `evaluation/base_pairs.py` decides whether a pair is canonical from the SEQRES letters.
  It used the residue name before, so a G named `GTP` or `GDP` (5' phosphates) or a modified C
  (`CCC`, `CBV`) never formed a canonical pair.
- **Effect on INF:** 26 native structures have such a pair, most of them at the end of a helix. The
  reported median INF values change by at most 0.03, and no conclusion changes.
- **Effect on the probing check:** larger. HIV TAR structures 9DE6 and 9DE7 do form their terminal
  G1-C57 pair, so the models do not fit the data better than these two crystals.
- **Also:** the probing check now draws one figure per target, and reports the AUC with every base
  pair counted as a robustness check.
- **Unchanged:** predictions, TM-scores, RMSD, similarity groups.

## 2026-12-10: unresolved residues left out of the base-pair scores (no protocol change)

- **Change:** 81 of the 168 natives lack at least one base (disordered residues). A predicted pair on
  such a residue counted as wrong in INF, and the residue counted as unpaired in the probing check.
  Both now leave it out.
- **Effect on INF:** no target's INF over all pairs goes down. The reported medians rise by at most
  0.03, and no conclusion changes.
- **Effect on the probing check:** the open G1-C57 pair reported for HIV TAR 9DE8 was a base and a
  residue missing from the crystal. The models do not score higher than any of the three TAR crystals.
- **Also:** two targets added to the probing check, 7LYF (dengue SHAPE-MaP) and 8TJX (Zika icSHAPE),
  for 16 in total.
- **Unchanged:** predictions, TM-scores, RMSD, similarity groups.

## 2026-12-11: sequence clusters for the extended targets (no protocol change)

- **Change:** `rnadata extended-targets` now adds the stage 6 sequence clusters (`clu100`,
  `clu90`, `clu80`) to `results/targets_extended.tsv`, looked up by SEQRES sequence.
- **Reason:** stage 6 clustered every unique sequence once, MVP targets and references together,
  so the extended targets already had clusters; the table simply did not carry them. The
  per-cluster check can now cover every judged target, not only the MVP.
- **Affected:** the `clu90` column of `results/af3/scores.tsv` and `results/chai1/scores.tsv`, and
  the per-cluster numbers in the AF3 and Chai-1 reports. No TM-score, similarity value or
  similarity group changes.

## 2026-12-11: targets chosen by release date (protocol change)

- **Change:** a model is judged on the targets **released** on or after its training cutoff.
  Before, it was those **deposited** on or after it.
- **Reason:** every model's cutoff is a PDB release date (AF3, Boltz-2 and Chai-1 papers; the
  OpenBind-0 announcement for OpenFold3; Protenix gives only the date, and its first model's
  cutoff is "aligned with AlphaFold3"). An entry deposited before the cutoff but released after it
  was not public when the model was trained, so the deposit rule threw away valid targets. The
  similarity (`max_tm`) was already measured against chains released before each cutoff.
- **What changes:**
  - MVP: OpenFold3 and Protenix are judged on 63 MVP targets instead of 17. The other models
    already had all 118.
  - Extended targets: RNAs deposited before 2023-06-01 (so not in the MVP) but released on or
    after a model's cutoff, selected with the MVP rules. This adds targets for AF3 and Chai-1
    (deposited before their cutoff, released after), and gives Boltz-2 extended targets for the
    first time (the `grey` split: deposited before 2023-06-01, released after).
    `rnadata extended-targets --reselect` runs the selection and adds what it finds to
    `config/extended_targets.txt`. Every target already there is kept, and a model gets at most
    one target per sequence.
- **Unchanged:** the MVP itself (118 targets deposited on or after 2023-06-01, `split.py` and the
  spec's §4.2), the selection rules, existing predictions and TM-scores. The `post_cutoff_<model>`
  columns of `metadata.tsv` and `targets_mvp.tsv` (stage 3) keep the deposit rule; they are
  informational and not used to judge models (`new_to_model` in `scores.tsv` is).
- **Affected:** every model's `scores.tsv`, `similarity_by_model.tsv`, all reports. New
  predictions are needed for the added targets.
- **Outcome (2026-12-11):** the reselection gave 66 extended targets (AF3 47, Boltz-2 9,
  Chai-1 65; 16 of them new RNAs). After the new runs, the models are judged on AF3 165,
  Boltz-2 127, Chai-1 183, Protenix 63 and OpenFold3 63 targets, all with a prediction and a
  score. Reports and `results/comparison/final_results.md` were rewritten with these sets.

## 2026-12-23: more of the brief's metrics and breakdowns (no protocol change)

- **Added:** lDDT per target (`evaluation/lddt.py`, our own implementation); pseudoknot columns in
  `base_pairs.tsv` (`pk_native`, `pk_pred`, `n_pk_native_bp`, `pk_recall`); bootstrap intervals
  (resampling 90% sequence clusters) for the similarity curves and for the paired differences in
  `pairwise.tsv`; the curve against sequence identity next to the one against `max_tm`;
  breakdowns by length, Rfam family and type, pseudoknot, context, method, cutoff rule and
  resolution filter (`evaluation/robustness.py`); five case studies
  (`evaluation/case_studies.py`); the Rfam type of each family (`results/rfam_types.tsv`).
- **Reason:** the brief asks for lDDT, bootstrap intervals, both similarity curves, a breakdown by
  Rfam type and pseudoknots, and a sensitivity analysis of the date rule.
- **Unchanged:** targets, predictions, TM-scores, INF and the frozen protocol. The INF columns of
  every `base_pairs.tsv` were recomputed and are identical to the previous ones.
- **Not run:** seeds as a robustness check (only the top-ranked candidate is kept in the
  repository) and Protenix with its RNA MSA (needs MyDocker).

## 2026-12-23: a right fold is TM > 0.45, strictly (protocol change)

- **Change:** `right_fold` is `tm > 0.45`; it was `tm >= 0.45`. The brief's metric is "TM-score > 0.45".
  "No earlier structure of the same fold" accordingly means `max_tm <= 0.45`.
- **Effect:** one prediction changes, Boltz-2 on 9HRF_A (TM 0.4500 as stored to four decimals):
  Boltz-2 right folds 58 to 57 of 127 (46% to 45%), related 35 to 34 of 61, MVP 55 to 54 of 118,
  and 24 to 23 on the 63 shared targets. No other model has a TM of exactly 0.45. No TM-score,
  similarity group, INF, lDDT or pTM changes, and no `max_tm` or `max_seqid` equals 0.45 or 0.70.
- **Affected:** `results/boltz2/scores.tsv`, `results/comparison/*` and the reports of Boltz-2 and the
  comparison. Boltz-2 pTM < 0.5 among right folds 9 to 8 of 57. All analyses were rerun.
- **Added at the same time:** the brief's primary analysis (68 monomers deposited on or after
  2023-06-01, AF3, Boltz-2 and Chai-1 against the same pre-2023-06-01 reference), in
  `evaluation/robustness.py` (`primary_set_*`).

## 2026-12-23: steric-clash proxy (no protocol change)

- **Added:** `evaluation/clash.py` counts heavy-atom pairs of residues at least 2 apart closer than
  2.2 Å, for each prediction and its native (`results/<model>/clash.tsv`, `results/comparison/clash.tsv`).
- **Reason:** the brief lists clash among the RNAdvisor metrics. RNAdvisor (Docker) and MolProbity
  (hydrogens) were not run, so this is a proxy: compare the numbers with each other, not with
  published clashscores.
