# EteRNAliTy

**Temporal homology-stratified test of 2026 co-folding models**  
*RNA Bioinformatics, M2 GENIOMHE-AI — Université Paris-Saclay*

###### By [Bruno YOUNG DE CASTRO](https://github.com/zyrok12), [Akshay KHOKAN](https://github.com/crakshay1), [Rita RIZKALLAH](https://github.com/ritar18), [Georgy ZAOUK](https://github.com/georgyzaouk), [Phuoc Quyen LE](https://github.com/quyenlephuoc) & [Guillaume POSTIC](https://github.com/guipostic).

-------

We build a clean set of RNA chains from the PDB, pick 118 recent test targets (the MVP set), and
predict them with AlphaFold 3, Boltz-2, Chai-1, Protenix and OpenFold3. Each prediction is scored
against the experimental structure. The score is then related to how similar the target is to the
structures each model could have trained on.

-------


## Results 
[This results file](results/comparison/final_results.md) summarises
all five models and compares them. Each model's full report is in
`results/<model>/<model>_results.md`. [This file](results/comparison/robustness_results.md)
adds the similarity curves with bootstrap intervals, lDDT, pseudoknot, Rfam and cutoff-rule
breakdowns and five case studies. Moreover, [this one](docs/brief_coverage.md) maps every
requirement of the brief to where it is met (and what is not done). The probing-data check is in
[this supplementary results file](supplementary/icshape/icshape_results.md).

**Status (2026-12-11):** all five models are run and scored. Each is judged only on the targets
released after its own training cutoff: AF3 165, Boltz-2 127, Chai-1 183, Protenix and OpenFold3
63 (184 targets in all). All 1,551 runs succeeded.

-----------------------------------------------------

## Where things are

| Folder | What it holds |
|---|---|
| [config/](config/dataset.yaml) | `dataset.yaml`: every rule, threshold, seed and model cutoff. `mvp_targets.txt`: the frozen 118 targets. `extended_targets.txt`: extra targets released after a model's cutoff but deposited before the MVP date (AF3, Boltz-2, Chai-1) |
| [src/rnadata/](src/rnadata/) | the Python package: data pipeline (stages 1–8), model inputs and outputs, scoring |
| [scripts/](scripts/) | MyDocker setup and the data pipeline run (`setup_mydocker.sh`, `run_data.sh`, `mydocker_env.sh`) |
| [models/](models/README.md) | the prediction models: `setup.sh`, `run.sh`, `status.sh` take the model name; one folder per model (AF3 in `models/af3/`) |
| [evaluation/](evaluation/) | analysis and figures: `model_analysis.py <model>` (one model), `base_pairs.py <model>` (INF, pseudoknots), `lddt.py <model>`, `clash.py <model>`, `compare_models.py` (all models), `robustness.py` (similarity curves, breakdowns), `case_studies.py`, `manuscript_figures.py` (extra comparison figures), `icshape.py` (probing data) |
| [results/](results/) | small shared tables: targets, natives, and one folder per model's predictions and scores |
| [tests/](tests/) | offline tests: `python -m pytest` |
| [docs/](docs/protocol_changelog.md) | [protocol_changelog.md](docs/protocol_changelog.md): every change since the protocol freeze, with its reason |
| [supplementary/](supplementary/icshape/icshape_results.md) | side analyses: agreement of the predictions with chemical probing data (icSHAPE, SHAPE-MaP) |

Large files (the data cache, raw predictions, weights, venvs) never go in git. They live under
`BASE` on MyDocker (see `scripts/mydocker_env.sh`).

-----------------------------------------------------


## Quick start (MyDocker)

```bash
git clone <repo> ~/rnadata-repo && cd ~/rnadata-repo
source scripts/mydocker_env.sh          # every new terminal
bash scripts/setup_mydocker.sh          # once: pipeline venv, MMseqs2 / Infernal / US-align
```

- **Data pipeline:** `bash scripts/run_data.sh`. This step is done; its results are in `results/`.
- **A prediction model:** see [HOW_TO_RUN.md](HOW_TO_RUN.md). It covers
  `bash models/setup.sh <model>`, `bash models/run.sh <model>` and `bash models/status.sh <model>`.

-----------------------------------------------------


## Data pipeline

`python -m rnadata run --stages 1-8 --workers 8`. Each stage caches its output in `RNA_CACHE`, so a
stage can be re-run on its own.

| Stage | Module | Output |
|---|---|---|
| 1 query | `query.py` | every RNA / NA-hybrid polymer entity in the PDB |
| 2 metadata | `metadata.py` | RCSB GraphQL metadata (resumable) |
| 3 split and context | `split.py` | `chains.tsv`: test / reference / grey by date |
| 4 filters | `filters.py` | kept and excluded chains, with the reason for each |
| 5 extract | `extract.py` | cleaned single-chain structures |
| 6 cluster and Rfam | `cluster.py` | sequence clusters (100/90/80 %), Rfam family |
| 7 similarity | `similarity.py` | `max_seqid`, `max_tm` of each target vs the reference set |
| 8 export | `export.py` | `results/`: `targets_mvp.tsv`, `metadata.tsv`, `exclusions.tsv`, `flow_counts.tsv`, ... |

No PDB mirror is needed. Each mmCIF is read in memory, and only the cleaned RNA chain is kept:

- model 1 only;
- no hydrogens, waters or ligands;
- altloc A;
- chain renamed `A`, residues numbered by SEQRES position.

Rules live only in `config/dataset.yaml`. Changing them after the protocol freeze needs a
change-log entry.
