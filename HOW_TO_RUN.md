# How to run a model

Models: `boltz2`, `chai1`, `protenix`, `openfold3`. Every command takes the model name, so each
model is installed and run on its own. Run the commands on MyDocker, in a GPU session, from the
repo folder. AF3 has its own workflow: [models/af3/README.md](models/af3/README.md).

## 0. Every new terminal

```bash
cd ~/rnadata-repo && git pull
source scripts/mydocker_env.sh
```

## 1. Set the model up (once per model)

```bash
bash models/setup.sh boltz2
```

This installs the model's own Python environment and weights. It ends with a GPU check.

## 2. Run it

```bash
bash models/run.sh boltz2 --smoke     # first: 3 targets, to check runtime and memory
bash models/run.sh boltz2             # then: every target the model is judged on (see below)
```

- **Background:** both start the run in the background and return at once, so you can close the
  terminal.
- **Resuming:** if the session ends, run the same command again. Finished targets are skipped.
- **Results:** when the run ends, the predictions are collected into `results/boltz2/`.
- **Only judged targets:** by default a model runs only the targets it is judged on (table in
  section 4). `--all` also runs the MVP targets it may have trained on (OpenFold3, Protenix: all
  118 instead of 63). The benchmark does not need them; they can be added later with
  `bash models/run.sh <model> --all`, which skips the targets already done.

## 3. Check how it is progressing

```bash
bash models/status.sh boltz2
```

It shows:
- whether the model is running;
- targets finished out of the model's total;
- failed runs, with their log file;
- GPU memory;
- the last lines of the log.

To follow the log live, run `tail -f $PRED_OUT/boltz2/run.log` (Ctrl+C stops watching, not
the run).

## 4. When it has finished

```bash
python -m rnadata score boltz2                 # -> results/boltz2/scores.tsv (needs section 5 first)
python evaluation/model_analysis.py boltz2     # figures + numbers -> results/boltz2/figures/
python evaluation/base_pairs.py boltz2         # base-pair INF -> results/boltz2/base_pairs.tsv
python evaluation/lddt.py boltz2               # lDDT -> results/boltz2/lddt.tsv
python evaluation/clash.py boltz2              # steric-clash proxy -> results/boltz2/clash.tsv
python evaluation/compare_models.py            # every model so far -> results/comparison/
python evaluation/robustness.py                # similarity curves, breakdowns -> results/comparison/
python evaluation/manuscript_figures.py      # extra comparison figures -> results/comparison/fig_*.png
python evaluation/case_studies.py             # five case studies -> results/comparison/case_studies.png
git add results && git commit -m "Boltz-2 results" && git push
```

`score` runs US-align, so it runs on MyDocker. The other scripts only read `results/` and can run
on any computer with the package installed (`pip install -e .[analysis]`, or
`PYTHONPATH=src` with the same packages).

- **`scores.tsv`** has one row per target, with:
  - accuracy: TM-score, RMSD, right fold;
  - the model's own confidence: ranking score, pTM, pLDDT;
  - similarity at the model's own cutoff: `max_tm`, `max_seqid`, similarity group;
  - whether the model beats copying the nearest earlier structure.
- **`model_analysis.py`** prints the numbers for the write-up: accuracy by similarity group,
  statistics, and runtime, GPU memory and errors. It also draws five figures.
- **`compare_models.py`** puts every model side by side, including runtime, peak GPU memory and
  failed runs. It also compares models head to head on the targets they share.

Which targets each model runs on (column `new_to_model` in `scores.tsv`):

| Model | Targets run (default) | With `--all` |
|---|---|---|
| AF3 | 118 MVP + 47 extended = 165 | same |
| Boltz-2 | 118 MVP + 9 extended = 127 | same |
| Chai-1 | 118 MVP + 65 extended = 183 | same |
| OpenFold3, Protenix | 63 MVP (released on/after 2025-06-30), no extended targets | 118 MVP (only the 63 are judged) |

A model is judged on the targets released on or after its cutoff (every cutoff is a PDB release
date). The extended targets (`results/targets_extended.tsv`, column `extended_for`) are RNAs
deposited before 2023-06-01, so not in the MVP, but released on or after the model's cutoff. See
`docs/protocol_changelog.md`.

## 5. Similarity for each model's cutoff (CPU, once for all models)

```bash
python -m rnadata model-similarity --plan        # quick: counts what stage 7 lets us reuse
nohup python -m rnadata model-similarity --workers $(nproc) > "$BASE/logs/model_similarity.log" 2>&1 &
```

This writes `results/similarity_by_model.tsv`: `max_seqid` and `max_tm` of each target against
the structures released before each model's cutoff.
- **Boltz-2:** its cutoff is the stage 7 cutoff, so the MVP values are copied from stage 7; only
  its extended targets are aligned.
- **Other models:** the work reuses stage 7's saved US-align results and only aligns what changed.
  The extended targets are searched in full; for the MVP targets, earlier runs are reused.
- **Resuming:** if the session ends, re-run the same command and it carries on.

## 6. Probing data (supplementary, optional)

```bash
python evaluation/icshape.py extract   # once: downloads ~60 MB (streamed), writes reactivity.tsv
python evaluation/icshape.py score     # every model with a scores.tsv -> supplementary/icshape/
```

The report is [supplementary/icshape/icshape_results.md](supplementary/icshape/icshape_results.md).
