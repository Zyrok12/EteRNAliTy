# How to run a model

Models: `boltz2`, `chai1`, `protenix`, `openfold3`. Every command takes the model name, so each
model is installed and run on its own. Run the commands on MyDocker, in a GPU session, from the
repo folder.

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
bash models/run.sh boltz2             # then: all 118 targets
```

- **Background:** both start the run in the background and return at once, so you can close the
  terminal.
- **Resuming:** if the session ends, run the same command again. Finished targets are skipped.
- **Results:** when the run ends, the predictions are collected into `results/boltz2/`.

## 3. Check how it is progressing

```bash
bash models/status.sh boltz2
```

It shows:
- whether the model is running;
- targets finished out of 118;
- failed runs, with their log file;
- GPU memory;
- the last lines of the log.

To follow the log live, run `tail -f $PRED_OUT/boltz2/run.log` (Ctrl+C stops watching, not
the run).

## 4. When it has finished

```bash
python -m rnadata score boltz2        # TM-score vs the native -> results/boltz2/scores.tsv
git add results/boltz2 && git commit -m "Boltz-2 results" && git push
```

Each model is judged only on the targets deposited after its own training cutoff (column
`new_to_model`). For OpenFold3 that is 17 of the 118 targets; for every other model it is all
118.

## 5. Similarity for each model's cutoff (CPU, once for all models)

```bash
python -m rnadata model-similarity --plan        # quick: counts what stage 7 lets us reuse
nohup python -m rnadata model-similarity --workers $(nproc) > "$BASE/logs/model_similarity.log" 2>&1 &
```

This writes `results/similarity_by_model.tsv`: `max_seqid` and `max_tm` of each target against
the structures released before each model's cutoff.
- **Boltz-2:** its cutoff is the stage 7 cutoff, so its values are copied from stage 7.
- **Other models:** the work reuses stage 7's saved US-align results and only aligns what changed.
- **Resuming:** if the session ends, re-run the same command and it carries on.
