# AlphaFold 3

AF3 v3.0.5, single-sequence condition: one RNA chain, no MSA, no templates. The other models use
the same input. The results are in [results/af3/](../../results/af3/), and the write-up is in
`results/af3/af3_results.md`.

## Weights: never share them

Each person downloads their own `af3.bin.zst`; the terms of use do not allow sharing it. Use the
link in the [AF3 README](https://github.com/google-deepmind/alphafold3) or the `curl` line at the
top of `setup_af3.sh`. Do not use the AF3-LA or SynthID variants. `.gitignore` keeps the weights
out of git.

## Running it (MyDocker, GPU session)

```bash
source scripts/mydocker_env.sh                    # AF3_DIR, AF3_WEIGHTS, AF3_INPUTS, AF3_OUT
bash models/af3/setup_af3.sh                      # once: AF3 source + venv, unpacks the weights
python -m rnadata af3-inputs                      # input JSONs -> $AF3_INPUTS (MVP + AF3's extended targets)

bash models/af3/smoke_list.sh > "$AF3_OUT/smoke.txt"          # 3 targets (~76/150/400 nt)
bash models/af3/run_af3.sbatch "$AF3_OUT/smoke.txt"
nohup bash models/af3/run_af3.sbatch "$AF3_INPUTS/order.txt" > "$BASE/logs/af3.log" 2>&1 &

python -m rnadata af3-collect "$AF3_OUT/single_seq/runs" --condition single_seq
python -m rnadata score af3                                   # -> results/af3/scores.tsv
python evaluation/model_analysis.py af3                       # after model-similarity: figures, numbers
python evaluation/base_pairs.py af3                           # base-pair INF
git add results/af3 && git commit -m "AF3 results" && git push
```

- **Resuming:** targets that already have a model are skipped, so re-run the script after a
  session ends. To run only new targets, re-run the full list: the ones already done are
  skipped.
- **Collecting:** `af3-collect` writes `results/af3/af3_runs.tsv` and `versions.txt`, and copies
  each new target's top-ranked model (gzipped), `summary_confidences.json` and
  `ranking_scores.csv` into `results/af3/single_seq/<target>/`. Targets already there are left
  as they are, so run it after every AF3 job.
- **Analysis:** needs matplotlib, SciPy and statsmodels (`pip install -e .[analysis]`, done by
  `scripts/setup_mydocker.sh`).
  - `rnadata score af3` writes `results/af3/scores.tsv`. It runs US-align only for targets not
    yet in that file.
  - `model_analysis.py af3` uses the 165 targets AF3 is judged on (118 MVP + 47 extended), and `max_tm` against
    structures released before AF3's own cutoff (2021-09-30, AF3 rows of
    `results/similarity_by_model.tsv`).
  - Targets without a prediction or a similarity row yet are left out with a warning.
- **SLURM:** the same script works as a job with `sbatch -p <gpu_partition> models/af3/run_af3.sbatch <list>`.
- **Apptainer:** if you need an image instead of a venv, use `build_image.sh` (set `AF3_SIF`).

## MSA condition (not run yet)

`MODE=data` (CPU, MSA search) and then `MODE=infer` (GPU) use AF3's own RNA MSA search, which
needs AF3's RNA databases (`AF3_DB`).

## Notes

- **What is kept:** `<target>_model.cif` (top by `ranking_score`), `*_summary_confidences.json`
  and `ranking_scores.csv`.
- **JIT compilation:** the first seed of the first target in each job includes JIT compilation
  (`first_in_job=True`). Leave those rows out of runtime statistics.
