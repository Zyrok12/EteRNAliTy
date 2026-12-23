# Prediction models

One folder per model. Every model gets the same input AF3 got: the target's SEQRES sequence as a
single RNA chain, with no MSA and no templates. It runs with the seeds in
[config/dataset.yaml](../config/dataset.yaml) and 5 diffusion samples per seed. Non-ACGU letters are
sent as `N`.

| Folder | Model | Weights (newest) | Training cutoff |
|---|---|---|---|
| [af3/](af3/README.md) | AlphaFold 3 | `af3.bin`, AF3 v3.0.5 | 2021-09-30 |
| `boltz2/` | Boltz-2 | boltz 2.2.1 | 2023-06-01 |
| `chai1/` | Chai-1 | chai_lab 0.6.1 | 2021-01-12 |
| `protenix/` | Protenix | protenix 2.0.0, `protenix_base_20250630_v1.0.0` (open weights with the most training data) | 2025-06-30 |
| `openfold3/` | OpenFold3 | openfold3 0.5.1, OpenBind-0 (`of3-ob-2025-06-30-174k`) | 2025-06-30 |

## How each model is judged fairly (Option A)

Each model runs with its newest weights, so models have different training cutoffs.

- **Which targets count:** a model is judged only on targets it cannot have trained on
  (`new_to_model` in `scores.tsv`):
  - the MVP targets **released** on or after its own cutoff (every cutoff is a PDB release
    date): all 118, except 63 for OpenFold3 and Protenix (cutoff 2025-06-30);
  - its **extended targets**: RNAs deposited before 2023-06-01 (so not in the MVP) but released
    on or after its cutoff, selected with the MVP rules (`results/targets_extended.tsv`,
    `docs/protocol_changelog.md`). `run.sh` includes them automatically.
  - `run.sh` runs only these judged targets. `--all` adds the MVP targets the model may have
    trained on (OpenFold3, Protenix: 118 instead of 63); they get `new_to_model = False`.
- **Similarity:** `python -m rnadata model-similarity` measures `max_seqid` and `max_tm`
  against the RNA structures released before that model's cutoff. The output is
  `results/similarity_by_model.tsv`.
- **Reusing stage 7:**
  - Boltz-2 has the same cutoff as stage 7, so its values are copied.
  - For the other cutoffs, a chunk of 500 references is reused when its best stage 7 hit is
    still a reference at that cutoff. Only the other chunks, and chains stage 7 never used, are
    aligned.
  - `--plan` prints how much is reused before anything runs.
- **Comparing models:** the comparison across all models uses the 63 targets that are new to
  every model. AF3, Boltz-2 and Chai-1 are also compared on the 118 MVP targets, and every pair of
  models on all the targets they share (`results/comparison/pairwise.tsv`).

## Running a model

See [HOW_TO_RUN.md](../HOW_TO_RUN.md). The short version is `bash models/setup.sh <model>`,
then `bash models/run.sh <model> --smoke`, then `bash models/run.sh <model>`. Check progress
with `bash models/status.sh <model>`. When it has finished, run `python -m rnadata score <model>`,
`python evaluation/model_analysis.py <model>`, `python evaluation/base_pairs.py <model>` and
`python evaluation/compare_models.py`.
`python -m rnadata model-similarity` is run once, for all models, before scoring.

## Where things go

| Path | Contents | In git? |
|---|---|---|
| `$PRED_OUT/<model>/inputs/` | one input file per target, plus `order.txt` (shortest first) | no |
| `$PRED_OUT/<model>/raw/<target>/` | everything the model writes | no |
| `$PRED_OUT/<model>/runs/job_*/` | `timing.tsv`, GPU memory (`mem.log`), one log per run | no |
| `$PRED_OUT/<model>/run.log` | what `status.sh` shows the end of | no |
| `$VENVS/<model>/`, `$WEIGHTS/<model>/` | the model's Python environment and weights | no |
| `results/<model>/models/<target>.cif.gz` | the model's top-ranked prediction | yes |
| `results/<model>/predictions.tsv` | seed, sample, ranking score, pTM, pLDDT of that prediction | yes |
| `results/<model>/<model>_runs.tsv` | runtime, peak GPU memory, status (ok/oom/timeout/error) | yes |
| `results/<model>/versions.txt` | package, weights, PyTorch version and GPU used | yes |
| `results/<model>/scores.tsv` | per target: TM-score, RMSD, right fold, the model's confidence, `max_tm` and similarity group at its cutoff, beats nearest, `new_to_model` | yes |
| `results/<model>/figures/` | `evaluation/model_analysis.py <model>`: accuracy by similarity, vs nearest structure, confidence, runtime | yes |
| `results/comparison/` | `evaluation/compare_models.py`: every model's accuracy, runtime, GPU memory and errors; head-to-head on shared targets | yes |
| `results/similarity_by_model.tsv` | `new_to_model`, `max_seqid`, `max_tm` per target and model | yes |

The top-ranked prediction is the one the model itself ranks first, by its own ranking score.
It is never chosen by comparing with the native.

## Files

- `setup.sh`, `run.sh` and `status.sh` are the commands you type. Each takes the model name.
- `common.sh` holds what every model shares:
  - paths and seeds;
  - GPU detection;
  - the resumable run loop: one retry, but not after a timeout, and 3 h per unit, which you can
    change with `MODEL_TIMEOUT`.
- `<model>/setup.sh` creates the venv (uv), installs the pinned version and downloads the weights.
  Downloads show a progress bar and resume where they stopped if setup is run again; a file
  counts as complete only once its size matches the server's (OpenFold3 still uses its own
  `setup_openfold` downloader).
- `<model>/model.sh` holds the model's command line.
- The Python side is `src/rnadata/models.py` (writes the inputs, collects the outputs) and
  `src/rnadata/scoring.py`.

## Protenix with RNA MSA (not run yet)

The brief asks for Protenix with its documented RNA alignment search on and off. "Off" is the run
in `results/protenix/` (`--use_msa false --use_rna_msa false`). "On" is not run. What Protenix
documents (README and `docs/` of [bytedance/Protenix](https://github.com/bytedance/Protenix); check
`runner/rna_msa_search.py --help` for the exact flags of the installed version, they were not
checked on MyDocker):

1. Install HMMER (`nhmmer`, `hmmalign`, `hmmbuild` on the `PATH`) and download the search databases
   Rfam, RNAcentral and NT-RNA (several GB).
2. `python3 runner/rna_msa_search.py` searches the three databases per RNA sequence, merges and
   deduplicates the hits and writes `rna_msa.a3m`.
3. In the input JSON, give the RNA chain `"unpairedMsaPath": "<…>/rna_msa.a3m"` and predict with the
   RNA MSA switched on (`--use_rna_msa true`).

Run it on the 63 targets Protenix is judged on, with the same seeds and settings, into a separate
condition (a new `PRED_OUT` folder), and score it like the other runs. The comparison goes in
`results/protenix/protenix_results.md`. The log of every run must record the alignment source,
as the brief requires.

## Disk space on MyDocker

`/home` (BASE) is 48 GB and is the only disk that survives a restart. Roughly:

| What | Size |
|---|---|
| one model venv (`$VENVS/<model>`) | 6–7 GB |
| AF3 source + venv (`~/alphafold3`) | 6.3 GB |
| model weights (`$WEIGHTS`) | 1–8 GB per model |
| data cache (`$RNA_CACHE`) | 5.6 GB |

- **Caches:** `scripts/mydocker_env.sh` puts the uv and pip download caches in `/tmp`, which is
  large but wiped at restart. Do not move them back to `/home`.
- **Checks:** `setup.sh` stops if less than 12 GB is free, and `run.sh` if less than 3 GB.
- **Freeing space:** once a model's results are collected, scored and pushed, its venv and
  weights can go (`rm -rf $VENVS/<model> $WEIGHTS/<model>`). The same goes for `~/alphafold3`
  after AF3. `setup.sh` reinstalls them if needed. See what uses the space with
  `du -sh $BASE/* | sort -h`.

## V100 notes (compute capability 7.0)

- **PyTorch:** builds for CUDA ≥ 12.8 have no V100 kernels; every run fails with "no kernel image
  is available for execution on the device". Setup now tests a real GPU calculation and, if it
  fails, reinstalls the same torch version built for CUDA 12.6 (`TORCH_CUDA_FALLBACK=cu126`), or
  the newest torch still built for it when that version is not (it then lists any package that
  asks for a newer torch; the smoke test shows whether the model still runs).
  If you hit this error in a run, run `bash models/setup.sh <model>` again.

- **Boltz-2:** runs with `--no_kernels`, because the fast kernels need compute capability ≥ 8.
- **Protenix:** runs with fp32 and the plain PyTorch kernels, including layer norm (`LAYERNORM_TYPE=torch`): its own CUDA layer norm fails to compile on MyDocker.
- **OpenFold3:** runs with the Triton kernels off. On GPUs with less than 40 GB it also uses the
  `low_mem` preset.
- **bf16:** Boltz-2 and Chai-1 compute in bf16, which the V100 does not support natively. It may
  be slow, or it may fail. The smoke test shows which; check `<model>_runs.tsv`.
- **Chai-1:** RNA sequences containing `N` only produce a warning.

## Problems met during setup, and their fixes

The model reports keep only a one-line summary of these.

- **AF3:**
  1. It refused to start on the V100 until XLA flash attention was set (plus an XLA flag for
     compute capability 7.x and unified memory for cards under 40 GB).
  2. The resume check missed finished targets, because AF3 v3.0.5 keeps the job name's case and
     adds a timestamp to repeated output folders.
  3. Copying the top predictions into `results/` was manual until `af3-collect` took it over
     (2026-12-04).
- **Boltz-2:**
  1. Its own weights downloader shows no progress, cannot resume, and takes a cut-off file for a
     complete one; the first setup unpacked a truncated `mols.tar`. Setup now downloads the files
     itself, resumes, checks each size against the server's, and unpacks again if an earlier
     unpacking did not finish.
  2. PyTorch without V100 kernels: see "V100 notes" above.
  3. A reinstall on 2026-12-11 (its venv was no longer on the cluster) failed at import,
     first with `No module named 'packaging.requirements'`, then `cannot import name 'S' from
     'sympy'`: broken packages from the uv cache. Deleting the venv and `/tmp/uv-cache` and running
     setup again fixed it, with the same versions as before (boltz 2.2.1, PyTorch 2.14.1).
- **Chai-1:**
  1. Its own downloader has the same problems and leaves a temporary copy behind after each
     failure. Setup downloads the six model components and the conformer cache (about 1.3 GB)
     itself, at the paths `chai_lab` expects, and deletes those leftovers.
  2. It refuses a non-empty output folder, so each call starts from an empty one; a call cut off
     by the session limit is rerun cleanly.
  3. ESM embeddings are off (`--no-use-esm-embeddings`): protein only, and a multi-GB download.
- **Protenix:** the first smoke test failed twice on 22MW because its CUDA layer norm failed to
  compile; `LAYERNORM_TYPE=torch` fixed it.
- **OpenFold3:**
  1. **Disk space:** the first install stopped with "No space left on device", because the uv
     cache was on `/home`. Caches now go to `/tmp`, and setup checks free space first.
  2. **Input format:** OpenFold3 0.5.1 rejects unknown fields in a chain; the input had a
     `use_msas` field. Removing it fixed the inputs (the MSA server stays off).
  3. **No V100 kernels:** the install pulled PyTorch 2.15.0 built for CUDA ≥ 12.8. Setup now
     installs the newest PyTorch built for CUDA 12.6 (`models/common.sh`, for every model).

Failed setup jobs are not in `<model>_runs.tsv`, which keeps each target's first successful job.
