# The brief against this repository

Each requirement of Brief 1 (Postic, M2 GENIOMHE RNA) and where it is met. Status: **done**,
**done differently** (with the reason), **not done** (with what is needed).

## Data and protocol

| Requirement | Status | Where |
|---|---|---|
| RCSB query: RNA, resolution ≤ 4 Å, 20–500 nt, no nucleotide-only ligands | done | `config/dataset.yaml`, `src/rnadata/query.py`, `filters.py` |
| Keep deposition and release date of every entry | done | `results/metadata.tsv` (`deposit_date`, `release_date`) |
| Primary set: monomers deposited on/after the latest cutoff (2023-06-01); release-date rule as sensitivity | **done** (primary set) and **done differently** (all-model analysis) | All five models are judged by release date since 2026-12-11, because every cutoff is a release date ([changelog](protocol_changelog.md)). The MVP is the 118 targets deposited on or after 2023-06-01; the deposition rule is recomputed inside each model's judged set in [robustness_results.md §5](../results/comparison/robustness_results.md) |
| Cutoff of each model and its date semantics, primary cutoff = latest | done | `config/dataset.yaml`; [final_results.md](../results/comparison/final_results.md) (How the models were judged) |
| Reference set: RNA chains released before the cutoff | done | `results/reference.tsv`, `results/similarity_by_model.tsv` |
| Clustering as in RNA3DB (sequence and structure), Rfam family labels | done | `src/rnadata/cluster.py` (MMseqs2 100/90/80%, Infernal against Rfam 15.1) |
| Freeze the protocol (filters, cutoffs, metrics, bins, tests, versions) | done | `config/`, `docs/protocol_changelog.md`, `results/*/versions.txt` |
| CASP17 targets (optional) | not done | |

## Predictors and alignments

| Requirement | Status | Where |
|---|---|---|
| Boltz-2 and Chai-1, single sequence for RNA, 3 seeds | done | `models/`, `results/boltz2`, `results/chai1` |
| Protenix and OpenFold3 (main extension) | done | `results/protenix`, `results/openfold3` |
| AlphaFold 3 (only if weights available) | done | `results/af3` (single-sequence; weights are not in the repository) |
| RNAPro | not done | optional, needs alignments and templates |
| Protenix with and without its RNA alignment search | **not done** | only the single-sequence run exists. Needs MyDocker: see [models/README.md](../models/README.md#protenix-with-rna-msa-not-run-yet) |
| AF3 with its MSA search | not done | optional, `models/af3/README.md` |
| Alignments only through documented routes, recorded per run | done, by construction | every run is single-sequence; the exact command of each model is in `models/*/model.sh` (the run logs record no alignment because none was used; AF3's log has `t_msa_s` = 0) |

## Metrics and statistics

| Requirement | Status | Where |
|---|---|---|
| TM-score (US-align), fraction with TM > 0.45 (strictly greater, since 2026-12-23) | done | `results/<model>/scores.tsv` |
| RMSD | done | `scores.tsv` (US-align) |
| INF | done | `results/<model>/base_pairs.tsv` (RNApolis; canonical and non-canonical) |
| lDDT against the experimental structure | **done differently** | `results/<model>/lddt.tsv`, `src/rnadata/lddt.py`: our own implementation of the standard all-atom lDDT (15 Å, thresholds 0.5/1/2/4 Å), tested, not RNAdvisor (a Docker wrapper) |
| Clash | **done differently** | heavy-atom proxy (pairs closer than 2.2 Å, no hydrogens), not MolProbity's clashscore: `evaluation/clash.py`, `results/comparison/clash.tsv`, [robustness_results.md §9](../results/comparison/robustness_results.md) |
| MMseqs2 and Infernal similarity, US-align structural similarity | done | `results/similarity_by_model.tsv` |
| Primary analysis: 68 MVP monomers deposited on/after 2023-06-01, AF3, Boltz-2 and Chai-1, both curves, paired statistics | done | [robustness_results.md §8](../results/comparison/robustness_results.md), `primary_set_*.tsv` |
| Curve against max sequence identity, with bootstrap intervals | done | [robustness_results.md §1](../results/comparison/robustness_results.md), `similarity_curves.tsv` |
| Curve against max TM-score to a pre-cutoff structure, with intervals | done | same |
| Paired Wilcoxon between tools | done | `results/comparison/pairwise.tsv` |
| Bootstrap of the paired difference | done | `pairwise.tsv` (`mean_diff_lo/hi`, `median_diff_lo/hi`) |
| Breakdown by length, Rfam family type, pseudoknots | done | [robustness_results.md §4](../results/comparison/robustness_results.md), `breakdowns.tsv` |
| Association, not memorisation | done | stated in every report |

## Weeks 9–16

| Requirement | Status | Where |
|---|---|---|
| Stretch: RNA–RNA and protein–RNA complexes with interface metrics | not done | the targets are single RNA chains (monomers and homomers, from SEQRES) |
| Failure modes: long RNAs, pseudoknots, multimers | done | length, pseudoknot and context breakdowns in robustness_results.md |
| 3–5 case studies with visual comparison | done | [robustness_results.md §7](../results/comparison/robustness_results.md), `case_studies.png` (backbone traces; ChimeraX or PyMOL renderings would be nicer) |
| Robustness: deposition against release rule | done | robustness_results.md §5 |
| Robustness: resolution filter | done | robustness_results.md §6 |
| Robustness: seeds | **not done** | only the top-ranked of 15 candidates is kept in the repository. Needs the raw outputs on MyDocker (`$PRED_OUT/<model>/raw/`) |
| Figures, report, code, environment files | partly | figures and `environment.yml` done; the written report is not in the repository |

## Reproducibility

`environment.yml`, `pyproject.toml`, per-model `versions.txt`, run logs with GPU, seeds and
runtime, the protocol changelog and 111 offline tests (`python -m pytest`).
