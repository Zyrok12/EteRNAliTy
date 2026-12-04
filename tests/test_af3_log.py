from pathlib import Path

import pytest

from rnadata.af3_log import collect, parse_af3_log

DATA = Path(__file__).parent / "data"


def test_parse_af3_log_timings():
    p = parse_af3_log((DATA / "af3_run.log").read_text())
    assert p["t_featurise_s"] == pytest.approx(2.51)
    assert p["t_inference_s"] == {1: 95.20, 2: 20.10, 3: 19.90}
    assert p["oom"] is False
    assert p["t_msa_s"] == 0.0


def test_parse_af3_log_oom():
    p = parse_af3_log("...\njaxlib.xla_extension.XlaRuntimeError: RESOURCE_EXHAUSTED: Out of memory\n")
    assert p["oom"] is True
    assert "RESOURCE_EXHAUSTED" in p["stderr_tail"]


def test_collect_peak_memory_window(tmp_path):
    job = tmp_path / "job_1"
    (job / "logs").mkdir(parents=True)
    (job / "logs" / "9XYZ_A.log").write_text((DATA / "af3_run.log").read_text())
    (job / "timing.tsv").write_text(
        "target\tstart\tend\texit_code\tgpu_model\tattempt\n"
        "9XYZ_A\t100.0\t200.0\t0\tNVIDIA A100-SXM4-80GB\t1\n")
    (job / "mem.log").write_text("90.0, 30000\n150.0, 12000\n180.0, 15000\n250.0, 40000\n")
    df = collect(tmp_path, condition="single_seq")
    assert len(df) == 3                                   # one row per seed
    assert set(df["peak_gpu_mem_mib"]) == {15000}
    assert set(df["status"]) == {"ok"}
    assert df.loc[df["seed"] == 1, "t_inference_s"].item() == pytest.approx(95.2)
    assert bool(df.loc[df["seed"] == 1, "first_in_job"].item()) is True
    assert (tmp_path / "af3_runs.tsv").exists()


def _job(root, name, target, log_text, start=100.0):
    job = root / name
    (job / "logs").mkdir(parents=True)
    (job / "logs" / f"{target}.log").write_text(log_text)
    (job / "timing.tsv").write_text("target\tstart\tend\texit_code\tgpu_model\tattempt\n"
                                    f"{target}\t{start}\t{start + 50}\t0\tV100\t1\n")


def test_collect_keeps_first_successful_run_per_target(tmp_path):
    log = (DATA / "af3_run.log").read_text()
    _job(tmp_path, "job_20261128_174242_single_seq", "9XYZ_A", log)
    _job(tmp_path, "job_20261128_180900_single_seq", "9XYZ_A", log, start=500.0)   # rerun
    df = collect(tmp_path, condition="single_seq")
    assert len(df) == 3
    assert set(df["job"]) == {"job_20261128_174242_single_seq"}


def test_collect_output_size_with_original_case_folder(tmp_path):
    _job(tmp_path, "job_1", "9XYZ_A", (DATA / "af3_run.log").read_text())
    pred = tmp_path / "pred" / "9XYZ_A"
    pred.mkdir(parents=True)
    (pred / "9XYZ_A_model.cif").write_bytes(b"x" * 2**20)
    df = collect(tmp_path, condition="single_seq", predictions_dir=tmp_path / "pred")
    assert set(df["output_mb"]) == {1.0}


def test_copy_top_models_into_results(tmp_path):
    import gzip

    import pandas as pd

    from rnadata.af3_log import copy_top_models
    pred = tmp_path / "predictions"
    for folder, name in (("7AAA_A", "7AAA_A"), ("7bbb_a_20261204_101010", "7bbb_a")):   # case kept / timestamped
        (pred / folder / "seed-1_sample-0").mkdir(parents=True)
        (pred / folder / f"{name}_model.cif").write_text(f"data_{name}\n")
        (pred / folder / f"{name}_summary_confidences.json").write_text('{"ptm": 0.5}')
        (pred / folder / f"{name}_ranking_scores.csv").write_text("seed,sample,ranking_score\n")
    runs = pd.DataFrame({"target_id": ["7AAA_A", "7AAA_A", "7BBB_A", "7CCC_A"],
                         "status": ["ok", "ok", "ok", "error"]})
    out = tmp_path / "results" / "single_seq"
    assert copy_top_models(runs, pred, out) == 2
    with gzip.open(out / "7AAA_A" / "7AAA_A_model.cif.gz", "rt") as fh:
        assert fh.read() == "data_7AAA_A\n"
    assert (out / "7BBB_A" / "7BBB_A_summary_confidences.json").exists()
    assert (out / "7BBB_A" / "7BBB_A_ranking_scores.csv").exists()
    assert not (out / "7CCC_A").exists()
    assert copy_top_models(runs, pred, out) == 0          # already copied: left as they are


def test_af3_collect_cli_writes_results(tmp_path):
    from rnadata.cli import main
    runs = tmp_path / "af3_out" / "single_seq" / "runs"
    _job(runs, "job_1", "9XYZ_A", (DATA / "af3_run.log").read_text())
    (runs / "versions.txt").write_text("af3_version=v3.0.5\n")
    pred = tmp_path / "af3_out" / "single_seq" / "predictions" / "9XYZ_A"
    pred.mkdir(parents=True)
    (pred / "9XYZ_A_model.cif").write_text("data_9XYZ_A\n")
    main(["af3-collect", str(runs), "--condition", "single_seq", "--results", str(tmp_path / "res")])
    out = tmp_path / "res" / "af3"
    assert (out / "af3_runs.tsv").exists() and (out / "versions.txt").exists()
    assert (out / "single_seq" / "9XYZ_A" / "9XYZ_A_model.cif.gz").exists()
