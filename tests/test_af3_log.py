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
