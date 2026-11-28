from pathlib import Path, PureWindowsPath

import pandas as pd

from rnadata.cluster import choose_representatives, parse_cluster_tsv, parse_cmscan_tblout
from rnadata.tools import build_command, to_wsl_path

DATA = Path(__file__).parent / "data"


def test_to_wsl_path():
    p = PureWindowsPath(r"C:\Users\ipery\Dropbox\Paris Saclay\x.fa")
    assert to_wsl_path(p) == "/mnt/c/Users/ipery/Dropbox/Paris Saclay/x.fa"


def test_build_command_wsl_quotes_spaces():
    cfg = {"tools": {"use_wsl": True, "wsl_prefix": ["wsl.exe", "--", "bash", "-lc"],
                     "mmseqs": "mmseqs"}}
    cmd = build_command(cfg, "mmseqs", ["easy-cluster", PureWindowsPath(r"C:\a b\in.fa")])
    assert cmd[:4] == ["wsl.exe", "--", "bash", "-lc"]
    assert cmd[4] == "mmseqs easy-cluster '/mnt/c/a b/in.fa'"
    cfg["tools"]["use_wsl"] = False
    assert build_command(cfg, "mmseqs", ["x", Path("in.fa")]) == ["mmseqs", "x", "in.fa"]


def test_wsl_only_on_windows(monkeypatch):
    import rnadata.tools as tools
    cfg = {"tools": {"use_wsl": True, "wsl_prefix": ["wsl.exe"], "mmseqs": "mmseqs"}}
    monkeypatch.setattr(tools.platform, "system", lambda: "Linux")
    assert build_command(cfg, "mmseqs", ["x", Path("/home/a.fa")]) == ["mmseqs", "x", str(Path("/home/a.fa"))]
    monkeypatch.setattr(tools.platform, "system", lambda: "Windows")
    assert build_command(cfg, "mmseqs", ["x"])[0] == "wsl.exe"


def test_parse_cluster_tsv():
    assert parse_cluster_tsv(DATA / "clu.tsv") == {"1AAA_A": "1AAA_A", "2BBB_A": "1AAA_A",
                                                    "3CCC_B": "3CCC_B"}


def test_parse_cmscan_tblout_best_hit():
    hits = parse_cmscan_tblout(DATA / "cmscan.tblout")
    assert hits == {"1EHZ_A": ("RF00005", "tRNA"), "9XYZ_B": ("RF00050", "FMN")}


def test_choose_representatives():
    df = pd.DataFrame([
        dict(pdb_id="A", clu100="c1", resolution=2.5, coverage=1.0, deposit_date="2024-01-01"),
        dict(pdb_id="B", clu100="c1", resolution=1.8, coverage=0.8, deposit_date="2024-02-01"),
        dict(pdb_id="C", clu100="c2", resolution=3.0, coverage=0.9, deposit_date="2024-01-01"),
        dict(pdb_id="D", clu100="c2", resolution=3.0, coverage=1.0, deposit_date="2024-05-01"),
        dict(pdb_id="E", clu100="c3", resolution=None, coverage=1.0, deposit_date="2024-01-01"),
    ])
    reps = choose_representatives(df)
    assert list(df.loc[reps, "pdb_id"]) == ["B", "D", "E"]


def test_tool_available_native_uses_path(monkeypatch):
    import rnadata.tools as tools
    monkeypatch.setattr(tools.platform, "system", lambda: "Linux")
    cfg = {"tools": {"use_wsl": True, "python": "python", "nope": "no-such-tool-xyz"}}
    assert tools.tool_available(cfg, "python") is True
    assert tools.tool_available(cfg, "nope") is False


def test_rfam_only_for_target_splits():
    from rnadata.cluster import rfam_sequences
    df = pd.DataFrame({"seqres_seq": ["AAA", "CCC", "GGG", "AAA"],
                       "split": ["test", "reference", "grey", "reference"]})
    useqs = {"s1": "AAA", "s2": "CCC", "s3": "GGG"}
    assert rfam_sequences(df, useqs) == {"s1": "AAA", "s3": "GGG"}
