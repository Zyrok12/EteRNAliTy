"""Run external tools (MMseqs2, Infernal, US-align), natively or through WSL on Windows."""
from __future__ import annotations

import platform
import shlex
import subprocess
from pathlib import Path, PurePath, PureWindowsPath

import pandas as pd


def wsl_enabled(cfg: dict) -> bool:
    """WSL is only used on Windows; the same config runs natively on Linux (MyDocker, cluster)."""
    return bool(cfg["tools"].get("use_wsl")) and platform.system() == "Windows"


def to_wsl_path(p: PurePath) -> str:
    """C:\\Users\\x y\\f.fa -> /mnt/c/Users/x y/f.fa (absolute Windows paths only)."""
    w = PureWindowsPath(str(p))
    if not w.drive:
        return w.as_posix()
    return "/mnt/" + w.drive.rstrip(":").lower() + "/" + "/".join(w.parts[1:])


def tool_path(cfg: dict, p: PurePath | str) -> str:
    """Path as the tool will see it."""
    if not wsl_enabled(cfg):
        return str(p)
    if isinstance(p, Path):
        p = p.resolve()
    return to_wsl_path(PurePath(p))


def build_command(cfg: dict, name: str, args: list) -> list[str]:
    exe = cfg["tools"].get(name, name)
    conv = [tool_path(cfg, a) if isinstance(a, PurePath) else str(a) for a in args]
    if wsl_enabled(cfg):
        return list(cfg["tools"]["wsl_prefix"]) + [shlex.join([exe, *conv])]
    return [exe, *conv]


def run_tool(cfg: dict, name: str, args: list, **kw) -> subprocess.CompletedProcess:
    cmd = build_command(cfg, name, args)
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw)


def tool_available(cfg: dict, name: str) -> bool:
    exe = cfg["tools"].get(name, name)
    try:
        if wsl_enabled(cfg):
            cmd = list(cfg["tools"]["wsl_prefix"]) + [f"command -v {shlex.quote(exe)}"]
        else:
            cmd = ["bash", "-lc", f"command -v {shlex.quote(exe)}"]
        return subprocess.run(cmd, capture_output=True, timeout=60).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def write_fasta(records: dict[str, str], path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for rid, seq in records.items():
            fh.write(f">{rid}\n{seq}\n")
    return path


def unique_sequences(df: pd.DataFrame, col: str = "seqres_seq") -> dict[str, str]:
    """Stable id per distinct sequence: {'s000001': 'GGAC...'}."""
    return {f"s{i:06d}": s for i, s in enumerate(sorted(set(df[col].dropna())), start=1)}
