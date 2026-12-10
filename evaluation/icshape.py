"""Agreement of each model's predicted base pairs with chemical probing data (icSHAPE, SHAPE-MaP).

    python evaluation/icshape.py extract   # downloads ~60 MB (streamed), writes reactivity.tsv
    python evaluation/icshape.py score     # writes auc.tsv, figures/ (needs: pip install rnapolis)

SHAPE-type reagents acylate the 2'-OH of flexible nucleotides, so unpaired nucleotides react more
than paired ones. For each target and structure (native, then each model's top prediction on the
targets it is judged on), the AUC is the probability that a nucleotide the structure leaves
unpaired is more reactive than one it pairs (1 = reactivity separates them perfectly, 0.5 =
chance). Paired = in a canonical base pair (cWW A-U, G-C, G-U, RNApolis, as in base_pairs.py).
auc_any_pair repeats it counting non-canonical pairs too, as a robustness check only: those
nucleotides are often flexible enough to react.

A nucleotide whose base is missing from the native is not evidence of "unpaired", so every structure
of a target is scored on the probed nucleotides the native resolves (n_scored). Two targets have no
native control, and their predictions are scored on every probed nucleotide: 8TSV (its native pairs
with a second chain) and 8TJX (the probed part is not resolved).

Targets are mapped onto the probed transcript or genome by local alignment; only nucleotides
identical to it and with a reactivity value are used. The datasets below come from RASP v2
(rasp2.zhanglab.net) and GEO. The search was not exhaustive.

Output (supplementary/icshape/): reactivity.tsv, auc.tsv, figures/<PDB id>.png.
"""
from __future__ import annotations

import argparse
import gzip
import io
import logging
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from rnadata.evaluation import ALL_MODELS, NAMES, read_scores
from rnadata.scoring import RESULTS, prediction_path

OUT = RESULTS.parent / "supplementary" / "icshape"
RASP = "http://rasp2.zhanglab.net/api/downloadfile/"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153984/suppl/GSE153984_SARS2-icSHAPE.xlsx"
MASC_REGION = ("11", 65505900, 65506400)   # hg38, around the mascRNA end of MALAT1 (+ strand)

# id, method, condition, source, loader arguments, targets
DATASETS = [
    ("sars2_invivo", "icSHAPE", "in cells", "Sun et al. 2021, Cell (GSE153984)",
     ("xlsx", "SARS2-invivo"), ["9E9Q_A", "7MKY_A"]),
    ("sars2_invitro", "icSHAPE", "refolded", "Sun et al. 2021, Cell (GSE153984)",
     ("xlsx", "SARS2-invitro"), ["9E9Q_A", "7MKY_A"]),
    ("zika_invivo", "icSHAPE", "in cells", "Li et al. 2018, Cell Host Microbe (RASP)",
     ("rasp", "Zika/CellHost/zika_vivo.bed.gz", "Zika.fa.gz"),
     ["7U4A_A", "8TJX_A", "7LYG_A", "8TSV_D"]),
    ("zika_invitro", "icSHAPE", "refolded", "Li et al. 2018, Cell Host Microbe (RASP)",
     ("rasp", "Zika/CellHost/zika_vitro.bed.gz", "Zika.fa.gz"),
     ["7U4A_A", "8TJX_A", "7LYG_A", "8TSV_D"]),
    ("dengue_exvirion", "SHAPE-MaP", "ex virion", "Dethoff et al. 2018, PNAS (RASP)",
     ("rasp", "Dengue/PNAS_Dengue_Weeks/exviron_1M7.bed.gz", "Dengue.fa.gz"), ["7LYF_A"]),
    ("dengue_virion", "SHAPE-MaP", "in virions", "Dethoff et al. 2018, PNAS (RASP)",
     ("rasp", "Dengue/PNAS_Dengue_Weeks/inviron_1M7.bed.gz", "Dengue.fa.gz"), ["7LYF_A"]),
    ("dengue_refolded", "SHAPE-MaP", "refolded", "Dethoff et al. 2019, Biochemistry (RASP)",
     ("rasp", "Dengue/SHAPE-MaP_Biochemistry_2019_Dethoff/Refolded_1M7_Reactivity.bed.gz", "Dengue.fa.gz"),
     ["7LYF_A"]),
    ("k562_invivo", "icSHAPE", "in cells", "Chan et al. 2021, NAR (RASP)",
     ("rasp", "hg38/icSHAPE_NAR_2021_Chan/invivo.bed.gz", MASC_REGION), ["8V1I_B", "8V1H_A", "8K2Z_A"]),
    ("k562_invitro", "icSHAPE", "refolded", "Chan et al. 2021, NAR (RASP)",
     ("rasp", "hg38/icSHAPE_NAR_2021_Chan/invitro.bed.gz", MASC_REGION), ["8V1I_B", "8V1H_A", "8K2Z_A"]),
    ("hiv_1m7", "SHAPE-MaP", "genomic RNA (RASP: in vivo)", "Siegfried et al. 2014, Nat Methods (RASP)",
     ("rasp", "HIV/Weeks_NatureMethod_2014/1M7.bed.gz", "HIV.fa.gz"), ["9DE6_A", "9DE7_A", "9DE8_A", "8UO6_B"]),
    ("ecoli_incell", "SHAPE-MaP", "in cells", "Mustoe et al. 2018, Cell (RASP)",
     ("rasp", "ecoli/Cell_2018/incell_SHAPE.bed.gz", "ecoli.fa.gz"), ["9J4N_A", "7EQJ_A"]),
    ("ecoli_cellfree", "SHAPE-MaP", "cell-free", "Mustoe et al. 2018, Cell (RASP)",
     ("rasp", "ecoli/Cell_2018/cellfree_SHAPE.bed.gz", "ecoli.fa.gz"), ["9J4N_A", "7EQJ_A"]),
]
RNA = {"9E9Q_A": "SARS-CoV-2 SL5", "7MKY_A": "SARS-CoV-2 frameshift element", "7U4A_A": "Zika xrRNA1",
       "7LYG_A": "Zika stem-loop A", "7LYF_A": "Dengue stem-loop A",
       "8TJX_A": "Zika xrRNA1 in a ribozyme scaffold", "8TSV_D": "Zika SLA top stem", "8V1I_B": "Human mascRNA",
       "8V1H_A": "Human pre-mascRNA", "8K2Z_A": "Human mascRNA A2G", "9DE6_A": "HIV TAR",
       "9DE7_A": "HIV TAR G16A/A17G", "9DE8_A": "HIV TAR, CaCl₂ soak", "8UO6_B": "HIV RRE stem-loop II",
       "9J4N_A": "E. coli tRNA-Leu", "7EQJ_A": "E. coli tRNA-Val"}
NO_CONTROL = {"8TSV_D": "pairs with\na second chain", "8TJX_A": "not resolved"}
SHORT = {"hiv_1m7": "genomic RNA"}                   # shorter axis label than the dataset's condition
log = logging.getLogger("icshape")
COMP = str.maketrans("ACGU", "UGCA")


# ---------------------------------------------------------------- mapping

def align(q: str, s: str, match=2, mismatch=-3, gap=-5) -> tuple[int, list[tuple[int, int]]]:
    """Smith-Waterman score and aligned (query index, subject index) pairs, both 0-based."""
    n, m = len(q), len(s)
    H = np.zeros((n + 1, m + 1), int)
    sb = np.frombuffer(s.encode(), "S1")
    for i in range(1, n + 1):
        row = np.zeros(m + 1, int)
        row[1:] = np.maximum(0, np.maximum(H[i - 1, :-1] + np.where(sb == q[i - 1].encode(), match, mismatch),
                                           H[i - 1, 1:] + gap))
        for j in range(1, m + 1):
            row[j] = max(row[j], row[j - 1] + gap)
        H[i] = row
    i, j = np.unravel_index(H.argmax(), H.shape)
    best, pairs = int(H[i, j]), []
    while i > 0 and j > 0 and H[i, j] > 0:
        if H[i, j] == H[i - 1, j - 1] + (match if q[i - 1] == s[j - 1] else mismatch):
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif H[i, j] == H[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
    return best, pairs[::-1]


def locate(q: str, refs: list[tuple[str, str, np.ndarray]], k: int = 10, flank: int = 60):
    """Best local alignment of q over every reference sequence (name, 5'->3' sequence, reactivity):
    10-mer anchors propose offsets, each is aligned in a window; ties go to more probed nucleotides.
    Returns (name, sequence, pairs, reactivity) or None."""
    best = None
    for name, s, react in refs:
        offs = {}
        for i in range(len(q) - k + 1):
            j = s.find(q[i:i + k])
            while j >= 0:
                offs[j - i] = offs.get(j - i, 0) + 1
                j = s.find(q[i:i + k], j + 1)
        for o, _ in sorted(offs.items(), key=lambda x: -x[1])[:3]:
            lo = max(0, o - flank)
            score, pairs = align(q, s[lo:o + len(q) + flank])
            pairs = [(i, j + lo) for i, j in pairs]
            key = (score, sum(not np.isnan(react[j]) for _, j in pairs))
            if best is None or key > best[0]:
                best = (key, name, s, pairs, react)
    return None if best is None else best[1:]


# ---------------------------------------------------------------- downloads

def _get(url: str, **params) -> bytes:
    r = requests.get(url, params=params, timeout=600)
    r.raise_for_status()
    return r.content


def _fasta(data: bytes) -> dict[str, str]:
    seqs, name = {}, None
    for line in gzip.decompress(data).decode().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v).upper().replace("T", "U") for k, v in seqs.items()}


def _bed_lines(path: str):
    """Stream a RASP bed (a tar holding one .bed.gz) line by line."""
    with requests.get(RASP, params={"filetype": "bed", "filelist": path}, stream=True, timeout=600) as r:
        r.raise_for_status()
        with tarfile.open(fileobj=r.raw, mode="r|") as tar:
            for member in tar:
                if member.isfile():
                    with gzip.open(tar.extractfile(member), "rt") as f:
                        yield from f


def references(loader: tuple) -> list[tuple[str, str, np.ndarray]]:
    """Both strands of every probed sequence as (name, 5'->3' sequence, reactivity)."""
    if loader[0] == "xlsx":
        x = pd.read_excel(io.BytesIO(_get(GEO)), sheet_name=loader[1], header=None)
        seq = "".join(x[1]).upper().replace("T", "U")
        return [("SARS-CoV-2", seq, x[2].to_numpy(float))]
    _, bed, ref = loader
    if isinstance(ref, tuple):                       # a region of hg38, fetched from Ensembl
        chrom, start, end = ref
        seq = _get(f"https://rest.ensembl.org/sequence/region/human/{chrom}:{start + 1}..{end}:1",
                   **{"content-type": "text/plain"}).decode().strip().upper().replace("T", "U")
        seqs, offset = {f"chr{chrom}": seq}, {f"chr{chrom}": start}
    else:
        seqs = _fasta(_get(RASP, filetype="fasta", filelist=ref))
        offset = dict.fromkeys(seqs, 0)
    react = {(c, st): np.full(len(s), np.nan) for c, s in seqs.items() for st in "+-"}
    for line in _bed_lines(bed):
        c, s, e, _, v, st = line.rstrip("\n").split("\t")[:6]
        if c in seqs and v != "NA":
            s, e = int(s) - offset[c], int(e) - offset[c]
            if e > 0 and s < len(seqs[c]):
                react[c, st][max(s, 0):e] = float(v)
    out = []
    for c, s in seqs.items():
        out.append((f"{c}(+)", s, react[c, "+"]))
        out.append((f"{c}(-)", s.translate(COMP)[::-1], react[c, "-"][::-1]))
    return out


def extract() -> pd.DataFrame:
    t = pd.concat([pd.read_csv(RESULTS / f"targets_{s}.tsv", sep="\t") for s in ("mvp", "extended")])
    seqres = dict(zip(t.pdb_id + "_" + t.label_asym_id, t.seqres_seq))
    rows = []
    for ds, method, cond, source, loader, targets in DATASETS:
        log.info("downloading %s", ds)
        refs = references(loader)
        for tid in targets:
            q = seqres[tid].upper().replace("T", "U")
            hit = locate(q, refs)
            if hit is None:
                log.warning("%s: %s not found", ds, tid)
                continue
            name, s, pairs, react = hit
            same = [(i, j) for i, j in pairs if q[i] == s[j]]
            kept = [(i, j) for i, j in same if not np.isnan(react[j])]
            log.info("%s %s: %s, %d aligned, %d identical, %d probed", ds, tid, name, len(pairs),
                     len(same), len(kept))
            rows += [{"dataset": ds, "method": method, "condition": cond, "source": source,
                      "target_id": tid, "ref": name, "ref_pos": j + 1, "pos": i + 1, "nt": q[i],
                      "reactivity": round(float(react[j]), 4)} for i, j in kept]
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "reactivity.tsv", sep="\t", index=False, lineterminator="\n")
    print(f"{len(df)} probed nucleotides -> {OUT / 'reactivity.tsv'}")
    print(df.groupby(["dataset", "target_id"]).size().to_string())
    return df


# ---------------------------------------------------------------- scoring

def auc(unpaired, paired) -> float | None:
    """P(unpaired reactivity > paired reactivity), ties count half (Mann-Whitney U / n1 n2)."""
    u, p = np.asarray(unpaired, float), np.asarray(paired, float)
    if not len(u) or not len(p):
        return None
    return float(((u[:, None] > p).sum() + 0.5 * (u[:, None] == p).sum()) / (len(u) * len(p)))


def pairing(path, seq: str) -> dict[int, str]:
    """Position -> "canonical" (in a canonical pair) or "other" (only in non-canonical pairs)."""
    from base_pairs import base_pairs
    state = {}
    for i, j, _, canonical in sorted(base_pairs(path, seq), key=lambda p: p[3]):   # canonical last
        state[i] = state[j] = "canonical" if canonical else "other"
    return state


def structures(targets) -> dict[str, dict[str, dict[int, str]]]:
    """target -> {"native" or model: pairing}, each model only on the targets it is judged on."""
    from base_pairs import seqres
    logging.getLogger("rnapolis").setLevel(logging.ERROR)
    seqs, out = seqres(), {t: {} for t in targets}
    for tid in out:
        out[tid]["native"] = pairing(RESULTS / "natives" / f"{tid}.pdb.gz", seqs[tid])
    for m in ALL_MODELS:
        s = read_scores(m)
        for tid in out if s is not None else ():
            if tid in set(s.target_id[s.new_to_model.astype(bool)]) and prediction_path(m, tid).exists():
                out[tid][m] = pairing(prediction_path(m, tid), seqs[tid])
    return out


def scored_positions(tid: str) -> set[int] | None:
    """Positions the native resolves; None (no restriction) for targets without a native control."""
    from base_pairs import resolved
    return None if tid in NO_CONTROL else resolved(RESULTS / "natives" / f"{tid}.pdb.gz")


def score() -> pd.DataFrame:
    react = pd.read_csv(OUT / "reactivity.tsv", sep="\t")
    rows = []
    pairs = structures(react.target_id.unique())
    for (ds, tid), r in react.groupby(["dataset", "target_id"], sort=False):
        ok, n_probed = scored_positions(tid), len(r)
        r = r if ok is None else r[r.pos.isin(ok)]
        native = r.pos.map(pairs[tid]["native"]) == "canonical"
        for name, state in pairs[tid].items():
            if name == "native" and ok is None:
                continue
            st = r.pos.map(state)
            can, anyp = st == "canonical", st.notna()
            rows.append({"dataset": ds, "method": r.method.iloc[0], "condition": r.condition.iloc[0],
                         "target_id": tid, "structure": name, "n_probed": n_probed, "n_scored": len(r),
                         "n_paired": int(can.sum()), "n_unpaired": int((~can).sum()),
                         "n_noncanonical_only": int((st == "other").sum()),
                         "n_differ_from_native": None if ok is None else int((can != native).sum()),
                         "auc": auc(r.reactivity[~can], r.reactivity[can]),
                         "auc_any_pair": auc(r.reactivity[~anyp], r.reactivity[anyp])})
    df = pd.DataFrame(rows).round(4).astype({"n_differ_from_native": "Int64"})
    df.to_csv(OUT / "auc.tsv", sep="\t", index=False, lineterminator="\n")
    for col in ("auc", "auc_any_pair"):
        print(f"\n{col}\n" + df.pivot_table(index=["target_id", "dataset"], columns="structure",
                                           values=col, sort=False).round(2).to_string())
    plot(react, pairs, df)
    return df


# ---------------------------------------------------------------- figures

def plot(react: pd.DataFrame, pairs: dict, scores: pd.DataFrame) -> None:
    """figures/<target>.png: reactivity per nucleotide (one panel per condition) above the pairing
    of the native and of each model; shaded columns are where a model's canonical pairing differs
    from the native's."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from base_pairs import resolved, seqres
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    ink, ink2, grid, bar, shade = "#0b0b0b", "#52514e", "#e6e5e0", "#7d7c75", "#fde3d3"
    fill = {"canonical": "#104281", "other": "#86b6ef", None: "white"}
    (OUT / "figures").mkdir(exist_ok=True)
    seqs = seqres()
    for tid, r in react.groupby("target_id", sort=False):
        seq, states = seqs[tid], pairs[tid]
        modelled = resolved(RESULTS / "natives" / f"{tid}.pdb.gz")
        lo, hi = r.pos.min(), r.pos.max()
        probed, ok = set(r.pos), scored_positions(tid)
        used = probed if ok is None else probed & ok
        differ = [] if ok is None else [i for i in sorted(used) if len(
            {s.get(i) == "canonical" for s in states.values()}) > 1]
        dss = list(r.dataset.unique())
        n, k = hi - lo + 1, len(states)
        w = max(7.2, 0.125 * n + 2.2)
        heights = [1.15] * len(dss) + [0.24 * k + 0.2]
        fig, axes = plt.subplots(len(heights), 1, figsize=(w, sum(heights) + 1.15), sharex=True, dpi=150,
                                 gridspec_kw={"height_ratios": heights, "hspace": 0.16})
        for ax in axes:
            for i in differ:
                ax.axvspan(i - 0.5, i + 0.5, color=shade, lw=0, zorder=0)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color(ink2)
            ax.tick_params(colors=ink2, labelsize=8)
        for ax, ds in zip(axes, dss):
            x = r[r.dataset == ds]
            top = min(x.reactivity.max(), 2.0)             # one extreme value must not flatten the rest
            ax.bar(x.pos, x.reactivity.clip(upper=top), width=0.72, color=bar, zorder=2)
            for q in x[x.reactivity > top].itertuples():
                ax.annotate(f"{q.reactivity:.1f}", (q.pos, top), (0, 1), textcoords="offset points",
                            ha="center", fontsize=7.5, color=ink)
            ax.axhline(0, color=ink2, lw=0.7, zorder=3)
            ax.set_ylim(min(0, x.reactivity.min()) * 1.05, top * 1.12)
            ax.grid(axis="y", color=grid, lw=0.7)
            ax.set_axisbelow(True)
            ax.set_ylabel(f"{x.method.iloc[0]}\n{SHORT.get(ds, x.condition.iloc[0])}", fontsize=8, color=ink2)
            ax.tick_params(axis="x", length=0)
        ax = axes[-1]
        for row, (name, s) in enumerate(states.items()):
            for i in range(lo, hi + 1):
                if name == "native" and i not in modelled:
                    ax.text(i, row, "×", ha="center", va="center", fontsize=8, color=ink2)
                    continue
                ax.add_patch(Rectangle((i - 0.41, row - 0.36), 0.82, 0.72, facecolor=fill[s.get(i)],
                                       edgecolor="#b4b3ab" if s.get(i) is None else "none", lw=0.6, zorder=2,
                                       alpha=1 if i in used else 0.3))
            a = scores[(scores.target_id == tid) & (scores.structure == name)].set_index("dataset").auc
            txt = ("no AUC: " + NO_CONTROL[tid] if name == "native" and ok is None
                   else " / ".join(f"{a[d]:.2f}" for d in dss))
            ax.text(1.01, row, txt, va="center", fontsize=8, color=ink, transform=ax.get_yaxis_transform())
        conds = [SHORT.get(d, r.condition[r.dataset == d].iloc[0]) for d in dss]
        ax.text(1.01, -0.62, "AUC" + (":\n" + " / ".join(conds) if len(dss) > 1 else ""), va="bottom",
                fontsize=8, color=ink2, transform=ax.get_yaxis_transform())
        ax.set_yticks(range(k), [NAMES.get(m, "Native") for m in states], fontsize=8.5, color=ink)
        ax.set_ylim(k - 0.45, -0.55)
        ax.set_xlim(lo - 0.8, hi + 0.8)
        ticks = range(lo, hi + 1)
        ax.set_xticks(ticks, [seq[i - 1] + (f"\n{i}" if i % 10 == 0 else "") for i in ticks], fontsize=7)
        ax.tick_params(axis="both", length=0)
        ax.spines[["left", "bottom"]].set_visible(False)
        fig.suptitle(f"{RNA[tid]} ({tid[:4]}): reactivity and base pairing of each nucleotide",
                     x=axes[0].get_position().x0, y=1 - 0.12 / fig.get_figheight(), ha="left", va="top",
                     fontsize=10.5, color=ink)
        keys = [Patch(facecolor=fill["canonical"], label="canonical pair"),
                Patch(facecolor=fill["other"], label="non-canonical pair only"),
                Patch(facecolor="white", edgecolor="#b4b3ab", label="unpaired")]
        if len(used) < n:
            keys.append(Patch(facecolor=fill["canonical"], alpha=0.3, label="faded: not scored"))
        if not set(range(lo, hi + 1)) <= modelled:
            keys.append(Line2D([], [], ls="", marker="x", ms=4, color=ink2, label="not in the native"))
        if differ:
            keys.append(Patch(facecolor=shade, label="canonical pairing differs from the native"))
        fig.legend(handles=keys, loc="lower left", bbox_to_anchor=(axes[0].get_position().x0 - 0.01, 0.0),
                   ncol=len(keys), frameon=False, fontsize=7.5, handlelength=1.1, columnspacing=1.2,
                   labelcolor=ink2)
        fig.subplots_adjust(top=1 - 0.42 / fig.get_figheight(), bottom=0.62 / fig.get_figheight())
        fig.savefig(OUT / "figures" / f"{tid[:4]}.png", bbox_inches="tight")
        plt.close(fig)
    print(f"\n{react.target_id.nunique()} figures -> {OUT / 'figures'}")


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    sys.path.insert(0, str(Path(__file__).parent))
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("step", choices=["extract", "score"])
    {"extract": extract, "score": score}[ap.parse_args().step]()


if __name__ == "__main__":
    main()
