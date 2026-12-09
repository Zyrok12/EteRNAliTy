"""max_seqid: the highest sequence identity between a target and any reference sequence.

Identity = identical nucleotides in the best significant local alignment / target length
(coverage-aware, like MMseqs2's nident / qlen). A target with no significant alignment gets no hit
(identity 0): aligning whole unrelated RNAs end to end would already pair about half the letters.

1. Shortlist: the references sharing the most distinct 12-nt words with the target (top 20,
   plus any exact copy). A target that shares no 12-nt word with any reference gets no hit.
2. Align: Smith-Waterman local alignment, match +2, mismatch -3, gap -5 (linear), traceback, and
   the identical nucleotides counted.
3. Significance: E-value = K * m * n * exp(-lambda * score), with blastn's gapped constants for
   these scores (lambda 0.625, K 0.41; approximate here, since the gaps are linear), m the target
   length and n the total length of all references. Only alignments with E <= 0.01 count.

Written in numpy instead of MMseqs2, whose nucleotide search output (target labels, taln and
nident) was unreliable here (docs/protocol_changelog.md, 2026-12-09).
"""
from __future__ import annotations

import math
from collections import Counter, defaultdict

import numpy as np

K_WORD, TOP = 12, 20
MATCH, MISMATCH, GAP = 2, -3, -5
LAMBDA, K_STAT, MAX_EVALUE = 0.625, 0.41, 0.01
_CODE = np.full(256, 255, dtype=np.uint8)          # any other letter matches nothing
for _i, _c in enumerate("ACGU"):
    _CODE[ord(_c)] = _i
    _CODE[ord(_c.lower())] = _i
_CODE[ord("T")] = _CODE[ord("t")] = 3              # DNA letters in hybrid references


def encode(seq: str) -> np.ndarray:
    return _CODE[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def words(codes: np.ndarray, k: int = K_WORD) -> set[bytes]:
    """Distinct k-nt words made only of A, C, G, U."""
    b = codes.tobytes()
    bad = np.concatenate([[0], np.cumsum(codes > 3)])   # words with an unknown letter are skipped
    return {b[i:i + k] for i in range(len(codes) - k + 1) if bad[i + k] == bad[i]}


def local_alignment(q: np.ndarray, t: np.ndarray) -> tuple[int, int]:
    """(score, identical nucleotides) of the best local alignment of q and t."""
    n, m = len(q), len(t)
    idx = np.arange(m + 1)
    H = np.zeros((n + 1, m + 1), dtype=np.int32)
    for i in range(1, n + 1):
        s = np.where((t == q[i - 1]) & (t < 4), MATCH, MISMATCH)
        row = np.zeros(m + 1, dtype=np.int32)
        row[1:] = np.maximum(np.maximum(H[i - 1, :-1] + s, H[i - 1, 1:] + GAP), 0)
        # gaps along the reference: row[j] = max over k <= j of row[k] + GAP * (j - k)
        H[i] = np.maximum.accumulate(row - GAP * idx) + GAP * idx
    i, j = np.unravel_index(int(np.argmax(H)), H.shape)
    score, same = int(H[i, j]), 0
    while i > 0 and j > 0 and H[i, j] > 0:
        hit = q[i - 1] == t[j - 1] and q[i - 1] < 4
        if H[i, j] == H[i - 1, j - 1] + (MATCH if hit else MISMATCH):
            same += hit
            i, j = i - 1, j - 1
        elif H[i, j] == H[i - 1, j] + GAP:
            i -= 1
        else:
            j -= 1
    return score, same


def evalue(score: int, m: int, n: int) -> float:
    return K_STAT * m * n * math.exp(-LAMBDA * score)


def max_identity(queries: dict[str, str], refs: dict[str, str]) -> dict[str, float]:
    """{query id: max identity} for every query with a significant alignment to a reference."""
    rcodes = {r: encode(s) for r, s in refs.items()}
    n_total = sum(len(c) for c in rcodes.values())
    by_seq = {s: r for r, s in refs.items()}
    index: dict[bytes, list[str]] = defaultdict(list)
    for r, c in rcodes.items():
        for w in words(c):
            index[w].append(r)
    out = {}
    for q, s in queries.items():
        qc = encode(s)
        shared = Counter(r for w in words(qc) for r in index.get(w, ()))
        exact = [by_seq[s]] if s in by_seq else []           # an exact copy is always aligned
        cands = list(dict.fromkeys(exact + [r for r, _ in shared.most_common(TOP)]))
        best = 0
        for r in cands:
            score, same = local_alignment(qc, rcodes[r])
            if evalue(score, len(qc), n_total) <= MAX_EVALUE:
                best = max(best, same)
        if best:
            out[q] = best / len(qc)
    return out
