from pathlib import Path

import pytest

from rnadata.similarity import count_identities, parse_m8_max_identity, parse_usalign_outfmt2

DATA = Path(__file__).parent / "data"


QSEQS = {"q1": "GGGAAAUCCA", "q2": "ACGUACGU", "q3": "UUUU"}
TSEQS = {"r1": "GGGAAGUCC", "r2": "GGGAAAUCC", "r3": "ACGUUACGA"}


def test_parse_m8_max_identity():
    best = parse_m8_max_identity(DATA / "search.m8", QSEQS, TSEQS)
    assert best["q1"] == pytest.approx(9 / 10)     # best of the two hits, over the query length
    assert best["q2"] == pytest.approx(7 / 8)      # gap in the query; mismatch not counted
    assert "q3" not in best


def test_count_identities_either_gap_convention():
    # the same alignment whichever of I/D the CIGAR uses for a target-only residue
    for cigar in ("4M1D4M", "4M1I4M"):
        assert count_identities("ACGUACGU", "ACGUUACGA", 1, 1, cigar, qspan=8) == 7
    assert count_identities("AACGU", "ACGU", 2, 1, "4M", qspan=4) == 4    # offsets


def test_parse_m8_all_zero_identity_fails(tmp_path):
    m8 = tmp_path / "search.m8"
    m8.write_text("q1\tr1\t1\t4\t1\t4M\n")
    with pytest.raises(RuntimeError):
        parse_m8_max_identity(m8, {"q1": "AAAA"}, {"r1": "CCCC"})


def test_check_exact_copies():
    from rnadata.similarity import check_exact_copies
    check_exact_copies({"q1": 1.0}, {"q1": "ACGU", "q2": "GGGG"}, {"r1": "ACGU"})   # q2: no copy
    with pytest.raises(RuntimeError):
        check_exact_copies({"q1": 0.3}, {"q1": "ACGU"}, {"r1": "ACGU"})


def test_seq_search_uses_coordinates(monkeypatch, tmp_path):
    import pandas as pd
    import rnadata.similarity as sim
    calls = []
    monkeypatch.setattr(sim, "run_tool", lambda cfg, name, args: calls.append(args))
    monkeypatch.setattr(sim, "parse_m8_max_identity", lambda path, q, t: {})
    q = pd.DataFrame({"pdb_id": ["9XYZ"], "label_asym_id": ["A"], "seqres_seq": ["GGAUCC"]})
    r = q.assign(seqres_seq=["CCCCCC"])
    sim._seq_similarity({}, q, r, tmp_path)
    args = [str(a) for a in calls[0]]
    assert args[args.index("--alignment-mode") + 1] == "3"
    assert args[args.index("--format-output") + 1] == "query,target,qstart,qend,tstart,cigar"


def test_parse_usalign_outfmt2():
    rows = parse_usalign_outfmt2((DATA / "usalign_outfmt2.txt").read_text())
    assert rows == [("9XYZ_A", "1EHZ_A", 0.4123), ("9XYZ_A", "2BBB_C", 0.8123)]


def test_similarity_queries_mvp_contexts_only():
    import pandas as pd
    from rnadata.config import load_config
    from rnadata.similarity import similarity_queries
    df = pd.DataFrame({"is_rep": [True, True, True, False, True],
                       "split": ["test", "test", "grey", "test", "reference"],
                       "context": ["rna_monomer", "protein_rna", "rna_homomer", "rna_monomer",
                                   "rna_monomer"]})
    assert list(similarity_queries(df, load_config())) == [True, False, True, False, False]
    # a frozen MVP target is scored even when another chain represents its cluster
    df = df.assign(pdb_id=["X1", "X2", "X3", "22MT", "X5"], label_asym_id="B")
    assert list(similarity_queries(df, load_config())) == [True, False, True, True, False]


def test_slim_c3_keeps_one_atom_per_nucleotide(tmp_path):
    import gzip
    from rnadata.extract import extract_chain, write_chain
    from rnadata.similarity import slim_c3
    cif = gzip.decompress((DATA / "1EHZ.cif.gz").read_bytes()).decode()
    st, _ = extract_chain(cif, "A", 76)
    full = tmp_path / "1EHZ_A.pdb.gz"
    write_chain(st, full)
    slim = tmp_path / "c3" / "1EHZ_A.pdb"
    assert slim_c3(full, slim) == 76
    atoms = [l for l in slim.read_text().splitlines() if l.startswith("ATOM")]
    assert len(atoms) == 76 and all(l[12:16] == " C3'" for l in atoms)


def test_reference_list_skips_too_short_chains():
    from rnadata.similarity import reference_list
    refs = {"long": 3000, "same": 100, "short": 29, "edge": 30}
    assert reference_list(100, refs, 0.3) == ["edge", "long", "same"]


def test_usalign_args_and_done_file_follow_fast_setting(tmp_path):
    from rnadata.config import load_config
    from rnadata.similarity import done_name, usalign_args
    cfg = load_config()
    cfg["tools"]["use_wsl"] = False
    cfg["similarity"]["usalign_fast"] = True
    args = usalign_args(cfg, tmp_path / "q.pdb", tmp_path / "c3", tmp_path / "list.txt")
    assert "-fast" in args and args[args.index("-mol") + 1] == "RNA"
    assert done_name(cfg) == "similarity_chunks_fast_clu90.tsv"
    cfg["similarity"]["usalign_fast"] = False
    assert "-fast" not in usalign_args(cfg, tmp_path / "q.pdb", tmp_path / "c3", tmp_path / "l.txt")
    assert done_name(cfg) == "similarity_chunks_exact_clu90.tsv"
    cfg["similarity"]["reference_cluster"] = None
    assert done_name(cfg) == "similarity_chunks_exact.tsv"


def test_structure_references_one_per_cluster():
    import pandas as pd
    from rnadata.config import load_config
    from rnadata.similarity import structure_references
    refs = pd.DataFrame({"pdb_id": ["A", "B", "C", "D"], "clu90": ["k1", "k1", "k1", "k2"],
                         "resolution": [3.0, 2.0, None, 2.5], "coverage": [1, 1, 1, 1],
                         "deposit_date": ["2001", "2002", "2003", "2004"]})
    cfg = load_config()
    assert list(structure_references(refs, cfg)["pdb_id"]) == ["B", "D"]   # best resolution per cluster
    cfg["similarity"]["reference_cluster"] = None
    assert len(structure_references(refs, cfg)) == 4
    assert len(structure_references(refs.drop(columns="clu90"), load_config())) == 4


def test_chunk_units_split_each_target():
    from rnadata.similarity import chunk_units
    units = chunk_units({"Q1": ["a", "b", "c"], "Q2": ["d"]}, size=2)
    assert units == [("Q1", 0, ["a", "b"]), ("Q1", 1, ["c"]), ("Q2", 0, ["d"])]
    assert chunk_units({"Q3": []}, size=2) == [("Q3", 0, [])]


def test_combine_chunks_only_complete_targets():
    from rnadata.similarity import combine_chunks
    rows = [{"query": "Q1", "chunk": "0", "max_tm": "0.40", "max_tm_ref": "r1"},
            {"query": "Q1", "chunk": "1", "max_tm": "0.55", "max_tm_ref": "r7"},
            {"query": "Q2", "chunk": "0", "max_tm": "0.90", "max_tm_ref": "r2"}]
    out = combine_chunks(rows, {"Q1": 2, "Q2": 3})
    assert out == {"Q1": (0.55, "r7")}          # Q2 still has chunks to do


def test_run_similarity_chunks_and_resumes(tmp_path, monkeypatch):
    import shutil
    import pandas as pd
    import rnadata.similarity as sim
    from rnadata.config import load_config
    monkeypatch.setenv("RNA_CACHE", str(tmp_path))
    (tmp_path / "chains").mkdir()
    native = next((DATA.parent.parent / "results" / "natives").glob("*.pdb.gz"))
    rows = []
    for i, (split, ctx) in enumerate([("test", "rna_monomer")] + [("reference", "rna_monomer")] * 5):
        name = f"P{i}_A"
        shutil.copy(native, tmp_path / "chains" / f"{name}.pdb.gz")
        rows.append(dict(pdb_id=f"P{i}", label_asym_id="A", split=split, context=ctx, is_rep=True,
                         n_observed=50, length=50, seqres_seq="ACGU" * 10,
                         structure_path=f"chains/{name}.pdb.gz"))
    df = pd.DataFrame(rows)
    cfg = load_config()
    cfg["similarity"].update(chunk_size=2, min_length_frac=0.3, usalign_fast=False)
    monkeypatch.setattr(sim, "_seq_similarity", lambda *a: {"P0_A": 0.5})
    calls = []

    def fake_usalign(cfg, q, ref_dir, lst):
        names = lst.read_text().split()
        calls.append(len(names))
        if len(calls) == 2:
            raise RuntimeError("session ended")          # one chunk lost mid-run
        return 0.1 * len(calls), names[0].removesuffix(".pdb")

    monkeypatch.setattr(sim, "usalign_max_tm", fake_usalign)
    out = sim.run_similarity(df, cfg, workers=1)
    assert calls == [2, 2, 1]                            # 5 references in chunks of 2
    assert pd.isna(out.loc[0, "max_tm"])                 # incomplete target has no value yet
    out = sim.run_similarity(df, cfg, workers=1)         # next session: only the lost chunk
    assert calls == [2, 2, 1, 2]
    assert out.loc[0, "max_tm"] == 0.4 and out.loc[0, "max_seqid"] == 0.5
    assert (tmp_path / "work" / "similarity" / "c3" / "P0_A.pdb").exists()
