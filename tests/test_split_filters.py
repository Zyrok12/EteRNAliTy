from datetime import date

import pandas as pd

from rnadata.config import load_config
from rnadata.filters import apply_filters, first_failure
from rnadata.split import annotate, assign_context, assign_split

C = date(2023, 6, 1)
CFG = load_config()


def row(**kw):
    base = dict(pdb_id="1EHZ", entity_id="1", label_asym_id="A", polymer_type="RNA",
                deposit_date="2000-02-23", release_date="2000-10-02", resolution=1.93,
                length=76, n_unknown=0, n_polymer_entities=1, n_rna_entities=1,
                n_protein_entities=0, n_dna_entities=0, n_hybrid_entities=0,
                n_chains_entity=1, split="test")
    base.update(kw)
    return base


def test_assign_split():
    assert assign_split("2023-05-01", "2023-07-01", C) == "grey"
    assert assign_split("2023-06-01", "2023-08-01", C) == "test"
    assert assign_split("2000-02-23", "2000-10-02", C) == "reference"


def test_assign_context():
    assert assign_context(row()) == "rna_monomer"
    assert assign_context(row(n_chains_entity=2)) == "rna_homomer"
    assert assign_context(row(n_polymer_entities=2, n_rna_entities=2)) == "rna_rna"
    assert assign_context(row(n_polymer_entities=3, n_protein_entities=1, n_dna_entities=1)) == "protein_rna"
    assert assign_context(row(n_polymer_entities=2, n_dna_entities=1)) == "with_dna"


def test_annotate_adds_columns():
    df = annotate(pd.DataFrame([row(), row(pdb_id="9XYZ", deposit_date="2024-01-01",
                                            release_date="2024-03-01")]), CFG)
    assert list(df["split"]) == ["reference", "test"]
    assert list(df["post_cutoff_chai1"]) == [False, True]
    assert list(df["post_cutoff_openfold3"]) == [False, False]   # 2025 cutoff: not new to OF3
    assert list(df["split"]) == ["reference", "test"]              # split stays on 2023-06-01


def test_first_failure_rules():
    assert first_failure(row(), CFG) is None
    assert first_failure(row(resolution=5.0), CFG) == ("RES_GT_4", 5.0, 4.0)
    assert first_failure(row(resolution=None), CFG)[0] == "NO_RESOLUTION"
    assert first_failure(row(length=19), CFG)[0] == "LEN_LT_20"
    assert first_failure(row(length=501), CFG)[0] == "LEN_GT_500"
    assert first_failure(row(length=100, n_unknown=11), CFG)[0] == "UNKNOWN_RES"
    assert first_failure(row(polymer_type="NA-hybrid"), CFG)[0] == "NA_HYBRID"
    # order: NA_HYBRID before resolution
    assert first_failure(row(polymer_type="NA-hybrid", resolution=None), CFG)[0] == "NA_HYBRID"


def test_reference_bypasses_quality_rules():
    assert first_failure(row(split="reference", resolution=None, length=2900), CFG) is None
    assert first_failure(row(split="reference", length=9), CFG)[0] == "LEN_LT_10"


def test_apply_filters_partitions():
    df = pd.DataFrame([row(), row(label_asym_id="B", resolution=5.0), row(label_asym_id="C", length=10)])
    kept, excl = apply_filters(df, CFG)
    assert len(kept) + len(excl) == len(df)
    assert list(excl.columns) == ["pdb_id", "entity_id", "chain", "stage", "rule_code",
                                  "observed_value", "threshold"]
    assert set(excl["rule_code"]) == {"RES_GT_4", "LEN_LT_20"}
