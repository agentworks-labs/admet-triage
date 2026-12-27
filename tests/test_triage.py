"""Sanity checks against molecules whose properties are known."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd
import triage

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
ATORVASTATIN = "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O"
CATECHOL = "Oc1ccccc1O"  # PAINS catechol motif


def _d(smiles):
    pains, brenk = triage._catalogs()
    return triage.describe(smiles, pains, brenk)


def test_aspirin_descriptors():
    d = _d(ASPIRIN)
    assert 180.0 < d["mw"] < 181.0          # 180.16 Da
    assert d["hbd"] == 1 and d["hba"] == 3
    assert d["ro5_violations"] == 0
    assert not d["flag_ro5"]


def test_atorvastatin_breaks_ro5():
    d = _d(ATORVASTATIN)
    assert d["mw"] > 500                     # 558.6 Da
    assert d["ro5_violations"] >= 2          # an approved drug that breaks Ro5
    assert d["flag_ro5"]


def test_pains_motif_flagged():
    assert _d(CATECHOL)["flag_pains"]


def test_bad_smiles_returns_none():
    assert _d("not-a-molecule") is None


def test_tiering_and_score_order():
    rows = [{**_d(s), "canonical_smiles": s, "pchembl_median": p}
            for s, p in [(ASPIRIN, 5.0), (ATORVASTATIN, 8.0), (CATECHOL, 6.0)]]
    df = triage.add_scores(pd.DataFrame(rows), "pchembl_median")
    assert df["triage_score"].is_monotonic_decreasing      # sorted
    assert df.set_index("canonical_smiles").loc[CATECHOL, "tier"] == "reject"
    assert (df["ligand_efficiency"] > 0).all()
