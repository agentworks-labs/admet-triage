"""Compute physicochemical / ADMET descriptors and flags, then rank the hits.

Input : a CSV with at least `canonical_smiles` (and `pchembl_median` to rank on).
Output: data/triage_<target>.csv, one row per molecule, descriptors + flags + score.

Every flag below is a transparent rule-of-thumb from the medicinal-chemistry
literature, not a trained predictor. They are filters for triage, not verdicts:
approved drugs break each of them. Thresholds live in RULES and can be edited.

The one optional exception is lipophilicity: pass a LogD bundle (see logd.py) and
the hERG flag is judged on predicted LogD(7.4) instead of Crippen cLogP. Without a
bundle every number and flag is unchanged.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

RULES = {
    "mw_max": 500.0,        # Lipinski
    "clogp_max": 5.0,       # Lipinski
    "hbd_max": 5,           # Lipinski
    "hba_max": 10,          # Lipinski
    "rotb_max": 10,         # Veber
    "tpsa_max": 140.0,      # Veber
    "fsp3_min": 0.25,       # Lovering "escape from flatland"
    "herg_clogp": 3.7,      # crude hERG heuristic: basic centre + lipophilic
    "herg_logd": 3.0,       # same heuristic on predicted LogD(7.4), if a model is given
    "esol_min": -5.0,       # log mol/L, Delaney ESOL
    "bbb_tpsa_max": 90.0,   # CNS penetration heuristic
    "bbb_mw_max": 450.0,
}

_BASIC_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N[a]);!$(N=*);!$(NC=[O,N,S])]")


def _catalogs() -> tuple[FilterCatalog, FilterCatalog]:
    pains_p = FilterCatalogParams()
    pains_p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    brenk_p = FilterCatalogParams()
    brenk_p.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog(pains_p), FilterCatalog(brenk_p)


def esol(mol, clogp: float, mw: float, rotb: int) -> float:
    """Delaney's ESOL estimate of log aqueous solubility (log mol/L)."""
    heavy = mol.GetNumHeavyAtoms()
    arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    ap = arom / heavy if heavy else 0.0
    return 0.16 - 0.63 * clogp - 0.0062 * mw + 0.066 * rotb - 0.74 * ap


def lipophilicity(mol, clogp: float, model) -> tuple[float, str, bool, float]:
    """Lipophilicity for the hERG flag: (value, source, uncertain, threshold).

    With a LogD model, `uncertain` marks molecules whose prediction sits within the
    model's own held-out MAE of the threshold — the flag there is a coin toss, and
    at a scaffold-grouped MAE near 0.5 that band is wide. Molecules the model
    cannot score fall back to cLogP, per molecule.
    """
    if model is not None:
        value = model.predict(mol)
        if value is not None:
            thr = RULES["herg_logd"]
            return value, "model", abs(value - thr) < model.mae, thr
    return clogp, "clogp", False, RULES["herg_clogp"]


def describe(smiles: str, pains: FilterCatalog, brenk: FilterCatalog,
             logd_model=None) -> dict | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None

    mw = Descriptors.MolWt(mol)
    clogp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    rotb = Lipinski.NumRotatableBonds(mol)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
    rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    heavy = mol.GetNumHeavyAtoms()
    sol = esol(mol, clogp, mw, rotb)
    qed = QED.qed(mol)

    ro5 = sum([mw > RULES["mw_max"], clogp > RULES["clogp_max"],
               hbd > RULES["hbd_max"], hba > RULES["hba_max"]])
    veber = (rotb <= RULES["rotb_max"]) and (tpsa <= RULES["tpsa_max"])
    basic = mol.HasSubstructMatch(_BASIC_AMINE)
    lipo, lipo_src, lipo_uncertain, lipo_thr = lipophilicity(mol, clogp, logd_model)

    pains_hits = [e.GetDescription() for e in pains.GetMatches(mol)]
    brenk_hits = [e.GetDescription() for e in brenk.GetMatches(mol)]

    try:
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    except Exception:
        scaffold = ""

    return {
        "mw": round(mw, 2),
        "clogp": round(clogp, 2),
        "hbd": hbd,
        "hba": hba,
        "tpsa": round(tpsa, 1),
        "rot_bonds": rotb,
        "fsp3": round(fsp3, 3),
        "aromatic_rings": rings,
        "heavy_atoms": heavy,
        "qed": round(qed, 3),
        "esol_logs": round(sol, 2),
        "ligand_efficiency": None,  # filled in once potency is known
        "scaffold": scaffold,
        "ro5_violations": ro5,
        "flag_ro5": ro5 >= 2,
        "flag_veber": not veber,
        "flag_flat": fsp3 < RULES["fsp3_min"],
        "flag_insoluble": sol < RULES["esol_min"],
        "logd": round(lipo, 2) if lipo_src == "model" else None,
        "logd_source": lipo_src,
        "flag_herg_risk": bool(basic and lipo > lipo_thr),
        "herg_uncertain": bool(basic and lipo_uncertain),
        "flag_pains": bool(pains_hits),
        "flag_brenk": bool(brenk_hits),
        "bbb_plausible": bool(tpsa <= RULES["bbb_tpsa_max"] and mw <= RULES["bbb_mw_max"]),
        "pains_alerts": "; ".join(pains_hits),
        "brenk_alerts": "; ".join(brenk_hits[:5]),
        "n_alerts": len(pains_hits) + len(brenk_hits),
    }


FLAGS = ["flag_ro5", "flag_veber", "flag_flat", "flag_insoluble",
         "flag_herg_risk", "flag_pains", "flag_brenk"]


def add_scores(df: pd.DataFrame, potency_col: str | None) -> pd.DataFrame:
    """Triage score = potency percentile and drug-likeness, minus flag penalties.

    Weights are deliberately blunt and visible; change them to match the project.
    """
    df["n_flags"] = df[FLAGS].sum(axis=1)

    if potency_col and potency_col in df:
        pot = df[potency_col].rank(pct=True)
        # Ligand efficiency: kcal/mol per heavy atom, from pChEMBL.
        df["ligand_efficiency"] = (
            1.37 * df[potency_col] / df["heavy_atoms"]
        ).round(3)
    else:
        pot = pd.Series(0.5, index=df.index)

    df["triage_score"] = (
        0.50 * pot
        + 0.30 * df["qed"]
        + 0.20 * (1 - df["n_flags"] / len(FLAGS))
    ).round(4)

    def tier(r) -> str:
        if r["flag_pains"] or r["n_flags"] >= 4:
            return "reject"
        if r["n_flags"] >= 2:
            return "review"
        return "progress"

    df["tier"] = df.apply(tier, axis=1)
    return df.sort_values("triage_score", ascending=False)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, help="CSV with a canonical_smiles column")
    p.add_argument("--smiles-col", default="canonical_smiles")
    p.add_argument("--potency-col", default="pchembl_median")
    p.add_argument("--output", default=None)
    p.add_argument("--logd-model", default=None,
                   help="joblib LogD bundle; without it the cLogP heuristic is used")
    args = p.parse_args()

    logd_model = None
    if args.logd_model:
        import logd as logd_mod
        logd_model = logd_mod.load(args.logd_model)
        print(f"LogD model {logd_model.source}: MAE {logd_model.mae:.2f} "
              f"({logd_model.cv}), trained on {logd_model.trained_on}")

    src = pd.read_csv(args.input)
    if args.smiles_col not in src:
        raise SystemExit(f"No {args.smiles_col!r} column in {args.input}")

    pains, brenk = _catalogs()
    records, bad = [], 0
    for _, row in src.iterrows():
        d = describe(row[args.smiles_col], pains, brenk, logd_model)
        if d is None:
            bad += 1
            continue
        records.append({**row.to_dict(), **d})

    df = pd.DataFrame(records)
    potency = args.potency_col if args.potency_col in df else None
    df = add_scores(df, potency)

    out = Path(args.output or Path(args.input).with_name(
        Path(args.input).name.replace("raw_", "triage_")))
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"{len(df)} molecules scored ({bad} unparseable SMILES) -> {out}")
    print(df["tier"].value_counts().to_string())
    if logd_model is not None:
        fell_back = int((df["logd_source"] == "clogp").sum())
        print(f'{len(df) - fell_back} molecules scored by the LogD model, '
              f'{fell_back} fell back to cLogP (undefined descriptors)')
        print(f'{int(df["herg_uncertain"].sum())} hERG calls fall within '
              f'+/-{logd_model.mae:.2f} LogD of the threshold')


if __name__ == "__main__":
    main()
