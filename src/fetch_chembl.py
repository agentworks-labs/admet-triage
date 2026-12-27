"""Pull potency data for one target from the public ChEMBL REST API.

Output: data/raw_<target>.csv with one row per molecule (median pChEMBL when a
molecule was measured more than once).
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd
import requests

API = "https://www.ebi.ac.uk/chembl/api/data"
PAGE = 200  # ChEMBL times out on larger pages for busy targets


def _get(url: str, params: dict | None = None, tries: int = 4) -> dict:
    """GET with backoff: ChEMBL returns 502/504 under load."""
    delay = 2.0
    for attempt in range(tries):
        try:
            r = requests.get(url, params=params, timeout=120)
            r.raise_for_status()
            return r.json()
        except requests.RequestException as exc:
            status = getattr(exc.response, "status_code", None)
            if attempt == tries - 1 or (status and status < 500 and status != 429):
                raise
            print(f"  {status or type(exc).__name__}, retrying in {delay:.0f}s",
                  file=sys.stderr)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def resolve_target(query: str) -> tuple[str, str]:
    """Accept a ChEMBL target id or a gene symbol; return (chembl_id, pref_name)."""
    if query.upper().startswith("CHEMBL"):
        t = _get(f"{API}/target/{query.upper()}.json")
        return t["target_chembl_id"], t.get("pref_name", query)

    hits = [
        t
        for t in _get(f"{API}/target/search.json", {"q": query, "limit": 25}).get("targets", [])
        if t.get("target_type") == "SINGLE PROTEIN"
        and t.get("organism") == "Homo sapiens"
    ]
    if not hits:
        raise SystemExit(f"No human single-protein target found for {query!r}")
    best = max(hits, key=lambda t: float(t.get("score", 0)))
    return best["target_chembl_id"], best.get("pref_name", query)


def fetch_activities(target_id: str, activity_type: str, max_rows: int) -> pd.DataFrame:
    rows: list[dict] = []
    offset = 0
    while offset < max_rows:
        payload = _get(
            f"{API}/activity.json",
            {
                "target_chembl_id": target_id,
                "standard_type": activity_type,
                "pchembl_value__isnull": "false",
                "limit": min(PAGE, max_rows - offset),
                "offset": offset,
            },
        )
        batch = payload.get("activities", [])
        if not batch:
            break
        rows.extend(batch)
        offset += len(batch)
        print(f"  fetched {len(rows)} activities", file=sys.stderr)
        if payload.get("page_meta", {}).get("next") is None:
            break
        time.sleep(0.2)

    if not rows:
        raise SystemExit(f"No {activity_type} activities with pChEMBL for {target_id}")

    df = pd.DataFrame(rows)
    keep = ["molecule_chembl_id", "canonical_smiles", "pchembl_value",
            "standard_value", "standard_units", "assay_chembl_id"]
    df = df[[c for c in keep if c in df.columns]].dropna(
        subset=["canonical_smiles", "pchembl_value"]
    )
    df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")
    df = df.dropna(subset=["pchembl_value"])

    # One row per molecule: median potency, and how many assays support it.
    agg = (
        df.groupby("molecule_chembl_id")
        .agg(
            canonical_smiles=("canonical_smiles", "first"),
            pchembl_median=("pchembl_value", "median"),
            pchembl_n=("pchembl_value", "size"),
            pchembl_spread=("pchembl_value", lambda s: float(s.max() - s.min())),
        )
        .reset_index()
        .sort_values("pchembl_median", ascending=False)
    )
    return agg


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--target", default="CHEMBL203", help="ChEMBL id or gene symbol (default EGFR)")
    p.add_argument("--activity-type", default="IC50")
    p.add_argument("--max-rows", type=int, default=4000)
    p.add_argument("--outdir", default="data")
    args = p.parse_args()

    target_id, name = resolve_target(args.target)
    print(f"Target {target_id} ({name})", file=sys.stderr)

    df = fetch_activities(target_id, args.activity_type, args.max_rows)
    df.insert(0, "target_chembl_id", target_id)
    df.insert(1, "target_name", name)

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"raw_{target_id}.csv"
    df.to_csv(path, index=False)
    print(f"{len(df)} molecules -> {path}", file=sys.stderr)


if __name__ == "__main__":
    main()
