"""Render a self-contained HTML triage report from a scored CSV.

One file, no external assets: figures are embedded PNGs, structures inline SVG.
"""
from __future__ import annotations

import argparse
import base64
import datetime as dt
import html
import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

TIER_COLOR = {"progress": "#1a7f37", "review": "#bf8700", "reject": "#b42318"}
TEXT = "#1f2328"
MUTED = "#6b6b6b"

FLAG_LABEL = {
    "flag_ro5": "Lipinski (2+ violations)",
    "flag_veber": "Veber (rot. bonds / TPSA)",
    "flag_flat": "Low Fsp3 (flat)",
    "flag_insoluble": "Low predicted solubility",
    "flag_herg_risk": "hERG heuristic",
    "flag_pains": "PAINS alert",
    "flag_brenk": "BRENK alert",
}


def _style() -> None:
    plt.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
        "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 10,
        "legend.fontsize": 9, "xtick.labelsize": 9, "ytick.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "axes.edgecolor": "#9a9a9a", "text.color": TEXT,
        "axes.labelcolor": TEXT, "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.direction": "out", "ytick.direction": "out",
    })


def _png(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def fig_tiers(df: pd.DataFrame) -> str:
    counts = df["tier"].value_counts().reindex(["progress", "review", "reject"]).fillna(0)
    fig, ax = plt.subplots(figsize=(4.2, 2.4))
    ax.bar(counts.index, counts.values,
           color=[TIER_COLOR[t] for t in counts.index], width=0.6)
    for x, v in zip(counts.index, counts.values):
        ax.text(x, v, f" {int(v)}", ha="center", va="bottom", fontsize=9, color=TEXT)
    ax.set_title("Molecules per triage tier")
    ax.set_ylabel("molecules")
    ax.margins(y=0.15)
    return _png(fig)


def fig_flags(df: pd.DataFrame) -> str:
    cols = [c for c in FLAG_LABEL if c in df]
    share = (df[cols].mean() * 100).sort_values()
    fig, ax = plt.subplots(figsize=(5.2, 2.8))
    ax.barh([FLAG_LABEL[c] for c in share.index], share.values,
            color="#1b6ca8", height=0.6)
    for y, v in enumerate(share.values):
        ax.text(v, y, f" {v:.0f}%", va="center", fontsize=9, color=TEXT)
    ax.set_title("Share of the set carrying each flag")
    ax.set_xlabel("% of molecules")
    ax.margins(x=0.12)
    return _png(fig)


def fig_potency(df: pd.DataFrame, potency_col: str) -> str:
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for tier in ["reject", "review", "progress"]:
        sub = df[df["tier"] == tier]
        if sub.empty:
            continue
        ax.scatter(sub["mw"], sub[potency_col], s=18, alpha=0.75,
                   color=TIER_COLOR[tier], label=tier,
                   edgecolor="white", linewidth=0.4)
    ax.axvline(500, color=MUTED, lw=1, ls="--")
    ax.set_xlabel("molecular weight (Da)")
    ax.set_ylabel("pChEMBL (median)")
    ax.margins(0.04)
    ax.text(500, ax.get_ylim()[1], " Lipinski MW 500", color=MUTED, fontsize=8,
            va="top", ha="left")
    ax.set_title("Potency against molecular weight, by tier", pad=22)
    ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0),
              ncols=3, handletextpad=0.3, columnspacing=1.4)
    return _png(fig)


def mol_svg(smiles: str, size: int = 190) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    d = rdMolDraw2D.MolDraw2DSVG(size, size)
    d.drawOptions().clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    return d.GetDrawingText()


def table(df: pd.DataFrame, cols: list[tuple[str, str]]) -> str:
    head = "".join(f"<th>{html.escape(label)}</th>" for _, label in cols)
    rows = []
    for _, r in df.iterrows():
        cells = []
        for key, _ in cols:
            v = r.get(key, "")
            if key == "tier":
                cells.append(f'<td><span class="tier" style="color:{TIER_COLOR[v]}">'
                             f"{html.escape(str(v))}</span></td>")
            else:
                cells.append(f"<td>{html.escape('' if pd.isna(v) else str(v))}</td>")
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


CSS = """
:root { color-scheme: light dark; }
body { font-family: ui-sans-serif, -apple-system, "Segoe UI", Helvetica, sans-serif;
  max-width: 1000px; margin: 0 auto; padding: 32px 20px 64px; color: #1f2328;
  background: #fff; line-height: 1.55; }
h1 { font-size: 1.55rem; margin: 0 0 4px; }
h2 { font-size: 1.1rem; margin: 36px 0 10px; }
.sub { color: #6b6b6b; margin: 0 0 24px; }
.cards { display: flex; flex-wrap: wrap; gap: 12px; margin: 16px 0 8px; }
.card { border: 1px solid #e3e5e8; border-radius: 10px; padding: 12px 16px; min-width: 130px; }
.card .n { font-size: 1.5rem; font-weight: 600; }
.card .k { color: #6b6b6b; font-size: 0.82rem; }
table { border-collapse: collapse; width: 100%; font-size: 0.86rem; margin-top: 8px; }
th, td { text-align: left; padding: 6px 8px; border-bottom: 1px solid #ebedf0; }
th { color: #6b6b6b; font-weight: 600; }
td { font-variant-numeric: tabular-nums; }
.tier { font-weight: 600; }
.grid { display: flex; flex-wrap: wrap; gap: 16px; }
.hit { border: 1px solid #e3e5e8; border-radius: 10px; padding: 12px; width: 224px; }
.hit svg { display: block; margin: 0 auto; }
.hit .id { font-weight: 600; font-size: 0.86rem; }
.hit .meta { color: #6b6b6b; font-size: 0.78rem; }
.hit .alerts { color: #b42318; font-size: 0.74rem; margin-top: 4px; }
figure { margin: 12px 0 0; } img { max-width: 100%; }
.note { background: #f6f8fa; border-left: 3px solid #d0d7de; padding: 10px 14px;
  font-size: 0.86rem; color: #3b3f45; margin-top: 12px; }
@media (prefers-color-scheme: dark) {
  body { background: #0f1115; color: #e6e8ea; }
  .card, .hit { border-color: #2a2f37; }
  th, td { border-bottom-color: #232830; }
  .note { background: #171a21; border-left-color: #2a2f37; color: #c3c7cc; }
  .hit svg { filter: invert(1) hue-rotate(180deg); }
}
"""


def top_columns(potency_col: str | None) -> list[tuple[str, str]]:
    cols = [("molecule_chembl_id", "ChEMBL id"), ("tier", "Tier"),
            ("triage_score", "Score")]
    if potency_col:
        cols += [(potency_col, "pChEMBL"), ("ligand_efficiency", "LE")]
    cols += [("mw", "MW"), ("clogp", "cLogP"), ("tpsa", "TPSA"),
             ("qed", "QED"), ("esol_logs", "ESOL"), ("n_flags", "Flags"),
             ("pains_alerts", "PAINS alerts")]
    return cols


def build(df: pd.DataFrame, potency_col: str | None, top_n: int) -> str:
    target = str(df["target_name"].iloc[0]) if "target_name" in df else "set"
    tid = str(df["target_chembl_id"].iloc[0]) if "target_chembl_id" in df else ""
    counts = df["tier"].value_counts()
    today = dt.date.today().isoformat()

    cards = "".join(
        f'<div class="card"><div class="n">{v}</div><div class="k">{k}</div></div>'
        for k, v in [("molecules", len(df)),
                     ("progress", int(counts.get("progress", 0))),
                     ("review", int(counts.get("review", 0))),
                     ("reject", int(counts.get("reject", 0))),
                     ("scaffolds", df["scaffold"].nunique())]
    )

    figs = [("Molecules per triage tier", fig_tiers(df)),
            ("Share of the set carrying each flag", fig_flags(df))]
    if potency_col:
        figs.append(("Potency against molecular weight", fig_potency(df, potency_col)))
    fig_html = "".join(
        f'<figure><img alt="{html.escape(t)}" src="data:image/png;base64,{b}"></figure>'
        for t, b in figs)

    cols = [c for c in top_columns(potency_col) if c[0] != "pains_alerts"]
    top = df.head(top_n)

    hits = []
    for _, r in df[df["tier"] == "progress"].head(8).iterrows():
        svg = mol_svg(r["canonical_smiles"])
        alerts = r.get("brenk_alerts")
        alerts = "" if pd.isna(alerts) else str(alerts)
        hits.append(
            f'<div class="hit">{svg}'
            f'<div class="id">{html.escape(str(r.get("molecule_chembl_id", "")))}</div>'
            f'<div class="meta">score {r["triage_score"]} · MW {r["mw"]} · '
            f'cLogP {r["clogp"]} · QED {r["qed"]}</div>'
            + (f'<div class="alerts">{html.escape(alerts[:70])}</div>' if alerts else "")
            + "</div>")

    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Hit triage — {html.escape(target)}</title><style>{CSS}</style></head><body>
<h1>Hit triage — {html.escape(target)}</h1>
<p class="sub">{html.escape(tid)} · ChEMBL potency data · generated {today}</p>
<div class="cards">{cards}</div>
<h2>Set overview</h2>
{fig_html}
<h2>Top {len(top)} by triage score</h2>
{table(top, cols)}
<h2>Structures — highest-scoring molecules in the progress tier</h2>
<div class="grid">{''.join(hits) if hits else '<p class="sub">No molecule reached the progress tier.</p>'}</div>
<h2>How to read this</h2>
<div class="note">
<p><strong>Tiers.</strong> <em>reject</em> = a PAINS alert or four or more flags;
<em>review</em> = two or three flags; <em>progress</em> = at most one.</p>
<p><strong>Score</strong> = 0.50 x potency percentile + 0.30 x QED +
0.20 x (1 - flags/7). The weights are a starting point, not a validated model;
edit <code>RULES</code> and the weights in <code>src/triage.py</code> to match the project.</p>
<p><strong>Every flag is a literature rule of thumb, not a prediction.</strong>
Lipinski, Veber, Fsp3, ESOL solubility, PAINS and BRENK alerts and the hERG
heuristic all have well-known exceptions, and approved drugs break each of them.
Potency is the median pChEMBL across assays of differing design, so it mixes
protocols; the spread column in the raw data shows how much.</p>
<p><strong>Not included:</strong> any trained ADMET predictor, assay-condition
normalisation, stereochemistry checks, or patent/freedom-to-operate review.</p>
</div>
</body></html>
"""


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--output", default="report.html")
    p.add_argument("--potency-col", default="pchembl_median")
    p.add_argument("--top-n", type=int, default=25)
    p.add_argument("--top-csv", default=None,
                   help="also write the top-N table as CSV (same rows as the report)")
    args = p.parse_args()

    _style()
    df = pd.read_csv(args.input)
    potency = args.potency_col if args.potency_col in df else None
    Path(args.output).write_text(build(df, potency, args.top_n), encoding="utf-8")
    print(f"report -> {args.output}")

    if args.top_csv:
        keys = [k for k, _ in top_columns(potency) if k in df]
        df.head(args.top_n)[keys].to_csv(args.top_csv, index=False)
        print(f"top {args.top_n} -> {args.top_csv}")


if __name__ == "__main__":
    main()
