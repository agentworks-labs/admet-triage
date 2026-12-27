# ADMET hit-triage pipeline

Turns a target name into a ranked, flagged hit list: pulls potency data from
ChEMBL, computes physicochemical and ADMET properties with RDKit, applies
medicinal-chemistry filters, and writes a ranked CSV plus a single-file HTML
report a chemist can open without installing anything.

```bash
pip install -r requirements.txt
./run.sh CHEMBL203 EGFR          # or: ./run.sh "EGFR" EGFR
```

Worked example in this repo — **EGFR (CHEMBL203)**, 1,335 molecules across 396
Bemis–Murcko scaffolds, built from 2,000 IC50 measurements, start to finish in
about 90 seconds on a laptop:

- **[Live demo: the EGFR report](https://agentworks-labs.github.io/admet-triage/)** — opens in the browser, nothing to install
- [`examples/report_EGFR.html`](examples/report_EGFR.html) — the same report as a file
- [`examples/triage_EGFR_top25.csv`](examples/triage_EGFR_top25.csv) — the top of the ranked table

![Report figures](docs/overview.png)

## What comes out

Per molecule: MW, cLogP, HBD/HBA, TPSA, rotatable bonds, Fsp3, aromatic rings,
QED, ESOL predicted solubility, Bemis–Murcko scaffold, ligand efficiency, and
seven flags — Lipinski, Veber, flatness, solubility, a hERG heuristic, PAINS
and BRENK structural alerts.

Those collapse into three tiers: **reject** (a PAINS alert or 4+ flags),
**review** (2–3 flags), **progress** (0–1). On the EGFR set: 391 progress,
614 review, 330 reject.

Ranking is a transparent weighted score — 0.50 × potency percentile +
0.30 × QED + 0.20 × (1 − flags/7) — kept deliberately blunt so it is easy to
re-weight. Thresholds live in `RULES` at the top of `src/triage.py`.

## What it is not

Every flag is a literature rule of thumb, not a trained predictor, and approved
drugs break each one — atorvastatin violates Lipinski twice, and the test suite
asserts exactly that, so the filters cannot quietly be read as verdicts.
Potency is the median pChEMBL across assays of differing design; the raw table
keeps the spread so you can see how much protocol mixing sits behind a number.

Out of scope: trained ADMET models, assay normalisation, stereochemistry
checks, patent or freedom-to-operate review.

## Layout

```
src/fetch_chembl.py   ChEMBL REST client (paged, retries on 5xx), median per molecule
src/triage.py         RDKit descriptors, flags, tiers, score
src/report.py         self-contained HTML report (embedded figures, inline structures)
tests/test_triage.py  property checks against known molecules
```

Swap in your own data at any point: `src/triage.py --input mine.csv
--smiles-col SMILES --potency-col pIC50` works on any CSV with a SMILES column.

## Notes

- ChEMBL's API throttles under load; the client pages at 200 rows and backs off on 5xx.
- Data from [ChEMBL](https://www.ebi.ac.uk/chembl/) (CC BY-SA 3.0); cite the release you use.
- MIT licensed.
