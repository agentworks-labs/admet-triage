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

Every flag is a literature rule of thumb, not a trained predictor (the one
optional exception is the LogD hook below), and approved
drugs break each one — atorvastatin violates Lipinski twice, and the test suite
asserts exactly that, so the filters cannot quietly be read as verdicts.
Potency is the median pChEMBL across assays of differing design; the raw table
keeps the spread so you can see how much protocol mixing sits behind a number.

Out of scope: assay normalisation, stereochemistry checks, patent or
freedom-to-operate review.

## Optional: a trained LogD model

One hook for a trained predictor, off by default. Point `--logd-model` at a
joblib bundle (format in `src/logd.py`) and the hERG flag is judged on predicted
LogD(7.4) instead of cLogP:

```
python src/triage.py --input data/raw_CHEMBL203.csv --logd-model logd.joblib
```

The bundle carries its own feature spec and its own held-out MAE. That MAE is
used as an uncertainty band: a molecule whose prediction sits within one MAE of
the threshold is still flagged, but `herg_uncertain` marks the call as a coin
toss.

### What it changed on the EGFR set

Run against a real bundle — the LightGBM model described below, scaffold-grouped
MAE **0.4887** — on the same 1,335 EGFR molecules:

| | cLogP (default) | predicted LogD(7.4) |
|---|---|---|
| hERG flags raised | 276 | 81 |
| tiers: progress / review / reject | 391 / 614 / 330 | 424 / 625 / 286 |

- **1,327 of 1,335** molecules were scored by the model. The other 8 are
  diselenides: Gasteiger charges are undefined for selenium, so the partial-charge
  and BCUT2D descriptors come back NaN, the molecule cannot be featurised, and it
  falls back to cLogP on its own. The run prints that count rather than hiding it.
- **207 hERG flags change** — 201 dropped, 6 raised. The drop is the whole story:
  mean cLogP across the set is 4.03 against a 3.7 threshold, while mean predicted
  LogD is 2.27 against 3.0. cLogP over-flags EGFR inhibitors, most of which are
  neutral-ish anilinoquinazolines that a LogD model does not read as lipophilic
  bases.
- **145 calls land in the ±0.49 band** (46 of them flagged, 99 not) — that is 37%
  of the 394 basic amines in the set, where the flag depends on a difference
  smaller than the model's own error. The band is wide because the MAE is honest,
  and printing it is the point.
- **85 molecules change tier**: 45 reject → review, 36 review → progress, 3
  progress → review, 1 review → reject. The hERG flag is the only flag that moves,
  so every one of those 85 reassignments is that one call crossing a tier boundary.

Read the direction, not the absolute: the model was trained on 478 molecules of
general chemistry and EGFR inhibitors are a narrow slice of it. What the hook
buys is a lipophilicity estimate that is not Crippen's, with its error attached.

No weights ship with this repo, and nothing changes without a bundle: Lipinski's
cLogP term and Delaney's ESOL estimate both stay on cLogP, because both are
defined on cLogP rather than on LogD.

### Training one

A bundle is a joblib dump of a dict — fitted estimator, RDKit descriptor names in
training order, optional Morgan parameters, held-out MAE, CV scheme, and a note on
what it was trained on. `src/logd.py` is the full spec, and `tests/test_logd.py`
builds a toy bundle that shows the shape.

The one this was built against is a LightGBM regressor (600 trees, lr 0.05) on the
478-molecule ASAP-Polaris-OpenADMET LogD set, featurised as 183 RDKit descriptors
plus Morgan radius 2 / 2048 bits (2,231 features), and it carries a
**scaffold-grouped 5-fold MAE of 0.4887**. That is the number the uncertainty band
above is sized from: a ±0.49 band around the hERG lipophilicity threshold. Random-split CV on the same data gives
0.3720, which is the optimistic figure and the wrong one to put in a bundle — with
238 Bemis-Murcko scaffolds across 478 molecules, scaffold-grouped CV is the only
honest estimate, and it is about 0.11 MAE worse.

Nothing enforces that. A bundle whose `mae` is a training-set or random-split
number will quietly produce a band too narrow for the model behind it, and this
repo takes the number on trust.

What *is* enforced is the feature spec: `logd.py` checks the descriptor count plus
Morgan bits against the width the estimator was fitted on and refuses a bundle
where they disagree. Before that check such a bundle scored nothing, every
molecule fell back to cLogP, and the run still printed the model's MAE as though
it had been used.

## Layout

```
src/fetch_chembl.py   ChEMBL REST client (paged, retries on 5xx), median per molecule
src/triage.py         RDKit descriptors, flags, tiers, score
src/logd.py           optional trained LogD(7.4) predictor, loaded from a bundle
src/report.py         self-contained HTML report (embedded figures, inline structures)
tests/test_triage.py  property checks against known molecules
tests/test_logd.py    bundle validation, fallback, uncertainty band
```

Swap in your own data at any point: `src/triage.py --input mine.csv
--smiles-col SMILES --potency-col pIC50` works on any CSV with a SMILES column.

## Notes

- ChEMBL's API throttles under load; the client pages at 200 rows and backs off on 5xx.
- Data from [ChEMBL](https://www.ebi.ac.uk/chembl/) (CC BY-SA 3.0); cite the release you use.
- MIT licensed.
