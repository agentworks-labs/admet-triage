# ADMET hit-triage pipeline

Turns a target name into a ranked, flagged hit list: pulls potency data from
ChEMBL, computes physicochemical and ADMET properties with RDKit, applies
medicinal-chemistry filters, and writes a ranked CSV plus a single-file HTML
report a chemist can open without installing anything.

```bash
pip install -r requirements.txt
./run.sh CHEMBL203 EGFR          # or: ./run.sh "EGFR" EGFR
./run.sh CHEMBL217 DRD2 Ki       # third argument picks the assay readout
```

The third argument matters. `IC50` is the default because that is how enzyme
inhibition is reported, but aminergic GPCRs are measured by radioligand
displacement: ChEMBL_37 has 11,957 D2 `Ki` values with a pChEMBL against 1,091
`IC50` ones. Taking the default on a receptor quietly gives you a tenth of the
data.

Worked example in this repo — **EGFR (CHEMBL203)**, 1,335 molecules across 396
Bemis–Murcko scaffolds, built from 2,000 IC50 measurements, start to finish in
about 90 seconds on a laptop:

- **[Live demo: the EGFR report](https://agentworks-labs.github.io/admet-triage/)** — opens in the browser, nothing to install
- [`examples/report_EGFR.html`](examples/report_EGFR.html) — the same report as a file
- [`examples/triage_EGFR_top25.csv`](examples/triage_EGFR_top25.csv) — the top of the ranked table

![Report figures](docs/overview.png)

Second worked example — **dopamine D2 receptor (CHEMBL217)**, a GPCR rather
than a kinase:

- [`examples/report_DRD2.html`](examples/report_DRD2.html)
- [`examples/triage_DRD2_top25.csv`](examples/triage_DRD2_top25.csv)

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

## Second example: dopamine D2, and where the flags stop agreeing

**D2 (CHEMBL217)** — 1,494 molecules across 600 Bemis–Murcko scaffolds, built
from 2,000 `Ki` measurements. Split: **712 progress, 658 review, 124 reject**.
Reproduce with `./run.sh CHEMBL217 DRD2 Ki`.

Against EGFR's 1,335 molecules / 396 scaffolds / 391–614–330, the two sets look
superficially alike — median MW 382 vs 386, median cLogP 4.06 vs 3.99, median
27 vs 26 heavy atoms — and the flags still land completely differently:

| Flag | EGFR | D2 |
|---|---|---|
| Lipinski (2+ violations) | 11.4% | 4.7% |
| Veber | 10.6% | 2.4% |
| Low Fsp3 (flat) | **72.3%** | **6.4%** |
| Low predicted solubility | 46.9% | 42.4% |
| hERG heuristic | **20.7%** | **59.3%** |
| PAINS alert | 12.4% | 3.5% |
| BRENK alert | 57.2% | 39.2% |

The flatness flag is the clearest split, and it is chemistry, not noise: ATP-site
kinase inhibitors are fused aromatic hinge binders (median Fsp3 0.16, 3 aromatic
rings), while D2 ligands are saturated amine scaffolds hung off one or two rings
(median Fsp3 0.37, 2 rings) — tetrahydronaphthalenes, benzazepines, arylpiperazines.
Same threshold, opposite verdict, and in neither case is it a prediction about
the molecule. The D2 set is also far more CNS-like on the TPSA/MW heuristic
(77% vs 52% BBB-plausible), which is what you would expect of a target whose
approved ligands are antipsychotics.

**The tier split looks wrong, and the reason is worth saying plainly.** Only 124
of 1,494 D2 molecules reject (8%) against EGFR's 25%, while *review* is inflated:
612 of the 658 review molecules carry the hERG flag, and 560 of them have no
rule-of-five, Veber, flatness or PAINS problem at all. They are in review on that
one heuristic alone. The heuristic is `basic centre AND cLogP > 3.7` — but 97.5%
of this set contains a basic amine, because a protonated amine is how a ligand
engages Asp114 in the D2 orthosteric site. The precondition is the pharmacophore,
so on this target the flag degenerates into "cLogP > 3.7" and discriminates
almost nothing. Disable it and the split goes 1,062 / 353 / 79 — 350 molecules
move progress-ward on one rule.

That is not an argument that the flag is wrong here. Haloperidol is in the set,
is flagged by it (cLogP 4.43), and does carry a real QT liability. The point is
that a filter firing on three fifths of a set cannot rank it, and a tier built
on top of such a filter inherits the problem. On an aminergic GPCR, raise
`herg_clogp` in `RULES` or drop `flag_herg_risk` from `FLAGS` and rank on the
remaining six — the tier function reads `FLAGS`, so nothing else needs changing.

Sanity check on the same set: risperidone scores clean (0 flags), olanzapine
carries one BRENK alert, haloperidol one hERG flag. All three are approved D2
drugs, and none of them reaches *reject* — which is the behaviour you want from
filters that are meant to triage rather than decide.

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
- Both worked examples were built from **ChEMBL_37** (released 1 May 2026) via the
  public REST API. Data from [ChEMBL](https://www.ebi.ac.uk/chembl/) (CC BY-SA 3.0);
  cite the release you use.
- `run.sh` pins `--max-rows 2000`. The row budget selects the molecule set, so a
  different budget gives different counts from the ones documented above.
- MIT licensed.
