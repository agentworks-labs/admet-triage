# ADMET hit-triage pipeline (public demo repo)

Purpose: proof-of-work repo for freelance cheminformatics/biotech data work.
Target buyers: early-stage drug discovery startups, med-chem labs, CROs.

## Status (27 Dec 2026)
- [x] ChEMBL REST client with paging + 5xx backoff (`src/fetch_chembl.py`)
- [x] RDKit descriptors, 7 literature flags, tiers, transparent score (`src/triage.py`)
- [x] Self-contained HTML report, embedded figures + inline structures (`src/report.py`)
- [x] 5 property tests against known molecules — all pass
- [x] Worked EGFR example committed (1,335 molecules, 396 scaffolds)
- [ ] Push to GitHub under agentworks-labs
- [ ] 60-second walkthrough recording for the README
- [ ] Second example on a different target class (optional)

## Notes
- `data/` is gitignored; regenerate with `./run.sh CHEMBL203 EGFR`.
- ChEMBL data is CC BY-SA 3.0 — cite the release when using it in a deliverable.
- Before taking paid work: check the employment contract's outside-work clause,
  and keep rights to the generic pipeline code in any client contract.
