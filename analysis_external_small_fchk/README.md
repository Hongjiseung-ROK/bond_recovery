# External Small FChk Expansion

Validates the pipeline on **small external public FChk data** (Avogadro, Py_xDH,
QuickFF, one Zenodo CC0 record) and confirms the best recovery method generalizes
beyond the bundled examples.

> **Result:** the hybrid valence + multiplicity constrained graph search recovers
> **all 12 external molecules as PASS_FULL**, including aromatic **benzene**,
> unsaturated **ethene (C=C)**, and a real-world **26-atom Zenodo TS** matching the
> reference graph from its `opt.cml`.

![method outcome heatmap](figures/method_outcome_heatmap.png)

## Headline findings

- **IBond/RBond is builder-dependent.** Benzene stores aromatic `1.5` (works), but
  ethene stores `1.0` for its genuine C=C → the IBond route yields `[CH2][CH2]`
  (FAIL). Useful as a prior, not trustworthy alone.
- **A single Mayer threshold is still insufficient** (confirmed on external data):
  it recovers connectivity (precision=recall=1 vs the formal graph at t≈0.2–0.5)
  but cannot assign double/aromatic bond orders.
- **The hybrid graph search** uses Mayer + geometry to propose edges and
  valence/multiplicity constraints to select orders — recovering aromatic and
  double bonds that every single-source method misses.

## Files

| File | Contents |
| --- | --- |
| `external_small_fchk_report.md` | Full report (14 sections + final verdict) |
| `download_log.txt` | Every external GET (curl) with HTTP code + bytes |
| `external_sources_manifest.csv` | Sources, URLs, licenses, expected identity |
| `file_content_scan.csv` | Per-file FChk field presence (incl. IBond/RBond) |
| `ibond_rbond_analysis.csv` | IBond/RBond → SMILES per molecule |
| `mayer_vs_formal_graph.csv` | Per-pair Mayer vs IBond/geometry membership |
| `threshold_metrics.csv` | Mayer threshold vs formal graph (precision/recall) |
| `element_pair_mayer_stats.csv` | Per element-pair bond vs non-bond Mayer |
| `smiles_method_results.csv` | Methods A–E per molecule with validation |
| `molecule_verdicts.csv` | Best method + decision per molecule |
| `failure_modes.csv` | All FAIL/PARTIAL rows |
| `run_external_pipeline.py` | Robust batch driver (downloads → CSVs) |

## Reproduce

```bash
# downloads (curl; wget not installed) are in download_log.txt; re-fetch if needed
PYTHONPATH=src python analysis_external_small_fchk/run_external_pipeline.py
PYTHONPATH=src python -m pytest -q tests/test_external_recovery.py
```

Bulky inputs (the QuickFF clone, the 16 MB Zenodo `checkpoint.fchk`, and the
regenerable `external_outputs/`) are git-ignored; small inputs and all analysis
artifacts are tracked. See `../external_data/sources_manifest.csv` for re-download
URLs.

## Prerequisite applied

The open-shell Mayer factor-of-2 bug was fixed in `src/bond_recovery/recovery.py`
and `connectivity_orders()` (IBond+RBond) was added to `fchk.py` before this run.
Bundled `outputs/` and `analysis_smiles_recovery/` were regenerated; all 21 tests
pass.
