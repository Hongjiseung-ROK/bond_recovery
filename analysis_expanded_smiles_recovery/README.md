# Expanded SMILES Recovery Analysis

A data-driven search for the **best practical method** to recover chemically
valid SMILES from Gaussian FChk-derived bond data. Extends
`../analysis_deep_smiles_recovery/` with full feature tables, element-pair
calibration, a global threshold sweep, and a new constraint-based graph search.

> **Best method found:** a **valence + multiplicity constrained graph search**
> (Method E) recovers **all 19 molecules** — 13 PASS_FULL (closed-shell) + 6
> PASS_ASSUMPTION (every CH3 radical), unique solution each — where RDKit
> `rdDetermineBonds` fails all 6 radicals and no fixed Mayer threshold recovers
> everything.

## Key result

| Method | PASS_FULL | PASS_ASSUMPTION | FAIL |
| --- | --- | --- | --- |
| A RDKit coordinate (xyz2mol) | 13 | 0 | 6 |
| C Mayer single, t=0.30 | 0 | 17 | 2 |
| **E graph search** | **13** | **6** | **0** |

![method outcome heatmap](figures/method_outcome_heatmap.png)

## Why no single Mayer threshold works

The synthetic CH3 C–H at 2.0 Å has corrected Mayer 0.18 — below the strongest
H2O2 cross-interaction non-bond (0.12) by a hair. Keeping the CH3 bond (t≤0.15)
over-bonds H2O2 (O valence 3 → exception); dropping it (t≥0.20) loses the radical.
Only valence + multiplicity **constraints** resolve the overlap.

![threshold sweep](figures/threshold_sweep.png)
![element-pair separation](figures/element_pair_separation.png)

## Files

| File | Contents |
| --- | --- |
| `expanded_smiles_recovery_report.md` | Full report (15 sections + final verdict) |
| `molecule_feature_table.csv` | Per-molecule: charge, multiplicity, S/P symmetry, cond(C), eigenvalues, Mayer stats |
| `atom_pair_feature_table.csv` | Per pair: distance, cov ratio, corrected & raw(buggy) Mayer, Mulliken, geom/threshold flags |
| `current_sdf_smiles_diagnosis.csv` | Diagnosis of existing `outputs/sdf/*` before/stage1/after views |
| `reference_smiles_table.csv` | Reference SMILES for unambiguous filenames only |
| `method_results.csv` | One row per molecule per method (A–G) with validation |
| `molecule_verdicts.csv` | One row per molecule: best method, SMILES, determinism |
| `failure_modes.csv` | Failure/partial rows with cause + required extra info |
| `element_pair_thresholds.csv` | Per element-pair Mayer separation + best threshold |
| `threshold_sweep_metrics.csv` | Global threshold precision/recall (open vs closed shell) |
| `mayer_vs_distance_pairs.csv` | Mayer vs distance for every pair |
| `recover_smiles_expanded.py` | Reproducible prototype implementing methods A–G |
| `make_expanded_figures.py` | Reproducible figure generation |

## Reproduce

```bash
# base outputs first (for the SDF diagnosis)
PYTHONPATH=src python -m bond_recovery.cli all --input data/raw_fchk --output outputs
PYTHONPATH=src python analysis_expanded_smiles_recovery/recover_smiles_expanded.py
PYTHONPATH=src python analysis_expanded_smiles_recovery/make_expanded_figures.py
PYTHONPATH=src python -m pytest -q tests/test_expanded_recovery.py
```

## Caveat on the electronic values

All Mayer values use the **corrected** open-shell convention
`B = Σ[(DS)(DS)+(PˢS)(PˢS)]`. The production `recovery.py` uses an α/β form that
is a factor of 2 too small for open-shell systems; both are tabulated in
`atom_pair_feature_table.csv`. Fixing that one-line bug in the production pipeline
is the top recommended code change.
