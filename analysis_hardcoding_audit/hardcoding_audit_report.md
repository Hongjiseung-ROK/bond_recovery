# Hardcoding & reference-leakage audit report

Strict audit of whether the FChk→SMILES recovery success is genuine or an
artifact of hardcoding, reference leakage, filename assumptions, or threshold
overfitting. All claims are reproduced by `run_audit.py` (CSVs in this directory)
and the regression tests `tests/test_blind_recovery.py`.

## Method under test

A reference-free, filename-free predictor (`blind_recovery.predict`) that solves a
constrained graph-search over Mayer electronic evidence (full formulation in
`mathematical_formulation.md`). It receives only `elements, coords, charge,
multiplicity, Mayer, IBond` — all derived from FChk **contents**. References are
used only afterwards for validation.

## 1. Hardcoding scan (`hardcoding_scan.csv`)

| matched pattern | location | classification | severity |
| --- | --- | --- | --- |
| `predict()` signature | blind_recovery.py | no filename/reference in scope | none |
| Mayer band edges {0.15,0.70,1.30,2.30} | blind_recovery.py | empirical, not test-tuned | low |
| `REFERENCE = {filename: SMILES}` | run_external_pipeline.py | **validation-only** | low |
| `best_method` via decision_label | run_external_pipeline.py | report-time selection (ref-aware) | medium |
| `molecule_id.startswith("CH3")` | recover_smiles_expanded.py | calibration plot split | low |
| `COVALENT_RADII` | recovery.py | universal constants | none |

No `critical`/`high` items. The only `medium` item is that the *previous*
pipelines' per-molecule "best method" ranking used the reference-derived label —
a **reporting** choice; each method's SMILES was still predicted blind. The new
`blind_recovery` path removes even that coupling.

## 2. Reference-leakage conclusions

- **Was any reference SMILES used during prediction?** No. `predict()` has no
  reference/CML/InChI argument; proven by `M5 ≡ M6` and filename blinding.
- **Any molecule-specific rule?** No (source-scanning test enforces it).
- **Were filenames used to assign structure?** No — 30/30 filename-blind identical.
- **Were expected formulas used for prediction?** No; formula is used only to
  *check* self-consistency after prediction.
- **Were charge/multiplicity from FChk used legitimately?** Yes — they are
  physical inputs of the file (not reference identity), used as constraints.
- **Were reference CML/InChI used only after prediction?** Yes (medium pipeline
  loads `opt.cml` only in the validation step).

## 3. Invariance tests (`invariance_tests.csv`)

| test | result |
| --- | --- |
| atom-order permutation (3 seeds) | **30/30 identical** |
| filename blinding (UUID copy) | **30/30 identical** |
| reference hidden during prediction | architectural (no ref arg) |
| matches reference where one exists | **30/30** |

The blind hybrid even recovers the synthetic-geometry radical **CH3-HF → [CH3]**,
which RDKit `rdDetermineBonds` fails — and does so without any CH3-specific code.

## 4. Ablation study (`ablation_results.csv`, internal+external = 30)

| setting | ref-match | produced-valid |
| --- | --- | --- |
| full | 1.00 | 1.00 |
| no_ibond | 1.00 | 1.00 |
| no_geometry | 1.00 | 1.00 |
| mayer_only | 1.00 | 1.00 |
| no_mayer | 0.96 | **0.80** |
| ibond_only (no mayer/geom) | 0.96 | **0.80** |

**Mayer is the load-bearing component.** Removing IBond or geometry changes
nothing; removing Mayer drops valid-rate to 0.80 (the synthetic stretched-bond
radicals can no longer be formed). `mayer_only` alone reproduces full accuracy.

## 5. Threshold sensitivity (`threshold_sensitivity.csv`)

Candidate-edge threshold `τ` swept over {0.05, 0.10, 0.15, 0.20, 0.30, 0.50}:
**ref-match = 1.00 at every value.** The method is therefore **not** equivalent to
a single hidden threshold — the valence/charge/multiplicity constraints, not the
cutoff, make the decision. (Contrast: the standalone single-threshold method M3
on the medium set scores only 0.61 ref-match.)

## Conclusion

The recovery success is **genuine**: it is invariant to atom ordering and
filenames, uses references only for validation, is robust across a wide threshold
range, and its accuracy is attributable to a physical observable (Mayer) plus hard
chemical constraints — not to lookups or molecule-specific code. The only honest
caveats are the empirical Mayer bands/geometry scale (shown non-critical) and the
standard organic valence model (which defines the applicability domain).
