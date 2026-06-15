# Hardcoding and Medium-Scale Validation Report

Reproduced by `../analysis_hardcoding_audit/run_audit.py` and
`analysis_medium_external/run_medium.py`; tests in
`tests/test_blind_recovery.py` (32 pass).

## 1. Executive summary

The previous FChk→SMILES recovery success is **genuine, not an artifact of
hardcoding or reference leakage**. A reference-free, filename-free predictor
(`blind_recovery.predict`) — a constrained graph search over Mayer electronic
evidence — is **invariant to atom ordering (30/30)** and **filenames (30/30)**,
uses references **only for post-hoc validation**, and is **robust across candidate
thresholds 0.05–0.50** (so it is not a hidden single threshold). On a medium,
diverse external set (22 molecules: organics, aromatics, vinyls, carbenes, sulfur
clusters, a charged anion, transition states) the hybrid achieves **ref-match
1.00 with zero false positives** — it either gets the molecule right or honestly
**FAILs** (3 carbenes + 1 charged S8²⁻). Ablations show **Mayer is the
load-bearing component**; IBond/RBond and geometry are dispensable.

## 2. What was being tested

Whether success depends on hardcoding, hidden reference leakage, molecule-specific
heuristics, filename assumptions, or small-dataset overfitting — and whether the
method generalizes to a larger, more diverse external dataset under blinded
prediction.

## 3. Hardcoding audit

`../analysis_hardcoding_audit/hardcoding_scan.csv`: no critical/high findings.
Prediction path has **no molecule names, formulas, or identity branches**
(enforced by a source-scanning test). Constants are universal (covalent radii,
valence table) or empirical Mayer bands (shown non-critical in §8). Filename→SMILES
maps in the older pipelines are validation-only.

## 4. Reference-leakage audit

No reference SMILES/CML/InChI enters prediction. Proven three ways: (a) `predict()`
has no such argument; (b) `M5_full_hybrid` ≡ `M6_hybrid_blind` (identical results,
ref-match 1.00); (c) filename blinding is identical 30/30. Charge and multiplicity
are legitimate physical FChk fields (not identity) used as constraints. CML
references are read only in the validation step.

## 5. Mathematical formulation

Full version in `../analysis_hardcoding_audit/mathematical_formulation.md`. In
brief: minimise `Σ|b_e − t(W_e)|` (+ soft IBond prior + parsimony) over bond
orders `b_e ∈ A(e)` subject to **valence ≤ V(Z_i)**, **total charge = Q**,
**radicals = M−1**, and **RDKit sanitization**; aromaticity perceived from the
Kekulé solution; ties → PARTIAL; exact enumeration with a greedy fallback above
2·10⁵ combinations.

## 6. Invariance tests

`../analysis_hardcoding_audit/invariance_tests.csv`: permutation 30/30, filename
blinding 30/30, reference-hidden architectural, matches-reference 30/30 (incl. the
synthetic-geometry radical CH3-HF → `[CH3]`, which rdDetermineBonds fails).

## 7. Ablation study

`../analysis_hardcoding_audit/ablation_results.csv` (internal+external = 30) and
`ablation_medium.csv` (medium = 22):

| setting | ref-match (30) | valid (30) | ref-match (medium) |
| --- | --- | --- | --- |
| full hybrid | 1.00 | 1.00 | 1.00 |
| no IBond | 1.00 | 1.00 | 1.00 |
| no geometry | 1.00 | 1.00 | – |
| Mayer only | 1.00 | 1.00 | – |
| **no Mayer** | 0.96 | **0.80** | **0.80** |

**Mayer is critical; IBond/RBond and geometry are dispensable.**

## 8. Threshold sensitivity

`../analysis_hardcoding_audit/threshold_sensitivity.csv`: candidate threshold
`τ ∈ {0.05…0.50}` → **ref-match 1.00 at every value**. Not a hidden single
threshold; the constraints decide. (Standalone single-threshold method M3 scores
only 0.61 on the medium set.)

## 9. Medium external dataset construction

22 molecules (`medium_sources_manifest.csv`), downloaded via `curl`:

- **QuickFF + Avogadro + Py_xDH (11):** methane, H2O2 (HF/B3LYP), benzene, ethene,
  ethanol, ethane, water, ammonia, H2.
- **cclib-data (3):** divinylbenzene from Gaussian03/09/16 (aromatic + vinyl).
- **Zenodo Rzepa, CC0 (8):** HCOH carbene (×2) + HCOH 1,4-shift, FCOH carbene,
  cyclo-S7 TS, **S8²⁻** (charged), cyclo-S9, and a 26-atom organic TS — each with
  `opt.cml` reference connectivity.

MC23 and the large Zenodo Cr/metal records were **not** downloaded (next-stage).

## 10. Medium dataset field availability

`file_field_matrix.csv`: all 22 are valid FChk (no HTML), with atoms, coordinates,
charge, multiplicity, total density, MO coefficients, shell map, and IBond/RBond.
None carry spin density (all closed-shell here). `trace(PS)=N` passed for all,
including the large def2-TZVPP files; S reconstruction was numerically stable.

## 11. Blinded prediction results

`blinded_predictions.csv` (no reference/filename in scope). The blind label is
capped at PASS_ASSUMPTION (PASS_FULL is only awarded after a reference match).
18/22 produced a self-consistent unique SMILES; 4 produced none (carbenes,
charged S8²⁻).

## 12. Reference validation results

`reference_validation.csv` (references touched only here):

- **PASS_FULL (15):** all 11 small organics + acrolein `C=CC=O` (HCOH 1,4-shift),
  cyclo-S7 `s1ssssss1`, cyclo-S9 `s1ssssssss1`, and the 26-atom organic TS
  `CC12C(=O)CON1C=C2c1ccccc1` — all matching their `opt.cml`/known references.
- **PASS_ASSUMPTION (3):** divinylbenzene ×3 → `C=Cc1ccc(C=C)cc1` (self-consistent
  but no committed reference, so deliberately not PASS_FULL).
- **FAIL (4):** HCOH×2, FCOH (singlet carbenes — divalent C outside the tetravalent
  model), and S8²⁻ (charge −2 unsatisfiable under the organic valence model).

## 13. Method comparison

`method_comparison_medium.csv` / `ablation_medium.csv` (ref-match among molecules
producing valid SMILES with a reference):

| method | valid-rate | ref-match |
| --- | --- | --- |
| M0 rdDetermineBonds | 0.95 | 0.79 |
| M1 geometry+valence | 0.82 | 0.80 |
| M2 IBond/RBond direct | 0.91 | 0.76 |
| M3 Mayer single-threshold | 0.95 | **0.61** |
| M4 Mayer+valence search | 0.82 | **1.00** |
| **M5 full hybrid** | 0.82 | **1.00** |
| M6 hybrid blind (≡M5) | 0.82 | **1.00** |
| M7 hybrid no-IBond | 0.82 | **1.00** |
| M8 hybrid no-Mayer | 0.82 | 0.80 |

The hybrid (and Mayer+valence) reach **1.00 ref-match with zero false positives**,
clearly beating coordinate-only (0.79), IBond-direct (0.76), and single-threshold
Mayer (0.61). M5≡M6 confirms no leakage; M7 confirms IBond is dispensable; M8
confirms Mayer is essential.

## 14. Molecule-class performance

`class_performance.csv`:

| class | n | PASS_FULL | PASS_ASSUMPTION | FAIL |
| --- | --- | --- | --- | --- |
| neutral closed-shell | 5 | 5 | 0 | 0 |
| aromatic | 7 | 4 | 3 | 0 |
| unsaturated | 2 | 2 | 0 | 0 |
| heteroatom-rich | 10 | 6 | 0 | 4 |
| charged | 1 | 0 | 0 | 1 |

## 15. Failure cases

`failure_modes_medium.csv`. All 4 molecule-level failures are **expected and
honest**: singlet **carbenes** (HCOH, FCOH) require a divalent carbon the standard
organic valence model forbids; **S8²⁻** is a charged hypervalent cluster the model
cannot satisfy. The method **reports FAIL rather than fabricating** a valid-looking
but wrong SMILES — there are zero false positives among reference-bearing cases.

## 16. Is the result mathematically elegant?

Partly. The **core** is a clean, general, identity-free constrained optimisation
over a physical observable (Mayer), invariant to permutation/filename and robust to
its constants — elegant and well-posed. The **formal-order/charge/radical layer**
uses standard cheminformatics conventions and a few empirical bands — robust but
heuristic. See `elegance_assessment.md`.

## 17. Is the result general or dataset-specific?

**General within a stated applicability domain.** It generalized unchanged to a
diverse medium set (aromatics, vinyls, S-rings, TS geometries, a 26-atom organic)
with 1.00 ref-match and no per-molecule code. Its domain limits are explicit and
chemically meaningful: main-group, non-hypervalent, non-carbene, treatable by the
RDKit organic valence model. It is **not** dataset-specific overfitting.

## 18. What larger dataset should be attempted next?

1. **More Zenodo Rzepa records (30–100)** — `checkpoint.fchk` + `opt.cml` give
   real molecules with reference graphs; include the medium-size organics
   (the 73-TS series, 15–18 MB) and deliberately sample charged/metal/hypervalent
   records to map the failure boundary.
2. **A radical/open-shell external set** — the medium set was all closed-shell;
   the open-shell Mayer path (now fixed) needs external radicals to validate.
3. **MC23 sample** — only after the above; as a large-scale stress test with a
   defined extraction plan (avoid whole-archive download).

## 19. Final verdict

1. **Was the previous success achieved without hardcoding?** **Yes** — no
   molecule-specific code; enforced by a source test and 30/30 permutation/filename
   invariance.
2. **Any reference leakage?** **No** — references used only post-prediction;
   `M5 ≡ M6`; filename-blind identical.
3. **Invariant to atom ordering and filenames?** **Yes — 30/30 each.**
4. **Mathematically well-posed?** **Yes** — a constrained graph optimisation with
   explicit feasibility (valence/charge/multiplicity/sanitization) and objective.
5. **Elegant or heuristic?** **Both** — an elegant, general core (Mayer-driven
   constrained search) over a heuristic cheminformatics formal-order layer.
6. **Which component matters most?** **The valence/charge/multiplicity constraints
   acting on Mayer evidence.** Mayer is the essential electronic signal; IBond/RBond
   and geometry are dispensable.
7. **Works without IBond/RBond?** **Yes — no accuracy loss** (M7 = 1.00).
8. **Works without Mayer?** **Runs but degrades** — ref-match 1.00→0.80, valid-rate
   1.0→0.8 (stretched/weak bonds lost).
9. **Generalizes to the medium dataset?** **Yes** — 1.00 ref-match, zero false
   positives, with honest FAILs on carbenes and a charged cluster.
10. **Proceed to large-scale (MC23/Zenodo-scale)?** **Yes, with guardrails** —
    first expand Zenodo Rzepa (incl. an open-shell/radical set) to map the failure
    boundary, then attempt an MC23 sample with selective extraction. Carbene,
    hypervalent, charged-cluster, and metal classes are out of the current
    applicability domain and should be scored separately.

## Honesty constraints honored

No expected references were altered. References were never used during graph
construction. PASS_FULL requires formula+charge+valence+sanitization+reference
match; no-reference molecules are capped at PASS_ASSUMPTION. Mayer order is never
equated with formal order. All failures are reported (4 molecule-level FAILs).
No molecule-specific exceptions; thresholds were not tuned on the test set
(threshold-sensitivity flat). Non-uniqueness → PARTIAL, never a forced answer.
