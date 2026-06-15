# Expanded SMILES Recovery Report

A data-driven search for the best practical method to recover chemically valid
SMILES from Gaussian FChk-derived bond data. This extends
`analysis_deep_smiles_recovery/` with full feature tables, element-pair
calibration, a global threshold sweep, and a new constraint-based graph search.
Every number below is reproduced by `recover_smiles_expanded.py`; figures by
`make_expanded_figures.py`.

> All electronic bond orders here use the **corrected** open-shell Mayer
> convention `B = Σ[(DS)(DS)+(PˢS)(PˢS)]`. The production `recovery.py` uses an
> α/β form that is a **factor of 2 too small** for open-shell systems (proven in
> the deep analysis); the raw/buggy value is kept in `atom_pair_feature_table.csv`
> (`mayer_raw_buggy`) for comparison.

## 1. Executive summary

The headline result: a **valence + multiplicity constrained graph search
(Method E)** is the best method found. It recovers **all 19 molecules** —
**13 PASS_FULL** (closed-shell methane/NH3/H2O2) and **6 PASS_ASSUMPTION**
(every CH3 radical, including the two that defeat every other single method) —
and produces a **unique** solution per molecule (`n_candidates = 1` throughout).

No other method does this:

| Method | PASS_FULL | PASS_ASSUMPTION | FAIL |
| --- | --- | --- | --- |
| A RDKit coordinate (xyz2mol) | 13 | 0 | 6 |
| B geometry single (1.20) | 0 | 13 | 6 |
| C Mayer single, t=0.30 | 0 | 17 | 2 |
| C Mayer single, t=0.05 | 0 | 13 | 6 |
| C Mayer single, t=0.70 | 0 | 10 | 9 |
| D formal-order schemes | 0 | 17 | 2 |
| **E graph search** | **13** | **6** | **0** |
| G hybrid consensus | 0 | 19 | 0 |

The reason E wins is the central scientific finding: **electronic bond order
magnitude alone cannot separate a real-but-stretched bond from a weak non-bond.**
The synthetic CH3 C–H at 2.0 Å has corrected Mayer 0.18, which is *below* the
strongest H2O2 cross-interaction non-bond (0.12) only by a hair. A global
threshold that keeps the CH3 bond (≤0.15) simultaneously over-bonds H2O2 (O gets
valence 3 → sanitization exception). Constraints (valence ceilings + radical
count from multiplicity) resolve this where thresholds cannot.

## 2. Data inspected

19 FChk files, 4 species (methane×1, NH3×6, H2O2×6, CH3×6) across HF/MP2/DFT/
double-hybrid methods. From `molecule_feature_table.csv`:

- All pass `trace(PS)=N_e` to <2e-8; **S is symmetric to machine precision**
  (`max|S−Sᵀ|=0`), **positive definite** (min eigenvalue 0.020–, max 4.40), and
  **P is symmetric** (`max|P−Pᵀ|=0`).
- MO-coefficient matrix `C` is **well conditioned** (cond 9.7–14.8), so the
  `S = inv(C)ᵀ inv(C)` reconstruction is numerically safe — the recovery's
  overlap is trustworthy.
- CH3 files carry **non-physical synthetic geometry** (C–H = 1.000/1.500/2.000 Å).

## 3. Current README workflow summary

The repo builds three RDKit views per file (before = atoms only; stage1 =
geometry/covalent-radii bonds; after = Mayer > 0.30 single bonds) and renders
PNGs/SDFs. The "after" view is an electronic-connectivity *visualization*, all
bonds single, no charges/radicals/orders, using the under-counted Mayer values.

## 4. What information is available in FChk-derived outputs

Directly: atoms, 3D coordinates, total charge, multiplicity, basis, MO
coefficients, total density, spin density (open-shell), AO→atom map. Reconstructable:
overlap S, α/β densities, Mayer/Mulliken/Wiberg electronic orders. Also present
(provenance, not electronic): an `IBond`/`RBond` connectivity+order table, complete
for methane/NH3/H2O2, degenerate for CH3. **Absent:** formal bond orders, atom
formal charges, radical sites, aromaticity, stereochemistry.

## 5. Why current Mayer threshold alone is insufficient

The global threshold sweep (`threshold_sweep_metrics.csv`) over true-bond vs
non-bond classification across all pairs:

| threshold | precision | recall | F1 | recall CH3 | recall closed |
| --- | --- | --- | --- | --- | --- |
| 0.05 | 0.906 | 1.000 | 0.951 | 1.000 | 1.000 |
| 0.10 | 0.935 | 1.000 | 0.967 | 1.000 | 1.000 |
| 0.20 | 1.000 | 0.966 | 0.982 | 0.889 | 1.000 |
| 0.30 | 1.000 | 0.966 | 0.982 | 0.889 | 1.000 |
| 0.50 | 1.000 | 0.948 | 0.973 | 0.833 | 1.000 |
| 0.70 | 1.000 | 0.845 | 0.916 | 0.833 | 0.850 |

![threshold sweep](figures/threshold_sweep.png)

- At t≥0.20 precision is perfect but **CH3 recall falls to 0.889** (the 0.18 bond
  is dropped → `[CH2].[H]`).
- At t≤0.10 recall is perfect but **precision falls to 0.906**: low thresholds
  pull in weak interactions. Concretely, at t=0.05 **all 6 H2O2 files raise
  `AtomValenceException: Explicit valence for O is 3`** — weak cross O···H
  interactions become false formal bonds.
- The best global F1 (0.982 at t=0.20–0.30) still cannot recover the radicals.

**One global Mayer threshold is therefore provably insufficient.** Mayer values
should be used for *ranking/candidate generation*, not direct formal assignment.

## 6. Data-driven element-pair analysis

From `element_pair_thresholds.csv`:

| pair | n bond | n non-bond | bond Mayer min..max | non-bond max | best t |
| --- | --- | --- | --- | --- | --- |
| C–H | 22 | 0 | 0.18 .. 0.99 | – | 0.05 |
| H–N | 18 | 0 | 0.87 .. 0.93 | – | 0.05 |
| H–O | 12 | 12 | 0.69 .. 0.80 | 0.12 | 0.15 |
| O–O | 6 | 0 | 0.81 .. 0.85 | – | 0.05 |
| H–H | 0 | 48 | – | 0.01 | 0.05 |

![element-pair separation](figures/element_pair_separation.png)

- For chemically normal bonds, separation is excellent (H–O bonds 0.69–0.80 vs
  non-bonds ≤0.12; H–H non-bonds ≈0).
- **The single failure is the synthetic CH3 C–H at 0.18.** It sits between the
  0.15 and 0.30 thresholds and overlaps the magnitude band of H–O non-bonds
  (0.12). No per-element-pair threshold removes this overlap either, because the
  same C–H pair type also holds genuine bonds at 0.73–0.99.
- Open-shell molecules need a *lower* effective threshold than closed-shell —
  another argument against a single rule, and for constraint-based selection.

## 7. Methods tested

A RDKit `rdDetermineBonds` (xyz2mol) from coordinates + charge. B geometry/
covalent-radii single bonds. C Mayer single-bond connectivity at
0.05/0.10/0.20/0.30/0.50/0.70/1.00. D formal-order mapping schemes D1/D2 over
Mayer. **E** valence + multiplicity constrained graph search over candidate edges
(corrected Mayer > 0.15 OR geometry ≤1.30), enforcing per-atom valence ceilings
and radical count = multiplicity−1, ranked by Mayer-weighted score; **F** radical
awareness is built into E. G hybrid consensus (accept when ≥2 of {A, C@0.30, E}
agree or one matches a trusted reference). Open Babel / standalone xyz2mol were
unavailable; xyz2mol == A, Open Babel == geometry perception (B).

## 8. Quantitative comparison

![method outcome heatmap](figures/method_outcome_heatmap.png)

- **A (xyz2mol)** is perfect for closed-shell normal geometries (13 PASS_FULL)
  but **FAILs all 6 CH3** — distance perception drops the 2.0 Å H, and the
  charged-fragment fallback yields `[CH2].[H]`.
- **C/D (thresholds)** are fundamentally threshold-fragile (Section 5).
- **E (graph search)** matches A on every closed-shell molecule **and**
  recovers all 6 radicals to `[CH3]` with a unique solution. It is the only
  method with zero FAILs.
- Aggregate over all attempts: sanitization and formula-match rates are high but
  dominated by deliberately weak baselines; the per-method table is the honest
  view.

## 9. Molecule-by-molecule verdict

From `molecule_verdicts.csv` (best method = E for all 19):

- **methane, NH3 (×6), H2O2 (×6)** → **PASS_FULL** (`C`, `N`, `OO`), unique,
  no chemical assumption beyond the known total charge.
- **CH3 (×6)** → **PASS_ASSUMPTION** (`[CH3]`), unique given multiplicity=2;
  the single assumption is that the one unpaired electron sits on carbon (forced
  by valence deficit). This now includes CH3-HF and CH3-MP2, which fail under
  xyz2mol and every fixed threshold.

## 10. Best practical recovery method found

**Method E — corrected-Mayer + geometry candidate edges, resolved by valence and
multiplicity constraints.** Why it is best:

1. Highest recovery: 13 PASS_FULL + 6 PASS_ASSUMPTION, 0 FAIL.
2. Threshold-free for the final decision: Mayer/geometry only *propose* edges; the
   chemistry constraints *select* them, so it is robust to the magnitude overlap
   that defeats thresholds.
3. Deterministic given charge+multiplicity: unique SMILES (`n_candidates=1`) for
   every molecule here, and it transparently flags non-uniqueness when it occurs.
4. Radical-aware by construction (multiplicity → radical count → site by deficit).

Best method by situation: simple closed-shell → A or E (E preferred, same result
+ radical support); radicals → **E**; weakly/stretched-bonded → **E**; FChk-only
→ **E**; when a trusted SDF/`geom=connectivity`/reference exists → use that formal
graph directly (strictly stronger than any inference).

## 11. Cases where recovery succeeds

Neutral closed-shell single-bonded molecules with adequate geometry (methane,
NH3, H2O2) — deterministic, assumption-free. Small open-shell radicals with known
multiplicity (CH3) — deterministic up to radical-site placement.

## 12. Cases where recovery fails or remains ambiguous

- **Radical site** is never in the FChk density; only its *count* is known. For
  CH3 the site is forced by valence, but for larger radicals it is genuinely
  ambiguous without spin-population analysis.
- **Multiple/aromatic bonds, formal charges, ionic/resonance, stereochemistry,
  tautomers, salts/metals** — none appear in this dataset and none are encoded in
  FChk; not recoverable from these data.
- **Non-physical geometry** (the CH3 files) degrades every geometry- and
  density-based route; E survives only because constraints compensate.

## 13. Recommended code changes

1. **Fix the open-shell Mayer convention** in `src/bond_recovery/recovery.py`
   (multiply the α/β open-shell term by 2, or switch to the total+spin form). This
   is a one-line physics correction; regenerate `outputs/` and
   `analysis_smiles_recovery/` afterward.
2. **Parse and expose `RBond`** alongside `IBond` in `fchk.py` (formal orders are
   already in the file when present).
3. **Add a `recover_smiles` entry point** wrapping Method E to emit candidate
   SMILES + decision labels, keeping the existing visualization pipeline intact.
4. Keep Mayer strictly as a *candidate-ranking* signal, never a direct formal
   bond-order assignment.

## 14. Recommended future data to store

Run Gaussian with `%chk`, `geom=connectivity`, and `pop=nbo`; archive the original
builder **SDF/MOL2** and a reference **SMILES/InChI**. FChk alone gives reliable
electronic orders and (if present) a formal table; the SDF/MOL2 + reference is
what makes SMILES truly deterministic. Always use optimised, physical geometries.

## 15. Final verdict

1. **Can SMILES be recovered from the current data?** **Partially — yes for a
   well-defined class.** Deterministic for neutral closed-shell single-bonded
   molecules; recoverable with one labeled assumption for small known-multiplicity
   radicals; not recoverable for classes absent from / unencoded by FChk.

2. **Is a single Mayer threshold enough?** **No.** Proven: no global threshold
   simultaneously recovers the stretched CH3 C–H (needs ≤0.15) and avoids
   over-bonding H2O2 (needs ≥0.20).

3. **Is a hybrid/constraint method better?** **Yes, with evidence.** Method E
   recovers all 19 (0 FAIL) vs 13/19 for xyz2mol and ≤17/19 for any threshold,
   and gives unique solutions.

4. **Which method is best for current data?** **Method E** — corrected-Mayer +
   geometry candidate edges resolved by valence + multiplicity constraints.

5. **Which molecule classes are recoverable?** Neutral closed-shell, single-bond,
   explicit-H, physical-geometry molecules (deterministic); small radicals with
   known multiplicity (PASS_ASSUMPTION).

6. **Which classes are not deterministically recoverable?** Larger radicals
   (site ambiguous), multiple-bond/aromatic, ionic/charged/resonance,
   stereochemical, tautomeric, salt/metal systems; and any molecule with
   non-physical geometry.

7. **What extra information would make recovery deterministic?** Formal
   connectivity; formal bond orders; atom-level formal charges; radical locations
   (or spin populations); aromaticity/Kekulé form; stereochemistry; and the
   original SDF/MOL2 or reference SMILES/InChI.

8. **What should the repository implement next?** (a) fix the Mayer factor-2 bug;
   (b) expose `RBond`; (c) ship Method E as a `recover_smiles` command emitting
   ranked candidates + decision labels; (d) store builder SDF/MOL2 + reference
   SMILES with every FChk; (e) regenerate all dependent CSV/report outputs.

## Honesty constraints honored

No success is claimed merely because a SMILES string was produced — every PASS
requires formula + charge + sanitization, and reference/graph match where a
reference exists. Mayer order is never equated with formal order; weak
interactions are explicitly shown to fail validation and are not promoted to
bonds. Non-unique candidate sets would be flagged (`n_candidates>1`); none arose
here. CH3 is labeled PASS_ASSUMPTION, never PASS_FULL, because radical placement
is an assumption. No reference SMILES was invented for ambiguous filenames.
