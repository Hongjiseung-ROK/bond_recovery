# Bond Recovery

Recover electronic atom-pair bond information from Gaussian formatted checkpoint (`.fchk`) files and render publication-style 3D PNG snapshots of the molecule before and after recovery.

## What This Repo Does

For each FChk file, the workflow builds three RDKit molecule views from the same FChk 3D coordinates:

1. **Before**: atoms only, no bonds.
2. **Stage 1**: geometry-baseline bonds from covalent radii and distance.
3. **After**: electronic bonds recovered from Mayer bond order and drawn in Lewis-style atom-pair notation.

The after-view adds a bond when `Mayer bond order > 0.30`. Stronger normal-bond candidates are counted separately at `Mayer > 0.70`.

The PNG figures use a fixed third-person perspective view of the FChk 3D conformer, depth-sorted shaded atoms, and bond width proportional to the recovered Mayer bond order. They are intended as static figure assets, not flat 2D structure diagrams.

## Example Visualizations

### Methane

![Methane before/stage1/after](outputs/README_assets/methane-gaussian_avogadro_comparison.png)

### Ammonia

![NH3 before/stage1/after](outputs/README_assets/NH3-HF-freq_comparison.png)

### Hydrogen Peroxide

![H2O2 before/stage1/after](outputs/README_assets/H2O2-HF-freq_comparison.png)

## Method

The recovery uses the FChk total density matrix `P` and an AO overlap matrix `S`.

For these public FChk examples, direct PySCF basis-integral reconstruction of `S` is retained as a diagnostic but does not pass electron-count checks. The accepted overlap is reconstructed from the FChk MO coefficient matrix:

```text
C^T S C = I
S = inv(C)^T inv(C)
```

The run is accepted only when:

```text
trace(P S) ~= expected electron count
```

Once `P`, `S`, and AO-to-atom mapping are available, the code computes:

```text
Mayer_AB = sum_{mu in A, nu in B} (P S)_{mu nu} (P S)_{nu mu}
```

For unrestricted files with spin density, alpha and beta contributions are summed.

## SMILES Recovery Investigation

Two follow-up studies evaluate whether the FChk-derived bond data can be turned
into chemically valid **SMILES**, and search for the best method to do so.

- [`analysis_deep_smiles_recovery/`](analysis_deep_smiles_recovery/README.md) —
  first-principles re-investigation. Documents two findings that changed the
  picture: (1) the production open-shell **Mayer index is a factor of 2 too
  small** (an α/β convention bug; the standard form is
  `B = Σ[(DS)(DS)+(PˢS)(PˢS)]`), and (2) FChk already carries an `IBond`/`RBond`
  formal connectivity+order table. It also shows the bundled **CH3 geometries are
  synthetic** (C–H = 1.000/1.500/2.000 Å).
- [`analysis_expanded_smiles_recovery/`](analysis_expanded_smiles_recovery/README.md) —
  data-driven method search. The best method found is a **valence + multiplicity
  constrained graph search** that recovers **all 19 molecules** (13 PASS_FULL
  closed-shell + 6 PASS_ASSUMPTION radicals), beating RDKit `rdDetermineBonds`
  (13/19, fails every radical) and any single Mayer threshold.
- [`analysis_external_small_fchk/`](analysis_external_small_fchk/README.md) —
  validation on **small external public FChk data** (Avogadro, Py_xDH, QuickFF,
  one Zenodo CC0 record). The hybrid graph search recovers **all 12 external
  molecules as PASS_FULL**, including aromatic benzene, unsaturated ethene (C=C),
  and a real-world 26-atom Zenodo transition state matching its `opt.cml`
  reference. Confirms IBond/RBond is builder-dependent (it misses the ethene C=C)
  and that a single Mayer threshold cannot assign formal bond orders.

- [`analysis_hardcoding_audit/`](analysis_hardcoding_audit/hardcoding_audit_report.md) —
  strict audit of whether the recovery is genuine or leakage/hardcoding. A
  reference-free, filename-free predictor (`blind_recovery.py`) is **invariant to
  atom ordering (30/30) and filenames (30/30)**, uses references **only for
  validation**, and is **robust across candidate thresholds 0.05–0.50** (not a
  hidden single threshold). Ablations show **Mayer is the load-bearing component**;
  IBond/RBond and geometry are dispensable.
- [`analysis_medium_external/`](analysis_medium_external/medium_external_validation_report.md) —
  medium-scale blinded validation on 22 diverse external molecules (organics,
  aromatics, vinyls, carbenes, sulfur clusters, a charged S8²⁻ anion, transition
  states from Zenodo/cclib-data). The hybrid reaches **ref-match 1.00 with zero
  false positives** — it either recovers the molecule or **honestly FAILs**
  (carbenes, charged cluster), versus 0.79 for rdDetermineBonds and 0.61 for a
  single Mayer threshold.

The open-shell **Mayer factor-of-2 convention bug is now fixed** in
`src/bond_recovery/recovery.py` (standard `B = Σ[(DS)(DS)+(PˢS)(PˢS)]`), and
`fchk.py` now parses IBond **with RBond bond orders** via `connectivity_orders()`.

**Method status:** the recovery is a genuine, identity-free, Mayer-evidence-driven
constrained graph search, validated as general within the main-group organic
domain (failure classes: carbenes, hypervalent/charged clusters, metals).

Key conclusion: **no single Mayer threshold is sufficient** — a stretched real
bond (corrected Mayer ≈0.18) and a weak non-bond (≈0.12) overlap in magnitude, so
only valence/multiplicity constraints separate them. SMILES recovery is
deterministic for neutral closed-shell single-bonded molecules with physical
geometry, and possible with a labeled radical-placement assumption for small
known-multiplicity radicals. Mayer bond order is never equated with formal bond
order. See the per-directory reports for full evidence and the recommended code
fix (correct the factor-2 Mayer bug, then regenerate `outputs/`).

## Quick Start

```bash
python -m pip install -e .
python -m bond_recovery.cli all --input data/raw_fchk --output outputs
```

Generated outputs:

```text
outputs/summary.csv
outputs/recovered_bonds.csv
outputs/figures/*_comparison.png
outputs/sdf/*_views.sdf
outputs/README_assets/*.png
```

No HTML report is generated. The visual output is PNG at 300 DPI metadata.

## Expected Results

The bundled 19 public FChk examples should all pass final `trace(P S)` diagnostics.

Representative results:

| Molecule | Expected recovery |
| --- | --- |
| methane | 4 recovered C-H bonds |
| NH3 | 3 recovered N-H bonds |
| H2O2 | O-O and O-H interactions recovered |
| CH3 radical | weaker C-H interactions computed; no pair exceeds `Mayer > 0.70` |

## Repository Layout

```text
bond_recovery/
  data/raw_fchk/             bundled public FChk examples
  outputs/                   generated CSV, SDF, and PNG outputs
  scripts/run_example.sh     one-command example run
  src/bond_recovery/         parser, recovery, 3D PNG rendering, CLI
  tests/                     parser and RDKit molecule tests
```

## Notes

- Stage 1 geometry bonds are heuristic only.
- Stage 2 is the electronic density-based recovery result.
- PNG views are perspective renderings of RDKit molecules with FChk 3D conformer coordinates.
- Atom labels and recovered atom-pair bonds provide a Lewis-style reading of the recovered connectivity.
- The SDF files preserve the before/stage1/after RDKit molecules with 3D conformers.
