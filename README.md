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
