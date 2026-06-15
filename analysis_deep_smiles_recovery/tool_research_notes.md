# Tool research notes

Structured summary of the web/documentation research backing this re-investigation.
All URLs and claims are tabulated in `web_evidence_table.csv`; this file interprets
them for the SMILES-recovery question. Local tool availability was probed on the
analysis machine (Python 3.12, RDKit 2025.03.3, PySCF 2.13.0, cclib 1.8.1;
Open Babel, iodata, and the standalone `xyz2mol` package were NOT installed).

## Gaussian Chk / FChk

- **What FChk stores.** Atom identities, Cartesian coordinates, basis set,
  MO coefficients, SCF (Total) density, and optionally Spin SCF density. From
  density `P` plus an overlap `S` (reconstructable from the square MO-coefficient
  matrix via `C^T S C = I`), Mayer/Mulliken/Wiberg electronic bond orders are
  fully computable. There is **no** field for formal bond order, atom formal
  charge, radical site, aromaticity, or stereo descriptors.
- **Hidden field actually present here:** the connectivity block
  `MxBond / NBond / IBond / RBond`. `IBond` is a connection table and `RBond` is
  the *bond order* per listed bond. When complete this is a formal molecular
  graph with formal orders. **Caveat:** it is provenance data carried from the
  input / `geom=connectivity` / a builder such as Avogadro - it is NOT derived
  from the wavefunction, it is optional, and it can be degenerate (the bundled
  CH3 files carry only a single C-H bond with `MxBond=1`).
- **Chk vs FChk.** The binary `.chk` is a superset of `.fchk`; `formchk`
  converts one to the other and `chkchk` extracts the route/title. The extra
  content in `.chk` is the route section and title (provenance metadata). It
  contains the same wavefunction data and **no additional formal-graph data**.
  Conclusion: raw `.chk` does not materially improve formal SMILES recovery over
  `.fchk`; both lack formal bond orders unless the connectivity block is present.

## RDKit (`rdDetermineBonds`)

- `rdDetermineBonds.DetermineBonds` is the official C++ port of **xyz2mol**: it
  perceives connectivity from interatomic distances and then assigns bond orders
  by valence/charge optimisation (Hueckel or charged-fragment heuristics).
- Needs the **total charge**; `allowChargedFragments=False` places radicals
  instead of formal charges (used for the open-shell CH3 cases here).
- It is the **strongest practical route** for chemically normal closed-shell
  geometries (methane, NH3, H2O2 all give correct canonical SMILES here).
- Documented failure modes (RDKit issues): stretched/abnormal geometries,
  some charged/dative systems, element gaps. It **fails on the synthetic CH3
  geometry** (C-H distances of 1.0/1.5/2.0 A) because distance perception drops
  the 2.0 A hydrogen.

## xyz2mol (standalone)

- Same algorithm as `rdDetermineBonds`; not separately installed. Its
  charged-fragment / radical options are mirrored by the RDKit parameters used in
  Method M3. No independent advantage over `rdDetermineBonds` for this dataset.

## Open Babel

- Reads `.fchk` and writes SMILES, but its bond perception is **distance based**
  (geometry), not electronic. Functionally equivalent to the geometry baseline
  and subject to the same failure on stretched geometries. Not installed locally;
  recorded as a documented route only, not run, to avoid presenting unverified
  output as ground truth.

## cclib / IOData / Multiwfn

- **cclib** (installed) parses Gaussian `.log/.out` and exposes coordinates,
  charge, multiplicity, MO data, and atom charges; with a NBO/`pop` run it can
  surface Wiberg/NBO indices that are not in a plain `.fchk`.
- **IOData** (not installed) is a format-conversion library (fchk/molden/wfx)
  for wavefunction data; same information ceiling as FChk.
- **Multiwfn** is the reference implementation for Mayer/Wiberg(Lowdin)/Mulliken
  and multi-center bond orders from `fchk/wfn`. It confirms that electronic bond
  orders are computable but are **fractional, basis- and method-dependent**, and
  are not formal SMILES orders.

## Net assessment of what each tool can and cannot solve

| Need | Best tool | Solves? |
| --- | --- | --- |
| Electronic bond order | Multiwfn / corrected in-repo Mayer | Yes (electronic, not formal) |
| Connectivity from geometry | rdDetermineBonds / Open Babel | Yes for normal geometry |
| Formal bond orders | rdDetermineBonds (valence fit) or FChk RBond | Heuristic / provenance only |
| Formal charges & radicals | rdDetermineBonds flags + multiplicity | Heuristic (count known, site assumed) |
| Aromaticity / Kekule | RDKit perception after a valid graph | Heuristic |
| Stereochemistry | RDKit `AssignStereochemistryFrom3D` | Heuristic from 3D; not in any FChk field |
| Direct formal graph | Gaussian `.log` with `geom=connectivity` / SDF / MOL2 | Yes, if produced and trusted |
