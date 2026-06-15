# Deep SMILES Recovery Report

Re-opened investigation of whether Gaussian `.fchk` / `.chk` / `.log` data can
make SMILES recovery deterministic. This supersedes
`analysis_smiles_recovery/smiles_recovery_report.md`. Every claim below is backed
by a reproducible local experiment (`deep_recover_smiles.py`, outputs in
`method_comparison.csv` / `molecule_level_verdict.csv`) or a cited source
(`web_evidence_table.csv`, `tool_research_notes.md`).

## Executive summary

The previous conclusion ("partial; Mayer not enough; CH3 unreliable") was
**correct in direction but rested on a defective measurement and an unread data
field.** Re-doing it from first principles changed the picture in three concrete
ways:

1. **The previous Mayer numbers for every open-shell molecule were a factor of 2
   too small** (a convention bug). With the standard total+spin formula, CH3 C-H
   bond orders rise from ~0.45/0.09/0.50 to ~0.90/0.18/0.99 (HF) and
   ~0.89/0.73/0.97 (B3LYP). After the fix, **4 of 6 CH3 files recover `[CH3]`**
   from electronic data alone, where the old analysis treated CH3 as broadly
   failing.
2. **FChk already contains a formal connectivity table with bond orders**
   (`IBond` + `RBond`) that the prior pipeline never read. When complete it gives
   a near-deterministic SMILES; it is also demonstrably degenerate for the CH3
   files, which is exactly why those are the hard cases.
3. **Two CH3 files still fail for a data-quality reason, not a method reason:**
   their geometries are synthetic round numbers (C-H = 1.000, 1.500, 2.000 A).
   The 2.0 A bond is genuinely stretched, so its electronic order is low at HF/MP2
   and coordinate perception drops it.

Final stance: **SMILES recovery from FChk is "possible only with extra
assumptions," and is effectively deterministic for the restricted class of
small, neutral, closed-shell, single-bonded molecules with physical geometry.**
The strongest single route is RDKit `rdDetermineBonds` (xyz2mol) on the
coordinates with the known charge; the strongest electronic route is the
*corrected* Mayer connectivity; the most deterministic route of all is a
*complete* FChk `IBond`/`RBond` table - but that is input provenance, not
electronic recovery, and cannot be relied on universally.

## Why the previous conclusion was insufficient

- It computed open-shell Mayer indices as
  `sum[(P^a S)(P^a S) + (P^b S)(P^b S)]`. The standard Mayer/Wiberg open-shell
  index (Mayer 1986; Bridgeman 2001) is **twice** that:
  `2*sum[(P^a S)(P^a S)+(P^b S)(P^b S)] = sum[(DS)(DS)+(P^s S)(P^s S)]`. The
  restricted files used the correct total-density form, so closed-shell vs
  open-shell numbers were on inconsistent scales. CH3 was judged with halved
  values, manufacturing the "missing C-H bond at threshold 0.30" conclusion.
- It read the FChk connection arrays only as a yes/no bond set and **ignored
  `RBond` (the bond orders)**. It therefore under-stated how much formal-graph
  information a complete FChk can carry.
- It did not separate **method failure** from **input-geometry failure**. The
  CH3 examples have non-physical coordinates; no method can be blamed for the
  2.0 A hydrogen.

## Web research findings (see web_evidence_table.csv)

- **Open-shell Mayer:** the factor-2 / total+spin form is the literature
  standard (Mayer JCC 2007; Bridgeman Dalton 2001).
- **FChk structure:** stores atoms, coords, basis, MO coefficients, SCF density,
  optional spin density - and an optional `MxBond/NBond/IBond/RBond` connectivity
  block where `RBond` is the per-bond order (Open Babel docs; Barroso blog).
- **Chk vs FChk:** `.chk` adds only the route/title text over `.fchk`; same
  wavefunction content, no extra formal-graph data (Gaussian `formchk`/`chkchk`).
- **rdDetermineBonds = xyz2mol** (RDKit blog/docs); needs total charge; radicals
  via `allowChargedFragments=False`; documented to fail on stretched/abnormal
  geometries (RDKit issues).
- **Multiwfn** is the reference for electronic bond orders and confirms they are
  fractional/method-dependent, i.e. not formal SMILES orders.

## Local data findings

19 FChk files, 4 chemical species (methane, NH3, H2O2, CH3) across HF/MP2/DFT/
double-hybrid methods. All pass `trace(P S) = N_electron` to <2e-8. Corrected
Mayer bonded values:

| File | Strongest pairs (corrected Mayer) |
| --- | --- |
| methane | 4x C-H = 0.961 |
| NH3-HF | N-H = 0.921 / 0.897 / 0.874 |
| H2O2-HF | O-O = 0.810, O-H = 0.767, O-H = 0.690 |
| CH3-B3LYP/XYG3 | C-H = 0.974 / 0.886 / 0.734 |
| CH3-HF/MP2 | C-H = 0.990 / 0.901 / **0.184** (2.0 A bond) |

Key local facts:
- **No** Mayer/Wiberg/NBO table exists in any FChk (verified by field scan; the
  apparent matches were the substring "NBond").
- `IBond`/`RBond` connectivity is **complete and order-1 for methane, NH3, H2O2**
  and **degenerate for CH3** (`MxBond=1`, only one C-H listed).
- CH3 coordinates are synthetic (C-H = 1.000/1.500/2.000 A exactly).

## FChk/Chk information-capability matrix

Full matrix in `file_information_matrix.csv`. Summary of the decisive rows:

| Field | FChk | Chk | log+geom=connectivity | log+pop=nbo | SDF/MOL2 |
| --- | --- | --- | --- | --- | --- |
| Electronic bond order | reconstructable | reconstructable | heuristic | **direct** | unavailable |
| Formal connectivity | heuristic (IBond if present) | heuristic | **direct** | heuristic | **direct** |
| Formal bond orders | heuristic (RBond if present) | unavailable | **direct** | heuristic | **direct** |
| Atom formal charges | unavailable | unavailable | heuristic | heuristic | **direct** |
| Radical location | heuristic | unavailable | heuristic | heuristic | direct |
| Aromaticity/Kekule | unavailable | unavailable | heuristic | heuristic | **direct** |
| Stereochemistry | from 3D only | from 3D only | from 3D only | from 3D only | **direct** |

## Methodological alternatives implemented

`deep_recover_smiles.py` implements and validates, per molecule:

- **M1 corrected Mayer, single bonds** at thresholds 0.30/0.50/0.70 (radicals by
  valence deficit).
- **M2 Mayer + valence-constrained integer bond-order fit** (exhaustive over
  {1,2,3} per edge, minimising deviation from Mayer subject to valence ceilings;
  flags non-unique solutions).
- **M3 RDKit `rdDetermineBonds`** (xyz2mol) from coordinates + known charge.
- **M4 FChk `IBond`/`RBond`** formal connectivity + formal orders.
- **M6 hybrid consensus** - accept a SMILES only when >=2 independent routes
  (corrected-Mayer@0.5, rdDetermineBonds, IBond/RBond) agree and validation passes.

Open Babel (M5) and standalone xyz2mol were not installed; xyz2mol is identical
to M3, and Open Babel's perception is the geometry baseline. They are documented
in `tool_research_notes.md` rather than presented as unverified output.

## Quantitative comparison of methods

Per-method outcome over all 19 files (`method_comparison.csv`):

| Method | PASS_FULL | PASS_ASSUMPTION | FAIL | sanitize |
| --- | --- | --- | --- | --- |
| M1 corrected Mayer t0.30 | 0 | 17 | 2 | 19 |
| M1 corrected Mayer t0.50 | 0 | 16 | 3 | 19 |
| M1 corrected Mayer t0.70 | 0 | 10 | 9 | 19 |
| M2 Mayer formal fit | 0 | 16 | 3 | 19 |
| M3 rdDetermineBonds | **13** | 0 | 6 | 19 |
| M4 FChk IBond/RBond | 0 | 13 | 6 | 19 |
| M6 consensus | 0 | 13 | 6 | 16 |

Aggregate (all method/molecule attempts): formula-match 0.977, sanitize 0.977,
exact-reference-match 0.754. Threshold sensitivity is explicit: dropping from
0.30 to 0.70 turns 7 more files into failures (e.g. H2O2 loses an O-H at 0.69),
proving **no universal Mayer threshold maps to formal bonds**.

## Molecule-by-molecule verdict

Full table in `molecule_level_verdict.csv`. Counts: **13 PASS_FULL,
4 PASS_ASSUMPTION, 2 FAIL.**

- **methane, NH3 (x6), H2O2 (x6)** -> PASS_FULL via M3; corroborated by corrected
  Mayer and by complete IBond/RBond. Recovery is deterministic for these.
- **CH3-B2PLYP/B3LYP/XYG3/XYGJOS** -> PASS_ASSUMPTION: `[CH3]` from corrected
  Mayer (M1/M2), needing threshold + radical-placement assumptions. M3 and M4
  fail them (bad geometry; degenerate IBond), so M6 finds no 2-route consensus -
  honest ambiguity.
- **CH3-HF, CH3-MP2** -> FAIL: corrected C-H at the 2.0 A site is only 0.184, so
  every electronic and geometric route yields `[CH2].[H]`. This is an input-data
  artifact, not a fundamental limit.

## Minimal extra data needed for deterministic SMILES

In priority order: (1) a **complete formal connection table with bond orders**
(`geom=connectivity` in the route, or an accompanying SDF/MOL2); (2) **atom-level
formal charges**; (3) **radical site / spin population** (Mulliken/NBO spin
density, partly in FChk); (4) **aromaticity/Kekule** choice; (5)
**stereochemistry** (assignable from good 3D via RDKit, but not stored as labels);
(6) a **reference SMILES/InChI in metadata** for cases with multiple compatible
Lewis structures. With (1)+(2)+(3) present and trusted, recovery becomes
deterministic for general organic molecules.

## Recommended Gaussian workflow for maximum SMILES recoverability

For each item: what it preserves / does it help electronic recovery / does it
help formal SMILES / deterministic or heuristic.

- **`%chk=...` + `formchk`** - preserves wavefunction (density, MOs, basis).
  Electronic: yes. Formal: no by itself. Deterministic for electronic orders.
- **`geom=connectivity`** - writes the input connection table; populates
  `IBond`/`RBond`. Electronic: no. Formal: **yes (this is the formal graph)**.
  Deterministic *if* the input connectivity was correct (garbage-in/garbage-out;
  see degenerate CH3).
- **`pop=nbo`** (or `pop=nboread`) - emits NBO/Wiberg bond indices in the
  `.log`. Electronic: yes (best electronic orders). Formal: heuristic. Adds data
  absent from FChk.
- **`pop=full`** - full Mulliken populations and overlap populations in `.log`.
  Electronic: yes. Formal: heuristic. Useful cross-check.
- **Mayer output / external Multiwfn on the fchk** - reference electronic orders.
  Electronic: yes. Formal: heuristic.
- **Stable, explicit `charge multiplicity`** - already in FChk; essential for
  xyz2mol/valence fitting. Formal: enables charge/radical checks. Deterministic.
- **Export SDF/MOL/MOL2 (or InChI/SMILES) of the input *before* the job and keep
  it as an auxiliary file** - this is the single highest-value action: it carries
  formal connectivity, bond orders, charges, aromaticity, and stereo. Formal:
  **yes, fully**. Deterministic.
- **Save WFN/WFX/Molden** - same information ceiling as FChk; convenient for
  Multiwfn. Electronic: yes. Formal: no.
- **Use physical, optimised geometries** - avoid synthetic coordinates; both
  coordinate perception and electronic orders depend on real bond lengths.

Bottom line recommendation: run with `%chk`, `geom=connectivity`, and
`pop=nbo`, and archive the original builder SDF/MOL2 plus a reference
SMILES/InChI. FChk alone gives reliable electronic orders and (if present) a
formal table; the SDF/MOL2 + reference is what makes SMILES truly deterministic.

## Final verdict

1. **Does FChk contain enough information for electronic bond recovery?**
   **Yes.** Density `P` + MO-reconstructed `S` + AO-to-atom map give correct
   Mayer/Mulliken/Wiberg orders for every molecule class (once the open-shell
   factor-2 convention is applied). Verified: methane/NH3/H2O2/CH3 all give
   physical corrected Mayer values.

2. **Does FChk contain enough information for perfect SMILES recovery?**
   **Partially / only with extra assumptions.** FChk has no formal bond order,
   formal charge, radical site, aromaticity, or stereo field. Electronic orders
   are fractional and method/geometry dependent, so mapping them to formal bonds
   needs thresholds and valence assumptions. Perfect, assumption-free recovery
   holds only for the restricted class (small, neutral, closed-shell, single
   bonds, physical geometry).

3. **Does raw Chk materially improve SMILES recovery vs FChk?**
   **No (with one minor caveat).** `.chk` adds only the route/title sections over
   `.fchk`; it carries the same wavefunction data and no formal-graph data.
   Caveat: the route text records whether `geom=connectivity`/`pop=nbo` was used,
   which is provenance, not new structural content.

4. **Can Gaussian log/out contain more useful formal-graph information than FChk?**
   **Yes, conditionally.** With `geom=connectivity` the `.log` carries an explicit
   formal connection table (the strongest formal source short of an SDF); with
   `pop=nbo` it carries NBO/Wiberg indices not present in FChk. A plain `.log`
   adds nothing.

5. **Which route gives the strongest practical solution?**
   For this data and for general small organics: **FChk + RDKit `rdDetermineBonds`
   (xyz2mol) with the known charge**, backed by **corrected-Mayer connectivity**
   and validated by **hybrid consensus**. If a trusted SDF/MOL2 or
   `geom=connectivity` table exists, that is strictly stronger and should be
   preferred.

6. **What is objectively possible now with the current repository data?**
   - Deterministic recovery (PASS_FULL): neutral closed-shell single-bonded
     molecules with physical geometry - methane, NH3, H2O2 (13/19 files).
   - Possible with assumptions (PASS_ASSUMPTION): the methyl radical from files
     with adequate geometry - 4/6 CH3 files give `[CH3]` from corrected Mayer.

7. **What is impossible / underdetermined without extra data?**
   - Formal multiple-bond order, aromaticity/Kekule, atom formal charges, radical
     site, and stereochemistry are not in FChk and cannot be uniquely recovered
     from it. None of these molecule classes are even present in the dataset, so
     they remain untested as well as unsupported.
   - Files with non-physical geometry (CH3-HF/MP2) are underdetermined regardless
     of method.

8. **What exact extra data would make recovery deterministic?**
   Formal connectivity; formal bond orders; atom-level formal charges; radical
   positions (or spin populations); aromatic/Kekule representation;
   stereochemistry; and, when several Lewis structures fit, the original
   reference SMILES/InChI or an SDF/MOL2. Delivered together (e.g. via
   `geom=connectivity` + archived builder SDF/MOL2 + charge/multiplicity), SMILES
   recovery becomes deterministic for general organic molecules.

## Honesty constraints honored

- No claim of perfect recovery: 2 files FAIL, 4 are assumption-dependent.
- Mayer order is never equated with formal order; thresholds reported as such.
- Weak Mayer interactions are not promoted to bonds without consensus validation.
- All failures are reported; no reference SMILES was invented for ambiguous names
  (only the four unambiguous species are referenced).
- Web sources carry URLs and claims in `web_evidence_table.csv`.
