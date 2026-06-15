# SMILES Recovery Validation Report

## Executive summary

The analysis inspected 19 Gaussian FChk molecules and evaluated 323 method/molecule attempts. All FChk examples have atom identities, explicit hydrogens, 3D coordinates, charge, multiplicity, density-derived Mayer values, and passing `trace(P S)` diagnostics. They do not directly contain unique SMILES-level formal bond orders, atom-level formal charges, radical locations, aromaticity, or stereochemistry.

The best full-pass result for this dataset comes from RDKit coordinate perception for ordinary closed-shell molecules. CH3 can be made chemically plausible, but only with threshold, valence, or radical-placement assumptions. Mayer bond order alone is not enough for perfect SMILES recovery: CH3 has long/idealized coordinates and method-dependent Mayer values that miss one C-H bond at common thresholds; all molecules have Mayer values below double-bond ranges, so this dataset cannot validate multiple-bond recovery.

## Dataset inspected

| molecule_id               | formula   |   charge |   multiplicity |   n_atoms |   n_recovered_mayer_gt_0p30 |   n_recovered_mayer_gt_0p70 |   n_geometry_bonds | trace_ps_ok   |
|:--------------------------|:----------|---------:|---------------:|----------:|----------------------------:|----------------------------:|-------------------:|:--------------|
| CH3-B2PLYP-freq           | CH3       |        0 |              2 |         4 |                           2 |                           0 |                  1 | True          |
| CH3-B3LYP-freq            | CH3       |        0 |              2 |         4 |                           3 |                           0 |                  1 | True          |
| CH3-HF-freq               | CH3       |        0 |              2 |         4 |                           2 |                           0 |                  1 | True          |
| CH3-MP2-freq              | CH3       |        0 |              2 |         4 |                           2 |                           0 |                  1 | True          |
| CH3-XYG3-force            | CH3       |        0 |              2 |         4 |                           3 |                           0 |                  1 | True          |
| CH3-XYGJOS-force          | CH3       |        0 |              2 |         4 |                           3 |                           0 |                  1 | True          |
| H2O2-B2PLYP-freq          | H2O2      |        0 |              1 |         4 |                           3 |                           2 |                  3 | True          |
| H2O2-B3LYP-freq           | H2O2      |        0 |              1 |         4 |                           3 |                           2 |                  3 | True          |
| H2O2-HF-freq              | H2O2      |        0 |              1 |         4 |                           3 |                           2 |                  3 | True          |
| H2O2-MP2-freq             | H2O2      |        0 |              1 |         4 |                           3 |                           2 |                  3 | True          |
| H2O2-XYG3-force           | H2O2      |        0 |              1 |         4 |                           3 |                           2 |                  3 | True          |
| H2O2-XYGJOS-force         | H2O2      |        0 |              1 |         4 |                           3 |                           2 |                  3 | True          |
| NH3-B2PLYP-freq           | H3N       |        0 |              1 |         4 |                           3 |                           3 |                  3 | True          |
| NH3-B3LYP-freq            | H3N       |        0 |              1 |         4 |                           3 |                           3 |                  3 | True          |
| NH3-HF-freq               | H3N       |        0 |              1 |         4 |                           3 |                           3 |                  3 | True          |
| NH3-MP2-freq              | H3N       |        0 |              1 |         4 |                           3 |                           3 |                  3 | True          |
| NH3-XYG3-freq             | H3N       |        0 |              1 |         4 |                           3 |                           3 |                  3 | True          |
| NH3-XYGJOS-freq           | H3N       |        0 |              1 |         4 |                           3 |                           3 |                  3 | True          |
| methane-gaussian_avogadro | CH4       |        0 |              1 |         5 |                           4 |                           4 |                  4 | True          |

## Existing bond-recovery outputs inspected

- `outputs/summary.csv` and `outputs/recovered_bonds.csv` were used as quantitative Mayer/geometry evidence.
- `outputs/sdf/*_views.sdf` were loaded as existing visualization molecules.
- `outputs/figures/*.png` exist as visual evidence only and do not encode formal SMILES information.

## Information required for SMILES

| Field | Status in current FChk-derived data | Consequence |
| --- | --- | --- |
| Atom identities | available directly | formula can be checked |
| 3D coordinates | available directly | coordinate/geometry bond perception can be attempted |
| Connectivity | available in some FChk connection arrays and inferable from geometry/Mayer | connectivity is often recoverable for simple molecules |
| Formal single/double/triple/aromatic bond orders | unavailable directly | must be guessed; Mayer is not equivalent to formal order |
| Total charge | available directly | molecule-level charge can be checked |
| Atom-level formal charges | unavailable | ionic/resonance structures are ambiguous |
| Radical locations | unavailable directly | multiplicity gives count, not atom placement |
| Multiplicity | available directly | radical count can be inferred for simple cases |
| Aromaticity | unavailable | aromatic SMILES would require extra perception/Kekule assumptions |
| Stereochemistry | unavailable as SMILES annotations | 3D coordinates exist, but stereochemical labels are not assigned |
| Isotopes | integer atomic weights present in FChk, not used by current pipeline | isotopic SMILES not recovered |
| Explicit hydrogens | available directly | formula-sensitive validation is possible |
| Fragments/salts/metals | no salts/metals in this dataset | not stress-tested |

## Methods tested

A. RDKit coordinate-only `DetermineBonds`; B. geometry covalent-radii single bonds; C. Mayer-threshold single bonds at 0.10/0.20/0.30/0.50/0.70; D. Mayer formal-order bins; E. hybrid Mayer + geometry + valence/radical assumptions; F. existing SDF-derived molecules; G. direct FChk connectivity plus radical assumption when present.

## Quantitative success/failure table

| method                       |   n |   sanitize_success |   pass_full |   pass_assumption |   partial |   fail |   exact_ref |
|:-----------------------------|----:|-------------------:|------------:|------------------:|----------:|-------:|------------:|
| A_rdkit_coordinate_only      |  19 |                 19 |          13 |                 0 |         6 |      0 |          13 |
| B_geometry_radii_single      |  19 |                 19 |           0 |                13 |         0 |      6 |          13 |
| C_mayer_connectivity_single  |  95 |                 91 |           0 |                66 |         0 |     29 |          66 |
| D_mayer_formal_order         |  95 |                 91 |           0 |                66 |         0 |     29 |          66 |
| E_hybrid_valence_constrained |  19 |                 19 |           0 |                19 |         0 |      0 |          19 |
| F_sdf_existing               |  57 |                 57 |           0 |                29 |         0 |     28 |          29 |
| G_fchk_connectivity_single   |  19 |                 19 |           0 |                13 |         0 |      6 |          13 |

Overall formula-match rate across all method attempts: 0.957. Overall sanitization success rate: 0.975. Exact reference match rate across reference-bearing attempts: 0.695. These aggregate numbers include deliberately weak baseline methods, so method-specific rows are more meaningful than the aggregate.

## Molecule-by-molecule conclusion

| molecule_id               | method                       | threshold_scheme                    | canonical_smiles   | decision_label   |   confidence | failure_reason   | notes                                                                                                  |
|:--------------------------|:-----------------------------|:------------------------------------|:-------------------|:-----------------|-------------:|:-----------------|:-------------------------------------------------------------------------------------------------------|
| CH3-B2PLYP-freq           | C_mayer_connectivity_single  | mayer_gt_0.10                       | [CH3]              | PASS_ASSUMPTION  |         0.75 |                  | Mayer threshold connectivity; all bonds single                                                         |
| CH3-B3LYP-freq            | C_mayer_connectivity_single  | mayer_gt_0.10                       | [CH3]              | PASS_ASSUMPTION  |         0.75 |                  | Mayer threshold connectivity; all bonds single                                                         |
| CH3-HF-freq               | E_hybrid_valence_constrained | mayer_rank_geometry_valence_radical | [CH3]              | PASS_ASSUMPTION  |         0.75 |                  | H attached to best heavy-atom Mayer partner; heavy-heavy by geometry/Mayer; radicals from multiplicity |
| CH3-MP2-freq              | E_hybrid_valence_constrained | mayer_rank_geometry_valence_radical | [CH3]              | PASS_ASSUMPTION  |         0.75 |                  | H attached to best heavy-atom Mayer partner; heavy-heavy by geometry/Mayer; radicals from multiplicity |
| CH3-XYG3-force            | C_mayer_connectivity_single  | mayer_gt_0.10                       | [CH3]              | PASS_ASSUMPTION  |         0.75 |                  | Mayer threshold connectivity; all bonds single                                                         |
| CH3-XYGJOS-force          | C_mayer_connectivity_single  | mayer_gt_0.10                       | [CH3]              | PASS_ASSUMPTION  |         0.75 |                  | Mayer threshold connectivity; all bonds single                                                         |
| H2O2-B2PLYP-freq          | A_rdkit_coordinate_only      | DetermineBonds                      | OO                 | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| H2O2-B3LYP-freq           | A_rdkit_coordinate_only      | DetermineBonds                      | OO                 | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| H2O2-HF-freq              | A_rdkit_coordinate_only      | DetermineBonds                      | OO                 | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| H2O2-MP2-freq             | A_rdkit_coordinate_only      | DetermineBonds                      | OO                 | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| H2O2-XYG3-force           | A_rdkit_coordinate_only      | DetermineBonds                      | OO                 | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| H2O2-XYGJOS-force         | A_rdkit_coordinate_only      | DetermineBonds                      | OO                 | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| NH3-B2PLYP-freq           | A_rdkit_coordinate_only      | DetermineBonds                      | N                  | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| NH3-B3LYP-freq            | A_rdkit_coordinate_only      | DetermineBonds                      | N                  | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| NH3-HF-freq               | A_rdkit_coordinate_only      | DetermineBonds                      | N                  | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| NH3-MP2-freq              | A_rdkit_coordinate_only      | DetermineBonds                      | N                  | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| NH3-XYG3-freq             | A_rdkit_coordinate_only      | DetermineBonds                      | N                  | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| NH3-XYGJOS-freq           | A_rdkit_coordinate_only      | DetermineBonds                      | N                  | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |
| methane-gaussian_avogadro | A_rdkit_coordinate_only      | DetermineBonds                      | C                  | PASS_FULL        |         0.95 |                  | RDKit DetermineBonds from XYZ coordinates                                                              |

## Comparison of methods

- RDKit coordinate-only is reliable for the closed-shell methane/NH3/H2O2 examples where coordinates are chemically normal. It fails or becomes incomplete for CH3 because the coordinates in these examples place some H atoms far from carbon.
- Geometry covalent-radii recovery is useful as a baseline but fails CH3 for the same coordinate reason.
- Mayer threshold connectivity is sensitive to threshold and method. For CH3, `Mayer > 0.30` recovers only 2 or 3 C-H pairs depending on electronic method; `Mayer > 0.10` can recover more pairs in some cases but is not a general formal-bond rule.
- Mayer formal-order bins produce no double/triple evidence in this dataset because all relevant Mayer values are below 1.30. This cannot validate formal bond-order recovery for unsaturated or aromatic molecules.
- Hybrid reconstruction can produce plausible SMILES for all simple examples, but it uses extra assumptions: H atoms attach to the best heavy-atom Mayer partner, formal orders are single, and radical electrons are placed by valence deficit.
- Existing SDF files are visualization molecules. They can produce SMILES for many cases, but the before molecule has no bonds and CH3 after/stage1 can miss bonds or radicals. Therefore they are not sufficient as a canonical SMILES source.

## Special cases and failure modes

- CH3 radical: multiplicity identifies one unpaired electron, but the FChk/recovered bond table does not identify the radical atom. The hybrid method places it on carbon by valence deficit; that is chemically plausible but an extra assumption.
- Weak interactions: H2O2 has an O-O Mayer value near the weak/single boundary in some methods while O-H is stronger. A Mayer threshold can include the correct O-O bond here, but that does not prove a universal threshold.
- Aromatic and ionic systems: none are present in the 19 examples, so aromaticity and formal charge assignment are not validated.
- Stereochemistry: 3D coordinates exist, but no code currently assigns chiral or E/Z SMILES labels.

## Cases where recovery is objectively possible

Closed-shell small molecules with only single bonds and normal geometry: methane, NH3, and H2O2 are recoverable by coordinate perception or by hybrid electronic/geometry methods.

## Cases where recovery is only partially possible

Radicals such as CH3 are partial from Mayer/geometry alone because radical location and one or more C-H connections are not uniquely recovered at fixed Mayer thresholds. They become plausible only with valence/radical assumptions or direct FChk connectivity.

## Cases where recovery is not possible

The current dataset does not include aromatic, ionic, charged resonance, multiple-bond, stereochemical, salt, metal, or unusual-valence cases. For those classes, this analysis cannot claim recovery; the required formal information is absent from the current outputs.

## What extra information would be needed for perfect SMILES recovery

Direct connectivity, formal bond orders, atom-level formal charges, radical locations or spin populations, stereochemistry, aromaticity/Kekule assignment, and reference identity when multiple Lewis structures are compatible with the same formula and density-derived connectivity.

## Final verdict

1. Can SMILES be recovered from the current FChk-derived data?

   * partially

2. Can SMILES be recovered perfectly for all molecules?

   * no

3. For which molecule classes is recovery reliable?

   * small closed-shell molecules with explicit hydrogens, ordinary valence, single bonds, and chemically normal geometry
   * molecules where direct FChk connectivity exists and all formal bonds are known or safely assumed single

4. For which molecule classes is recovery unreliable?

   * radicals without atom-level radical information
   * molecules with bad or idealized coordinates that break distance perception
   * multiple-bond, aromatic, ionic/resonance, stereochemical, disconnected salt, metal, or unusual-valence molecules not represented in this validation set

5. Is Mayer bond order alone sufficient to determine formal SMILES bond order?

   * no. Evidence: CH3 C-H Mayer values are method-dependent and fall between about 0.09 and 0.50, so common thresholds miss formal C-H bonds; no tested molecule has Mayer values that validate double/triple/aromatic formal order assignment.

6. Are the current SDF outputs sufficient for canonical SMILES generation?

   * partially. They encode visualization graphs with single bonds. Some sanitize and yield correct simple SMILES, but before-views have no bonds, CH3 views can miss bonds/radicals, and no formal charge/radical/aromatic/stereo information is guaranteed.

7. What minimal extra data would make SMILES recovery more deterministic?

   * direct connectivity
   * formal bond orders
   * formal charges
   * radical locations
   * stereochemistry
   * aromaticity or Kekule assignment
   * reference molecule identity, if needed
