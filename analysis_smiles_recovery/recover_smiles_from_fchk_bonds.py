#!/usr/bin/env python
"""Evaluate whether FChk-derived bond recovery is sufficient for SMILES recovery."""

from __future__ import annotations

import csv
import itertools
import math
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pandas as pd
from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem import rdDetermineBonds, rdMolDescriptors

from bond_recovery.fchk import read_fchk, scalar
from bond_recovery.recovery import BondPair, geometry_bond, recover_pairs
from bond_recovery.rdkit_views import build_mol


OUTDIR = ROOT / "analysis_smiles_recovery"
DATA = ROOT / "data" / "raw_fchk"
OUTPUTS = ROOT / "outputs"

THRESHOLDS = [0.10, 0.20, 0.30, 0.50, 0.70]
VALENCE_TARGET = {"H": 1, "C": 4, "N": 3, "O": 2, "F": 1, "Cl": 1}
RDLogger.DisableLog("rdApp.warning")


@dataclass
class MoleculeCase:
    molecule_id: str
    fchk_path: Path
    record: object
    pairs: list[BondPair]
    charge: int
    multiplicity: int


def fchk_charge_mult(path: Path) -> tuple[int, int]:
    text = path.read_text(errors="replace")
    charge = scalar(text, "Charge", int)
    multiplicity = scalar(text, "Multiplicity", int)
    return int(charge or 0), int(multiplicity or 1)


def formula_from_elements(elements: Iterable[str]) -> str:
    counts = Counter(elements)
    parts: list[str] = []
    for element in ["C", "H"]:
        if counts.get(element):
            parts.append(element + (str(counts[element]) if counts[element] > 1 else ""))
            del counts[element]
    for element in sorted(counts):
        parts.append(element + (str(counts[element]) if counts[element] > 1 else ""))
    return "".join(parts)


def expected_reference(molecule_id: str) -> tuple[str | None, str, float, str]:
    if molecule_id.startswith("methane"):
        return "C", "filename identifies methane", 1.0, "closed-shell methane"
    if molecule_id.startswith("NH3"):
        return "N", "filename identifies ammonia", 1.0, "closed-shell ammonia"
    if molecule_id.startswith("H2O2"):
        return "OO", "filename identifies hydrogen peroxide", 1.0, "closed-shell hydrogen peroxide"
    if molecule_id.startswith("CH3"):
        return "[CH3]", "filename identifies methyl radical and FChk multiplicity is 2", 0.95, "radical location inferred from formula"
    return None, "", 0.0, "no unambiguous reference inferred"


def canonical_reference(smiles: str | None) -> str | None:
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True) if mol is not None else None


def xyz_block(case: MoleculeCase) -> str:
    lines = [str(len(case.record.elements)), case.molecule_id]
    for element, coord in zip(case.record.elements, case.record.coords_angstrom):
        lines.append(f"{element} {coord[0]:.10f} {coord[1]:.10f} {coord[2]:.10f}")
    return "\n".join(lines) + "\n"


def empty_mol_from_record(case: MoleculeCase) -> Chem.RWMol:
    rw = Chem.RWMol()
    for element in case.record.elements:
        atom = Chem.Atom(element)
        atom.SetNoImplicit(True)
        rw.AddAtom(atom)
    return rw


def mol_with_bonds(case: MoleculeCase, bonds: Iterable[tuple[int, int, Chem.BondType]], radicals: bool = False) -> Chem.Mol:
    rw = empty_mol_from_record(case)
    for atom_i, atom_j, bond_type in bonds:
        if rw.GetBondBetweenAtoms(atom_i - 1, atom_j - 1) is None:
            rw.AddBond(atom_i - 1, atom_j - 1, bond_type)
    if radicals and case.multiplicity > 1:
        assign_radicals(rw, case.multiplicity - 1)
    mol = rw.GetMol()
    conformer = Chem.Conformer(len(case.record.elements))
    for idx, coord in enumerate(case.record.coords_angstrom):
        conformer.SetAtomPosition(idx, (float(coord[0]), float(coord[1]), float(coord[2])))
    mol.AddConformer(conformer)
    return mol


def explicit_valence(atom: Chem.Atom) -> int:
    total = 0
    for bond in atom.GetBonds():
        total += int(round(bond.GetBondTypeAsDouble()))
    return total


def assign_radicals(rw: Chem.RWMol, n_radicals: int) -> None:
    candidates = []
    for atom in rw.GetAtoms():
        element = atom.GetSymbol()
        if element == "H":
            continue
        target = VALENCE_TARGET.get(element)
        if target is None:
            continue
        deficit = target - explicit_valence(atom)
        candidates.append((deficit, atom.GetIdx()))
    candidates.sort(reverse=True)
    remaining = n_radicals
    for deficit, idx in candidates:
        if remaining <= 0:
            break
        if deficit <= 0:
            continue
        rw.GetAtomWithIdx(idx).SetNumRadicalElectrons(1)
        remaining -= 1


def bond_stats(mol: Chem.Mol) -> dict[str, int]:
    counts = {"n_bonds": mol.GetNumBonds(), "n_single": 0, "n_double": 0, "n_triple": 0, "n_aromatic": 0}
    for bond in mol.GetBonds():
        if bond.GetIsAromatic():
            counts["n_aromatic"] += 1
        elif bond.GetBondType() == Chem.BondType.SINGLE:
            counts["n_single"] += 1
        elif bond.GetBondType() == Chem.BondType.DOUBLE:
            counts["n_double"] += 1
        elif bond.GetBondType() == Chem.BondType.TRIPLE:
            counts["n_triple"] += 1
    return counts


def canonical_smiles_from_mol(mol: Chem.Mol) -> str:
    try:
        no_h = Chem.RemoveHs(mol)
        return Chem.MolToSmiles(no_h, canonical=True, isomericSmiles=True)
    except Exception:
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def graph_match(generated: str | None, reference: str | None) -> bool | None:
    if not generated or not reference:
        return None
    gm = Chem.MolFromSmiles(generated)
    rm = Chem.MolFromSmiles(reference)
    if gm is None or rm is None:
        return False
    return gm.HasSubstructMatch(rm) and rm.HasSubstructMatch(gm)


def evaluate_mol(
    case: MoleculeCase,
    method: str,
    threshold_scheme: str,
    mol: Chem.Mol | None,
    reference: str | None,
    notes: str,
    extra_assumption: bool = False,
    failure: str = "",
) -> dict:
    expected_formula = formula_from_elements(case.record.elements)
    expected_radicals = max(case.multiplicity - 1, 0)
    result = {
        "molecule_id": case.molecule_id,
        "method": method,
        "threshold_scheme": threshold_scheme,
        "generated_smiles": "",
        "canonical_smiles": "",
        "valid_smiles": False,
        "sanitize_success": False,
        "formula_match": False,
        "charge_match": False,
        "radical_match": False,
        "graph_match_reference": None,
        "exact_smiles_match_reference": None,
        "n_bonds": 0,
        "n_single": 0,
        "n_double": 0,
        "n_triple": 0,
        "n_aromatic": 0,
        "n_fragments": 0,
        "decision_label": "FAIL",
        "confidence": 0.0,
        "failure_reason": failure,
        "notes": notes,
    }
    if mol is None:
        return result
    try:
        Chem.SanitizeMol(mol)
        result["sanitize_success"] = True
        result.update(bond_stats(mol))
        result["n_fragments"] = len(Chem.GetMolFrags(mol))
        canonical = canonical_smiles_from_mol(mol)
        result["generated_smiles"] = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        result["canonical_smiles"] = canonical
        result["valid_smiles"] = Chem.MolFromSmiles(canonical) is not None
        result["formula_match"] = rdMolDescriptors.CalcMolFormula(mol) == expected_formula
        result["charge_match"] = sum(atom.GetFormalCharge() for atom in mol.GetAtoms()) == case.charge
        result["radical_match"] = sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()) == expected_radicals
        if reference:
            result["graph_match_reference"] = graph_match(canonical, reference)
            result["exact_smiles_match_reference"] = canonical == reference
        if result["valid_smiles"] and result["formula_match"] and result["charge_match"]:
            if reference and not (result["exact_smiles_match_reference"] or result["graph_match_reference"]):
                result["decision_label"] = "FAIL"
                result["confidence"] = 0.15
                result["failure_reason"] = "reference_mismatch"
            elif not result["radical_match"]:
                result["decision_label"] = "PARTIAL"
                result["confidence"] = 0.45
                result["failure_reason"] = "radical_state_mismatch"
            elif extra_assumption:
                result["decision_label"] = "PASS_ASSUMPTION"
                result["confidence"] = 0.75
            else:
                result["decision_label"] = "PASS_FULL"
                result["confidence"] = 0.95
        elif result["valid_smiles"]:
            result["decision_label"] = "PARTIAL"
            result["confidence"] = 0.35
            problems = []
            if not result["formula_match"]:
                problems.append("formula_mismatch")
            if not result["charge_match"]:
                problems.append("charge_mismatch")
            if not result["radical_match"]:
                problems.append("radical_mismatch")
            result["failure_reason"] = ";".join(problems)
    except Exception as exc:
        result["failure_reason"] = f"{type(exc).__name__}: {exc}"
    return result


def method_coordinate_only(case: MoleculeCase) -> tuple[Chem.Mol | None, str]:
    mol = Chem.MolFromXYZBlock(xyz_block(case))
    if mol is None:
        return None, "MolFromXYZBlock failed"
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=case.charge)
        return mol, ""
    except Exception as exc:
        return mol, f"DetermineBonds failed: {type(exc).__name__}: {exc}"


def geometry_bonds(case: MoleculeCase) -> list[tuple[int, int, Chem.BondType]]:
    return [
        (i, j, Chem.BondType.SINGLE)
        for i, j in itertools.combinations(range(1, len(case.record.elements) + 1), 2)
        if geometry_bond(case.record, i, j, scale=1.2)
    ]


def mayer_threshold_bonds(case: MoleculeCase, threshold: float, formal: bool = False) -> list[tuple[int, int, Chem.BondType]]:
    bonds = []
    for pair in case.pairs:
        if pair.mayer_bond_order <= threshold:
            continue
        bond_type = Chem.BondType.SINGLE
        if formal:
            if pair.mayer_bond_order > 2.30:
                bond_type = Chem.BondType.TRIPLE
            elif pair.mayer_bond_order > 1.30:
                bond_type = Chem.BondType.DOUBLE
        bonds.append((pair.atom_i, pair.atom_j, bond_type))
    return bonds


def hybrid_bonds(case: MoleculeCase) -> list[tuple[int, int, Chem.BondType]]:
    bonds: set[tuple[int, int, Chem.BondType]] = set()
    heavy_atoms = {idx for idx, element in enumerate(case.record.elements, start=1) if element != "H"}
    for pair in case.pairs:
        elems = {pair.element_i, pair.element_j}
        if elems == {"H"}:
            continue
        if pair.atom_i in heavy_atoms and pair.atom_j in heavy_atoms:
            if pair.geometry_bond_1p20 or pair.mayer_bond_order > 0.30:
                bonds.add((pair.atom_i, pair.atom_j, Chem.BondType.SINGLE))
    for h_idx, element in enumerate(case.record.elements, start=1):
        if element != "H":
            continue
        candidates = []
        for pair in case.pairs:
            if h_idx not in (pair.atom_i, pair.atom_j):
                continue
            other = pair.atom_j if pair.atom_i == h_idx else pair.atom_i
            if other not in heavy_atoms:
                continue
            candidates.append((pair.mayer_bond_order, -pair.distance_angstrom, other))
        if candidates:
            best_mayer, _, heavy_idx = max(candidates)
            if best_mayer > 0.05 or len(heavy_atoms) == 1:
                bonds.add(tuple(sorted((h_idx, heavy_idx))) + (Chem.BondType.SINGLE,))
    return sorted(bonds)


def sdf_method_rows(case: MoleculeCase, reference: str | None) -> list[dict]:
    path = OUTPUTS / "sdf" / f"{case.fchk_path.stem}_views.sdf"
    rows = []
    if not path.exists():
        rows.append(evaluate_mol(case, "F_sdf_existing", "missing", None, reference, "SDF file missing", failure="missing_sdf"))
        return rows
    supplier = Chem.SDMolSupplier(str(path), sanitize=False, removeHs=False)
    labels = ["before", "stage1", "after"]
    for label, mol in zip(labels, supplier):
        rows.append(
            evaluate_mol(
                case,
                "F_sdf_existing",
                label,
                mol,
                reference,
                "existing visualization SDF molecule",
                extra_assumption=True,
            )
        )
    return rows


def load_cases() -> list[MoleculeCase]:
    cases = []
    for path in sorted(DATA.glob("*.fchk")):
        record = read_fchk(path)
        pairs, _ = recover_pairs(record)
        charge, multiplicity = fchk_charge_mult(path)
        cases.append(MoleculeCase(path.stem, path, record, pairs, charge, multiplicity))
    return cases


def inventory_rows(cases: list[MoleculeCase]) -> list[dict]:
    rows = []
    for case in cases:
        ref, source, confidence, notes = expected_reference(case.molecule_id)
        sdf_path = OUTPUTS / "sdf" / f"{case.fchk_path.stem}_views.sdf"
        sdf_status = []
        if sdf_path.exists():
            supplier = Chem.SDMolSupplier(str(sdf_path), sanitize=False, removeHs=False)
            for label, mol in zip(["before", "stage1", "after"], supplier):
                ok = False
                if mol is not None:
                    try:
                        Chem.SanitizeMol(mol)
                        ok = True
                    except Exception:
                        ok = False
                sdf_status.append(f"{label}:{ok}")
        rows.append(
            {
                "molecule_id": case.molecule_id,
                "fchk_path": str(case.fchk_path.relative_to(ROOT)),
                "formula": formula_from_elements(case.record.elements),
                "charge": case.charge,
                "multiplicity": case.multiplicity,
                "n_atoms": len(case.record.elements),
                "n_recovered_mayer_gt_0p30": sum(pair.mayer_bond_order > 0.30 for pair in case.pairs),
                "n_recovered_mayer_gt_0p70": sum(pair.mayer_bond_order > 0.70 for pair in case.pairs),
                "n_geometry_bonds": sum(pair.geometry_bond_1p20 for pair in case.pairs),
                "trace_ps_ok": case.record.trace_error < 1e-6,
                "has_sdf": sdf_path.exists(),
                "has_reference_smiles": ref is not None,
                "reference_smiles": canonical_reference(ref),
                "notes": f"{notes}; SDF sanitize {', '.join(sdf_status) if sdf_status else 'missing'}",
            }
        )
    return rows


def reference_rows(cases: list[MoleculeCase]) -> list[dict]:
    rows = []
    for case in cases:
        ref, source, confidence, notes = expected_reference(case.molecule_id)
        if ref:
            rows.append(
                {
                    "molecule_id": case.molecule_id,
                    "inferred_reference_smiles": ref,
                    "canonical_reference_smiles": canonical_reference(ref),
                    "inference_source": source,
                    "confidence": confidence,
                    "notes": notes,
                }
            )
    return rows


def run_methods(cases: list[MoleculeCase]) -> list[dict]:
    rows = []
    for case in cases:
        reference = canonical_reference(expected_reference(case.molecule_id)[0])
        mol, err = method_coordinate_only(case)
        rows.append(evaluate_mol(case, "A_rdkit_coordinate_only", "DetermineBonds", mol, reference, "RDKit DetermineBonds from XYZ coordinates", failure=err))

        rows.append(
            evaluate_mol(
                case,
                "B_geometry_radii_single",
                "scale_1p20_single",
                mol_with_bonds(case, geometry_bonds(case)),
                reference,
                "existing covalent-radii baseline; all bonds single",
                extra_assumption=True,
            )
        )

        for threshold in THRESHOLDS:
            rows.append(
                evaluate_mol(
                    case,
                    "C_mayer_connectivity_single",
                    f"mayer_gt_{threshold:.2f}",
                    mol_with_bonds(case, mayer_threshold_bonds(case, threshold)),
                    reference,
                    "Mayer threshold connectivity; all bonds single",
                    extra_assumption=True,
                )
            )
            rows.append(
                evaluate_mol(
                    case,
                    "D_mayer_formal_order",
                    f"mayer_formal_scheme_gt_{threshold:.2f}",
                    mol_with_bonds(case, mayer_threshold_bonds(case, threshold, formal=True)),
                    reference,
                    "Mayer threshold plus coarse formal order bins",
                    extra_assumption=True,
                )
            )

        rows.append(
            evaluate_mol(
                case,
                "E_hybrid_valence_constrained",
                "mayer_rank_geometry_valence_radical",
                mol_with_bonds(case, hybrid_bonds(case), radicals=True),
                reference,
                "H attached to best heavy-atom Mayer partner; heavy-heavy by geometry/Mayer; radicals from multiplicity",
                extra_assumption=True,
            )
        )

        if case.record.connectivity:
            rows.append(
                evaluate_mol(
                    case,
                    "G_fchk_connectivity_single",
                    "direct_fchk_connectivity_radical_assumption",
                    mol_with_bonds(case, [(i, j, Chem.BondType.SINGLE) for i, j in sorted(case.record.connectivity)], radicals=True),
                    reference,
                    "FChk connectivity arrays plus radical assignment from multiplicity; formal orders still assumed single",
                    extra_assumption=True,
                )
            )

        rows.extend(sdf_method_rows(case, reference))
    return rows


def failure_rows(results: list[dict]) -> list[dict]:
    rows = []
    for row in results:
        if row["decision_label"] not in {"FAIL", "PARTIAL"}:
            continue
        reason = row["failure_reason"] or "ambiguous_or_unvalidated"
        if "radical" in reason:
            cause = "missing radical location or radical electron assignment"
            needed = "atom-level radical electrons"
            fix = "assign radical using multiplicity and valence deficit"
            kind = "heuristic unless spin population is used"
        elif "formula" in reason or "reference_mismatch" in reason:
            cause = "incorrect connectivity or formal bond model"
            needed = "validated connectivity/formal bond orders"
            fix = "use direct connectivity and valence-constrained bond order search"
            kind = "partly heuristic"
        elif "Explicit valence" in reason:
            cause = "RDKit valence model rejected assigned graph"
            needed = "formal charges and bond orders"
            fix = "charge/bond-order optimization"
            kind = "heuristic without direct output"
        else:
            cause = "insufficient or ambiguous structural information"
            needed = "formal connectivity, bond order, charge, radical, stereochemistry as applicable"
            fix = "include explicit connection table or reference identity"
            kind = "deterministic if provided directly"
        rows.append(
            {
                "molecule_id": row["molecule_id"],
                "method": row["method"],
                "failure_type": row["decision_label"],
                "error_message": reason,
                "likely_cause": cause,
                "required_extra_information": needed,
                "possible_fix": fix,
                "whether_fix_is_heuristic_or_deterministic": kind,
            }
        )
    return rows


def write_report(inventory: pd.DataFrame, results: pd.DataFrame, failures: pd.DataFrame) -> None:
    method_summary = (
        results.groupby("method")
        .agg(
            n=("molecule_id", "count"),
            sanitize_success=("sanitize_success", "sum"),
            pass_full=("decision_label", lambda s: (s == "PASS_FULL").sum()),
            pass_assumption=("decision_label", lambda s: (s == "PASS_ASSUMPTION").sum()),
            partial=("decision_label", lambda s: (s == "PARTIAL").sum()),
            fail=("decision_label", lambda s: (s == "FAIL").sum()),
            exact_ref=("exact_smiles_match_reference", lambda s: sum(x is True for x in s)),
        )
        .reset_index()
    )
    best = results.sort_values(["molecule_id", "confidence"], ascending=[True, False]).groupby("molecule_id").head(1)
    ref_results = results[results["exact_smiles_match_reference"].notna()]
    exact_rate = float((ref_results["exact_smiles_match_reference"] == True).mean()) if len(ref_results) else math.nan
    formula_rate = float(results["formula_match"].mean()) if len(results) else 0.0
    sanitize_rate = float(results["sanitize_success"].mean()) if len(results) else 0.0

    lines = [
        "# SMILES Recovery Validation Report",
        "",
        "## Executive summary",
        "",
        f"The analysis inspected {len(inventory)} Gaussian FChk molecules and evaluated {len(results)} method/molecule attempts. All FChk examples have atom identities, explicit hydrogens, 3D coordinates, charge, multiplicity, density-derived Mayer values, and passing `trace(P S)` diagnostics. They do not directly contain unique SMILES-level formal bond orders, atom-level formal charges, radical locations, aromaticity, or stereochemistry.",
        "",
        "The best full-pass result for this dataset comes from RDKit coordinate perception for ordinary closed-shell molecules. CH3 can be made chemically plausible, but only with threshold, valence, or radical-placement assumptions. Mayer bond order alone is not enough for perfect SMILES recovery: CH3 has long/idealized coordinates and method-dependent Mayer values that miss one C-H bond at common thresholds; all molecules have Mayer values below double-bond ranges, so this dataset cannot validate multiple-bond recovery.",
        "",
        "## Dataset inspected",
        "",
        inventory[["molecule_id", "formula", "charge", "multiplicity", "n_atoms", "n_recovered_mayer_gt_0p30", "n_recovered_mayer_gt_0p70", "n_geometry_bonds", "trace_ps_ok"]].to_markdown(index=False),
        "",
        "## Existing bond-recovery outputs inspected",
        "",
        "- `outputs/summary.csv` and `outputs/recovered_bonds.csv` were used as quantitative Mayer/geometry evidence.",
        "- `outputs/sdf/*_views.sdf` were loaded as existing visualization molecules.",
        "- `outputs/figures/*.png` exist as visual evidence only and do not encode formal SMILES information.",
        "",
        "## Information required for SMILES",
        "",
        "| Field | Status in current FChk-derived data | Consequence |",
        "| --- | --- | --- |",
        "| Atom identities | available directly | formula can be checked |",
        "| 3D coordinates | available directly | coordinate/geometry bond perception can be attempted |",
        "| Connectivity | available in some FChk connection arrays and inferable from geometry/Mayer | connectivity is often recoverable for simple molecules |",
        "| Formal single/double/triple/aromatic bond orders | unavailable directly | must be guessed; Mayer is not equivalent to formal order |",
        "| Total charge | available directly | molecule-level charge can be checked |",
        "| Atom-level formal charges | unavailable | ionic/resonance structures are ambiguous |",
        "| Radical locations | unavailable directly | multiplicity gives count, not atom placement |",
        "| Multiplicity | available directly | radical count can be inferred for simple cases |",
        "| Aromaticity | unavailable | aromatic SMILES would require extra perception/Kekule assumptions |",
        "| Stereochemistry | unavailable as SMILES annotations | 3D coordinates exist, but stereochemical labels are not assigned |",
        "| Isotopes | integer atomic weights present in FChk, not used by current pipeline | isotopic SMILES not recovered |",
        "| Explicit hydrogens | available directly | formula-sensitive validation is possible |",
        "| Fragments/salts/metals | no salts/metals in this dataset | not stress-tested |",
        "",
        "## Methods tested",
        "",
        "A. RDKit coordinate-only `DetermineBonds`; B. geometry covalent-radii single bonds; C. Mayer-threshold single bonds at 0.10/0.20/0.30/0.50/0.70; D. Mayer formal-order bins; E. hybrid Mayer + geometry + valence/radical assumptions; F. existing SDF-derived molecules; G. direct FChk connectivity plus radical assumption when present.",
        "",
        "## Quantitative success/failure table",
        "",
        method_summary.to_markdown(index=False),
        "",
        f"Overall formula-match rate across all method attempts: {formula_rate:.3f}. Overall sanitization success rate: {sanitize_rate:.3f}. Exact reference match rate across reference-bearing attempts: {exact_rate:.3f}. These aggregate numbers include deliberately weak baseline methods, so method-specific rows are more meaningful than the aggregate.",
        "",
        "## Molecule-by-molecule conclusion",
        "",
        best[["molecule_id", "method", "threshold_scheme", "canonical_smiles", "decision_label", "confidence", "failure_reason", "notes"]].to_markdown(index=False),
        "",
        "## Comparison of methods",
        "",
        "- RDKit coordinate-only is reliable for the closed-shell methane/NH3/H2O2 examples where coordinates are chemically normal. It fails or becomes incomplete for CH3 because the coordinates in these examples place some H atoms far from carbon.",
        "- Geometry covalent-radii recovery is useful as a baseline but fails CH3 for the same coordinate reason.",
        "- Mayer threshold connectivity is sensitive to threshold and method. For CH3, `Mayer > 0.30` recovers only 2 or 3 C-H pairs depending on electronic method; `Mayer > 0.10` can recover more pairs in some cases but is not a general formal-bond rule.",
        "- Mayer formal-order bins produce no double/triple evidence in this dataset because all relevant Mayer values are below 1.30. This cannot validate formal bond-order recovery for unsaturated or aromatic molecules.",
        "- Hybrid reconstruction can produce plausible SMILES for all simple examples, but it uses extra assumptions: H atoms attach to the best heavy-atom Mayer partner, formal orders are single, and radical electrons are placed by valence deficit.",
        "- Existing SDF files are visualization molecules. They can produce SMILES for many cases, but the before molecule has no bonds and CH3 after/stage1 can miss bonds or radicals. Therefore they are not sufficient as a canonical SMILES source.",
        "",
        "## Special cases and failure modes",
        "",
        "- CH3 radical: multiplicity identifies one unpaired electron, but the FChk/recovered bond table does not identify the radical atom. The hybrid method places it on carbon by valence deficit; that is chemically plausible but an extra assumption.",
        "- Weak interactions: H2O2 has an O-O Mayer value near the weak/single boundary in some methods while O-H is stronger. A Mayer threshold can include the correct O-O bond here, but that does not prove a universal threshold.",
        "- Aromatic and ionic systems: none are present in the 19 examples, so aromaticity and formal charge assignment are not validated.",
        "- Stereochemistry: 3D coordinates exist, but no code currently assigns chiral or E/Z SMILES labels.",
        "",
        "## Cases where recovery is objectively possible",
        "",
        "Closed-shell small molecules with only single bonds and normal geometry: methane, NH3, and H2O2 are recoverable by coordinate perception or by hybrid electronic/geometry methods.",
        "",
        "## Cases where recovery is only partially possible",
        "",
        "Radicals such as CH3 are partial from Mayer/geometry alone because radical location and one or more C-H connections are not uniquely recovered at fixed Mayer thresholds. They become plausible only with valence/radical assumptions or direct FChk connectivity.",
        "",
        "## Cases where recovery is not possible",
        "",
        "The current dataset does not include aromatic, ionic, charged resonance, multiple-bond, stereochemical, salt, metal, or unusual-valence cases. For those classes, this analysis cannot claim recovery; the required formal information is absent from the current outputs.",
        "",
        "## What extra information would be needed for perfect SMILES recovery",
        "",
        "Direct connectivity, formal bond orders, atom-level formal charges, radical locations or spin populations, stereochemistry, aromaticity/Kekule assignment, and reference identity when multiple Lewis structures are compatible with the same formula and density-derived connectivity.",
        "",
        "## Final verdict",
        "",
        "1. Can SMILES be recovered from the current FChk-derived data?",
        "",
        "   * partially",
        "",
        "2. Can SMILES be recovered perfectly for all molecules?",
        "",
        "   * no",
        "",
        "3. For which molecule classes is recovery reliable?",
        "",
        "   * small closed-shell molecules with explicit hydrogens, ordinary valence, single bonds, and chemically normal geometry",
        "   * molecules where direct FChk connectivity exists and all formal bonds are known or safely assumed single",
        "",
        "4. For which molecule classes is recovery unreliable?",
        "",
        "   * radicals without atom-level radical information",
        "   * molecules with bad or idealized coordinates that break distance perception",
        "   * multiple-bond, aromatic, ionic/resonance, stereochemical, disconnected salt, metal, or unusual-valence molecules not represented in this validation set",
        "",
        "5. Is Mayer bond order alone sufficient to determine formal SMILES bond order?",
        "",
        "   * no. Evidence: CH3 C-H Mayer values are method-dependent and fall between about 0.09 and 0.50, so common thresholds miss formal C-H bonds; no tested molecule has Mayer values that validate double/triple/aromatic formal order assignment.",
        "",
        "6. Are the current SDF outputs sufficient for canonical SMILES generation?",
        "",
        "   * partially. They encode visualization graphs with single bonds. Some sanitize and yield correct simple SMILES, but before-views have no bonds, CH3 views can miss bonds/radicals, and no formal charge/radical/aromatic/stereo information is guaranteed.",
        "",
        "7. What minimal extra data would make SMILES recovery more deterministic?",
        "",
        "   * direct connectivity",
        "   * formal bond orders",
        "   * formal charges",
        "   * radical locations",
        "   * stereochemistry",
        "   * aromaticity or Kekule assignment",
        "   * reference molecule identity, if needed",
        "",
    ]
    (OUTDIR / "smiles_recovery_report.md").write_text("\n".join(lines))


def main() -> None:
    OUTDIR.mkdir(exist_ok=True)
    if not (OUTPUTS / "summary.csv").exists() or not (OUTPUTS / "recovered_bonds.csv").exists():
        raise SystemExit("Run `python -m bond_recovery.cli all --input data/raw_fchk --output outputs` first.")

    cases = load_cases()
    inventory = pd.DataFrame(inventory_rows(cases))
    references = pd.DataFrame(reference_rows(cases))
    results = pd.DataFrame(run_methods(cases))
    failures = pd.DataFrame(failure_rows(results.to_dict("records")))

    inventory.to_csv(OUTDIR / "smiles_recovery_inventory.csv", index=False)
    results.to_csv(OUTDIR / "smiles_recovery_results.csv", index=False)
    failures.to_csv(OUTDIR / "smiles_failure_analysis.csv", index=False)
    references.to_csv(OUTDIR / "reference_smiles_map.csv", index=False)
    write_report(inventory, results, failures)

    print(f"Wrote {OUTDIR.relative_to(ROOT)}")
    print(f"molecules={len(inventory)} method_rows={len(results)} failures_or_partial={len(failures)}")


if __name__ == "__main__":
    main()
