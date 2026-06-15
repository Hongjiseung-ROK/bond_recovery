#!/usr/bin/env python
"""Expanded, data-driven search for a better SMILES-recovery method from FChk data.

This builds on analysis_deep_smiles_recovery/ but goes wider:
  * full molecule- and atom-pair feature tables
  * diagnosis of the existing SDF outputs
  * methods A..G including a valence + multiplicity constrained graph search (E/F)
  * element-pair Mayer calibration and a global threshold sweep
  * quantitative per-method / per-molecule verdicts

IMPORTANT physics note (see analysis_deep_smiles_recovery/deep_smiles_recovery_report.md):
the production recovery.py uses an open-shell Mayer convention that is a FACTOR OF
2 TOO SMALL. This script uses the standard total+spin form
    B_AB = sum[(D S)(D S) + (P^s S)(P^s S)]
which reduces to the restricted convention for closed-shell systems. The raw
(buggy) value is also reported in the atom-pair table for comparison.

Run:
    PYTHONPATH=src python analysis_expanded_smiles_recovery/recover_smiles_expanded.py
"""

from __future__ import annotations

import itertools
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds, rdMolDescriptors

from bond_recovery.fchk import array, read_fchk, scalar
from bond_recovery.recovery import COVALENT_RADII

RDLogger.DisableLog("rdApp.*")

DATA = ROOT / "data" / "raw_fchk"
OUTPUTS = ROOT / "outputs"
OUTDIR = ROOT / "analysis_expanded_smiles_recovery"
OUTDIR.mkdir(exist_ok=True)

VALENCE_TARGET = {"H": 1, "C": 4, "N": 3, "O": 2, "F": 1, "Cl": 1, "S": 2, "P": 3}
GEOM_SCALES = [1.10, 1.15, 1.20, 1.25, 1.30]
SWEEP_THRESHOLDS = [0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 1.00, 1.30, 2.00]
BT = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}


# --------------------------------------------------------------------------- #
# Case container + electronic quantities
# --------------------------------------------------------------------------- #
@dataclass
class Case:
    mol_id: str
    path: Path
    record: object
    charge: int
    multiplicity: int
    text: str


def load_cases():
    cases = []
    for path in sorted(DATA.glob("*.fchk")):
        text = path.read_text(errors="replace")
        cases.append(Case(
            mol_id=path.stem, path=path, record=read_fchk(path),
            charge=scalar(text, "Charge", int) or 0,
            multiplicity=scalar(text, "Multiplicity", int) or 1, text=text,
        ))
    return cases


def ao_groups(record):
    n = len(record.elements)
    return {a: [k for k, at in enumerate(record.ao_to_atom) if at == a] for a in range(1, n + 1)}


def mayer_tables(record):
    """Return (corrected_mayer, raw_mayer, mulliken_overlap_pop) dicts keyed (i,j)."""
    S, D = record.overlap, record.density_total
    DS = D @ S
    spin = record.density_spin
    SS = (spin @ S) if spin is not None else None
    ao = ao_groups(record)
    n = len(record.elements)
    corrected, raw, mull = {}, {}, {}
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            tt = sum(DS[u, v] * DS[v, u] for u in ao[i] for v in ao[j])
            if SS is not None:
                ss = sum(SS[u, v] * SS[v, u] for u in ao[i] for v in ao[j])
                Pa = 0.5 * (D + spin); Pb = 0.5 * (D - spin)
                PSa = Pa @ S; PSb = Pb @ S
                raw[(i, j)] = float(sum(PSa[u, v] * PSa[v, u] + PSb[u, v] * PSb[v, u]
                                        for u in ao[i] for v in ao[j]))
                corrected[(i, j)] = float(tt + ss)
            else:
                corrected[(i, j)] = raw[(i, j)] = float(tt)
            mull[(i, j)] = float(2.0 * sum(D[u, v] * S[u, v] for u in ao[i] for v in ao[j]))
    return corrected, raw, mull


def distance(record, i, j):
    return float(np.linalg.norm(record.coords_angstrom[i - 1] - record.coords_angstrom[j - 1]))


def cov_ratio(record, i, j):
    ei, ej = record.elements[i - 1], record.elements[j - 1]
    rsum = COVALENT_RADII.get(ei, 0.77) + COVALENT_RADII.get(ej, 0.77)
    return distance(record, i, j) / rsum


def mo_matrix(text, n_basis):
    c = array(text, "Alpha MO coefficients", float)
    if not c or len(c) != n_basis * n_basis:
        return None
    return np.asarray(c, float).reshape(n_basis, n_basis).T


def formula(elements):
    c = Counter(elements)
    parts = []
    for e in ("C", "H"):
        if c.get(e):
            parts.append(e + (str(c[e]) if c[e] > 1 else "")); del c[e]
    for e in sorted(c):
        parts.append(e + (str(c[e]) if c[e] > 1 else ""))
    return "".join(parts)


# --------------------------------------------------------------------------- #
# Reference set (only unambiguous filenames)
# --------------------------------------------------------------------------- #
REFERENCE = {"methane": "C", "NH3": "N", "H2O2": "OO", "CH3": "[CH3]", "water": "O"}


def reference_for(mol_id):
    for key, smi in REFERENCE.items():
        if mol_id.startswith(key):
            return Chem.CanonSmiles(smi)
    return None


def reference_true_bonds(case):
    """Chemically correct heavy/H connectivity for the reference species."""
    elems = case.record.elements
    heavy = [i + 1 for i, e in enumerate(elems) if e != "H"]
    hs = [i + 1 for i, e in enumerate(elems) if e == "H"]
    if len(heavy) == 1:                       # methane, NH3, CH3, water
        return {tuple(sorted((heavy[0], h))): 1 for h in hs}
    if case.mol_id.startswith("H2O2"):        # O-O + each H to nearest O
        bonds = {tuple(sorted((heavy[0], heavy[1]))): 1}
        for h in hs:
            o = min(heavy, key=lambda o: distance(case.record, o, h))
            bonds[tuple(sorted((o, h)))] = 1
        return bonds
    return None


# --------------------------------------------------------------------------- #
# Molecule construction / evaluation
# --------------------------------------------------------------------------- #
def explicit_valence(rw, idx):
    return int(round(sum(b.GetBondTypeAsDouble() for b in rw.GetAtomWithIdx(idx).GetBonds())))


def assign_radicals(rw, n_rad):
    cand = []
    for atom in rw.GetAtoms():
        e = atom.GetSymbol()
        if e == "H" or e not in VALENCE_TARGET:
            continue
        cand.append((VALENCE_TARGET[e] - explicit_valence(rw, atom.GetIdx()), atom.GetIdx()))
    cand.sort(reverse=True)
    left = n_rad
    for deficit, idx in cand:
        if left <= 0 or deficit <= 0:
            break
        rw.GetAtomWithIdx(idx).SetNumRadicalElectrons(1)
        left -= 1


def build_mol(case, bonds, radicals=False):
    rw = Chem.RWMol()
    for e in case.record.elements:
        a = Chem.Atom(e); a.SetNoImplicit(True); rw.AddAtom(a)
    for i, j, order in bonds:
        if rw.GetBondBetweenAtoms(i - 1, j - 1) is None:
            rw.AddBond(i - 1, j - 1, BT.get(int(round(order)), Chem.BondType.SINGLE))
    if radicals and case.multiplicity > 1:
        assign_radicals(rw, case.multiplicity - 1)
    return rw.GetMol()


def evaluate(case, method, mol, notes, extra_assumption, reference,
             failure="", n_candidates=1):
    exp_formula = formula(case.record.elements)
    exp_rad = max(case.multiplicity - 1, 0)
    row = {
        "molecule_id": case.mol_id, "method": method,
        "generated_smiles": "", "canonical_smiles": "", "formula": exp_formula,
        "charge": case.charge, "multiplicity": case.multiplicity,
        "valid_smiles": False, "sanitize_success": False, "formula_match": False,
        "charge_match": False, "radical_match": False,
        "graph_match_reference": None, "exact_smiles_match_reference": None,
        "n_bonds": 0, "n_single": 0, "n_double": 0, "n_triple": 0, "n_aromatic": 0,
        "n_fragments": 0, "n_valence_errors": 0, "n_candidates": n_candidates,
        "decision_label": "FAIL", "confidence": 0.0,
        "failure_reason": failure, "required_extra_assumptions": "",
        "notes": notes,
    }
    if mol is None:
        return row
    try:
        m = Chem.Mol(mol)
        Chem.SanitizeMol(m)
        row["sanitize_success"] = True
        for b in m.GetBonds():
            t = b.GetBondType()
            if b.GetIsAromatic():
                row["n_aromatic"] += 1
            elif t == Chem.BondType.SINGLE:
                row["n_single"] += 1
            elif t == Chem.BondType.DOUBLE:
                row["n_double"] += 1
            elif t == Chem.BondType.TRIPLE:
                row["n_triple"] += 1
        row["n_bonds"] = m.GetNumBonds()
        row["n_fragments"] = len(Chem.GetMolFrags(m))
        full = Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)
        row["generated_smiles"] = full
        canon = Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True, isomericSmiles=True)
        row["canonical_smiles"] = canon
        row["valid_smiles"] = Chem.MolFromSmiles(canon) is not None
        row["formula_match"] = rdMolDescriptors.CalcMolFormula(m) == exp_formula
        row["charge_match"] = sum(a.GetFormalCharge() for a in m.GetAtoms()) == case.charge
        row["radical_match"] = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()) == exp_rad
        if reference:
            gm, rm = Chem.MolFromSmiles(canon), Chem.MolFromSmiles(reference)
            row["exact_smiles_match_reference"] = canon == reference
            row["graph_match_reference"] = bool(gm and rm and gm.HasSubstructMatch(rm)
                                                and rm.HasSubstructMatch(gm))
        base_ok = row["valid_smiles"] and row["formula_match"] and row["charge_match"]
        assumptions = []
        if extra_assumption:
            assumptions.append("threshold/scheme selection")
        if case.multiplicity > 1:
            assumptions.append("radical placement by valence deficit")
        if base_ok:
            if reference and not (row["exact_smiles_match_reference"] or row["graph_match_reference"]):
                row["decision_label"], row["confidence"] = "FAIL", 0.15
                row["failure_reason"] = "reference_mismatch"
            elif not row["radical_match"]:
                row["decision_label"], row["confidence"] = "PARTIAL", 0.45
                row["failure_reason"] = "radical_state_mismatch"
            elif n_candidates > 1:
                row["decision_label"], row["confidence"] = "PASS_ASSUMPTION", 0.70
                assumptions.append("non-unique candidate set")
            elif extra_assumption or case.multiplicity > 1:
                row["decision_label"], row["confidence"] = "PASS_ASSUMPTION", 0.80
            else:
                row["decision_label"], row["confidence"] = "PASS_FULL", 0.95
        elif row["valid_smiles"]:
            probs = [n for n, ok in (("formula", row["formula_match"]),
                                     ("charge", row["charge_match"]),
                                     ("radical", row["radical_match"])) if not ok]
            row["decision_label"], row["confidence"] = "PARTIAL", 0.35
            row["failure_reason"] = ";".join(f"{p}_mismatch" for p in probs)
        row["required_extra_assumptions"] = "; ".join(assumptions)
    except Exception as exc:  # noqa: BLE001
        row["failure_reason"] = f"{type(exc).__name__}: {exc}"
        row["n_valence_errors"] = 1
    return row


# --------------------------------------------------------------------------- #
# Methods
# --------------------------------------------------------------------------- #
def method_A_rdkit(case):
    lines = [str(len(case.record.elements)), case.mol_id]
    for e, c in zip(case.record.elements, case.record.coords_angstrom):
        lines.append(f"{e} {c[0]:.10f} {c[1]:.10f} {c[2]:.10f}")
    mol = Chem.MolFromXYZBlock("\n".join(lines) + "\n")
    if mol is None:
        return None, "MolFromXYZBlock failed"
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=case.charge,
                                        allowChargedFragments=(case.multiplicity == 1))
        return mol, ""
    except Exception as exc:  # noqa: BLE001
        return None, f"DetermineBonds: {type(exc).__name__}: {exc}"


def geometry_bonds(case, scale):
    bonds = []
    n = len(case.record.elements)
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            ei, ej = case.record.elements[i - 1], case.record.elements[j - 1]
            cutoff = scale * (COVALENT_RADII.get(ei, 0.77) + COVALENT_RADII.get(ej, 0.77))
            if distance(case.record, i, j) <= cutoff:
                bonds.append((i, j, 1))
    return bonds


def mayer_threshold_bonds(mayer, thr, formal_scheme=None):
    bonds = []
    for (i, j), m in mayer.items():
        if m <= thr:
            continue
        order = 1
        if formal_scheme == "D1":
            order = 1 if m <= 1.30 else (2 if m <= 2.30 else 3)
        elif formal_scheme == "D2":
            order = 1 if m <= 1.20 else (2 if m <= 2.10 else 3)
        bonds.append((i, j, order))
    return bonds


def method_E_graph_search(case, mayer):
    """Valence + multiplicity constrained search over candidate edges.

    Candidate edges: corrected Mayer > 0.15 OR geometry bond at scale 1.30.
    Search bond order in {0,1,2,3} per edge. Hard constraints:
      * explicit valence <= element target for every atom
      * radical electrons (valence deficit) sum == multiplicity-1
    Score (to rank valid candidates): sum of Mayer over included edges
      minus 0.001*number_of_edges (parsimony tie-break).
    Returns (best_mol, n_distinct_valid_smiles, ranked_list).
    """
    n = len(case.record.elements)
    geo = {(i, j) for i, j, _ in geometry_bonds(case, 1.30)}
    edges = [k for k in mayer if mayer[k] > 0.15 or k in geo]
    if not edges:
        return None, 0, []
    tgt = {a + 1: VALENCE_TARGET.get(e, 4) for a, e in enumerate(case.record.elements)}
    want_rad = max(case.multiplicity - 1, 0)
    seen, ranked = {}, []
    for combo in itertools.product((0, 1, 2, 3), repeat=len(edges)):
        val = defaultdict(int)
        for (i, j), o in zip(edges, combo):
            if o:
                val[i] += o; val[j] += o
        if any(val[a] > tgt[a] for a in tgt):
            continue
        deficit = sum(max(tgt[a] - val[a], 0) for a in tgt
                      if case.record.elements[a - 1] != "H")
        h_unbonded = any(case.record.elements[a - 1] == "H" and val[a] == 0 for a in tgt)
        # radical electrons must equal multiplicity-1; unbonded H => stray radical H
        rad = deficit + sum(1 for a in tgt
                            if case.record.elements[a - 1] == "H" and val[a] == 0)
        if rad != want_rad:
            continue
        bonds = [(i, j, o) for (i, j), o in zip(edges, combo) if o]
        mol = build_mol(case, bonds, radicals=True)
        try:
            m = Chem.Mol(mol); Chem.SanitizeMol(m)
        except Exception:  # noqa: BLE001
            continue
        smi = Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
        score = sum(mayer[e] for e, o in zip(edges, combo) if o) - 0.001 * sum(1 for o in combo if o)
        if h_unbonded:
            score -= 5.0
        if smi not in seen or score > seen[smi][0]:
            seen[smi] = (score, bonds)
    ranked = sorted(seen.items(), key=lambda kv: kv[1][0], reverse=True)
    if not ranked:
        return None, 0, []
    best_bonds = ranked[0][1][1]
    return build_mol(case, best_bonds, radicals=True), len(ranked), ranked


# --------------------------------------------------------------------------- #
# Part 1+2: feature tables and SDF diagnosis
# --------------------------------------------------------------------------- #
def molecule_features(case, mayer):
    r = case.record
    S, P = r.overlap, r.density_total
    eig = np.linalg.eigvalsh(0.5 * (S + S.T))
    C = mo_matrix(case.text, r.n_basis)
    cond = float(np.linalg.cond(C)) if C is not None else float("nan")
    geo120 = geometry_bonds(case, 1.20)
    return {
        "molecule_id": case.mol_id, "fchk_path": str(case.path.relative_to(ROOT)),
        "atom_count": len(r.elements), "elements": " ".join(r.elements),
        "formula": formula(r.elements), "charge": case.charge,
        "multiplicity": case.multiplicity, "expected_electrons": r.n_electrons,
        "has_spin_density": r.density_spin is not None,
        "unrestricted_required": r.density_spin is not None,
        "trace_ps_passed": r.trace_error < 1e-6, "trace_ps_error": r.trace_error,
        "n_basis": r.n_basis, "n_mos": r.n_basis,
        "cond_number_C": cond,
        "max_asym_S": float(np.max(np.abs(S - S.T))),
        "min_eig_S": float(eig.min()), "max_eig_S": float(eig.max()),
        "S_positive_definite": bool(eig.min() > 0),
        "max_asym_P": float(np.max(np.abs(P - P.T))),
        "n_geometry_bonds_1p20": len(geo120),
        "n_mayer_gt_0p30": sum(1 for v in mayer.values() if v > 0.30),
        "n_mayer_gt_0p70": sum(1 for v in mayer.values() if v > 0.70),
        "max_mayer": max(mayer.values()), "median_mayer": float(np.median(list(mayer.values()))),
    }


def atom_pair_features(case, mayer, raw, mull):
    rows = []
    true_bonds = reference_true_bonds(case) or {}
    for (i, j), m in mayer.items():
        ei, ej = case.record.elements[i - 1], case.record.elements[j - 1]
        pair = "-".join(sorted((ei, ej)))
        d = distance(case.record, i, j); ratio = cov_ratio(case.record, i, j)
        is_true = (i, j) in true_bonds
        geom_any = ratio <= 1.20
        row = {
            "molecule_id": case.mol_id, "atom_i": i, "atom_j": j,
            "element_pair": pair, "distance_ang": d, "cov_ratio": ratio,
            "mayer_corrected": m, "mayer_raw_buggy": raw[(i, j)],
            "mulliken_overlap_pop": mull[(i, j)],
            "is_reference_bond": is_true,
            "geom_and_mayer_agree": bool(geom_any == (m > 0.30)),
            "weak_nonformal_interaction": bool(0.05 < m <= 0.30 and not is_true),
        }
        for s in GEOM_SCALES:
            ei2, ej2 = ei, ej
            cutoff = s * (COVALENT_RADII.get(ei2, 0.77) + COVALENT_RADII.get(ej2, 0.77))
            row[f"geom_bond_{s:.2f}"] = bool(d <= cutoff)
        for t in SWEEP_THRESHOLDS:
            row[f"mayer_gt_{t:.2f}"] = bool(m > t)
        rows.append(row)
    return rows


def sdf_diagnosis(case, reference):
    path = OUTPUTS / "sdf" / f"{case.path.stem}_views.sdf"
    rows = []
    if not path.exists():
        return [{"molecule_id": case.mol_id, "view": "all", "exists": False,
                 "classification": "invalid_for_smiles", "note": "missing SDF"}]
    supplier = Chem.SDMolSupplier(str(path), sanitize=False, removeHs=False)
    for view, mol in zip(["before", "stage1", "after"], supplier):
        rec = {"molecule_id": case.mol_id, "view": view, "exists": True,
               "loads": mol is not None, "sanitizes": False, "canonical_smiles": "",
               "formula": "", "charge": "", "n_radicals": "", "n_fragments": "",
               "classification": "invalid_for_smiles", "note": ""}
        if mol is None:
            rows.append(rec); continue
        try:
            m = Chem.Mol(mol); Chem.SanitizeMol(m)
            rec["sanitizes"] = True
            rec["canonical_smiles"] = Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
            rec["formula"] = rdMolDescriptors.CalcMolFormula(m)
            rec["charge"] = sum(a.GetFormalCharge() for a in m.GetAtoms())
            rec["n_radicals"] = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms())
            rec["n_fragments"] = len(Chem.GetMolFrags(m))
            exp_rad = max(case.multiplicity - 1, 0)
            if view == "before" or m.GetNumBonds() == 0:
                rec["classification"] = "visualization_only"
                rec["note"] = "no bonds; atoms-only view"
            elif rec["n_fragments"] > 1:
                rec["classification"] = "invalid_for_smiles"
                rec["note"] = "disconnected fragments"
            elif rec["n_radicals"] != exp_rad:
                rec["classification"] = "needs_radical_assignment"
                rec["note"] = f"radicals {rec['n_radicals']} != expected {exp_rad}"
            elif reference and rec["canonical_smiles"] == reference:
                rec["classification"] = "usable_as_smiles_input"
            else:
                rec["classification"] = "usable_as_smiles_input"
                if reference:
                    rec["note"] = "sanitizes but check vs reference"
        except Exception as exc:  # noqa: BLE001
            rec["note"] = f"{type(exc).__name__}: {exc}"
            rec["classification"] = "invalid_for_smiles"
        rows.append(rec)
    return rows


# --------------------------------------------------------------------------- #
# Part 5: element-pair calibration + threshold sweep
# --------------------------------------------------------------------------- #
def calibration(pair_rows):
    df = pd.DataFrame(pair_rows)
    # per element pair
    el_rows = []
    for pair, sub in df.groupby("element_pair"):
        tb = sub[sub.is_reference_bond]["mayer_corrected"]
        nb = sub[~sub.is_reference_bond]["mayer_corrected"]
        # best separating threshold (max balanced accuracy) for this pair
        best_t, best_score = None, -1
        for t in np.round(np.arange(0.05, 1.31, 0.05), 2):
            tp = (tb > t).sum(); fn = (tb <= t).sum()
            tn = (nb <= t).sum(); fp = (nb > t).sum()
            sens = tp / (tp + fn) if (tp + fn) else 1.0
            spec = tn / (tn + fp) if (tn + fp) else 1.0
            score = 0.5 * (sens + spec)
            if score > best_score:
                best_score, best_t = score, float(t)
        el_rows.append({
            "element_pair": pair,
            "n_reference_bonds": int(len(tb)), "n_nonbonds": int(len(nb)),
            "bond_mayer_min": float(tb.min()) if len(tb) else None,
            "bond_mayer_median": float(tb.median()) if len(tb) else None,
            "bond_mayer_max": float(tb.max()) if len(tb) else None,
            "nonbond_mayer_max": float(nb.max()) if len(nb) else None,
            "best_threshold": best_t, "best_balanced_acc": round(best_score, 3),
        })
    # mayer vs distance per pair
    mvd = df[["molecule_id", "element_pair", "atom_i", "atom_j", "distance_ang",
              "cov_ratio", "mayer_corrected", "is_reference_bond"]].copy()
    # global sweep
    sweep = []
    for t in SWEEP_THRESHOLDS:
        tp = ((df.mayer_corrected > t) & df.is_reference_bond).sum()
        fp = ((df.mayer_corrected > t) & ~df.is_reference_bond).sum()
        fn = ((df.mayer_corrected <= t) & df.is_reference_bond).sum()
        tn = ((df.mayer_corrected <= t) & ~df.is_reference_bond).sum()
        prec = tp / (tp + fp) if (tp + fp) else float("nan")
        rec = tp / (tp + fn) if (tp + fn) else float("nan")
        f1 = 2 * prec * rec / (prec + rec) if prec and rec else 0.0
        # split closed vs open shell
        op = df[df.molecule_id.str.startswith("CH3")]
        cl = df[~df.molecule_id.str.startswith("CH3")]
        rec_open = ((op.mayer_corrected > t) & op.is_reference_bond).sum() / max(op.is_reference_bond.sum(), 1)
        rec_closed = ((cl.mayer_corrected > t) & cl.is_reference_bond).sum() / max(cl.is_reference_bond.sum(), 1)
        sweep.append({"threshold": t, "tp": int(tp), "fp": int(fp), "fn": int(fn),
                      "tn": int(tn), "precision": round(prec, 3), "recall": round(rec, 3),
                      "f1": round(f1, 3), "recall_open_shell_CH3": round(rec_open, 3),
                      "recall_closed_shell": round(rec_closed, 3)})
    return pd.DataFrame(el_rows), mvd, pd.DataFrame(sweep)


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #
def run():
    cases = load_cases()
    mol_rows, pair_rows, sdf_rows, ref_rows, method_rows = [], [], [], [], []
    mayer_by_case = {}

    for case in cases:
        mayer, raw, mull = mayer_tables(case.record)
        mayer_by_case[case.mol_id] = mayer
        reference = reference_for(case.mol_id)

        mol_rows.append(molecule_features(case, mayer))
        pair_rows.extend(atom_pair_features(case, mayer, raw, mull))
        sdf_rows.extend(sdf_diagnosis(case, reference))

        if reference:
            rm = Chem.MolFromSmiles(reference)
            tb = reference_true_bonds(case) or {}
            ref_rows.append({
                "molecule_id": case.mol_id, "reference_smiles": reference,
                "formula": rdMolDescriptors.CalcMolFormula(Chem.AddHs(rm)),
                "charge": Chem.GetFormalCharge(rm),
                "radical_electrons": sum(a.GetNumRadicalElectrons() for a in rm.GetAtoms()),
                "expected_bond_count": len(tb),
                "expected_formal_orders": ";".join(str(o) for o in tb.values()),
                "inference_source": "unambiguous filename",
            })

        # Method A
        mol, err = method_A_rdkit(case)
        method_rows.append(evaluate(case, "A_rdkit_coordinate", mol,
                                    "rdDetermineBonds from XYZ", False, reference, failure=err))
        # Method B (geometry 1.20 single + radicals)
        method_rows.append(evaluate(case, "B_geometry_single",
                                    build_mol(case, geometry_bonds(case, 1.20), radicals=True),
                                    "geometry 1.20 single bonds", True, reference))
        # Method C (Mayer thresholds, single)
        for t in [0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 1.00]:
            method_rows.append(evaluate(
                case, f"C_mayer_single_t{t:.2f}",
                build_mol(case, mayer_threshold_bonds(mayer, t), radicals=True),
                f"corrected Mayer>{t} single", True, reference))
        # Method D (formal-order schemes over Mayer)
        for scheme, base_t in [("D1", 0.20), ("D2", 0.30)]:
            method_rows.append(evaluate(
                case, f"D_{scheme}_formal_order",
                build_mol(case, mayer_threshold_bonds(mayer, base_t, scheme), radicals=True),
                f"Mayer formal-order scheme {scheme}", True, reference))
        # Method E/F (valence + multiplicity constrained graph search; radical-aware)
        mol, ncand, ranked = method_E_graph_search(case, mayer)
        rowE = evaluate(case, "E_graph_search", mol,
                        "valence+multiplicity constrained search over weak+geom edges",
                        False, reference, n_candidates=max(ncand, 1))
        rowE["notes"] += f"; n_valid_distinct_smiles={ncand}"
        method_rows.append(rowE)

    # Method G (hybrid consensus) computed after per-method rows exist
    mdf = pd.DataFrame(method_rows)
    g_rows = []
    for case in cases:
        reference = reference_for(case.mol_id)
        sub = mdf[mdf.molecule_id == case.mol_id]
        votes = [r["canonical_smiles"] for _, r in sub.iterrows()
                 if r["sanitize_success"] and r["method"] in
                 {"A_rdkit_coordinate", "C_mayer_single_t0.30", "E_graph_search"}
                 and r["canonical_smiles"]]
        cnt = Counter(votes)
        winner, n = (cnt.most_common(1)[0] if cnt else ("", 0))
        if winner and (n >= 2 or (reference and winner == reference)):
            # rebuild from graph search (most reliable producer) if it matches
            mol, _, ranked = method_E_graph_search(case, mayer_by_case[case.mol_id])
            row = evaluate(case, "G_consensus", mol,
                           f"{n} independent routes agree on {winner}", True, reference)
            row["notes"] += f"; consensus={winner} votes={n}"
        else:
            row = evaluate(case, "G_consensus", None,
                           "no 2-route consensus and no reference agreement", True,
                           reference, failure="no_consensus")
        g_rows.append(row)
    mdf = pd.concat([mdf, pd.DataFrame(g_rows)], ignore_index=True)

    # calibration
    el_df, mvd_df, sweep_df = calibration(pair_rows)

    # molecule verdicts
    rank = {"PASS_FULL": 4, "PASS_ASSUMPTION": 3, "PARTIAL": 2, "FAIL": 1}
    # tie-break preference: the constraint-based graph search is the recommended
    # general method, then RDKit coordinates, then consensus.
    pref = {"E_graph_search": 0.05, "A_rdkit_coordinate": 0.03, "G_consensus": 0.01}
    verdicts, fails = [], []
    for case in cases:
        sub = mdf[mdf.molecule_id == case.mol_id].copy()
        sub["score"] = sub.decision_label.map(rank) + sub.confidence \
            + sub.method.map(lambda m: pref.get(m, 0.0))
        best = sub.sort_values("score", ascending=False).iloc[0]
        det = {"PASS_FULL": "yes", "PASS_ASSUMPTION": "near"}.get(best.decision_label, "no")
        ambig = []
        if case.multiplicity > 1:
            ambig.append("radical site (count from multiplicity only)")
        if best.decision_label in ("PARTIAL", "FAIL"):
            ambig.append(best.failure_reason or "structural ambiguity")
        verdicts.append({
            "molecule_id": case.mol_id, "formula": formula(case.record.elements),
            "charge": case.charge, "multiplicity": case.multiplicity,
            "best_method": best.method, "best_smiles": best.canonical_smiles,
            "decision_label": best.decision_label,
            "is_recovery_deterministic": det,
            "required_extra_assumptions": best.required_extra_assumptions or "none",
            "unresolved_ambiguities": "; ".join(ambig) or "none",
            "reference_smiles": reference_for(case.mol_id) or "",
        })
        for _, r in sub.iterrows():
            if r.decision_label in ("FAIL", "PARTIAL"):
                fails.append({
                    "molecule_id": case.mol_id, "method": r.method,
                    "failure_type": r.decision_label,
                    "failure_reason": r.failure_reason or "unvalidated",
                    "canonical_smiles": r.canonical_smiles,
                    "likely_cause": _cause(r.failure_reason),
                    "required_extra_information": _needed(r.failure_reason),
                    "heuristic_or_deterministic": _kind(r.failure_reason),
                })

    # write everything
    pd.DataFrame(mol_rows).to_csv(OUTDIR / "molecule_feature_table.csv", index=False)
    pd.DataFrame(pair_rows).to_csv(OUTDIR / "atom_pair_feature_table.csv", index=False)
    pd.DataFrame(sdf_rows).to_csv(OUTDIR / "current_sdf_smiles_diagnosis.csv", index=False)
    pd.DataFrame(ref_rows).to_csv(OUTDIR / "reference_smiles_table.csv", index=False)
    mdf.to_csv(OUTDIR / "method_results.csv", index=False)
    pd.DataFrame(verdicts).to_csv(OUTDIR / "molecule_verdicts.csv", index=False)
    pd.DataFrame(fails).to_csv(OUTDIR / "failure_modes.csv", index=False)
    el_df.to_csv(OUTDIR / "element_pair_thresholds.csv", index=False)
    mvd_df.to_csv(OUTDIR / "mayer_vs_distance_pairs.csv", index=False)
    sweep_df.to_csv(OUTDIR / "threshold_sweep_metrics.csv", index=False)

    # console summary
    print("molecules:", len(cases), "| method rows:", len(mdf))
    print("\nPer-method outcomes:")
    print(mdf.groupby("method").decision_label.value_counts().to_string())
    print("\nMolecule verdicts:")
    print(pd.DataFrame(verdicts)[["molecule_id", "best_method", "best_smiles",
                                  "decision_label", "is_recovery_deterministic"]].to_string(index=False))
    print("\nGlobal Mayer threshold sweep (recall split):")
    print(sweep_df[["threshold", "precision", "recall", "f1",
                    "recall_open_shell_CH3", "recall_closed_shell"]].to_string(index=False))
    print("\nElement-pair best thresholds:")
    print(el_df.to_string(index=False))
    return mdf, pd.DataFrame(verdicts)


def _cause(reason):
    reason = reason or ""
    if "radical" in reason:
        return "radical site/count not encoded in FChk density"
    if "reference_mismatch" in reason or "formula" in reason:
        return "connectivity or formal-order model wrong (often stretched/synthetic geometry)"
    if "charge" in reason:
        return "formal charge assignment ambiguous"
    if "no_consensus" in reason:
        return "independent methods disagree"
    if "Explicit valence" in reason or "Sanitize" in reason:
        return "valence model rejected the assigned graph"
    return "insufficient or ambiguous structural information"


def _needed(reason):
    reason = reason or ""
    if "radical" in reason:
        return "atom-level radical electrons / spin population"
    if "reference_mismatch" in reason or "formula" in reason:
        return "validated formal connectivity + bond orders"
    if "charge" in reason:
        return "atom-level formal charges"
    return "formal connectivity, bond orders, charge, radical, stereo as applicable"


def _kind(reason):
    reason = reason or ""
    if "no_consensus" in reason or "reference_mismatch" in reason:
        return "deterministic only if formal graph provided"
    return "heuristic without direct output"


if __name__ == "__main__":
    run()
