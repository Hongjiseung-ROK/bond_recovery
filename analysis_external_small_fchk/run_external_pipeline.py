#!/usr/bin/env python
"""External small-FChk expansion: run the (fixed) pipeline on downloaded data.

Robust per-file driver: one bad file never aborts the batch. Produces the base
recovery outputs (external_outputs/) plus the full expansion analysis CSVs
(analysis_external_small_fchk/).

Methods: A RDKit coordinate (xyz2mol), B geometry single, C Mayer thresholds,
D Mayer formal-order, E hybrid valence+multiplicity constrained graph search
(uses IBond/RBond as a candidate prior, Mayer as electronic evidence).

Run: PYTHONPATH=src python analysis_external_small_fchk/run_external_pipeline.py
"""

from __future__ import annotations

import sys
import traceback
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds, rdMolDescriptors

from bond_recovery.fchk import connectivity_orders, read_fchk, scalar
from bond_recovery.recovery import COVALENT_RADII, recover_pairs
from bond_recovery.rdkit_views import build_mol as build_view_mol, comparison_png, write_sdf

RDLogger.DisableLog("rdApp.*")

RAW = ROOT / "external_data" / "raw_fchk"
CML = ROOT / "external_data" / "raw_cml"
EXT_OUT = ROOT / "external_outputs"
OUTDIR = ROOT / "analysis_external_small_fchk"
(EXT_OUT / "sdf").mkdir(parents=True, exist_ok=True)
(EXT_OUT / "figures").mkdir(parents=True, exist_ok=True)

VAL = {"H": 1, "C": 4, "N": 3, "O": 2, "F": 1, "Cl": 1, "S": 2, "P": 3}
THRESHOLDS = [0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 1.00, 1.30, 2.00]
BT = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
SCAN_FIELDS = [
    "Number of atoms", "Atomic numbers", "Current cartesian coordinates", "Charge",
    "Multiplicity", "Number of basis functions", "Shell types", "Shell to atom map",
    "Alpha MO coefficients", "Beta MO coefficients", "Total SCF Density",
    "Spin SCF Density", "MxBond", "NBond", "IBond", "RBond",
]

REFERENCE = {
    "avogadro_methane_gaussian": "C",
    "pyxdh_H2O2_HF_freq": "OO", "pyxdh_H2O2_B3LYP_freq": "OO",
    "quickff_benzene_gaussian": "c1ccccc1", "quickff_water_gaussian": "O",
    "quickff_ethene_gaussian": "C=C", "quickff_ethanol_gaussian": "CCO",
    "quickff_ethane_gaussian": "CC", "quickff_methane_gaussian": "C",
    "quickff_ammonia_gaussian": "N", "quickff_H2_gaussian": "[H][H]",
}


def reference_for(stem):
    if stem in REFERENCE:
        return Chem.CanonSmiles(REFERENCE[stem])
    if stem.startswith("rzepa_20538194"):
        return cml_reference()
    return None


def cml_reference():
    """Build a reference canonical SMILES from the Zenodo opt.cml connectivity."""
    path = CML / "rzepa_20538194_opt.cml"
    if not path.exists():
        return None
    try:
        root = ET.fromstring(path.read_text())
        ns = root.tag.split("}")[0].strip("{") if "}" in root.tag else ""
        tag = (lambda t: f"{{{ns}}}{t}") if ns else (lambda t: t)
        ids = {}
        rw = Chem.RWMol()
        for a in root.iter(tag("atom")):
            idx = rw.AddAtom(Chem.Atom(a.get("elementType")))
            ids[a.get("id")] = idx
        for b in root.iter(tag("bond")):
            i, j = b.get("atomRefs2").split()
            order = {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE,
                     "3": Chem.BondType.TRIPLE, "A": Chem.BondType.AROMATIC}.get(
                         b.get("order"), Chem.BondType.SINGLE)
            rw.AddBond(ids[i], ids[j], order)
        m = rw.GetMol()
        Chem.SanitizeMol(m)
        return Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
    except Exception:
        return None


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
class Case:
    def __init__(self, stem, path):
        self.stem = stem
        self.path = path
        self.text = path.read_text(errors="replace")
        self.record = read_fchk(path)
        self.elements = self.record.elements
        self.charge = scalar(self.text, "Charge", int) or 0
        self.multiplicity = scalar(self.text, "Multiplicity", int) or 1
        pairs, summary = recover_pairs(self.record)
        self.pairs = pairs
        self.summary = summary
        self.mayer = {(p.atom_i, p.atom_j): p.mayer_bond_order for p in pairs}
        self.dist = {(p.atom_i, p.atom_j): p.distance_angstrom for p in pairs}
        self.mull = {(p.atom_i, p.atom_j): p.mulliken_overlap_population for p in pairs}
        self.geom = {(p.atom_i, p.atom_j) for p in pairs if p.geometry_bond_1p20}
        self.ibond = connectivity_orders(self.text, len(self.elements))
        self.reference = reference_for(stem)


def geom_set_scale(case, scale):
    out = set()
    n = len(case.elements)
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            ei, ej = case.elements[i - 1], case.elements[j - 1]
            cutoff = scale * (COVALENT_RADII.get(ei, 0.77) + COVALENT_RADII.get(ej, 0.77))
            if case.dist.get((i, j), case.dist.get((j, i), 9e9)) <= cutoff:
                out.add((i, j))
    return out


# --------------------------------------------------------------------------- #
# molecule construction / evaluation
# --------------------------------------------------------------------------- #
def explicit_valence(rw, idx):
    return int(round(sum(b.GetBondTypeAsDouble() for b in rw.GetAtomWithIdx(idx).GetBonds())))


def assign_radicals(rw, n_rad):
    cand = []
    for atom in rw.GetAtoms():
        e = atom.GetSymbol()
        if e == "H" or e not in VAL:
            continue
        cand.append((VAL[e] - explicit_valence(rw, atom.GetIdx()), atom.GetIdx()))
    cand.sort(reverse=True)
    left = n_rad
    for deficit, idx in cand:
        if left <= 0 or deficit <= 0:
            break
        rw.GetAtomWithIdx(idx).SetNumRadicalElectrons(1)
        left -= 1


def build_mol(case, bonds, radicals=False, aromatic_flag=False):
    rw = Chem.RWMol()
    for e in case.elements:
        a = Chem.Atom(e); a.SetNoImplicit(True); rw.AddAtom(a)
    for i, j, order in bonds:
        if rw.GetBondBetweenAtoms(i - 1, j - 1) is not None:
            continue
        if aromatic_flag and abs(order - 1.5) < 1e-6:
            rw.AddBond(i - 1, j - 1, Chem.BondType.AROMATIC)
            rw.GetAtomWithIdx(i - 1).SetIsAromatic(True)
            rw.GetAtomWithIdx(j - 1).SetIsAromatic(True)
        else:
            rw.AddBond(i - 1, j - 1, BT.get(int(round(order)), Chem.BondType.SINGLE))
    if radicals and case.multiplicity > 1:
        assign_radicals(rw, case.multiplicity - 1)
    return rw.GetMol()


def evaluate(case, method, mol, notes, extra_assumption, failure="", n_candidates=1):
    exp_formula = formula(case.elements)
    exp_rad = max(case.multiplicity - 1, 0)
    ref = case.reference
    row = {
        "molecule_id": case.stem, "method": method, "generated_smiles": "",
        "canonical_smiles": "", "formula": exp_formula, "charge": case.charge,
        "multiplicity": case.multiplicity, "valid_smiles": False, "sanitize_success": False,
        "formula_match": False, "charge_match": False, "radical_match": False,
        "graph_match_reference": None, "exact_smiles_match_reference": None,
        "n_bonds": 0, "n_single": 0, "n_double": 0, "n_triple": 0, "n_aromatic": 0,
        "n_fragments": 0, "n_candidates": n_candidates, "decision_label": "FAIL",
        "confidence": 0.0, "failure_reason": failure, "required_extra_assumptions": "",
        "notes": notes,
    }
    if mol is None:
        return row
    try:
        m = Chem.Mol(mol); Chem.SanitizeMol(m)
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
        row["generated_smiles"] = Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)
        canon = Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True, isomericSmiles=True)
        row["canonical_smiles"] = canon
        row["valid_smiles"] = Chem.MolFromSmiles(canon) is not None
        row["formula_match"] = rdMolDescriptors.CalcMolFormula(m) == exp_formula
        row["charge_match"] = sum(a.GetFormalCharge() for a in m.GetAtoms()) == case.charge
        row["radical_match"] = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()) == exp_rad
        if ref:
            gm, rm = Chem.MolFromSmiles(canon), Chem.MolFromSmiles(ref)
            row["exact_smiles_match_reference"] = canon == ref
            row["graph_match_reference"] = bool(gm and rm and gm.HasSubstructMatch(rm)
                                                and rm.HasSubstructMatch(gm))
        assumptions = []
        if extra_assumption:
            assumptions.append("threshold/scheme selection")
        if case.multiplicity > 1:
            assumptions.append("radical placement")
        base_ok = row["valid_smiles"] and row["formula_match"] and row["charge_match"]
        if base_ok:
            if ref and not (row["exact_smiles_match_reference"] or row["graph_match_reference"]):
                row["decision_label"], row["confidence"] = "FAIL", 0.15
                row["failure_reason"] = "reference_mismatch"
            elif not row["radical_match"]:
                row["decision_label"], row["confidence"] = "PARTIAL", 0.45
                row["failure_reason"] = "radical_state_mismatch"
            elif n_candidates and n_candidates > 1:
                row["decision_label"], row["confidence"] = "PARTIAL", 0.50
                row["failure_reason"] = "multiple_candidate_smiles"
                assumptions.append("non-unique candidates")
            elif assumptions:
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
    return row


# --------------------------------------------------------------------------- #
# Methods
# --------------------------------------------------------------------------- #
def method_A(case):
    lines = [str(len(case.elements)), case.stem]
    for e, c in zip(case.elements, case.record.coords_angstrom):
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


def method_C(case, thr):
    return [(i, j, 1) for (i, j), m in case.mayer.items() if m > thr]


def method_D(case, thr):
    bonds = []
    for (i, j), m in case.mayer.items():
        if m <= thr:
            continue
        order = 1 if m <= 1.30 else (2 if m <= 2.30 else 3)
        bonds.append((i, j, order))
    return bonds


def method_C_ibond(case):
    if not case.ibond:
        return None
    has_aromatic = any(abs(o - 1.5) < 1e-6 for o in case.ibond.values())
    bonds = [(i, j, o) for (i, j), o in case.ibond.items()]
    return build_mol(case, bonds, radicals=True, aromatic_flag=has_aromatic)


def allowed_orders(m, is_geom):
    s = set()
    if m > 1.30:
        s.add(2)
    if m > 2.30:
        s.add(3)
    if m > 0.15 or is_geom:
        s.add(1)
    if m < 0.70:
        s.add(0)
    return sorted(s) if s else [0]


def target_order(m):
    return 3 if m > 2.30 else (2 if m > 1.30 else 1)


def method_E(case, geomset, cap=300000):
    edges = [k for k in case.mayer if case.mayer[k] > 0.15 or k in geomset]
    if not edges:
        return None, 0, "no candidate edges"
    allowed = {e: allowed_orders(case.mayer[e], e in geomset) for e in edges}
    tgt = {a + 1: VAL.get(el, 4) for a, el in enumerate(case.elements)}
    want = max(case.multiplicity - 1, 0)
    size = 1
    for e in edges:
        size *= len(allowed[e])

    def valid_candidate(combo):
        val = defaultdict(int)
        for (i, j), o in zip(edges, combo):
            if o:
                val[i] += o; val[j] += o
        if any(val[a] > tgt[a] for a in tgt):
            return None
        rad = sum(max(tgt[a] - val[a], 0) for a in tgt if case.elements[a - 1] != "H")
        rad += sum(1 for a in tgt if case.elements[a - 1] == "H" and val[a] == 0)
        if rad != want:
            return None
        bonds = [(i, j, o) for (i, j), o in zip(edges, combo) if o]
        mol = build_mol(case, bonds, radicals=True)
        try:
            m = Chem.Mol(mol); Chem.SanitizeMol(m)
        except Exception:  # noqa: BLE001
            return None
        smi = Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
        score = -sum(abs(o - target_order(case.mayer[e])) for e, o in zip(edges, combo) if o)
        score -= 0.001 * sum(1 for o in combo if o)
        return smi, score, bonds

    seen = {}
    if size <= cap:
        for combo in product(*[allowed[e] for e in edges]):
            res = valid_candidate(combo)
            if res is None:
                continue
            smi, score, bonds = res
            if smi not in seen or score > seen[smi][0]:
                seen[smi] = (score, bonds)
        mode = "exhaustive"
    else:  # greedy fallback for large molecules
        order_assign = {}
        valc = defaultdict(int)
        for e in sorted(edges, key=lambda k: -case.mayer[k]):
            i, j = e
            best = 0
            for o in sorted(allowed[e], reverse=True):
                if valc[i] + o <= tgt[i] and valc[j] + o <= tgt[j]:
                    best = o; break
            order_assign[e] = best
            valc[i] += best; valc[j] += best
        bonds = [(i, j, o) for (i, j), o in order_assign.items() if o]
        mol = build_mol(case, bonds, radicals=True)
        try:
            Chem.SanitizeMol(Chem.Mol(mol))
            seen[Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)] = (0.0, bonds)
        except Exception:  # noqa: BLE001
            pass
        mode = "greedy (search space capped)"
    if not seen:
        return None, 0, f"no valid candidate ({mode})"
    ranked = sorted(seen.items(), key=lambda kv: kv[1][0], reverse=True)
    best_bonds = ranked[0][1][1]
    aromatic = any(abs(case.ibond.get(tuple(sorted((i, j))), 0) - 1.5) < 1e-6 for i, j, _ in best_bonds)
    mol = build_mol(case, best_bonds, radicals=True)
    return mol, len(ranked), mode


# --------------------------------------------------------------------------- #
def main():
    paths = sorted(RAW.glob("*.fchk"))
    scan_rows, ib_rows, mvg_rows, smiles_rows = [], [], [], []
    summary_rows, recovered_rows = [], []
    cases = {}
    failed_load = {}

    for path in paths:
        stem = path.stem
        text = path.read_text(errors="replace")
        # ---- Part 5: content scan (always, even if parser later fails) ----
        present = {f: (f in text) for f in SCAN_FIELDS}
        n_atoms = scalar(text, "Number of atoms", int)
        scan = {
            "molecule_id": stem, "path": str(path.relative_to(ROOT)),
            "is_valid_fchk": bool(present["Number of atoms"] and present["Atomic numbers"]
                                  and not text.lstrip().startswith("<")),
            "n_atoms_found": n_atoms, "has_coordinates": present["Current cartesian coordinates"],
            "has_charge": present["Charge"], "has_multiplicity": present["Multiplicity"],
            "has_basis": present["Number of basis functions"], "has_shell_map": present["Shell to atom map"],
            "has_mo_coefficients": present["Alpha MO coefficients"],
            "has_total_density": present["Total SCF Density"], "has_spin_density": present["Spin SCF Density"],
            "has_ibond": present["IBond"], "has_rbond": present["RBond"], "notes": "",
        }
        scan_rows.append(scan)
        if not scan["is_valid_fchk"]:
            failed_load[stem] = "not a valid FChk"
            continue
        try:
            case = Case(stem, path)
            cases[stem] = case
        except Exception as exc:  # noqa: BLE001
            failed_load[stem] = f"{type(exc).__name__}: {exc}"
            scan["notes"] = f"parse failed: {exc}"
            continue

    # ---- Part 6: base recovery outputs (robust per file) ----
    for stem, case in cases.items():
        try:
            s = case.summary.__dict__.copy()
            summary_rows.append(s)
            recovered_rows.extend(p.__dict__ for p in case.pairs)
            write_sdf(EXT_OUT / "sdf" / f"{stem}_views.sdf",
                      [build_view_mol(case.record, case.pairs, mode) for mode in ("before", "stage1", "after")])
            try:
                comparison_png(case.record, case.pairs, EXT_OUT / "figures" / f"{stem}_comparison.png")
            except Exception:  # figures are non-essential
                pass
        except Exception as exc:  # noqa: BLE001
            failed_load[stem] = f"recovery: {exc}"

    pd.DataFrame(summary_rows).to_csv(EXT_OUT / "summary.csv", index=False)
    pd.DataFrame(recovered_rows).to_csv(EXT_OUT / "recovered_bonds.csv", index=False)

    # ---- Parts 7,8,9 ----
    for stem, case in cases.items():
        ref = case.reference
        # Part 7: IBond/RBond
        ib_mol = method_C_ibond(case)
        ib_eval = evaluate(case, "C_ibond_rbond", ib_mol,
                           "formal graph from FChk IBond/RBond", True,
                           failure="" if ib_mol is not None else "no_ibond")
        ib_rows.append({
            "molecule_id": stem, "has_ibond": bool(case.ibond),
            "has_rbond": "RBond" in case.text,
            "n_ibond_edges": len(case.ibond),
            "rbond_values": ";".join(sorted({f"{o:.2f}" for o in case.ibond.values()})),
            "rdkit_sanitize_success": ib_eval["sanitize_success"],
            "generated_smiles": ib_eval["generated_smiles"],
            "canonical_smiles": ib_eval["canonical_smiles"],
            "formula_match": ib_eval["formula_match"], "charge_match": ib_eval["charge_match"],
            "reference_match": ib_eval["exact_smiles_match_reference"] or ib_eval["graph_match_reference"],
            "decision_label": ib_eval["decision_label"],
            "notes": "aromatic 1.5 in RBond" if any(abs(o - 1.5) < 1e-6 for o in case.ibond.values())
                     else ("double order present" if any(o >= 2 for o in case.ibond.values()) else ""),
        })

        # Part 8: mayer vs formal graph (per pair)
        for (i, j), m in case.mayer.items():
            pair = "-".join(sorted((case.elements[i - 1], case.elements[j - 1])))
            mvg_rows.append({
                "molecule_id": stem, "atom_i": i, "atom_j": j, "element_pair": pair,
                "distance_ang": case.dist[(i, j)], "mayer": m,
                "in_ibond_graph": (i, j) in case.ibond,
                "ibond_order": case.ibond.get((i, j), 0.0),
                "in_geometry_graph": (i, j) in case.geom,
            })

        # Part 9: SMILES methods
        mol, err = method_A(case)
        smiles_rows.append(evaluate(case, "A_rdkit_coordinate", mol,
                                    "rdDetermineBonds from XYZ", False, failure=err))
        smiles_rows.append(evaluate(case, "B_geometry_single",
                                    build_mol(case, [(i, j, 1) for i, j in geom_set_scale(case, 1.20)], radicals=True),
                                    "geometry 1.20 single bonds", True))
        smiles_rows.append(ib_eval if ib_eval["method"] == "C_ibond_rbond" else ib_eval)
        for thr in [0.20, 0.30, 0.50]:
            smiles_rows.append(evaluate(case, f"D_mayer_single_t{thr:.2f}",
                                        build_mol(case, method_C(case, thr), radicals=True),
                                        f"Mayer>{thr} single", True))
        smiles_rows.append(evaluate(case, "D_mayer_formal_t0.30",
                                    build_mol(case, method_D(case, 0.30), radicals=True),
                                    "Mayer formal-order bins (>1.3 double, >2.3 triple)", True))
        try:
            e_mol, ncand, mode = method_E(case, geom_set_scale(case, 1.30))
        except Exception as exc:  # noqa: BLE001
            e_mol, ncand, mode = None, 0, f"error: {exc}"
        rowE = evaluate(case, "E_hybrid_graph_search", e_mol,
                        f"valence+multiplicity constrained search ({mode})", False,
                        failure="" if e_mol is not None else mode, n_candidates=ncand)
        smiles_rows.append(rowE)

    # ---- verdicts + failures ----
    sdf = pd.DataFrame(smiles_rows)
    rank = {"PASS_FULL": 4, "PASS_ASSUMPTION": 3, "PARTIAL": 2, "FAIL": 1}
    pref = {"E_hybrid_graph_search": 0.05, "A_rdkit_coordinate": 0.03, "C_ibond_rbond": 0.02}
    verdicts, fails = [], []
    for stem, case in cases.items():
        sub = sdf[sdf.molecule_id == stem].copy()
        sub["score"] = sub.decision_label.map(rank) + sub.confidence + sub.method.map(lambda m: pref.get(m, 0.0))
        best = sub.sort_values("score", ascending=False).iloc[0]
        det = {"PASS_FULL": "yes", "PASS_ASSUMPTION": "near"}.get(best.decision_label, "no")
        verdicts.append({
            "molecule_id": stem, "formula": formula(case.elements), "charge": case.charge,
            "multiplicity": case.multiplicity, "best_method": best.method,
            "best_smiles": best.canonical_smiles, "reference_smiles": ref_str(case.reference),
            "decision_label": best.decision_label, "is_recovery_deterministic": det,
            "required_extra_assumptions": best.required_extra_assumptions or "none",
            "notes": best.notes,
        })
        for _, r in sub.iterrows():
            if r.decision_label in ("FAIL", "PARTIAL"):
                fails.append({"molecule_id": stem, "method": r.method, "failure_type": r.decision_label,
                              "failure_reason": r.failure_reason or "unvalidated",
                              "canonical_smiles": r.canonical_smiles})
    for stem, reason in failed_load.items():
        fails.append({"molecule_id": stem, "method": "load/recovery", "failure_type": "FAIL",
                      "failure_reason": reason, "canonical_smiles": ""})

    # ---- threshold + element-pair metrics (Part 8) ----
    mvg = pd.DataFrame(mvg_rows)
    thr_rows = []
    for t in THRESHOLDS:
        sel = mvg.mayer > t
        tp = (sel & mvg.in_ibond_graph).sum()
        fp = (sel & ~mvg.in_ibond_graph).sum()
        fn = (~sel & mvg.in_ibond_graph).sum()
        tn = (~sel & ~mvg.in_ibond_graph).sum()
        prec = tp / (tp + fp) if (tp + fp) else float("nan")
        rec = tp / (tp + fn) if (tp + fn) else float("nan")
        f1 = 2 * prec * rec / (prec + rec) if prec and rec else 0.0
        thr_rows.append({"threshold": t, "selected_pairs": int(sel.sum()),
                         "match_ibond_tp": int(tp), "false_positive_vs_ibond": int(fp),
                         "false_negative_vs_ibond": int(fn), "true_negative": int(tn),
                         "precision_vs_ibond": round(prec, 3), "recall_vs_ibond": round(rec, 3),
                         "f1_vs_ibond": round(f1, 3)})
    ep_rows = []
    for pair, g in mvg.groupby("element_pair"):
        bond = g[g.in_ibond_graph].mayer
        non = g[~g.in_ibond_graph].mayer
        ep_rows.append({"element_pair": pair, "n_formal_bonds": int(len(bond)),
                        "n_nonbonds": int(len(non)),
                        "bond_mayer_min": round(bond.min(), 3) if len(bond) else None,
                        "bond_mayer_median": round(bond.median(), 3) if len(bond) else None,
                        "bond_mayer_max": round(bond.max(), 3) if len(bond) else None,
                        "nonbond_mayer_max": round(non.max(), 3) if len(non) else None})

    # ---- write all ----
    pd.DataFrame(scan_rows).to_csv(OUTDIR / "file_content_scan.csv", index=False)
    pd.DataFrame(ib_rows).to_csv(OUTDIR / "ibond_rbond_analysis.csv", index=False)
    mvg.to_csv(OUTDIR / "mayer_vs_formal_graph.csv", index=False)
    pd.DataFrame(thr_rows).to_csv(OUTDIR / "threshold_metrics.csv", index=False)
    pd.DataFrame(ep_rows).to_csv(OUTDIR / "element_pair_mayer_stats.csv", index=False)
    sdf.to_csv(OUTDIR / "smiles_method_results.csv", index=False)
    pd.DataFrame(verdicts).to_csv(OUTDIR / "molecule_verdicts.csv", index=False)
    pd.DataFrame(fails).to_csv(OUTDIR / "failure_modes.csv", index=False)
    (ROOT / "external_data" / "sources_manifest.csv").exists() and \
        pd.read_csv(ROOT / "external_data" / "sources_manifest.csv").to_csv(
            OUTDIR / "external_sources_manifest.csv", index=False)

    # ---- console ----
    print(f"loaded {len(cases)}/{len(paths)} fchk files; failed: {list(failed_load)}")
    print("\nMolecule verdicts:")
    print(pd.DataFrame(verdicts)[["molecule_id", "best_method", "best_smiles",
                                  "reference_smiles", "decision_label"]].to_string(index=False))
    print("\nIBond/RBond (edges, rbond values, smiles, ref match):")
    print(pd.DataFrame(ib_rows)[["molecule_id", "n_ibond_edges", "rbond_values",
                                 "canonical_smiles", "reference_match"]].to_string(index=False))
    print("\nThreshold metrics vs IBond graph:")
    print(pd.DataFrame(thr_rows)[["threshold", "selected_pairs", "precision_vs_ibond",
                                  "recall_vs_ibond", "f1_vs_ibond"]].to_string(index=False))


def ref_str(r):
    return r or ""


if __name__ == "__main__":
    main()
