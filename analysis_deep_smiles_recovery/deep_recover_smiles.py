#!/usr/bin/env python
"""Deep, evidence-based re-investigation of SMILES recovery from Gaussian FChk data.

This script re-opens the SMILES-recovery question from first principles. It does
NOT reuse the previous (under-estimated) Mayer values. Two concrete defects in
the existing pipeline are corrected and demonstrated here:

1. Open-shell Mayer convention bug.
   The existing recovery (`src/bond_recovery/recovery.py`) computes the
   unrestricted Mayer index as

       sum_{mu in A, nu in B} (P^a S)_{mu nu}(P^a S)_{nu mu}
                            + (P^b S)_{mu nu}(P^b S)_{nu mu}

   The standard Mayer/Wiberg open-shell index (Mayer 1986; Bridgeman 2001) is

       B_AB = 2 * sum [ (P^a S)(P^a S) + (P^b S)(P^b S) ]
            =     sum [ (D   S)(D   S) + (P^s S)(P^s S) ]   (D=total, P^s=spin)

   i.e. the existing code is a FACTOR OF 2 TOO SMALL for every open-shell
   molecule (all CH3 files). This script uses the corrected total+spin form,
   which is consistent with the restricted total-density convention already used
   for the closed-shell files.

2. The FChk connectivity table (IBond) carries explicit bond orders (RBond).
   The previous analysis treated connectivity as "present in some arrays" but
   never read RBond. When the table is complete it is a formal molecular graph
   WITH formal bond orders -> near-deterministic SMILES. (It is provenance data
   from the input/geom=connectivity, NOT electronic recovery, and it can be
   degenerate, as the CH3 files demonstrate.)

Outputs:
    method_comparison.csv      one row per molecule per method
    molecule_level_verdict.csv one row per molecule

Run:
    PYTHONPATH=src python analysis_deep_smiles_recovery/deep_recover_smiles.py
"""

from __future__ import annotations

import itertools
import sys
from collections import Counter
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

RDLogger.DisableLog("rdApp.*")

DATA = ROOT / "data" / "raw_fchk"
OUTDIR = ROOT / "analysis_deep_smiles_recovery"
VALENCE_TARGET = {"H": 1, "C": 4, "N": 3, "O": 2, "F": 1, "Cl": 1, "S": 2, "P": 3}
MAYER_THRESHOLDS = [0.30, 0.50, 0.70]


# --------------------------------------------------------------------------- #
# Molecule container
# --------------------------------------------------------------------------- #
@dataclass
class Case:
    mol_id: str
    path: Path
    record: object
    charge: int
    multiplicity: int
    mayer: dict           # (i,j) -> corrected Mayer bond order (1-indexed)
    ibond: list           # list of (i, j, order) from FChk IBond/RBond
    reference: str | None  # canonical reference SMILES (None if unknown)


# --------------------------------------------------------------------------- #
# Corrected Mayer bond orders (total + spin form, == 2x alpha/beta form)
# --------------------------------------------------------------------------- #
def corrected_mayer(record) -> dict:
    S = record.overlap
    D = record.density_total
    DS = D @ S
    spin = record.density_spin
    SS = (spin @ S) if spin is not None else None
    n = len(record.elements)
    ao = {a: [k for k, at in enumerate(record.ao_to_atom) if at == a] for a in range(1, n + 1)}
    out: dict = {}
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            m = sum(DS[u, v] * DS[v, u] for u in ao[i] for v in ao[j])
            if SS is not None:
                m += sum(SS[u, v] * SS[v, u] for u in ao[i] for v in ao[j])
            out[(i, j)] = float(m)
    return out


# --------------------------------------------------------------------------- #
# FChk IBond / RBond connectivity table (formal graph + formal bond orders)
# --------------------------------------------------------------------------- #
def parse_ibond_rbond(text: str, n_atoms: int) -> list:
    mx = scalar(text, "MxBond", int)
    nbond = array(text, "NBond", int)
    ibond = array(text, "IBond", int)
    rbond = array(text, "RBond", float)
    if not mx or nbond is None or ibond is None:
        return []
    bonds: dict = {}
    for atom in range(1, n_atoms + 1):
        start = (atom - 1) * mx
        for off in range(nbond[atom - 1]):
            other = ibond[start + off]
            if other <= 0 or other == atom:
                continue
            order = rbond[start + off] if rbond else 1.0
            bonds[tuple(sorted((atom, other)))] = float(order)
    return [(i, j, o) for (i, j), o in sorted(bonds.items())]


# --------------------------------------------------------------------------- #
# Reference SMILES (only for unambiguous filenames; do NOT invent)
# --------------------------------------------------------------------------- #
def reference_smiles(mol_id: str) -> str | None:
    table = {"methane": "C", "NH3": "N", "H2O2": "OO", "CH3": "[CH3]"}
    for key, smi in table.items():
        if mol_id.startswith(key):
            return Chem.CanonSmiles(smi)
    return None


def formula(elements) -> str:
    c = Counter(elements)
    parts = []
    for e in ("C", "H"):
        if c.get(e):
            parts.append(e + (str(c[e]) if c[e] > 1 else ""))
            del c[e]
    for e in sorted(c):
        parts.append(e + (str(c[e]) if c[e] > 1 else ""))
    return "".join(parts)


# --------------------------------------------------------------------------- #
# Build / sanitize / evaluate an RDKit molecule from a bond list
# --------------------------------------------------------------------------- #
BT = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}


def explicit_valence(rw, idx) -> int:
    return int(round(sum(b.GetBondTypeAsDouble() for b in rw.GetAtomWithIdx(idx).GetBonds())))


def assign_radicals(rw, n_rad):
    cand = []
    for atom in rw.GetAtoms():
        e = atom.GetSymbol()
        if e == "H" or e not in VALENCE_TARGET:
            continue
        deficit = VALENCE_TARGET[e] - explicit_valence(rw, atom.GetIdx())
        cand.append((deficit, atom.GetIdx()))
    cand.sort(reverse=True)
    left = n_rad
    for deficit, idx in cand:
        if left <= 0 or deficit <= 0:
            break
        rw.GetAtomWithIdx(idx).SetNumRadicalElectrons(1)
        left -= 1


def build_mol(case: Case, bonds, radicals: bool):
    rw = Chem.RWMol()
    for e in case.record.elements:
        a = Chem.Atom(e)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for i, j, order in bonds:
        if rw.GetBondBetweenAtoms(i - 1, j - 1) is None:
            rw.AddBond(i - 1, j - 1, BT.get(int(round(order)), Chem.BondType.SINGLE))
    if radicals and case.multiplicity > 1:
        assign_radicals(rw, case.multiplicity - 1)
    return rw.GetMol()


def evaluate(case: Case, method: str, mol, notes: str,
             extra_assumption: bool, failure: str = "") -> dict:
    exp_formula = formula(case.record.elements)
    exp_rad = max(case.multiplicity - 1, 0)
    row = {
        "molecule_id": case.mol_id, "method": method,
        "generated_smiles": "", "canonical_smiles": "",
        "formula": exp_formula, "charge": case.charge, "multiplicity": case.multiplicity,
        "valid_smiles": False, "sanitize_success": False,
        "formula_match": False, "charge_match": False, "radical_match": False,
        "graph_match_reference": None, "exact_smiles_match_reference": None,
        "method_agrees_with_consensus": None,
        "decision_label": "FAIL", "confidence": 0.0,
        "failure_reason": failure, "notes": notes,
    }
    if mol is None:
        return row
    try:
        m = Chem.Mol(mol)
        Chem.SanitizeMol(m)
        row["sanitize_success"] = True
        canon = Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)
        row["generated_smiles"] = canon
        no_h = Chem.RemoveHs(m)
        row["canonical_smiles"] = Chem.MolToSmiles(no_h, canonical=True, isomericSmiles=True)
        row["valid_smiles"] = Chem.MolFromSmiles(row["canonical_smiles"]) is not None
        row["formula_match"] = rdMolDescriptors.CalcMolFormula(m) == exp_formula
        row["charge_match"] = sum(a.GetFormalCharge() for a in m.GetAtoms()) == case.charge
        row["radical_match"] = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()) == exp_rad
        ref = case.reference
        if ref:
            gm = Chem.MolFromSmiles(row["canonical_smiles"])
            rm = Chem.MolFromSmiles(ref)
            row["exact_smiles_match_reference"] = row["canonical_smiles"] == ref
            row["graph_match_reference"] = bool(
                gm and rm and gm.HasSubstructMatch(rm) and rm.HasSubstructMatch(gm)
            )
        base_ok = row["valid_smiles"] and row["formula_match"] and row["charge_match"]
        if base_ok:
            if ref and not (row["exact_smiles_match_reference"] or row["graph_match_reference"]):
                row["decision_label"], row["confidence"] = "FAIL", 0.15
                row["failure_reason"] = "reference_mismatch"
            elif not row["radical_match"]:
                row["decision_label"], row["confidence"] = "PARTIAL", 0.45
                row["failure_reason"] = "radical_state_mismatch"
            elif extra_assumption:
                row["decision_label"], row["confidence"] = "PASS_ASSUMPTION", 0.80
            else:
                row["decision_label"], row["confidence"] = "PASS_FULL", 0.95
        elif row["valid_smiles"]:
            probs = [n for n, ok in (("formula", row["formula_match"]),
                                     ("charge", row["charge_match"]),
                                     ("radical", row["radical_match"])) if not ok]
            row["decision_label"], row["confidence"] = "PARTIAL", 0.35
            row["failure_reason"] = ";".join(f"{p}_mismatch" for p in probs)
    except Exception as exc:  # noqa: BLE001
        row["failure_reason"] = f"{type(exc).__name__}: {exc}"
    return row


# --------------------------------------------------------------------------- #
# Bond generators (the methods)
# --------------------------------------------------------------------------- #
def mayer_single_bonds(case: Case, thr: float):
    return [(i, j, 1) for (i, j), m in case.mayer.items() if m > thr]


def mayer_formal_fit(case: Case, thr: float = 0.5):
    """Valence-constrained integer bond-order search over Mayer connectivity.

    Edges with corrected Mayer > thr define connectivity. We search bond orders
    in {1,2,3} that (a) keep every atom's explicit valence <= its target and
    (b) minimise sum |order - round(mayer)| with a tie-break toward matching the
    target valences. Reports the lowest-cost assignment; ties => non-unique.
    """
    edges = [(i, j) for (i, j), m in case.mayer.items() if m > thr]
    if not edges:
        return [], False
    tgt = {a + 1: VALENCE_TARGET.get(e, 4) for a, e in enumerate(case.record.elements)}
    best, best_cost, ties = None, 1e9, 0
    # exhaustive: feasible only for small molecules (these are <=5 atoms)
    for combo in itertools.product((1, 2, 3), repeat=len(edges)):
        val = {a: 0 for a in tgt}
        ok = True
        for (i, j), o in zip(edges, combo):
            val[i] += o
            val[j] += o
        if any(val[a] > tgt[a] for a in tgt):
            continue
        cost = sum(abs(o - max(1, round(case.mayer[e]))) for e, o in zip(edges, combo))
        cost += sum(abs(tgt[a] - val[a]) for a in tgt) * 0.1
        if cost < best_cost - 1e-9:
            best, best_cost, ties = combo, cost, 1
        elif abs(cost - best_cost) <= 1e-9:
            ties += 1
    if best is None:
        return [], False
    return [(i, j, o) for (i, j), o in zip(edges, best)], ties > 1


def rdkit_determinebonds(case: Case):
    lines = [str(len(case.record.elements)), case.mol_id]
    for e, c in zip(case.record.elements, case.record.coords_angstrom):
        lines.append(f"{e} {c[0]:.10f} {c[1]:.10f} {c[2]:.10f}")
    mol = Chem.MolFromXYZBlock("\n".join(lines) + "\n")
    if mol is None:
        return None, "MolFromXYZBlock failed"
    try:
        rdDetermineBonds.DetermineBonds(
            mol, charge=case.charge,
            allowChargedFragments=(case.multiplicity == 1),
        )
        return mol, ""
    except Exception as exc:  # noqa: BLE001
        return None, f"DetermineBonds: {type(exc).__name__}: {exc}"


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #
def load_cases():
    cases = []
    for path in sorted(DATA.glob("*.fchk")):
        text = path.read_text(errors="replace")
        record = read_fchk(path)
        cases.append(Case(
            mol_id=path.stem, path=path, record=record,
            charge=scalar(text, "Charge", int) or 0,
            multiplicity=scalar(text, "Multiplicity", int) or 1,
            mayer=corrected_mayer(record),
            ibond=parse_ibond_rbond(text, len(record.elements)),
            reference=reference_smiles(path.stem),
        ))
    return cases


def run():
    cases = load_cases()
    rows = []
    consensus_smiles = {}

    for case in cases:
        per_method_canon = {}

        # M1: corrected Mayer single-bond connectivity at several thresholds
        for thr in MAYER_THRESHOLDS:
            mol = build_mol(case, mayer_single_bonds(case, thr), radicals=True)
            r = evaluate(case, f"M1_corrected_mayer_single_t{thr:.2f}", mol,
                         "corrected total+spin Mayer; all single; radicals by valence deficit",
                         extra_assumption=True)
            rows.append(r)
            per_method_canon[r["method"]] = r["canonical_smiles"] if r["sanitize_success"] else None

        # M2: Mayer + valence-constrained formal bond-order fit
        bonds, nonunique = mayer_formal_fit(case, 0.5)
        mol = build_mol(case, bonds, radicals=True)
        note = "valence-constrained integer fit over Mayer(>0.5) connectivity"
        if nonunique:
            note += "; NON-UNIQUE formal assignment"
        r = evaluate(case, "M2_mayer_formal_fit", mol, note, extra_assumption=True)
        rows.append(r)
        canon_m2 = r["canonical_smiles"] if r["sanitize_success"] else None

        # M3: RDKit rdDetermineBonds (xyz2mol algorithm) from coordinates
        mol, err = rdkit_determinebonds(case)
        r = evaluate(case, "M3_rdkit_determinebonds", mol,
                     "rdDetermineBonds from FChk XYZ; allowChargedFragments=closed-shell",
                     extra_assumption=False, failure=err)
        rows.append(r)
        canon_m3 = r["canonical_smiles"] if r["sanitize_success"] else None

        # M4: FChk IBond/RBond formal connectivity + bond orders
        if case.ibond:
            mol = build_mol(case, case.ibond, radicals=True)
            complete = sum(1 for _ in case.ibond) >= (len(case.record.elements) - 1)
            note = "FChk IBond/RBond formal connectivity+orders (provenance, not electronic)"
            if not complete:
                note += "; INCOMPLETE/degenerate connectivity table"
            r = evaluate(case, "M4_fchk_ibond_rbond", mol, note, extra_assumption=True)
        else:
            r = evaluate(case, "M4_fchk_ibond_rbond", None,
                         "no IBond table present", extra_assumption=True,
                         failure="no_connectivity_table")
        rows.append(r)
        canon_m4 = r["canonical_smiles"] if r["sanitize_success"] else None

        # M6: hybrid consensus across independent routes
        votes = [c for c in (per_method_canon.get("M1_corrected_mayer_single_t0.50"),
                             canon_m3, canon_m4) if c]
        agree = Counter(votes)
        winner, count = (agree.most_common(1)[0] if agree else (None, 0))
        if winner and count >= 2:
            # rebuild the agreed molecule from whichever route produced it
            chosen_bonds = None
            if per_method_canon.get("M1_corrected_mayer_single_t0.50") == winner:
                chosen_bonds = mayer_single_bonds(case, 0.50)
            elif canon_m4 == winner and case.ibond:
                chosen_bonds = case.ibond
            mol = build_mol(case, chosen_bonds, radicals=True) if chosen_bonds else None
            r = evaluate(case, "M6_consensus", mol,
                         f"{count} independent routes agree on {winner}",
                         extra_assumption=True)
            r["method_agrees_with_consensus"] = True
        else:
            r = evaluate(case, "M6_consensus", None,
                         "fewer than 2 independent routes agree", extra_assumption=True,
                         failure="no_consensus")
            r["method_agrees_with_consensus"] = False
        rows.append(r)
        consensus_smiles[case.mol_id] = winner if count >= 2 else None

        # mark agreement flag on every row of this molecule
        cons = consensus_smiles[case.mol_id]
        for rr in rows:
            if rr["molecule_id"] == case.mol_id and rr["method_agrees_with_consensus"] is None:
                rr["method_agrees_with_consensus"] = (
                    bool(cons) and rr["sanitize_success"] and rr["canonical_smiles"] == cons
                )

    df = pd.DataFrame(rows)
    df.to_csv(OUTDIR / "method_comparison.csv", index=False)

    # molecule-level verdict: pick best decision per molecule
    rank = {"PASS_FULL": 4, "PASS_ASSUMPTION": 3, "PARTIAL": 2, "FAIL": 1}
    verdicts = []
    for case in cases:
        sub = df[df["molecule_id"] == case.mol_id].copy()
        sub["score"] = sub["decision_label"].map(rank) + sub["confidence"]
        best = sub.sort_values("score", ascending=False).iloc[0]
        label = best["decision_label"]
        det = "yes" if label == "PASS_FULL" else ("near" if label == "PASS_ASSUMPTION" else "no")
        assumptions, ambig = [], []
        if case.multiplicity > 1:
            assumptions.append("radical atom placement (count from multiplicity, site by valence deficit)")
            ambig.append("radical site not in any FChk field")
        if label in ("PARTIAL", "FAIL"):
            ambig.append(best["failure_reason"] or "connectivity/geometry ambiguity")
        if best["method"].startswith("M1") or best["method"] == "M6_consensus":
            assumptions.append("Mayer threshold selection; all-single bond-order assumption")
        verdicts.append({
            "molecule_id": case.mol_id,
            "formula": formula(case.record.elements),
            "charge": case.charge,
            "multiplicity": case.multiplicity,
            "best_method": best["method"],
            "best_smiles": best["canonical_smiles"],
            "decision_label": label,
            "is_recovery_deterministic": det,
            "required_extra_assumptions": "; ".join(assumptions) or "none",
            "unresolved_ambiguities": "; ".join(ambig) or "none",
            "consensus_smiles": consensus_smiles[case.mol_id] or "",
            "reference_smiles": case.reference or "",
        })
    vdf = pd.DataFrame(verdicts)
    vdf.to_csv(OUTDIR / "molecule_level_verdict.csv", index=False)

    # console summary
    print("methods x molecules:", len(df))
    print(df.groupby("method")["decision_label"].value_counts().to_string())
    print("\nMolecule verdicts:")
    print(vdf[["molecule_id", "best_method", "best_smiles", "decision_label",
               "is_recovery_deterministic"]].to_string(index=False))


if __name__ == "__main__":
    run()
