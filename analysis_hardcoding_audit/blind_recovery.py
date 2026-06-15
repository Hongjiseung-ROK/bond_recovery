#!/usr/bin/env python
"""Reference-free, filename-free SMILES predictor (the canonical hybrid method).

This module deliberately separates PREDICTION from VALIDATION:

  * `extract_evidence(path)` reads ONLY the FChk file *contents* (atoms, coords,
    charge, multiplicity, density-derived Mayer, IBond/RBond). The filename is
    never used to derive chemistry.
  * `predict(...)` takes numeric/element evidence and returns ranked candidate
    SMILES + a reference-free confidence label. It has NO access to filenames,
    molecule names, reference SMILES, CML, or InChI.
  * `validate(pred, reference)` is the ONLY place references are touched, and only
    AFTER a prediction exists.

There are no molecule-specific branches anywhere in the prediction path. The only
constants are the empirical Mayer band edges {0.15, 0.70, 1.30, 2.30} (candidate
generation / order pruning) and the geometry covalent-radius scale; both are
stress-tested in the threshold-sensitivity and ablation analyses.
"""

from __future__ import annotations

import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

from bond_recovery.fchk import connectivity_orders, read_fchk, scalar
from bond_recovery.recovery import COVALENT_RADII, recover_pairs

RDLogger.DisableLog("rdApp.*")

VAL = {"H": 1, "C": 4, "N": 3, "O": 2, "F": 1, "Cl": 1, "S": 2, "P": 3, "Br": 1, "I": 1}
BT = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
# empirical Mayer band edges (candidate generation + order pruning); NOT a final
# decision threshold (the valence/multiplicity constraints make the decision).
EDGE_THR, WEAK_HI, DOUBLE_LO, TRIPLE_LO = 0.15, 0.70, 1.30, 2.30


# --------------------------------------------------------------------------- #
# Evidence extraction (file CONTENTS only; filename not used for chemistry)
# --------------------------------------------------------------------------- #
def extract_evidence(path: Path) -> dict:
    text = Path(path).read_text(errors="replace")
    record = read_fchk(Path(path))
    pairs, summary = recover_pairs(record)
    mayer = {(p.atom_i, p.atom_j): p.mayer_bond_order for p in pairs}
    dist = {(p.atom_i, p.atom_j): p.distance_angstrom for p in pairs}
    return {
        "elements": list(record.elements),
        "coords": record.coords_angstrom.copy(),
        "charge": scalar(text, "Charge", int) or 0,
        "multiplicity": scalar(text, "Multiplicity", int) or 1,
        "mayer": mayer,
        "dist": dist,
        "ibond": connectivity_orders(text, len(record.elements)),
        "trace_error": record.trace_error,
        "n_basis": record.n_basis,
        "has_spin": record.density_spin is not None,
    }


def formula(elements) -> str:
    c = Counter(elements)
    parts = []
    for e in ("C", "H"):
        if c.get(e):
            parts.append(e + (str(c[e]) if c[e] > 1 else "")); del c[e]
    for e in sorted(c):
        parts.append(e + (str(c[e]) if c[e] > 1 else ""))
    return "".join(parts)


def geometry_edges(elements, coords, scale=1.30):
    n = len(elements)
    edges = set()
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            d = float(np.linalg.norm(coords[i - 1] - coords[j - 1]))
            cut = scale * (COVALENT_RADII.get(elements[i - 1], 0.77) + COVALENT_RADII.get(elements[j - 1], 0.77))
            if d <= cut:
                edges.add((i, j))
    return edges


# --------------------------------------------------------------------------- #
# Molecule build + radical assignment
# --------------------------------------------------------------------------- #
def _explicit_valence(rw, idx):
    return int(round(sum(b.GetBondTypeAsDouble() for b in rw.GetAtomWithIdx(idx).GetBonds())))


def _assign_radicals(rw, n_rad):
    cand = []
    for atom in rw.GetAtoms():
        e = atom.GetSymbol()
        if e == "H" or e not in VAL:
            continue
        cand.append((VAL[e] - _explicit_valence(rw, atom.GetIdx()), atom.GetIdx()))
    cand.sort(reverse=True)
    left = n_rad
    for deficit, idx in cand:
        if left <= 0 or deficit <= 0:
            break
        rw.GetAtomWithIdx(idx).SetNumRadicalElectrons(1)
        left -= 1


def build_mol(elements, coords, bonds, multiplicity):
    rw = Chem.RWMol()
    for e in elements:
        a = Chem.Atom(e); a.SetNoImplicit(True); rw.AddAtom(a)
    for i, j, o in bonds:
        if rw.GetBondBetweenAtoms(i - 1, j - 1) is None:
            rw.AddBond(i - 1, j - 1, BT.get(int(round(o)), Chem.BondType.SINGLE))
    if multiplicity > 1:
        _assign_radicals(rw, multiplicity - 1)
    return rw.GetMol()


# --------------------------------------------------------------------------- #
# The hybrid constrained graph search (reference-free)
# --------------------------------------------------------------------------- #
def _allowed_orders(e, mayer, ibond, use_mayer, use_ibond, geomset):
    s = set()
    m = mayer.get(e) if (use_mayer and mayer) else None
    if m is not None:
        if m > TRIPLE_LO:
            s.add(3)
        if m > DOUBLE_LO:
            s.add(2)
        if m > EDGE_THR:
            s.add(1)
        if m < WEAK_HI:
            s.add(0)
    else:
        s |= {0, 1, 2, 3}  # no electronic evidence -> let valence decide
    if use_ibond and ibond and e in ibond:
        o = ibond[e]
        if abs(o - 1.5) < 1e-6:
            s |= {1, 2}
        else:
            s.add(int(round(o)))
    if e in geomset:
        s.add(1)
    return sorted(s) if s else [0, 1]


def _target(m):
    return 3 if m > TRIPLE_LO else (2 if m > DOUBLE_LO else 1)


def predict(elements, coords, charge, multiplicity, mayer, ibond, *,
            use_mayer=True, use_ibond=True, use_geometry=True,
            edge_threshold=EDGE_THR, geom_scale=1.30, cap=200000):
    """Return (ranked_candidates, n_distinct, mode). No reference/filename access."""
    mayer = mayer or {}
    ibond = ibond or {}
    geomset = geometry_edges(elements, coords, geom_scale) if use_geometry else set()
    edges = set()
    if use_mayer:
        edges |= {e for e, m in mayer.items() if m > edge_threshold}
    edges |= geomset
    if use_ibond:
        edges |= set(ibond.keys())
    edges = sorted(edges)
    if not edges:
        return [], 0, "no_candidate_edges"

    allowed = {e: _allowed_orders(e, mayer, ibond, use_mayer, use_ibond, geomset) for e in edges}
    tgt = {a + 1: VAL.get(el, 4) for a, el in enumerate(elements)}
    want = max(multiplicity - 1, 0)
    size = 1
    for e in edges:
        size *= len(allowed[e])

    def penalty(combo):
        p = 0.0
        for e, o in zip(edges, combo):
            if not o:
                continue
            if use_mayer and e in mayer:
                p += abs(o - _target(mayer[e]))
            if use_ibond and e in ibond and abs(ibond[e] - 1.5) > 1e-6:
                p += 0.5 * abs(o - round(ibond[e]))
        return p + 0.001 * sum(1 for o in combo if o)

    def consider(combo, seen):
        val = defaultdict(int)
        for (i, j), o in zip(edges, combo):
            if o:
                val[i] += o; val[j] += o
        if any(val[a] > tgt[a] for a in tgt):
            return
        rad = sum(max(tgt[a] - val[a], 0) for a in tgt if elements[a - 1] != "H")
        rad += sum(1 for a in tgt if elements[a - 1] == "H" and val[a] == 0)
        if rad != want:
            return
        bonds = [(i, j, o) for (i, j), o in zip(edges, combo) if o]
        mol = build_mol(elements, coords, bonds, multiplicity)
        try:
            m = Chem.Mol(mol); Chem.SanitizeMol(m)
        except Exception:  # noqa: BLE001
            return
        if sum(a.GetFormalCharge() for a in m.GetAtoms()) != charge:
            return
        smi = Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
        score = -penalty(combo)
        if smi not in seen or score > seen[smi][0]:
            seen[smi] = (score, bonds)

    seen = {}
    if size <= cap:
        for combo in product(*[allowed[e] for e in edges]):
            consider(combo, seen)
        mode = "exhaustive"
    else:
        # greedy: assign highest-allowed order respecting remaining valence,
        # ordered by Mayer (or ibond prior) descending.
        def keyfn(e):
            return (mayer.get(e, 0.0) if use_mayer else 0.0) + (ibond.get(e, 0.0) if use_ibond else 0.0)
        valc = defaultdict(int)
        assign = {}
        for e in sorted(edges, key=keyfn, reverse=True):
            i, j = e
            best = 0
            for o in sorted(allowed[e], reverse=True):
                if valc[i] + o <= tgt[i] and valc[j] + o <= tgt[j]:
                    best = o; break
            assign[e] = best
            valc[i] += best; valc[j] += best
        bonds = [(i, j, o) for (i, j), o in assign.items() if o]
        mol = build_mol(elements, coords, bonds, multiplicity)
        try:
            Chem.SanitizeMol(Chem.Mol(mol))
            if sum(a.GetFormalCharge() for a in mol.GetAtoms()) == charge:
                seen[Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)] = (0.0, bonds)
        except Exception:  # noqa: BLE001
            pass
        mode = "greedy_capped"

    if not seen:
        return [], 0, f"no_valid_candidate ({mode})"
    ranked = sorted(seen.items(), key=lambda kv: kv[1][0], reverse=True)
    return ranked, len(ranked), mode


def label_blind(elements, charge, multiplicity, ranked, mode):
    """Reference-free label. PASS_FULL is NEVER awarded without a reference; the
    best a blind prediction can earn on its own is PASS_ASSUMPTION."""
    if not ranked:
        return {"smiles": "", "n_candidates": 0, "blind_label": "FAIL",
                "blind_reason": mode, "self_consistent": False}
    smi = ranked[0][0]
    m = Chem.MolFromSmiles(smi)
    self_ok = m is not None and rdMolDescriptors.CalcMolFormula(Chem.AddHs(m)) == formula(elements)
    if len(ranked) > 1 and abs(ranked[0][1][0] - ranked[1][1][0]) < 1e-9:
        label = "PARTIAL"      # tie -> genuinely non-unique
        reason = "tie_multiple_candidates"
    elif not self_ok:
        label = "PARTIAL"
        reason = "formula_inconsistent_or_invalid"
    elif multiplicity > 1:
        label = "PASS_ASSUMPTION"
        reason = "radical_placement_assumed_no_reference"
    else:
        label = "PASS_ASSUMPTION"
        reason = "self_consistent_no_reference"
    return {"smiles": smi, "n_candidates": len(ranked), "blind_label": label,
            "blind_reason": reason, "self_consistent": bool(self_ok)}


def validate(pred_smiles, reference):
    """Post-hoc only. Returns match info; caller upgrades PASS_ASSUMPTION->PASS_FULL."""
    if not reference or not pred_smiles:
        return {"has_reference": bool(reference), "exact_match": None, "graph_match": None}
    try:
        ref = Chem.CanonSmiles(reference)
        gm, rm = Chem.MolFromSmiles(pred_smiles), Chem.MolFromSmiles(ref)
        graph = bool(gm and rm and gm.HasSubstructMatch(rm) and rm.HasSubstructMatch(gm))
        return {"has_reference": True, "exact_match": pred_smiles == ref, "graph_match": graph}
    except Exception:  # noqa: BLE001
        return {"has_reference": True, "exact_match": False, "graph_match": False}


def final_label(blind, valinfo):
    """Combine blind label with post-hoc validation (the only ref-aware step)."""
    if not valinfo["has_reference"]:
        return blind["blind_label"], blind["blind_reason"] + ";no_reference"
    if valinfo["exact_match"] or valinfo["graph_match"]:
        if blind["blind_label"] == "PARTIAL":
            return "PARTIAL", "matches_reference_but_nonunique"
        if blind["blind_reason"].startswith("radical"):
            return "PASS_ASSUMPTION", "matches_reference_with_radical_assumption"
        return "PASS_FULL", "matches_reference"
    return "FAIL", "reference_mismatch"
