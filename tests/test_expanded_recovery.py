"""Tests for the expanded SMILES-recovery prototype.

These guard the key claims of analysis_expanded_smiles_recovery/:
  * the constraint-based graph search recovers known molecules,
  * radicals are handled (CH3 -> [CH3]) and not silently dropped,
  * weak Mayer interactions are NOT promoted to formal bonds,
  * formula/charge mismatches never get a PASS_FULL label.
"""

import sys
from pathlib import Path

import pytest
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "analysis_expanded_smiles_recovery"))

import recover_smiles_expanded as rx  # noqa: E402

DATA = ROOT / "data" / "raw_fchk"


def _case(stem):
    from bond_recovery.fchk import read_fchk, scalar
    text = (DATA / f"{stem}.fchk").read_text(errors="replace")
    return rx.Case(stem, DATA / f"{stem}.fchk", read_fchk(DATA / f"{stem}.fchk"),
                   scalar(text, "Charge", int) or 0,
                   scalar(text, "Multiplicity", int) or 1, text)


def _graph_search_smiles(stem):
    case = _case(stem)
    mayer, _, _ = rx.mayer_tables(case.record)
    mol, ncand, _ = rx.method_E_graph_search(case, mayer)
    assert mol is not None
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True), ncand, case


@pytest.mark.parametrize("stem,expected", [
    ("methane-gaussian_avogadro", "C"),
    ("NH3-HF-freq", "N"),
    ("H2O2-HF-freq", "OO"),
])
def test_graph_search_recovers_closed_shell(stem, expected):
    smi, ncand, _ = _graph_search_smiles(stem)
    assert smi == Chem.CanonSmiles(expected)
    assert ncand == 1  # unique / deterministic given the constraints


def test_graph_search_recovers_ch3_radical():
    smi, ncand, case = _graph_search_smiles("CH3-HF-freq")
    assert smi == Chem.CanonSmiles("[CH3]")
    mayer, _, _ = rx.mayer_tables(case.record)
    mol, _, _ = rx.method_E_graph_search(case, mayer)
    Chem.SanitizeMol(mol)
    assert sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms()) == case.multiplicity - 1


def test_rdkit_coordinate_fails_ch3_not_passfull():
    case = _case("CH3-HF-freq")
    mol, _ = rx.method_A_rdkit(case)
    row = rx.evaluate(case, "A", mol, "", False, rx.reference_for(case.mol_id))
    assert row["decision_label"] != "PASS_FULL"  # stretched synthetic geometry breaks it


def test_weak_mayer_interactions_not_formal_bonds():
    """A very low Mayer threshold over-bonds H2O2; that must not be PASS_FULL."""
    case = _case("H2O2-HF-freq")
    mayer, _, _ = rx.mayer_tables(case.record)
    bonds = rx.mayer_threshold_bonds(mayer, 0.05)
    row = rx.evaluate(case, "C_t0.05", rx.build_mol(case, bonds, radicals=True),
                      "", True, rx.reference_for(case.mol_id))
    assert row["decision_label"] != "PASS_FULL"


def test_formula_or_charge_mismatch_is_not_passfull():
    """A deliberately broken graph (missing a bond) must be FAIL/PARTIAL."""
    case = _case("methane-gaussian_avogadro")
    # only one C-H bond -> CH fragment + 3 stray H
    row = rx.evaluate(case, "broken", rx.build_mol(case, [(1, 2, 1)]),
                      "", True, rx.reference_for(case.mol_id))
    assert row["decision_label"] in ("FAIL", "PARTIAL")
    assert not (row["formula_match"] and row["charge_match"] and row["radical_match"]
                and row["decision_label"] == "PASS_FULL")
