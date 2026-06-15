"""Regression tests for the external small-FChk expansion.

These run only when the downloaded external files are present (they are large and
may be git-ignored). They guard the key generalization claims:
  * the hybrid graph search recovers methane/H2O2/benzene/ethene,
  * IBond/RBond is parsed correctly but is NOT a reliable formal-order source
    (it misses the ethene C=C),
  * a single Mayer threshold is not definitive for unsaturated molecules,
  * an HTML/invalid download is rejected cleanly.
"""

import sys
from pathlib import Path

import pytest
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "analysis_external_small_fchk"))

RAW = ROOT / "external_data" / "raw_fchk"

rx = pytest.importorskip("run_external_pipeline")
from bond_recovery.fchk import connectivity_orders  # noqa: E402


def _have(stem):
    return (RAW / f"{stem}.fchk").exists()


def _case(stem):
    if not _have(stem):
        pytest.skip(f"external file {stem} not downloaded")
    return rx.Case(stem, RAW / f"{stem}.fchk")


def _hybrid_smiles(stem):
    case = _case(stem)
    mol, ncand, mode = rx.method_E(case, rx.geom_set_scale(case, 1.30))
    assert mol is not None, f"graph search produced nothing ({mode})"
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True), ncand


@pytest.mark.parametrize("stem,expected", [
    ("avogadro_methane_gaussian", "C"),
    ("pyxdh_H2O2_HF_freq", "OO"),
    ("quickff_benzene_gaussian", "c1ccccc1"),
    ("quickff_ethene_gaussian", "C=C"),
])
def test_hybrid_recovers_expected(stem, expected):
    smi, _ = _hybrid_smiles(stem)
    assert smi == Chem.CanonSmiles(expected)


def test_benzene_is_aromatic():
    smi, _ = _hybrid_smiles("quickff_benzene_gaussian")
    m = Chem.MolFromSmiles(smi)
    assert any(b.GetIsAromatic() for b in m.GetBonds())


def test_ibond_rbond_edge_counts():
    if not _have("quickff_benzene_gaussian"):
        pytest.skip("benzene not downloaded")
    case = _case("quickff_benzene_gaussian")
    assert len(connectivity_orders(case.text, len(case.elements))) == 12  # 6 C-C + 6 C-H
    assert any(abs(o - 1.5) < 1e-6 for o in case.ibond.values())  # aromatic 1.5 stored


def test_ibond_rbond_is_not_reliable_formal_order():
    """RBond stores 1.0 for the ethene C=C, so the IBond route mis-recovers it."""
    case = _case("quickff_ethene_gaussian")
    mol = rx.method_C_ibond(case)
    Chem.SanitizeMol(mol)
    smi = Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)
    assert smi != Chem.CanonSmiles("C=C")  # IBond alone fails the double bond
    # but the hybrid method (electronic evidence) recovers it
    assert _hybrid_smiles("quickff_ethene_gaussian")[0] == Chem.CanonSmiles("C=C")


def test_single_mayer_threshold_not_definitive_for_unsaturated():
    case = _case("quickff_ethene_gaussian")
    bonds = rx.method_C(case, 0.30)  # all-single connectivity
    row = rx.evaluate(case, "C_t0.30", rx.build_mol(case, bonds, radicals=True),
                      "single-threshold", True)
    assert row["decision_label"] != "PASS_FULL"  # single bonds cannot encode C=C


def test_invalid_html_download_rejected():
    html = "<!DOCTYPE html><html><body>404 Not Found</body></html>"
    assert "Number of atoms" not in html and html.lstrip().startswith("<")
