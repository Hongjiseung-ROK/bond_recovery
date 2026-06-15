"""Anti-cheating regression tests for the reference-free predictor.

Guard: atom-order invariance, filename blinding, no PASS_FULL without a reference,
graceful degradation without IBond, tie -> PARTIAL, and no molecule-specific
branches in the prediction path.
"""

import random
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "analysis_hardcoding_audit"))

br = pytest.importorskip("blind_recovery")

INT = ROOT / "data" / "raw_fchk"
EXT = ROOT / "external_data" / "raw_fchk"


def _ev(path):
    if not path.exists():
        pytest.skip(f"{path} not present")
    return br.extract_evidence(path)


def _smiles(ev, **flags):
    ranked, n, mode = br.predict(ev["elements"], ev["coords"], ev["charge"],
                                 ev["multiplicity"], ev["mayer"], ev["ibond"], **flags)
    return (ranked[0][0] if ranked else None), n


def _permute(ev, seed):
    n = len(ev["elements"])
    order = list(range(n)); random.Random(seed).shuffle(order)
    inv = {o: k for k, o in enumerate(order)}
    rm = lambda d: {tuple(sorted((inv[i - 1] + 1, inv[j - 1] + 1))): v for (i, j), v in d.items()}
    return {**ev, "elements": [ev["elements"][o] for o in order],
            "coords": np.array([ev["coords"][o] for o in order]),
            "mayer": rm(ev["mayer"]), "ibond": rm(ev["ibond"]), "dist": rm(ev["dist"])}


@pytest.mark.parametrize("stem,expected", [
    ("avogadro_methane_gaussian", "C"),
    ("pyxdh_H2O2_HF_freq", "OO"),
    ("quickff_benzene_gaussian", "c1ccccc1"),
    ("quickff_ethene_gaussian", "C=C"),
])
def test_external_known_molecules(stem, expected):
    smi, _ = _smiles(_ev(EXT / f"{stem}.fchk"))
    assert smi == Chem.CanonSmiles(expected)


def test_atom_order_permutation_invariance():
    ev = _ev(EXT / "quickff_ethanol_gaussian.fchk")
    base, _ = _smiles(ev)
    for seed in (1, 5, 99):
        assert _smiles(_permute(ev, seed))[0] == base


def test_filename_blinding():
    src = EXT / "quickff_benzene_gaussian.fchk"
    if not src.exists():
        pytest.skip("benzene missing")
    base, _ = _smiles(br.extract_evidence(src))
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "0xDEADBEEF.fchk"
        p.write_bytes(src.read_bytes())
        assert _smiles(br.extract_evidence(p))[0] == base


def test_no_pass_full_without_reference():
    ev = _ev(EXT / "quickff_ethene_gaussian.fchk")
    ranked, n, mode = br.predict(ev["elements"], ev["coords"], ev["charge"],
                                 ev["multiplicity"], ev["mayer"], ev["ibond"])
    lab = br.label_blind(ev["elements"], ev["charge"], ev["multiplicity"], ranked, mode)
    assert lab["blind_label"] != "PASS_FULL"  # blind can never be PASS_FULL
    flabel, _ = br.final_label(lab, br.validate(lab["smiles"], None))
    assert flabel != "PASS_FULL"  # still no reference -> not PASS_FULL


def test_pass_full_only_with_reference():
    ev = _ev(EXT / "quickff_ethene_gaussian.fchk")
    ranked, n, mode = br.predict(ev["elements"], ev["coords"], ev["charge"],
                                 ev["multiplicity"], ev["mayer"], ev["ibond"])
    lab = br.label_blind(ev["elements"], ev["charge"], ev["multiplicity"], ranked, mode)
    flabel, _ = br.final_label(lab, br.validate(lab["smiles"], "C=C"))
    assert flabel == "PASS_FULL"


def test_runs_without_ibond():
    ev = _ev(EXT / "quickff_ethene_gaussian.fchk")
    smi, _ = _smiles(ev, use_ibond=False)
    assert smi == Chem.CanonSmiles("C=C")  # Mayer+valence recover the double bond


def test_mayer_is_critical_for_stretched_radical():
    """Internal CH3 has a synthetic 2.0 A C-H; without Mayer the bond is lost."""
    p = INT / "CH3-HF-freq.fchk"
    ev = _ev(p)
    with_mayer, _ = _smiles(ev)
    without_mayer, _ = _smiles(ev, use_mayer=False)
    assert with_mayer == Chem.CanonSmiles("[CH3]")
    assert without_mayer != Chem.CanonSmiles("[CH3]")  # degrades without Mayer


def test_no_molecule_specific_branches_in_prediction_source():
    src = (ROOT / "analysis_hardcoding_audit" / "blind_recovery.py").read_text()
    pred_section = src.split("def predict(")[1].split("def label_blind")[0]
    # strip the function docstring (it describes, in prose, what it does NOT use)
    if '"""' in pred_section:
        first = pred_section.index('"""')
        second = pred_section.index('"""', first + 3)
        pred_section = pred_section[:first] + pred_section[second + 3:]
    # molecule names must never appear; identity variables must not be used as code
    for token in ("methane", "benzene", "ethene", "ammonia", "peroxide", "CH3", "dvb",
                  "reference", "filename", "stem", "molecule_id"):
        assert token not in pred_section, f"prediction path references '{token}'"
