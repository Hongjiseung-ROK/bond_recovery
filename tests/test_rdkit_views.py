from pathlib import Path

from bond_recovery.fchk import read_fchk
from bond_recovery.rdkit_views import build_mol, projected_svg
from bond_recovery.recovery import recover_pairs


FIXTURE = Path(__file__).resolve().parents[1] / "data" / "raw_fchk" / "NH3-HF-freq.fchk"


def test_before_and_after_rdkit_molecules():
    record = read_fchk(FIXTURE)
    pairs, _ = recover_pairs(record)
    before = build_mol(record, pairs, "before")
    after = build_mol(record, pairs, "after")
    assert before.GetNumAtoms() == after.GetNumAtoms() == 4
    assert before.GetNumBonds() == 0
    assert after.GetNumBonds() == 3
    assert before.GetNumConformers() == 1


def test_projected_svg_contains_stage_labels():
    record = read_fchk(FIXTURE)
    pairs, _ = recover_pairs(record)
    svg = projected_svg(record, pairs, "after")
    assert "After: Mayer recovered" in svg
    assert "<svg" in svg

