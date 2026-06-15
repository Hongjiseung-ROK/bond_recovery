from pathlib import Path

from bond_recovery.fchk import read_fchk
from bond_recovery.recovery import recover_pairs


FIXTURE = Path(__file__).resolve().parents[1] / "data" / "raw_fchk" / "methane-gaussian_avogadro.fchk"


def test_read_methane_fchk_trace_check():
    record = read_fchk(FIXTURE)
    assert record.n_electrons == 10
    assert record.n_basis == 17
    assert record.trace_error < 1e-6
    assert len(record.elements) == 5


def test_methane_recovered_bonds():
    record = read_fchk(FIXTURE)
    pairs, summary = recover_pairs(record)
    recovered = [pair for pair in pairs if pair.recovered_bond]
    assert len(recovered) == 4
    assert summary.n_recovered_bonds == 4
    assert all(pair.element_i == "C" or pair.element_j == "C" for pair in recovered)

