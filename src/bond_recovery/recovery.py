"""Bond-index recovery from parsed FChk data."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .fchk import FchkRecord


COVALENT_RADII = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05, "Cl": 1.02}


@dataclass(frozen=True)
class BondPair:
    file: str
    title: str
    method: str
    basis: str
    atom_i: int
    atom_j: int
    element_i: str
    element_j: str
    distance_angstrom: float
    mayer_bond_order: float
    mulliken_overlap_population: float
    connectivity_bond: bool
    geometry_bond_1p20: bool
    recovered_bond: bool


@dataclass(frozen=True)
class RecoverySummary:
    file: str
    title: str
    method: str
    basis: str
    n_atoms: int
    n_pairs: int
    n_basis: int
    n_electrons: int
    spin_treatment: str
    trace_ps: float
    trace_error: float
    basis_trace_error: float
    overlap_source: str
    n_connectivity_bonds: int
    n_geometry_bonds: int
    n_recovered_bonds: int
    n_mayer_gt_0p70: int
    max_mayer: float
    median_mayer: float


def distance(record: FchkRecord, atom_i: int, atom_j: int) -> float:
    return float(np.linalg.norm(record.coords_angstrom[atom_i - 1] - record.coords_angstrom[atom_j - 1]))


def geometry_bond(record: FchkRecord, atom_i: int, atom_j: int, scale: float = 1.2) -> bool:
    elem_i = record.elements[atom_i - 1]
    elem_j = record.elements[atom_j - 1]
    cutoff = scale * (COVALENT_RADII.get(elem_i, 0.77) + COVALENT_RADII.get(elem_j, 0.77))
    return distance(record, atom_i, atom_j) <= cutoff


def recover_pairs(record: FchkRecord, recovered_threshold: float = 0.30) -> tuple[list[BondPair], RecoverySummary]:
    p_total = record.density_total
    overlap = record.overlap
    ps_total = p_total @ overlap
    if record.density_spin is not None:
        # Standard open-shell Mayer/Wiberg index (Mayer 1986; Bridgeman 2001):
        #   B_AB = sum[(D S)(D S) + (P^s S)(P^s S)],  D=total, P^s=spin density.
        # This is twice the alpha/beta-only form and reduces to the restricted
        # total-density convention when the spin density is zero.
        ps_spin = record.density_spin @ overlap
        spin_treatment = "unrestricted_total_plus_spin_density"
    else:
        ps_spin = None
        spin_treatment = "restricted_total_density"

    n_atoms = len(record.elements)
    pairs: list[BondPair] = []
    for atom_i in range(1, n_atoms + 1):
        ao_i = [idx for idx, atom in enumerate(record.ao_to_atom) if atom == atom_i]
        for atom_j in range(atom_i + 1, n_atoms + 1):
            ao_j = [idx for idx, atom in enumerate(record.ao_to_atom) if atom == atom_j]
            if ps_spin is not None:
                mayer = sum(
                    ps_total[mu, nu] * ps_total[nu, mu] + ps_spin[mu, nu] * ps_spin[nu, mu]
                    for mu in ao_i
                    for nu in ao_j
                )
            else:
                mayer = sum(ps_total[mu, nu] * ps_total[nu, mu] for mu in ao_i for nu in ao_j)
            mulliken = sum(p_total[mu, nu] * overlap[mu, nu] for mu in ao_i for nu in ao_j)
            pairs.append(
                BondPair(
                    file=record.path.name,
                    title=record.title,
                    method=record.method,
                    basis=record.basis_name,
                    atom_i=atom_i,
                    atom_j=atom_j,
                    element_i=record.elements[atom_i - 1],
                    element_j=record.elements[atom_j - 1],
                    distance_angstrom=distance(record, atom_i, atom_j),
                    mayer_bond_order=float(mayer),
                    mulliken_overlap_population=float(mulliken),
                    connectivity_bond=(atom_i, atom_j) in record.connectivity,
                    geometry_bond_1p20=geometry_bond(record, atom_i, atom_j),
                    recovered_bond=bool(mayer > recovered_threshold),
                )
            )

    mayer_values = np.asarray([pair.mayer_bond_order for pair in pairs], dtype=float)
    summary = RecoverySummary(
        file=record.path.name,
        title=record.title,
        method=record.method,
        basis=record.basis_name,
        n_atoms=n_atoms,
        n_pairs=n_atoms * (n_atoms - 1) // 2,
        n_basis=record.n_basis,
        n_electrons=record.n_electrons,
        spin_treatment=spin_treatment,
        trace_ps=record.trace_ps,
        trace_error=record.trace_error,
        basis_trace_error=record.basis_trace_error,
        overlap_source=record.overlap_source,
        n_connectivity_bonds=len(record.connectivity),
        n_geometry_bonds=sum(pair.geometry_bond_1p20 for pair in pairs),
        n_recovered_bonds=sum(pair.recovered_bond for pair in pairs),
        n_mayer_gt_0p70=sum(pair.mayer_bond_order > 0.70 for pair in pairs),
        max_mayer=float(mayer_values.max()) if len(mayer_values) else 0.0,
        median_mayer=float(np.median(mayer_values)) if len(mayer_values) else 0.0,
    )
    return pairs, summary

