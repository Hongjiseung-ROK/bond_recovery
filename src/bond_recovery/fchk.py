"""Gaussian formatted-checkpoint parsing utilities."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

try:
    from pyscf import gto
except Exception:  # pragma: no cover
    gto = None


BOHR_TO_ANG = 0.529177210903
Z_TO_ELEM = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl"}


@dataclass(frozen=True)
class FchkRecord:
    path: Path
    title: str
    method: str
    basis_name: str
    elements: list[str]
    coords_bohr: np.ndarray
    coords_angstrom: np.ndarray
    n_basis: int
    n_electrons: int
    n_alpha: int
    n_beta: int
    density_total: np.ndarray
    density_spin: np.ndarray | None
    ao_to_atom: list[int]
    connectivity: set[tuple[int, int]]
    overlap: np.ndarray
    overlap_source: str
    trace_ps: float
    trace_error: float
    basis_trace_error: float
    mo_trace_error: float
    basis_failure: str


def scalar(text: str, name: str, cast=int):
    match = re.search(rf"^{re.escape(name)}\s+[A-Z]\s+(-?\d+(?:\.\d+(?:[DEde][+-]?\d+)?)?)\s*$", text, re.M)
    if not match:
        return None
    token = match.group(1).replace("D", "E").replace("d", "e")
    return cast(float(token)) if cast is int else cast(token)


def array(text: str, name: str, cast=float):
    match = re.search(rf"^{re.escape(name)}\s+[A-Z]\s+N=\s*(\d+)\s*$", text, re.M)
    if not match:
        return None
    n_values = int(match.group(1))
    values = []
    for line in text[match.end() :].splitlines():
        if re.match(r"^[A-Za-z0-9*()/ -].*\s+[A-Z]\s+(?:N=|[-+]?\d)", line):
            break
        for token in line.split():
            values.append(int(token) if cast is int else float(token.replace("D", "E").replace("d", "e")))
            if len(values) == n_values:
                return values
    return values if len(values) == n_values else None


def unpack_lower(values: list[float], size: int) -> np.ndarray:
    matrix = np.zeros((size, size), dtype=float)
    idx = 0
    for row in range(size):
        for col in range(row + 1):
            matrix[row, col] = values[idx]
            matrix[col, row] = values[idx]
            idx += 1
    return matrix


def parse_header(text: str) -> tuple[str, str, str]:
    lines = text.splitlines()
    title = lines[0].strip() if lines else ""
    fields = lines[1].split() if len(lines) > 1 else []
    method = fields[1] if len(fields) > 1 else ""
    basis = fields[2] if len(fields) > 2 else ""
    return title, method, basis


def ao_map_from_shells(text: str) -> list[int]:
    shell_types = array(text, "Shell types", int)
    shell_atoms = array(text, "Shell to atom map", int)
    if not shell_types or not shell_atoms:
        raise ValueError("missing shell arrays for AO map")
    ao_counts = {0: 1, 1: 3, 2: 6, 3: 10, -2: 5, -3: 7}
    mapping: list[int] = []
    for shell_type, atom in zip(shell_types, shell_atoms):
        count = 4 if shell_type == -1 else ao_counts.get(shell_type)
        if count is None:
            raise ValueError(f"unsupported shell type for AO map: {shell_type}")
        mapping.extend([atom] * count)
    return mapping


def shell_basis_from_fchk(text: str, elements: list[str]) -> dict[str, list]:
    shell_types = array(text, "Shell types", int)
    nprims = array(text, "Number of primitives per shell", int)
    shell_atoms = array(text, "Shell to atom map", int)
    exponents = array(text, "Primitive exponents", float)
    coeffs = array(text, "Contraction coefficients", float)
    p_coeffs = array(text, "P(S=P) Contraction coefficients", float) or [0.0] * len(coeffs or [])
    if not all([shell_types, nprims, shell_atoms, exponents, coeffs]):
        raise ValueError("missing shell basis arrays")

    atom_basis: list[list] = [[] for _ in elements]
    pos = 0
    for shell_type, nprim, atom in zip(shell_types, nprims, shell_atoms):
        primitives = [(exponents[pos + i], coeffs[pos + i], p_coeffs[pos + i]) for i in range(nprim)]
        pos += nprim
        if shell_type == -1:
            atom_basis[atom - 1].append([0] + [[exp, c_s] for exp, c_s, _ in primitives])
            atom_basis[atom - 1].append([1] + [[exp, c_p] for exp, _, c_p in primitives])
        else:
            atom_basis[atom - 1].append([abs(shell_type)] + [[exp, coeff] for exp, coeff, _ in primitives])

    by_element: dict[str, list] = {}
    for element, basis in zip(elements, atom_basis):
        if element in by_element and repr(by_element[element]) != repr(basis):
            raise ValueError(f"same element {element} has non-identical per-atom basis")
        by_element[element] = basis
    return by_element


def parse_connectivity(text: str, n_atoms: int) -> set[tuple[int, int]]:
    max_bond = scalar(text, "MxBond", int)
    n_bond = array(text, "NBond", int)
    i_bond = array(text, "IBond", int)
    if max_bond is None or n_bond is None or i_bond is None:
        return set()
    pairs: set[tuple[int, int]] = set()
    for atom in range(1, n_atoms + 1):
        start = (atom - 1) * max_bond
        for offset in range(n_bond[atom - 1]):
            other = i_bond[start + offset]
            if other > 0 and other != atom:
                pairs.add(tuple(sorted((atom, other))))
    return pairs


def connectivity_orders(text: str, n_atoms: int) -> dict[tuple[int, int], float]:
    """Parse the FChk IBond/RBond connection table into {(i,j): bond_order}.

    Returns formal bond orders as stored by Gaussian (provenance from the input /
    geom=connectivity). Note: this convention is builder-dependent and NOT a
    reliable formal-order source on its own (e.g. some files store an aromatic
    1.5, others store 1.0 for a genuine double bond). Atom indices are 1-based.
    """
    max_bond = scalar(text, "MxBond", int)
    n_bond = array(text, "NBond", int)
    i_bond = array(text, "IBond", int)
    r_bond = array(text, "RBond", float)
    if max_bond is None or n_bond is None or i_bond is None:
        return {}
    orders: dict[tuple[int, int], float] = {}
    for atom in range(1, n_atoms + 1):
        start = (atom - 1) * max_bond
        for offset in range(n_bond[atom - 1]):
            other = i_bond[start + offset]
            if other > 0 and other != atom:
                order = r_bond[start + offset] if r_bond else 1.0
                orders[tuple(sorted((atom, other)))] = float(order)
    return orders


def overlap_from_mo_coefficients(text: str, n_basis: int) -> np.ndarray:
    coeffs = array(text, "Alpha MO coefficients", float)
    if not coeffs or len(coeffs) != n_basis * n_basis:
        raise ValueError("missing square Alpha MO coefficients for overlap fallback")
    coeff_matrix = np.asarray(coeffs, dtype=float).reshape(n_basis, n_basis).T
    inverse = np.linalg.inv(coeff_matrix)
    return inverse.T @ inverse


def basis_overlap_diagnostic(text: str, elements: list[str], coords_bohr: np.ndarray, n_alpha: int, n_beta: int, density: np.ndarray, n_electrons: int) -> tuple[float, str]:
    if gto is None:
        return math.inf, "PySCF unavailable"
    try:
        mol = gto.Mole()
        mol.atom = [[element, tuple(coords_bohr[i])] for i, element in enumerate(elements)]
        mol.unit = "Bohr"
        mol.basis = shell_basis_from_fchk(text, elements)
        mol.cart = True
        mol.spin = int(n_alpha - n_beta)
        mol.build()
        overlap = mol.intor("int1e_ovlp")
        return float(abs(np.trace(density @ overlap) - n_electrons)), ""
    except Exception as exc:
        return math.inf, f"{type(exc).__name__}: {exc}"


def read_fchk(path: Path) -> FchkRecord:
    text = path.read_text(errors="replace")
    title, method, basis_name = parse_header(text)
    n_atoms = scalar(text, "Number of atoms", int)
    n_basis = scalar(text, "Number of basis functions", int)
    n_electrons = scalar(text, "Number of electrons", int)
    n_alpha = scalar(text, "Number of alpha electrons", int)
    n_beta = scalar(text, "Number of beta electrons", int)
    atom_numbers = array(text, "Atomic numbers", int)
    coords = array(text, "Current cartesian coordinates", float)
    density_values = array(text, "Total SCF Density", float)
    spin_density_values = array(text, "Spin SCF Density", float)
    required = [n_atoms, n_basis, n_electrons, n_alpha, n_beta, atom_numbers, coords, density_values]
    if any(value is None for value in required):
        raise ValueError(f"missing required FChk fields in {path}")

    elements = [Z_TO_ELEM.get(number, str(number)) for number in atom_numbers]
    coords_bohr = np.asarray(coords, dtype=float).reshape(n_atoms, 3)
    density_total = unpack_lower(density_values, n_basis)
    density_spin = unpack_lower(spin_density_values, n_basis) if spin_density_values else None
    overlap_mo = overlap_from_mo_coefficients(text, n_basis)
    trace_ps = float(np.trace(density_total @ overlap_mo))
    trace_error = float(abs(trace_ps - n_electrons))
    basis_trace_error, basis_failure = basis_overlap_diagnostic(
        text, elements, coords_bohr, n_alpha, n_beta, density_total, n_electrons
    )
    return FchkRecord(
        path=path,
        title=title,
        method=method,
        basis_name=basis_name,
        elements=elements,
        coords_bohr=coords_bohr,
        coords_angstrom=coords_bohr * BOHR_TO_ANG,
        n_basis=n_basis,
        n_electrons=n_electrons,
        n_alpha=n_alpha,
        n_beta=n_beta,
        density_total=density_total,
        density_spin=density_spin,
        ao_to_atom=ao_map_from_shells(text),
        connectivity=parse_connectivity(text, n_atoms),
        overlap=overlap_mo,
        overlap_source="mo_coefficient_orthonormality",
        trace_ps=trace_ps,
        trace_error=trace_error,
        basis_trace_error=basis_trace_error,
        mo_trace_error=trace_error,
        basis_failure=basis_failure,
    )

