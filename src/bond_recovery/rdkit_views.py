"""RDKit molecule construction and SVG rendering."""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import rdchem
from PIL import Image, ImageDraw

from .fchk import FchkRecord
from .recovery import BondPair


def build_mol(record: FchkRecord, pairs: list[BondPair], mode: str) -> Chem.Mol:
    """Build an RDKit molecule with a 3D conformer.

    Modes:
    - before: atoms only, no bonds.
    - stage1: geometry-baseline bonds.
    - after: recovered Mayer bonds.
    """
    editable = Chem.RWMol()
    for element in record.elements:
        atom = Chem.Atom(element)
        atom.SetNoImplicit(True)
        editable.AddAtom(atom)

    if mode == "stage1":
        selected = [pair for pair in pairs if pair.geometry_bond_1p20]
    elif mode == "after":
        selected = [pair for pair in pairs if pair.recovered_bond]
    elif mode == "before":
        selected = []
    else:
        raise ValueError(f"unknown molecule mode: {mode}")

    for pair in selected:
        editable.AddBond(pair.atom_i - 1, pair.atom_j - 1, rdchem.BondType.SINGLE)

    mol = editable.GetMol()
    conformer = Chem.Conformer(len(record.elements))
    for idx, coord in enumerate(record.coords_angstrom):
        conformer.SetAtomPosition(idx, (float(coord[0]), float(coord[1]), float(coord[2])))
    mol.AddConformer(conformer)
    mol.SetProp("_Name", f"{record.path.name}:{mode}")
    return mol


def molblock(mol: Chem.Mol) -> str:
    return Chem.MolToMolBlock(mol)


def write_sdf(path: Path, mols: list[Chem.Mol]) -> None:
    writer = Chem.SDWriter(str(path))
    try:
        for mol in mols:
            writer.write(mol)
    finally:
        writer.close()


def projected_svg(record: FchkRecord, pairs: list[BondPair], mode: str, width: int = 300, height: int = 260) -> str:
    """Render a static SVG using the RDKit molecule and its 3D conformer coordinates."""
    mol = build_mol(record, pairs, mode)
    selected_pairs = []
    if mode == "stage1":
        selected_pairs = [pair for pair in pairs if pair.geometry_bond_1p20]
    elif mode == "after":
        selected_pairs = [pair for pair in pairs if pair.recovered_bond]

    coords = record.coords_angstrom
    xs = coords[:, 0]
    ys = coords[:, 1]
    span_x = max(float(xs.max() - xs.min()), 0.1)
    span_y = max(float(ys.max() - ys.min()), 0.1)
    scale = min((width - 70) / span_x, (height - 70) / span_y)
    cx = (float(xs.max() + xs.min())) / 2.0
    cy = (float(ys.max() + ys.min())) / 2.0

    def point(atom_index: int) -> tuple[float, float]:
        coord = coords[atom_index - 1]
        return width / 2 + (float(coord[0]) - cx) * scale, height / 2 - (float(coord[1]) - cy) * scale

    element_fill = {"H": "#ffffff", "C": "#2f3740", "N": "#2457a6", "O": "#b42318", "F": "#87c5d6"}
    lines = []
    for pair in selected_pairs:
        x1, y1 = point(pair.atom_i)
        x2, y2 = point(pair.atom_j)
        if mode == "after":
            stroke = "#1b7f5a" if pair.mayer_bond_order > 0.70 else "#6b4ea0"
            width_px = max(1.5, min(7.0, 1.0 + 5.0 * max(pair.mayer_bond_order, 0.0)))
            dash = ""
        else:
            stroke = "#b15d00"
            width_px = 2.5
            dash = ' stroke-dasharray="6 4"'
        lines.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{stroke}" stroke-width="{width_px:.2f}" opacity="0.82"{dash}/>'
        )

    atoms = []
    for idx, element in enumerate(record.elements, start=1):
        x, y = point(idx)
        fill = element_fill.get(element, "#f4f6f8")
        text = "#1d252d" if element in {"H", "F"} else "#ffffff"
        atoms.append(
            f'<g><circle cx="{x:.2f}" cy="{y:.2f}" r="14" fill="{fill}" stroke="#1d252d" stroke-width="1.2"/>'
            f'<text x="{x:.2f}" y="{y + 4:.2f}" text-anchor="middle" font-size="11" font-weight="700" fill="{text}">{element}</text>'
            f'<text x="{x:.2f}" y="{y + 27:.2f}" text-anchor="middle" font-size="9" fill="#66727f">{idx}</text></g>'
        )

    title = {"before": "Before: atoms only", "stage1": "Stage 1: geometry", "after": "After: Mayer recovered"}[mode]
    return (
        f'<svg viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" '
        f'aria-label="{title}">'
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="#fbfcfd" stroke="#d9dee5" rx="8"/>'
        f'<text x="12" y="22" font-size="13" font-weight="700" fill="#1d252d">{title}</text>'
        + "".join(lines)
        + "".join(atoms)
        + f'<text x="12" y="{height - 12}" font-size="10" fill="#66727f">RDKit Mol atoms={mol.GetNumAtoms()} bonds={mol.GetNumBonds()}</text>'
        + "</svg>"
    )


def projected_panel_image(record: FchkRecord, pairs: list[BondPair], mode: str, width: int = 420, height: int = 340) -> Image.Image:
    """Render a static PNG panel from the FChk 3D conformer coordinates."""
    mol = build_mol(record, pairs, mode)
    selected_pairs = []
    if mode == "stage1":
        selected_pairs = [pair for pair in pairs if pair.geometry_bond_1p20]
    elif mode == "after":
        selected_pairs = [pair for pair in pairs if pair.recovered_bond]

    image = Image.new("RGB", (width, height), "#fbfcfd")
    draw = ImageDraw.Draw(image)
    draw.rounded_rectangle((0, 0, width - 1, height - 1), radius=10, outline="#d9dee5", fill="#fbfcfd")
    title = {"before": "Before: atoms only", "stage1": "Stage 1: geometry", "after": "After: Mayer recovered"}[mode]
    draw.text((14, 12), title, fill="#1d252d")

    coords = record.coords_angstrom
    xs = coords[:, 0]
    ys = coords[:, 1]
    span_x = max(float(xs.max() - xs.min()), 0.1)
    span_y = max(float(ys.max() - ys.min()), 0.1)
    scale = min((width - 100) / span_x, (height - 100) / span_y)
    cx = (float(xs.max() + xs.min())) / 2.0
    cy = (float(ys.max() + ys.min())) / 2.0

    def point(atom_index: int) -> tuple[float, float]:
        coord = coords[atom_index - 1]
        return width / 2 + (float(coord[0]) - cx) * scale, height / 2 - (float(coord[1]) - cy) * scale

    for pair in selected_pairs:
        x1, y1 = point(pair.atom_i)
        x2, y2 = point(pair.atom_j)
        if mode == "after":
            color = "#1b7f5a" if pair.mayer_bond_order > 0.70 else "#6b4ea0"
            line_width = max(2, min(8, int(1 + 5 * max(pair.mayer_bond_order, 0.0))))
        else:
            color = "#b15d00"
            line_width = 3
        draw.line((x1, y1, x2, y2), fill=color, width=line_width)
        if mode == "stage1":
            mid_x = (x1 + x2) / 2
            mid_y = (y1 + y2) / 2
            draw.ellipse((mid_x - 3, mid_y - 3, mid_x + 3, mid_y + 3), fill="#fbfcfd")

    element_fill = {"H": "#ffffff", "C": "#2f3740", "N": "#2457a6", "O": "#b42318", "F": "#87c5d6"}
    for idx, element in enumerate(record.elements, start=1):
        x, y = point(idx)
        fill = element_fill.get(element, "#f4f6f8")
        text_fill = "#1d252d" if element in {"H", "F"} else "#ffffff"
        draw.ellipse((x - 16, y - 16, x + 16, y + 16), fill=fill, outline="#1d252d", width=2)
        draw.text((x - 5, y - 8), element, fill=text_fill)
        draw.text((x - 4, y + 20), str(idx), fill="#66727f")

    draw.text((14, height - 24), f"RDKit Mol atoms={mol.GetNumAtoms()} bonds={mol.GetNumBonds()}", fill="#66727f")
    return image


def comparison_png(record: FchkRecord, pairs: list[BondPair], output: Path) -> None:
    panels = [projected_panel_image(record, pairs, mode) for mode in ("before", "stage1", "after")]
    margin = 18
    width = sum(panel.width for panel in panels) + margin * (len(panels) + 1)
    height = max(panel.height for panel in panels) + margin * 2
    canvas = Image.new("RGB", (width, height), "#f6f7f9")
    x = margin
    for panel in panels:
        canvas.paste(panel, (x, margin))
        x += panel.width + margin
    output.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(output)


def view_payload(record: FchkRecord, pairs: list[BondPair]) -> dict:
    return {
        "file": record.path.name,
        "before": Chem.MolToMolBlock(build_mol(record, pairs, "before")),
        "stage1": Chem.MolToMolBlock(build_mol(record, pairs, "stage1")),
        "after": Chem.MolToMolBlock(build_mol(record, pairs, "after")),
        "pairs": [asdict(pair) for pair in pairs],
    }
