"""RDKit molecule construction and publication-style PNG rendering."""

from __future__ import annotations

from dataclasses import asdict
from math import cos, radians, sin
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import rdchem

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


def _selected_pairs(pairs: list[BondPair], mode: str) -> list[BondPair]:
    if mode == "stage1":
        return [pair for pair in pairs if pair.geometry_bond_1p20]
    if mode == "after":
        return [pair for pair in pairs if pair.recovered_bond]
    return []


def _rotation_matrix(yaw_deg: float = -36.0, pitch_deg: float = 24.0, roll_deg: float = 8.0) -> np.ndarray:
    yaw = radians(yaw_deg)
    pitch = radians(pitch_deg)
    roll = radians(roll_deg)
    rz = np.array([[cos(yaw), -sin(yaw), 0.0], [sin(yaw), cos(yaw), 0.0], [0.0, 0.0, 1.0]])
    rx = np.array([[1.0, 0.0, 0.0], [0.0, cos(pitch), -sin(pitch)], [0.0, sin(pitch), cos(pitch)]])
    ry = np.array([[cos(roll), 0.0, sin(roll)], [0.0, 1.0, 0.0], [-sin(roll), 0.0, cos(roll)]])
    return rz @ rx @ ry


def _project_3d(coords: np.ndarray, width: int, height: int, margin: int = 72) -> list[tuple[float, float, float, float]]:
    centered = coords.astype(float) - coords.astype(float).mean(axis=0)
    rotated = centered @ _rotation_matrix().T
    span = max(float(np.ptp(rotated[:, 0])), float(np.ptp(rotated[:, 1])), float(np.ptp(rotated[:, 2])), 0.7)
    camera_distance = max(5.0, span * 4.2)
    perspective = camera_distance / (camera_distance - rotated[:, 2])
    raw_xy = np.column_stack((rotated[:, 0] * perspective, -rotated[:, 1] * perspective))
    raw_span_x = max(float(np.ptp(raw_xy[:, 0])), 0.1)
    raw_span_y = max(float(np.ptp(raw_xy[:, 1])), 0.1)
    scale = min((width - 2 * margin) / raw_span_x, (height - 2 * margin - 42) / raw_span_y)
    center = np.array([width / 2.0, height / 2.0 + 18.0])
    xy = (raw_xy - raw_xy.mean(axis=0)) * scale + center
    depths = rotated[:, 2]
    depth_min = float(depths.min())
    depth_span = max(float(depths.max() - depths.min()), 1e-6)
    return [
        (float(xy[idx, 0]), float(xy[idx, 1]), float(depths[idx]), float((depths[idx] - depth_min) / depth_span))
        for idx in range(len(coords))
    ]


def _hex_to_rgb(color: str) -> tuple[int, int, int]:
    color = color.lstrip("#")
    return int(color[0:2], 16), int(color[2:4], 16), int(color[4:6], 16)


def _rgb_to_hex(rgb: tuple[int, int, int]) -> str:
    return f"#{rgb[0]:02x}{rgb[1]:02x}{rgb[2]:02x}"


def _blend(color: str, target: str, amount: float) -> str:
    base_rgb = _hex_to_rgb(color)
    target_rgb = _hex_to_rgb(target)
    mixed = tuple(int(round(base_rgb[idx] * (1.0 - amount) + target_rgb[idx] * amount)) for idx in range(3))
    return _rgb_to_hex(mixed)


def _atom_radius(element: str, depth_norm: float) -> float:
    base = {"H": 15.0, "C": 22.0, "N": 22.0, "O": 22.0, "F": 21.0, "S": 26.0, "P": 26.0, "Cl": 26.0}.get(element, 22.0)
    return base * (0.88 + 0.18 * depth_norm)


def _font(size: int, bold: bool = False) -> ImageFont.ImageFont:
    names = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for name in names:
        try:
            return ImageFont.truetype(name, size=size)
        except OSError:
            continue
    return ImageFont.load_default()


def _centered_text(draw: ImageDraw.ImageDraw, xy: tuple[float, float], text: str, fill: str, font: ImageFont.ImageFont) -> None:
    bbox = draw.textbbox((0, 0), text, font=font)
    width = bbox[2] - bbox[0]
    height = bbox[3] - bbox[1]
    draw.text((xy[0] - width / 2.0, xy[1] - height / 2.0), text, fill=fill, font=font)


def _draw_sphere(
    draw: ImageDraw.ImageDraw,
    x: float,
    y: float,
    radius: float,
    color: str,
    label: str,
    label_font: ImageFont.ImageFont,
) -> None:
    shadow = (x + radius * 0.16, y + radius * 0.20)
    draw.ellipse(
        (shadow[0] - radius * 0.88, shadow[1] - radius * 0.62, shadow[0] + radius * 0.88, shadow[1] + radius * 0.62),
        fill="#d1d5db",
    )
    for step in range(14, 0, -1):
        factor = step / 14.0
        shade = _blend(color, "#111827", (1.0 - factor) * 0.34)
        rr = radius * factor
        draw.ellipse((x - rr, y - rr, x + rr, y + rr), fill=shade)
    highlight_r = radius * 0.32
    draw.ellipse(
        (
            x - radius * 0.45 - highlight_r,
            y - radius * 0.52 - highlight_r,
            x - radius * 0.45 + highlight_r,
            y - radius * 0.52 + highlight_r,
        ),
        fill=_blend(color, "#ffffff", 0.72),
    )
    text_color = "#111827" if label in {"H", "F", "Cl"} else "#ffffff"
    _centered_text(draw, (x, y + radius * 0.02), label, text_color, label_font)


def _draw_bond(
    draw: ImageDraw.ImageDraw,
    p1: tuple[float, float, float, float],
    p2: tuple[float, float, float, float],
    color: str,
    width_px: int,
    dashed: bool = False,
) -> None:
    x1, y1, *_ = p1
    x2, y2, *_ = p2
    if dashed:
        segments = 12
        for idx in range(segments):
            if idx % 2:
                continue
            a = idx / segments
            b = min((idx + 0.72) / segments, 1.0)
            sx = x1 + (x2 - x1) * a
            sy = y1 + (y2 - y1) * a
            ex = x1 + (x2 - x1) * b
            ey = y1 + (y2 - y1) * b
            draw.line((sx, sy, ex, ey), fill="#ffffff", width=width_px + 5)
            draw.line((sx, sy, ex, ey), fill=color, width=width_px)
        return
    draw.line((x1, y1, x2, y2), fill="#ffffff", width=width_px + 6)
    draw.line((x1, y1, x2, y2), fill=_blend(color, "#111827", 0.32), width=width_px + 2)
    draw.line((x1, y1, x2, y2), fill=color, width=width_px)


def projected_svg(record: FchkRecord, pairs: list[BondPair], mode: str, width: int = 300, height: int = 260) -> str:
    """Return a compact metadata SVG placeholder; production figures are PNG."""
    mol = build_mol(record, pairs, mode)
    title = {"before": "Before: atoms only", "stage1": "Stage 1: geometry candidates", "after": "After: recovered Lewis-style bonds"}[mode]
    return (
        f'<svg viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-label="{title}">'
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="#fbfcfd" stroke="#d9dee5" rx="8"/>'
        f'<text x="12" y="24" font-size="13" font-weight="700" fill="#1d252d">{title}</text>'
        f'<text x="12" y="{height - 18}" font-size="10" fill="#66727f">RDKit Mol atoms={mol.GetNumAtoms()} bonds={mol.GetNumBonds()}</text>'
        + "</svg>"
    )


def _render_panel(record: FchkRecord, pairs: list[BondPair], mode: str, width: int, height: int) -> Image.Image:
    mol = build_mol(record, pairs, mode)
    selected_pairs = _selected_pairs(pairs, mode)
    ui_scale = width / 560.0
    title_font = _font(max(12, int(18 * ui_scale)), bold=True)
    footer_font = _font(max(9, int(12 * ui_scale)))
    atom_font = _font(max(10, int(15 * ui_scale)), bold=True)
    index_font = _font(max(8, int(10 * ui_scale)))
    image = Image.new("RGB", (width, height), "#fbfcfd")
    draw = ImageDraw.Draw(image)
    for y in range(height):
        shade = int(252 - 7 * (y / max(height - 1, 1)))
        draw.line((0, y, width, y), fill=(shade, shade + 1, min(255, shade + 3)))
    title = {"before": "Before: atoms only", "stage1": "Stage 1: geometry candidates", "after": "After: recovered Lewis-style bonds"}[mode]
    draw.text((22 * ui_scale, 18 * ui_scale), title, fill="#111827", font=title_font)

    projected = _project_3d(record.coords_angstrom, width, height, margin=int(76 * ui_scale))
    element_fill = {
        "H": "#ffffff",
        "C": "#2f3740",
        "N": "#2457a6",
        "O": "#b42318",
        "F": "#87c5d6",
        "S": "#d0a21b",
        "P": "#bf5b17",
        "Cl": "#53a653",
    }

    bond_items = [((projected[pair.atom_i - 1][2] + projected[pair.atom_j - 1][2]) / 2.0, pair) for pair in selected_pairs]
    for _, pair in sorted(bond_items):
        if mode == "after":
            color = "#12805c" if pair.mayer_bond_order > 0.70 else "#6b4ea0"
            line_width = max(5, min(16, int(round(4 + 7 * max(pair.mayer_bond_order, 0.0)))))
            dashed = False
        else:
            color = "#b15d00"
            line_width = 5
            dashed = True
        _draw_bond(draw, projected[pair.atom_i - 1], projected[pair.atom_j - 1], color, max(2, int(line_width * ui_scale)), dashed=dashed)

    atom_items = [(projected[idx - 1][2], idx, element) for idx, element in enumerate(record.elements, start=1)]
    for _, idx, element in sorted(atom_items):
        x, y, _, depth_norm = projected[idx - 1]
        radius = _atom_radius(element, depth_norm) * ui_scale
        _draw_sphere(draw, x, y, radius, element_fill.get(element, "#f4f6f8"), element, atom_font)
        _centered_text(draw, (x, y + radius + 10 * ui_scale), str(idx), "#66727f", index_font)

    if mode == "after":
        footer = f"Mayer > 0.30 shown; line width proportional to bond order | atoms={mol.GetNumAtoms()} bonds={mol.GetNumBonds()}"
    elif mode == "stage1":
        footer = f"Distance/radii baseline only | atoms={mol.GetNumAtoms()} bonds={mol.GetNumBonds()}"
    else:
        footer = f"FChk 3D coordinates, no bonds assigned | atoms={mol.GetNumAtoms()} bonds={mol.GetNumBonds()}"
    draw.text((22 * ui_scale, height - 32 * ui_scale), footer, fill="#4b5563", font=footer_font)
    return image


def projected_panel_image(record: FchkRecord, pairs: list[BondPair], mode: str, width: int = 560, height: int = 420) -> Image.Image:
    """Render an anti-aliased third-person 3D PNG panel from FChk coordinates."""
    render_scale = 3
    panel = _render_panel(record, pairs, mode, width * render_scale, height * render_scale)
    return panel.resize((width, height), Image.Resampling.LANCZOS)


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
    canvas.save(output, dpi=(300, 300))


def view_payload(record: FchkRecord, pairs: list[BondPair]) -> dict:
    return {
        "file": record.path.name,
        "before": Chem.MolToMolBlock(build_mol(record, pairs, "before")),
        "stage1": Chem.MolToMolBlock(build_mol(record, pairs, "stage1")),
        "after": Chem.MolToMolBlock(build_mol(record, pairs, "after")),
        "pairs": [asdict(pair) for pair in pairs],
    }
