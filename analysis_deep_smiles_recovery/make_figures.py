#!/usr/bin/env python
"""Generate molecule and summary figures for the deep SMILES-recovery analysis.

Outputs (PNG, 300 DPI) into analysis_deep_smiles_recovery/figures/:
    recovered_structures.png      2D depictions of the recovered species
    mayer_factor2_correction.png  CH3 C-H Mayer: buggy alpha/beta vs corrected
    method_outcome_heatmap.png    decision label per molecule x method

Run:
    PYTHONPATH=src python analysis_deep_smiles_recovery/make_figures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D

from bond_recovery.fchk import read_fchk

OUTDIR = ROOT / "analysis_deep_smiles_recovery"
FIGDIR = OUTDIR / "figures"
DATA = ROOT / "data" / "raw_fchk"
FIGDIR.mkdir(exist_ok=True)


def corrected_mayer(record) -> dict:
    S, D = record.overlap, record.density_total
    DS = D @ S
    SS = (record.density_spin @ S) if record.density_spin is not None else None
    n = len(record.elements)
    ao = {a: [k for k, at in enumerate(record.ao_to_atom) if at == a] for a in range(1, n + 1)}
    out = {}
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            m = sum(DS[u, v] * DS[v, u] for u in ao[i] for v in ao[j])
            if SS is not None:
                m += sum(SS[u, v] * SS[v, u] for u in ao[i] for v in ao[j])
            out[(i, j)] = float(m)
    return out


# --------------------------------------------------------------------------- #
# Figure 1: recovered structures
# --------------------------------------------------------------------------- #
def fig_recovered_structures():
    items = [
        ("C", "methane  CH4", "PASS_FULL"),
        ("N", "ammonia  H3N", "PASS_FULL"),
        ("OO", "hydrogen peroxide  H2O2", "PASS_FULL"),
        ("[CH3]", "methyl radical  CH3", "PASS_ASSUMPTION"),
    ]
    mols, legends = [], []
    for smi, name, label in items:
        m = Chem.MolFromSmiles(smi)
        Chem.rdDepictor.Compute2DCoords(m)
        mols.append(m)
        legends.append(f"{name}\n{smi}   [{label}]")
    d = rdMolDraw2D.MolDraw2DCairo(960, 300, 240, 300)
    d.drawOptions().legendFontSize = 15
    d.DrawMolecules(mols, legends=legends)
    d.FinishDrawing()
    (FIGDIR / "recovered_structures.png").write_bytes(d.GetDrawingText())


# --------------------------------------------------------------------------- #
# Figure 2: Mayer factor-2 correction on CH3 C-H bonds
# --------------------------------------------------------------------------- #
def fig_mayer_correction():
    files = ["CH3-HF-freq", "CH3-MP2-freq", "CH3-B3LYP-freq", "CH3-XYG3-force",
             "CH3-B2PLYP-freq", "CH3-XYGJOS-force"]
    labels, old_vals, new_vals = [], [], []
    for name in files:
        r = read_fchk(DATA / f"{name}.fchk")
        m = corrected_mayer(r)
        ch = sorted(m[(1, j)] for j in range(2, 5))  # 3 C-H bonds, ascending
        for k, corr in enumerate(ch):
            labels.append(f"{name.replace('-freq','').replace('-force','')}\nC-H#{k+1}")
            new_vals.append(corr)
            old_vals.append(corr / 2.0)  # buggy alpha/beta form

    x = np.arange(len(labels))
    w = 0.4
    fig, ax = plt.subplots(figsize=(13, 5.2))
    ax.bar(x - w / 2, old_vals, w, label="buggy alpha/beta (old recovery.py)", color="#b15d00")
    ax.bar(x + w / 2, new_vals, w, label="corrected total+spin (standard Mayer)", color="#12805c")
    ax.axhline(0.30, ls="--", lw=1, color="#444", label="threshold 0.30")
    ax.axhline(0.70, ls=":", lw=1, color="#444", label="threshold 0.70")
    ax.set_ylabel("Mayer C-H bond order")
    ax.set_title("CH3 C-H Mayer bond orders: factor-2 convention bug vs corrected\n"
                 "(corrected = 2x buggy; the 2.0 A synthetic C-H stays low at HF/MP2)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7)
    ax.legend(loc="upper right", fontsize=9)
    ax.set_ylim(0, 1.1)
    fig.tight_layout()
    fig.savefig(FIGDIR / "mayer_factor2_correction.png", dpi=300)
    plt.close(fig)


# --------------------------------------------------------------------------- #
# Figure 3: method outcome heatmap
# --------------------------------------------------------------------------- #
def fig_method_heatmap():
    df = pd.read_csv(OUTDIR / "method_comparison.csv")
    order = {"PASS_FULL": 3, "PASS_ASSUMPTION": 2, "PARTIAL": 1, "FAIL": 0}
    methods = sorted(df["method"].unique())
    mols = sorted(df["molecule_id"].unique())
    grid = np.full((len(mols), len(methods)), np.nan)
    for i, mol in enumerate(mols):
        for j, meth in enumerate(methods):
            sub = df[(df.molecule_id == mol) & (df.method == meth)]
            if len(sub):
                grid[i, j] = order[sub.iloc[0]["decision_label"]]

    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#c0392b", "#e67e22", "#f1c40f", "#27ae60"])
    fig, ax = plt.subplots(figsize=(11, 8))
    ax.imshow(grid, cmap=cmap, vmin=0, vmax=3, aspect="auto")
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels([m.replace("_", "\n", 1) for m in methods], fontsize=7, rotation=30, ha="right")
    ax.set_yticks(range(len(mols)))
    ax.set_yticklabels(mols, fontsize=8)
    ax.set_title("SMILES-recovery outcome per molecule x method")
    legend = [mpatches.Patch(color=c, label=l) for c, l in
              [("#27ae60", "PASS_FULL"), ("#f1c40f", "PASS_ASSUMPTION"),
               ("#e67e22", "PARTIAL"), ("#c0392b", "FAIL")]]
    ax.legend(handles=legend, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIGDIR / "method_outcome_heatmap.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    fig_recovered_structures()
    fig_mayer_correction()
    fig_method_heatmap()
    print("wrote figures to", FIGDIR.relative_to(ROOT))
