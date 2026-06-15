#!/usr/bin/env python
"""Figures for the expanded SMILES-recovery analysis.

    threshold_sweep.png        precision/recall vs Mayer threshold (open vs closed)
    method_outcome_heatmap.png decision label per molecule x method
    element_pair_separation.png Mayer of reference bonds vs non-bonds per element pair

Run: PYTHONPATH=src python analysis_expanded_smiles_recovery/make_expanded_figures.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

OUT = Path(__file__).resolve().parent
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)


def threshold_sweep():
    s = pd.read_csv(OUT / "threshold_sweep_metrics.csv")
    s = s[s.threshold <= 1.0]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(s.threshold, s.precision, "o-", label="precision (all)", color="#2457a6")
    ax.plot(s.threshold, s.recall, "s-", label="recall (all)", color="#12805c")
    ax.plot(s.threshold, s.recall_closed_shell, "^--", label="recall closed-shell", color="#0a5")
    ax.plot(s.threshold, s.recall_open_shell_CH3, "v--", label="recall open-shell CH3", color="#b15d00")
    ax.axvspan(0.05, 0.10, alpha=0.12, color="red", label="low: over-bonds H2O2")
    ax.set_xlabel("global Mayer threshold")
    ax.set_ylabel("score")
    ax.set_title("No single Mayer threshold is optimal\n"
                 "low threshold over-bonds closed shells; high threshold drops the stretched CH3 C-H")
    ax.set_ylim(0, 1.05)
    ax.legend(fontsize=8, loc="lower center")
    ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(FIG / "threshold_sweep.png", dpi=300); plt.close(fig)


def method_heatmap():
    df = pd.read_csv(OUT / "method_results.csv")
    order = {"PASS_FULL": 3, "PASS_ASSUMPTION": 2, "PARTIAL": 1, "FAIL": 0}
    methods = sorted(df.method.unique())
    mols = sorted(df.molecule_id.unique())
    grid = np.full((len(mols), len(methods)), np.nan)
    for i, mol in enumerate(mols):
        for j, meth in enumerate(methods):
            sub = df[(df.molecule_id == mol) & (df.method == meth)]
            if len(sub):
                grid[i, j] = order[sub.iloc[0].decision_label]
    cmap = ListedColormap(["#c0392b", "#e67e22", "#f1c40f", "#27ae60"])
    fig, ax = plt.subplots(figsize=(13, 8))
    ax.imshow(grid, cmap=cmap, vmin=0, vmax=3, aspect="auto")
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels(methods, fontsize=7, rotation=40, ha="right")
    ax.set_yticks(range(len(mols))); ax.set_yticklabels(mols, fontsize=8)
    ax.set_title("Expanded recovery: outcome per molecule x method "
                 "(E_graph_search is the only method recovering all 19)")
    legend = [mpatches.Patch(color=c, label=l) for c, l in
              [("#27ae60", "PASS_FULL"), ("#f1c40f", "PASS_ASSUMPTION"),
               ("#e67e22", "PARTIAL"), ("#c0392b", "FAIL")]]
    ax.legend(handles=legend, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "method_outcome_heatmap.png", dpi=300); plt.close(fig)


def element_pair_separation():
    p = pd.read_csv(OUT / "atom_pair_feature_table.csv")
    pairs = ["C-H", "H-N", "H-O", "O-O", "H-H"]
    fig, ax = plt.subplots(figsize=(9, 5))
    for k, pair in enumerate(pairs):
        sub = p[p.element_pair == pair]
        bond = sub[sub.is_reference_bond].mayer_corrected
        non = sub[~sub.is_reference_bond].mayer_corrected
        ax.scatter([k - 0.12] * len(bond), bond, color="#12805c", s=28, label="reference bond" if k == 0 else "")
        ax.scatter([k + 0.12] * len(non), non, color="#c0392b", s=22, marker="x", label="non-bond" if k == 0 else "")
    ax.axhline(0.30, ls="--", color="#444", lw=1, label="threshold 0.30")
    ax.axhline(0.15, ls=":", color="#888", lw=1, label="threshold 0.15")
    ax.set_xticks(range(len(pairs))); ax.set_xticklabels(pairs)
    ax.set_ylabel("corrected Mayer bond order")
    ax.set_title("Corrected Mayer separation: reference bonds vs non-bonds per element pair\n"
                 "(the low C-H point at 0.18 is the synthetic 2.0 A CH3 bond)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(FIG / "element_pair_separation.png", dpi=300); plt.close(fig)


if __name__ == "__main__":
    threshold_sweep(); method_heatmap(); element_pair_separation()
    print("wrote figures to", FIG)
