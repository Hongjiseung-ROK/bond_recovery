#!/usr/bin/env python
"""Medium-scale external validation under blinded prediction + post-hoc references.

Prediction uses analysis_hardcoding_audit/blind_recovery.predict (no filename /
reference / CML / InChI in scope). References (Rzepa opt.cml; unambiguous small
molecules) are touched ONLY after predictions are written.
"""
from __future__ import annotations

import sys
import time
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[0]
sys.path.insert(0, str(ROOT / "analysis_hardcoding_audit"))
sys.path.insert(0, str(ROOT / "src"))

import blind_recovery as br
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

RAW = ROOT / "external_data_medium" / "raw_fchk"
CMLDIR = ROOT / "external_data_medium" / "raw_cml"
OUT = HERE

KNOWN = {  # unambiguous small molecules (validation only)
    "avogadro_methane_gaussian": "C", "quickff_methane_gaussian": "C",
    "pyxdh_H2O2_HF_freq": "OO", "pyxdh_H2O2_B3LYP_freq": "OO",
    "quickff_benzene_gaussian": "c1ccccc1", "quickff_water_gaussian": "O",
    "quickff_ethene_gaussian": "C=C", "quickff_ethanol_gaussian": "CCO",
    "quickff_ethane_gaussian": "CC", "quickff_ammonia_gaussian": "N",
    "quickff_H2_gaussian": "[H][H]",
}


def cml_to_smiles(path: Path):
    if not path.exists():
        return None
    try:
        root = ET.fromstring(path.read_text())
        ns = root.tag.split("}")[0].strip("{") if "}" in root.tag else ""
        tag = (lambda t: f"{{{ns}}}{t}") if ns else (lambda t: t)
        ids, rw = {}, Chem.RWMol()
        for a in root.iter(tag("atom")):
            ids[a.get("id")] = rw.AddAtom(Chem.Atom(a.get("elementType")))
        for b in root.iter(tag("bond")):
            i, j = b.get("atomRefs2").split()
            o = {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE,
                 "3": Chem.BondType.TRIPLE, "A": Chem.BondType.AROMATIC}.get(b.get("order"), Chem.BondType.SINGLE)
            rw.AddBond(ids[i], ids[j], o)
        m = rw.GetMol(); Chem.SanitizeMol(m)
        return Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
    except Exception:
        return None


def validation_reference(stem):
    """Touched ONLY after prediction. Returns (smiles, source) or (None, reason)."""
    if stem in KNOWN:
        return Chem.CanonSmiles(KNOWN[stem]), "unambiguous_name"
    if stem.startswith("rzepa_"):
        rid = stem.split("_")[1]
        smi = cml_to_smiles(CMLDIR / f"rzepa_{rid}_opt.cml")
        return (smi, "opt.cml") if smi else (None, "cml_parse_failed")
    return None, "no_reference (e.g. dvb isomer ambiguous)"


def classify(elements, charge, mult, pred_smiles):
    metals = {"Cr", "Fe", "Cu", "Ni", "Co", "Mn", "Zn", "Ti", "V", "Mo"}
    cls = []
    if any(e in metals for e in elements):
        cls.append("metal-containing")
    if charge != 0:
        cls.append("charged")
    if mult > 1:
        cls.append("radical/open-shell")
    heavy = [e for e in elements if e != "H"]
    het = [e for e in heavy if e not in ("C",)]
    if heavy and len(het) / len(heavy) >= 0.5:
        cls.append("heteroatom-rich")
    arom = unsat = frags = False
    if pred_smiles:
        m = Chem.MolFromSmiles(pred_smiles)
        if m:
            arom = any(b.GetIsAromatic() for b in m.GetBonds())
            unsat = any(b.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE) for b in m.GetBonds())
            frags = len(Chem.GetMolFrags(m)) > 1
    if arom:
        cls.append("aromatic")
    if unsat and not arom:
        cls.append("unsaturated")
    if frags:
        cls.append("disconnected fragments")
    if not cls:
        cls.append("neutral closed-shell")
    return ";".join(cls)


def method_rdkit(ev):
    lines = [str(len(ev["elements"])), "blind"]
    for e, c in zip(ev["elements"], ev["coords"]):
        lines.append(f"{e} {c[0]:.10f} {c[1]:.10f} {c[2]:.10f}")
    mol = Chem.MolFromXYZBlock("\n".join(lines) + "\n")
    if mol is None:
        return None
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=ev["charge"],
                                        allowChargedFragments=(ev["multiplicity"] == 1))
        return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)
    except Exception:
        return None


def method_ibond_direct(ev):
    ib = ev["ibond"]
    if not ib:
        return None
    rw = Chem.RWMol()
    for e in ev["elements"]:
        a = Chem.Atom(e); a.SetNoImplicit(True); rw.AddAtom(a)
    arom = any(abs(o - 1.5) < 1e-6 for o in ib.values())
    for (i, j), o in ib.items():
        if abs(o - 1.5) < 1e-6:
            rw.AddBond(i - 1, j - 1, Chem.BondType.AROMATIC)
            rw.GetAtomWithIdx(i - 1).SetIsAromatic(True); rw.GetAtomWithIdx(j - 1).SetIsAromatic(True)
        else:
            rw.AddBond(i - 1, j - 1, br.BT.get(int(round(o)), Chem.BondType.SINGLE))
    if ev["multiplicity"] > 1:
        br._assign_radicals(rw, ev["multiplicity"] - 1)
    try:
        m = rw.GetMol(); Chem.SanitizeMol(m)
        return Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
    except Exception:
        return None


def method_mayer_threshold(ev, thr=0.30):
    bonds = [(i, j, 1) for (i, j), m in ev["mayer"].items() if m > thr]
    mol = br.build_mol(ev["elements"], ev["coords"], bonds, ev["multiplicity"])
    try:
        m = Chem.Mol(mol); Chem.SanitizeMol(m)
        return Chem.MolToSmiles(Chem.RemoveHs(m), canonical=True)
    except Exception:
        return None


def graph_method(ev, **flags):
    ranked, ncand, mode = br.predict(ev["elements"], ev["coords"], ev["charge"],
                                     ev["multiplicity"], ev["mayer"], ev["ibond"], **flags)
    return (ranked[0][0] if ranked else None), ncand, mode


def smiles_ok(elements, smi):
    if not smi:
        return False
    m = Chem.MolFromSmiles(smi)
    return m is not None and rdMolDescriptors.CalcMolFormula(Chem.AddHs(m)) == br.formula(elements)


def matches(pred, ref):
    if not pred or not ref:
        return None
    try:
        g, r = Chem.MolFromSmiles(pred), Chem.MolFromSmiles(Chem.CanonSmiles(ref))
        return bool(g and r and g.HasSubstructMatch(r) and r.HasSubstructMatch(g))
    except Exception:
        return False


def main():
    files = sorted(RAW.glob("*.fchk"))
    man, field, blind, refval, method_rows, fails, class_rows = [], [], [], [], [], [], []
    evidence = {}

    # ---- field matrix + manifest + load ----
    for p in files:
        stem = p.stem
        text = p.read_text(errors="replace")
        valid = ("Number of atoms" in text) and ("Atomic numbers" in text) and not text.lstrip().startswith("<")
        rec = {"molecule_id": stem, "path": str(p.relative_to(ROOT)), "is_valid_fchk": valid,
               "has_coordinates": "Current cartesian coordinates" in text, "has_charge": "Charge" in text,
               "has_multiplicity": "Multiplicity" in text, "has_total_density": "Total SCF Density" in text,
               "has_spin_density": "Spin SCF Density" in text, "has_mo": "Alpha MO coefficients" in text,
               "has_shell_map": "Shell to atom map" in text, "has_ibond": "IBond" in text,
               "has_rbond": "RBond" in text}
        cml = (stem.startswith("rzepa_") and (CMLDIR / f"rzepa_{stem.split('_')[1]}_opt.cml").exists())
        man.append({"source_id": stem, "source_type": "zenodo_rzepa" if stem.startswith("rzepa") else
                    ("cclib-data" if stem.startswith("cclib") else "github_small"),
                    "local_fchk_path": str(p.relative_to(ROOT)), "has_cml": cml,
                    "expected_reference_available": cml or stem in KNOWN,
                    "file_size_bytes": p.stat().st_size})
        if not valid:
            rec["notes"] = "invalid/HTML"; field.append(rec); continue
        try:
            ev = br.extract_evidence(p)
            evidence[stem] = ev
            rec.update({"n_atoms": len(ev["elements"]), "formula": br.formula(ev["elements"]),
                        "charge": ev["charge"], "multiplicity": ev["multiplicity"],
                        "trace_error": ev["trace_error"], "n_basis": ev["n_basis"],
                        "trace_ok": ev["trace_error"] < 1e-6, "n_ibond_edges": len(ev["ibond"]), "notes": ""})
        except Exception as exc:  # noqa: BLE001
            rec["notes"] = f"parse_failed: {type(exc).__name__}: {exc}"
            fails.append({"molecule_id": stem, "method": "parse", "reason": rec["notes"]})
        field.append(rec)

    # ---- blinded prediction (NO reference/filename) ----
    for stem, ev in evidence.items():
        t0 = time.time()
        ranked, ncand, mode = br.predict(ev["elements"], ev["coords"], ev["charge"],
                                         ev["multiplicity"], ev["mayer"], ev["ibond"])
        dt = time.time() - t0
        lab = br.label_blind(ev["elements"], ev["charge"], ev["multiplicity"], ranked, mode)
        blind.append({"molecule_id": stem, "formula": br.formula(ev["elements"]),
                      "charge": ev["charge"], "multiplicity": ev["multiplicity"],
                      "predicted_smiles": lab["smiles"], "n_candidates": lab["n_candidates"],
                      "blind_label": lab["blind_label"], "blind_reason": lab["blind_reason"],
                      "self_consistent": lab["self_consistent"], "mode": mode, "runtime_s": round(dt, 3)})

    blind_df = pd.DataFrame(blind)
    blind_df.to_csv(OUT / "blinded_predictions.csv", index=False)

    # ---- post-hoc reference validation (references touched here ONLY) ----
    for stem, ev in evidence.items():
        ref, source = validation_reference(stem)
        bl = blind_df[blind_df.molecule_id == stem].iloc[0]
        pred = bl.predicted_smiles
        valinfo = br.validate(pred, ref)
        flabel, freason = br.final_label(
            {"blind_label": bl.blind_label, "blind_reason": bl.blind_reason}, valinfo)
        refval.append({"molecule_id": stem, "predicted_smiles": pred, "reference_smiles": ref or "",
                       "reference_source": source, "exact_match": valinfo["exact_match"],
                       "graph_match": valinfo["graph_match"], "final_label": flabel, "final_reason": freason})
        class_rows.append({"molecule_id": stem,
                           "molecule_class": classify(ev["elements"], ev["charge"], ev["multiplicity"], pred),
                           "final_label": flabel})

    pd.DataFrame(refval).to_csv(OUT / "reference_validation.csv", index=False)

    # ---- method comparison M0..M8 ----
    methods = {
        "M0_rdkit_coordinate": lambda ev: (method_rdkit(ev), None, "rdkit"),
        "M1_geometry_valence": lambda ev: graph_method(ev, use_mayer=False, use_ibond=False),
        "M2_ibond_direct": lambda ev: (method_ibond_direct(ev), None, "ibond"),
        "M3_mayer_threshold": lambda ev: (method_mayer_threshold(ev, 0.30), None, "threshold0.30"),
        "M4_mayer_valence": lambda ev: graph_method(ev, use_ibond=False),
        "M5_full_hybrid": lambda ev: graph_method(ev),
        "M6_hybrid_blind": lambda ev: graph_method(ev),  # identical to M5 by construction
        "M7_hybrid_no_ibond": lambda ev: graph_method(ev, use_ibond=False),
        "M8_hybrid_no_mayer": lambda ev: graph_method(ev, use_mayer=False),
    }
    for stem, ev in evidence.items():
        ref, _ = validation_reference(stem)
        for name, fn in methods.items():
            t0 = time.time()
            try:
                res = fn(ev)
                smi = res[0] if isinstance(res, tuple) else res
                ncand = res[1] if isinstance(res, tuple) else None
            except Exception as exc:  # noqa: BLE001
                smi, ncand = None, None
            dt = time.time() - t0
            ok = smiles_ok(ev["elements"], smi)
            mref = matches(smi, ref)
            method_rows.append({"molecule_id": stem, "method": name, "predicted_smiles": smi or "",
                                "sanitizes_and_formula_ok": ok, "n_candidates": ncand,
                                "matches_reference": mref, "has_reference": ref is not None,
                                "runtime_s": round(dt, 3)})
            if not ok or (ref is not None and mref is False):
                fails.append({"molecule_id": stem, "method": name,
                              "reason": "no_valid_smiles" if not ok else "reference_mismatch",
                              "predicted_smiles": smi or ""})

    mdf = pd.DataFrame(method_rows)
    mdf.to_csv(OUT / "method_comparison_medium.csv", index=False)
    pd.DataFrame(fails).to_csv(OUT / "failure_modes_medium.csv", index=False)
    pd.DataFrame(man).to_csv(OUT / "medium_sources_manifest.csv", index=False)
    pd.DataFrame(field).to_csv(OUT / "file_field_matrix.csv", index=False)

    # ---- ablation summary (per-method validity + ref-match) ----
    abl = mdf.groupby("method").agg(
        valid_rate=("sanitizes_and_formula_ok", "mean"),
        ref_match_rate=("matches_reference", lambda s: s.dropna().mean() if s.notna().any() else float("nan")),
        avg_runtime=("runtime_s", "mean")).reset_index()
    abl.to_csv(OUT / "ablation_medium.csv", index=False)

    # ---- class performance ----
    cdf = pd.DataFrame(class_rows)
    rows = []
    for cls in sorted(set(c for cl in cdf.molecule_class for c in cl.split(";"))):
        sub = cdf[cdf.molecule_class.str.contains(cls, regex=False)]
        vc = sub.final_label.value_counts()
        rows.append({"molecule_class": cls, "n": len(sub),
                     "PASS_FULL": int(vc.get("PASS_FULL", 0)),
                     "PASS_ASSUMPTION": int(vc.get("PASS_ASSUMPTION", 0)),
                     "PARTIAL": int(vc.get("PARTIAL", 0)), "FAIL": int(vc.get("FAIL", 0))})
    pd.DataFrame(rows).to_csv(OUT / "class_performance.csv", index=False)

    # ---- console ----
    print(f"medium molecules: {len(evidence)}/{len(files)} loaded")
    print("\nBlinded prediction + final validation:")
    show = pd.DataFrame(refval).merge(blind_df[["molecule_id", "n_candidates", "mode"]], on="molecule_id")
    print(show[["molecule_id", "predicted_smiles", "reference_source", "final_label"]].to_string(index=False))
    print("\nMethod comparison (valid rate / ref-match rate):")
    print(abl.to_string(index=False))
    print("\nClass performance:")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
