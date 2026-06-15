# Deep SMILES Recovery Analysis

A from-first-principles re-investigation of whether Gaussian `.fchk` / `.chk` /
`.log` data can make **SMILES recovery deterministic**. This supersedes
`../analysis_smiles_recovery/` and corrects two defects that distorted the
earlier conclusion.

> **One-line verdict:** SMILES recovery from FChk is *possible only with extra
> assumptions* — effectively deterministic only for small, neutral, closed-shell,
> single-bonded molecules with physical geometry.

## Recovered structures

The four chemical species in the dataset and their recovery status:

![Recovered structures](figures/recovered_structures.png)

| Species | SMILES | Best method | Decision |
| --- | --- | --- | --- |
| methane | `C` | rdDetermineBonds | **PASS_FULL** |
| ammonia | `N` | rdDetermineBonds | **PASS_FULL** |
| hydrogen peroxide | `OO` | rdDetermineBonds | **PASS_FULL** |
| methyl radical | `[CH3]` | corrected Mayer | PASS_ASSUMPTION (4/6 files) |

Counts over all 19 FChk files: **13 PASS_FULL, 4 PASS_ASSUMPTION, 2 FAIL.**

## Two findings that changed the picture

### 1. The open-shell Mayer values were a factor of 2 too small

`src/bond_recovery/recovery.py` computes the unrestricted Mayer index as
`Σ[(PᵅS)(PᵅS)+(PᵝS)(PᵝS)]`. The standard Mayer/Wiberg open-shell index
(Mayer 2007; Bridgeman 2001) is **twice** that:

```
B_AB = 2·Σ[(PᵅS)(PᵅS)+(PᵝS)(PᵝS)] = Σ[(DS)(DS)+(PˢS)(PˢS)]   (D=total, Pˢ=spin)
```

The restricted (closed-shell) path already used the correct total-density form,
so CH3 was being judged on a scale half that of NH3/H2O2. After the fix, **4 of 6
CH3 files recover `[CH3]`** from electronic data alone.

![Mayer factor-2 correction](figures/mayer_factor2_correction.png)

The two CH3 files that still fail (HF, MP2) do so because their geometry is
**synthetic** (C–H = 1.000 / 1.500 / 2.000 Å exactly); the 2.0 Å bond is
genuinely stretched, so its electronic order is low at HF/MP2 — a data-quality
artifact, not a method limit.

### 2. FChk already carries a formal connectivity + bond-order table

The `IBond` / `RBond` arrays are a formal molecular graph **with** bond orders
(carried from the input / `geom=connectivity`). They are complete for
methane/NH3/H2O2 but **degenerate for CH3** (`MxBond=1`, only one C–H listed) —
which is exactly why CH3 is the hard case. This is provenance data, not
electronic recovery, and cannot be relied on universally.

## Method comparison

Seven methods evaluated per molecule (see `method_comparison.csv`):

![Method outcome heatmap](figures/method_outcome_heatmap.png)

| Method | PASS_FULL | PASS_ASSUMPTION | FAIL |
| --- | --- | --- | --- |
| M1 corrected Mayer (single, t=0.30) | 0 | 17 | 2 |
| M1 corrected Mayer (single, t=0.70) | 0 | 10 | 9 |
| M2 Mayer + valence-constrained order fit | 0 | 16 | 3 |
| **M3 RDKit rdDetermineBonds (xyz2mol)** | **13** | 0 | 6 |
| M4 FChk IBond/RBond | 0 | 13 | 6 |
| M6 hybrid consensus (≥2 routes agree) | 0 | 13 | 6 |

Threshold sensitivity is explicit: going from 0.30 to 0.70 turns 7 more files
into failures (e.g. H2O2 loses its weaker O–H at 0.69), proving **no universal
Mayer threshold maps to formal bonds**.

## Files

| File | Contents |
| --- | --- |
| `deep_smiles_recovery_report.md` | Full report: evidence, capability matrix, verdict, Gaussian workflow recommendations |
| `tool_research_notes.md` | What Chk/FChk, RDKit, xyz2mol, Open Babel, cclib/Multiwfn can and cannot do |
| `web_evidence_table.csv` | Cited sources with URLs, claims, and reliability |
| `file_information_matrix.csv` | Which information field is available in which file type/route |
| `method_comparison.csv` | One row per molecule per method (validation outcomes) |
| `molecule_level_verdict.csv` | One row per molecule (best method, determinism, ambiguities) |
| `deep_recover_smiles.py` | Reproducible recovery script (corrected Mayer + all methods) |
| `make_figures.py` | Reproducible figure generation |
| `figures/` | PNG figures used in this README |

## Reproduce

```bash
# 1. ensure base outputs exist
PYTHONPATH=src python -m bond_recovery.cli all --input data/raw_fchk --output outputs

# 2. run the deep recovery (writes method_comparison.csv, molecule_level_verdict.csv)
PYTHONPATH=src python analysis_deep_smiles_recovery/deep_recover_smiles.py

# 3. regenerate figures
PYTHONPATH=src python analysis_deep_smiles_recovery/make_figures.py
```

## Recommended Gaussian settings for deterministic recovery

Run with `%chk`, `geom=connectivity`, and `pop=nbo`; archive the original builder
`SDF`/`MOL2` and a reference `SMILES`/`InChI`. FChk alone gives reliable
*electronic* bond orders and (if present) a formal table; the SDF/MOL2 + reference
is what makes SMILES truly **deterministic**. Full rationale in the report.

## Honesty constraints

No claim of perfect recovery (2 FAIL, 4 assumption-dependent). Mayer order is
never equated with formal bond order. Weak interactions are not promoted to bonds
without consensus validation. All failures are reported; no reference SMILES was
invented for ambiguous filenames. Every web claim carries a URL in
`web_evidence_table.csv`.
