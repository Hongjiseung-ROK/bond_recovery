# Agent Instructions

## Scope

These instructions apply to the entire repository.

This repository evaluates whether Gaussian formatted checkpoint (`.fchk`) data can support electronic bond recovery and downstream SMILES reconstruction. Treat the code as a computational chemistry validation project, not a generic molecule drawing utility.

## Repository Layout

- `src/bond_recovery/`: FChk parsing, Mayer/Mulliken recovery, RDKit molecule construction, PNG rendering, CLI.
- `data/raw_fchk/`: bundled Gaussian FChk examples used by the validation workflow.
- `outputs/`: generated recovery CSVs, SDF files, and PNG figures.
- `analysis_smiles_recovery/`: quantitative SMILES recovery validation script, CSV outputs, and report.
- `tests/`: parser and RDKit rendering tests.

## Development Rules

- Keep chemistry claims evidence-based. Do not claim perfect bond or SMILES recovery unless formula, charge, valence, sanitization, and reference checks pass.
- Do not equate Mayer bond order with formal SMILES bond order.
- Treat geometry-only bonds as heuristic baseline data, not electronic bond recovery.
- Treat current SDF files as visualization outputs unless validated separately.
- Preserve generated CSV/report reproducibility. If logic changes, regenerate dependent analysis outputs.
- Avoid adding HTML reports; current deliverables are CSV, Markdown, SDF, and PNG.

## Common Commands

Install locally:

```bash
python -m pip install -e .
```

Run bond recovery and figure generation:

```bash
PYTHONPATH=src python -m bond_recovery.cli all --input data/raw_fchk --output outputs
```

Run SMILES recovery validation:

```bash
python analysis_smiles_recovery/recover_smiles_from_fchk_bonds.py
```

Run tests:

```bash
PYTHONPATH=src python -m pytest -q
```

## Validation Expectations

Before committing changes that affect parser, bond recovery, RDKit molecule generation, SDF output, PNG rendering, or SMILES analysis:

1. Run the unit tests.
2. Regenerate `outputs/` if the main recovery pipeline changed.
3. Regenerate `analysis_smiles_recovery/` outputs if SMILES logic or recovered bond semantics changed.
4. Inspect at least one representative PNG if rendering code changed.

## Interpretation Standards

Use these labels consistently:

- `PASS_FULL`: valid canonical SMILES or bond result with no extra chemistry-specific assumption, passing formula/charge/valence/reference checks where applicable.
- `PASS_ASSUMPTION`: valid and plausible result requiring extra assumptions such as radical placement, formal charge assignment, tautomer choice, or threshold selection.
- `PARTIAL`: connectivity or partial structure is recovered, but formal order, charge, radical, aromaticity, or stereochemistry remains ambiguous.
- `FAIL`: invalid molecule, failed sanitization, formula/charge mismatch, or reference mismatch.

