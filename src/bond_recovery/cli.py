"""Command-line interface for bond recovery."""

from __future__ import annotations

import argparse
from pathlib import Path

from .fchk import read_fchk
from .rdkit_views import build_mol, comparison_png, write_sdf
from .recovery import recover_pairs
import pandas as pd


def run_all(input_dir: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    sdf_dir = output_dir / "sdf"
    figure_dir = output_dir / "figures"
    sdf_dir.mkdir(exist_ok=True)
    figure_dir.mkdir(exist_ok=True)
    records = []
    all_pairs = []
    summaries = []
    pairs_by_file = {}

    for path in sorted(input_dir.glob("*.fchk")):
        record = read_fchk(path)
        if record.trace_error > 1e-6:
            raise RuntimeError(f"{path.name}: trace(P S) error too large: {record.trace_error}")
        pairs, summary = recover_pairs(record)
        records.append(record)
        all_pairs.extend(pairs)
        summaries.append(summary)
        pairs_by_file[record.path.name] = pairs
        write_sdf(
            sdf_dir / f"{path.stem}_views.sdf",
            [
                build_mol(record, pairs, "before"),
                build_mol(record, pairs, "stage1"),
                build_mol(record, pairs, "after"),
            ],
        )
        comparison_png(record, pairs, figure_dir / f"{path.stem}_comparison.png")

    pd.DataFrame([pair.__dict__ for pair in all_pairs]).to_csv(output_dir / "recovered_bonds.csv", index=False)
    pd.DataFrame([summary.__dict__ for summary in summaries]).to_csv(output_dir / "summary.csv", index=False)
    readme_assets = output_dir / "README_assets"
    readme_assets.mkdir(exist_ok=True)
    for name in ["methane-gaussian_avogadro", "NH3-HF-freq", "H2O2-HF-freq"]:
        src = figure_dir / f"{name}_comparison.png"
        if src.exists():
            (readme_assets / src.name).write_bytes(src.read_bytes())
    print(f"Processed {len(records)} FChk files")
    print(f"Wrote figures to {figure_dir}")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Recover and visualize Gaussian FChk bond information.")
    sub = parser.add_subparsers(dest="command")

    all_cmd = sub.add_parser("all", help="Run recovery and render the HTML report.")
    all_cmd.add_argument("--input", type=Path, default=Path("data/raw_fchk"))
    all_cmd.add_argument("--output", type=Path, default=Path("outputs"))

    args = parser.parse_args(argv)
    if args.command in {None, "all"}:
        run_all(args.input, args.output)
    else:
        parser.error(f"unknown command {args.command}")


if __name__ == "__main__":
    main()
