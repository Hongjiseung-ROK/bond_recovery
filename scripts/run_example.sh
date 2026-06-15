#!/usr/bin/env bash
set -euo pipefail

python -m bond_recovery.cli all --input data/raw_fchk --output outputs

