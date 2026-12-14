#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
bash scripts/install_offline_linux.sh
bash scripts/run_offline.sh python scripts/install_pacbio.py
