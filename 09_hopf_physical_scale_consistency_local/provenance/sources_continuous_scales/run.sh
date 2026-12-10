#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
casefile="${1:?Usage: bash run.sh cases/CASE.toml [new_label]}"
label="${2:-$(basename "$casefile" .toml)}"
exec python3 monitor.py --seconds 1200 "$label" dynamics.jl "$casefile" "$label"
