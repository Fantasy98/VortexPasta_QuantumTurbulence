#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
casefile="${1:?Usage: ./run.sh cases/CASE.toml [new_segment_name [checkpoint.jls [end_time]]]}"
label="${2:-$(basename "$casefile" .toml)}"
exec python3 monitor.py --threads 4 --seconds 1200 "$label" dynamics.jl "$@"
