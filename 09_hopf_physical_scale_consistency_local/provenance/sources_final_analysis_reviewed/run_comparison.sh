#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
# Existing campaign clocks and outputs are protected by monitor.py and driver.
# See REPRODUCE.txt before use in a separately assigned bounded copy.
mode="${1:-common}"
if [[ "$mode" == common ]]; then
    cases=(physical_original_common physical_inserted_common baseline_original_common baseline_inserted_common physical_original_halfdt_common)
    echo 'Common early-time diagnostic interval: 0.0001. This does not validate a 0.02 continuation.'
elif [[ "$mode" == requested ]]; then
    cases=(physical_original physical_inserted)
    echo 'Requested interval: 0.02, with mandatory additional-event stop. Prior attempt stopped early.'
else
    echo 'Usage: bash run_comparison.sh [common|requested]' >&2
    exit 2
fi
for case in "${cases[@]}"; do
    bash run.sh "cases/$case.toml"
done
