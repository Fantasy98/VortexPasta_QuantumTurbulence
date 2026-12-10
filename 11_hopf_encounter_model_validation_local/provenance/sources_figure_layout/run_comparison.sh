#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
mode="${1:-all}"
case "$mode" in
  frozen) python3 monitor.py --seconds 1200 frozen frozen.jl ;;
  supplement) python3 monitor.py --seconds 300 supplement supplement.jl ;;
  geometry) python3 monitor.py --seconds 1200 independent_geometry python3 geometry_analysis.py ;;
  analyze) python3 monitor.py --seconds 120 analysis python3 analyze_results.py ;;
  all)
    bash run_comparison.sh frozen
    bash run_comparison.sh supplement
    bash run_comparison.sh geometry
    bash run_comparison.sh analyze
    python3 finalize.py
    ;;
  *) echo 'Usage: bash run_comparison.sh [all|frozen|supplement|geometry|analyze]' >&2; exit 2 ;;
esac
