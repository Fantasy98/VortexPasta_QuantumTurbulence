#!/usr/bin/env bash
set -euo pipefail

case_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
julia_bin="${JULIA_BIN:-julia}"
threads="${VORTEX_THREADS:-8}"

usage() {
    cat <<'EOF'
Usage: ./run.sh [--check | --help]
  No arguments: start the simulation in a new runs/run_<UTC timestamp>_<suffix> directory.
  --check:      check packages, case parameters and restart checkpoint without starting a simulation.
  --help:       print this help without invoking Julia.

Optional environment variables: VORTEX_THREADS=8, JULIA_BIN=julia
Edit the CASE block in run_eps800_nres128_ngrid64.jl to change simulation parameters.
The CASE.restart and CASE.nrun settings choose the continuation; CASE.tsim is additional time.
EOF
}

if (( $# > 1 )); then usage >&2; exit 2; fi
case "${1:-}" in
    --help|-h) usage; exit 0 ;;
    --check)
        exec "$julia_bin" --startup-file=no --compiled-modules=existing \
            --project="$case_dir" --threads=1 "$case_dir/check_setup.jl"
        ;;
    '') ;;
    *) usage >&2; exit 2 ;;
esac

case "$threads" in
    ''|*[!0-9]*|0*) echo 'VORTEX_THREADS must be a positive integer without leading zeros.' >&2; exit 2 ;;
esac
if (( threads > $(getconf _NPROCESSORS_ONLN) )); then
    echo 'VORTEX_THREADS exceeds the available logical CPUs.' >&2
    exit 2
fi
command -v "$julia_bin" >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

mkdir -p -- "$case_dir/runs"
run_dir="$(mktemp -d "$case_dir/runs/run_$(date -u +%Y%m%dT%H%M%SZ)_XXXXXX")"
# Preserve the exact inputs and package versions alongside each run's outputs.
cp -- "$case_dir/run_eps800_nres128_ngrid64.jl" \
    "$case_dir/Project.toml" "$case_dir/Manifest.toml" "$run_dir/"
cd -- "$run_dir"
printf 'Output directory: %s\nJulia threads: %s\n' "$run_dir" "$threads"
"$julia_bin" --startup-file=no --compiled-modules=existing \
    --project="$run_dir" --threads="$threads" run_eps800_nres128_ngrid64.jl \
    2>&1 | tee run.log
