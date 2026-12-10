#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
# An assigned active copy is required. monitor.py preserves completed clocks/runs.
mode="${1:-all}"
case "$mode" in
  frozen)
    python3 monitor.py --seconds 600 frozen frozen.jl
    python3 monitor.py --seconds 600 velocity_refinement refine_velocity.jl
    python3 monitor.py --seconds 1200 frozen_geometry python3 analyze_frozen.py
    python3 monitor.py --seconds 300 shape_peaks python3 shape_peaks.py
    python3 monitor.py --seconds 600 initial_event_audit event_audit.jl source resolved_a resolved_b resolved_a_zero_native resolved_b_zero_native
    ;;
  one)
    python3 monitor.py --seconds 600 one_step_comparison evolve.jl cases/resolved_a_native_one.toml cases/resolved_a_native_half.toml cases/resolved_b_native_one.toml cases/resolved_b_native_half.toml cases/resolved_a_fixed_one.toml cases/resolved_a_fixed_half.toml cases/resolved_b_fixed_one.toml cases/resolved_b_fixed_half.toml
    python3 monitor.py --seconds 600 one_step_geometry python3 analyze_runs.py one
    ;;
  short)
    python3 validate_selection.py short
    python3 monitor.py --seconds 600 fixed_short evolve.jl cases/resolved_a_fixed_short.toml cases/resolved_b_fixed_short.toml
    python3 monitor.py --seconds 600 short_geometry python3 analyze_runs.py short
    python3 monitor.py --seconds 300 short_endpoint_fields endpoint_fields.jl resolved_a_fixed_short resolved_b_fixed_short
    ;;
  requested)
    python3 validate_selection.py requested
    python3 monitor.py --seconds 1200 requested_a evolve.jl cases/resolved_a_fixed_requested.toml
    python3 monitor.py --seconds 1200 requested_b evolve.jl cases/resolved_b_fixed_requested.toml
    python3 monitor.py --seconds 600 requested_geometry python3 analyze_runs.py requested
    python3 monitor.py --seconds 300 requested_endpoint_fields endpoint_fields.jl resolved_a_fixed_requested resolved_b_fixed_requested
    EVENT_AUDIT_FILE=installed_endpoint_event_audit.toml python3 monitor.py --seconds 600 endpoint_event_audit event_audit.jl resolved_a_fixed_requested resolved_b_fixed_requested
    ;;
  controls)
    python3 monitor.py --seconds 600 encounter_halfdt evolve.jl cases/resolved_a_fixed_requested_halfdt.toml
    python3 monitor.py --seconds 300 history_export history_geometry.jl
    python3 monitor.py --seconds 900 common_history_geometry python3 history_geometry.py
    python3 monitor.py --seconds 300 timestep_control python3 timestep_control.py
    python3 monitor.py --seconds 300 halfdt_endpoint_fields endpoint_fields.jl resolved_a_fixed_requested_halfdt
    python3 monitor.py --seconds 180 instrumentation_check instrumentation_check.jl
    ;;
  all)
    bash run_comparison.sh frozen
    bash run_comparison.sh one
    bash run_comparison.sh short
    # Cost/accuracy/event gates may stop here; no automatic budget extension.
    bash run_comparison.sh requested
    bash run_comparison.sh controls
    python3 monitor.py --seconds 120 derived_plots python3 plots_tables.py
    ;;
  *) echo 'Usage: bash run_comparison.sh [frozen|one|short|requested|controls|all]' >&2; exit 2 ;;
esac
