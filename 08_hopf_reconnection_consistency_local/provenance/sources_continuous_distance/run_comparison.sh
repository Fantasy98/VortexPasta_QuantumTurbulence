#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
checkpoint=../06_hopf_pra_target_local/runs/curvature_floor128/checkpoint_00002833.jls
bash run.sh cases/fast_shared.toml fast_shared "$checkpoint"
bash run.sh cases/distance_shared.toml distance_shared "$checkpoint"
bash run.sh cases/distance_inserted.toml distance_inserted "$checkpoint"
