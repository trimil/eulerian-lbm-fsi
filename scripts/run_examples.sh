#!/usr/bin/env bash
# Run the light-weight examples (a few minutes in total on a workstation).
# Usage: scripts/run_examples.sh [--all]   (--all also runs the Turek-Hron cases)
set -euo pipefail
cd "$(dirname "$0")/.."
make -s

cases=(
  examples/01_lid_driven_cavity/ldc_quickstart.cfg
  examples/01_lid_driven_cavity/ldc_disk_G10.cfg
  examples/02_taylor_green/taylor_green_disk.cfg
  examples/04_heavy_disk_translation/translation_r1000.cfg
  examples/05_oscillating_layers/layers_r10.cfg
  examples/06_acoustic_wave/acoustic_N64.cfg
)
if [[ "${1:-}" == "--all" ]]; then
  cases+=(examples/03_turek_hron/turek_fsi2_animation.cfg
          examples/03_turek_hron/turek_fsi2.cfg examples/03_turek_hron/turek_fsi3.cfg)
fi

mkdir -p results
for cfg in "${cases[@]}"; do
  name=$(basename "$cfg" .cfg)
  echo ">>> $name"
  ./lbm "$cfg" > "results/$name.log" 2>&1 && echo "    done  (log: results/$name.log)" \
                                          || echo "    FAILED (see results/$name.log)"
done
