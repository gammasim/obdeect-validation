#!/usr/bin/env bash
# shellcheck disable=SC2034 # RT_* arrays and variables are read by runtime.sh (rt_run)
# Run from the workspace root after producing the matched pilot.
set -euo pipefail

output=${1:-obdeect-validation/results/shower-timing}
image=${SHOWER_BENCHMARK_IMAGE:-obdeect-validation:shower-benchmark}
: "${CORSIKA_DATA:=$PWD/corsika7/run}"
mkdir -p "$output"
output=$(cd "$output" && pwd)
# shellcheck disable=SC1091 # runtime.sh is sourced relative to this script; hook runs without -x
source "$(dirname "${BASH_SOURCE[0]}")/runtime.sh"
RT_MOUNTS=("$PWD/obdeect-validation:/validation:ro"
           "$PWD/obdeect:/obdeect:ro"
           "$PWD/sim_telarray:/reference:ro"
           "$CORSIKA_DATA:/corsika-data:ro"
           "$output:/results:rw")
RT_ENV=(PYTHONPATH=/validation/src CORSIKA_DATA_DIR=/corsika-data SIMTEL_REFERENCE_SOURCE=/reference)
RT_WORKDIR=/results
RT_NO_NETWORK=1
RT_CPU_QUOTA=1
rt_run "$image" python -m obdeect_validation.adapters.shower_benchmark \
      --config /validation/results/shower-calibration/replay.json \
      --card /validation/inputs/gamma-20deg-1TeV-calibration.effective.card \
      --profile /reference/cfg/common/atmprof1.dat \
      --binary /workdir/simulation_software/corsika7/corsika_qgs2_urqmd_flat
