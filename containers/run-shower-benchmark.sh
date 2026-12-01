#!/usr/bin/env bash
# Run from the workspace root after producing the matched pilot.
set -euo pipefail

output=${1:-obdeect-validation/results/shower-timing}
image=${SHOWER_BENCHMARK_IMAGE:-obdeect-validation:shower-benchmark}
: "${CORSIKA_DATA:=$PWD/corsika7/run}"
mkdir -p "$output"
output=$(cd "$output" && pwd)
podman run --rm --pull=never --network=none --cpus=1 \
    --volume "$PWD/obdeect-validation:/validation:ro" \
    --volume "$PWD/obdeect:/obdeect:ro" \
    --volume "$PWD/sim_telarray:/reference:ro" \
    --volume "$CORSIKA_DATA:/corsika-data:ro" \
    --volume "$output:/results:Z" \
    --workdir /results --env PYTHONPATH=/validation/src \
    --env CORSIKA_DATA_DIR=/corsika-data --env SIMTEL_REFERENCE_SOURCE=/reference \
    "$image" python -m obdeect_validation.adapters.shower_benchmark \
      --config /validation/results/shower-calibration/replay.json \
      --card /validation/inputs/gamma-20deg-1TeV-calibration.effective.card \
      --profile /reference/cfg/common/atmprof1.dat \
      --binary /workdir/simulation_software/corsika7/corsika_qgs2_urqmd_flat
