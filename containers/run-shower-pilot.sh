#!/usr/bin/env bash
# Run from the workspace root with obdeect and obdeect-validation installed.
set -euo pipefail
work=${1:-obdeect-validation/results/shower-calibration}
config=${SHOWER_CONFIG:-obdeect-validation/fixtures/shower/gamma-20deg-1TeV.json}
reference=${SHOWER_REFERENCE:-obdeect-validation/inputs/gamma-20deg-1TeV-calibration.iact}
profile=sim_telarray/cfg/common/atmprof1.dat
mkdir -p "$work"

obdeect stream from-corsika "$reference" > "$work/reference-import.pst"
python -m obdeect_validation.adapters.shower_replay "$work/reference-import.pst" \
    --template "$config" --output "$work/replay.json"
obdeect shower run "$work/replay.json" -o "$work/candidate-emission.pst"

obdeect propagation run --profile "$profile" --site-altitude 2156 \
    --no-extinction --seed 42 --mode weighted --threads 1 \
    -i "$work/reference-import.pst" -o "$work/reference-arrivals.pst"
obdeect propagation run --profile "$profile" --site-altitude 2156 \
    --no-extinction --seed 42 --mode weighted --threads 1 --ground-representation sphere \
    -i "$work/candidate-emission.pst" -o "$work/candidate-arrivals.pst"

python -m obdeect_validation.adapters.corsika_reference_summary \
    --reference "$work/reference-arrivals.pst" --candidate "$work/candidate-arrivals.pst" \
    --output "$work/arrival-comparison.json"

obdeect ray-tracing compile --simulation-models simulation-models --model LSTN-01 \
    --version 7.0.0 --seed 11 --zenith-deg 20 --output "$work/LSTN-01.om"

for branch in reference candidate; do
    obdeect ray-tracing trace-stream --model "$work/LSTN-01.om" --seed 11 --threads 1 \
        --pointing-zenith-deg 20 --pointing-azimuth-deg 180 \
        -i "$work/$branch-arrivals.pst" -o "$work/$branch-focal.pst"
done
python -m obdeect_validation.adapters.shower_focal "$work/reference-focal.pst" \
    "$work/candidate-focal.pst" --focal-length-m 28 --output "$work/focal-comparison.json"

# LSTN-01 production 7.0.0 camera rotation (degrees) and single-mirror class.
printf '1 1 10.893\n2 1 10.893\n3 1 10.893\n' > "$work/camera-map.txt"
obdeect stream to-simtel --camera-map "$work/camera-map.txt" --allow-pending-atmosphere \
    "$work/reference-focal.pst" -o "$work/reference-camera-input.iact"
obdeect stream to-simtel --camera-map "$work/camera-map.txt" --allow-pending-atmosphere \
    --atmprof "$profile" "$work/candidate-focal.pst" -o "$work/candidate-camera-input.iact"
