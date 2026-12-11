#!/bin/bash
# Generate a CORSIKA shower input of the performance cases inside the validation image.
#   CORSIKA_DATA=/path/to/corsika7-interaction-tables/interaction-tables \
#     bash obdeect-validation/containers/generate-input.sh gamma-20deg-100-3000GeV-100showers
# CONTAINER_ENGINE=podman|apptainer (apptainer: IMAGE=<sif>). Writes obdeect-validation/inputs/<card>.iact and <card>.corsika.log; prints the SHA-256 for
# fixtures/inputs.json. Run from the workspace root, after BUILD_ONLY=1 run-validation.sh.
set -euo pipefail
card=${1:?card name in fixtures/corsika/, without .card}
: "${CORSIKA_DATA:?set CORSIKA_DATA to the CORSIKA interaction-table directory (UrQMD-1.3.1-xs.dat, ...)}"
engine=${CONTAINER_ENGINE:-$(command -v podman >/dev/null 2>&1 && echo podman || echo apptainer)}
image=${IMAGE:-obdeect-validation:local}   # podman image, or the SIF with CONTAINER_ENGINE=apptainer

mkdir -p obdeect-validation/inputs
if [[ "$engine" == apptainer ]]; then
  # --containall gives a small in-memory /tmp: bind a scratch directory (CONTAINER_TMP) instead.
  scratch=${CONTAINER_TMP:-$PWD/obdeect-validation/inputs/.tmp}; mkdir -p "$scratch"
  apptainer exec --cleanenv --containall --bind "$scratch:/tmp" \
    --bind "$PWD/obdeect-validation:/validation:ro" --bind "$PWD/sim_telarray:/reference:ro" \
    --bind "$PWD/obdeect-validation/inputs:/out" --bind "$CORSIKA_DATA:/corsika-data:ro" \
    --env PYTHONPATH=/validation/src --env CORSIKA_DATA_DIR=/corsika-data \
    --env PATH=/workdir/env/bin:/usr/local/bin:/usr/bin:/bin \
    "$image" bash /validation/containers/generate-input-inner.sh "$card"
else
  podman run --rm \
    --volume "$PWD/obdeect-validation:/validation:ro" \
    --volume "$PWD/sim_telarray:/reference:ro" \
    --volume "$PWD/obdeect-validation/inputs:/out:Z" \
    --volume "$CORSIKA_DATA:/corsika-data:ro" \
    --env PYTHONPATH=/validation/src --env CORSIKA_DATA_DIR=/corsika-data \
    "$image" bash /validation/containers/generate-input-inner.sh "$card"
fi
