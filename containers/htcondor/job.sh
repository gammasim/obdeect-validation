#!/usr/bin/env bash
# One HTCondor job: run one case in the apptainer image. Environment (from jobs.sub):
# SIF, VALIDATION (this repository), REFERENCE (sim_telarray checkout), MODELS, OUT, CASEDIR, optional CORSIKA_DATA.
set -euo pipefail
case_id=$1
mkdir -p "$OUT/$case_id"
binds=(--bind "$VALIDATION:/validation:ro" --bind "$MODELS:/models:ro" --bind "$OUT/$case_id:/results"
       --bind "$CASEDIR:/cases:ro" --bind "$REFERENCE:/reference:ro")
[[ -n "${CORSIKA_DATA:-}" ]] && binds+=(--bind "$CORSIKA_DATA:/corsika-data:ro")
# /reference: sim_telarray checkout (cfg/ files); the reference binary itself is in the image.
mkdir -p "$OUT/$case_id/.tmp"
binds+=(--bind "$OUT/$case_id/.tmp:/tmp")
exec apptainer exec --cleanenv --containall "${binds[@]}" \
  --env SIMTEL_BINARY=/opt/mode3/sim_telarray --env SIMTEL_CANDIDATE_BINARY=/opt/mode3/sim_telarray \
  --env KEEP_INTERMEDIATE=0 --env "OBDEECT_VALIDATION_HOST=HTCondor $(hostname)" \
  "$SIF" obdeect-validate run --case "/cases/$case_id.json" \
  --environment /validation/environments/workspace.json --output /results --non-interactive
