#!/usr/bin/env bash
# One HTCondor job: one case (and optional variant null|injection) in the apptainer image.
# Arguments: CASE_ID [VARIANT]. Environment (from cases.sub): SIF, VALIDATION, REFERENCE, MODELS, OUT,
# CASEDIR, optional CORSIKA_DATA. Result: $OUT/<gate|variant>/<case id>/ (a one-case run directory).
set -euo pipefail
case_id=$1; variant=${2:-}
run_dir=$OUT/${variant:-gate}/$case_id
mkdir -p "$run_dir/.tmp"
binds=(--bind "$VALIDATION:/validation:ro" --bind "$MODELS:/models:ro" --bind "$run_dir:/results"
       --bind "$CASEDIR:/cases:ro" --bind "$REFERENCE:/reference:ro" --bind "$run_dir/.tmp:/tmp"
       --bind "$OUT/${variant:-gate}:/chunks:ro")  # chunk results of the variant (merge cases)
[[ -n "${CORSIKA_DATA:-}" ]] && binds+=(--bind "$CORSIKA_DATA:/corsika-data:ro")
# The job is allotted request_cpus cores on a shared 32-core node: keep the numerical libraries to them.
threads="${THREADS:-2}"
exec apptainer exec --cleanenv --containall "${binds[@]}" \
  --env SIMTEL_BINARY=/opt/mode3/sim_telarray --env SIMTEL_CANDIDATE_BINARY=/opt/mode3/sim_telarray \
  --env OMP_NUM_THREADS="$threads" --env OPENBLAS_NUM_THREADS="$threads" --env MKL_NUM_THREADS="$threads" \
  --env NUMBA_NUM_THREADS="$threads" --env NUMEXPR_NUM_THREADS="$threads" \
  --env KEEP_INTERMEDIATE=0 --env PYTHONPATH=/validation/src --env "OBDEECT_VALIDATION_HOST=HTCondor $(hostname)" \
  "$SIF" obdeect-validate run --case "/cases/$case_id.json" \
  --environment /validation/environments/workspace.json --output /results --non-interactive \
  ${variant:+--variant "$variant"}
