#!/usr/bin/env bash
# One HTCondor job: one case (and optional variant null|injection) in the apptainer image.
# Arguments: CASE_ID [VARIANT]. Environment (from cases.sub): SIF, VALIDATION, REFERENCE, MODELS, OUT,
# CASEDIR, optional CORSIKA_DATA. Result: $OUT/<gate|variant>/<case id>/ (a one-case run directory).
set -euo pipefail
case_id=$1; variant=${2:-}
run_dir=$OUT/${variant:-gate}/$case_id
mkdir -p "$run_dir"
# Work on the node-local scratch of the job (request_disk) and copy the results to the shared file
# system at the end: writing the work files there directly can stall a job for hours.
work_dir=$run_dir
if [[ -n "${_CONDOR_SCRATCH_DIR:-}" ]]; then
  work_dir=$_CONDOR_SCRATCH_DIR/results
  trap 'rm -rf "$work_dir/.tmp"; cp -a "$work_dir/." "$run_dir/"' EXIT
fi
mkdir -p "$work_dir/.tmp"
binds=(--bind "$VALIDATION:/validation:ro" --bind "$MODELS:/models:ro" --bind "$work_dir:/results"
       --bind "$CASEDIR:/cases:ro" --bind "$REFERENCE:/reference:ro" --bind "$work_dir/.tmp:/tmp"
       --bind "$OUT/${variant:-gate}:/chunks:ro")  # chunk results of the variant (merge cases)
[[ -n "${CORSIKA_DATA:-}" ]] && binds+=(--bind "$CORSIKA_DATA:/corsika-data:ro")
# The job is allotted request_cpus cores on a shared 32-core node: keep the numerical libraries to them.
threads="${THREADS:-2}"
# node-local scratch of the job (request_disk) for files too slow to write to the shared file system
if [[ -n "${_CONDOR_SCRATCH_DIR:-}" ]]; then
  mkdir -p "$_CONDOR_SCRATCH_DIR/scratch"
  binds+=(--bind "$_CONDOR_SCRATCH_DIR/scratch:/scratch")
  scratch=(--env SCRATCH_DIR=/scratch)
fi
apptainer exec --cleanenv --containall "${binds[@]}" \
  ${scratch[@]+"${scratch[@]}"} \
  --env SIMTEL_BINARY=/opt/mode3/sim_telarray --env SIMTEL_CANDIDATE_BINARY=/opt/mode3/sim_telarray \
  --env OMP_NUM_THREADS="$threads" --env OPENBLAS_NUM_THREADS="$threads" --env MKL_NUM_THREADS="$threads" \
  --env NUMBA_NUM_THREADS="$threads" --env NUMEXPR_NUM_THREADS="$threads" \
  --env KEEP_INTERMEDIATE=0 --env PYTHONPATH=/validation/src --env "OBDEECT_VALIDATION_HOST=HTCondor $(hostname)" \
  "$SIF" obdeect-validate run --case "/cases/$case_id.json" \
  --environment /validation/environments/workspace.json --output /results --non-interactive \
  ${variant:+--variant "$variant"}
