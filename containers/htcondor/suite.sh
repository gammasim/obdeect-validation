#!/usr/bin/env bash
# One HTCondor job: run a whole suite (optionally a variant) with containers/run-validation.sh and apptainer.
# Arguments: SUITE [VARIANT]. Environment from the submit file: VALIDATION_SIF, VALIDATION_MODELS_DIR,
# CORSIKA_DATA, OUT (output base), WORKSPACE (directory holding obdeect-validation/, sim_telarray/, ...).
set -euo pipefail
suite=$1; variant=${2:-}
out=$OUT/${suite}${variant:+-$variant}
mkdir -p "$out"
cd "$WORKSPACE"
export ENVIRONMENT=workspace CONTAINER_ENGINE=apptainer RESUME=1 CONTAINER_TMP="$out/.tmp"
[[ -n "$variant" ]] && export VARIANT=$variant
exec bash obdeect-validation/containers/run-validation.sh "$suite" "$out"
