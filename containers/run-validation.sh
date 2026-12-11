#!/usr/bin/env bash
# shellcheck disable=SC2034 # RT_* arrays and variables are read by runtime.sh (rt_run)
set -euo pipefail
# shellcheck disable=SC1091 # runtime.sh is sourced relative to this script; hook runs without -x
source "$(dirname "${BASH_SOURCE[0]}")/runtime.sh"

SIMTOOLS_PROD_IMAGE=${SIMTOOLS_PROD_IMAGE:-ghcr.io/gammasim/simtools-dev:latest@sha256:d7302522f5ff64a7b5a3c6e813860ee81654309790b991e9d7665f441d8804b0}
if [[ ! "$SIMTOOLS_PROD_IMAGE" =~ @sha256:[0-9a-f]{64}$ ]]; then
  echo "SIMTOOLS_PROD_IMAGE must end with @sha256: and 64 hex digits" >&2
  exit 2
fi
suite=${1:-sources}
output=${2:-obdeect-validation/results/container}
if [[ ! "$suite" =~ ^[a-z0-9-]+$ || ! -f "obdeect-validation/suites/$suite.json" ]]; then
  echo "unknown suite: $suite" >&2
  exit 2
fi
image=${VALIDATION_IMAGE:-obdeect-validation:local}
mode3_image=${MODE3_IMAGE:-obdeect-validation:mode3}
run_image=$image
RT_ENV=()
environment=${ENVIRONMENT:-workspace}
mode3=${MODE3:-0}
case "$suite" in
  camera|camera-release)
    environment=${ENVIRONMENT:-camera}
    mode3=${MODE3:-1}
    ;;
  full)
    mode3=${MODE3:-1}
    ;;
  shower)
    environment=${ENVIRONMENT:-shower}
    ;;
esac
if [[ ! "$environment" =~ ^[a-z0-9-]+$ || ! -f "obdeect-validation/environments/$environment.json" ]]; then
  echo "unknown environment: $environment" >&2
  exit 2
fi

# One-line description of the host CPU (the container cannot see it): model, cores, runtime VM CPUs.
host_description() {
  local text model cores perf eff vm
  if [[ "$(uname)" == Darwin ]]; then
    text=$(sysctl -n machdep.cpu.brand_string 2>/dev/null || echo "unknown CPU")
    if perf=$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null) && eff=$(sysctl -n hw.perflevel1.physicalcpu 2>/dev/null); then
      text="$text ($perf performance + $eff efficiency cores)"
    fi
    vm=$(rt_host_extra)
    if [[ -n "$vm" ]]; then
      text="$text, $vm"
    fi
  else
    model=$(lscpu 2>/dev/null | sed -n 's/^Model name:[[:space:]]*//p' | head -n 1 || true)
    cores=$(nproc 2>/dev/null || echo "?")
    text="${model:-unknown CPU}, $cores cores"
  fi
  printf '%s\n' "$text"
}

if [[ "$mode3" == 1 && "${SKIP_BUILD:-0}" != 1 ]]; then
  hessio_rev=${HESSIO_REV:-604578331f4696703001e4af3b95a19cdcaa3852}
  : "${HESSIO_REPO:?set HESSIO_REPO to a hessio git clone containing $hessio_rev}"
fi

mkdir -p "$output"
output=$(cd "$output" && pwd)
# SKIP_BUILD=1 reuses the images built by an earlier call (several cases one after another).
if [[ "${SKIP_BUILD:-0}" != 1 ]]; then
  rt_build_simtools_prod "$SIMTOOLS_PROD_IMAGE" "$image"
fi
default_simtel_ref=${DEFAULT_SIMTEL_REF:-$(git -C sim_telarray rev-parse --verify "202612-validation-reference^{commit}" 2>/dev/null || true)}
if [[ "$mode3" == 1 && "${SKIP_BUILD:-0}" != 1 ]]; then
  # sim_telarray source is the git tree at SIMTEL_REF (default: the reference build), exported with git archive.
  simtel_ref=${SIMTEL_REF:-202612-validation-reference}
  simtel_commit=$(git -C sim_telarray rev-parse --verify "$simtel_ref^{commit}")
  simtel_src=$(mktemp -d "${TMPDIR:-/tmp}/simtel-src.XXXXXX")
  git -C sim_telarray archive "$simtel_commit" | tar -x -C "$simtel_src"
  # Camera-only array trigger patch (containers/patches/); skipped if it no longer applies
  # (e.g. already included in the reference commit).
  simtel_patch=obdeect-validation/containers/patches/sim_telarray-camera-only-array-trigger.patch
  if patch -p1 -N --dry-run -d "$simtel_src" < "$simtel_patch" >/dev/null 2>&1; then
    patch -p1 -d "$simtel_src" < "$simtel_patch"
  else
    echo "skipping $simtel_patch: does not apply to $simtel_commit" >&2
  fi
  # hessio at HESSIO_REV (pinned), exported with git archive from the clone HESSIO_REPO.
  hessio_src=$(mktemp -d "${TMPDIR:-/tmp}/hessio-src.XXXXXX")
  git -C "$HESSIO_REPO" archive "$hessio_rev" | tar -x -C "$hessio_src"
  rt_build_mode3 "$image" "$mode3_image" "$simtel_src" "$hessio_src" "$simtel_commit" "$hessio_rev"
fi
if [[ "${BUILD_ONLY:-0}" == 1 ]]; then
  exit 0
fi
if [[ "$mode3" == 1 ]]; then
  run_image=$mode3_image
  # Every mode-3 run uses the mode-3 candidate (the performance cases otherwise fall back to the
  # production sim_telarray, which has no camera-only mode).
  RT_ENV=(SIMTEL_CANDIDATE_BINARY=/opt/mode3/sim_telarray)
fi
if [[ "$mode3" == 1 ]]; then
  # The reference commit the run image was built from (also when SKIP_BUILD=1 reuses an image).
  simtel_commit=$(rt_run "$run_image" cat /opt/mode3/REFERENCE_COMMIT)
  RT_ENV+=(SIMTEL_BINARY=/opt/mode3/sim_telarray)
fi
composition='["ctao","2D-table-reflectivity","mirror-scattering-rotation","202611-xyzls-near-horizontal","cherry-pick e038a617"]'
[[ "${simtel_commit:-}" == "$default_simtel_ref" ]] || composition='null'
RT_ENV+=("KEEP_INTERMEDIATE=${KEEP_INTERMEDIATE:-0}")
image_id=$(rt_image_id "$run_image")
host=$(host_description)
RT_ENV+=("OBDEECT_VALIDATION_HOST=$host")
python3 -c 'import json,sys; json.dump({"base_image":sys.argv[1],"derived_image_id":sys.argv[2],"image":sys.argv[3],"sim_telarray_commit":sys.argv[4],"hessio_rev":sys.argv[5],"host":sys.argv[6],"runtime":sys.argv[8],"reference_sim_telarray":{"commit":sys.argv[4],"composition":json.loads(sys.argv[9])}},open(sys.argv[7],"w"),indent=2); open(sys.argv[7],"a").write(chr(10))' \
  "$SIMTOOLS_PROD_IMAGE" "$image_id" "$run_image" "${simtel_commit:-}" "${hessio_rev:-}" "$host" "$output/container.json" "$(rt_describe)" "$composition"
# Same layout as the development container: checkouts read-only, results writable.
models=${VALIDATION_MODELS_DIR:-simulation-models-dev}
RT_MOUNTS=("$PWD/obdeect-validation:/validation:ro"
           "$PWD/sim_telarray:/reference:ro"
           "$(cd "$models" && pwd):/models:ro")
corsika_data=${CORSIKA_DATA:-corsika7-interaction-tables/interaction-tables}
if [[ -d "$corsika_data" ]]; then
  RT_MOUNTS+=("$(cd "$corsika_data" && pwd):/corsika-data:ro")
fi
if [[ "$suite" == shower ]]; then
  shower_input=${SHOWER_INPUT_DIR:-obdeect-validation/results/shower-calibration}
  if [[ ! -d "$shower_input" ]]; then
    echo "shower input directory does not exist: $shower_input; see README.md for preparation" >&2
    exit 2
  fi
  RT_MOUNTS+=("$(cd "$shower_input" && pwd):/shower-input:ro")
fi
# CPUS=0 pins the container to one core (podman/docker --cpuset-cpus, apptainer taskset; 0,1 for two);
# unset: all cores.
RT_CPUS=${CPUS:-}
# CASE=cases/performance/air-shower.json runs that one case instead of the suite.
resume=()
[[ "${RESUME:-0}" == 1 ]] && resume=(--resume)
if [[ -n "${CASE:-}" ]]; then
  select=(--case "/validation/$CASE")
else
  select=(--suite "/validation/suites/$suite.json")
fi
# VARIANT=null or VARIANT=injection runs the null or injection variant of the cases.
# RESUME=1 keeps the passed cases of an earlier run in the same output directory.
# KEEP_INTERMEDIATE=1 keeps photon streams and event files (otherwise removed after each case).
# Host tools (for example perf and FlameGraph): VALIDATION_EXTRA_MOUNTS="src:dst:ro src2:dst2:ro",
# VALIDATION_EXTRA_ENV="PATH=/tools/bin:/usr/bin ...". The container keeps its own environment otherwise.
for _extra in ${VALIDATION_EXTRA_MOUNTS:-}; do RT_MOUNTS+=("$_extra"); done
for _extra in ${VALIDATION_EXTRA_ENV:-}; do RT_ENV+=("$_extra"); done
RT_MOUNTS+=("$output:/results:rw")
rt_run "$run_image" \
  obdeect-validate run \
    "${select[@]}" \
    --environment "/validation/environments/$environment.json" \
    ${VARIANT:+--variant "$VARIANT"} \
    ${resume[@]+"${resume[@]}"} \
    --output /results --non-interactive
