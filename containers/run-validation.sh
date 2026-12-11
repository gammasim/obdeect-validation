#!/usr/bin/env bash
set -euo pipefail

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
extra_env=()
environment=${ENVIRONMENT:-workspace}
case "$suite" in
  camera|camera-release)
    environment=${ENVIRONMENT:-camera}
    ;;
  shower)
    environment=${ENVIRONMENT:-shower}
    ;;
esac
if [[ ! "$environment" =~ ^[a-z0-9-]+$ || ! -f "obdeect-validation/environments/$environment.json" ]]; then
  echo "unknown environment: $environment" >&2
  exit 2
fi

# Container engine: CONTAINER_ENGINE=podman|apptainer (default: podman if installed, else apptainer).
# With apptainer, the image is a SIF built by containers/apptainer/build-image.sh, given as
# VALIDATION_SIF; no image is built here (SKIP_BUILD is implied).
engine=${CONTAINER_ENGINE:-$(command -v podman >/dev/null 2>&1 && echo podman || echo apptainer)}
case "$engine" in
  podman) ;;
  apptainer)
    : "${VALIDATION_SIF:?set VALIDATION_SIF to the SIF from containers/apptainer/build-image.sh}"
    [[ -f "$VALIDATION_SIF" ]] || { echo "no such file: $VALIDATION_SIF" >&2; exit 2; }
    SKIP_BUILD=1
    ;;
  *) echo "CONTAINER_ENGINE must be podman or apptainer" >&2; exit 2 ;;
esac

# One-line description of the host CPU (the container cannot see it): model, cores, podman VM CPUs.
host_description() {
  local text model cores perf eff vm
  if [[ "$(uname)" == Darwin ]]; then
    text=$(sysctl -n machdep.cpu.brand_string 2>/dev/null || echo "unknown CPU")
    if perf=$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null) && eff=$(sysctl -n hw.perflevel1.physicalcpu 2>/dev/null); then
      text="$text ($perf performance + $eff efficiency cores)"
    fi
    vm=$(podman machine inspect --format '{{.Resources.CPUs}}' 2>/dev/null || true)
    if [[ -n "$vm" ]]; then
      text="$text, podman VM $vm CPUs"
    fi
  else
    model=$(lscpu 2>/dev/null | sed -n 's/^Model name:[[:space:]]*//p' | head -n 1 || true)
    cores=$(nproc 2>/dev/null || echo "?")
    text="${model:-unknown CPU}, $cores cores"
  fi
  printf '%s\n' "$text"
}

hessio_rev=${HESSIO_REV:-604578331f4696703001e4af3b95a19cdcaa3852}
# Reference sim_telarray: the local branch 202612-validation-reference = ctao + 2D-table-reflectivity
# (c89a5d45) + mirror-scattering-rotation (af61df39) + 202611-xyzls-near-horizontal (91612c3c)
# + cherry-pick of e038a617 (2-D table upper envelope; reverted in ctao by baa36819, so the
# 2D-table-reflectivity branch alone no longer contains the code fix).
simtel_ref=${SIMTEL_REF:-65363872913cb8ea533266504a68378a1c23a094}
default_simtel_ref=65363872913cb8ea533266504a68378a1c23a094
if [[ "${SKIP_BUILD:-0}" != 1 ]]; then
  simtel_commit=$(git -C sim_telarray rev-parse --verify "$simtel_ref^{commit}")
fi
if [[ "${SKIP_BUILD:-0}" != 1 ]]; then
  : "${HESSIO_REPO:?set HESSIO_REPO to a hessio git clone containing $hessio_rev}"
fi

# simtools checkout built into the image (default: the workspace checkout, newest main; the native
# camera exporter simtools.camera.backends is in main since simtools PR #2842).
simtools_dir=$(cd "${SIMTOOLS_DIR:-simtools}" && pwd)
simtools_commit=$(git -C "$simtools_dir" rev-parse HEAD 2>/dev/null || echo unknown)
# Version for setuptools-scm inside the image (the simtools .dockerignore excludes .git).
simtools_version=$(git -C "$simtools_dir" describe --tags --long 2>/dev/null \
  | sed -nE 's/^v?([0-9]+(\.[0-9]+)*)-([0-9]+)-g([0-9a-f]+)$/\1.post\3+g\4/p' || true)
simtools_version=${simtools_version:-0.0.0}
mkdir -p "$output"
output=$(cd "$output" && pwd)
# SKIP_BUILD=1 reuses the images built by an earlier call (several cases one after another).
if [[ "${SKIP_BUILD:-0}" != 1 ]]; then
  podman build --rm \
    --ignorefile obdeect-validation/containers/context.ignore \
    --build-context "simtools=$simtools_dir" \
    --build-arg "SIMTOOLS_VERSION=$simtools_version" \
    --build-arg "SIMTOOLS_PROD_IMAGE=$SIMTOOLS_PROD_IMAGE" \
    --file obdeect-validation/containers/Dockerfile.simtools-prod \
    --tag "$image" .
fi
if [[ "${SKIP_BUILD:-0}" != 1 ]]; then
  # sim_telarray source is the git tree at SIMTEL_REF, exported with git archive.
  simtel_src=$(mktemp -d "${TMPDIR:-/tmp}/simtel-src.XXXXXX")
  git -C sim_telarray archive "$simtel_commit" | tar -x -C "$simtel_src"
  # Camera-only array trigger patch (containers/patches/). Applied only if it still applies to
  # SIMTEL_REF; a non-applying patch (e.g. already included in the reference commit) is skipped.
  simtel_patch=obdeect-validation/containers/patches/sim_telarray-camera-only-array-trigger.patch
  if patch -p1 -N --dry-run -d "$simtel_src" < "$simtel_patch" >/dev/null 2>&1; then
    patch -p1 -d "$simtel_src" < "$simtel_patch"
  else
    echo "skipping $simtel_patch: does not apply to $simtel_commit" >&2
  fi
  # hessio at HESSIO_REV (pinned), exported with git archive from the clone HESSIO_REPO.
  hessio_src=$(mktemp -d "${TMPDIR:-/tmp}/hessio-src.XXXXXX")
  git -C "$HESSIO_REPO" archive "$hessio_rev" | tar -x -C "$hessio_src"
  podman build --rm \
    --ignorefile obdeect-validation/containers/context.ignore \
    --build-arg "VALIDATION_IMAGE=$image" \
    --build-arg "SIMTEL_REF=$simtel_commit" \
    --build-arg "HESSIO_REV=$hessio_rev" \
    --build-context "simtel=$simtel_src" \
    --build-context "hessio=$hessio_src" \
    --file obdeect-validation/containers/Dockerfile.mode3 \
    --tag "$mode3_image" .
fi
if [[ "${BUILD_ONLY:-0}" == 1 ]]; then
  exit 0
fi
# Every suite runs with the reference sim_telarray build (mode-3 image): direct sim_telarray runs
# and camera-only (Bypass_Optics=3) runs use the same binary.
run_image=$mode3_image
resume=()
[[ "${RESUME:-0}" == 1 ]] && resume=(--resume)
# The reference commit the run image was built from (also for SKIP_BUILD=1 reusing an image).
if [[ "$engine" == apptainer ]]; then
  run_image=$VALIDATION_SIF
  simtel_commit=$(apptainer exec "$run_image" cat /opt/mode3/REFERENCE_COMMIT)
else
  simtel_commit=$(podman run --rm --entrypoint cat "$run_image" /opt/mode3/REFERENCE_COMMIT)
fi
composition='["ctao","2D-table-reflectivity","mirror-scattering-rotation","202611-xyzls-near-horizontal","cherry-pick e038a617"]'
[[ "$simtel_commit" == "$default_simtel_ref" ]] || composition='null'
extra_env=(--env SIMTEL_BINARY=/opt/mode3/sim_telarray --env SIMTEL_CANDIDATE_BINARY=/opt/mode3/sim_telarray --env "KEEP_INTERMEDIATE=${KEEP_INTERMEDIATE:-0}")
if [[ "$engine" == apptainer ]]; then
  image_id=$(sha256sum "$run_image" | cut -d' ' -f1)
else
  image_id=$(podman image inspect --format '{{.Id}}' "$run_image")
fi
host=$(host_description)
extra_env+=(--env "OBDEECT_VALIDATION_HOST=$host")
python3 -c 'import json,sys; json.dump({"base_image":sys.argv[1],"derived_image_id":sys.argv[2],"image":sys.argv[3],"sim_telarray_commit":sys.argv[4],"hessio_rev":sys.argv[5],"host":sys.argv[6],"simtools_commit":sys.argv[8],"reference_sim_telarray":{"commit":sys.argv[4],"composition":json.loads(sys.argv[9])}},open(sys.argv[7],"w"),indent=2); open(sys.argv[7],"a").write(chr(10))' \
  "$SIMTOOLS_PROD_IMAGE" "$image_id" "$run_image" "$simtel_commit" "$hessio_rev" "$host" "$output/container.json" "$simtools_commit" "$composition"
# Same layout as the development container: checkouts read-only, results writable.
models=${VALIDATION_MODELS_DIR:-simulation-models}
mounts=(--volume "$PWD/obdeect-validation:/validation:ro"
        --volume "$PWD/sim_telarray:/reference:ro"
        --volume "$(cd "$models" && pwd):/models:ro")
corsika_data=${CORSIKA_DATA:-corsika7-interaction-tables/interaction-tables}
if [[ -d "$corsika_data" ]]; then
  mounts+=(--volume "$(cd "$corsika_data" && pwd):/corsika-data:ro")
fi
if [[ "$suite" == shower ]]; then
  shower_input=${SHOWER_INPUT_DIR:-obdeect-validation/results/shower-calibration}
  if [[ ! -d "$shower_input" ]]; then
    echo "shower input directory does not exist: $shower_input; see README.md for preparation" >&2
    exit 2
  fi
  mounts+=(--volume "$(cd "$shower_input" && pwd):/shower-input:ro")
fi
# CPUS=0 pins the container to one core (podman --cpuset-cpus; 0,1 for two); unset: all cores.
# CASE=cases/performance/air-shower.json runs that one case instead of the suite.
# VARIANT=null or VARIANT=injection runs the null or injection variant of the cases.
# RESUME=1 keeps the passed cases of an earlier run in the same output directory.
# KEEP_INTERMEDIATE=1 keeps photon streams and event files (otherwise removed after each case).
if [[ -n "${CASE:-}" ]]; then
  select=(--case "/validation/$CASE")
else
  select=(--suite "/validation/suites/$suite.json")
fi
if [[ "$engine" == apptainer ]]; then
  # Same mounts and environment as podman; the SIF is read-only, results are bound writable.
  binds=()
  for item in "${mounts[@]}"; do [[ "$item" == --volume ]] || binds+=(--bind "$item"); done
  envs=()
  for item in ${extra_env[@]+"${extra_env[@]}"}; do [[ "$item" == --env ]] || envs+=(--env "$item"); done
  # --containall gives a small in-memory /tmp: bind a scratch directory (CONTAINER_TMP) instead.
  scratch=${CONTAINER_TMP:-$output/.tmp}; mkdir -p "$scratch"
  ${CPUS:+taskset -c "$CPUS"} apptainer exec --cleanenv --containall --bind "$scratch:/tmp" "${binds[@]}" "${envs[@]}" \
    --bind "$output:/results" "$run_image" \
    obdeect-validate run \
      "${select[@]}" \
      --environment "/validation/environments/$environment.json" \
      ${VARIANT:+--variant "$VARIANT"} \
      ${resume[@]+"${resume[@]}"} \
      --output /results --non-interactive
  exit
fi
podman run --rm "${mounts[@]}" ${extra_env[@]+"${extra_env[@]}"} \
  ${CPUS:+--cpuset-cpus "$CPUS"} \
  --volume "$output:/results:Z" \
  "$run_image" \
  obdeect-validate run \
    "${select[@]}" \
    --environment "/validation/environments/$environment.json" \
    ${VARIANT:+--variant "$VARIANT"} \
    "${resume[@]}" \
    --output /results --non-interactive
