# shellcheck shell=bash
# Container runtime layer for the validation scripts. Sourced, not executed:
#   source "$(dirname "${BASH_SOURCE[0]}")/runtime.sh"
#
# CONTAINER_RUNTIME=podman|docker|apptainer (default: first of these found on PATH).
# Podman and docker use image tags. Apptainer uses SIF files in $VALIDATION_SIF_DIR:
# image 'obdeect-validation:local' is $VALIDATION_SIF_DIR/obdeect-validation-local.sif.
#
# Callers set these before rt_run (all optional):
#   RT_MOUNTS=("src:dst[:ro|:rw]" ...)  bind mounts; rw is the default
#   RT_ENV=("K=V" ...)                  environment variables
#   RT_CPUS="0" or "0,1"                pin to these cores (podman/docker: --cpuset-cpus; apptainer: taskset)
#   RT_CPU_QUOTA=1                      podman/docker --cpus; apptainer pins to core 0 unless RT_CPUS is set
#   RT_WORKDIR=/path                    working directory in the container (apptainer default: /tmp)
#   RT_NO_NETWORK=1                     no network (podman/docker also --pull=never; apptainer --net --network none)
# Then: rt_run IMAGE command [args...]

if [[ -z "${CONTAINER_RUNTIME:-}" ]]; then
  for _rt_candidate in podman docker apptainer; do
    if command -v "$_rt_candidate" >/dev/null 2>&1; then
      CONTAINER_RUNTIME=$_rt_candidate
      break
    fi
  done
  unset _rt_candidate
fi
case "${CONTAINER_RUNTIME:-}" in
  podman | docker | apptainer) ;;
  "")
    echo "no container runtime found: install podman, docker or apptainer, or set CONTAINER_RUNTIME" >&2
    exit 2
    ;;
  *)
    echo "unknown CONTAINER_RUNTIME: $CONTAINER_RUNTIME (use podman, docker or apptainer)" >&2
    exit 2
    ;;
esac
if ! command -v "$CONTAINER_RUNTIME" >/dev/null 2>&1; then
  echo "CONTAINER_RUNTIME=$CONTAINER_RUNTIME but '$CONTAINER_RUNTIME' is not on PATH" >&2
  exit 2
fi

VALIDATION_SIF_DIR=${VALIDATION_SIF_DIR:-${TMPDIR:-/tmp}/obdeect-validation-sif-${USER:-$(id -un)}}
# Node-local caches and temporary files for apptainer (kept if the user set APPTAINER_CACHEDIR).
if [[ -z "${APPTAINER_CACHEDIR:-}" ]]; then
  export APPTAINER_CACHEDIR="$VALIDATION_SIF_DIR/cache"
  export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-$VALIDATION_SIF_DIR/tmp}"
fi

# SIF path of an image tag: obdeect-validation:local -> $VALIDATION_SIF_DIR/obdeect-validation-local.sif
rt_sif_path() {
  local name=${1//[:\/]/-}
  printf '%s/%s.sif\n' "$VALIDATION_SIF_DIR" "$name"
}

# Docker reference for apptainer's Bootstrap: docker. A pinned "name:tag@sha256:..." becomes
# "name@sha256:..."; references without a digest are returned unchanged.
_rt_docker_ref() {
  local ref=$1 name last
  if [[ "$ref" != *@* ]]; then
    printf '%s\n' "$ref"
    return 0
  fi
  name=${ref%%@*}
  last=${name##*/}
  if [[ "$last" == *:* ]]; then
    name=${name%:*}
  fi
  printf '%s@%s\n' "$name" "${ref#*@}"
}

# Split a mount spec "src:dst[:ro|:rw]" into _rt_src, _rt_dst and _rt_mode (default rw).
_rt_parse_mount() {
  local spec=$1 rest
  if [[ "$spec" != *:* ]]; then
    echo "mount must be src:dst[:ro|:rw]: $spec" >&2
    return 2
  fi
  _rt_src=${spec%%:*}
  rest=${spec#*:}
  _rt_dst=${rest%%:*}
  _rt_mode=rw
  if [[ "$rest" == *:* ]]; then
    _rt_mode=${rest#*:}
  fi
  case "$_rt_mode" in
    ro | rw) ;;
    *)
      echo "mount mode must be ro or rw: $spec" >&2
      return 2
      ;;
  esac
}

# Host description part that only the runtime knows (podman VM CPUs on macOS); prints nothing otherwise.
rt_host_extra() {
  local vm
  if [[ "$CONTAINER_RUNTIME" == podman && "$(uname)" == Darwin ]]; then
    vm=$(podman machine inspect --format '{{.Resources.CPUs}}' 2>/dev/null || true)
    if [[ -n "$vm" ]]; then
      printf 'podman VM %s CPUs\n' "$vm"
    fi
  fi
  return 0
}

# "<runtime> <version>", e.g. "podman 4.9.0" or "apptainer 1.5.5".
rt_describe() {
  local version
  version=$("$CONTAINER_RUNTIME" --version 2>/dev/null | head -n 1 | grep -oE '[0-9]+(\.[0-9]+)+' | head -n 1 || true)
  printf '%s %s\n' "$CONTAINER_RUNTIME" "${version:-unknown}"
}

# Image identity: podman/docker image ID; apptainer SHA-256 of the SIF file.
rt_image_id() {
  local tag=$1 sif hash
  if [[ "$CONTAINER_RUNTIME" == apptainer ]]; then
    sif=$(rt_sif_path "$tag")
    hash=$(sha256sum "$sif")
    printf 'sha256:%s\n' "${hash%% *}"
  else
    "$CONTAINER_RUNTIME" image inspect --format '{{.Id}}' "$tag"
  fi
}

# Docker build of FILE (a Dockerfile in the workspace root's context) with context.ignore as its ignore
# file. Docker has no --ignorefile option (podman and buildah do): BuildKit reads <Dockerfile>.dockerignore
# next to the Dockerfile, so context.ignore is copied there for the build and removed afterwards.
_rt_docker_build() {
  local dockerfile=$1
  shift
  local ignore="$dockerfile.dockerignore" status=0
  cp obdeect-validation/containers/context.ignore "$ignore"
  "$CONTAINER_RUNTIME" build --rm "$@" --file "$dockerfile" . || status=$?
  rm -f -- "$ignore"
  return "$status"
}

# Build the simtools-prod image (Dockerfile.simtools-prod) as TAG from BASE_IMAGE.
# Apptainer: the .def file mirrors the Dockerfile; ignore file (context.ignore) is not applied, %files
# copies the listed paths only. Run from the workspace root (%files paths are relative to it).
# The Dockerfile's USER 1000:1000 has no equivalent: apptainer runs as the calling user.
rt_build_simtools_prod() {
  local base=$1 tag=$2 sif def
  if [[ "$CONTAINER_RUNTIME" == docker ]]; then
    _rt_docker_build obdeect-validation/containers/Dockerfile.simtools-prod \
      --build-arg "SIMTOOLS_PROD_IMAGE=$base" \
      --tag "$tag"
    return 0
  fi
  if [[ "$CONTAINER_RUNTIME" != apptainer ]]; then
    "$CONTAINER_RUNTIME" build --rm \
      --ignorefile obdeect-validation/containers/context.ignore \
      --build-arg "SIMTOOLS_PROD_IMAGE=$base" \
      --file obdeect-validation/containers/Dockerfile.simtools-prod \
      --tag "$tag" .
    return 0
  fi
  mkdir -p "$VALIDATION_SIF_DIR"
  VALIDATION_SIF_DIR=$(cd "$VALIDATION_SIF_DIR" && pwd)
  sif=$(rt_sif_path "$tag")
  def=${sif%.sif}.def
  {
    printf 'Bootstrap: docker\nFrom: %s\n' "$(_rt_docker_ref "$base")"
    cat <<'EOF'
%files
    obdeect /opt/obdeect
    simtools /opt/simtools-checkout
    obdeect-validation/pyproject.toml /opt/obdeect-validation/pyproject.toml
    obdeect-validation/src /opt/obdeect-validation/src
    obdeect-validation/cases /opt/obdeect-validation/cases
    obdeect-validation/suites /opt/obdeect-validation/suites
    obdeect-validation/environments /opt/obdeect-validation/environments
    obdeect-validation/fixtures /opt/obdeect-validation/fixtures

%post
    set -e
    python -m pip uninstall -y obdeect && python -m pip install --no-cache-dir \
        /opt/obdeect/src/stream \
        /opt/obdeect/src/propagation \
        /opt/obdeect/src/sources \
        /opt/obdeect/src/shower \
        /opt/obdeect/src/ray_tracing \
        /opt/obdeect/src/camera \
        /opt/obdeect \
        /opt/simtools-checkout \
        "/opt/obdeect-validation[dev,references]" scipy

%environment
    export PATH="/workdir/simulation_software/sim_telarray/LightEmission:/workdir/env/bin:/usr/local/bin:/usr/bin:/bin"
EOF
  } >"$def"
  rm -f -- "$sif"
  # shellcheck disable=SC2086 # APPTAINER_BUILD_FLAGS is a word list
  apptainer build ${APPTAINER_BUILD_FLAGS:-} "$sif" "$def"
}

# Build the mode-3 sim_telarray image (Dockerfile.mode3) as TAG on top of BASE_TAG.
# SIMTEL_SRC and HESSIO_SRC are the exported source trees (git archive). Apptainer: one flattened
# .def replaces the builder stage; the sim_telarray tree goes to /opt/mode3-src-in and is moved to
# /opt/mode3-src in %post (same final layout as the Dockerfile).
rt_build_mode3() {
  local base_tag=$1 tag=$2 simtel_src=$3 hessio_src=$4 simtel_ref=$5 hessio_rev=$6 base_sif sif def
  if [[ "$CONTAINER_RUNTIME" == docker ]]; then
    _rt_docker_build obdeect-validation/containers/Dockerfile.mode3 \
      --build-arg "VALIDATION_IMAGE=$base_tag" \
      --build-arg "SIMTEL_REF=$simtel_ref" \
      --build-arg "HESSIO_REV=$hessio_rev" \
      --build-context "simtel=$simtel_src" \
      --build-context "hessio=$hessio_src" \
      --tag "$tag"
    return 0
  fi
  if [[ "$CONTAINER_RUNTIME" != apptainer ]]; then
    "$CONTAINER_RUNTIME" build --rm \
      --ignorefile obdeect-validation/containers/context.ignore \
      --build-arg "VALIDATION_IMAGE=$base_tag" \
      --build-arg "SIMTEL_REF=$simtel_ref" \
      --build-arg "HESSIO_REV=$hessio_rev" \
      --build-context "simtel=$simtel_src" \
      --build-context "hessio=$hessio_src" \
      --file obdeect-validation/containers/Dockerfile.mode3 \
      --tag "$tag" .
    return 0
  fi
  mkdir -p "$VALIDATION_SIF_DIR"
  VALIDATION_SIF_DIR=$(cd "$VALIDATION_SIF_DIR" && pwd)
  base_sif=$(rt_sif_path "$base_tag")
  if [[ ! -f "$base_sif" ]]; then
    echo "base image $base_tag is not built: missing $base_sif" >&2
    return 2
  fi
  sif=$(rt_sif_path "$tag")
  def=${sif%.sif}.def
  {
    printf 'Bootstrap: localimage\nFrom: %s\n' "$base_sif"
    cat <<EOF
%files
    $simtel_src /opt/mode3-src-in
    $hessio_src /opt/hessio-git

%post
    set -e
    cp -a /opt/hessio-git /opt/hessio-src && \\
        cd /opt/hessio-src && \\
        sed -i 's|hessioxxx-prepare: build-doc doc/eventio_en.pdf doc/hessio_refman.pdf|hessioxxx-prepare:|' Makefile && \\
        touch Makefile.LaTeX Makefile.Common ChangeLog && mkdir -p doc && \\
        touch doc/eventio_en.pdf doc/hessio_refman.pdf && \\
        make hessioxxx-prepare && \\
        cd hessioxxx && make -j2 CDEBUGFLAGS='-O2 -DCTA_PROD6 -DMAXIMUM_TELESCOPES=99' EXTRA_DEFINES='-DCTA_PROD6 -DMAXIMUM_TELESCOPES=99'
    GSL_SHA256=6a99eeed15632c6354895b1dd542ed5a855c0f15d9ad1326c6fe2b2c9e423190
    wget -q https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz -O /tmp/gsl.tar.gz && \\
        echo "\${GSL_SHA256}  /tmp/gsl.tar.gz" | sha256sum -c - && \\
        mkdir -p /tmp/gsl-source /opt/gsl-include/gsl && python3 -c "import tarfile; tarfile.open('/tmp/gsl.tar.gz').extractall('/tmp/gsl-source')" && \\
        find /tmp/gsl-source -name 'gsl*.h' -exec cp '{}' /opt/gsl-include/gsl/ \\;
    mv /opt/mode3-src-in /opt/mode3-src && \\
        cd /opt/mode3-src && find common corsika hess -name '*.o' -delete && \\
        make -j2 sim_telarray HESSIO_PATH=/opt/hessio-src/hessioxxx \\
        EXTRA_DEFINES='-DCTA_PROD6 -DMAXIMUM_TELESCOPES=99 -DWITH_GSL -DWITH_GSL_RNG' \\
        EXTRA_CFLAGS=-I/opt/gsl-include CDEBUGFLAGS=-O2 && \\
        grep -c "camera only" sim_telarray && \\
        mkdir -p /opt/mode3/lib && \\
        cp /opt/mode3-src/sim_telarray /opt/mode3/sim_telarray.bin && \\
        cp -L /opt/hessio-src/hessioxxx/lib/*.so* /opt/mode3/lib/ && \\
        cp /workdir/simulation_software/sim_telarray/bin/pfp /opt/mode3/pfp && \\
        printf '%s\\n' '#!/bin/sh' 'LD_LIBRARY_PATH=/opt/mode3/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH} exec /opt/mode3/sim_telarray.bin "\$@"' > /opt/mode3/sim_telarray && \\
        chmod 755 /opt/mode3/sim_telarray /opt/mode3/sim_telarray.bin /opt/mode3/pfp
    chmod 755 /opt/mode3/sim_telarray /opt/mode3/sim_telarray.bin /opt/mode3/pfp
EOF
  } >"$def"
  rm -f -- "$sif"
  # shellcheck disable=SC2086 # APPTAINER_BUILD_FLAGS is a word list
  apptainer build ${APPTAINER_BUILD_FLAGS:-} "$sif" "$def"
}

# Run IMAGE with the caller's RT_* settings: rt_run IMAGE command [args...]
rt_run() {
  local image=$1 m e rc=0 scratch sif
  shift
  local -a opts=()
  if [[ "$CONTAINER_RUNTIME" != apptainer ]]; then
    for m in ${RT_MOUNTS[@]+"${RT_MOUNTS[@]}"}; do
      _rt_parse_mount "$m" || return 2
      if [[ "$_rt_mode" == ro ]]; then
        opts+=(--volume "$_rt_src:$_rt_dst:ro")
      elif [[ "$CONTAINER_RUNTIME" == podman ]]; then
        opts+=(--volume "$_rt_src:$_rt_dst:Z")
      else
        opts+=(--volume "$_rt_src:$_rt_dst")
      fi
    done
    for e in ${RT_ENV[@]+"${RT_ENV[@]}"}; do
      opts+=(--env "$e")
    done
    if [[ -n "${RT_CPUS:-}" ]]; then
      opts+=(--cpuset-cpus "$RT_CPUS")
    fi
    if [[ -n "${RT_CPU_QUOTA:-}" ]]; then
      opts+=("--cpus=$RT_CPU_QUOTA")
    fi
    if [[ -n "${RT_WORKDIR:-}" ]]; then
      opts+=(--workdir "$RT_WORKDIR")
    fi
    if [[ "${RT_NO_NETWORK:-0}" == 1 ]]; then
      opts+=(--pull=never --network=none)
    fi
    "$CONTAINER_RUNTIME" run --rm "${opts[@]}" "$image" "$@"
    return 0
  fi

  sif=$(rt_sif_path "$image")
  if [[ ! -f "$sif" ]]; then
    echo "missing $sif: build the image first (BUILD_ONLY=1 run-validation.sh ...)" >&2
    return 2
  fi
  # Scratch for /tmp: the SIF is read-only.
  scratch=$(mktemp -d "${TMPDIR:-/tmp}/rt-scratch.XXXXXX")
  opts=(--containall --no-home --bind "$scratch:/tmp")
  for m in ${RT_MOUNTS[@]+"${RT_MOUNTS[@]}"}; do
    _rt_parse_mount "$m" || { rm -rf -- "$scratch"; return 2; }
    if [[ "$_rt_mode" == ro ]]; then
      opts+=(--bind "$_rt_src:$_rt_dst:ro")
    else
      opts+=(--bind "$_rt_src:$_rt_dst")
    fi
  done
  for e in ${RT_ENV[@]+"${RT_ENV[@]}"}; do
    opts+=(--env "$e")
  done
  if [[ "${RT_NO_NETWORK:-0}" == 1 ]]; then
    opts+=(--net --network none)
  fi
  opts+=(--pwd "${RT_WORKDIR:-/tmp}")
  # No cgroup quota in apptainer: RT_CPU_QUOTA pins to core 0 unless RT_CPUS says otherwise.
  local cpus=${RT_CPUS:-}
  if [[ -z "$cpus" && -n "${RT_CPU_QUOTA:-}" ]]; then
    cpus=0
  fi
  local -a pin=()
  if [[ -n "$cpus" ]]; then
    pin=(taskset -c "$cpus")
  fi
  ${pin[@]+"${pin[@]}"} apptainer exec "${opts[@]}" "$sif" "$@" || rc=$?
  rm -rf -- "$scratch"
  return "$rc"
}
