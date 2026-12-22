#!/usr/bin/env bash
# Build the validation image (mode-3 reference sim_telarray) with apptainer, without podman.
# Run from the workspace root (the directory holding obdeect/, simtools/, sim_telarray/, hessio/).
# Usage: BUILD_DIR=/path/with/space [HESSIO_REPO=hessio] bash obdeect-validation/containers/apptainer/build-image.sh
# Result: $BUILD_DIR/obdeect-validation-mode3.sif (same content as the podman image mode3).
set -euo pipefail
: "${BUILD_DIR:?set BUILD_DIR to a directory with ~30 GB free}"
SIMTOOLS_PROD_IMAGE=${SIMTOOLS_PROD_IMAGE:-ghcr.io/gammasim/simtools-dev@sha256:d7302522f5ff64a7b5a3c6e813860ee81654309790b991e9d7665f441d8804b0}
[[ "$SIMTOOLS_PROD_IMAGE" =~ @sha256:[0-9a-f]{64}$ ]] || { echo "SIMTOOLS_PROD_IMAGE needs a digest" >&2; exit 2; }
hessio_rev=${HESSIO_REV:-604578331f4696703001e4af3b95a19cdcaa3852}
hessio_repo=${HESSIO_REPO:-hessio}
# Reference sim_telarray: a commit with the composition listed in run-validation.sh.
simtel_ref=${SIMTEL_REF:-202612-validation-reference}
simtel_commit=$(git -C sim_telarray rev-parse --verify "$simtel_ref^{commit}" 2>/dev/null) || {
  echo "error: the reference sim_telarray ref '$simtel_ref' does not exist in ./sim_telarray (default: branch 202612-validation-reference); fetch it or set SIMTEL_REF" >&2
  exit 2
}
obdeect_commit=$(git -C obdeect rev-parse HEAD)
[[ -z "$(git -C obdeect status --porcelain)" ]] || obdeect_commit="$obdeect_commit+dirty"
simtools_dir=$(cd "${SIMTOOLS_DIR:-simtools}" && pwd)
simtools_version=$(git -C "$simtools_dir" describe --tags --long 2>/dev/null \
  | sed -nE 's/^v?([0-9]+(\.[0-9]+)*)-([0-9]+)-g([0-9a-f]+)$/\1.post\3+g\4/p' || true)
simtools_version=${simtools_version:-0.0.0}
export APPTAINER_TMPDIR=$BUILD_DIR/tmp APPTAINER_CACHEDIR=$BUILD_DIR/cache
stage=$BUILD_DIR/stage
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
rm -rf "$stage" && mkdir -p "$stage"/{hessio,simtel,obdeect-validation}
base=$BUILD_DIR/simtools-dev-base.sif
[[ -f "$base" ]] || apptainer pull "$base" "docker://$SIMTOOLS_PROD_IMAGE"
rsync -a --exclude build --exclude __pycache__ --exclude .pytest_cache --exclude .pi --exclude .agents --exclude .claude --exclude .skills obdeect/ "$stage/obdeect/"
rsync -a --exclude .git --exclude .pi --exclude .agents --exclude .claude --exclude .skills --exclude .venv --exclude build --exclude __pycache__ --exclude .pytest_cache \
  "$simtools_dir/" "$stage/simtools/"
for item in pyproject.toml src cases suites environments fixtures; do
  rsync -a --exclude __pycache__ "obdeect-validation/$item" "$stage/obdeect-validation/"
done
git -C "$hessio_repo" archive "$hessio_rev" | tar -x -C "$stage/hessio"
git -C sim_telarray archive "$simtel_commit" | tar -x -C "$stage/simtel"
cp obdeect-validation/containers/build-mode3.sh "$stage/build-mode3.sh"
patch_file=obdeect-validation/containers/patches/sim_telarray-camera-only-array-trigger.patch
if patch -p1 -N --dry-run -d "$stage/simtel" < "$patch_file" >/dev/null 2>&1; then
  patch -p1 -d "$stage/simtel" < "$patch_file"
  echo applied > "$stage/simtel/.camera-only-patch"
elif patch -p1 -R --dry-run -d "$stage/simtel" < "$patch_file" >/dev/null 2>&1; then
  echo already_in_reference > "$stage/simtel/.camera-only-patch"
elif [[ "${ALLOW_SKIP_PATCH:-0}" == 1 ]]; then
  echo "warning: $patch_file does not apply to $simtel_commit; skipped (ALLOW_SKIP_PATCH=1)" >&2
  echo skipped > "$stage/simtel/.camera-only-patch"
else
  echo "error: $patch_file does not apply to sim_telarray $simtel_commit (set ALLOW_SKIP_PATCH=1 to build without it)" >&2
  exit 2
fi
apptainer build --fakeroot --force \
  --build-arg BASE="$base" --build-arg STAGE="$stage" \
  --build-arg SIMTOOLS_VERSION="$simtools_version" --build-arg SIMTEL_REF="$simtel_commit" --build-arg OBDEECT_COMMIT="$obdeect_commit" \
  "$BUILD_DIR/obdeect-validation-mode3.sif" obdeect-validation/containers/apptainer/mode3.def
echo "built $BUILD_DIR/obdeect-validation-mode3.sif (obdeect $obdeect_commit, sim_telarray $simtel_commit, simtools $simtools_version)"
