#!/usr/bin/env bash
# Build the mode-3 reference sim_telarray (hessio, GSL headers, sim_telarray, LightEmission) into /opt/mode3.
# The single recipe used by Dockerfile.mode3, containers/apptainer/mode3.def and the apptainer path of
# containers/runtime.sh: change pins and flags here only.
# Inputs (environment): SIMTEL_REF (commit recorded in /opt/mode3/REFERENCE_COMMIT), JOBS (make -j, default 2),
# HESSIO_GIT (default /opt/hessio-git), SIMTEL_SRC (default /opt/mode3-src; contains .camera-only-patch if
# containers/run-validation.sh recorded the patch outcome).
set -euo pipefail
JOBS=${JOBS:-2}
HESSIO_GIT=${HESSIO_GIT:-/opt/hessio-git}
SIMTEL_SRC=${SIMTEL_SRC:-/opt/mode3-src}
GSL_SHA256=6a99eeed15632c6354895b1dd542ed5a855c0f15d9ad1326c6fe2b2c9e423190
CFLAGS_DEFS='-DCTA_PROD6 -DMAXIMUM_TELESCOPES=99'

# hessio (pinned revision): prepare, then make in hessioxxx (the build.sh flow).
cp -a "$HESSIO_GIT" /opt/hessio-src
cd /opt/hessio-src
sed -i 's|hessioxxx-prepare: build-doc doc/eventio_en.pdf doc/hessio_refman.pdf|hessioxxx-prepare:|' Makefile
touch Makefile.LaTeX Makefile.Common ChangeLog
mkdir -p doc
touch doc/eventio_en.pdf doc/hessio_refman.pdf
make hessioxxx-prepare
(cd hessioxxx && make -j"$JOBS" CDEBUGFLAGS="-O2 $CFLAGS_DEFS" EXTRA_DEFINES="$CFLAGS_DEFS")

# GSL headers only (the base image has the GSL libraries in /usr/local/lib).
wget -q https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz -O /tmp/gsl.tar.gz
echo "${GSL_SHA256}  /tmp/gsl.tar.gz" | sha256sum -c -
mkdir -p /tmp/gsl-source /opt/gsl-include/gsl
python3 -c "import tarfile; tarfile.open('/tmp/gsl.tar.gz').extractall('/tmp/gsl-source')"
find /tmp/gsl-source -name 'gsl*.h' -exec cp '{}' /opt/gsl-include/gsl/ \;

# sim_telarray reference build with Bypass_Optics=3.
cd "$SIMTEL_SRC"
find common corsika hess -name '*.o' -delete
make -j"$JOBS" sim_telarray HESSIO_PATH=/opt/hessio-src/hessioxxx \
  EXTRA_DEFINES="$CFLAGS_DEFS -DWITH_GSL -DWITH_GSL_RNG" \
  EXTRA_CFLAGS=-I/opt/gsl-include CDEBUGFLAGS=-O2
grep -c "camera only" sim_telarray
mkdir -p /opt/mode3/lib
cp sim_telarray /opt/mode3/sim_telarray.bin
cp -L /opt/hessio-src/hessioxxx/lib/*.so* /opt/mode3/lib/
cp /workdir/simulation_software/sim_telarray/bin/pfp /opt/mode3/pfp
# shellcheck disable=SC2016  # $LD_LIBRARY_PATH and "$@" must expand when the wrapper runs, not here
printf '%s\n' '#!/bin/sh' 'LD_LIBRARY_PATH=/opt/mode3/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} exec /opt/mode3/sim_telarray.bin "$@"' > /opt/mode3/sim_telarray
chmod 755 /opt/mode3/sim_telarray /opt/mode3/sim_telarray.bin /opt/mode3/pfp

# LightEmission programs from the same reference source (compiled against the same hessio).
cd "$SIMTEL_SRC/LightEmission"
make -j"$JOBS" default HESSIO_PATH=/opt/hessio-src/hessioxxx
mkdir -p /opt/mode3/LightEmission /opt/mode3/LightEmission-lib
for program in octo fpls ff-gct ff-1m ls-beam fake-muon nsbls pixled xyls xyzls; do
  if [ -x "$program" ]; then cp "$program" /opt/mode3/LightEmission/; fi
done
cp -L lib/libLightEmission.so /opt/mode3/LightEmission-lib/

printf '%s\n' "${SIMTEL_REF:?set SIMTEL_REF}" > /opt/mode3/REFERENCE_COMMIT
cp "$SIMTEL_SRC/.camera-only-patch" /opt/mode3/CAMERA_ONLY_PATCH 2>/dev/null || echo unknown > /opt/mode3/CAMERA_ONLY_PATCH
