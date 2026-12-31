#!/bin/bash
# shellcheck disable=SC2034 # RT_* arrays and variables are read by runtime.sh (rt_run)
# Generate a CORSIKA shower input of the performance cases inside the validation image.
#   CORSIKA_DATA=/path/to/corsika7-interaction-tables/interaction-tables \
#     bash obdeect-validation/containers/generate-input.sh gamma-20deg-100-3000GeV-100showers
# Writes obdeect-validation/inputs/<card>.iact and <card>.corsika.log; prints the SHA-256 for
# fixtures/inputs.json. Run from the workspace root, after BUILD_ONLY=1 run-validation.sh.
set -euo pipefail
card=${1:?card name in fixtures/corsika/, without .card}
: "${CORSIKA_DATA:?set CORSIKA_DATA to the CORSIKA interaction-table directory (UrQMD-1.3.1-xs.dat, ...)}"
image=${IMAGE:-obdeect-validation:local}
mkdir -p obdeect-validation/inputs
# shellcheck disable=SC1091 # runtime.sh is sourced relative to this script; hook runs without -x
source "$(dirname "${BASH_SOURCE[0]}")/runtime.sh"
RT_MOUNTS=("$PWD/obdeect-validation:/validation:ro"
           "$PWD/sim_telarray:/reference:ro"
           "$PWD/obdeect-validation/inputs:/out:rw"
           "$CORSIKA_DATA:/corsika-data:ro")
RT_ENV=(PYTHONPATH=/validation/src CORSIKA_DATA_DIR=/corsika-data)
# shellcheck disable=SC2016 # the script body is expanded inside the container, not on the host
rt_run "$image" bash -c '
    set -euo pipefail
    card=$1; work=$(mktemp -d); cd "$work"
    python -c "import json; from pathlib import Path; from obdeect_validation.adapters import chain_showers as c; Path(\"input-hashes.json\").write_text(json.dumps(c.prepare_data(Path(\".\")), indent=2) + \"\\n\")"
    tel_prefix=""; grep -q "^TELFIL +" /validation/fixtures/corsika/$card.card && tel_prefix="+"
    sed -e "s|^DATDIR .*|DATDIR ./data/|" -e "s|^TELFIL .*|TELFIL ${tel_prefix}$card.iact|" -e "s|^DIRECT .*|DIRECT ./|" \
        -e "/^EXIT/d" /validation/fixtures/corsika/$card.card > run.card
    echo EXIT >> run.card
    if grep -q "^ATMOSPHERE 99 " run.card; then cp /reference/cfg/CTA/atmprof_ecmwf_south_winter_fixed.dat atmprof99.dat; fi
    if ! /workdir/simulation_software/corsika7/corsika_qgs2_urqmd_flat < run.card > $card.corsika.log 2>&1; then
      cp $card.corsika.log /out/
      cat $card.corsika.log >&2
      exit 1
    fi
    cp "$card.iact" "$card.corsika.log" /out/
    chmod u+rw "/out/$card.iact"
    cp run.card "/out/$card.effective.card"
    cp input-hashes.json "/out/$card.input-hashes.json"
    for longitudinal in ./*.long; do
      [[ -f "$longitudinal" ]] || continue
      cp "$longitudinal" "/out/$card.long"
    done
    sha256sum /workdir/simulation_software/corsika7/corsika_qgs2_urqmd_flat > "/out/$card.corsika-binary.sha256"
  ' _ "$card"
sha256sum "obdeect-validation/inputs/$card.iact" 2>/dev/null || shasum -a 256 "obdeect-validation/inputs/$card.iact"
