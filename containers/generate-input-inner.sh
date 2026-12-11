#!/bin/bash
# Runs inside the validation image (called by generate-input.sh): one CORSIKA input from a card.
set -euo pipefail
card=$1; work=$(mktemp -d); cd "$work"
python -c "import json; from pathlib import Path; from obdeect_validation.adapters import chain_showers as c; Path(\"input-hashes.json\").write_text(json.dumps(c.prepare_data(Path(\".\")), indent=2) + \"\\n\")"
tel_prefix=""; grep -q "^TELFIL +" /validation/fixtures/corsika/"$card".card && tel_prefix="+"
sed -e "s|^DATDIR .*|DATDIR ./data/|" -e "s|^TELFIL .*|TELFIL ${tel_prefix}$card.iact|" -e "s|^DIRECT .*|DIRECT ./|" \
    -e "/^EXIT/d" /validation/fixtures/corsika/"$card".card > run.card
# South cards: ATMOSPHERE 99 reads the South profile as atmprof99.dat (shower_matrix.SOUTH_PROFILE).
if grep -q "^ATMOSPHERE 99" run.card; then cp /reference/cfg/CTA/atmprof_ecmwf_south_winter_fixed.dat atmprof99.dat; fi
echo EXIT >> run.card
if ! /workdir/simulation_software/corsika7/corsika_qgs2_urqmd_flat < run.card > "$card".corsika.log 2>&1; then
  cp "$card".corsika.log /out/
  cat "$card".corsika.log >&2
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
