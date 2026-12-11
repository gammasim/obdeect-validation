#!/usr/bin/env bash
# One HTCondor job: merge the chunk results of one bias-curve case (cases/<id>.merge.json) and run its
# gates. Environment as job.sh. Chunk results are read from $OUT/<chunk id>/<chunk id>; the merged
# result is written to $OUT/<id>-merged/.
set -euo pipefail
case_id=$1
mkdir -p "$OUT/$case_id-merged"
exec apptainer exec --cleanenv --containall \
  --bind "$VALIDATION:/validation:ro" --bind "$OUT:/chunks:ro" --bind "$CASEDIR:/cases:ro" \
  --bind "$OUT/$case_id-merged:/results" --bind "$REFERENCE:/reference:ro" \
  "$SIF" obdeect-validate run --case "/cases/$case_id.merge.json" \
  --environment /validation/environments/workspace.json --output /results --non-interactive
