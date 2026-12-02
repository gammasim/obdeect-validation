# Shower validation

The `shower` suite evaluates the existing paired bootstrap output against
the pilot tolerances. It returns FAIL when a metric is outside tolerance,
inconclusive, or unqualified.

The suite consumes three prepared JSON files: `arrival-comparison.json`,
`focal-comparison.json`, and `camera-all-comparison.json`. They are mounted
read-only from `results/shower-calibration` by default; set `SHOWER_INPUT_DIR`
to use another directory. The suite computes the bootstrap itself.

Prepare these inputs from the workspace root. This requires an installed
obdeect checkout, the Python dependencies for this repository, the local
validation image (build it with `BUILD_ONLY=1` and `run-validation.sh`),
CORSIKA interaction tables, and a simtools export of the single LSTN-01
production 7.0.0 array, including `CTAO.cfg` and its included files.
Set `CAMERA_CONFIG_DIR` to that export directory.

```sh
CORSIKA_DATA="$PWD/corsika7/run" \
  bash obdeect-validation/containers/generate-input.sh gamma-20deg-1TeV-calibration
PYTHONPATH="$PWD/obdeect-validation/src" \
  bash obdeect-validation/containers/run-shower-pilot.sh
podman run --rm --entrypoint python \
  --volume "$PWD/obdeect-validation:/validation:ro" \
  --volume "$PWD/obdeect-validation/results/shower-calibration:/work:Z" \
  --volume "$PWD/sim_telarray:/reference:ro" \
  --volume "$CAMERA_CONFIG_DIR:/camera-config:ro" \
  --env PYTHONPATH=/validation/src --env SIMTEL_REFERENCE_SOURCE=/reference \
  obdeect-validation:local -m obdeect_validation.adapters.shower_camera \
  /work --config /camera-config/CTAO.cfg --all-apertures
```

The pilot derives `replay.json` from the 12 reference event headers and
uses it for the candidate. A custom work directory may be passed as its
first argument; pass the same directory through `SHOWER_INPUT_DIR` below.

```sh
VALIDATION_MODELS_DIR=simulation-models SKIP_BUILD=1 \
  bash obdeect-validation/containers/run-validation.sh shower \
  obdeect-validation/results/corsika-suite
```

The timing benchmark uses three runs on one CPU in the
`containers/Dockerfile.shower-benchmark` image. It compares CORSIKA
generation and EventIO import to obdeect's shower generation and
propagation. It records frame and output differences in the report. Set
`OBDEECT_VERSION` to the version of the tested build.
The default base is the local simtools development image containing the
pinned CORSIKA binary and the obdeect build tools. Override it at build
time with `--build-arg VALIDATION_IMAGE=IMAGE` if needed.

```sh
podman build --ignorefile obdeect-validation/containers/context.ignore \
  --file obdeect-validation/containers/Dockerfile.shower-benchmark \
  --tag obdeect-validation:shower-benchmark .
CORSIKA_DATA="$PWD/corsika7/run" \
  bash obdeect-validation/containers/run-shower-benchmark.sh
python3 obdeect-validation/scripts/collect_shower_report.py \
  --bootstrap obdeect-validation/results/corsika-suite/shower.corsika-pilot/bootstrap-comparison.json \
  --timing obdeect-validation/results/shower-timing/timing.json \
  --output "obdeect-validation/reports/$OBDEECT_VERSION/shower"
```
