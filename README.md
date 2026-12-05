# obdeect validation

Validate obdeect's photon streams, propagation, sources, optics and camera, and their
combined simulation chain against analytic calculations, CORSIKA, sim_telarray and
LightEmission. Each case declares its own scientific checks; a successful run of the
harness alone is not a validation.

## Run a suite

Install Podman and place checkouts of `obdeect`, `simtools`, `sim_telarray` and
`simulation-models-dev` alongside this repository. From their parent directory, run:

```sh
export HESSIO_REPO=/path/to/hessio
bash obdeect-validation/containers/run-validation.sh full obdeect-validation/results/full
```

The launcher builds the validation image from the local obdeect and simtools checkouts.
It mounts the validation repository, sim_telarray and simulation models read-only. Set
`VALIDATION_MODELS_DIR` to use a different model checkout and `SKIP_BUILD=1` to reuse an
existing image. Some cases require inputs outside Git; see the
[fixture inventory](fixtures/inputs.json) and [CORSIKA cards](fixtures/corsika/).
Missing inputs block the affected cases. The full suite requires the camera prerequisites
listed below.

Suites in [suites/](suites/) cover individual stages, the full chain, curvature,
end-to-end behavior, camera, shower and performance. Use `full` for the broad validation,
or set `CASE=cases/<group>/<case>.json` to run a single case in a separate output directory.
The `performance` suite is report-only; `optics-window` is an ungated study.

## Camera validation

The `camera` suite contains the 17 full camera cases; `camera-release` is an alias
with the same cases. The `full` suite includes these cases along with the other
validation stages. Both select the mode-3 reference automatically. The `camera`
suite selects the camera environment; `full` uses the workspace environment.

For the 0.11.0 release run, check out the released obdeect `v0.11.0` tag in the adjacent
`obdeect` checkout, and use a simtools checkout with the native camera exporter,
simulation models 7.0.0, and a hessio clone containing commit
`604578331f4696703001e4af3b95a19cdcaa3852`. The image builds from those local
checkouts: verify the recorded versions in the result provenance. The default base is
the pinned simtools-dev image; the separate mode-3 reference is built from sim_telarray
`b8f2494`, including the 2D-table fix and the camera-only array-trigger patch. The
[shower case](cases/camera/shower-lsts-release.json) generates its 3,000 showers during
the run. It needs CORSIKA interaction tables; by default the launcher mounts
`corsika7-interaction-tables/interaction-tables` from the workspace root. Set
`CORSIKA_DATA` to use another directory. From the workspace root:

```sh
export HESSIO_REPO=/path/to/hessio
export VALIDATION_MODELS_DIR=/path/to/simulation-models
bash obdeect-validation/containers/run-validation.sh full obdeect-validation/results/0.11.0-full
```

Run `camera` in place of `full` to select only the camera comparisons. Do not reuse
an image built from a different obdeect checkout with `SKIP_BUILD=1` for the release run.
See [camera validation](docs/camera-validation.md) for the stimuli, gates and coverage
limits. SST camera parity still needs a qualified case and fixture.

## Results and reports

The output directory contains `summary.json`, case metrics, logs and simulation outputs.
A case passes only when all its declared gates pass. Exit status is 0 for pass, 1 for a
scientific difference, 2 for an execution or configuration error, and 3 for a missing
prerequisite. A blocked case is not a pass.

Collect a camera report from the repository directory:

```sh
python3 scripts/collect_report.py --camera results/camera
```

It writes `reports/<obdeect-version>/camera/README.md`. For a full report use
`python3 scripts/collect_report.py results/0.11.0-full reports/0.11.0/full`.
See [validation reports](reports/README.md) for recorded results and provenance.
Large run outputs in `results/` are local and are not tracked in Git.

## Other workflows

- [Shower validation against CORSIKA](docs/shower-validation.md): prepare the inputs and run the paired comparison.
- [Performance validation](docs/performance-validation.md): prepare inputs and measure on a quiet host.
- [Curvature validation](docs/curvature-validation.md) and [CORSIKA table comparison](docs/curvature-corsika-tables.md).
- [Satellite laser validation](docs/satellite-laser-validation.md).

For harness development, use Python 3.14 or newer:

```sh
python -m pip install -e '.[dev,references]'
python -m pytest
obdeect-validate list --suite suites/smoke.json --json
```

The host-only `regression` suite uses [environments/host.json](environments/host.json)
and requires its reference programs and case inputs on the host. Cases and suites are JSON;
keep their inputs and seeds explicit, and do not change a reference or tolerance simply to
make a failing comparison pass.
