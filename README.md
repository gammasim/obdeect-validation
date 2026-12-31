# obdeect validation

Validate obdeect's photon streams, propagation, sources, optics and camera, and their
combined simulation chain against analytic calculations, CORSIKA, sim_telarray and
LightEmission. Each case declares its own scientific checks; a successful run of the
harness alone is not a validation.

## Run a suite

Install Podman and place checkouts of `obdeect`, `simtools`, `sim_telarray` and
`simulation-models` alongside this repository (`VALIDATION_MODELS_DIR` selects another model
checkout, e.g. `simulation-models-dev`). From their parent directory, run:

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

The suites in [suites/](suites/) follow the case tiers: `acceptance` (physics against a
reference), `contracts` (software behaviour), `studies` (recorded values, no gates) and
`performance` (timing). `model-7.0.0` holds the model 7.0.0 regression rows. Use `full`
(acceptance, contracts and the 7.0.0 rows) for the broad validation, or set
`CASE=cases/<group>/<case>.json` to run a single case in a separate output directory.

## Camera validation

The `camera` suite contains the gated cases of `cases/camera`. The `full` suite includes
these cases along with the other validation stages. Both select the mode-3 reference automatically. The `camera`
suite selects the camera environment; `full` uses the workspace environment.

The validation reads sim_telarray and obdeect files with its own eventio readers on purpose:
they are deliberately independent of simtools, so they give an independent check of the files
that simtools and obdeect write.

The validation is version-independent. It uses the newest obdeect `main` and simtools `main`
from the adjacent checkouts; the commits are recorded in the result provenance
(`container.json`). Simulation models are 8.0.0; the `model-7.0.0` suite reruns a few cases at 7.0.0. The
reference sim_telarray build is set by `SIMTEL_REF` (default: commit `65363872`, local branch
`202612-validation-reference`) and is composed of `ctao` + `2D-table-reflectivity`
(c89a5d45) + `mirror-scattering-rotation` (af61df39) + `202611-xyzls-near-horizontal`
(91612c3c) + the 2-D table upper-envelope fix e038a617 (re-applied: `ctao` reverted it in
baa36819, so the `2D-table-reflectivity` branch alone no longer contains the code change). It is built into the mode-3 image and used by all suites, for direct
sim_telarray runs and for camera-only (Bypass_Optics=3) runs. The recorded commit and
composition are in `container.json` under `reference_sim_telarray`. The
[shower case](cases/camera/shower-lsts-release.json) generates its 3,000 showers during
the run. It needs CORSIKA interaction tables; by default the launcher mounts
`corsika7-interaction-tables/interaction-tables` from the workspace root. Set
`CORSIKA_DATA` to use another directory. From the workspace root:

```sh
export HESSIO_REPO=/path/to/hessio
export VALIDATION_MODELS_DIR=/path/to/simulation-models
bash obdeect-validation/containers/run-validation.sh full obdeect-validation/results/full
```

Run `camera` in place of `full` to select only the camera comparisons. `SKIP_BUILD=1`
reuses the existing images; do not use it after changing obdeect, simtools or `SIMTEL_REF`.
See [camera validation](docs/camera-validation.md) for the stimuli, gates and coverage
limits. SST camera parity still needs a qualified case and fixture.

## Results and reports

The output directory contains `summary.json`, case metrics, logs and simulation outputs.
Large intermediate files (photon streams, CORSIKA and sim_telarray event files over 5 MB) are
removed after each case and listed in the case result; set `KEEP_INTERMEDIATE=1` to keep them.
A case passes only when all its declared gates pass. Exit status is 0 for pass, 1 for a
scientific difference, 2 for an execution or configuration error, 3 for a missing
prerequisite, and 4 for an underpowered comparison. A blocked case is not a pass. A case
whose checks are all record-only has the status RECORDED: it reports values but validates
nothing.

Per-element reports (LST, MST structure, FlashCam, NectarCAM, SST, sites, calibration devices)
and the overall report with the coverage of the validation plan come from:

```sh
python3 scripts/collect_report.py --elements results/acceptance reports/<obdeect-commit>/acceptance \
  --null-run results/acceptance-null --injection-run results/acceptance-injection
```

## Acceptance suites and cadence

`suites/full.json` holds every case of every tier (it lists the tier suites); `suites/acceptance-container.json`, the suite of a
container (HTCondor) run, is the same list. `suites/acceptance.json` holds the gated acceptance cases;
`suites/fast.json` (cases that need only obdeect and the model files) and
`suites/acceptance-optics-scan.json` are subsets of it. The suites are generated from the case files with
`python3 scripts/make_suites.py`; do not edit them by hand. Only `smoke.json` and the host-only
`regression.json` are written by hand.

A case that differs between telescopes only in a few values is one template file:
`{"template": <case with {{name}} placeholders>, "matrix": [{"tag": "lstn01", ...}, ...]}`, one
case per matrix row (for example `cases/camera/single-pe-8.0.0.json`). A placeholder that is a
whole JSON string keeps the type of its value. A suite entry `file.json#case-id` selects one case
of a template. Format new case files with `python3 scripts/format_json.py FILE...` (one line per
item that fits; runner defaults omitted).

Checks or commands repeated for seeds, NSB levels or distances are written once, inside a list:
`{"for": {"nsb": ["1", "3", "10"]}, "do": [items with {{nsb}}]}` repeats the items in order for
each value (see `cases/sources/illuminator.json`).

Two more list entries are shorthands. `{"sim_telarray_config": "LSTN-01", "site": "North"}` is the
command that writes the sim_telarray configuration of one telescope (model 8.0.0 unless `"model"` is
given) to `cfg/model/<version>/CTAO.cfg`. `{"records": {"metric": "reason", ...}}` lists
record-only values, one per line. In a template, a list element that is a placeholder of a list is
spliced into the list (optional arguments of one row).

- On every merge to obdeect `main`: `obdeect-validate run --suite suites/fast.json --output
  results/fast --environment environments/host.json` (host, minutes).
- Weekly and before a review: `bash obdeect-validation/containers/run-validation.sh acceptance
  results/acceptance`, then the same with `VARIANT=null` and `VARIANT=injection` (container,
  hours), and the science tests of simtools-tests (`obdeect-parity`, HTCondor).

## Cases and gates

A case answers one question and states, in its file, what it compares and how closely:

```json
{"id": "optics.scan-lstn-01-10km", "tier": "acceptance", "reference": "sim_telarray",
 "metrics": [{"metric": "psf_d80_rel_worst", "basis": "optics requirement: D80 within 2 %",
              "equivalence": {"margin": 0.02, "se_metric": "psf_d80_rel_worst_se",
                              "dof_metric": "psf_d80_rel_worst_dof"}}]}
```

- `tier`: `acceptance` (a physics or computational cross-check; these cases are the validation
  verdict), `contract` (software behaviour: formats, determinism, robustness, model-import round
  trips), `study` (values for the reader, no gates) or `performance` (run time on a quiet host).
- `reference` (acceptance cases): `analytic`, `independent` (a re-implementation that shares no code
  with obdeect), `corsika`, `sim_telarray`, `lightemission`, `simtools` or `measurement`.
- `basis` (every acceptance gate): one line on where the tolerance comes from (a requirement, the
  precision of the reference, a float32 budget).

Adapters write values, standard errors and sample sizes; they never decide pass or fail. Each entry
of `metrics` is one check. Four forms exist:

1. Tolerance: the metric must match `expected` within `atol` (deterministic comparisons).

   ```json
   {"metric": "max_position_error_m", "expected": 0, "atol": 1e-6, "basis": "float32 budget"}
   ```

2. Range: the metric must lie in `[min, max]` (either bound may be left out), for chi2/ndf,
   p-values and one-sided limits.

   ```json
   {"metric": "image_chi2_ndf", "max": 2.0, "basis": "..."}
   ```

3. Equivalence (statistical comparisons): the difference of the metric to `reference` (default 0)
   must lie within `±margin`. The standard error comes from a second metric, `se_metric`; with
   `dof_metric` (standard error from K seeds, dof = K - 1) the Student t quantile replaces the
   normal one.

   ```json
   {"metric": "bias", "equivalence": {"margin": 0.02, "se_metric": "bias_se", "reference": 0, "power_factor": 4}}
   ```

   With `value`, `se` and `margin`, the 90 % interval `value ± q se` (q = 1.6449, or t(0.95, dof))
   gives the verdict: FAIL if the interval lies entirely outside `±margin`; UNDERPOWERED if `se >
   margin / power_factor`; PASS if the interval lies inside `±margin`; otherwise FAIL (the interval
   straddles the margin). A case with an UNDERPOWERED check and no FAIL is UNDERPOWERED: the data
   are too few to decide, which is neither a pass nor a scientific difference. Over several points
   (offsets, levels, thresholds) the adapter reports the worst point by verdict
   (`gates.worst_by_verdict`), not the largest difference.

4. Record only: the value is written to the report with status `REC` and never changes the case
   status. A missing value is stored as `null`. A reason is required.

   ```json
   {"metric": "events_generated", "record": true, "reason": "context for the reader"}
   ```

Case status precedence, worst first: ERROR, BLOCKED, FAIL, UNDERPOWERED, PASS. A case without
gates (no checks, or record checks only) is RECORDED: it reports values but validates nothing.
`tests/test_case_contract.py` checks these rules for every case file.

Cases may define `variants` to check the harness itself. Select one with `--variant`:

```json
"variants": {
  "null": {"append_argv": {"produce": ["--reference-as-candidate"]}, "description": "reference compared with itself"},
  "injection": {"append_argv": {"produce": ["--scale", "1.05"]}, "expect": "FAIL", "description": "5 % error must be detected"}
}
```

`null` changes nothing in the evaluation; the appended arguments make the adapter compare
the reference against itself. For `injection`, the gated status (from the gates listed in the
variant's `detect`, or from all gates) must equal `expect` (`FAIL` here): the case becomes PASS with
`sensitivity: "detected"`, otherwise FAIL with `sensitivity: "missed"`; the gated outcome is kept in
`gated_status`. Name in `detect` the gates the injected error must trip. Cases without the
selected variant are BLOCKED with the reason `variant <name> not defined`. Run one with:

```sh
obdeect-validate run --suite suites/smoke.json --output results/null --variant null
```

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

## HTCondor jobs (statistics beyond a local run)

`containers/htcondor/make_jobs.py --sif mode3.sif --models <simulation-models> --output <dir>
[--events 100000] [--submit]` writes one job per trigger bias-curve case (LSTN-01 long, FlashCam
MSTS-02, NectarCAM MSTN-02, SSTS-01) with `--events` raised (default 1e5 per threshold), plus
`jobs.sub` and `job.sh` (apptainer). Results: `<dir>/results/<case id>/`. The SIF is made from the
`obdeect-validation:mode3` image (`podman save` on the build machine, then `apptainer build
mode3.sif docker-archive:mode3.tar`). Not covered because their statistics are not a case-file
value: flasher photon-density maps (`cal.flasher.map-*`, counts in `adapters/source_camera.py`,
about 1.5e10 emitted photons) and the 8.0.0 shower chain cases (need larger CORSIKA inputs).

## Container engines (podman or apptainer)

`containers/run-validation.sh` runs with podman (default if installed) or apptainer
(`CONTAINER_RUNTIME=apptainer VALIDATION_SIF_DIR=<dir with the SIFs>`); mounts, environment, variants and `RESUME` are
the same. Without podman, build the image once (no root; needs `--fakeroot`, about 30 GB):
`BUILD_DIR=<dir> bash obdeect-validation/containers/apptainer/build-image.sh` (run from the
workspace root; `SIMTEL_REF` defaults to the local branch `202612-validation-reference`). The
HTCondor jobs above use the same SIF.

Memory: the obdeect camera run holds all events of a point in memory (about 0.2-0.4 MB per
event, 18-37 GB for 1e5 NectarCAM events). `make_jobs.py --chunks 10` therefore runs 10
independent chunks per case (different seeds, 8 GB each) as a DAG and merges them with
`adapters/trigger_bias_merge.py` (counts and exposure are added; the merge job runs the original
gates): `condor_submit <dir>/chunks.sub`, and after all chunks have finished `condor_submit <dir>/merge.sub`;
the merged result is in `<dir>/results/<case>-merged/`. (A DAG does not work: DAGMan has no
Kerberos credential on the DESY pool.)

### One HTCondor job per case

A suite run in one job is sequential: the 100-entry `acceptance-container` suite needs more than a
day, although every case takes minutes (the slowest about 1 h). Cases share no state, so
`containers/htcondor/make_case_jobs.py --suite suites/X.json --sif S.sif --models M --variants gate null
injection --max-hours 5 --output DIR` writes one job per case and variant (`DIR/cases.sub`; a job
over `--max-hours` is removed by HTCondor). Step timeouts of at least 1200 s are raised to 4.5 h in the
per-case copies (`--long-step-timeout`). Results: `DIR/<gate|null|injection>/<case id>/`.
Shower and chain cases with a `chunks` count of showers (`{"count": N}`) are split by `iact_split` into N whole-shower chunk jobs (balanced by bytes) and merged by `shower_chunks` (`--kind shower|chain`); the merge reads the chunk `chunk_data.npz` files.
`condor_submit DIR/cases.sub`; re-running the generator with the same output directory queues only the
cases without a verdict (resubmit after fixes). Merge the results into one run directory for the
reports: `python3 scripts/merge_runs.py DIR/gate RUN --suite suites/X.json --container DIR/container.json`
(missing cases show as BLOCKED), then `scripts/collect_report.py --elements RUN REPORT
[--null-run ...] [--injection-run ...]`. The optics scans (5 seeds in one process, 12 h timeout)
are not sharded yet; check their wall time first.

A case with a `chunks` definition (matrix row `"chunks": {"count": N, "events": E}`; camera stimulus, flasher, timing and trigger cases, and the trigger bias-curve run) is split the same way into N chunk jobs of E events (seed = case seed + 100 k) and one merge job per variant: `make_case_jobs.py` writes the merge jobs to `DIR/merge.sub`, to be submitted after all chunk jobs have finished (no DAG). The bias-curve merge (`obdeect_validation.adapters.trigger_bias_merge`) adds the counts and exposures of the chunks and analyses the sum, so the gated statistic is that of one run on the same events. The camera merge (`obdeect_validation.adapters.camera_chunks`) pools the per-event data of the chunks (`chunk_data.npz`), so means, standard errors and the RMS jackknife equal those of one run on the same events; verdicts are not averaged. Optics cases (`simtools_validate_optics`, `"chunks": {"count": 18}`) run one simtools run (sim_telarray or candidate, one offset) per chunk job; the merge job pools the per-offset tables (`chunk_tables.json`) and evaluates the case metrics, equal to one run of all offsets. Chunk jobs have no checks (`metrics` empty, `detect` not allowed; an injection variant is judged by the merge job). `run_all.py` submits `merge.sub` in a second phase: a merge job is submitted only when all its chunk jobs left a usable result (a verdict other than ERROR or BLOCKED, and `chunk_data.npz` for camera merges); otherwise its case is ERROR (`chunk jobs not usable, merge not submitted: <chunk>: <status>`).

### Run a suite on HTCondor in one command

`containers/htcondor/run_all.py run --suite suites/X.json --sif S.sif --models M --output DIR
[--variants null injection] [--deadline-minutes 60]` generates the one-job-per-case submission, submits
it, waits, merges the one-case results and writes the element report (`DIR/report`). Every case gets a
row with its wall time and verdict (chunked cases: slowest chunk plus merge, as the chunks run in
parallel); a case without a result, a held or a removed job is ERROR with the
reason. Rows are also in `DIR/verdicts.csv`. Jobs still queued at the deadline are not removed; collect
them later with `run_all.py wait DIR`, which resumes from `DIR/submitted.json` in either phase and
submits the merge jobs not submitted so far whose chunks now have a verdict. Chunked cases
run in two phases: the chunk jobs (`cases.sub`) are waited for, then the merge jobs (`merge.sub`) are submitted
and waited for; the one `--deadline-minutes` covers both. `submitted.json` records the chunk and merge cluster ids.
Do not run into the same `DIR` while its jobs are queued.

Wall time, peak memory and the jobs over a budget (default 1800 s) from finished runs, one row per job
(each chunk job has its own row; the row with the case id of a chunked case is the merge job only):
`python3 scripts/timing_table.py DIR [--logs DIR/logs] [--budget-seconds 1800] [--csv F] [--markdown F]`.
Wall time is the sum of the step durations; peak memory is the `Memory (MB)` usage in the HTCondor job
log `DIR/logs/<case>-<variant>.log` (empty if the log has no such line).
