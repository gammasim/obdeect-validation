# Performance validation

Needs: Linux or macOS with podman, docker or apptainer (`CONTAINER_RUNTIME`; default: the first found;
apptainer images are SIF files in `VALIDATION_SIF_DIR`, extra build flags in `APPTAINER_BUILD_FLAGS`);
the workspace checkouts `obdeect`, `simtools`, `sim_telarray`
(branch `bypass-obdeect-mode-3`: the candidate chain needs sim_telarray `Bypass_Optics=3`),
`simulation-models-dev`, and a **git clone of hessio** that contains commit
`604578331f4696703001e4af3b95a19cdcaa3852` (`HESSIO_REPO`; a CTAO GitLab clone needs credentials).
The images are not in a registry: the first call builds them from the checkouts (`BUILD_ONLY=1`),
later calls reuse them with `SKIP_BUILD=1`.

Base image: `run-validation.sh` pins `simtools-prod:v0.39.0-v78010-...@sha256:...` (CORSIKA 7.8010,
`corsika_qgs2_urqmd_flat`); a newer local simtools-prod image may lack that CORSIKA. The CORSIKA
interaction tables are not in the image: clone `corsika7-interaction-tables` and use its
`interaction-tables` directory as `CORSIKA_DATA` below.

Shower inputs (not in Git; `fixtures/inputs.json` lists their SHA-256, about 2.6 GB for the two
100-shower files): `inputs/gamma-20deg-100-3000GeV-100showers.iact`,
`inputs/gamma-20deg-100-3000GeV-array-north-100showers.iact`, `inputs/proton-20deg-300-10000GeV.iact`
(45 showers), each with its `.corsika.log`. Generate a missing one from its card in `fixtures/corsika/`:

```sh
CORSIKA_DATA=/path/to/corsika7-interaction-tables/interaction-tables \
  bash obdeect-validation/containers/generate-input.sh gamma-20deg-100-3000GeV-100showers   # a few minutes
```

CORSIKA reproduces the showers (same bunches and energies on other machines), but the file header
carries a date, so the SHA-256 of a regenerated file differs; compare the `.corsika.log` instead.
The hashes in `fixtures/inputs.json` are those of the files in `inputs/` regenerated on 2026-11-23 and
2026-11-24 (per-file `generated` date); the earlier hashes are kept as `previous_sha256`.
`generate-input.sh` mounts sim_telarray at `/reference` and the CORSIKA interaction tables at
`/corsika-data`; CORSIKA reads its tables from there (`DATDIR /corsika-data/`), so the tables keep
their original names. (`generate-input.sh` has not been run on Linux.)

Disk: images about 2 GB each (two), inputs 2.6 GB, each case a few hundred MB while it runs, the
results 20 MB per run. On macOS the podman VM does not give freed space back to the host; run
`podman machine ssh "sudo fstrim -a"` after a run.

Timing needs a quiet machine: stop other containers and check `uptime` (load below 1). Run the
cases one after another, each on its own, pinned to one core (`CPUS=0`), so that wall and CPU
time are comparable and the pipe of five programs shares one core:

```sh
export MODE3=1 ENVIRONMENT=performance HESSIO_REPO=/path/to/hessio CPUS=0
out=obdeect-validation/results/perf-$(date +%F)
BUILD_ONLY=1 bash obdeect-validation/containers/run-validation.sh performance $out   # builds the images, runs nothing
export SKIP_BUILD=1
for c in air-shower air-shower-proton air-shower-array bottleneck stages scaling stream-pipe flasher-dish point-source; do
  CASE=cases/performance/$c.json bash obdeect-validation/containers/run-validation.sh performance $out/$c
done
```

The nine cases together take about 30 minutes on one core, the array case about 15 of them. Without
`CASE` a call runs all nine cases.

`CPUS=0,1` would give two cores. Without `CPUS` the container sees every core of the host (or of
the podman VM on macOS). Apptainer pins with `taskset`. To collect the report: `python scripts/collect_report.py --add $out/<case> reports/VERSION/full`
for each case (adds them as REPORT ONLY), then fill the `notes:performance*` blocks of
`reports/VERSION/full/README.md`. The container's `container.json` records the images, the sim_telarray
commit and the host; the `host` line of the report comes from it.
