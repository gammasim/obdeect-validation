# obdeect 0.10.2.dev54+ge0ee51fa8 versus sim_telarray

<!-- notes:intro -->
**Run.** `SKIP_BUILD=1 VALIDATION_MODELS_DIR=simulation-models bash obdeect-validation/containers/run-validation.sh full obdeect-validation/results/full-2026-11-30` (suite `full`, 62 cases, from the workspace root). Wall time 3350 s for the run. Verdicts: 47 PASS, 4 FAIL, 6 ERROR, 5 BLOCKED. Seven cases were then rerun after the fixes below (`CASE=cases/... run-validation.sh full results/rerun-2026-12-01/<case>`); their results replace the originals in `results/full-2026-11-30-merged` (a copy of the full run with the seven case entries and folders replaced, provenance in its `summary.json`). Current verdicts: 53 PASS, 4 FAIL, 4 ERROR, 1 BLOCKED. Rerun 2026-12-01b (container, `CASE=... SKIP_BUILD=1`, results `results/rerun-2026-12-01b/`) of `sources.laser-beam`, `sources.laser-beam-scattered` and `ledger.efficiency-tamper` after the port to the pulse model and the writer change: all three PASS. Current verdicts: 56 PASS, 4 FAIL, 1 ERROR, 1 BLOCKED (62 cases).

**Versions.** obdeect `e0ee51f-dirty` (branch `camera-component`, five commits on top of `e3ec3fe`, plus uncommitted camera and stream changes). simtools `ef3be589b` (`v0.34.0-rc2-919`, dirty; branch `202612-obdeect-camera`). sim_telarray: the workspace checkout mounted as `/reference` for this run (commit not recorded by the launcher). Mode-3 reference `b8f2494` (used only by the camera and mode-3 runs). Image base `simtools-prod:v0.39.0` (digest in `container.json`). Simulation models 7.0.0 (`simulation-models` at `02c050ae`). obdeect-validation `2fa3213` plus uncommitted adapter and case changes.

**Changes against 2026-11-14.** Rerun 2026-12-01e: the camera file is read from the generated telescope configuration (`camera_config_file`) and the atmosphere table from the array configuration; simtools' native export reads `mirror_class` 0 as a single mirror. `camera.flasher-mstn02`, `camera.flasher-msts02` and `camera.flasher-lsts01` PASS (rows below). Rerun 2026-12-01d: obdeect's camera-frame sign for the dish flasher (`--position` z < 0, emission along +z; see `obdeect/docs/stream/format.md`). `sources.flasher-dish` PASS after the adapter port; `camera.flasher-lstn01-smoke` unchanged; The dual-mirror trace output has cz < 0 (`chain.optics-bypass1-ssts` verdict unchanged; see `plan.md`). The obdeect branch adds the camera component (`src/camera`, PR 86), `obdeect stream to-simtel --bypass-optics 1|2|3` (now required with camera-frame or telescope-frame photons), ray-tracing pointing keys in the run record, and a camera stage id. The propagation guards in the base `e3ec3fe` (not new in this branch) are now enforced: `pathlen_m` is required with extinction, Earth radius needs curvature, transmission wavelengths must be integers below 1000 nm, and single scattering needs one array index per event. Several adapters and sphere case inputs were brought in line with these guards (see the table below).

**Non-pass cases.** Classification: (a) this branch, (b) pre-existing in the base `e3ec3fe` (the 2026-11-14 run used an older obdeect), (c) environment or case definition.

| Case | Verdict now | Cause | Class | Fix or status |
|---|---|---|---|---|
| sources.laser-beam | PASS on rerun 2026-12-01c | Adapter ported to the pulse model. The old setup is kept like-for-like: direction (beam zenith 60, azimuth 180), divergence 0, start at the old FoV entry (`--start-height` 400.10 m), photon number N = 1000 per m x FoV length 131.65 m = 131 652 photons, pulse energy E = N h c / lambda = 7.3668e-14 J at 355 nm. The laser is at the reference position (1000, 0, 0), on the observation level: obdeect now accepts an upward laser there (it refused it before, and propagation dropped primaries starting at the observation level; both fixed on this branch). The FoV exit is no longer compared (a pulse is one point). Derivation: `src/obdeect_validation/adapters/laser_pulse.py`. | b | Fixed by port (adapter and case). |
| sources.laser-beam-scattered | PASS on rerun 2026-12-01c | Same port in `scattered_light.py`: pulse at the FoV entry (2341 m), N = 693 594 photons, E = 3.8811e-13 J. The beam is 71.5 deg from nadir, so `--max-tilt 75` is needed (the plane-parallel scattering model is valid only within the tilt limit, see the case docstring). Scattering now runs from the FoV entry down to the ground (7.4 km of path), not only inside the FoV. | b | Fixed by port (adapter and case). |
| ledger.efficiency-tamper | PASS on rerun 2026-12-01b | Option a applied. The stream Writer refuses the backward step (qe envelope then pending): "invalid transition from envelope to pending"; the case checks that refusal and that to-simtel refuses the partial output (no stream_end). The valid step (pending then envelope) is written and accepted by to-simtel with `--scaled-factor qe`. The retrace check now expects the mirror factor (trace-stream refuses the camera stream on its applied mirror before the frame check). The other tamper checks are unchanged. | b | Decided and fixed (case and adapter). |
| propagation.corsika-to-sky-scattering | ERROR | The first failure (the 1000 nm row of `fixtures/unit-transmission.dat`) is fixed by cutting the table below 1000 nm. The next failure: the input `gamma-20deg-100-3000GeV.iact` has `CSCAT 5` (five arrays per event), and single scattering needs one array index per event (`propagator.hpp`, in the base). No `CSCAT 1` shower exists in `fixtures/corsika`. | b (case design) | Not fixed: needs a single-array shower input. |
| chain.optics-bypass1-ssts | FAIL, `trigger_probability_limit_exceeded` | Candidate 63 camera events against 51 for direct sim_telarray; 14 discordant events; McNemar p = 0.0018. Rerun 2026-12-01d (checked, not rerun as a case): the SSTS-01 dual-mirror trace output has cz < 0 for every photon, which the native camera refuses (`camera run`: "photon with cz <= 0 is not towards the camera"); to-simtel ignores cz for camera-frame photons, so this case is unaffected. Rerun in mode 3 on 2026-12-01 (`results/rerun-mode3-2026-12-01`) gives the same numbers. The case uses obdeect atmosphere and optics with the sim_telarray camera, so the native camera is not involved; the mean image L1 difference (0.66) and centroid offsets point to the dual-mirror optics. The case was added in `fb44a11` and is not in any earlier report. | pre-existing, dual-mirror optics; unverified against `e3ec3fe` | Open. Tolerance not changed. |
| performance.air-shower-array | FAIL in the full run; PASS on rerun | The full run was without `MODE3=1`, so no camera-only lines. Rerun with `MODE3=1` on 2026-12-01: PASS. | c (run mode) | Fixed by rerun. |
| performance.air-shower-proton | FAIL | Rerun with `MODE3=1` on 2026-12-01: the camera comparison runs, but four CPU budgets are exceeded (e.g. candidate one thread 17.7 s against sim_telarray reference 7.7 s; ray tracing 7.6 s of it). Performance cases are report-only. | c (budget; host not idle) | Report only. |
| performance.stream-pipe | FAIL | Throughput 0.61 GB/s (to-simtel pipe) and 0.78 GB/s (cat tee) against a 1.0 GB/s limit, with host load about 2.4 from other jobs. | c (load) | Rerun on a quiet host (`CPUS=0`, load below 1). Not rerun here. |
| propagation.simtools-synthetic-atmosphere | BLOCKED | Requires `simtools.atmosphere.optical_tables` and the command `simtools-derive-atmosphere-optical-tables`. Neither exists in the workspace simtools checkout (branch `202612-obdeect-camera`). | c (environment) | Needs the simtools feature on this branch. |
| stream.corsika-photons3d, propagation.sphere-geometry, propagation.sphere-extinction, optics.sphere-vs-plane | were BLOCKED, now PASS | Case inputs were relative (`fixtures/...`), resolved against the runner's working directory, not the repository. Changed to `/validation/fixtures/...`, as the fan-out case does. | c (case definition) | Fixed; reruns PASS. |
| propagation.curvature-geometry | was ERROR, now PASS | The plane run passed an Earth radius with curvature `none`, which obdeect rejects. The plane run now has no radius. | b | Fixed (adapter); rerun PASS. |
| sources.flasher-dish | PASS on rerun 2026-12-01f | The dish flasher moved to the camera-frame sign: `--position 0,0,-16`, emission along +z, and the adapter no longer sets `run.frame=sky`. Observation level is back to 2150 m (site altitude, as before the workaround); the photons carry their emission altitude 2166 m with the new `--emission-altitude` option (written as zem, used by to-simtel). Rerun 2026-12-01d had set the observation level to 2166 m instead, because camera-frame photons had no zem; with observation level 2150 m and no zem sim_telarray detected nothing. | b (sign change of this branch) | Fixed by `--emission-altitude 2166` (derivation in `adapters/source_camera.py`). |
| performance.flasher-dish | FAIL (new run 2026-12-01d) | Candidate one thread 0.278 s against reference 0.238 s (ratio 1.17; 1.25 at the minimum of the repetitions). Parts: obdeect sources 0.099 s against LightEmission 0.056 s; sim_telarray 0.170 s against 0.183 s. The candidate now has no propagation step. The old pipeline cannot run with the new sign, so there is no earlier number. Host load was not recorded. | c (budget; first measurement of this pipeline) | Open. Budget not changed. |
| camera.flasher-mstn02, camera.flasher-msts02, camera.flasher-lsts01 | PASS (rerun 2026-12-01e) | Three blockers before the simulation, all in the adapter and simtools export: (1) the camera file was guessed as `camera-<telescope>.dat`; simtools writes the name from the telescope configuration (`camera_config_file`), now read from it; (2) the South atmosphere table was fixed to 2.0.0, the 7.0.0 South configuration names 1.0.0; now read from the array configuration; (3) simtools' native export rejected `mirror_class` 0 (sim_telarray single/segmented mirror of the 7.0.0 MST and LST models); 0 is now a single mirror, as in the camera map. | b (adapter and simtools export, pre-existing) | Fixed; reruns PASS. |
| propagation.upward-extinction | was ERROR, now PASS | `pathlen_m` is required with extinction. The adapter now sets `pathlen_m=0.0`, its own depth convention. | b | Fixed (adapter); rerun PASS. |

**Final rerun (2026-12-01, images built from the final working tree, `results/final-2026-12-01`).** Camera suite 5/5 PASS; camera.flasher-mstn02, camera.flasher-msts02, camera.flasher-lsts01 PASS (p.e. bias −0.20 %, +0.11 %, −0.15 % ± 0.04 %; charge bias +0.18 %, +0.14 %, +0.21 % ± 0.05 %; same as the 2026-12-01e runs); sources.flasher-dish PASS.

**Camera section.** Run 2026-12-01 with the rebuilt mode-3 image (current working tree, `ENVIRONMENT=camera MODE3=1`, results `results/camera-2026-12-01`, 241 s with the image build excluded). All five cases PASS. The cases are smoke-sized; the full comparisons are in the project notes (`analysis/compare-*`).

| Case | Headline | Verdict |
|---|---|---|
| camera.flasher-lstn01-smoke | 20 events; p.e. bias -0.25 % ± 0.10 %; charge bias -0.02 % ± 0.15 %; ADC/p.e. 100.58 vs 100.35 (rerun 2026-12-01d, LED without the axis override: unchanged) | PASS |
| camera.flasher-mstn02 | 200 events, 0 unmatched; p.e. bias -0.195 % ± 0.035 % (limit 1 % floor); charge bias +0.177 % ± 0.041 %; ADC/p.e. 51.98 vs 51.79 (+0.37 %); pixel zero mismatches 0 (rerun 2026-12-01e) | PASS |
| camera.flasher-msts02 | 200 events, 0 unmatched; p.e. bias +0.110 % ± 0.035 %; charge bias +0.138 % ± 0.043 %; ADC/p.e. 49.88 vs 49.86 (+0.03 %); pixel zero mismatches 0 (rerun 2026-12-01e) | PASS |
| camera.flasher-lsts01 | 200 events, 0 unmatched; p.e. bias -0.151 % ± 0.040 %; charge bias +0.212 % ± 0.051 %; ADC/p.e. 69.72 vs 69.46 (+0.36 %); pixel zero mismatches 0 (rerun 2026-12-01e) | PASS |
| camera.pedestal-lstn01-smoke | mean -0.02 ± 0.02 ADC (NSB off), -0.08 ± 0.16 ADC (NSB on); RMS 6.64 vs 6.70 (off), 18.66 vs 18.70 ADC (on) | PASS |
| camera.timing-lstn01-smoke | trigger time -0.031 ± 0.038 ns | PASS |
| camera.trigger-lstn01-smoke | turn-on 2 points, none outside 3σ | PASS |
| camera.shower-lsts-smoke | 10 showers; McNemar p = 1.0 (1 native-only); trigger efficiency within 3σ; p.e. χ² 0.74 | PASS |

The three flasher biases are within the 1 % floor but several are non-zero at 3 to 6 sigma (native minus sim_telarray, sim_telarray is the reference). Files: [MSTN-02](camera.flasher-mstn02/metrics.json), [MSTS-02](camera.flasher-msts02/metrics.json), [LSTS-01](camera.flasher-lsts01/metrics.json).

<!-- /notes -->

**Result: 1 BLOCKED, 1 ERROR, 4 FAIL, 56 PASS** after the 2026-12-01b rerun of the three laser and ledger cases (suite `full`, status ERROR until `propagation.corsika-to-sky-scattering` is fixed). The overview below shows the verdicts of the original run; the rerun results are in the sections for the three cases. Each case below shows what is compared, its headline numbers and figures; all metrics are in the case's `metrics.json`, limits and settings in `details.json`.

[9. Performance: obdeect chain against sim_telarray](#step-performance) is at the bottom: 3 FAIL.

| Step | Kind | Case | Headline | Verdict |
|---|---|---|---|---|
| 1. Photon stream format | Format | [LED stream → sim_telarray EventIO, read back with pyeventio](#stream-led-eventio) | photons 60 / 60, block order as CORSIKA: 1 | PASS |
| 1. Photon stream format | Format | [CORSIKA → stream → sim_telarray](#stream-corsika-roundtrip) | p.e. +0.07% ± 0.09%, 0 trigger mismatches | PASS |
| 1. Photon stream format | Format | [Full-sphere photon directions: stream round trip and to-simtel rejection](#stream-direction-roundtrip) | photons 4000, bit mismatches 0, up / down / horizontal count deltas 0 / 0 / 0, to-simtel refused upward+horizontal in 2 of 2 frames, camera accepts any sign 1 of 1, downward converted 3 of 3 | PASS |
| 1. Photon stream format | Format | [CORSIKA shower inputs of the physics matrix: EventIO headers vs logs](#stream-matrix-inputs-headers) | – | PASS |
| 1. Photon stream format | Format | [CORSIKA 3D photon bunches (1217): sphere rows and to-simtel conversion](#stream-corsika-photons3d) | rows 9 of 9, column ulp 0.0, misses 2 (reference 2), to-simtel refuses the full run 1, plane conversion of 4 rows: position 1.4e-14 m, time 1.9e-05 ns | PASS |
| 2. Atmosphere (propagation) | Calculation | [Extinction vs analytic Beer–Lambert](#propagation-extinction-analytic) | largest transmission error 0.0e+00 | PASS |
| 2. Atmosphere (propagation) | Calculation | [Extinction vs sim_telarray tables](#propagation-extinction-simtel-table) | largest error 4.5e-08 | PASS |
| 2. Atmosphere (propagation) | Calculation | [Refraction and timing vs CORSIKA atmo](#propagation-atmosphere-corsika) | displacement 4.4e-04 m, time 1.6e-03 ns | PASS |
| 2. Atmosphere (propagation) | Calculation | [Real CORSIKA shower through to-sky and single scattering](#propagation-corsika-to-sky-scattering) | – | ERROR |
| 2. Atmosphere (propagation) | Calculation | [Synthetic simtools ECSV atmosphere tables and telescope path depth](#propagation-simtools-synthetic-atmosphere) | – | BLOCKED |
| 2. Atmosphere (propagation) | Calculation | [Upward photons: straight line in plane mode](#propagation-upward-geometry) | position 0.5 ulp, time 0.5 ulp, direction 0.0e+00, round trip at 0.31 of its float32 budget | PASS |
| 2. Atmosphere (propagation) | Calculation | [Upward and reversed photons: Snell bending](#propagation-upward-refraction) | shift 2.3e-06 m, time 3.1e-08 ns up to 80 deg, reversed shift 5.2e-06 m, turnover reported 1 | PASS |
| 2. Atmosphere (propagation) | Calculation | [Upward photons: transmission](#propagation-upward-extinction) | plane 3.7e-08, spherical 3.6e-08, flat limit 3.8e-08; downward rows bit-identical: 0 / 0 mismatches | PASS |
| 2. Atmosphere (propagation) | Calculation | [Upward laser light: single scattering into an off-axis telescope](#propagation-upward-lidar) | total yield pulls -0.7 / -0.2 / -1.6 (100 m, 1 km, downward control); time chi2/ndf 0.97 / 1.16 / 1.04; plane counts off by 0 / 0 | PASS |
| 2. Atmosphere (propagation) | Calculation | [Loss accounting of mixed directions](#propagation-direction-losses) | 200 photons in eight categories: reason counts off by 0, balance error 0 | PASS |
| 2. Atmosphere (propagation) | Calculation | [Sphere representation of the atmosphere stage: geometry, refraction and determinism](#propagation-sphere-geometry) | no refraction: 254 photons, kept and drop reasons equal, budget ratio 0.50; refraction: hybrid rule 2.2e-05 m, integrator 5.6e-07 m, turning ray 1.3e-03 m; determinism mismatches 0 | PASS |
| 2. Atmosphere (propagation) | Calculation | [Extinction of sphere rows: plane formula, chord integral (flat and spherical), continuity at |u| = 0.1, plane and sphere rows](#propagation-sphere-extinction) | steep rows 3.5e-08, near-horizontal and horizontal chords 4.1e-08 (flat) and 4.2e-08 (spherical), continuity 3.4e-08 (formula difference 7e-16), plane vs sphere 7.5e-08 | PASS |
| 3. Light sources | Monte Carlo | [LED vs pixled](#sources-led-reference) | photons 60 / 60 | PASS |
| 3. Light sources | Monte Carlo | [Flasher on the dish vs ff-1m](#sources-flasher-dish) | photons 0.9983 ± 0.0007, camera p.e. 0.9989 ± 0.0018 (rerun 2026-12-01f) | PASS |
| 3. Light sources | Monte Carlo | [Flasher via secondary mirror vs ff-gct](#sources-flasher-secondary) | photons 1.0001 ± 0.0022, time +0.006 ns | PASS |
| 3. Light sources | Monte Carlo | [Point source vs xyzls](#sources-point-source) | accepted photons 0.997 ± 0.012, time +0.005 ns, camera p.e. 0.992 ± 0.005 | PASS |
| 3. Light sources | Monte Carlo | [Beam scan vs xyls](#sources-beam-scan) | photons 0.997 ± 0.006 | PASS |
| 3. Light sources | Monte Carlo | [Laser beam geometry vs ls-beam](#sources-laser-beam) | entry 0.47 mm; photon weight 1e-8 rel.; direction 2e-8 rad | PASS |
| 3. Light sources | Monte Carlo | [Night sky vs analytic and nsbls](#sources-night-sky) | rate error 9.2e-08, area-uniform KS 0.0005, camera p.e. vs nsbls 0.80 (recorded only) | PASS |
| 3. Light sources | Monte Carlo | [Muon track vs fake-muon and analytic](#sources-muon-track) | yield 1.0003 ± 0.0029, time vs analytic -1.1e-05 ns, camera p.e. 1.010 ± 0.011 | PASS |
| 3. Light sources | Monte Carlo | [Isotropic light to the plane, upward plane wave and upward laser beam (analytic)](#sources-isotropic-to-plane) | kept fraction pull 0.26 σ, radial χ²/ndf 0.97, arrival time 1.7 ulp, plane wave direction 1.1e-06°, rejected 2 of 2 plane waves and 3 of 3 laser cases | PASS |
| 3. Light sources | Monte Carlo | [Illuminator ILLN-01 vs xyzls](#sources-illuminator-illn-01) | – | PASS |
| 3. Light sources | Monte Carlo | [Illuminator ILLS-01 vs xyzls](#sources-illuminator-ills-01) | – | PASS |
| 3. Light sources | Monte Carlo | [Night-sky camera p.e. vs analytic expectation](#sources-night-sky-camera) | – | PASS |
| 3. Light sources | Monte Carlo | [Laser beam scattered light: obdeect single scattering versus analytic integral (ls-beam recorded)](#sources-laser-beam-scattered) | yield ratio 0.99992; cos(theta) delta -3.7e-5; altitude delta -0.07 m | PASS |
| 3. Light sources | Monte Carlo | [Ground-frame sources: muon-like line through the telescope sphere and an isotropic point](#sources-ground-muon) | rows 62365, misses 237635 (rows + misses = emitted: 0), line inside pull 0.71, point kept pull -0.66, track distance 2.0e-07 m, entry radius 5.0e-07 m, time ratio 0.54 | PASS |
| 4. Telescope optics | Ray tracing | [Optics lst-7.0.0](#optics-lst-7-0-0) | D80 ≤ 0.53%, area ≤ 0.09%, focal length ≤ 0.018% | PASS |
| 4. Telescope optics | Ray tracing | [Optics mst-7.0.0](#optics-mst-7-0-0) | D80 ≤ 1.32%, area ≤ 0.18%, focal length ≤ 0.059% | PASS |
| 4. Telescope optics | Ray tracing | [Optics sst-7.0.0](#optics-sst-7-0-0) | D80 ≤ 0.13%, area ≤ 0.33%, focal length ≤ 0.010% | PASS |
| 4. Telescope optics | Ray tracing | [Light from below on the optics: blocked fraction against the projected primary](#optics-upward-absorption) | mirror-back pull max 2.64 σ over 9 beams (LST, MST, SST), fixture 1.14 σ, detected 0, status sum error 0, downward mismatches 0, determinism mismatches 0 | PASS |
| 4. Telescope optics | Ray tracing | [Ray tracing from the telescope sphere: plane rows and sphere entry rows of the same photons](#optics-sphere-vs-plane) | segmented fixture: detected sets identical (6696 photons), position difference 5.1e-09 m, time 9.8e-04 ns; LST: 0 set mismatches, time budget ratio 0.47; horizontal rows traced 1; enclosure rejects 0.5 m 1 | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [Near-threshold showers (20–100 GeV), stream round trip](#chain-stream-roundtrip-threshold) | 291 telescope events, p.e. +0.00%, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere + sim_telarray optics and camera](#chain-atmosphere-substitution) | p.e. +0.12% ± 0.15%, image χ² 1.12 | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1) | p.e. -0.05% ± 0.19%, image χ² 1.13, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-40deg) | p.e. +0.15% ± 0.26%, image χ² 1.13, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-60deg) | p.e. +0.44% ± 0.42%, image χ² 1.16, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-az180) | p.e. +0.02% ± 0.32%, image χ² 1.12, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-mstn) | p.e. +0.42% ± 0.36%, image χ² 1.29, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-msts) | p.e. +0.06% ± 0.33%, image χ² 1.29, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-proton) | p.e. -0.14% ± 0.13%, image χ² 1.16, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-south) | p.e. +0.01% ± 0.19%, image χ² 1.16, 0 trigger mismatches | PASS |
| 5. Full chain | Monte Carlo (shower chain) | [obdeect atmosphere and optics + sim_telarray camera](#chain-optics-bypass1-ssts) | p.e. +13.19% ± 3.29%, image χ² 1.25, 0 trigger mismatches | FAIL |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [Curved extinction vs Chapman integral](#propagation-curvature-chapman) | transmission vs Chapman ≤ 2.7e-03, flat limit 5.8e-08 | PASS |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [Spherical geometry: emission altitude and arrival](#propagation-curvature-geometry) | altitude ≤ 1.8e-04 m, position ≤ 9.2e-04 m, time ≤ 8.8e-04 ns | PASS |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [Curved refraction vs independent ray tracer](#propagation-refraction-curved-ray) | shift error ≤ 4.7e-03 m, time within 0.69 of its limit | PASS |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [Curvature mode rules](#propagation-curvature-input-guards) | 13 rules, 0 unexpected outcomes | PASS |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [CURVED flag: CORSIKA → stream](#stream-corsika-curved-flag) | flag mismatches 0, run keys missing 0 | PASS |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [CURVED CORSIKA geometry (65°, 75°)](#propagation-curvature-corsika-geometry) | zenith error ≤ 0.03°, 0 header mismatches | PASS |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [Curved extinction of CURVED CORSIKA showers](#propagation-curvature-corsika-extinction) | 2.0 files, 0.0 beyond limit, 65°: obdeect 0.1467 vs curved 0.1463 | PASS |
| 6. Earth curvature (large zenith angles) | Calculation and Monte Carlo | [CURVED showers: obdeect atmosphere + sim_telarray (65°, 75°)](#chain-curvature-high-zenith) | 65°: p.e. ratio 1.0017 vs predicted 1.0022, 75°: 0.9991 vs 1.0106 | PASS |
| 7. End-to-end robustness and determinism | Format and robustness | [Determinism of trace-stream and propagation](#determinism-photons) | – | PASS |
| 7. End-to-end robustness and determinism | Format and robustness | [Fan-out of one atmosphere stream to tee branches and models](#fanout-tee-and-models) | – | PASS |
| 7. End-to-end robustness and determinism | Format and robustness | [Efficiency ledger: tampered chains rejected](#ledger-efficiency-tamper) | 9 tampered chains refused, each naming its factor; writer refuses envelope to pending; 0 accepted | PASS |
| 7. End-to-end robustness and determinism | Format and robustness | [Stream damage: truncated, corrupt and mismatched streams](#robustness-stream-damage) | – | PASS |
| 8. Other cases | – | [Camera smoke: LSTN-01 flasher (20 events, 100 photons per LED), native vs sim_telarray mode 3](#camera-flasher-lstn01-smoke) | 5/5 gated checks pass | PASS |
| 8. Other cases | – | [Camera smoke: LSTN-01 pedestal with and without NSB (20 events)](#camera-pedestal-lstn01-smoke) | 6/6 gated checks pass | PASS |
| 8. Other cases | – | [Camera smoke: LSTS subsystem shower chain, simtools-tests v0.40.0 CORSIKA file (gamma, 40 deg South, 100 GeV), native vs sim_telarray mode 3](#camera-shower-lsts-smoke) | 4/4 gated checks pass | PASS |
| 8. Other cases | – | [Camera smoke: LSTN-01 photon-frame trigger time (20 events)](#camera-timing-lstn01-smoke) | 3/3 gated checks pass | PASS |
| 8. Other cases | – | [Camera smoke: LSTN-01 trigger turn-on, two intensities (10 events each)](#camera-trigger-lstn01-smoke) | 3/3 gated checks pass | PASS |

## How to read this report

**What is compared.** Each case compares obdeect with a reference: an analytic expectation, a sim_telarray, LightEmission or CORSIKA program, or both. Signed values are obdeect / reference − 1, ratios are obdeect / reference, ± is one standard error.

**What PASS means.** All gated checks of the case are inside limits fixed before the run (`details.json`). Where a reference program is known to be wrong, the case is gated against the analytic expectation, and the comparison with that program is *recorded only*: shown, but not part of the verdict.

**Kind of test.** Format: the data arrive unchanged (no physics). Calculation: a deterministic formula, compared point by point. Monte Carlo: random photons or showers are generated and compared as distributions, with statistical errors. Ray tracing: photons are traced through the telescope optics.

**Same frame before comparing.** obdeect light sources write photons where they are emitted, the LightEmission programs where they arrive. Before comparing, obdeect photons are moved to the reference plane (flight time added). The time panels show the arrival times as compared.

**Known features of the reference programs.** Some differences in the plots come from the reference, not from obdeect; each affected case has an *Expected differences* box under its figure.

- ff-1m, ff-gct and fake-muon write times in steps of 1/32 ns: their time histograms show spikes or a comb, obdeect times are continuous. Means and widths are compared. Cause (from the sim_telarray source): the programs write bunches in the CORSIKA IACT long format, where the time is a 32-bit float relative to a time offset (about 4e5 ns for a 20° 'shower' from the top of the atmosphere, `iact.c`, `toffset`); a float between 2¹⁸ and 2¹⁹ ns has a step of 2⁻⁵ ns = 1/32 ns. Not a physics effect, and 31 ps is small against the pulses.
- nsbls samples the photon entry point wrongly (radius `1 − sqrt(u)` instead of `sqrt(u)`, rotated azimuth): its entry-point, time and camera distributions differ from the analytic expectation, which obdeect follows.
- fake-muon times deviate slightly from the analytic distribution; obdeect follows it.

**Image χ²/ndf (chain cases).** Camera images of the same event and telescope from the two runs, pixel by pixel: mean over pixels with signal of (a − b)² / (a + b), with a, b the photoelectrons of the pixel in each run. Differences from Poisson fluctuations alone give about 1; systematic shape differences give more (limit 2). Values below 1 mean the two runs share part of their fluctuations (e.g. identical photons in the stream round trip). For light sources the summed images are compared the same way (χ² per pixel of the normalised images).

**KS.** Largest difference of two cumulative distributions, compared with the critical value for the sample sizes (in brackets where shown).

**Optics.** The star is moved off axis along x (E/W) and along y (N/S). The optics are not rotationally symmetric, so off axis the two directions give different values; each figure shows both, and both programs must agree for each direction.

## 1. Photon stream format

**Kind of test:** Format.

The obdeect photon stream must carry CORSIKA photons and light-source photons to sim_telarray without loss: CORSIKA → stream → sim_telarray EventIO, compared with sim_telarray on the original CORSIKA file.

<!-- notes:stream -->

<!-- /notes -->

<a id="stream-led-eventio"></a>

### LED stream → sim_telarray EventIO, read back with pyeventio — PASS

Case: LED light-source stream to sim_telarray EventIO, read by the independent eventio reader

An LED light-source stream is converted to sim_telarray EventIO and read back with pyeventio (Python package `eventio`), a reader written independently of both obdeect and sim_telarray, so the file format is not checked by the code that wrote it.

| Quantity | Value |
|---|---|
| Events (stream / EventIO) | 3 / 3 |
| Photons (stream / EventIO) | 60 / 60 |
| Block order as CORSIKA (1 = yes) | 1 |

`stream.led-eventio`: 9/9 gated checks pass. [metrics.json](stream.led-eventio/metrics.json) · [details.json](stream.led-eventio/details.json)

<a id="stream-corsika-roundtrip"></a>

### CORSIKA → stream → sim_telarray — PASS

Case: CORSIKA IACT -> obdeect stream -> sim_telarray IACT, bunch and camera comparison, plus stream command variants

CORSIKA IACT file → `obdeect stream from-corsika` → `obdeect stream to-simtel` → sim_telarray, against sim_telarray on the CORSIKA file. Also checks the stdin, cat and tee variants. Array: three PROD6 LSTs (sim_telarray `CTA-PROD6-LST.cfg`, not the simulation-models release) at the CTAO-North altitude of 2156 m, at x, y = (0, 0), (50, 0) and (0, 50) m; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 300 |
| Camera p.e. bias | +0.07% ± 0.09% |
| Trigger mismatches | 0 |
| Bunch count difference | 0 |
| Largest codec error (in units of the codec bound) | 0.076 |

`stream.corsika-roundtrip`: 14/14 gated checks pass. [metrics.json](stream.corsika-roundtrip/metrics.json) · [details.json](stream.corsika-roundtrip/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): round trip against direct sim_telarray (left), relative difference (right).](stream.corsika-roundtrip/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): round trip against direct sim_telarray (left), relative difference (right).*

> **Expected differences.** The photons are not bit-identical: the stream stores positions in m as float32, so x, y and emission height come back with a relative error up to 0.08 × 1e-6 (the codec bound); directions, times, wavelengths and bunch sizes are exact. A change this small can still move a photon across a mirror or camera edge in sim_telarray and shift its random-number sequence for the rest of the event, so a few pixels differ (image χ²/ndf 0.79, below 1: the runs share most fluctuations). The mean bias (+0.07% ± 0.09%) is zero within errors and no trigger changes. The mechanism is the expected one, not isolated.

<a id="stream-direction-roundtrip"></a>

### Full-sphere photon directions: stream round trip and to-simtel rejection — PASS

Case: Full-sphere photon directions (format 1.1): .pst round trip bit-exact in each frame, to-simtel rejects upward and horizontal cz

A grid of 1000 unit vectors over the full sphere (Fibonacci grid with exact vertical and horizontal directions) is written as a format 1.1 `.pst` stream in each frame (sky, ground, telescope, camera), read back, and compared column by column at the bit level. In the ground and telescope frames, which sim_telarray reads with the sign of cz, a stream with one upward and one horizontal photon must be refused by `obdeect stream to-simtel` with the message that sim_telarray does not store the sign of cz. In the camera frame, where only cx and cy are used, a stream with upward, downward and horizontal photons must convert. In every frame a downward-only stream of the same layout must convert. Needs obdeect only.

| Quantity | Value |
|---|---|
| Photons written / read back | 4000 |
| Bit mismatches (all columns, all frames) | 0 |
| Upward / downward / horizontal count deltas | 0 / 0 / 0 |
| Stream format (major.minor) | 1.2 |
| to-simtel refused upward+horizontal (ground, telescope) | 2 of 2 |
| Camera frame accepts any sign (1 = yes) | 1 |
| Downward-only streams converted | 3 of 3 |

`stream.direction-roundtrip`: 11/11 gated checks pass. [metrics.json](stream.direction-roundtrip/metrics.json) · [details.json](stream.direction-roundtrip/details.json)

![cz against azimuth of the directions read back from the sky-frame stream, one marker per photon; blue-green for downward, pink for upward, orange for horizontal (exact cz = 0).](stream.direction-roundtrip/sky-map.png)

*cz against azimuth of the directions read back from the sky-frame stream, one marker per photon; blue-green for downward, pink for upward, orange for horizontal (exact cz = 0).*

<a id="stream-matrix-inputs-headers"></a>

### CORSIKA shower inputs of the physics matrix: EventIO headers vs logs — PASS

Case: CORSIKA IACT shower inputs of the physics matrix: eventio readable, shower and event counts, primary, energy, zenith, azimuth and observation level in the headers, flat CORSIKA logs with the site atmosphere

The 16 shower inputs (7 cards: 20/40/60 deg, azimuth 180, South, array-north, r1300, proton) are read with pyeventio and their headers compared with the CORSIKA logs.

`stream.matrix-inputs-headers`: 40/40 gated checks pass. [metrics.json](stream.matrix-inputs-headers/metrics.json) · [details.json](stream.matrix-inputs-headers/details.json)

<a id="stream-corsika-photons3d"></a>

### CORSIKA 3D photon bunches (1217): sphere rows and to-simtel conversion — PASS

Case: CORSIKA 3D photon bunches (1217) to sphere rows: from-corsika against an independent EventIO reader (row by row, float32 ulp), misses, to-simtel refusal of inside rows and plane conversion of downward sphere rows

The eleven bunches of the CORSIKA IACT fixture (block 1217, two telescopes, provenance in fixtures/sphere) are converted by `obdeect stream from-corsika`. The reference is written from the bytes: the EventIO items are walked here (the sync tag and the 12-byte item headers, containers without sync tags), the 1217 body is decoded here, and each bunch gives its emission point E = A - dist d and the sphere row by the documented rules (entry point, path, time ctime + (s - dist)/c, zem = observation level + telescope z + E_z). Rows are compared in float32 ulp, misses by count. `obdeect stream to-simtel` must refuse the full run (a photon emitted inside the sphere) and convert a subset of downward on-sphere rows, which must land on the plane z = 0 along their lines; the sim_telarray output is read with pyeventio (block 1205).

| Quantity | Value |
|---|---|
| Rows / reference rows | 9 / 9 |
| Largest column error [ulp] | 0.0 |
| Misses (obdeect / reference) | 2 / 2 |
| to-simtel: full run refused / subset rows | 1 / 4 |
| Plane conversion: largest position / time error | 1.4e-14 m / 1.9e-05 ns |

`stream.corsika-photons3d`: 16/16 gated checks pass. [metrics.json](stream.corsika-photons3d/metrics.json) · [details.json](stream.corsika-photons3d/details.json)

## 2. Atmosphere (propagation)

**Kind of test:** Calculation.

obdeect propagation (extinction, refraction, travel time) against analytic results, sim_telarray's extinction tables and the compiled CORSIKA atmosphere code.

<!-- notes:propagation -->

<!-- /notes -->

<a id="propagation-extinction-analytic"></a>

### Extinction vs analytic Beer–Lambert — PASS

Case: Beer-Lambert constant optical depth (analytic reference)

Atmospheric transmission for an exponential atmosphere against the analytic Beer–Lambert result, zenith 0–60°.

| Quantity | Value |
|---|---|
| Samples | 16 |
| Largest transmission error | 0.0e+00 |

`propagation.extinction-analytic`: 2/2 gated checks pass. [metrics.json](propagation.extinction-analytic/metrics.json)

![Transmission of obdeect and the analytic expectation.](propagation.extinction-analytic/extinction-analytic.png)

*Transmission of obdeect and the analytic expectation.*

<a id="propagation-extinction-simtel-table"></a>

### Extinction vs sim_telarray tables — PASS

Case: Real sim_telarray transmission table, telescope path and thinning

Extinction from a sim_telarray optical-depth table against sim_telarray's own interpolation, for wavelengths, heights, zenith angles, telescope elevations and in-telescope path lengths. Two obdeect output modes are checked. Weighted: no photon is dropped, each photon's weight is multiplied by its transmission p, so the weight is compared with sim_telarray's interpolated value point by point (largest error above). Thinned: each photon survives with probability p (weight 1); the surviving count is compared with the expectation, hence the residual in σ.

| Quantity | Value |
|---|---|
| Grid (wavelengths × heights × zeniths) | 9 × 5 × 4 |
| Largest error (weighted mode) | 4.5e-08 |
| Largest error (in-telescope depth) | 4.3e-19 |
| Thinned count residual | 2.77 σ |

`propagation.extinction-simtel-table`: 10/10 gated checks pass. [metrics.json](propagation.extinction-simtel-table/metrics.json)

![Weighted mode (photon weight × transmission, no photons dropped): obdeect transmission against the sim_telarray table.](propagation.extinction-simtel-table/extinction-weighted.png)

*Weighted mode (photon weight × transmission, no photons dropped): obdeect transmission against the sim_telarray table.*

<a id="propagation-atmosphere-corsika"></a>

### Refraction and timing vs CORSIKA atmo — PASS

Case: Atmosphere refraction against compiled CORSIKA IACT/atmo

Refraction and travel time against the compiled CORSIKA atmosphere code (atmo.c) for emission heights 3–20 km and zenith 0–60°.

| Quantity | Value |
|---|---|
| Samples (bent) | 24 (24) |
| Largest displacement error | 4.4e-04 m |
| Largest travel-time error | 1.6e-03 ns |
| Largest direction-cosine error | 1.6e-12 |

`propagation.atmosphere-corsika`: 5/5 gated checks pass. [metrics.json](propagation.atmosphere-corsika/metrics.json)

![obdeect − CORSIKA: direction cosine, displacement and travel time against emission height, per zenith angle.](propagation.atmosphere-corsika/atmosphere-reference.png)

*obdeect − CORSIKA: direction cosine, displacement and travel time against emission height, per zenith angle.*

<a id="propagation-corsika-to-sky-scattering"></a>

### Real CORSIKA shower through to-sky and single scattering — ERROR

`propagation.corsika-to-sky-scattering`: 0/0 gated checks pass.

<a id="propagation-simtools-synthetic-atmosphere"></a>

### Synthetic simtools ECSV atmosphere tables and telescope path depth — BLOCKED

`propagation.simtools-synthetic-atmosphere`: 0/0 gated checks pass; missing: `simtools-derive-atmosphere-optical-tables`.

<a id="propagation-upward-geometry"></a>

### Upward photons: straight line in plane mode — PASS

Case: Upward photons in plane mode: straight-line crossing point and time from below the plane (float32 ulp), direction kept, G to sky round trip

Photons emitted below the telescope plane (0 to 500 m) with directions from vertical to 89.5 deg, all azimuths. Reference: the straight line from the emission point with the stored float32 direction, t = t0 + path / c. Errors in float32 spacing of the output (0.5 ulp is the rounding of a stored value). The G to sky conversion (to_sky) returns the emission positions and times within its float32 error budget.

| Quantity | Value |
|---|---|
| Photons (samples) | 140 |
| Max position / time error [ulp] | 0.50 / 0.50 |
| Max direction error | 0.0e+00 |
| Round trip (in units of its budget) | 0.315 |

`propagation.upward-geometry`: 6/6 gated checks pass. [metrics.json](propagation.upward-geometry/metrics.json) · [details.json](propagation.upward-geometry/details.json)

![Position error in float32 ulp against zenith angle (obdeect, black dashed: the rounding of a stored value).](propagation.upward-geometry/upward-geometry.png)

*Position error in float32 ulp against zenith angle (obdeect, black dashed: the rounding of a stored value).*

<a id="propagation-upward-refraction"></a>

### Upward and reversed photons: Snell bending — PASS

Case: Upward and reversed downward photons bent by Snell's law against a scipy quad integral (shift within max(1e-6 m, float32 ulp of the output), time 1e-6 ns; 1.4e-5 ns near the horizon); turning over reported as turns_over

Upward photons bent by Snell's law (n sin theta = const) with an atmospheric profile, against scipy quadrature of the same profile (ln(n-1) spline, documented interpolation). Gates: time 1e-6 ns (1.4e-5 ns at 85 and 88 deg, the documented accuracy near the horizon); shift within max(1e-6 m, one float32 ulp of the stored output position) per sample, since the output is stored as float32 (at 240 m one ulp is 1.5e-5 m). A photon that turns over must be dropped as turns_over. Reversed: downward photons from above the plane with the same Snell constant and the reversed direction.

| Quantity | Value |
|---|---|
| Upward: shift / direction / time (≤80 deg) error | 2.27e-06 m / 2.9e-08 / 3.1e-08 ns |
| Upward: time error at 85, 88 deg [ns] | 3.8e-06 |
| Turnover reported as turns_over (1 = yes) | 1 |
| Reversed: shift / direction / time error | 5.18e-06 m / 2.7e-08 / 1.1e-06 ns |

`propagation.upward-refraction`: 11/11 gated checks pass. [metrics.json](propagation.upward-refraction/metrics.json) · [details.json](propagation.upward-refraction/details.json)

![Travel-time error of the upward photons against zenith angle (log scale), with the 1e-6 ns gate.](propagation.upward-refraction/upward-refraction.png)

*Travel-time error of the upward photons against zenith angle (log scale), with the 1e-6 ns gate.*

<a id="propagation-upward-extinction"></a>

### Upward photons: transmission — PASS

Case: Upward photons: plane-parallel and spherical transmission against independent table references (log10-linear tau, slant integral), flat limit, downward rows bit-identical

Transmission of upward photons: plane-parallel exp(-|tau(h_t) - tau(h_e)| / |cz|) with tau from the extinction table (log10-linear in height, linear in wavelength); spherical exp(-slant depth) with the slant integral of |dtau/dh| / cos(theta); R to infinity must give the plane-parallel value. Downward photons in the same run must be bit-identical to a downward-only run.

| Quantity | Value |
|---|---|
| Samples | 300 |
| Max |obdeect - reference|: plane / spherical / flat limit | 3.7e-08 / 3.6e-08 / 3.8e-08 |
| Downward mismatches (plane / spherical) | 0 / 0 |

`propagation.upward-extinction`: 7/7 gated checks pass. [metrics.json](propagation.upward-extinction/metrics.json) · [details.json](propagation.upward-extinction/details.json)

![Transmission of upward photons: obdeect against the independent reference, plane-parallel (left) and spherical (right).](propagation.upward-extinction/upward-extinction.png)

*Transmission of upward photons: obdeect against the independent reference, plane-parallel (left) and spherical (right).*

<a id="propagation-upward-lidar"></a>

### Upward laser light: single scattering into an off-axis telescope — PASS

Case: Upward laser light, single scattering into off-axis telescopes (100 m and 1 km, 20 deg tilt) and a vertical downward control, against the numerical lidar equation (total and per arrival-time bin); scattered photons through the sky to G keep the sign of cz

A laser at 1 m above the observation level (when this case ran, obdeect scattered primaries only above it; it now also scatters upward primaries starting on the observation level, not rerun here) fires upwards at 20 deg from the zenith, w = 1 at 355 nm, with the molecular and aerosol table of the scattering cases. Single scattering (obdeect, one primary per call) into a telescope sphere of radius 12.5 m centred 30 m above the observation level, at 100 m and 1 km horizontal distance; scattering points below the centre send light upwards. A vertical downward beam from 48 km above the observation level into the 100 m telescope is the downward control. The reference is the numerical lidar equation written in the adapter with numpy and the documented phase functions (Rayleigh with the table depolarization, Henyey-Greenstein), the transmission table of the telescope path, the aim-point disc average of the documented estimator, and the arrival time (s + D) / c at the sphere centre (no air profile). Gates: total yield pull within 4 standard errors; per-bin chi2/ndf within 3 sigma of one and per-bin pulls within 4; scattered photons sent through the sky to G with extinction off: photons reaching the plane with cz > 0 from below it and cz < 0 from above it, and the photons moving away, exact; empty reference bins receive no photons.

| Quantity | Value |
|---|---|
| Primaries per configuration | 12000 |
| Total yield pull: 100 m up / 1 km up / 100 m down | -0.71 / -0.18 / -1.56 |
| Time chi2/ndf: 100 m up / 1 km up / 100 m down | 0.97 / 1.16 / 1.04 |
| Largest time-bin pull: 100 m up / 1 km up / 100 m down | 1.81 / 1.74 / 2.39 |
| Plane count errors (up / down / moving away), 100 m up | 0 / 0 / 0 |
| Empty bins with photons; reference quadrature change | 0.0 / 8.6e-06 |

`propagation.upward-lidar`: 21/21 gated checks pass. [metrics.json](propagation.upward-lidar/metrics.json) · [details.json](propagation.upward-lidar/details.json)

![Top: scattered photons per primary per microsecond against arrival time at the sphere centre, obdeect (markers with errors) and the reference (black dashed). Bottom: per-bin pulls, with the dashed zero line and the 4 sigma limits (dotted).](propagation.upward-lidar/upward-lidar.png)

*Top: scattered photons per primary per microsecond against arrival time at the sphere centre, obdeect (markers with errors) and the reference (black dashed). Bottom: per-bin pulls, with the dashed zero line and the 4 sigma limits (dotted).*

<a id="propagation-direction-losses"></a>

### Loss accounting of mixed directions — PASS

Case: Mixed-direction population (reaching, moving away, horizontal, below ground, turned over): exact counts per loss category, photons in = photons out + dropped

A population of downward and upward photons above and below the plane, horizontal photons, photons below ground and an upward photon that turns over (profile). The expected reason of each category is written in the adapter; the counts per reason, the outputs of the reaching photons and the balance photons in = out + dropped are checked exactly.

| Quantity | Value |
|---|---|
| Photons | 200 |
| Count errors per reason / output / reaching up / down | 0 / 0 / 0 / 0 |
| Balance / dropped-sum error | 0 / 0 |

`propagation.direction-losses`: 8/8 gated checks pass. [metrics.json](propagation.direction-losses/metrics.json) · [details.json](propagation.direction-losses/details.json)

<a id="propagation-sphere-geometry"></a>

### Sphere representation of the atmosphere stage: geometry, refraction and determinism — PASS

Case: Sphere representation of the atmosphere stage: straight-line entry, path, time and drop reasons (float32 budget); refraction against a scipy ray integral (hybrid rule, integrator, turning ray); determinism over chunks, threads and order

Sky photons in all directions (downward, horizontal, upward from below, emitted inside the sphere, below the observation level, aimed past the sphere) against one telescope of radius 12.5 m at 20 m. Without refraction the references are the straight-line entry points, times and drop reasons, compared with a float32 budget (one spacing plus the direction budget 2 eps s, since the stored direction is unit to 6e-8). With the atmospheric profile the reference integrates the ray equation d(n d)/ds = grad n with scipy (DOP853, rtol 1e-12; the same profile interpolation as the documented one), with a two-phase search so that the sphere chord (about 14 m) is always resolved. Gates: hybrid rows and integrator rows 1e-4 m; times 1e-4 ns plus one float32 spacing; a turning ray (apex about 870 m, path 560 km, sphere centred on its descending crossing) 5e-3 m. Determinism: identical rows for chunk sizes 1 and 7, four threads, and a permuted input order.

| Quantity | Value |
|---|---|
| No refraction: kept mismatches / drop mismatches | 0 / 0+0 |
| No refraction: largest error / float32 budget | 0.50 |
| Refraction: hybrid rule position [m] (gate 1e-4) | 2.2e-05 |
| Refraction: integrator position [m] (gate 1e-4) | 5.6e-07 |
| Turning ray: position [m] (gate 5e-3) | 1.3e-03 |
| Determinism: bit mismatches | 0 |

`propagation.sphere-geometry`: 15/15 gated checks pass. [metrics.json](propagation.sphere-geometry/metrics.json) · [details.json](propagation.sphere-geometry/details.json)

<a id="propagation-sphere-extinction"></a>

### Extinction of sphere rows: plane formula, chord integral (flat and spherical), continuity at |u| = 0.1, plane and sphere rows — PASS

Case: Extinction of sphere rows: steep rows against the plane formula, near-horizontal and horizontal rows against the chord integral of the transmission table (flat and spherical), continuity at |u| = 0.1, plane and sphere rows of the same photons, emitted-inside rows

Sky photons aimed at one telescope (centre 30 m above the observation level, radius 12.5 m; transmission table fixtures/atm_trans_2000_1_10_0_0_2000.dat, H2 = 2000 m, no profile). The run is weighted with store_p, so each row's p is its transmission. Reference, written in the adapter from the table class (log10-linear in height, linear in wavelength, derivative of the same interpolation) and scipy quad: for steep rows (|u| >= 0.1) p = exp(-|tau(h_E) - tau(h_Q)|/|u|) with h_E = zem and h_Q the altitude of the row point; for |u| < 0.1 the chord integral of k = |dtau/dh| from E = Q - L d to Q, flat (h linear) and spherical (Earth radius 6371315 m, centre (0, 0, -(R + H2)), h = |X - centre| - R). Continuity: the two reference forms agree at |u| = 0.1, and rows on both sides of 0.1 agree with their branch. Plane and sphere rows of the same photons, the sphere entry on the equator of the telescope: transmissions agree to 1e-6. Photons emitted inside the sphere have p = 1. Gate: 1e-6 relative (the documented quadrature agreement); the spherical chord is the open point (see the report).

`propagation.sphere-extinction`: 15/15 gated checks pass. [metrics.json](propagation.sphere-extinction/metrics.json) · [details.json](propagation.sphere-extinction/details.json)

## 3. Light sources

**Kind of test:** Monte Carlo.

obdeect light sources against the sim_telarray LightEmission programs and analytic expectations: photon yield, directions, times and wavelengths at emission, then camera photoelectrons in sim_telarray. Signed values are obdeect / reference − 1; ratios are obdeect / reference.

<!-- notes:sources -->

<!-- /notes -->

<a id="sources-led-reference"></a>

### LED vs pixled — PASS

Case: sources.led-reference

LED in the camera against the pixled reference program: identical photons expected.

| Quantity | Value |
|---|---|
| Photons (obdeect / reference) | 60 / 60 |
| Largest per-event photon difference | 0.0 |
| Position centroid difference | 1.05e-08 cm |

`sources.led-reference`: 8/8 gated checks pass. [metrics.json](sources.led-reference/metrics.json) · [details.json](sources.led-reference/details.json)

<a id="sources-flasher-dish"></a>

### Flasher on the dish vs ff-1m — PASS

Case: Dish flasher versus ff-1m (emission; camera stage in details.json)

Flasher on the dish axis against ff-1m: emission (stage 1), then camera photoelectrons through sim_telarray (stage 2).

Rerun 2026-12-01f: observation level 2150 m (site altitude) and `--emission-altitude 2166` (emission altitude of the reference flasher: 2150 m + 16 m, ff-1m `--distance` 1600 cm above the telescope reference plane; the reference bunches carry zem 2166 m). Stage 2: camera p.e. per event 49089 (candidate) against 49141 (reference), ratio 0.9989 ± 0.0018, 5/5 triggered events each, image reduced chi2 0.99. Photons per event ratio 0.9983 ± 0.0007. The rerun changed no sign or geometry; the figure below is from rerun 2026-12-01d.

Rerun 2026-12-01d with the camera-frame sign (dish at camera z = -16 m, emitting along +z, `obdeect sources run flasher --type dish`). Stage 1 compares the camera-frame output at the camera plane (arrival time, no time correction); the plane crossing equals the old sky-frame crossing to float32 precision. Stage 2 feeds the camera-frame photons to sim_telarray directly (`to-simtel --camera-map` class 1, `Bypass_Optics=1`), as in the pipelines guide. The dish run uses observation level 2166 m, so that the bunches carry zem = 2166 m as the ff-1m bunches do (the camera-frame output has no zem column; to-simtel then takes observation level + z, which gave 2150 m and no detections).

| Quantity | Value |
|---|---|
| Photons per event | 1.0001 ± 0.0007 |
| Direction mean cx / cy | +0.26 σ / -0.14 σ |
| Arrival time mean (after frame correction) | -0.006 ± 0.000 ns |
| Camera p.e. | 0.9984 ± 0.0024 |
| Camera image χ²/ndf | 1.01 |

`sources.flasher-dish`: 14/14 gated checks pass (rerun 2026-12-01f, `results/rerun-2026-12-01f/sources.flasher-dish`; the earlier rerun 2026-12-01d also passed). The ff-1m reference is not seeded: two reruns of the same case gave photons 1.0004 ± 0.0009 and camera p.e. 0.9992 ± 0.0023 (both within their errors of the values above). [metrics.json](sources.flasher-dish/metrics.json) · [details.json](sources.flasher-dish/details.json)

![Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.](sources.flasher-dish/stage1.png)

*Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.*

> **Expected differences.** Time panel: ff-1m writes times in steps of 1/32 ns, so its histogram is a row of spikes; obdeect times are continuous. Both cover the same window; the mean difference is -0.006 ns (limit 0.05 ns). Wavelength: both are monochromatic.

<a id="sources-flasher-secondary"></a>

### Flasher via secondary mirror vs ff-gct — PASS

Case: Secondary flasher versus ff-gct (stage 1 emission)

Flashers at the camera corners, light reflected by the secondary mirror, against ff-gct; camera photoelectrons through sim_telarray.

| Quantity | Value |
|---|---|
| Photons per event | 1.0001 ± 0.0022 |
| Arrival time mean | +0.006 ± 0.003 ns |
| Camera p.e. | – |
| Camera image χ²/ndf | – |

`sources.flasher-secondary`: 12/12 gated checks pass. [metrics.json](sources.flasher-secondary/metrics.json) · [details.json](sources.flasher-secondary/details.json)

![Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.](sources.flasher-secondary/stage1.png)

*Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.*

> **Expected differences.** Time panel: ff-gct writes times in steps of 1/32 ns, so its histogram has regular spikes on the same falling distribution; obdeect times are continuous. Mean difference +0.006 ns (limit 0.05 ns). Times are compared with the ff-gct time model: photons with |cz| ≥ 0.3 within the camera radius on both sides.

<a id="sources-point-source"></a>

### Point source vs xyzls — PASS

Case: Point source versus xyzls (emission; camera stage in details.json)

Isotropic point source at a distance against xyzls; photons accepted by the telescope and camera photoelectrons.

| Quantity | Value |
|---|---|
| Accepted photons (gated) | 0.997 ± 0.012 |
| Raw photons (recorded only) | 0.999 ± 0.002 |
| Arrival time mean | +0.005 ± 0.001 ns |
| Camera p.e. | 0.992 ± 0.005 |

`sources.point-source`: 14/14 gated checks pass. [metrics.json](sources.point-source/metrics.json) · [details.json](sources.point-source/details.json)

![Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.](sources.point-source/stage1.png)

*Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.*

<a id="sources-beam-scan"></a>

### Beam scan vs xyls — PASS

Case: Beam scan versus xyls (emission; camera stage in details.json)

Scanning laser beam against the LightEmission beam program.

| Quantity | Value |
|---|---|
| Photons per event | 0.997 ± 0.006 |
| Direction mean cx / cy | +0.00 σ / +0.00 σ |

`sources.beam-scan`: 12/12 gated checks pass. [metrics.json](sources.beam-scan/metrics.json) · [details.json](sources.beam-scan/details.json)

![Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.](sources.beam-scan/stage1.png)

*Emission: direction cosines, arrival time at the reference plane (obdeect times moved to the plane, as in the metrics) and wavelength of obdeect and LightEmission photons.*

<a id="sources-laser-beam"></a>

### Laser beam geometry vs ls-beam — PASS

Case: Laser beam (pulse model) versus ls-beam: FoV entry, path, direction, photon number (FoV exit, yield, time and camera not compared)

Pulsed-laser port of the old laser-beam geometry (upward beam, zenith 60 deg, azimuth 180 deg, 355 nm, parallel). The pulse starts at the FoV entry of the old beam with the old photon number (1000 per m x FoV path 131.65 m = 131 652 photons; E = N h c / lambda = 7.3668e-14 J). The derivation is in `adapters/laser_pulse.py`. Rerun 2026-12-01c with the laser on the observation level, `results/rerun-2026-12-01c/laser-beam`.

| Quantity | Value | Limit |
|---|---|---|
| Entry offset obdeect start to ls-beam entry | 0.47 mm | 0.1 m (ls-beam step) |
| Path ls-beam minus analytic | -0.48 mm | 0.1 m |
| Analytic entry offset | 2.1 um | 1 mm |
| Direction error (max) | 1.6e-8 rad | 1e-6 rad |
| Photon weight sum / expected | 131 652.496 / 131 652.498 (rel. -9.5e-9) | 1e-6 |
| ls-beam entry/exit off the beam line | 0.26 mm | 1 cm |
| ls-beam emission altitudes outside the segment | 0 of 18 | 0 |

`sources.laser-beam`: 8/8 gated checks pass. [metrics.json](../../../results/rerun-2026-12-01c/laser-beam/sources.laser-beam/metrics.json) · [details.json](../../../results/rerun-2026-12-01c/laser-beam/sources.laser-beam/details.json)

<a id="sources-night-sky"></a>

### Night sky vs analytic and nsbls — PASS

Case: Night sky versus nsbls: yield, rate, direction, projected area, time, camera p.e.

Night-sky background source against the analytic flux and nsbls; camera photoelectrons through sim_telarray.

| Quantity | Value |
|---|---|
| Rate, relative error vs configured | 9.2e-08 |
| Area-uniform entry (KS, critical) | 0.0005 (0.0011) |
| Flat pulse (KS, critical) | 0.0006 (0.0011) |
| Camera p.e. vs nsbls (recorded only) | 0.797 ± 0.006 |

`sources.night-sky`: 12/12 gated checks pass. [metrics.json](sources.night-sky/metrics.json) · [details.json](sources.night-sky/details.json)

![Angular distribution in the cone, projected entry point (uniform expected), time at the centre plane, and camera p.e. per triggered event.](sources.night-sky/night-sky.png)

*Angular distribution in the cone, projected entry point (uniform expected), time at the centre plane, and camera p.e. per triggered event.*

> **Expected differences.** The nsbls curves differ because nsbls is wrong, not obdeect. Projected entry point (top right): an isotropic flux is flat in ρ²; obdeect is flat (KS 0.0005, critical 0.0011), nsbls piles up at the centre (KS 0.45) because it draws the radius as 1 − sqrt(u) instead of sqrt(u) and rotates the entry point with the wrong azimuth (`IactLightEmission.cc` ~l.1395). Time (bottom left): the wrong entry points give nsbls a spread of 3.6 ns; obdeect has the configured pulse (0.29 ns). Camera (bottom right): nsbls puts more light on the dish centre, so its camera sees more; obdeect / nsbls = 0.80, recorded only. With the nsbls sampler in obdeect (2026-11-13 report) the camera ratio was 0.998 ± 0.009.

<a id="sources-muon-track"></a>

### Muon track vs fake-muon and analytic — PASS

Case: Muon track versus fake-muon: yield, Cherenkov angle, spectrum, time, camera p.e.

Muon track against fake-muon and the analytic Cherenkov expectation; camera photoelectrons through sim_telarray.

| Quantity | Value |
|---|---|
| Photon yield (obdeect / fake-muon) | 1.0003 ± 0.0029 |
| Time vs analytic | -1.1e-05 ns, KS 0.0002 |
| Camera p.e. | 1.010 ± 0.011 |

`sources.muon-track`: 18/18 gated checks pass. [metrics.json](sources.muon-track/metrics.json) · [details.json](sources.muon-track/details.json)

![Wavelength against 1/λ², Cherenkov angle residual, arrival time against the analytic distribution (black), and camera p.e. per triggered event.](sources.muon-track/muon-track.png)

*Wavelength against 1/λ², Cherenkov angle residual, arrival time against the analytic distribution (black), and camera p.e. per triggered event.*

> **Expected differences.** Time (bottom left): fake-muon writes times in steps of 1/32 ns (comb); obdeect follows the analytic distribution (black; mean difference -1.1e-05 ns, KS 0.0002, critical 0.0056). Cherenkov angle (top right): the edges differ by about 1e-7 in cos θ, far below what an image resolves. Wavelength and camera p.e. agree.

<a id="sources-isotropic-to-plane"></a>

### Isotropic light to the plane, upward plane wave and upward laser beam (analytic) — PASS

Case: Isotropic light to the plane z = 0 (to_plane_z0), upward plane wave, upward and horizontal laser beams (horizontal: start distance accepted, start height rejected): kept fraction, radial density, times, directions, rejections

Isotropic point source at height H = 100 m above the plane z = 0 and at −H below it, 2e5 photons each, moved to the plane with `to_plane_z0`. Photons that move away from the plane are dropped and counted (`not_on_plane`). Kept fraction 1/2 (binomial), kept + not_on_plane = N exactly, radial density on the plane H/(r² + H²)^(3/2) in equal-probability radial bins, and arrival times sqrt(r² + H²)/c to float32 rounding. Then an upward plane wave (source below the disc): direction, start plane and target disc; a horizontal `towards_source` and a start plane on the wrong side must be rejected. Last, the upward laser beam preset: direction, start height on the beam, cone bound, tilt limit from the zenith; a horizontal beam is accepted with a start distance (on the beam at the laser height, exact to float32) and rejected with a start height; tilts above the limit and start heights below the laser must be rejected. All references are analytic and written in the adapter.

| Quantity | Value |
|---|---|
| Kept fraction, source above / below (pull) | 0.26 σ (max of both) |
| Photon balance error (kept + not on plane − N) | 0.0 |
| Radial χ²/ndf (19 dof, larger of the two heights) | 0.97 |
| Largest arrival time error (float32 ulp) | 1.72 |
| Plane wave: direction error [deg]; start plane error [m] | 1.1e-06; 0.0e+00 |
| Plane wave rejected (horizontal, wrong-side start) | 2 of 2 |
| Laser: direction error [deg]; start error [m] | 3.6e-07; 7.5e-04 |
| Laser rejected (horizontal, tilt above limit, start below laser) | 3 of 3 |

`sources.isotropic-to-plane`: 22/22 gated checks pass. [metrics.json](sources.isotropic-to-plane/metrics.json) · [details.json](sources.isotropic-to-plane/details.json)

![Radial density of isotropic light on the plane for a source at +H and −H (obdeect markers, both heights) against the analytic density (black dashed); bottom: pulls per radial bin, with ±2 σ band.](sources.isotropic-to-plane/isotropic-radial.png)

*Radial density of isotropic light on the plane for a source at +H and −H (obdeect markers, both heights) against the analytic density (black dashed); bottom: pulls per radial bin, with ±2 σ band.*

![Target points of the upward plane wave on the disc (obdeect), with the disc boundary (analytic).](sources.isotropic-to-plane/plane-wave-targets.png)

*Target points of the upward plane wave on the disc (obdeect), with the disc boundary (analytic).*

<a id="sources-illuminator-illn-01"></a>

### Illuminator ILLN-01 vs xyzls — PASS

Case: Illuminator ILLN-01 versus xyzls at 3 distances (emission; camera stage in details.json)

Illuminator ILLN-01 against xyzls at three distances: emission (photon yield, directions, times, wavelengths) and camera stage in details.json.

`sources.illuminator-illn-01`: 36/36 gated checks pass. [metrics.json](sources.illuminator-illn-01/metrics.json) · [details.json](sources.illuminator-illn-01/details.json)

Other figures:

![stage1-half](sources.illuminator-illn-01/half/stage1-half.png)
![stage1-nominal](sources.illuminator-illn-01/nominal/stage1-nominal.png)
![stage1-x2](sources.illuminator-illn-01/x2/stage1-x2.png)

<a id="sources-illuminator-ills-01"></a>

### Illuminator ILLS-01 vs xyzls — PASS

Case: Illuminator ILLS-01 versus xyzls at 3 distances (emission; camera stage in details.json)

Illuminator ILLS-01 against xyzls at three distances: emission (photon yield, directions, times, wavelengths) and camera stage in details.json.

`sources.illuminator-ills-01`: 36/36 gated checks pass. [metrics.json](sources.illuminator-ills-01/metrics.json) · [details.json](sources.illuminator-ills-01/details.json)

Other figures:

![stage1-half](sources.illuminator-ills-01/half/stage1-half.png)
![stage1-nominal](sources.illuminator-ills-01/nominal/stage1-nominal.png)
![stage1-x2](sources.illuminator-ills-01/x2/stage1-x2.png)

<a id="sources-night-sky-camera"></a>

### Night-sky camera p.e. vs analytic expectation — PASS

Case: Night-sky camera p.e. versus analytic expectation (rate x area x solid angle x efficiencies; no nsbls)

Night-sky background through sim_telarray's camera, against the analytic expectation (rate x area x solid angle x efficiencies). No nsbls comparison.

`sources.night-sky-camera`: 2/2 gated checks pass. [metrics.json](sources.night-sky-camera/metrics.json) · [details.json](sources.night-sky-camera/details.json)

Other figures:

![night-sky-camera](sources.night-sky-camera/night-sky-camera.png)

<a id="sources-laser-beam-scattered"></a>

### Laser beam scattered light: obdeect single scattering versus analytic integral (ls-beam recorded) — PASS

Rerun 2026-12-01c, `results/rerun-2026-12-01c/laser-beam-scattered` (same numbers as 2026-12-01b). Pulse from the FoV entry at 2341 m, downward beam (zenith 108.5 deg, azimuth 0), N = 693 594 photons, E = 3.8811e-13 J, 231 198 rows (3 photons each, as before). Scattering runs from the entry to the ground (path 7377.6 m).

| Quantity | obdeect | analytic | Limit |
|---|---|---|---|
| Scattered weight (Python API, 4 seeds) | 0.544571 (se 2.5e-6 rel.) | 0.544614 | ratio 0.99992, limit max(1 %, 5 se) |
| Scattered weight, CLI (weighted, with minus without scattering) | 0.544397 | – | 0.04 % from the API |
| Mean cos(theta) | -0.613924 | -0.613888 | delta -3.7e-5 (se 1.2e-4) |
| Mean cos^2(theta) | 0.441863 | 0.441821 | delta 4.2e-5 |
| Mean altitude of scattering points | 1542.95 m | 1543.02 m | delta -0.07 m |
| Primary weight sum | 693 593.67 | 693 593.66 (N) | – |

`sources.laser-beam-scattered`: 6/6 gated checks pass. [metrics.json](../../../results/rerun-2026-12-01c/laser-beam-scattered/sources.laser-beam-scattered/metrics.json) · [details.json](../../../results/rerun-2026-12-01c/laser-beam-scattered/sources.laser-beam-scattered/details.json)

<a id="sources-ground-muon"></a>

### Ground-frame sources: muon-like line through the telescope sphere and an isotropic point — PASS

Case: Ground-frame sources with the telescope sphere: a muon-like line crossing the sphere (inside emission points, entry points with analytic path and time) and an isotropic point outside (kept fraction, binomial)

A 120 m track at 3.6 m impact (1e5 photons, Cherenkov cone 1.2 degrees, beta = 1) and an isotropic point 57 m from the sphere centre (2e5 photons), frame ground, one telescope of radius 12.5 m. Every row is checked against the analytic geometry, with its emission point rebuilt from the row: inside rows are the emission points on the track (path 0); entry points lie on the sphere with path |r - P| and time (s_emit + path)/c; zem is the observation level plus the emission height. Counts: the inside rows of the track are Binomial(N, chord/L), the kept point photons Binomial(N, (1 - sqrt(1 - (R/D)^2))/2), both as pulls; misses_sphere equals the photons emitted minus the rows written.

| Quantity | Value |
|---|---|
| Rows written / misses (run_end) | 62365 / 237635 |
| Track inside rows: pull vs chord fraction | +0.71 |
| Point rows: pull vs solid angle | -0.66 |
| Largest distance of emission points from the track [m] | 2.0e-07 |
| Largest entry-radius error [m] | 5.0e-07 |

`sources.ground-muon`: 15/15 gated checks pass. [metrics.json](sources.ground-muon/metrics.json) · [details.json](sources.ground-muon/details.json)

## 4. Telescope optics

**Kind of test:** Ray tracing.

Ray tracing of obdeect against sim_telarray for the same telescope model, star light at 0–4° off axis along two directions: PSF (D80), effective mirror area and effective focal length.

<!-- notes:optics -->

<!-- /notes -->

<a id="optics-lst-7-0-0"></a>

### Optics lst-7.0.0 — PASS

Case: Optics LSTN-01 (model 7.0.0): simtools sim_telarray vs obdeect, offsets 0-4 deg, N/E

sim_telarray ray tracing (via simtools) against obdeect for the same telescope model: a star at 10 km, 0–4° off axis, moved along x (E/W) and along y (N/S). PSF (D80), effective mirror area and effective focal length per offset.

| Quantity | Value |
|---|---|
| Offsets | 9 |
| Largest PSF (D80) difference | 0.53% |
| Largest effective area difference | 0.09% |
| Largest effective focal length difference | 0.018% |

`optics.lst-7.0.0`: 5/5 gated checks pass. [metrics.json](optics.lst-7.0.0/metrics.json) · [details.json](optics.lst-7.0.0/details.json)

![obdeect (blue) and sim_telarray (orange) against off-axis angle; filled circles and solid lines: star offset along x (E/W), open squares and dashed lines: along y (N/S). On axis there is one point.](optics.lst-7.0.0/optics_values.png)

*obdeect (blue) and sim_telarray (orange) against off-axis angle; filled circles and solid lines: star offset along x (E/W), open squares and dashed lines: along y (N/S). On axis there is one point.*

![obdeect / sim_telarray − 1 against off-axis angle, per offset direction; shaded band = limit.](optics.lst-7.0.0/optics_relative_difference.png)

*obdeect / sim_telarray − 1 against off-axis angle, per offset direction; shaded band = limit.*

Plots written by simtools (one program each): [obdeect/validate_optics_LSTN-01_eff_area.png](optics.lst-7.0.0/obdeect/validate_optics_LSTN-01_eff_area.png) · [obdeect/validate_optics_LSTN-01_eff_flen.png](optics.lst-7.0.0/obdeect/validate_optics_LSTN-01_eff_flen.png) · [obdeect/validate_optics_LSTN-01_psf_cm.png](optics.lst-7.0.0/obdeect/validate_optics_LSTN-01_psf_cm.png) · [obdeect/validate_optics_LSTN-01_psf_deg.png](optics.lst-7.0.0/obdeect/validate_optics_LSTN-01_psf_deg.png) · [sim_telarray/validate_optics_LSTN-01_eff_area.png](optics.lst-7.0.0/sim_telarray/validate_optics_LSTN-01_eff_area.png) · [sim_telarray/validate_optics_LSTN-01_eff_flen.png](optics.lst-7.0.0/sim_telarray/validate_optics_LSTN-01_eff_flen.png) · [sim_telarray/validate_optics_LSTN-01_psf_cm.png](optics.lst-7.0.0/sim_telarray/validate_optics_LSTN-01_psf_cm.png) · [sim_telarray/validate_optics_LSTN-01_psf_deg.png](optics.lst-7.0.0/sim_telarray/validate_optics_LSTN-01_psf_deg.png)

<a id="optics-mst-7-0-0"></a>

### Optics mst-7.0.0 — PASS

Case: Optics MSTN-01 (model 7.0.0): simtools sim_telarray vs obdeect, offsets 0-4 deg, N/E

sim_telarray ray tracing (via simtools) against obdeect for the same telescope model: a star at 10 km, 0–4° off axis, moved along x (E/W) and along y (N/S). PSF (D80), effective mirror area and effective focal length per offset.

| Quantity | Value |
|---|---|
| Offsets | 9 |
| Largest PSF (D80) difference | 1.32% |
| Largest effective area difference | 0.18% |
| Largest effective focal length difference | 0.059% |

`optics.mst-7.0.0`: 5/5 gated checks pass. [metrics.json](optics.mst-7.0.0/metrics.json) · [details.json](optics.mst-7.0.0/details.json)

![obdeect (blue) and sim_telarray (orange) against off-axis angle; filled circles and solid lines: star offset along x (E/W), open squares and dashed lines: along y (N/S). On axis there is one point.](optics.mst-7.0.0/optics_values.png)

*obdeect (blue) and sim_telarray (orange) against off-axis angle; filled circles and solid lines: star offset along x (E/W), open squares and dashed lines: along y (N/S). On axis there is one point.*

![obdeect / sim_telarray − 1 against off-axis angle, per offset direction; shaded band = limit.](optics.mst-7.0.0/optics_relative_difference.png)

*obdeect / sim_telarray − 1 against off-axis angle, per offset direction; shaded band = limit.*

Plots written by simtools (one program each): [obdeect/validate_optics_MSTN-01_eff_area.png](optics.mst-7.0.0/obdeect/validate_optics_MSTN-01_eff_area.png) · [obdeect/validate_optics_MSTN-01_eff_flen.png](optics.mst-7.0.0/obdeect/validate_optics_MSTN-01_eff_flen.png) · [obdeect/validate_optics_MSTN-01_psf_cm.png](optics.mst-7.0.0/obdeect/validate_optics_MSTN-01_psf_cm.png) · [obdeect/validate_optics_MSTN-01_psf_deg.png](optics.mst-7.0.0/obdeect/validate_optics_MSTN-01_psf_deg.png) · [sim_telarray/validate_optics_MSTN-01_eff_area.png](optics.mst-7.0.0/sim_telarray/validate_optics_MSTN-01_eff_area.png) · [sim_telarray/validate_optics_MSTN-01_eff_flen.png](optics.mst-7.0.0/sim_telarray/validate_optics_MSTN-01_eff_flen.png) · [sim_telarray/validate_optics_MSTN-01_psf_cm.png](optics.mst-7.0.0/sim_telarray/validate_optics_MSTN-01_psf_cm.png) · [sim_telarray/validate_optics_MSTN-01_psf_deg.png](optics.mst-7.0.0/sim_telarray/validate_optics_MSTN-01_psf_deg.png)

<a id="optics-sst-7-0-0"></a>

### Optics sst-7.0.0 — PASS

Case: Optics SSTS-01 (dual mirror) (model 7.0.0): simtools sim_telarray vs obdeect, offsets 0-4 deg, N/E

sim_telarray ray tracing (via simtools) against obdeect for the same telescope model: a star at 10 km, 0–4° off axis, moved along x (E/W) and along y (N/S). PSF (D80), effective mirror area and effective focal length per offset.

| Quantity | Value |
|---|---|
| Offsets | 9 |
| Largest PSF (D80) difference | 0.13% |
| Largest effective area difference | 0.33% |
| Largest effective focal length difference | 0.010% |

`optics.sst-7.0.0`: 5/5 gated checks pass. [metrics.json](optics.sst-7.0.0/metrics.json) · [details.json](optics.sst-7.0.0/details.json)

![obdeect (blue) and sim_telarray (orange) against off-axis angle; filled circles and solid lines: star offset along x (E/W), open squares and dashed lines: along y (N/S). On axis there is one point.](optics.sst-7.0.0/optics_values.png)

*obdeect (blue) and sim_telarray (orange) against off-axis angle; filled circles and solid lines: star offset along x (E/W), open squares and dashed lines: along y (N/S). On axis there is one point.*

![obdeect / sim_telarray − 1 against off-axis angle, per offset direction; shaded band = limit.](optics.sst-7.0.0/optics_relative_difference.png)

*obdeect / sim_telarray − 1 against off-axis angle, per offset direction; shaded band = limit.*

Plots written by simtools (one program each): [obdeect/validate_optics_SSTS-01_eff_area.png](optics.sst-7.0.0/obdeect/validate_optics_SSTS-01_eff_area.png) · [obdeect/validate_optics_SSTS-01_eff_flen.png](optics.sst-7.0.0/obdeect/validate_optics_SSTS-01_eff_flen.png) · [obdeect/validate_optics_SSTS-01_psf_cm.png](optics.sst-7.0.0/obdeect/validate_optics_SSTS-01_psf_cm.png) · [obdeect/validate_optics_SSTS-01_psf_deg.png](optics.sst-7.0.0/obdeect/validate_optics_SSTS-01_psf_deg.png) · [sim_telarray/validate_optics_SSTS-01_eff_area.png](optics.sst-7.0.0/sim_telarray/validate_optics_SSTS-01_eff_area.png) · [sim_telarray/validate_optics_SSTS-01_eff_flen.png](optics.sst-7.0.0/sim_telarray/validate_optics_SSTS-01_eff_flen.png) · [sim_telarray/validate_optics_SSTS-01_psf_cm.png](optics.sst-7.0.0/sim_telarray/validate_optics_SSTS-01_psf_cm.png) · [sim_telarray/validate_optics_SSTS-01_psf_deg.png](optics.sst-7.0.0/sim_telarray/validate_optics_SSTS-01_psf_deg.png)

<a id="optics-upward-absorption"></a>

### Light from below on the optics: blocked fraction against the projected primary — PASS

Case: Light from below on the optics (LST, MST, SST and the segmented fixture): blocked fraction by the primary back against the projected primary, downward control bit-identical, determinism across threads, pools, chunks and row order

A uniform parallel beam from below (upward photons), along the telescope axis and at 20° and 45°, on a start disc larger than the primary, for the optical models LSTN-01, MSTN-01 and SSTS-01 (simulation models 7.0.0, compiled by obdeect) and for the segmented fixture of the obdeect tests. A photon that meets the back of a primary facet or segment is blocked there. The reference is the area of the primary projected along the beam onto the start plane, computed in the adapter from the mirror geometry of the optical model (facet caps and asphere segments; overlapping facet shadows counted once). Binomial pulls per model and inclination. Also: no photon is detected, the status counts add up to the input, every blocked photon names a primary or obscurer surface, the downward rows of a mixed beam are bit-identical to a downward-only trace, and the mixed beam gives identical results per photon for one thread, four threads, a thread pool, chunks of several sizes and a permuted row order.

| Quantity | Value |
|---|---|
| Mirror-back pull, real models (max |pull|, 9 beams) | 2.64 σ (limit 4) |
| Mirror-back pull, segmented fixture (max |pull|, 3 beams) | 1.14 σ (limit 4) |
| Detected photons from below | 0 |
| Status sum error (counts minus input) | 0 |
| Blocked photons on an unknown surface | 0 |
| Downward rows differing from downward-only trace | 0 |
| Determinism mismatches (threads, pool, chunks, order) | 0 |

`optics.upward-absorption`: 9/9 gated checks pass. [metrics.json](optics.upward-absorption/metrics.json) · [details.json](optics.upward-absorption/details.json)

![Start positions of the upward beam on the start plane for LST at 45°, coloured by the first hit: mirror back (primary), obscurer, direct focal surface. The dashed circle is the rim of the primary projected to the start plane (approximate).](optics.upward-absorption/upward-start-map.png)

*Start positions of the upward beam on the start plane for LST at 45°, coloured by the first hit: mirror back (primary), obscurer, direct focal surface. The dashed circle is the rim of the primary projected to the start plane (approximate).*

![Top: fraction of the beam blocked by the back of the primary per inclination (obdeect, binomial errors) with the projected-primary reference (dashed). Bottom: binomial pulls per model and inclination, band ±4 σ.](optics.upward-absorption/upward-blocked-fraction.png)

*Top: fraction of the beam blocked by the back of the primary per inclination (obdeect, binomial errors) with the projected-primary reference (dashed). Bottom: binomial pulls per model and inclination, band ±4 σ.*

<a id="optics-sphere-vs-plane"></a>

### Ray tracing from the telescope sphere: plane rows and sphere entry rows of the same photons — PASS

Case: Ray tracing from the telescope sphere: the same downward photons as plane rows and as sphere entry rows, traced by trace-stream (segmented fixture, LSTN-01 when the simulation models are present), horizontal sphere rows on a tilted telescope, enclosure check; camera times of plane rows corrected by the documented plane-row time convention (n_g, input-plane move) and gated on the residual

A parallel beam from a star at zenith 20 degrees (downward photons, the telescope pointed along the beam) is propagated in plane mode (G rows on the plane through the telescope centre) and in sphere mode (entry rows), and both go through trace-stream with the same optical model. The detected sets must be identical; camera positions and directions must agree within float32 rounding of the rows (budget four spacings, two roundings per path). Times: plane rows are moved to the ground input plane at vacuum speed and their traced path is multiplied by the group index n_g, while sphere rows start at their entry point; the expected difference is (1 - n_g) D / c per photon, D = (P - E) . d along the ray (P: plane row moved to the input plane, E: sphere entry). The residual after this convention is gated on float32 rounding; the raw difference is reported with its size (LST: up to 6.8e-3 ns, the convention explains 6.2e-3 ns, n_g = 1.000226). The segmented fixture is always compared; LSTN-01 when the simulation models are present (VALIDATION_MODELS or /models). Horizontal sphere rows of the tilted fixture telescope are traced without rejection, and the enclosure check rejects a 0.5 m sphere and accepts the fixture sphere of 9 m (camera front 8.52 m from the centre).

| Quantity | Value |
|---|---|
| Detected sets identical (mismatches) | 0 (fixture), 0 (LST) |
| Largest position difference [m]: fixture / LST | 5.1e-09 / 4.8e-08 |
| Largest time difference [ns]: fixture / LST | 9.8e-04 / 6.8e-03 |
| Horizontal sphere rows traced | 1 |
| Enclosure: 0.5 m rejected, fixture accepted | 1, 1 |

`optics.sphere-vs-plane`: 10/10 gated checks pass. [metrics.json](optics.sphere-vs-plane/metrics.json) · [details.json](optics.sphere-vs-plane/details.json)

## 5. Full chain

**Kind of test:** Monte Carlo (shower chain).

obdeect stages inserted into the CORSIKA → sim_telarray chain, compared event by event with the direct sim_telarray run on the same showers and seeds. Bias = obdeect / reference − 1 of camera photoelectrons, with its standard error.

<!-- notes:chain -->

<!-- /notes -->

<a id="chain-stream-roundtrip-threshold"></a>

### Near-threshold showers (20–100 GeV), stream round trip — PASS

Case: Near-threshold CORSIKA showers (20-100 GeV): stream round trip and sim_telarray camera

Stream round trip for near-threshold showers (20–100 GeV), where single photons decide the trigger. Array: three PROD6 LSTs (sim_telarray `CTA-PROD6-LST.cfg`, not the simulation-models release) at the CTAO-North altitude of 2156 m, at x, y = (0, 0), (50, 0) and (0, 50) m; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 291 |
| Camera p.e. bias | +0.00% ± 0.00% |
| Trigger mismatches | 0 |

`chain.stream-roundtrip-threshold`: 6/6 gated checks pass. [metrics.json](chain.stream-roundtrip-threshold/metrics.json) · [details.json](chain.stream-roundtrip-threshold/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): round trip against direct sim_telarray (left), relative difference (right).](chain.stream-roundtrip-threshold/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): round trip against direct sim_telarray (left), relative difference (right).*

<a id="chain-atmosphere-substitution"></a>

### obdeect atmosphere + sim_telarray optics and camera — PASS

Case: obdeect atmosphere substitution vs sim_telarray atmosphere (20 deg, CORSIKA band)

obdeect atmosphere (extinction) replaces sim_telarray's: CORSIKA → obdeect propagation → sim_telarray with a zero optical-depth table, against sim_telarray with its own table. Array: three PROD6 LSTs (sim_telarray `CTA-PROD6-LST.cfg`, not the simulation-models release) at the CTAO-North altitude of 2156 m, at x, y = (0, 0), (50, 0) and (0, 50) m; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 300 |
| Camera p.e. bias | +0.12% ± 0.15% |
| Image χ²/ndf | 1.12 |
| Trigger mismatches | 0.0 |

`chain.atmosphere-substitution`: 12/12 gated checks pass. [metrics.json](chain.atmosphere-substitution/metrics.json) · [details.json](chain.atmosphere-substitution/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect atmosphere against sim_telarray's (left), relative difference (right).](chain.atmosphere-substitution/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect atmosphere against sim_telarray's (left), relative difference (right).*

<a id="chain-optics-bypass1"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray camera (Bypass_Optics=1) vs direct sim_telarray, matched LSTN-01 7.0.0 model, unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 100 |
| Camera p.e. bias | -0.05% ± 0.19% |
| Image χ²/ndf | 1.13 |
| Mean arrival-time difference | +0.016 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1/metrics.json) · [details.json](chain.optics-bypass1/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-40deg"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, LSTN-01 North, zenith 40 deg, N->E azimuth 180 deg, gamma, unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 100 |
| Camera p.e. bias | +0.15% ± 0.26% |
| Image χ²/ndf | 1.13 |
| Mean arrival-time difference | +0.031 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-40deg`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1-40deg/metrics.json) · [details.json](chain.optics-bypass1-40deg/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-40deg/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-60deg"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, LSTN-01 North, zenith 60 deg, N->E azimuth 180 deg, gamma, unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 100 |
| Camera p.e. bias | +0.44% ± 0.42% |
| Image χ²/ndf | 1.16 |
| Mean arrival-time difference | +0.033 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-60deg`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1-60deg/metrics.json) · [details.json](chain.optics-bypass1-60deg/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-60deg/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-az180"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, LSTN-01 North, zenith 20 deg, N->E azimuth 0 deg (CORSIKA PHIP 180), gamma, unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 100 |
| Camera p.e. bias | +0.02% ± 0.32% |
| Image χ²/ndf | 1.12 |
| Mean arrival-time difference | -0.006 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-az180`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1-az180/metrics.json) · [details.json](chain.optics-bypass1-az180/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-az180/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-mstn"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, MSTN-01 (NectarCam, model 7.0.0, North, zenith 20 deg, N->E azimuth 180 deg, gamma), unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 99 |
| Camera p.e. bias | +0.42% ± 0.36% |
| Image χ²/ndf | 1.29 |
| Mean arrival-time difference | -0.003 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-mstn`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1-mstn/metrics.json) · [details.json](chain.optics-bypass1-mstn/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-mstn/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-msts"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, MSTS-01 (FlashCam, model 7.0.0, South, zenith 20 deg, N->E azimuth 180 deg, gamma, South shower: South atmosphere, North MAGNET/ARRANG), unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 100 |
| Camera p.e. bias | +0.06% ± 0.33% |
| Image χ²/ndf | 1.29 |
| Mean arrival-time difference | +0.028 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-msts`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1-msts/metrics.json) · [details.json](chain.optics-bypass1-msts/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-msts/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-proton"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, LSTN-01 North, protons, zenith 19-21 deg (mean 20.1), N->E azimuth 180 deg, unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 210 |
| Camera p.e. bias | -0.14% ± 0.13% |
| Image χ²/ndf | 1.16 |
| Mean arrival-time difference | +0.050 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-proton`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1-proton/metrics.json) · [details.json](chain.optics-bypass1-proton/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-proton/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-south"></a>

### obdeect atmosphere and optics + sim_telarray camera — PASS

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, LSTS-01 South, zenith 20 deg, N->E azimuth 180 deg, gamma, South shower: South atmosphere, North MAGNET/ARRANG, unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 100 |
| Camera p.e. bias | +0.01% ± 0.19% |
| Image χ²/ndf | 1.16 |
| Mean arrival-time difference | +0.013 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-south`: 5/5 gated checks pass. [metrics.json](chain.optics-bypass1-south/metrics.json) · [details.json](chain.optics-bypass1-south/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-south/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

<a id="chain-optics-bypass1-ssts"></a>

### obdeect atmosphere and optics + sim_telarray camera — FAIL

Case: CORSIKA -> obdeect trace-stream -> sim_telarray Bypass_Optics (candidate) vs direct sim_telarray, SSTS-01 (dual mirror, model 7.0.0, South, zenith 20 deg, N->E azimuth 180 deg, gamma, South shower: South atmosphere, North MAGNET/ARRANG), unit atmosphere

obdeect atmosphere and optics replace sim_telarray's: CORSIKA → obdeect propagation → obdeect trace-stream → sim_telarray camera only, against the direct sim_telarray run. Telescope: one LSTN-01, simulation models 7.0.0, CTAO-North, from the configuration simtools generates; gamma showers at 20° zenith.

| Quantity | Value |
|---|---|
| Telescope events compared | 50 |
| Camera p.e. bias | +13.19% ± 3.29% |
| Image χ²/ndf | 1.25 |
| Mean arrival-time difference | -0.016 ns |
| Trigger mismatches | 0 |

`chain.optics-bypass1-ssts`: 4/5 gated checks pass; failed: `trigger_probability_limit_exceeded`. [metrics.json](chain.optics-bypass1-ssts/metrics.json) · [details.json](chain.optics-bypass1-ssts/details.json)

![Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).](chain.optics-bypass1-ssts/camera-comparison.png)

*Camera p.e. per telescope event, colour per telescope (type and position in the legend): obdeect chain against direct sim_telarray (left), relative difference (right).*

## 6. Earth curvature (large zenith angles)

**Kind of test:** Calculation and Monte Carlo.

At large zenith angles the plane-parallel atmosphere is no longer accurate. obdeect propagation has two curved modes: `spherical` (obdeect applies curvature: emission altitude, extinction and refraction in spherical shells) and `corsika` (CORSIKA with the CURVED option has already curved the shower; obdeect applies the curved extinction only). These cases check the curved geometry and extinction against analytic results and an independent ray tracer, the CURVED flags from CORSIKA through the stream, the mode rules, and CURVED CORSIKA showers at 65° and 75° through obdeect and sim_telarray. sim_telarray itself is plane-parallel, so at these angles it is a reference for the method, not for the result.

<!-- notes:curvature -->

<!-- /notes -->

<a id="propagation-curvature-chapman"></a>

### Curved extinction vs Chapman integral — PASS

Case: Spherical slant depth against the Chapman integral (exponential atmosphere)

Exponential atmosphere (scale height 8 km, site 2 km): transmission along the straight slant path through a spherical atmosphere against the Chapman integral, zenith up to the horizon; with a very large Earth radius it must reproduce the plane-parallel result.

| Quantity | Value |
|---|---|
| Samples | 30 |
| Largest relative error vs reference integral | 4.1e-06 |
| Largest relative error vs Chapman approximation | 2.7e-03 |
| Flat limit, largest relative difference | 5.8e-08 |

`propagation.curvature-chapman`: 5/5 gated checks pass. [metrics.json](propagation.curvature-chapman/metrics.json) · [details.json](propagation.curvature-chapman/details.json)

![Left: transmission against zenith angle for obdeect, Chapman (dashed) and plane-parallel (dotted). Right: obdeect / Chapman − 1.](propagation.curvature-chapman/curvature-chapman.png)

*Left: transmission against zenith angle for obdeect, Chapman (dashed) and plane-parallel (dotted). Right: obdeect / Chapman − 1.*

<a id="propagation-curvature-geometry"></a>

### Spherical geometry: emission altitude and arrival — PASS

Case: Spherical sky-frame geometry: emission altitude, arrival, drops, flat limit

Sky-frame photons through mode `spherical` without extinction: emission altitude above the curved Earth, arrival position and time, photons that miss the ground, against closed-form sphere geometry; with a very large Earth radius the result must equal mode `none`.

| Quantity | Value |
|---|---|
| Samples | 1296 |
| Largest emission-altitude error | 1.8e-04 m |
| Largest position / time error | 9.2e-04 m / 8.8e-04 ns |
| Lateral shift vs d²/(2R), relative error | 7.5e-04 |
| Flat limit, largest difference | 0.0e+00 |

`propagation.curvature-geometry`: 7/7 gated checks pass. [metrics.json](propagation.curvature-geometry/metrics.json) · [details.json](propagation.curvature-geometry/details.json)

![Emission altitude above the curved Earth minus the flat one against the lateral distance of emission: obdeect, closed-form sphere, and the approximation d²/(2R).](propagation.curvature-geometry/curvature-geometry.png)

*Emission altitude above the curved Earth minus the flat one against the lateral distance of emission: obdeect, closed-form sphere, and the approximation d²/(2R).*

<a id="propagation-refraction-curved-ray"></a>

### Curved refraction vs independent ray tracer — PASS

Case: Spherical-shell refraction and air delay against an independent numpy ray tracer

Refraction and air delay in spherical shells (Bouguer's law n r sin θ = const) of obdeect against an independent numpy ray tracer on the same atmospheric profile; with a very large Earth radius the plane-parallel result must follow.

| Quantity | Value |
|---|---|
| Samples | 28 |
| Largest lateral-shift error | 4.7e-03 m |
| Shift / time error in units of their limits | 0.09 / 0.69 |
| Direction scale error | 4.0e-08 |
| Plane-parallel limit (in units of its limit) | 0.84 |

`propagation.refraction-curved-ray`: 11/11 gated checks pass. [metrics.json](propagation.refraction-curved-ray/metrics.json) · [details.json](propagation.refraction-curved-ray/details.json)

![Bending, air delay and the deviation of obdeect from the ray tracer against emission height, per zenith angle at the telescope.](propagation.refraction-curved-ray/refraction-curved-ray.png)

*Bending, air delay and the deviation of obdeect from the ray tracer against emission height, per zenith angle at the telescope.*

<a id="propagation-curvature-input-guards"></a>

### Curvature mode rules — PASS

Case: Curvature mode rules of the atmosphere stage through the CLI and the Python API

The atmosphere stage must refuse inputs where curvature would be applied twice or forgotten (e.g. mode `none` with `curvature_applied` = 1, mode `spherical` with 1) and accept the valid combinations, through the CLI and the Python API, naming the offending key in the error.

| Quantity | Value |
|---|---|
| Rules checked | 13 |
| Unexpected outcomes | 0 |
| Messages without the offending key | 0 |

`propagation.curvature-input-guards`: 3/3 gated checks pass. [metrics.json](propagation.curvature-input-guards/metrics.json) · [details.json](propagation.curvature-input-guards/details.json)

<a id="stream-corsika-curved-flag"></a>

### CURVED flag: CORSIKA → stream — PASS

Case: CORSIKA 65 deg flat and curved showers: CURVED flag in EVTH words 77 and 79, obdeect run keys, CURVED log pattern

A flat and a CURVED CORSIKA shower file at 65°: the CURVED flags of the CORSIKA event header (EVTH word 79, IACT bit of word 77) must reach the obdeect stream as run key `curvature_applied` (1 for the curved file, 0 for the flat one), through the CLI and the Python API, and the CORSIKA log must name the CURVED option.

| Quantity | Value |
|---|---|
| curvature_applied: curved / flat file | 1 / 0 |
| Word 79 / IACT bit / refraction bit mismatches | 0 / 0 / 0 |
| Run keys missing | 0 |
| CURVED log pattern mismatches | 0 |

`stream.corsika-curved-flag`: 7/7 gated checks pass. [metrics.json](stream.corsika-curved-flag/metrics.json) · [details.json](stream.corsika-curved-flag/details.json)

<a id="propagation-curvature-corsika-geometry"></a>

### CURVED CORSIKA geometry (65°, 75°) — PASS

Case: CORSIKA CURVED geometry (65 and 75 deg): emission altitude, detector-frame directions, bunch format, headers

Checks of what obdeect's mode `corsika` assumes about CURVED CORSIKA output, on real shower files at 65° and 75° and without obdeect code: emission altitudes above sea level at the expected slant depth, directions in the detector frame, bunch format, header flags and log.

| Quantity | Value |
|---|---|
| Files | 2 |
| Median emission slant depth outside the X_max band | 0 |
| Largest mean zenith error | 0.03° |
| Bunch-format / header / log problems | 0 / 0 / 0 |

`propagation.curvature-corsika-geometry`: 6/6 gated checks pass. [metrics.json](propagation.curvature-corsika-geometry/metrics.json) · [details.json](propagation.curvature-corsika-geometry/details.json)

![Slant depth of the median emission altitude against zenith angle, curved and plane-parallel, with the expected X_max band.](propagation.curvature-corsika-geometry/slant-depth-vs-zenith.png)

*Slant depth of the median emission altitude against zenith angle, curved and plane-parallel, with the expected X_max band.*

![Emission altitudes of the bunches per file.](propagation.curvature-corsika-geometry/zem-histograms.png)

*Emission altitudes of the bunches per file.*

<a id="propagation-curvature-corsika-extinction"></a>

### Curved extinction of CURVED CORSIKA showers — PASS

Case: Curved CORSIKA photons through the corsika stage vs the curved slant expectation (65 and 75 deg)

CURVED CORSIKA showers at 65° and 75° through `obdeect propagation run --curvature corsika` (production table): the photon-weighted mean transmission of obdeect against the curved slant-depth expectation of the same bunches (independent numpy code); the plane-parallel expectation, which sim_telarray applies, is shown for scale.

| Quantity | Value |
|---|---|
| Zenith 65°: obdeect / curved / plane-parallel | 0.1467 / 0.1463 / 0.1462 |
| Zenith 75°: obdeect / curved / plane-parallel | 0.1122 / 0.1121 / 0.1114 |
| Files beyond limit | 0.0 |
| Dropped photons | 0.0 |

`propagation.curvature-corsika-extinction`: 4/4 gated checks pass. [metrics.json](propagation.curvature-corsika-extinction/metrics.json) · [details.json](propagation.curvature-corsika-extinction/details.json)

![Left: mean transmission against zenith angle, obdeect (curved) with the curved and plane-parallel expectations. Right: obdeect / plane-parallel expectation and the predicted curved / plane ratio.](propagation.curvature-corsika-extinction/curvature-corsika-extinction.png)

*Left: mean transmission against zenith angle, obdeect (curved) with the curved and plane-parallel expectations. Right: obdeect / plane-parallel expectation and the predicted curved / plane ratio.*

<a id="chain-curvature-high-zenith"></a>

### CURVED showers: obdeect atmosphere + sim_telarray (65°, 75°) — PASS

Case: obdeect corsika stage vs sim_telarray atmosphere on curved CORSIKA showers (65 and 75 deg)

CURVED CORSIKA showers at 65° and 75°, LST-1 configuration. Reference: sim_telarray with its own (plane-parallel) atmosphere. Candidate: obdeect `--curvature corsika` extinction, then sim_telarray without atmosphere. The two must differ: their detected p.e. ratio is compared with the curved / plane-parallel ratio predicted from the same bunches, weighted with quantum efficiency and mirror reflectivity. A second check confirms that sim_telarray is plane-parallel.

| Quantity | Value |
|---|---|
| Zenith 65°: detected p.e. ratio measured / predicted | 1.0017 / 1.0022 ± 0.0061 |
| Zenith 75°: detected p.e. ratio measured / predicted | 0.9991 / 1.0106 ± 0.0085 |
| Ratio checks beyond limit / sim_telarray plane-parallel checks beyond limit | 0.0 / 0.0 |
| Dropped photons | 0.0 |

`chain.curvature-high-zenith`: 4/4 gated checks pass. [metrics.json](chain.curvature-high-zenith/metrics.json) · [details.json](chain.curvature-high-zenith/details.json)

![Left: detected p.e. ratio obdeect (curved) / sim_telarray (plane-parallel) against zenith angle, measured and predicted. Right: sim_telarray's own 'not absorbed' ratio against the plane-parallel prediction.](chain.curvature-high-zenith/chain-curvature-high-zenith.png)

*Left: detected p.e. ratio obdeect (curved) / sim_telarray (plane-parallel) against zenith angle, measured and predicted. Right: sim_telarray's own 'not absorbed' ratio against the plane-parallel prediction.*

> **Expected differences.** obdeect and sim_telarray are expected to disagree here: obdeect applies the curved atmosphere, sim_telarray the plane-parallel one. The case passes when the size of the disagreement matches the prediction (1.0022 at 65°, 1.0106 at 75°).

## 7. End-to-end robustness and determinism

**Kind of test:** Format and robustness.

Whole-chain properties that do not compare with a reference program: identical output for identical input (threads, chunking, pipes, tee fan-out), rejection of tampered efficiency ledgers, and graceful failure on damaged streams. Pass means zero mismatches and zero silent accepts, with positive controls accepted.

<!-- notes:endtoend -->

<!-- /notes -->

<a id="determinism-photons"></a>

### Determinism of trace-stream and propagation — PASS

Case: Determinism: trace-stream and propagation with threads 1/4/all, input chunk sizes 1024/65536, file vs pipe vs fused in-process API; photon-by-photon, plus a seed-change control

Photon-by-photon equality across thread counts (1, 4, all), input chunk sizes (1024, 65536) and file, pipe or in-process use; a changed seed must be detected.

`determinism.photons`: 33/33 gated checks pass. [metrics.json](determinism.photons/metrics.json) · [details.json](determinism.photons/details.json)

Other figures:

![summary](determinism.photons/summary.png)

<a id="fanout-tee-and-models"></a>

### Fan-out of one atmosphere stream to tee branches and models — PASS

Case: Fan-out: one atmosphere stream to tee branches (same LSTN-01 twice with byte copies, LST and MST consumers) vs separate full runs; photon and sim_telarray camera identity

One atmosphere stream fanned out to tee branches (same LSTN-01 twice, LST and MST consumers) against separate full runs: photons and sim_telarray camera must be identical.

`fanout.tee-and-models`: 14/14 gated checks pass. [metrics.json](fanout.tee-and-models/metrics.json) · [details.json](fanout.tee-and-models/details.json)

Other figures:

![summary](fanout.tee-and-models/summary.png)

<a id="ledger-efficiency-tamper"></a>

### Efficiency ledger: tampered chains rejected — PASS

Case: Efficiency ledger: tampered chains (missing atmosphere, factor pending/applied twice, envelope undeclared, backward state, angular t0) must be rejected with a message naming the factor; positive controls accepted

Tampered efficiency chains (missing atmosphere, factor applied twice or pending, undeclared envelope, backward state, angular t0) must be rejected with a message naming the factor; positive controls must be accepted.

Rerun 2026-12-01b, `results/rerun-2026-12-01b/ledger-efficiency-tamper`. Option a of the maintainer decision: the stream Writer refuses the backward efficiency status step.

| Check | Result |
|---|---|
| Writer, qe envelope then pending | refused: "invalid transition from envelope to pending" (accepted: 0) |
| Writer, qe pending then envelope | written; to-simtel accepts with `--scaled-factor qe` |
| to-simtel on the partial output of the refused write | refused: "no stream_end (truncated stream)" |
| 9 tampered chains through to-simtel / trace-stream (missing atmosphere, mirror pending or applied twice, telescope transmission applied, qe envelope undeclared or applied, angular t0, camera stream retraced) | all refused, each message names the factor |
| 4 positive controls (camera chain, qe scaled, angular allow-pending, forward pending then envelope) | all accepted |
| Crashes or hangs | 0 |

`ledger.efficiency-tamper`: 27/27 gated checks pass. [metrics.json](../../../results/rerun-2026-12-01b/ledger-efficiency-tamper/ledger.efficiency-tamper/metrics.json) · [details.json](../../../results/rerun-2026-12-01b/ledger-efficiency-tamper/ledger.efficiency-tamper/details.json)

<a id="robustness-stream-damage"></a>

### Stream damage: truncated, corrupt and mismatched streams — PASS

Case: Robustness: truncated, corrupt, version-mismatched, empty-event, zero-photon-telescope and no-event streams through the pipe chain; early consumer exit

Truncated, corrupt, version-mismatched and empty streams through the pipe chain must fail cleanly: no crash, no hang, no silent success; early consumer exit is included.

`robustness.stream-damage`: 23/23 gated checks pass. [metrics.json](robustness.stream-damage/metrics.json) · [details.json](robustness.stream-damage/details.json)

Other figures:

![summary](robustness.stream-damage/summary.png)

## 8. Other cases



<!-- notes:other -->

<!-- /notes -->

<a id="camera-flasher-lstn01-smoke"></a>

### Camera smoke: LSTN-01 flasher (20 events, 100 photons per LED), native vs sim_telarray mode 3 — PASS

| Gated check | Actual | Limit | Verdict |
|---|---|---|---|
| `candidate_pipeline_complete` | 1 | 1 ± 0 | PASS |
| `event_count_delta` | 0 | 0 ± 0 | PASS |
| `photoelectron_bias_limit_exceeded` | 0 | 0 ± 0 | PASS |
| `charge_bias_limit_exceeded` | 0 | 0 ± 0 | PASS |
| `pixel_zero_mismatch` | 0 | 0 ± 0 | PASS |

`camera.flasher-lstn01-smoke`: 5/5 gated checks pass. [metrics.json](camera.flasher-lstn01-smoke/metrics.json) · [details.json](camera.flasher-lstn01-smoke/details.json)

<a id="camera-pedestal-lstn01-smoke"></a>

### Camera smoke: LSTN-01 pedestal with and without NSB (20 events) — PASS

| Gated check | Actual | Limit | Verdict |
|---|---|---|---|
| `candidate_pipeline_complete` | 1 | 1 ± 0 | PASS |
| `pedestal_off_event_count_delta` | 0 | 0 ± 0 | PASS |
| `pedestal_off_mean_difference_limit_exceeded` | 0 | 0 ± 0 | PASS |
| `pedestal_off_rms_limit_exceeded` | 0 | 0 ± 0 | PASS |
| `pedestal_nsb_mean_difference_limit_exceeded` | 0 | 0 ± 0 | PASS |
| `pedestal_nsb_rms_limit_exceeded` | 0 | 0 ± 0 | PASS |

`camera.pedestal-lstn01-smoke`: 6/6 gated checks pass. [metrics.json](camera.pedestal-lstn01-smoke/metrics.json) · [details.json](camera.pedestal-lstn01-smoke/details.json)

<a id="camera-shower-lsts-smoke"></a>

### Camera smoke: LSTS subsystem shower chain, simtools-tests v0.40.0 CORSIKA file (gamma, 40 deg South, 100 GeV), native vs sim_telarray mode 3 — PASS

| Gated check | Actual | Limit | Verdict |
|---|---|---|---|
| `candidate_pipeline_complete` | 1 | 1 ± 0 | PASS |
| `shower_trigger_mcnemar_exceeded` | 0 | 0 ± 0 | PASS |
| `trigger_efficiency_outside_3sigma` | 0 | 0 ± 0 | PASS |
| `pe_chi2_limit_exceeded` | 0 | 0 ± 0 | PASS |

`camera.shower-lsts-smoke`: 4/4 gated checks pass. [metrics.json](camera.shower-lsts-smoke/metrics.json) · [details.json](camera.shower-lsts-smoke/details.json)

<a id="camera-timing-lstn01-smoke"></a>

### Camera smoke: LSTN-01 photon-frame trigger time (20 events) — PASS

| Gated check | Actual | Limit | Verdict |
|---|---|---|---|
| `candidate_pipeline_complete` | 1 | 1 ± 0 | PASS |
| `trigger_time_bias_limit_exceeded` | 0 | 0 ± 0 | PASS |
| `trigger_time_count_delta` | 0 | 0 ± 0 | PASS |

`camera.timing-lstn01-smoke`: 3/3 gated checks pass. [metrics.json](camera.timing-lstn01-smoke/metrics.json) · [details.json](camera.timing-lstn01-smoke/details.json)

<a id="camera-trigger-lstn01-smoke"></a>

### Camera smoke: LSTN-01 trigger turn-on, two intensities (10 events each) — PASS

| Gated check | Actual | Limit | Verdict |
|---|---|---|---|
| `candidate_pipeline_complete` | 1 | 1 ± 0 | PASS |
| `turnon_points_outside_3sigma` | 0 | 0 ± 0 | PASS |
| `turnon_event_count_delta` | 0 | 0 ± 0 | PASS |

`camera.trigger-lstn01-smoke`: 3/3 gated checks pass. [metrics.json](camera.trigger-lstn01-smoke/metrics.json) · [details.json](camera.trigger-lstn01-smoke/details.json)

## Scope and limits

<!-- notes:end -->

<!-- /notes -->

<a id="step-performance"></a>

## 9. Performance: obdeect chain against sim_telarray

How fast is the obdeect chain on the same showers as sim_telarray, and where does the time go? Report only, apart from a few time budgets (checks below each case).

**What is compared**

Two ways from the same CORSIKA file to camera images:

```
sim_telarray:   CORSIKA file ─▶ sim_telarray [atmosphere + optics + camera]

obdeect chain:  CORSIKA file ─▶ from-corsika ─▶ propagation ─▶ trace-stream ─▶ to-simtel ─▶ sim_telarray [camera only]
                                (read photons)   (atmosphere)   (optics)        (hand over)   (Bypass_Optics=3)
```

The five obdeect programs are connected by a pipe and run at the same time. The camera is the same sim_telarray code on both sides, so the differences come from how the photons reach the camera.

- **QE pre-selection** ("envelope" in the code, "efficiency bound" in obdeect): most Cherenkov photons are never detected, because the quantum efficiency (QE) of the photodetectors is at most about 40 % and much lower at most wavelengths. sim_telarray traces every photon through the optics and drops most of them only in the camera. With QE pre-selection, obdeect's propagation keeps each photon already at the start, with a probability just above the best QE at its wavelength (QE / 0.73); the camera then applies the remaining factor (0.73). The expected signal is unchanged, which each run checks by comparing the camera images (photoelectrons, image shape, arrival times), and about nine of ten photons are dropped before the optics. The saving in computing time is much smaller than that: without pre-selection the photons stay in CORSIKA's bunches of several photons, and trace-stream itself drops most of them just before tracing (by the mirror reflectivity), so the work per shower changes less than the photon count.
- Same showers, same telescope models (CTAO North, production 7.0.0, 20° zenith), same machine. Every obdeect program runs with one thread unless a table says otherwise.

**How to read the times**

- **CPU time** is the processor time summed over all programs: what a batch farm pays. **Wall time** is the elapsed time. In a pipe the five obdeect programs run at the same time on different cores, so the chain's wall time is shorter than its CPU time; on a single core it would be at least the CPU time.
- Ratios are obdeect chain / sim_telarray: below 1 means obdeect is faster.
- Building the optical model (`ray-tracing: compile`, about 0.3 s per run) is left out of the chain times unless stated; it is listed on its own.
- **Timing unreliable** = 1: the machine was busy (load above 1) or the repetitions differ by more than 5 %. Repetitions alternate between sim_telarray and obdeect, so both see the same conditions; the "fastest repetition" ratios use the fastest run of each, closest to an idle machine.

Host: Apple M3 Pro (6 performance + 6 efficiency cores), podman VM 6 CPUs

<!-- notes:performance -->

<!-- /notes -->

| Case | Headline | Verdict |
|---|---|---|
| [Proton showers, one LST: obdeect chain against sim_telarray](#performance-air-shower-proton) | obdeect / sim_telarray: CPU 0.70, wall 0.47, p.e. bias -96.1% | FAIL |
| [Array of six telescopes (4 LST, 2 MST)](#performance-air-shower-array) | obdeect / sim_telarray: CPU 0.07, wall 0.06 | FAIL |
| [How fast photons pass between programs](#performance-stream-pipe) | to-simtel 0.61 GB/s, plain copy 0.78 GB/s | FAIL |

<a id="performance-air-shower-proton"></a>

### Proton showers, one LST: obdeect chain against sim_telarray — FAIL

45 proton showers (300 GeV–10 TeV, 20° zenith) on LSTN-01. sim_telarray: CORSIKA file → sim_telarray (atmosphere, optics, camera). obdeect chain: one pipe with QE pre-selection, one thread per program. For comparison also timed: the same pipe without QE pre-selection, and the obdeect programs one after another with files in between (no pipe).

| Quantity | Value |
|---|---|
| sim_telarray: wall s, CPU s | 8.30, 7.94 |
| &nbsp;&nbsp;of which optics, CPU s (estimate: full run minus camera-only run) | 0.87 |
| &nbsp;&nbsp;of which camera, CPU s | 7.07 |
| obdeect chain with QE pre-selection: wall s, CPU s | 3.92, 5.52 |
| obdeect chain without QE pre-selection: wall s, CPU s | 5.24, 7.32 |
| obdeect programs one after another (files, no pipe): wall s, CPU s | 18.86, 17.85 |
| ray-tracing: compile, once per run: wall s, CPU s | 0.30, 0.50 |
| **obdeect chain / sim_telarray, CPU** | **0.70** |
| **obdeect chain / sim_telarray, wall** | **0.47** |
| obdeect chain / sim_telarray, CPU, fastest repetitions (compile included) | 0.75 |
| Saving from QE pre-selection (CPU without / with) | 1.33 × |
| Saving from the pipe (CPU of programs one after another / pipe) | 2.37 × |
| Optics: trace-stream CPU without QE pre-selection / sim_telarray optics CPU | 8.83 |
| Timing unreliable | 1 |

| Where the obdeect CPU time goes | With QE pre-selection, CPU s | Share | Without, CPU s | One after another (files), CPU s |
|---|---|---|---|---|
| stream: from-corsika (read the CORSIKA photons) | 0.84 | 15% | 0.78 | 0.92 |
| propagation: run (atmosphere) | 1.36 | 25% | 1.06 | 1.07 |
| ray-tracing: trace-stream (telescope optics) | 0.95 | 17% | 2.66 | 7.67 |
| stream: to-simtel (hand the photons to sim_telarray) | 0.06 | 1% | 0.18 | 0.68 |
| sim_telarray, camera only | 2.30 | 42% | 2.65 | 7.07 |

| Per shower | Wall s per shower | CPU s per shower | CPU ns per photon at the telescope |
|---|---|---|---|
| sim_telarray | 0.184 | 0.176 | 151 |
| obdeect chain with QE pre-selection | 0.094 | 0.134 | 115 |
| obdeect chain without QE pre-selection | 0.123 | 0.174 | 149 |
| obdeect programs one after another | 0.419 | 0.397 | 340 |

| Check | Measured | Result |
|---|---|---|
| Reading + atmosphere (from-corsika + propagation) CPU ≤ 10 % of sim_telarray CPU, programs one after another | 25% | FAIL |
| Reading + atmosphere CPU ≤ 10 % of sim_telarray CPU, in the pipe with QE pre-selection | 30% | FAIL |
| obdeect chain wall ≤ sim_telarray wall (trace-stream on all cores) | 0.50 × sim_telarray | PASS |
| obdeect chain CPU ≤ sim_telarray CPU (trace-stream on all cores) | 0.74 × sim_telarray | PASS |
| obdeect chain wall ≤ sim_telarray wall (one thread per program) | 0.47 × sim_telarray | PASS |
| obdeect chain CPU ≤ sim_telarray CPU (one thread per program) | 0.70 × sim_telarray | PASS |
| Same physics: photoelectron bias of the obdeect chain within its limit | -96.13% ± 23.09% | PASS |

Runs that did not complete: `candidate_envelope_camera_only_missing`, `candidate_envelope_threads1_camera_only_missing`.

<!-- notes:performance-air-shower-proton -->

<!-- /notes -->

Data: `performance.air-shower-proton` · [metrics.json](performance.air-shower-proton/metrics.json) · [details.json](performance.air-shower-proton/details.json)

![Wall time per program: sim_telarray and the obdeect variants on the same showers.](performance.air-shower-proton/wall-by-stage.png)

*Wall time per program: sim_telarray and the obdeect variants on the same showers.*

Other figures:

![camera-comparison](performance.air-shower-proton/physics/envelope/camera-comparison.png)
![camera-comparison](performance.air-shower-proton/physics/envelope_vs_unthinned/camera-comparison.png)
![camera-comparison](performance.air-shower-proton/physics/unthinned/camera-comparison.png)

<a id="performance-air-shower-array"></a>

### Array of six telescopes (4 LST, 2 MST) — FAIL

100 gamma showers on LSTN-01 to -04, MSTN-03 and MSTN-15. sim_telarray: one run that simulates all six telescopes (atmosphere, optics, cameras), single-threaded. obdeect chain: telescopes with the same QE share one from-corsika → propagation (QE pre-selection); a `tee` copies that photon stream to one trace-stream → to-simtel → sim_telarray (camera only) branch per telescope. The branches are separate processes that run at the same time, so the CPU ratio is the fair comparison; the wall time profits from the parallel branches. Not compared: the array trigger (each telescope has its own sim_telarray run).

| Quantity | Value |
|---|---|
| sim_telarray, all six telescopes: wall s, CPU s | 193.5, 187.7 |
| obdeect chain with tee: wall s, CPU s | 12.2, 14.0 |
| **obdeect chain / sim_telarray, CPU** | **0.07** |
| **obdeect chain / sim_telarray, wall** | **0.06** |
| obdeect chain / sim_telarray, CPU, fastest repetitions | 0.07 |
| Shared propagation (tee) / one full pipe per telescope, CPU | 0.77 |
| Timing unreliable | 1 |

| Telescope | sim_telarray camera CPU s | trace-stream CPU s |
|---|---|---|
| LSTN-01 | 0.26 | 0.70 |
| LSTN-02 | 0.29 | 0.77 |
| LSTN-03 | 0.27 | 0.75 |
| LSTN-04 | 0.26 | 0.74 |
| MSTN-03 | 0.31 | 0.30 |
| MSTN-15 | 0.18 | 0.40 |

| Check | Measured | Result |
|---|---|---|
| obdeect chain wall ≤ sim_telarray wall | 0.06 × sim_telarray | PASS |
| obdeect chain CPU ≤ sim_telarray CPU | 0.07 × sim_telarray | PASS |
| Same physics: photoelectron bias within its limit in all six telescopes | 1 | FAIL |
| Photon counts consistent through the chain in all six telescopes | 0 | PASS |

Runs that did not complete: `physics_completed`, `tel1_camera_only_missing`, `tel2_camera_only_missing`, `tel3_camera_only_missing`, `tel4_camera_only_missing`, `tel5_camera_only_missing`, `tel6_camera_only_missing`.

<!-- notes:performance-air-shower-array -->

<!-- /notes -->

Data: `performance.air-shower-array` · [metrics.json](performance.air-shower-array/metrics.json) · [details.json](performance.air-shower-array/details.json)

![Wall time per program, sim_telarray and obdeect.](performance.air-shower-array/wall-by-stage.png)

*Wall time per program, sim_telarray and obdeect.*

<a id="performance-stream-pipe"></a>

### How fast photons pass between programs — FAIL

The photon stream of the 100 gamma showers (about 1.3 GB) read with `cat` and written to disk by `tee` (a plain copy: the ceiling of this machine), and converted by `stream: to-simtel` (the last obdeect step before sim_telarray). Throughput in GB/s (10^9 bytes per second); the budget is 1 GB/s.

| Quantity | Value |
|---|---|
| Plain copy (cat → tee), GB/s | 0.78 |
| cat → stream: to-simtel, GB/s | 0.61 |

| Check | Measured | Result |
|---|---|---|
| Plain copy ≥ 1 GB/s | 0.78 GB/s | FAIL |
| stream: to-simtel ≥ 1 GB/s | 0.61 GB/s | FAIL |

All runs completed with their repetitions (2 checks).

<!-- notes:performance-stream-pipe -->

<!-- /notes -->

Data: `performance.stream-pipe` · [metrics.json](performance.stream-pipe/metrics.json) · [details.json](performance.stream-pipe/details.json)
