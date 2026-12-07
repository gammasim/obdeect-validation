# optics-analytic: analytic checks of obdeect optical kernels

Package `optics-analytic`. Adapter `src/obdeect_validation/adapters/optics_analytic.py`, unit tests
`tests/test_optics_analytic.py`. Reference class: analytic (class A) for all gated checks; the
sim_telarray source is the definition for T(theta), the 2-D table envelope and the alignment spread.
Model version 8.0.0 throughout. All runs are obdeect only (no sim_telarray run is needed here).

Run a case on the host (the venv bin must be on PATH so that `obdeect` resolves; set
`VALIDATION_MODELS` to the simulation-models checkout):

```sh
export PATH=<venv>/bin:$PATH VALIDATION_MODELS=<workspace>/simulation-models/simulation-models
obdeect-validate run --case cases/lst/optics-analytic-transmission.json --output <out> --environment environments/host.json
```

## Plan IDs to cases

| Plan ID | Case | Adapter check | Gate | Status |
| --- | --- | --- | --- | --- |
| LST-OPT-11 | `cases/lst/optics-analytic-transmission.json` (LSTN-design 1.0.0) | transmission | G-ANA 1e-6 | implemented, PASS, injection detected |
| MST-OPT-10 | `cases/mst/optics-analytic-transmission.json` (MSTx-FlashCam 2.0.0) | transmission | G-ANA 1e-6 | implemented, PASS, injection detected |
| MST-OPT-10 (SST set) | `cases/sst/optics-analytic-transmission.json` (SSTS-design 3.0.0) | transmission | G-ANA 1e-6 | implemented, PASS, injection detected |
| SST-OPT-05 | `cases/sst/optics-analytic-table-2d.json` | table-2d | G-ANA 1e-4 | implemented, PASS, injection detected (see caveat 1) |
| SST-OPT-05 (bug size) | `cases/sst/optics-analytic-envelope.json` | envelope | REC | recorded, no gate |
| LST-OPT-09 | none | window | G-ANA 1 % | NOT IMPLEMENTED (see below) |
| MST-REQ-04 | `cases/mst/optics-analytic-roughness.json` | roughness | G-ANA 2 % | implemented, PASS, injection detected (see caveat 3) |
| LST-OPT-06 | `cases/lst/optics-analytic-alignment.json` (LSTN-design 2.0.0) | alignment | G-ANA 1e-9 deg, draws 2 % | implemented, PASS, injection detected |
| LST-OPT-06 (MST set) | `cases/mst/optics-analytic-alignment.json` (MSTx-FlashCam 1.0.0) | alignment | G-ANA 1e-9 deg, draws 2 % | implemented, PASS, injection detected |

Results (obdeect host run, all PASS unless stated):

| Case | Metric | Value | Gate |
| --- | --- | --- | --- |
| LST-OPT-11 | max abs difference, 0-5 deg, 0.1 deg steps (51 angles) | 0 (constant 0.969) | 1e-6 |
| MST-OPT-10 | max abs difference | 0 (0.898 at 0, 0.87862 at 5 deg) | 1e-6 |
| SSTS (3.0.0) | max abs difference | 0 (0.96 at 0, 0.93020 at 5 deg) | 1e-6 |
| SST-OPT-05 | max abs difference, mirror R and filter T, 11 x 11 points | 3.3e-16 (mirror 0, filter 3.3e-16) | 1e-4 |
| LST-OPT-06 | max formula difference (deg) / draw RMS relative error (1e5 draws) | 0 / +6.1e-4 | 1e-9 / 2 % |
| MST-OPT alignment | max formula difference (deg) / draw RMS relative error | 0 / +6.1e-4 | 1e-9 / 2 % |
| MST-REQ-04 | max relative difference of D80, sigma 0.1, 0.5, 1 mrad | 5.6e-4 (0.056 %) | 2 % |
| SST envelope | record only, see below | | |

Injection variants (5 % error in obdeect output) are FAIL under the gate for all six gated cases,
so the sensitivity is shown (`sensitivity: detected`).

## LST-OPT-11 / MST-OPT-10: telescope_transmission T(theta)

Definition, from sim_telarray (the reference), and the defaults:

- `sim_imaging.c:2792-2810`: `releff /= 1 + t2 (a/t3)^t4` (t5 = 0) or `/ (1 + t2 (a/t3)^t4)^t5`
  (t5 != 0, `MAX_TELTRANS >= 6`), with `a = sqrt(dx^2 + dy^2)` of the direction in the telescope
  frame, i.e. `a = sin(theta)`. The on-axis value t0 multiplies the QE elsewhere (comment at 2798).
- `sim_config.c:5094-5117`: order is (t0, method, t2, t3, t4, t5). `method = (int)(t1 + 0.001)`;
  method != 1 or t2 = 0 gives the constant t0. t3 = 0 means 0.5 D/f (camera half angle, radians);
  otherwise t3 is in degrees and is converted with pi/180. t4 = 0 means 2. t5 = 0 means exponent 1
  (`sim_imaging.c:2804`).
- sim_telarray has three further call sites (`sim_imaging.c:3445`, `3787`, `5039`) that use the
  same term **without** the t5 exponent. Parity with the t5 path therefore depends on which trace
  routine runs (paraboloid, Fresnel, or the main path). For the 8.0.0 sets t5 is 0 for MST and 0
  for SST (exponent 1), so the two forms agree here; for any model with t5 != 0 they differ.

Parameter sets (8.0.0, `simulation-models`): LSTN-design 1.0.0 `[0.969, 0, 0, 0, 0, 0]` (constant);
MSTx-FlashCam 2.0.0 `[0.898, 1.0, 0.016, 4.136, 1.705, 0]`; SSTS-design 3.0.0
`[0.96, 1, 0.0368, 6.795, 0.45]`.

obdeect: the importer `simulation_models._telescope_transmission` maps these to the compiled record
(on_axis, amplitude, angular_scale_rad = t3 in rad, power, outer_power with 0 -> 1). The check
evaluates obdeect's documented kernel `on_axis / (1 + amplitude (sin theta / scale)^power)^outer_power`
on that record. The C++ kernel `TelescopeTransmission::at` is not exposed to Python, so the C++ code
itself is not exercised by this check (caveat 2 below).

Definition traps found (for the element plans):

- The Prod5 string in `MST-optics.pdf` and `sources.md`, `0.908661 0.0154576 4 1.21166 0 0`, is not in
  sim_telarray order: the second entry is the method. Read as written, `(int)(0.0154576 + 0.001) = 0`,
  i.e. the constant branch with T = 0.908661. The angular term is only active with the method entry
  equal to 1, as in the 8.0.0 set. Prod5 cases are not run here.
- LSTN-design 8.0.0 uses method 0 (constant 0.969). The importer still requires `focal_length` for a
  zero scale; the adapter supplies the LST value 2923.7 cm (it does not enter the transmission).

## SST-OPT-05: 2-D table use and the sim_telarray 2-D fix

### Table lookup (gated)

The SSTS-design 8.0.0 tables are full rectangular grids: mirror reflectivity 2.0.0
(1801 wavelengths, 200 to 2000 nm in 1 nm steps, 9 incidence angles 0 to 80 deg in 10 deg steps) and
camera filter 3.0.0 (401 wavelengths, 200 to 1000 nm in 2 nm steps, 71 incidence angles 0 to 70 deg
in 1 deg steps). The check compares numpy bilinear interpolation of the raw ECSV grid with obdeect's
compiled table (importer `response_grid`, a 1 nm grid, then bilinear lookup) at 11 x 11 (or 11 x 9)
points. Maximum difference 3.3e-16.

Caveat 1: the per-photon lookup in the trace is C++ and not exposed to Python. This check covers the
table construction (resampling, clamping, value range) and the bilinear arithmetic; it does not run
monochromatic parallel beams through a flat test mirror. That trace test needs a C++ or CLI hook and
is left open.

The camera filter also has `camera_filter_photon_incident_angle` 1.0.0 (not used here); which angle the
filter table is indexed by (pixel normal or camera axis) is a separate question for the camera plan.

### The 2-D bug (sim_telarray side)

- Commit `e038a617` ("reflectivity of 2D tables", in ctao) changed the envelope path of
  `rpt_qe_ref` (`common/sim_absorb.c`) from `rpolate(rpt, lambda, 0., -1)` to
  `rpolate_1d(rpt, lambda, -1)`, with a NULL check of `zxmax`.
- Commit `baa36819` ("revert table fix", 2026-12-01, on ctao) restored `rpolate(rpt_ref, iwl, 0., -1)`.
  ctao HEAD (`73cb30ef`) and `origin/2D-table-reflectivity` (tip `c89a5d45`, changelog
  "Fix application of 2D reflectivity tables with respect to photon incident angle") have **identical
  `common/` code** (`git diff remotes/origin/ctao remotes/origin/2D-table-reflectivity -- common/` is
  empty). The branch's only change is the changelog. So the "fix" named by the plan is not in the code
  of either ref; the fixed form exists only in `e038a617`.
- Mechanism: `rpolate(rpt, x, y=0, scheme=-1)` takes the 2-D branch (`rpolator.c` `rpolate_2d`,
  `ndim >= 2`), which evaluates the table at incidence **0 deg** (`scheme` -1 is not the envelope in
  the 2-D branch). `rpolate_1d(rpt, x, -1)` takes the zxmax special case (`rpolator.c:3083`, linear
  in lambda of the maximum over incidence). So the current envelope is the normal-incidence reflectivity,
  not the upper envelope.

Reference functions: `envelope_old` (R(lambda, 0 deg), current code) and `envelope_fixed` (max over
incidence, linear in lambda, the intended fixed form). Record-only size, 300 to 550 nm, mean relative
difference of the envelope to the per-photon reflectivity R(lambda, theta):

| incidence (deg) | old (current) | fixed (zxmax) |
| --- | --- | --- |
| 0 | 0.00 % | +3.82 % |
| 10 | +0.07 % | +3.89 % |
| 20 | -0.25 % | +3.55 % |
| 30 | -0.68 % | +3.11 % |
| 40 | -1.12 % | +2.66 % |
| 50 | -1.54 % | +2.22 % |
| 60 | -1.98 % | +1.76 % |

Reading: the envelope path is within about 2 % of the per-photon reflectivity at SST incidence (up to
30 deg) in the current code, and the fixed zxmax envelope is about 3 to 4 % above it. The size of the
bug in the envelope path is therefore a few percent, not the 5 to 10 % light-yield loss stated in the
changelog. The 5 to 10 % effect may come from a different path (the per-photon one, or the reference
run in `sst.md` S0); this is not resolved here and is reported, not gated.

## LST-OPT-09: camera window shifts (NOT IMPLEMENTED)

The analytic table (`limitations.md`, lateral shift t sin theta (1 - cos theta / sqrt(n^2 - sin^2 theta)),
focus shift t(1 - 1/n), delay (n_g - 1) t / c) is not yet compared with obdeect traces. Reason: the
obdeect test builder for a window (`tests/telescopes.py` window_records, `test_model.py`) uses a sphere
window of radius 350 cm; a flat plate needs either a very large radius (approximation) or the `flat`
approximation, which does not trace the window. Measuring the focal-plane displacement also needs the
focus-scan design of `optics-window-study`. Not attempted in this pass. The lateral-shift value for
t = 5 mm at 16 deg in the limitations table (0.47 mm) is quoted from the document, not checked here.

## MST-REQ-04: single facet roughness and D80 (2 % gate)

Derivation. Roughness is `mirror_reflection_random_angle` (outgoing-angle method in the single-mirror
path of the importer). A Gaussian outgoing direction error of width sigma per axis moves the spot by
sigma L per axis, L = image distance. The 80 % containment radius of a 2-D Gaussian with per-axis
width s is R80 = sqrt(-2 ln 0.2) s = 1.7941 s. Hence

    D80 = 2 R80 = 2 sqrt(-2 ln 0.2) sigma L = 3.5882 sigma L.

Setup and deviation: the facet is a sphere of radius 2f with f = 16.07 m (MST mirror radius 32.14 m).
The gate uses parallel on-axis photons (object at infinity, image at f = 16.07 m), so L = f. For a
point source at 2f the image is at 2f, and L = 2f; the formula is the same. The literal 2f point source
was not reproduced: `star_photons` with a finite distance does not give a point source (D80 about
1 m), and `trace_emitter` emitted all photons away from the facet in the configurations tried.

Result (obdeect, 2e5 photons, 80 % containment radius from `psf.containment`, D80 = 2 radius):

| sigma (mrad) | obdeect D80 (mm) | analytic 3.5882 sigma L (mm) | relative difference |
| --- | --- | --- | --- |
| 0.1 | 5.7695 | 5.7663 | +0.056 % |
| 0.5 | 28.846 | 28.8315 | +0.050 % |
| 1.0 | 57.689 | 57.663 | +0.044 % |

Caveat 3: the plan's recorded relation d80[mm] = -0.0001316 + 207.808 sigma[rad] is **not reproduced**.
At 1 mrad it gives 0.208 mm, while the geometry gives 57.7 mm (factor about 280). The slope implies a
lever arm of 0.058 m (5.8 cm) for the D80 relation, not 16 m. Either the relation has different units or
definitions (for example, a different sigma or distance), or it is not a D80 of this setup. Recorded
only (`relation_mm_at_1mrad`, `relation_slope_implied_lever_m`); to be checked with the owner of the
MST structure plan.

## LST-OPT-06: alignment spread

sim_telarray (`common/sim_config.c:4473-4495`), per axis:

    sigma^2 = r0^2 + d0^2 (cos theta - cos t0)^2 + e0^2 (sin theta - sin t0)^2

with r0 = value 1 (deg), t0 = value 2 (deg reference zenith), d0 = value 3 (cosine coefficient),
e0 = value 4 (sine coefficient). In the plan's notation, alpha = r0, beta = e0 (sin term), gamma = d0
(cos term). The plan's formula and sim_telarray agree once beta and gamma are assigned this way (the
plan text does not say which value is which; sim_telarray is the reference). The obdeect importer
(`_panel_alignment`) uses the same form.

Parameter sets (8.0.0): LSTN-design 2.0.0 `[0.0019, 28, 0, 0]` (zenith-independent: both coefficients
zero, so sigma = 0.0019 deg at 0, 28, 60 deg); MSTx-FlashCam 1.0.0 `[0.005, 31, 0.0135, 0.012]`
(sigma = 0.00818, 0.00504, 0.00812 deg at 0, 28, 60 deg).

obdeect check: the importer's width is recovered from the facet normal and the facet's first Gaussian draw
(deterministic seed) at azimuth 0 and compared with the formula (difference 0 deg, below 1e-9 gate). The
RMS of 1e5 facet draws is 6.1e-4 above the expected width (sampling level; the same value for both
sets because both scale with the same width).

## Limits and caveats (summary)

1. SST-OPT-05 trace test not done: the per-photon C++ table lookup is not exposed. The gated check covers
   the compiled table and the bilinear arithmetic only.
2. LST-OPT-11 / MST-OPT-10: the C++ kernel `TelescopeTransmission::at` is not exposed. The check evaluates
   obdeect's documented kernel on the importer's compiled record.
3. MST-REQ-04: parallel beam instead of point source at 2f (see above); the measured plan relation is
   not reproduced (recorded).
4. LST-OPT-09: not implemented (see above).
5. The envelope bug record (SST) is record-only and its size (a few percent) does not match the 5 to 10 %
   light-yield statement; the reason is not resolved here.
6. The obdeect case runs need `obdeect` on PATH (the venv bin) and `VALIDATION_MODELS` pointing at the
   8.0.0 checkout on the host; containers mount `/models`.
7. Suites: the cases are not yet in any suite file (`suites/*.json` belongs to other agents). Add them
   to the optics suite when it is updated.
