# LST optics

Telescopes LSTN-01, LSTN-02 and LSTS-01, simulation models 8.0.0. Both tools ray-trace the same
telescope model. Differences are obdeect relative to sim_telarray. Import checks also cover LSTN-03 and LSTN-04.

## Summary

- **The effective focal length differs** in 6 of 6 point-source comparisons: obdeect − sim_telarray -0.070 to -0.064 % (accepted ± 0.05 %).
- PSF D80 and effective area agree at all field angles in all comparisons.
- **Neither tool reproduces the model focal length** within 0.1 %: sim_telarray +0.20 to +0.24 %, obdeect +0.15 to +0.19 %.
- **Effective-area variation up to 2.5 deg** (expectation below 1 m²): sim_telarray 1.12 to 1.16 m², obdeect 1.76 to 2.05 m². Both exceed it.
- **Camera window not studied**: 2 of 3 studies ended with an error; the third has the window off.

## Point-source imaging

Set-up: point source at 10 km or infinity, zenith 20 deg, 45 positions along x and y out to 2.75 deg,
5 random seeds. One simtools analysis measures D80, area and focal length for both tools.
Table: field position with the least favourable result.

| Telescope | Source | PSF D80 (± 2 %) | Effective area (± 0.5 %) | Focal length (± 0.05 %) |
|---|---|---|---|---|
| LSTN-01 | 10 km | +1.60 %, agrees | -0.33 %, agrees | -0.064 %, **differs** |
| LSTN-01 | infinity | -1.80 %, agrees | -0.26 %, agrees | -0.069 %, **differs** |
| LSTN-02 | 10 km | +1.62 %, agrees | -0.33 %, agrees | -0.064 %, **differs** |
| LSTN-02 | infinity | -1.80 %, agrees | -0.24 %, agrees | -0.070 %, **differs** |
| LSTS-01 | 10 km | +1.46 %, agrees | -0.32 %, agrees | -0.064 %, **differs** |
| LSTS-01 | infinity | -1.80 %, agrees | -0.25 %, agrees | -0.070 %, **differs** |

Figures for LSTN-01 at 10 km: upper panel, mean over the four directions; lower panel, every field
position with its 90 % confidence interval and the accepted range (green).

![PSF D80 against field angle](figures/optics-d80.png)

![Effective area against field angle](figures/optics-area.png)

![Effective focal length against field angle](figures/optics-flen.png)

All telescopes and source distances (points: mean over directions; bars: range over directions):

![Differences for three telescopes and two source distances](figures/optics-telescopes.png)

Findings (LSTN-01, 10 km):

- Focal length: obdeect is shorter by 0.048 to 0.064 % inside the camera (2.17 deg). The difference persists to 2.25 deg; further out it is at most 0.003 %. Cause not investigated.
- PSF D80: largest difference +1.60 % at 0.00 deg. Least favourable of all telescopes: +1.62 % with the source at 10 km, -1.80 % at infinity. Cause not investigated.
- Effective area: largest difference -0.33 % at 2.50 deg, outside the camera. The obdeect area variation is larger by 0.89 m². Cause not investigated.

Limits of the test:

- Reference self-test: exactly zero (identical runs): no information. The seed change did not alter the sim_telarray result.
- Sensitivity test: obdeect area multiplied by 0.98 and D80 by 1.1 after the simulation; detected in all comparisons. It checks the comparison, not the ray tracing.
- D95 containment (planned) is not computed.

## Cumulative PSF and incidence angles

Same model, on axis, 3 seeds. The incidence angles are compared for the small-sized telescope SSTS-01
(two mirrors) at 1 deg; they do not test the LSTs.

| Quantity | sim_telarray | obdeect | Outcome |
|---|---|---|---|
| D80 on axis, LSTN-01 (cm) | 3.056 | 3.058 | agrees |
| Mean incidence angle, focal, SSTS-01 (deg) | 46.63 | 46.63 | agrees |
| Mean incidence angle, primary, SSTS-01 (deg) | 9.90 | 9.90 | agrees |
| Mean incidence angle, secondary, SSTS-01 (deg) | 33.17 | 33.17 | agrees |

The on-axis curve below is obdeect only. The LST-1 measurement is not digitised, so there is no comparison
with data.

![Cumulative PSF of LSTN-01 on axis](figures/optics-cumulative.png)

## Wavelength dependence

Left: mirror reflectivity and telescope transmission as traced by obdeect. It equals the product of the model
tables to 4e-16 relative (three telescopes: agrees, agrees, agrees).
Right: efficiency including the camera (obdeect only). The planned per-wavelength comparison with sim_telarray was not run.

![Transmission and efficiency against wavelength](figures/optics-transmission.png)

Total efficiency 300–550 nm, Cherenkov-weighted, obdeect (reference value of the performance document 0.513, sim_telarray not run): LSTN-01 0.171 (0.483 without quantum efficiency), LSTN-02 0.173 (0.483 without quantum efficiency), LSTS-01 0.179 (0.500 without quantum efficiency). **The value with quantum efficiency is far below the reference.** The definitions are not verified to be the same.

## Arrival times and single facets (obdeect only)

Time spread of parallel light on the focal plane, and the spot of ten individual facets at twice their focal
length. sim_telarray was not run for either, so there is no tool comparison.

![Arrival-time spread and single-facet spot size](figures/optics-time-facets.png)

The simulated facet spots (median D80 36 mm) are larger than the measured ranges (up to 18.7 mm).
The ranges refer to other facets and another
surface roughness (run record).

## Analytic and regression checks

| Check | Result | Outcome |
|---|---|---|
| Mean incidence angle on the focal plane, LSTN-01 (expected 16 ± 0.5 deg; obdeect only) | 15.88 deg | agrees |
| Zenith dependence of the mirror alignment spread, design model, against the sim_telarray formula | largest difference 0 deg | agrees |
| Ray tracing from a sphere and from a plane (obdeect) | 0 photons differ | agrees |
| Light from below is blocked by the mirror backs (LST, MST, SST) | 0 photons detected | agrees |
| Model 7.0.0, LSTN-01: largest D80, area, focal-length difference | -0.56 %, +0.09 %, +0.018 % | agrees |
| Camera window off, focus offset 6.55 cm: on-axis D80 (obdeect) | 3.054 cm | reported, no limit |
| Camera window on, fixed focus, and focus scan | model parameter `camera_window_internal_transmittance` missing | **did not run (error)**, **did not run (error)** |
| Telescope transmission function against the analytic form | not run for the LSTs | not run |

## Model import

Geometry compiled by obdeect against the model files. Measured projected mirror area of LST-1:
387.7 m². LSTN-02 to 04 and LSTS-01 areas are checked against their mirror lists only.

| Imported quantity | LSTN-01 | LSTN-02 | LSTN-03 | LSTN-04 | LSTS-01 |
|---|---|---|---|---|---|
| Mirror facets: number; largest position error against the mirror list | 198; 0 µm; agrees | 198; 0 µm; agrees | 198; 0 µm; agrees | 198; 0 µm; agrees | 198; 0 µm; agrees |
| Projected mirror area (m²) | 387.0; agrees | 387.0; agrees | 387.0; agrees | 387.0; agrees | 387.0; agrees |
| Compiled focal plane minus model focus offset | 2e-12 mm; agrees | 2e-12 mm; agrees | 2e-12 mm; agrees | 2e-12 mm; agrees | 2e-12 mm; agrees |
| Camera body diameter minus model value | 0 cm; agrees | 0 cm; agrees | 0 cm; agrees | 0 cm; agrees | 0 cm; agrees |
| Pixels; largest position error against the camera file | 1855; 3e-10 µm; agrees | 1855; 3e-10 µm; agrees | 1855; 3e-10 µm; agrees | 1855; 3e-10 µm; agrees | 1855; 3e-10 µm; agrees |
| Camera field of view (deg) | 4.337; agrees | 4.337; agrees | 4.337; agrees | 4.337; agrees | 4.337; agrees |
| Camera settings of the model that obdeect ignores | 0; agrees | 0; agrees | 0; agrees | 0; agrees | 0; agrees |

## Source files

Run output under `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`: `gate/<test>/<test>/` (comparison), `null/` (reference self-test),
`injection/` (sensitivity test). Figures and tables are built by [lst.py](../../scripts/review/lst.py).

Analysis code: [optics_scan.py](../../src/obdeect_validation/adapters/optics_scan.py), [optics_psf_angles.py](../../src/obdeect_validation/adapters/optics_psf_angles.py), [optics_details.py](../../src/obdeect_validation/adapters/optics_details.py), [optics_analytic.py](../../src/obdeect_validation/adapters/optics_analytic.py), [import_checks.py](../../src/obdeect_validation/adapters/import_checks.py).

Settings, limits and test names:

- [arrival-time.json](../../cases/elements/arrival-time.json): `lst.optics.arrival-time-lstn01`, `lst.optics.arrival-time-lstn02`, `lst.optics.arrival-time-lsts01`
- [efficiency.json](../../cases/elements/efficiency.json): `lst.req.efficiency-lstn01`, `lst.req.efficiency-lstn02`, `lst.req.efficiency-lsts01`
- [import-area.json](../../cases/elements/import-area.json): `lst.import.area-lstn02`, `lst.import.area-lstn03`, `lst.import.area-lstn04`, `lst.import.area-lsts01`
- [import-camera.json](../../cases/elements/import-camera.json): `lst.import.camera-lstn01`, `lst.import.camera-lstn02`, `lst.import.camera-lstn03`, `lst.import.camera-lstn04`, `lst.import.camera-lsts01`
- [import-fov.json](../../cases/elements/import-fov.json): `lst.import.fov-lstn01`, `lst.import.fov-lstn02`, `lst.import.fov-lstn03`, `lst.import.fov-lstn04`, `lst.import.fov-lsts01`
- [import-mirrors.json](../../cases/elements/import-mirrors.json): `lst.import.mirrors-lstn01`, `lst.import.mirrors-lstn02`, `lst.import.mirrors-lstn03`, `lst.import.mirrors-lstn04`, `lst.import.mirrors-lsts01`
- [import-obscurer.json](../../cases/elements/import-obscurer.json): `lst.import.obscurer-lstn01`, `lst.import.obscurer-lstn02`, `lst.import.obscurer-lstn03`, `lst.import.obscurer-lstn04`, `lst.import.obscurer-lsts01`
- [import-provenance.json](../../cases/elements/import-provenance.json): `lst.import.provenance-lstn01`, `lst.import.provenance-lstn02`, `lst.import.provenance-lstn03`, `lst.import.provenance-lstn04`, `lst.import.provenance-lsts01`
- [optics-analytic-alignment.json](../../cases/elements/optics-analytic-alignment.json): `optics.analytic-alignment-LSTN-design`
- [optics-chain.json](../../cases/elements/optics-chain.json): `lst.optics.chain-lstn01`, `lst.optics.chain-lstn02`, `lst.optics.chain-lsts01`
- [single-facet-2f.json](../../cases/elements/single-facet-2f.json): `lst.optics.single-facet-2f-lstn01`, `lst.optics.single-facet-2f-lstn02`, `lst.optics.single-facet-2f-lsts01`
- [import-area-projected.json](../../cases/lst/import-area-projected.json): `lst.import.area-projected-lstn01`
- [import-focus-analytic.json](../../cases/lst/import-focus-analytic.json): `lst.import.focus-analytic-lstn01`, `lst.import.focus-analytic-lstn02`, `lst.import.focus-analytic-lstn03`, `lst.import.focus-analytic-lstn04`, `lst.import.focus-analytic-lsts01`
- [incidence-lstn-01.json](../../cases/lst/incidence-lstn-01.json): `lst.optics.incidence-lstn-01`
- [psf-cumulative-lstn-01.json](../../cases/lst/psf-cumulative-lstn-01.json): `lst.optics.psf-cumulative-lstn-01`
- [optics-lst-window-fixed.json](../../cases/optics/optics-lst-window-fixed.json): `optics.lst-window-fixed`
- [optics-lst-window-focus-scan.json](../../cases/optics/optics-lst-window-focus-scan.json): `optics.lst-window-focus-scan`
- [optics-lst-window-reference.json](../../cases/optics/optics-lst-window-reference.json): `optics.lst-window-reference`
- [optics-lst.json](../../cases/optics/optics-lst.json): `optics.lst-7.0.0`
- [optics-psf-angles.json](../../cases/optics/optics-psf-angles.json): `optics.cumulative-psf-and-angles`
- [scan-lst.json](../../cases/optics/scan-lst.json): `optics.scan-lstn-01-10km`, `optics.scan-lstn-01-inf`, `optics.scan-lstn-02-10km`, `optics.scan-lstn-02-inf`, `optics.scan-lsts-01-10km`, `optics.scan-lsts-01-inf`
- [sphere-vs-plane.json](../../cases/optics/sphere-vs-plane.json): `optics.sphere-vs-plane`
- [upward-absorption.json](../../cases/optics/upward-absorption.json): `optics.upward-absorption`
