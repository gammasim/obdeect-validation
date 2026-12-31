# MST FlashCam: optics

Telescope MSTS-02 (MSTx-FlashCam), simulation models 8.0.0: model import, ray tracing, telescope structure and single optical elements. Also run: MSTS-03. Reference is sim_telarray unless stated.

## Principal findings

- **MSTS-02 does not meet the PSF requirement in either tool:** largest D80 within 80 % of the field of view (field angle ≤ 3.00°) 0.208–0.219° against < 0.18° (B-MST-0130).
- **The effective focal length of both tools is outside the model value ± 0.1 %:** mean over off-axis positions +0.102 to +0.125 %.
- The ray-tracing results of MSTS-02, MSTS-03 are identical; they are not independent tests.
- **The explicit structure model of obdeect differs from the design study:** area on axis 89.28 m² (90.68 m²), D80 without structure 0.0646° (0.0569°). Reference is the design study, not sim_telarray.
- **D80 with 84, 86, 88 and 90 facets differs:** +3.7 % (+2.2 to +5.2), accepted ±2 %.
- **Optical time spread (rms) differs:** -2.3 % (-3.2 to -1.3), accepted ±3 %; the interval crosses the limit.
- **Effective area with cylinder structure differs:** +1.8 % (+1.7 to +1.9), accepted ±0.5 %.
- **Total efficiency of obdeect 0.230 against the reference value 0.510** (no sim_telarray run, definitions not compared).
- 47 results: 12 differ, 4 inconclusive, 21 agree, 6 reported without limit, 4 not run or not possible.
- “Differs” means that the 90 % interval is not inside the accepted range. The interval crosses the limit (it is not wholly outside) for: Optical time spread (rms).

## Ray tracing

Point source, zenith angle 20°, MSTS-02, model 8.0.0, field angles along both camera axes, several random seeds, the same simtools analysis for both tools. Table: obdeect − sim_telarray (90 % interval), except the last row. Figures: upper panels, mean over the four directions (bars: range); lower panels, every field position (bars: standard error over seeds), accepted range shaded. Dash-dotted line: field of view radius 3.75°. The PSF requirement applies within 80 % of this radius (field angle ≤ 3.00°).

| Quantity | Accepted | Source at 10 km | Source at infinity |
|---|---|---|---|
| D80, worst field position | ±2 % | +0.09 % (-0.98 to +1.15): inconclusive (statistics) | -0.49 % (-1.02 to +0.03): agrees |
| Largest D80 within 80 % of the field of view | ±2 % | -0.05 % (-0.60 to +0.49): agrees | +0.14 % (-0.35 to +0.64): agrees |
| Effective area, worst field position | ±0.5 % | -0.08 % (-0.23 to +0.07): agrees | -0.08 % (-0.24 to +0.07): agrees |
| Effective focal length, worst field position | ±0.05 % | -0.054 % (-0.196 to +0.088): inconclusive (statistics) | -0.054 % (-0.195 to +0.086): inconclusive (statistics) |
| obdeect mean focal length minus model (16.445 m) | ±0.1 % | +0.102 %: **differs** | +0.124 %: **differs** |

![PSF diameter (80 % containment) against field angle](figures/d80.png)

![Effective optical area against field angle](figures/area.png)

![Effective focal length against field angle, x and y axes separately](figures/flen.png)

- Scan: 5 random seeds, field angles 0 to 4.5°.
- Inside the field of view the focal length is 16.470–16.497 m along the x axis and 16.431–16.455 m along the y axis, in both tools. Cause not investigated.
- Smallest effective area inside the field of view: 88.16 m² (requirement > 88 m², B-MST-0110).
- **The results of MSTS-03 are identical to those of MSTS-02 in each tool.** The 2 telescopes are one test, not independent tests of different facet realisations.

Limits of the test: D80 about a fixed centroid only; D95 is not measured, and arrival times are compared only in the time-spread test below. The introduced error rescales the obdeect D80 (×1.1) and area (×0.98) after simulation: it tests the comparison, not the ray tracing, and leaves the focal length unchanged. The planned sensitivity tests (mirror scatter ×1.1, one facet removed, facet focal spread ×1.5) were not run.

## Telescope structure

Development simulation models with an explicit structure table. The explicit structure of MSTS-02 is traced by obdeect only (source at 10 km, 60° elevation) and compared with the camera support structure design study.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Structure elements in obdeect vs the model structure table | 203 elements, 0 unmatched | exact | agrees |
| Area lost against photons counted on the structure (MSTS-01) | 0.0000 | ≤ 1e-6 | agrees |
| Shadowing: obdeect structure vs sim_telarray transmission parameter (MSTS-01) | +1.11 % (+1.10 to +1.13) | ±2 % | agrees |
| Area with structure, on axis (obdeect vs design study) | 89.28 m² | 90.68 ± 1 m² | **differs** |
| Area with structure, 2.8° (obdeect vs design study) | 88.79 m² | 89.98 ± 1 m² | **differs** |
| Smallest area with structure in the field of view (obdeect vs design study) | 87.63 m² | ≥ 88 m² | **differs** |
| D80 without structure, on axis (obdeect vs design study) | 0.0646° | 0.0569 ± 0.0017° | **differs** |
| D80 without structure, 2.8° (obdeect vs design study) | 0.1831° | 0.1683 ± 0.005° | **differs** |
| D80 with structure, on axis (obdeect vs design study) | 0.0668° | 0.0599 ± 0.0018° | **differs** |
| D80 with structure, 2.8° (obdeect vs design study) | 0.1881° | 0.1743 ± 0.0052° | **differs** |

![Structure shadowing and explicit-structure optics](figures/structure.png)

- Left figure: ratio of effective area with and without structure for MSTS-01 (bars: range over directions). obdeect − sim_telarray lies between -0.77 % and +1.11 % of the unshadowed area over 9 field positions.
- **The explicit structure differs from the design study in every compared value.** Area on axis 89.28 m² against 90.68 m². D80 without any structure is already 0.0646° against 0.0569° (+13 %). Cause not investigated.
- The introduced error of this comparison adds 3 m² to the computed area; it checks the limit only.

## Facet number, time spread and cylinder structure

Point source at 10 km, zenith angle 20°, field angles up to 3° along both camera axes, five random seeds, the same image analysis for both tools. Facet number: the same modified mirror lists in both tools. Cylinder structure: sim_telarray built to trace the structure cylinders; no telescope transmission factor. Table: obdeect − sim_telarray (90 % interval) at the worst position.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| D80 with 84, 86, 88 and 90 facets | +3.70 % (+2.17 to +5.23) | ±2 % | **differs** |
| Optical time spread (rms) | -2.25 % (-3.23 to -1.28) | ±3 % | **differs** |
| Effective area with cylinder structure | +1.76 % (+1.67 to +1.86) | ±0.5 % | **differs** |
| D80 with cylinder structure | -1.93 % (-4.10 to +0.25) | ±2 % | inconclusive (statistics) |
| Largest rms time spread, sim_telarray and obdeect (requirement < 0.8 ns) | 0.719 and 0.707 ns | no limit | reported, no limit |

- Cylinder comparison: 93 cylinders in both tools; 110 polyhedral elements are removed from both, because sim_telarray cannot trace them.
- The effective area is not compared in the facet-number and time-spread tests. In the time-spread runs it is 99.7 m² (sim_telarray) and 89.3 m² (obdeect) on axis, unlike the agreement in the ray-tracing scans above. Cause not investigated.

## Optical elements

Single elements of the light path. Apart from the analytic expectations, these are obdeect values without a sim_telarray reference.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Wavelength transmission chain of obdeect vs product of model tables | +0.000 % | ±0.5 % | agrees |
| Mirror reflectivity of the model table, mean 300–550 nm | 0.933 (measured mirrors 0.886 and 0.914; their site assignment is unconfirmed) | no limit | reported, no limit |
| **Total optical and photodetection efficiency 300–550 nm, obdeect only** | **0.230 against reference value 0.510** | no limit | reported, no limit |
| D80 of one rough facet vs analytic expectation (generic MST facet) | +0.056 % | ±2 % | agrees |
| Telescope transmission vs off-axis angle vs sim_telarray formula | 0.0000 | ≤ 1e-6 | agrees |
| Mirror alignment spread vs zenith angle vs sim_telarray formula (deg) | 0.0000 | ≤ 1e-9 | agrees |
| Single facet, source at twice the focal length: median D80, obdeect only | 13.51 mm (measured 9.9–18.7 mm and 8.9–11.0 mm) | no limit | reported, no limit |
| Arrival-time spread (rms) at 0° and 2° field angle, obdeect only | 0.692 and 0.695 ns | no limit | reported, no limit |
| Incidence angle on the focal plane, obdeect only | mean 15.6°, rms 4.7° | no limit | reported, no limit |
| Centroid of each facet image on axis (< 0.1 mm) | not implemented |  | not run |
| D80 about a free centroid | not implemented |  | not run |
| Lost-photon map of the structure on the dish | not implemented |  | not run |
| Transmission formula with the Prod5 parameter values | not implemented |  | not run |

![Transmission chain and single-facet tests](figures/elements.png)

Figure: efficiency of each element on axis (left); D80 of one facet against surface roughness (middle); D80 of single facets with the source at twice the focal length, with ranges measured on other facets (right).

Limits of the tests: no element efficiency, facet image, arrival time or incidence angle of this section is compared with sim_telarray. The roughness test uses a parallel beam instead of a source at twice the focal length, and the measured relation between roughness and D80 is not reproduced.

**The total efficiency of obdeect is 45 % of the reference value.** The two definitions were not compared and sim_telarray was not run for this quantity. Cause not investigated.

![Total efficiency of obdeect](figures/efficiency.png)

## Model import

Compiled obdeect model against the model parameter files, MSTS-02 and MSTS-03 (largest deviation of the two). These are checks of the import; sim_telarray is not involved.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Facet positions, diameters, focal lengths vs mirror list | largest position difference 2e-10 µm | ≤ 1 µm | agrees |
| Total facet area vs mirror list | relative difference 0 | ≤ 1e-9 | agrees |
| Focus offset vs model | difference 2e-12 mm | ≤ 1 mm | agrees |
| Spread of the facet alignment distance (2 cm) | relative difference of σ -0.010 | ± 0.05, Anderson-Darling p ≥ 0.001 | agrees |
| Spread of the random facet focal lengths | relative difference of σ +0.022 | ± 0.05, Anderson-Darling p ≥ 0.001 | agrees |
| Camera pixel positions, size, groups vs layout | largest position difference 1e-10 µm | ≤ 1 µm | agrees |
| Camera field of view and edge radius | difference to documented +0.0004° | ± 0.01°, ± 1 mm | agrees |
| Camera body size | difference 0 cm | exact | agrees |
| Model parameters ignored by the camera import | 0 ignored | 0 | agrees |

## Test reliability

- Self-comparison of sim_telarray gives exactly zero, so it carries no information on random scatter: ray-tracing scans, D80, worst field position; ray-tracing scans, largest D80 within 80 % of the field of view; ray-tracing scans, effective area, worst field position; ray-tracing scans, effective focal length, worst field position; D80 with 84, 86, 88 and 90 facets; Optical time spread (rms); Effective area with cylinder structure; D80 with cylinder structure.
- **Introduced error not detected**: ray-tracing scans, effective focal length, worst field position.

## Source files

- [scan-mst.json](../../cases/optics/scan-mst.json), [optics_scan.py](../../src/obdeect_validation/adapters/optics_scan.py), [explicit-structure.json](../../cases/mst/explicit-structure.json), [import-structure.json](../../cases/mst/import-structure.json), [optics-structure-shadowing.json](../../cases/optics/optics-structure-shadowing.json), [optics-structure-analytic.json](../../cases/optics/optics-structure-analytic.json), [structure_checks.py](../../src/obdeect_validation/adapters/structure_checks.py), [facet-number.json](../../cases/mst/facet-number.json), [time-spread.json](../../cases/mst/time-spread.json), [structure-rods.json](../../cases/mst/structure-rods.json), [optics-chain.json](../../cases/elements/optics-chain.json), [single-facet-2f.json](../../cases/elements/single-facet-2f.json), [optics-analytic-roughness.json](../../cases/mst/optics-analytic-roughness.json), [reflectivity.json](../../cases/mst/reflectivity.json), [arrival-time.json](../../cases/elements/arrival-time.json), [incidence.json](../../cases/mst/incidence.json), [efficiency.json](../../cases/elements/efficiency.json), [import-mirrors.json](../../cases/elements/import-mirrors.json), [import-camera.json](../../cases/elements/import-camera.json), [import-alignment.json](../../cases/mst/import-alignment.json), [import-random-focal.json](../../cases/mst/import-random-focal.json), [import_checks.py](../../src/obdeect_validation/adapters/import_checks.py)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`
