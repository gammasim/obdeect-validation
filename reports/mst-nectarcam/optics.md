# MST NectarCam: optics

Telescope MSTN-02 (MSTx-NectarCam), simulation models 8.0.0: model import, ray tracing, telescope structure and single optical elements. Also run: MSTN-01, MSTN-03. Reference is sim_telarray unless stated.

## Principal findings

- **MSTN-02 does not meet the PSF requirement in either tool:** largest D80 within 80 % of the field of view (field angle ≤ 3.08°) 0.208–0.219° against < 0.18° (B-MST-0130).
- **The effective focal length of both tools is outside the model value ± 0.1 %:** mean over off-axis positions +0.105 to +0.128 %.
- The ray-tracing results of MSTN-02, MSTN-01, MSTN-03 are identical; they are not independent tests.
- **The explicit structure model of obdeect differs from the design study:** area on axis 89.15 m² (90.68 m²), D80 without structure 0.0646° (0.0569°). Reference is the design study, not sim_telarray.
- **D80 with 84, 86, 88 and 90 facets differs:** +3.7 % (+2.1 to +5.3), accepted ±2 %.
- **Optical time spread (rms) differs:** -2.3 % (-3.3 to -1.3), accepted ±3 %; the interval crosses the limit.
- **Effective area with cylinder structure differs:** +1.7 % (+1.6 to +1.8), accepted ±0.5 %.
- 46 results: 12 differ, 4 inconclusive, 19 agree, 5 reported without limit, 6 not run or not possible.
- “Differs” means that the 90 % interval is not inside the accepted range. The interval crosses the limit (it is not wholly outside) for: Optical time spread (rms).

## Ray tracing

Point source, zenith angle 20°, MSTN-02, model 8.0.0, field angles along both camera axes, several random seeds, the same simtools analysis for both tools. Table: obdeect − sim_telarray (90 % interval), except the last row. Figures: upper panels, mean over the four directions (bars: range); lower panels, every field position (bars: standard error over seeds), accepted range shaded. Dash-dotted line: field of view radius 3.85°. The PSF requirement applies within 80 % of this radius (field angle ≤ 3.08°).

| Quantity | Accepted | Source at 10 km | Source at infinity |
|---|---|---|---|
| D80, worst field position | ±2 % | +0.06 % (-1.11 to +1.24): inconclusive (statistics) | -0.49 % (-1.02 to +0.03): agrees |
| Largest D80 within 80 % of the field of view | ±2 % | -0.06 % (-0.61 to +0.48): agrees | +0.14 % (-0.35 to +0.64): agrees |
| Effective area, worst field position | ±0.5 % | -0.08 % (-0.24 to +0.08): agrees | -0.08 % (-0.24 to +0.07): agrees |
| Effective focal length, worst field position | ±0.05 % | -0.054 % (-0.196 to +0.088): inconclusive (statistics) | -0.055 % (-0.195 to +0.086): inconclusive (statistics) |
| obdeect mean focal length minus model (16.445 m) | ±0.1 % | +0.105 %: **differs** | +0.128 %: **differs** |

![PSF diameter (80 % containment) against field angle](figures/d80.png)

![Effective optical area against field angle](figures/area.png)

![Effective focal length against field angle, x and y axes separately](figures/flen.png)

- Scan: 5 random seeds, field angles 0 to 4.5°.
- Inside the field of view the focal length is 16.471–16.497 m along the x axis and 16.432–16.455 m along the y axis, in both tools. Cause not investigated.
- Smallest effective area inside the field of view: 88.03 m² (requirement > 88 m², B-MST-0110).
- **The results of MSTN-01, MSTN-03 are identical to those of MSTN-02 in each tool.** The 3 telescopes are one test, not independent tests of different facet realisations.

Limits of the test: D80 about a fixed centroid only; D95 is not measured, and arrival times are compared only in the time-spread test below. The introduced error rescales the obdeect D80 (×1.1) and area (×0.98) after simulation: it tests the comparison, not the ray tracing, and leaves the focal length unchanged. The planned sensitivity tests (mirror scatter ×1.1, one facet removed, facet focal spread ×1.5) were not run.

## Telescope structure

Development simulation models with an explicit structure table. The explicit structure of MSTN-02 is traced by obdeect only (source at 10 km, 60° elevation) and compared with the camera support structure design study.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Structure elements in obdeect vs the model structure table | 203 elements, 0 unmatched | exact | agrees |
| Area lost against photons counted on the structure (MSTN-01) | 0.0000 | ≤ 1e-6 | agrees |
| Shadowing: obdeect structure vs sim_telarray transmission parameter (MSTN-01) | +1.12 % (+1.10 to +1.13) | ±2 % | agrees |
| Area with structure, on axis (obdeect vs design study) | 89.15 m² | 90.68 ± 1 m² | **differs** |
| Area with structure, 2.8° (obdeect vs design study) | 88.65 m² | 89.98 ± 1 m² | **differs** |
| Smallest area with structure in the field of view (obdeect vs design study) | 87.51 m² | ≥ 88 m² | **differs** |
| D80 without structure, on axis (obdeect vs design study) | 0.0646° | 0.0569 ± 0.0017° | **differs** |
| D80 without structure, 2.8° (obdeect vs design study) | 0.1831° | 0.1683 ± 0.005° | **differs** |
| D80 with structure, on axis (obdeect vs design study) | 0.0669° | 0.0599 ± 0.0018° | **differs** |
| D80 with structure, 2.8° (obdeect vs design study) | 0.1882° | 0.1743 ± 0.0052° | **differs** |

![Structure shadowing and explicit-structure optics](figures/structure.png)

- Left figure: ratio of effective area with and without structure for MSTN-01 (bars: range over directions). obdeect − sim_telarray lies between -0.77 % and +1.12 % of the unshadowed area over 9 field positions.
- **The explicit structure differs from the design study in every compared value.** Area on axis 89.15 m² against 90.68 m². D80 without any structure is already 0.0646° against 0.0569° (+13 %). Cause not investigated.
- The introduced error of this comparison adds 3 m² to the computed area; it checks the limit only.

## Facet number, time spread and cylinder structure

Point source at 10 km, zenith angle 20°, field angles up to 3° along both camera axes, five random seeds, the same image analysis for both tools. Facet number: the same modified mirror lists in both tools. Cylinder structure: sim_telarray built to trace the structure cylinders; no telescope transmission factor. Table: obdeect − sim_telarray (90 % interval) at the worst position.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| D80 with 84, 86, 88 and 90 facets | +3.69 % (+2.13 to +5.26) | ±2 % | **differs** |
| Optical time spread (rms) | -2.28 % (-3.27 to -1.30) | ±3 % | **differs** |
| Effective area with cylinder structure | +1.73 % (+1.62 to +1.84) | ±0.5 % | **differs** |
| D80 with cylinder structure | -1.88 % (-4.11 to +0.34) | ±2 % | inconclusive (statistics) |
| Largest rms time spread, sim_telarray and obdeect (requirement < 0.8 ns) | 0.718 and 0.706 ns | no limit | reported, no limit |

- Cylinder comparison: 93 cylinders in both tools; 110 polyhedral elements are removed from both, because sim_telarray cannot trace them.
- The effective area is not compared in the facet-number and time-spread tests. In the time-spread runs it is 99.6 m² (sim_telarray) and 89.2 m² (obdeect) on axis, unlike the agreement in the ray-tracing scans above. Cause not investigated.

## Optical elements

Single elements of the light path. Apart from the analytic expectations, these are obdeect values without a sim_telarray reference.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Wavelength transmission chain of obdeect vs product of model tables | +0.000 % | ±0.5 % | agrees |
| Mirror reflectivity of the model table, mean 300–550 nm | 0.938 (measured mirrors 0.886 and 0.914; their site assignment is unconfirmed) | no limit | reported, no limit |
| Total efficiency 300–550 nm | no test for this camera |  | not run |
| D80 of one rough facet vs analytic expectation (generic MST facet) | +0.056 % | ±2 % | agrees |
| Transmission and alignment formulae | tested with the FlashCam model only |  | not run |
| Single facet, source at twice the focal length: median D80, obdeect only | 13.51 mm (measured 9.9–18.7 mm and 8.9–11.0 mm) | no limit | reported, no limit |
| Arrival-time spread (rms) at 0° and 2° field angle, obdeect only | 0.691 and 0.694 ns | no limit | reported, no limit |
| Incidence angle on the focal plane, obdeect only | mean 15.7°, rms 4.7° | no limit | reported, no limit |
| Centroid of each facet image on axis (< 0.1 mm) | not implemented |  | not run |
| D80 about a free centroid | not implemented |  | not run |
| Lost-photon map of the structure on the dish | not implemented |  | not run |
| Transmission formula with the Prod5 parameter values | not implemented |  | not run |

![Transmission chain and single-facet tests](figures/elements.png)

Figure: efficiency of each element on axis (left); D80 of one facet against surface roughness (middle); D80 of single facets with the source at twice the focal length, with ranges measured on other facets (right).

Limits of the tests: no element efficiency, facet image, arrival time or incidence angle of this section is compared with sim_telarray. The roughness test uses a parallel beam instead of a source at twice the focal length, and the measured relation between roughness and D80 is not reproduced.

## Model import

Compiled obdeect model against the model parameter files, MSTN-02 and MSTN-03 (largest deviation of the two). These are checks of the import; sim_telarray is not involved.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Facet positions, diameters, focal lengths vs mirror list | largest position difference 2e-10 µm | ≤ 1 µm | agrees |
| Total facet area vs mirror list | relative difference 0 | ≤ 1e-9 | agrees |
| Focus offset vs model | difference 2e-12 mm | ≤ 1 mm | agrees |
| Spread of the facet alignment distance (2 cm) | relative difference of σ -0.010 | ± 0.05, Anderson-Darling p ≥ 0.001 | agrees |
| Spread of the random facet focal lengths | relative difference of σ +0.022 | ± 0.05, Anderson-Darling p ≥ 0.001 | agrees |
| Camera pixel positions, size, groups vs layout | largest position difference 3e-10 µm | ≤ 1 µm | agrees |
| Camera field of view and edge radius | difference to documented +0.0005° | ± 0.01°, ± 1 mm | agrees |
| Camera body size | difference 0 cm | exact | agrees |
| Model parameters ignored by the camera import | 0 ignored | 0 | agrees |

## Test reliability

- Self-comparison of sim_telarray gives exactly zero, so it carries no information on random scatter: ray-tracing scans, D80, worst field position; ray-tracing scans, largest D80 within 80 % of the field of view; ray-tracing scans, effective area, worst field position; ray-tracing scans, effective focal length, worst field position; D80 with 84, 86, 88 and 90 facets; Optical time spread (rms); Effective area with cylinder structure; D80 with cylinder structure.
- **Introduced error not detected**: ray-tracing scans, effective focal length, worst field position.

## Source files

- [scan-mst.json](../../cases/optics/scan-mst.json), [optics_scan.py](../../src/obdeect_validation/adapters/optics_scan.py), [explicit-structure.json](../../cases/mst/explicit-structure.json), [import-structure.json](../../cases/mst/import-structure.json), [optics-structure-shadowing.json](../../cases/optics/optics-structure-shadowing.json), [optics-structure-analytic.json](../../cases/optics/optics-structure-analytic.json), [structure_checks.py](../../src/obdeect_validation/adapters/structure_checks.py), [facet-number.json](../../cases/mst/facet-number.json), [time-spread.json](../../cases/mst/time-spread.json), [structure-rods.json](../../cases/mst/structure-rods.json), [optics-chain.json](../../cases/elements/optics-chain.json), [single-facet-2f.json](../../cases/elements/single-facet-2f.json), [optics-analytic-roughness.json](../../cases/mst/optics-analytic-roughness.json), [reflectivity.json](../../cases/mst/reflectivity.json), [arrival-time.json](../../cases/elements/arrival-time.json), [incidence.json](../../cases/mst/incidence.json), [import-mirrors.json](../../cases/elements/import-mirrors.json), [import-camera.json](../../cases/elements/import-camera.json), [import-alignment.json](../../cases/mst/import-alignment.json), [import-random-focal.json](../../cases/mst/import-random-focal.json), [import_checks.py](../../src/obdeect_validation/adapters/import_checks.py)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`
