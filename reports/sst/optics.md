# SST optics and model import

SSTS-01, simulation models 8.0.0: dual-mirror optics, curved focal surface. Reference: sim_telarray ray tracing unless stated.

## Summary

| Plan | Test | Result | Reference self-test | Sensitivity test |
|---|---|---|---|---|
| IMP-01 | Surface polynomials | agrees | none | none |
| IMP-02 | Primary segment positions | agrees | none | none |
| IMP-03 | Baffle, shadow plate, camera body | agrees | none | detected |
| IMP-04 | Pixel positions on the curved surface | **differs** | none | none |
| IMP-05 | Field of view fully covered | **differs** | none | detected |
| OPT-01/02/03 | PSF, focal length, area; source at infinity | inconclusive (statistics) | passed | detected |
| OPT-01/02/03 | The same; source at 10 km | inconclusive (statistics) | passed | detected |
| REQ-01 | Geometric area across the field | agrees | passed | detected |
| DBG-02 | Ray tracing, shower photon directions | agrees | passed | detected |
| DBG-04 | Ray tracing, point sources and flat field | agrees | passed | detected |
| DBG-05 | Equivalent obscurers | agrees | passed | detected |
| DBG-06 | Camera-front shadow | reported, no limit | none | none |
| OPT-10 | Window frame | reported, no limit | none | none |
| OPT-05 | 2-D table lookup | agrees | passed | detected |
| OPT-05 | Reflectivity envelope | reported, no limit | none | none |
| — | Transmission against off-axis angle | agrees | passed | detected |
| REQ-06 | UV fraction of muon images | agrees | passed | detected |
| REQ-02 | Detected light fraction | reported, no limit | none | none |
| REQ-08 | D68 and D80 definitions | reported, no limit | none | none |
| OPT-04 | Incidence angles | reported, no limit | none | none |
| OPT-06 | Photon loss reasons | reported, no limit | none | none |
| OPT-07 | Secondary-mirror flasher, camera entrance (SSTS-12) | agrees | passed | detected |
| OPT-08 | Arrival-time spread | reported, no limit | none | none |
| OPT-09 | Segment misalignment | reported, no limit | none | none |

## Model import

The obdeect model and camera export are compared with the model parameter files (no sim_telarray run involved).

| Quantity | Result | Reference or remark |
|---|---|---|
| Primary, secondary, focal-surface polynomials: largest height difference | 2.3e-13 cm | ≤ 1e-4 cm; secondary after the importer's frame rotation |
| Primary segments matched / largest position error | 18 of 18 / 0.0e+00 cm | segment 8 x = 0.0 cm, segment 15 (x, y) = (85.2, -147.6) cm (IDs with reported document typos) |
| Obscurers vs model parameters: missing / largest length error | 0 / 4.4e-14 cm | model vs design documents: camera body 57 / 56.0 cm, depth 50 / 43.0 cm, baffle z1 294.8 / 303.1 cm |
| Field-of-view diameter (edge pixels) | 8.8415° | document 8.842°; accepted ±0.01° |
| Field of view fully covered by pixels | 7.933° | document 7.845°: **differs by +0.088°** (accepted ±0.01°) |
| Camera parameters ignored by the export | 0 of 83 |  |
| Pixel positions (x, y) / module normals: largest error | 1.8e-11 µm / 0.0e+00 | 2048 pixels |
| Pixel height on the curved focal surface: largest error | **4.50 mm** | see figure |

![pixel heights of the camera modules](figures/optics-module-tilt.png)

**Finding:** the obdeect camera export has flat modules. All pixels of a module have the same height (largest spread 0.00 mm), while the sim_telarray placement rule inclines each module along the focal surface (spread up to 8.99 mm). Module normals are exported correctly. Largest height error: 4.50 mm. The rule is that of sim_telarray (`sim_imaging.c`, `camera_setup_inclined_pixels`), applied to the layout and focal-surface parameters; heights were not read back from a sim_telarray run.

## PSF, effective area and focal length

Ray-tracing scan to 5° off axis in x, y and diagonal directions, 5 seeds, both tools analysed by simtools. The camera field ends at 4.4°.

Effective focal length at 5° ranges from 2.056 to 2.238 m between directions, in both tools (diagonals differ most); the figure shows the mean.

![PSF D80 against off-axis angle](figures/optics-d80.png)

![effective area against off-axis angle](figures/optics-area.png)

![effective focal length against off-axis angle](figures/optics-flen.png)

Source at infinity. Upper panels: mean over the directions at each angle (band: their scatter; not drawn for the focal length). Lower panels: difference at every field position (bars: seed scatter).

Largest difference obdeect − sim_telarray (accepted range):

| Source distance | PSF D80 | Effective area | Focal length |
|---|---|---|---|
| infinity | +0.11 % at 3.75° (±2 %) | -0.08 % at 4.75° (±0.5 %) | -0.007 % at 0.25° (±0.05 %) |
| 10 km | -0.09 % at 3.25° (±2 %) | -0.08 % at 4.75° (±0.5 %) | -0.006 % at 0.25° (±0.05 %) |

- Focal length: the result is inconclusive because the statistical error of the worst position (0.017 %) exceeds a quarter of the accepted range; the difference there is -0.007 %. D80 and effective area agree.
- Both tools differ from the model focal length by -0.11 % (sim_telarray) and -0.11 % (obdeect). Cause not investigated.
- Prototype measurement R80 = 0.090 ± 0.004° is shown as 2×R80; the simulated quantity is D80, which is not exactly 2×R80.
- The sensitivity test scales the obdeect area and D80 results; it checks the comparison, not the ray tracing.

## Geometric effective area across the field

Point sources on the axis and at five radii in x, y and diagonal directions; area without reflectivity, transmission or detection efficiency.

![geometric area against off-axis angle](figures/optics-area-map.png)

- Smallest area over the field: 6.88 m² (sim_telarray), 6.88 m² (obdeect); requirement > 5 m².
- Largest difference +0.19 % ± 0.10 % (accepted ±0.5 %).
- On-axis effective area of the ray-tracing scan: 7.49 m²; the plan quotes 7.913 m² from design documents. The two definitions were not reconciled.
- Comparison with the ROBAST area map: not done (map not available as data).

## Ray-tracing cross-checks

Identical photon sampling in both tools, no camera: point sources, flat field, sim_telarray-equivalent obscurers, and photon directions of a CORSIKA gamma-ray file.

![differences of the ray-tracing cross-checks](figures/optics-crosschecks.png)

Points: obdeect − sim_telarray with 90 % interval; green: accepted range; orange squares: interval reaches beyond the range.

Size of the obscurers between the two mirrors in obdeect (camera back and side wall, baffle): -0.18 % of the area on axis, up to -5.3 % at 2° or 4°. Explicit structure (masts, full geometry) was not tested: the model has none.

Secondary-mirror flasher (10 events): p.e. ratio obdeect/sim_telarray 0.9991 ± 0.0007, pixel image χ²/ndf 1.04. Its self-test and sensitivity test act on the result numbers only. Emission and beam tests: calibration report.

## Shadows absent from the reference configuration

Two effects neither compared configuration includes, quantified separately (no limits): the camera-front shadow (sim_telarray rebuilt with it enabled) and the camera window frame (obdeect only; frame height above the focal surface is not in the model).

![area change by camera front and window frame](figures/optics-shadows.png)

- Camera front: up to -2.7 % of the geometric area.
- Window frame at the field edge: 11 to 32 % loss for the three assumed heights (on axis at most 0.5 %).

## Spectral and angular response

Mirror reflectivity and camera filter are tables in wavelength and incidence angle.

![transmission, detected fraction, reflectivity envelope](figures/optics-spectral.png)

- Transmission against off-axis angle: obdeect equals the sim_telarray formula (largest difference 0.0e+00; the formula is re-implemented in the test, the compiled kernel is not called).
- Right panel: size of the known sim_telarray error in the upper envelope of the 2-D reflectivity table. An envelope below the table (negative values) is wrong. The validation plan requires a reference build with the fix; the run output was not checked for it.
- 2-D table lookup (reflectivity, filter) against bilinear interpolation: largest difference 3.3e-16. The per-photon C++ lookup is not exercised.
- Muon images, fraction of p.e. from below 290 nm (requirement < 5 %): 3.97 % sim_telarray, 3.86 % obdeect, difference -0.11 ± 0.04 points (accepted ±0.5).

## Quantities without a comparison

| Quantity | Value | Remark |
|---|---|---|
| Incidence angle on the focal surface, mean / RMS | 46.5° / 9.6° | document filter mean 44° (plan asks ±1°; difference +2.5°) |
| Mean incidence angle on primary / secondary | 10.3° / 33.0° | distributions not compared with sim_telarray |
| Arrival-time RMS, point source 0–2° off axis | ≤ 6 ps | obdeect only |
| Photons on the sampled disc: detected / miss primary / blocked | 38.3 / 42.2 / 19.4 % | obdeect only, on axis |
| D68 at 0°: around centroid / optimised centre | 0.1574° / 0.1571° | obdeect only |
| D68 at 2°: around centroid / optimised centre | 0.1289° / 0.1288° | obdeect only |

## Primary segment misalignment

obdeect tilts the 18 primary segments individually (not available in sim_telarray). D80 is compared with a small-angle estimate; one random tilt realisation.

![D80 against segment tilt](figures/optics-misalignment.png)

obdeect and estimate agree within 1.5 %. The model's single Gaussian scatter angle gives the D80 of a segment tilt of 0.0139° standard deviation.

## Source files

| Test | Definition | Analysis code | Run directory name |
|---|---|---|---|
| Import | [import-surfaces-ssts01.json](../../cases/sst/import-surfaces-ssts01.json) | [import_checks.py](../../src/obdeect_validation/adapters/import_checks.py) | `sst.import.surfaces-ssts01`, `sst.import.segments-ssts01`, `sst.import.camera-ssts01` |
| Obscurers, field of view | [import-obscurers-ssts01.json](../../cases/sst/import-obscurers-ssts01.json) | [sst_design.py](../../src/obdeect_validation/adapters/sst_design.py) | `sst.import.obscurers-ssts01`, `sst.import.fov-covered-ssts01` |
| Scans | [scan-sst.json](../../cases/optics/scan-sst.json) | [optics_scan.py](../../src/obdeect_validation/adapters/optics_scan.py) | `optics.scan-ssts-01-inf`, `optics.scan-ssts-01-10km` |
| Area, cross-checks, shadows | [req-area-map-ssts01.json](../../cases/sst/req-area-map-ssts01.json) | [sst_optics.py](../../src/obdeect_validation/adapters/sst_optics.py) | `sst.req.area-map-ssts01`, `sst.dbg.optics-point-flat-ssts01`, `sst.dbg.obscurers-ssts01`, `sst.dbg.camera-front-ssts01` |
| Spectral, recorded values | [optics-analytic-envelope.json](../../cases/sst/optics-analytic-envelope.json) | [optics_details.py](../../src/obdeect_validation/adapters/optics_details.py) | `sst.optics.incidence-ssts-01`, `sst.req.detected-ssts-01` |

Run output: `/lustre/fs24/group/cta/users/maierg/tmp/full14-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full14-dev` (a later run replaces an earlier one per test).
