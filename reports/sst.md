# SST (SSTS-01)

[Index](README.md)

9 FAIL, 8 UNDERPOWERED, 18 PASS, 9 RECORDED, 4 not run (cases).

**Read with these caveats**

- Turn-on and moonlight cases switch off channel-to-channel spreads (gain, QE, threshold, gate).
- SST-IMP-04 / CAM-07: the obdeect camera export has flat modules; sim_telarray inclines them
  (up to 4.5 mm in z).
- SST-CAM-02: the flasher case listed for it does not test pedestals.
- SST-CAM-08 and SST-TRG-02: not run (over the 16 GB job limit with the old code).

## Model import

The compiled obdeect model is compared item by item with the model files and analytic formulas
(`import_checks`): mirrors, pixels, obscurers, focal surface, field of view.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SST-IMP-01 | Primary/secondary/focal-surface polynomials vs model and vs ASTRI description (differences ≤ 1e-4 cm, … | model | `max_sag_difference_secondary_frame_cm` 2.27e-13 (0 ± 0.0001) | PASS SSTS-01 | – | – | `sst.import.surfaces-ssts01` [case](../cases/sst/import-surfaces-ssts01.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| SST-IMP-02 | Primary segments (positions; note typos ID 8 x = −147.8 cm, ID 15 sign) | model | `max_position_error_cm` 0 (0 ± 1e-06) | PASS SSTS-01 | – | – | `sst.import.segments-ssts01` [case](../cases/sst/import-segments-ssts01.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| SST-IMP-03 | Baffle, secondary shadow (offset 23 cm above focal plane), camera body (56 cm, depth 43 cm) | model | `max_length_error_cm` 4.44e-14 (0 ± 1e-09) | PASS SSTS-01 | – | caught | `sst.import.obscurers-ssts01` [case](../cases/sst/import-obscurers-ssts01.json) [code](../src/obdeect_validation/adapters/sst_design.py) |
| SST-IMP-04 | Pixel positions on curved surface, module normals, `pixels_parallel` | model | `max_z_error_um` 4.5e+03 (0 ± 1) | FAIL SSTS-01 | – | – | `sst.import.camera-ssts01` [case](../cases/elements/import-camera.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| SST-IMP-05 | FoV: edge radius 16.636 cm, diameter 8.842°, fully covered 7.845° | model | `fully_covered_error_deg` 0.0884 (0 ± 0.01) | FAIL SSTS-01 | – | caught | `sst.import.fov-covered-ssts01` [case](../cases/sst/import-fov-covered-ssts01.json) [code](../src/obdeect_validation/adapters/sst_design.py) |
| – | sst camera FoV by the simtools edge-pixel rule: obdeect camera model vs simtools (SSTS-01) | model | `fov_obdeect_minus_simtools_deg` 0 (0 ± 0.01) | PASS SSTS-01 | – | – | `sst.import.fov-ssts01` [case](../cases/elements/import-fov.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | sst camera body obscurer vs camera_body_diameter (SSTS-01) | model | `camera_body_diameter_error_cm` 7.11e-15 (0 ± 1e-09) | PASS SSTS-01 | – | – | `sst.import.obscurer-ssts01` [case](../cases/elements/import-obscurer.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | sst camera model: provenance.ignored is empty (SSTS-01) | model | `ignored_count` 0 (0 ± 0) | PASS SSTS-01 | – | – | `sst.import.provenance-ssts01` [case](../cases/elements/import-provenance.json) [code](../src/obdeect_validation/adapters/import_checks.py) |

## Optics

Ray tracing of the same source geometry in both tools. Scans (`optics_scan`): K seed pairs, relative
differences of D80, effective area and focal length per off-axis angle; value = seed mean, error =
spread over seeds; the worst offset decides. Margins: area 0.5 %, D80 2 %, focal length 0.05 %,
centroid 0.002°. Several rows of this block are analytic or model-value checks of obdeect alone.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SST-OPT-01 | PSF D80/R80 vs off-axis | sim_telarray | `psf_d80_rel_worst` -0.000908 ± 0.00028 (0 ± 0.02) | UNDERPOWERED SSTS-01 | ok | caught | `optics.scan-ssts-01-10km` [case](../cases/optics/scan-sst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| SST-OPT-02 | Plate scale, f_eff | sim_telarray | `eff_flen_rel_worst` -6.17e-05 ± 0.000168 (0 ± 0.0005) | UNDERPOWERED SSTS-01 | ok | caught | `optics.scan-ssts-01-10km` [case](../cases/optics/scan-sst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| SST-OPT-03 | Effective area vs off-axis | sim_telarray | `eff_area_rel_worst` -0.000795 ± 0.000289 (0 ± 0.005) | UNDERPOWERED SSTS-01 | ok | caught | `optics.scan-ssts-01-10km` [case](../cases/optics/scan-sst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| SST-OPT-04 | Incidence-angle distributions on M1, M2, filter | model | – | RECORDED SSTS-01 | – | – | `sst.optics.incidence-ssts-01` [case](../cases/sst/incidence-ssts-01.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| SST-OPT-05 | 2-D reflectivity and filter use per photon | analytic | `max_abs_difference` 3.33e-16 (0 ± 0.0001) | PASS; RECORDED | ok | caught | `sst.optics.analytic-table-2d` [case](../cases/sst/optics-analytic-table-2d.json) [code](../src/obdeect_validation/adapters/optics_analytic.py) |
| SST-OPT-06 | Multiple reflections, photons missing M2, direct light | model | – | RECORDED SSTS-01 | – | – | `sst.optics.loss-reasons-ssts-01` [case](../cases/sst/loss-reasons-ssts-01.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| SST-OPT-07 | Secondary-mirror flasher path (SSFS) | lightemission | `radial_worst_difference` 0.008 ± 0.00329 (0 ± 0.005) | UNDERPOWERED | UNDERPOWERED | caught | `cal.flasher.map-ssfs` [case](../cases/cal/flasher-map.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| SST-OPT-08 | Arrival-time spread (SC optics nearly isochronous) | model | – | RECORDED SSTS-01 | – | – | `sst.optics.arrival-time-ssts01` [case](../cases/elements/arrival-time.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| SST-OPT-09 | Segment misalignment (obdeect native segment positions and orientations; sim_telarray cannot) | analytic | – | RECORDED SSTS-01 | – | – | `sst.optics.misalignment-ssts01` [case](../cases/sst/optics-misalignment-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |
| SST-OPT-10 | Octagonal window frame (430 mm) as obscurer at incidence 30–60° (explicit mode) | analytic | – | RECORDED SSTS-01 | – | – | `sst.optics.window-frame-ssts01` [case](../cases/sst/optics-window-frame-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |

## Camera

The same photons are given to the native obdeect camera and to sim_telarray in camera-only mode
(`Bypass_Optics=3`), so differences are electronics, not optics. Compared per event: p.e., charge,
pedestal, peak and trigger times, linearity and gain switching. Margins typically 1 % in charge,
0.1 ns in mean time, 0.5 ADC / 2 % in pedestal mean / RMS.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SST-CAM-01 | Single pe incl. optical cross talk in the spe spectrum | sim_telarray | `spe_charge_bias` 0.0215 ± 0.0018 (0 ± 0.01) | FAIL SSTS-01 | ok | **missed** | `camera.single-pe-ssts01-8.0.0` [case](../cases/camera/single-pe-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| SST-CAM-02 | Pedestal NSB off/on (nominal, ×5, ×20 for moon) | sim_telarray | `pe_bias` 0.00652 ± 0.000289 (0 ± 0.01) | PASS SSTS-01; not run SSTS-01 | ok | caught | `camera.flasher-ssts01-8.0.0` [case](../cases/camera/flasher-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_flasher.py) |
| SST-CAM-03 | Cell saturation `pixel_cells` = 14 400: pe scale exp(−(n−1)/cells) | sim_telarray | – | not run SSTS-01 | – | – | `camera.linearity-ssts01-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| SST-CAM-04 | Saturation of the NSB baseline (negative residual with AC coupling) | sim_telarray | `baseline_tail_diff_adc` 3.85 ± 0.531 (0 ± 0.5) | FAIL SSTS-01 | FAIL | caught | `sst.camera.ac-baseline-ssts01` [case](../cases/sst/camera-ac-baseline-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |
| SST-CAM-05 | Linearity to 65535 / pulse clipping | sim_telarray | `range_charge_bias_worst` -0.00992 ± 0.0016 (0 ± 0.01) | FAIL SSTS-01 | ok | caught | `sst.camera.range-ssts01` [case](../cases/sst/camera-range-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |
| SST-CAM-06 | Timing (jitter 0.1 ns) | sim_telarray | `time_spread_diff_worst_ns` -0.000582 ± 0.000148 (0 ± 0.05) | PASS SSTS-01 | ok | caught | `sst.camera.timing-flasher-ssts01` [case](../cases/sst/camera-timing-flasher-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |
| SST-CAM-07 | Curved-surface pixel assignment | sim_telarray | `pixel_mismatch_fraction` 0.283 (≤ 1e-05) | FAIL SSTS-01 | FAIL | caught | `sst.camera.pixel-assignment-ssts01` [case](../cases/sst/camera-pixel-assignment-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |
| SST-CAM-08 | NSB ×1, ×5, ×20 (moon): pedestal, rate, trigger | sim_telarray | – | not run SSTS-01 | – | – | `sst.camera.moon-ssts01` [case](../cases/sst/camera-moon-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |

## Trigger

Same camera-level method. Turn-on: trigger fraction against light level (margin 0.02) and 50 % point
(1 %). Accidentals: NSB-only events counted against threshold (rate margin 10 %). Topology: trigger
groups compared with the model design.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SST-TRG-01 | Trigger topology vs camera design (4-pixel patches, 2 neighbouring patches) as encoded in model groups | sim_telarray | `topology_unmatched_groups` 0 (0 ± 0) | PASS SSTS-01 | ok | caught | `sst.trg.topology-design-ssts01` [case](../cases/sst/trg-topology-design-ssts01.json) [code](../src/obdeect_validation/adapters/sst_design.py) |
| SST-TRG-02 | Turn-on curve | sim_telarray | – | not run SSTS-01 | – | – | `sst.trg.turnon-image-ssts01` [case](../cases/sst/trg-turnon-image-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |
| SST-TRG-03 | NSB bias curve, nominal and ×5, ×20 | sim_telarray | `bias_worst_ratio_minus_1_x1` 0.375 ± 0.369 (0 ± 0.1) | UNDERPOWERED SSTS-01 | UNDERPOWERED | caught | `sst.trg.bias-curve-ssts01` [case](../cases/sst/sst.trg.bias-curve-ssts01.json) [code](../src/obdeect_validation/adapters/trigger_bias_run.py) |
| SST-TRG-04 | Trigger time | sim_telarray | `trigger_time_diff_ns` 0.0787 ± 0.00251 (0 ± 0.1) | PASS SSTS-01 | ok | caught | `camera.timing-ssts01-8.0.0` [case](../cases/camera/timing-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_timing.py) |
| – | SSTS-01 (dual mirror) trigger turn-on, native vs sim_telarray, 2000 events per intensity (model 8.0.0) | sim_telarray | `trigger_fraction_diff_worst` 0.0105 ± 0.012 (0 ± 0.02) | UNDERPOWERED SSTS-01 | UNDERPOWERED | caught | `camera.trigger-ssts01-8.0.0` [case](../cases/camera/trigger-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_trigger.py) |
| – | SSTS-01 trigger topology: camera model groups vs sim_telarray camera file (model 8.0.0) | sim_telarray | `topology_unmatched_groups` 0 (0 ± 0) | PASS SSTS-01 | ok | caught | `camera.trigger-topology-ssts01-8.0.0` [case](../cases/camera/trigger-topology-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_topology.py) |

## Shower chain

Both chains read the same CORSIKA file; differences are paired per telescope event, errors are
clustered per event. Chains: direct sim_telarray against obdeect optics followed by the sim_telarray
camera. Quantities: p.e., Hillas parameters, time gradient, trigger and multiplicity (margin 1 %).

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SST-SHW-01 | SST-SHW-01 SSTS-01 (model 8.0.0), South 20 deg: obdeect optics chain vs direct sim_telarray | sim_telarray | `chain_pe_bias` -0.00719 ± 0.00292 (0 ± 0.01) | UNDERPOWERED SSTS-01 | UNDERPOWERED | caught | `chain.optics-bypass1-ssts01-8.0.0` [case](../cases/chain/optics-bypass1.json) [code](../src/obdeect_validation/adapters/chain_optics.py) |

## Requirements

Instrument-team observables (mirror area, θ80, time spread, intensity and time resolution, UV
fraction), computed with the same analysis on both tools.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SST-REQ-01 | Geometric effective area map over the FoV (no reflectivity, no PDE) | sim_telarray | `area_rel_worst` 0.00193 ± 0.000958 (0 ± 0.005) | PASS SSTS-01 | ok | caught | `sst.req.area-map-ssts01` [case](../cases/sst/req-area-map-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |
| SST-REQ-02 | Fraction of Cherenkov light detected (300–550 nm) | model | – | RECORDED SSTS-01 | – | – | `sst.req.detected-ssts-01` [case](../cases/sst/detected-ssts-01.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| SST-REQ-03 | Trigger: image amplitude at 50 % efficiency | sim_telarray | – | not run SSTS-01 | – | – | `sst.trg.turnon-image-ssts01` [case](../cases/sst/trg-turnon-image-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |
| SST-REQ-04 | Intensity resolution (B-TEL-1010) to 4000 photons, NSB 40 and 750 MHz | sim_telarray | `charge_bias_worst` 0.00993 ± 0.000494 (0 ± 0.01) | FAIL SSTS-01 | ok | caught | `sst.req.intensity-resolution-ssts01` [case](../cases/sst/req-intensity-resolution-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |
| SST-REQ-05 | Time resolution (B-TEL-1030, 5 pe, 0.125 pe/ns) and pixel timing (B-TEL-1380) | sim_telarray | `time_spread_rel_worst` 0.09 ± 0.00498 (0 ± 0.03) | FAIL SSTS-01 | ok | caught | `sst.req.time-resolution-ssts01` [case](../cases/sst/req-time-resolution-ssts01.json) [code](../src/obdeect_validation/adapters/sst_camera.py) |
| SST-REQ-06 | UV fraction of muon images below 290 nm (B-TEL-0095) | sim_telarray | `uv_fraction_diff` -0.00105 ± 0.000407 (0 ± 0.005) | PASS SSTS-01 | ok | caught | `sst.req.uv-fraction-ssts01` [case](../cases/sst/req-uv-fraction-ssts01.json) [code](../src/obdeect_validation/adapters/sst_bookkeeping.py) |
| SST-REQ-08 | PSF D68/D80 around centroid and around optimised centre | model | – | RECORDED SSTS-01 | – | – | `sst.req.d68-ssts-01` [case](../cases/sst/d68-ssts-01.json) [code](../src/obdeect_validation/adapters/optics_details.py) |

## Diagnostics

Stage-by-stage checks used to localise SST differences.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SST-DBG-01 | Rerun `chain.optics-bypass1-ssts` with ≥ 3000 showers; report bias with G-EQ | sim_telarray | `hillas_length_rel` 0.0284 ± 0.00708 (0 ± 0.01) | FAIL SSTS-01; UNDERPOWERED SSTS-01 | UNDERPOWERED | caught | `sst.shw.hillas-ssts01-gamma20-8.0.0` [case](../cases/sst/hillas-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_chain_params.py) |
| SST-DBG-02 | Split the chain: optics only (photons at focal surface, pe-free comparison of detected photons with … | sim_telarray | `centroid_deg` -0.000581 ± 0.000469 (0 ± 0.002) | PASS SSTS-01 | ok | caught | `sst.dbg.optics-shower-directions-ssts01` [case](../cases/sst/dbg-optics-shower-directions-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |
| SST-DBG-03 | Check factor book-keeping under Bypass_Optics=2: `telescope_transmission` (sim_telarray forces t0 = 1 under … | sim_telarray | `filter_response_ratio_minus_one` 0.0032 ± 0.0017 (0 ± 0.01) | PASS SSTS-01 | ok | caught | `sst.dbg.bookkeeping-ssts01` [case](../cases/sst/dbg-bookkeeping-ssts01.json) [code](../src/obdeect_validation/adapters/sst_bookkeeping.py) |
| SST-DBG-04 | Same comparison with a flat-field and a point source (no shower) at 0, 2, 4° off axis | sim_telarray | `area_rel_worst` -0.00161 ± 0.000931 (0 ± 0.005) | PASS SSTS-01 | ok | caught | `sst.dbg.optics-point-flat-ssts01` [case](../cases/sst/dbg-optics-point-flat-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |
| SST-DBG-05 | **Leading hypothesis** (ROBAST Prod6 slides): production sim_telarray traces no camera-body shadow between … | sim_telarray | `area_rel_worst` 0.00142 ± 0.000897 (0 ± 0.005) | PASS SSTS-01 | ok | caught | `sst.dbg.obscurers-ssts01` [case](../cases/sst/dbg-obscurers-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |
| SST-DBG-06 | Also compare with a sim_telarray build with `RAYTRACING_CAMERA_FRONT_AFTER_PRIMARY` enabled (special … | sim_telarray | – | RECORDED SSTS-01 | – | – | `sst.dbg.camera-front-ssts01` [case](../cases/sst/dbg-camera-front-ssts01.json) [code](../src/obdeect_validation/adapters/sst_optics.py) |
