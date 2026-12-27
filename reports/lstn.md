# LST (LSTN-01; LSTN-02 and LSTS-01 named where different)

[Index](README.md)

23 FAIL, 16 UNDERPOWERED, 71 PASS, 10 RECORDED, 1 not run (cases).

**Read with these caveats**

- Turn-on of one trigger group: LED at 600 nm with 36–86 photons per pixel (plan: 1–30 p.e.);
  pixel-to-pixel variations switched off in both tools.
- Muon camera case: `qe_variation` and `gain_variation` set to 0 in both tools.

## Model import

The compiled obdeect model is compared item by item with the model files and analytic formulas
(`import_checks`): mirrors, pixels, obscurers, focal surface, field of view.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| LST-IMP-01 | Mirror positions, shapes, focal lengths equal the `mirror_list` file | model | `mirrors_model` 198 (198 ± 0) | PASS LSTN-01, LSTN-02, LSTN-03, LSTN-04, LSTS-01 | – | – | `lst.import.mirrors-lstn01` [case](../cases/elements/import-mirrors.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| LST-IMP-02 | Projected mirror area | measurement | `projected_area_m2` 387 (388 ± 3.88) | PASS LSTN-01 | ok | caught | `lst.import.area-projected-lstn01` [case](../cases/lst/import-area-projected.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| LST-IMP-03 | Focus offset | analytic | `analytic_minus_model_mm` -0.0139 (0 ± 1) | PASS LSTN-01, LSTN-02, LSTN-03, LSTN-04, LSTS-01 | ok | caught | `lst.import.focus-analytic-lstn01` [case](../cases/lst/import-focus-analytic.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| LST-IMP-04 | Camera body obscurer | model | `camera_body_diameter_error_cm` 0 (0 ± 1e-09) | PASS LSTN-01, LSTN-02, LSTN-03, LSTN-04, LSTS-01 | – | – | `lst.import.obscurer-lstn01` [case](../cases/elements/import-obscurer.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| LST-IMP-05 | Pixel layout | model | `max_position_error_um` 2.84e-10 (0 ± 1) | PASS LSTN-01, LSTN-02, LSTN-03, LSTN-04, LSTS-01 | – | – | `lst.import.camera-lstn01` [case](../cases/elements/import-camera.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| LST-IMP-06 | Camera model export completeness | model | `ignored_count` 0 (0 ± 0) | PASS LSTN-01, LSTN-02, LSTN-03, LSTN-04, LSTS-01 | – | – | `lst.import.provenance-lstn01` [case](../cases/elements/import-provenance.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | lst hexagon sum of facet areas vs mirror_list (LSTN-02) | model | `hexagon_area_rel_error` 0 (0 ± 1e-09) | PASS LSTN-02, LSTN-03, LSTN-04, LSTS-01 | – | – | `lst.import.area-lstn02` [case](../cases/elements/import-area.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | lst camera FoV by the simtools edge-pixel rule: obdeect camera model vs simtools (LSTN-02) | model | `fov_obdeect_minus_simtools_deg` 0 (0 ± 0.01) | PASS LSTN-02, LSTN-03, LSTN-04, LSTS-01 | – | – | `lst.import.fov-lstn02` [case](../cases/elements/import-fov.json) [code](../src/obdeect_validation/adapters/import_checks.py) |

## Optics

Ray tracing of the same source geometry in both tools. Scans (`optics_scan`): K seed pairs, relative
differences of D80, effective area and focal length per off-axis angle; value = seed mean, error =
spread over seeds; the worst offset decides. Margins: area 0.5 %, D80 2 %, focal length 0.05 %,
centroid 0.002°. Several rows of this block are analytic or model-value checks of obdeect alone.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| LST-OPT-01 | PSF vs off-axis | sim_telarray | `psf_d80_rel_worst` 0.016 ± 0.00106 (0 ± 0.02) | FAIL LSTN-01, LSTN-02, LSTS-01 | FAIL | caught | `optics.scan-lstn-01-10km` [case](../cases/optics/scan-lst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| LST-OPT-02 | PSF centroid / plate scale | sim_telarray | `eff_flen_rel_worst` -0.000643 ± 1.88e-05 (0 ± 0.0005) | FAIL LSTN-01, LSTN-02, LSTS-01 | FAIL | caught | `optics.scan-lstn-01-10km` [case](../cases/optics/scan-lst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| LST-OPT-03 | Effective optical area vs off-axis | sim_telarray | `area_offaxis_change_obd_m2` 2.02 (≤ 1) | FAIL LSTN-01, LSTN-02, LSTS-01 | FAIL | caught | `optics.scan-lstn-01-10km` [case](../cases/optics/scan-lst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| LST-OPT-04 | Cumulative PSF on axis vs LST-1 measurement | model | – | RECORDED LSTN-01 | – | – | `lst.optics.psf-cumulative-lstn-01` [case](../cases/lst/psf-cumulative-lstn-01.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| LST-OPT-05 | Single-mirror PSF (2f setup) | model | – | RECORDED LSTN-01, LSTN-02, LSTS-01 | – | – | `lst.optics.single-facet-2f-lstn01` [case](../cases/elements/single-facet-2f.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| LST-OPT-06 | Zenith dependence of alignment | analytic | `draw_rms_relative_error` 0.000607 (0 ± 0.02) | PASS | ok | caught | `optics.analytic-alignment-LSTN-design` [case](../cases/elements/optics-analytic-alignment.json) [code](../src/obdeect_validation/adapters/optics_analytic.py) |
| LST-OPT-07 | Wavelength transmission chain | analytic | `response_vs_table_max_abs_rel` 4.44e-16 (0 ± 0.005) | PASS LSTN-01, LSTN-02, LSTS-01 | ok | caught | `lst.optics.chain-lstn01` [case](../cases/elements/optics-chain.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| LST-OPT-08 | Photon arrival-time spread (parabolic dish isochronous) | model | – | RECORDED LSTN-01, LSTN-02, LSTS-01 | – | – | `lst.optics.arrival-time-lstn01` [case](../cases/elements/arrival-time.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| LST-OPT-09 | Camera window (obdeect only feature) | lightemission | `pe_ratio` 1 ± 0.000447 (1 ± 0.01) | PASS | ok | caught | `sources.simtools-flasher-chain-traced-window-lsfn` [case](../cases/sources/simtools-flasher-chain.json) [code](../src/obdeect_validation/adapters/simtools_flasher_chain.py) |
| LST-OPT-10 | Incidence-angle distribution on the focal plane | analytic | `focal_inc_mean_deg` 15.9 (16 ± 0.5) | PASS LSTN-01 | ok | caught | `lst.optics.incidence-lstn-01` [case](../cases/lst/incidence-lstn-01.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| LST-OPT-11 | `telescope_transmission` function T(θ) (MST-optics.pdf formula) implemented identically, incl. p5 and … | analytic | `max_abs_difference` 0 (0 ± 1e-06) | PASS | ok | caught | `optics.analytic-transmission-MSTx-FlashCam` [case](../cases/elements/optics-analytic-transmission.json) [code](../src/obdeect_validation/adapters/optics_analytic.py) |

## Camera

The same photons are given to the native obdeect camera and to sim_telarray in camera-only mode
(`Bypass_Optics=3`), so differences are electronics, not optics. Compared per event: p.e., charge,
pedestal, peak and trigger times, linearity and gain switching. Margins typically 1 % in charge,
0.1 ns in mean time, 0.5 ADC / 2 % in pedestal mean / RMS.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| LST-CAM-01 | Single pe response | sim_telarray | `spe_charge_bias` 0.00942 ± 0.00135 (0 ± 0.01) | FAIL LSTN-01, LSTN-02, LSTS-01 | ok | **missed** | `camera.single-pe-lstn01-8.0.0` [case](../cases/camera/single-pe-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| LST-CAM-02 | Pedestal NSB off | sim_telarray | `pedestal_nsb1_rms_ratio_minus_one` 0.000284 ± 0.00541 (0 ± 0.02) | UNDERPOWERED LSTN-01 | ok | caught | `camera.pedestal-nsb-lstn01-7.0.0` [case](../cases/camera/pedestal-nsb-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| LST-CAM-03 | Pedestal NSB on | sim_telarray | `pedestal_nsb1_rms_ratio_minus_one` 0.000284 ± 0.00541 (0 ± 0.02) | UNDERPOWERED LSTN-01; PASS LSTN-01, LSTN-02; not run LSTS-01 | ok | caught | `camera.pedestal-nsb-lstn01-7.0.0` [case](../cases/camera/pedestal-nsb-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| LST-CAM-04 | Flat-field linearity | sim_telarray | `lin_resolution_rel_worst` -0.531 ± 0.019 (0 ± 0.03) | FAIL LSTN-01, LSTN-02, LSTS-01; PASS LSTN-01, LSTN-02, LSTS-01 | ok | caught | `camera.linearity-lstn01-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| LST-CAM-05 | Pixel-to-pixel variation | sim_telarray | `pixel_spread_rel_diff` -0.049 ± 0.00999 (0 ± 0.05) | FAIL LSTS-01; PASS LSTN-01, LSTN-02 | ok | caught | `camera.pixel-flat-lsts01-8.0.0` [case](../cases/camera/pixel-flat-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| LST-CAM-06 | Timing | sim_telarray | `lin_resolution_rel_worst` -0.531 ± 0.019 (0 ± 0.03) | FAIL LSTN-01, LSTN-02, LSTS-01; PASS LSTN-01, LSTN-02, LSTS-01 | ok | caught | `camera.linearity-lstn01-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| LST-CAM-07 | QE groups | sim_telarray | `qe_ratio_native_minus_plan` 0.000811 (0 ± 0.003) | PASS LSTN-01, LSTN-02, LSTS-01 | ok | caught | `lst.cam.qe-groups-lstn01-8.0.0` [case](../cases/camera/qe-groups-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_pixel_tests.py) |
| LST-CAM-08 | Light-guide angle acceptance | sim_telarray | `angle_response_diff_worst` 0.00636 ± 0.000633 (0 ± 0.005) | FAIL LSTN-01, LSTN-02, LSTS-01 | ok | caught | `lst.cam.light-guide-angle-lstn01-8.0.0` [case](../cases/camera/light-guide-angle-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_pixel_tests.py) |
| LST-CAM-09 | Afterpulse tail: fraction of NSB pulses ≥ 4 pe in pedestal events | sim_telarray | `ac_residual_native_nsb10_adc` 0.282 (0 ± 0.5) | PASS LSTN-01, LSTN-02; not run LSTS-01 | ok | caught | `camera.pedestal-nsb-lstn01-8.0.0` [case](../cases/camera/pedestal-nsb-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |

## Trigger

Same camera-level method. Turn-on: trigger fraction against light level (margin 0.02) and 50 % point
(1 %). Accidentals: NSB-only events counted against threshold (rate margin 10 %). Topology: trigger
groups compared with the model design.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| LST-TRG-01 | Turn-on curve | sim_telarray | `trigger_fraction_diff_worst` 0.0125 ± 0.00496 (0 ± 0.02) | FAIL LSTN-01, LSTS-01; PASS LSTN-02 | UNDERPOWERED | caught | `lst.trg.turnon-group-lstn01-8.0.0` [case](../cases/camera/turnon-group-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_group_turnon.py) |
| LST-TRG-02 | NSB bias curve | sim_telarray | `bias_worst_ratio_minus_1_x1` -0.16 ± 0.249 (0 ± 0.1) | UNDERPOWERED LSTN-01 | UNDERPOWERED | caught | `lst.trg.bias-curve-lstn01` [case](../cases/lst/trg-bias-curve-lstn01.json) [code](../src/obdeect_validation/adapters/trigger_bias_run.py) |
| LST-TRG-03 | Analog sum clipping/shaping and cluster topology (21-pixel overlapping clusters) | independent | `kernel_mismatches` 0 (0 ± 0) | PASS | ok | caught | `lst.trg.analog-sum-kernel` [case](../cases/camera/trigger-kernels.json) [code](../src/obdeect_validation/adapters/trigger_kernels.py) |
| LST-TRG-04 | Trigger time | sim_telarray | `trigger_time_diff_ns` -0.051 ± 0.0135 (0 ± 0.1) | PASS LSTN-01, LSTN-02, LSTS-01 | ok | caught | `camera.timing-lstn01-8.0.0` [case](../cases/camera/timing-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_timing.py) |
| LST-TRG-05 | Current limit / disabled pixels | model | `disabled_star_x1` 0 (0 ± 0) | PASS | – | – | `lst.trg.current-limit` [case](../cases/lst/lst.trg.current-limit.json) [code](../src/obdeect_validation/adapters/trigger_current_limit.py) |
| – | LSTN-01 trigger turn-on, native vs sim_telarray, 2000 events per intensity (model 8.0.0) | sim_telarray | `trigger_fraction_diff_worst` 0.06 ± 0.0467 (0 ± 0.02) | UNDERPOWERED LSTN-01, LSTN-02, LSTS-01 | FAIL | caught | `camera.trigger-lstn01-7.0.0` [case](../cases/camera/trigger-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_trigger.py) |
| – | LSTN-01 trigger topology: camera model groups vs sim_telarray camera file (model 8.0.0) | sim_telarray | `topology_unmatched_groups` 0 (0 ± 0) | PASS LSTN-01, LSTN-02, LSTS-01 | ok | caught | `camera.trigger-topology-lstn01-8.0.0` [case](../cases/camera/trigger-topology-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_topology.py) |

## Shower chain

Both chains read the same CORSIKA file; differences are paired per telescope event, errors are
clustered per event. Chains: direct sim_telarray against obdeect optics followed by the sim_telarray
camera. Quantities: p.e., Hillas parameters, time gradient, trigger and multiplicity (margin 1 %).

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| LST-SHW-01 | Stage substitution: obdeect atmosphere only / +optics / +camera | sim_telarray | `hillas_width_rel` 0.0338 ± 0.00987 (0 ± 0.01) | FAIL LSTN-01; UNDERPOWERED LSTN-01; PASS LSTN-01 | FAIL | caught | `lst.shw.hillas-lstn01-gamma20-8.0.0` [case](../cases/lst/hillas-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_chain_params.py) |
| LST-SHW-02 | Hillas parameters | sim_telarray | `hillas_width_rel` 0.0338 ± 0.00987 (0 ± 0.01) | FAIL LSTN-01, LSTS-01; UNDERPOWERED LSTN-01, LSTN-02, LSTS-01 | FAIL | caught | `lst.shw.hillas-lstn01-gamma20-8.0.0` [case](../cases/lst/hillas-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_chain_params.py) |
| LST-SHW-03 | Trigger and telescope multiplicity | sim_telarray | `multiplicity_2plus_diff` 0.0016 ± 0.00217 (0 ± 0.02) | PASS | ok | caught | `lst.shw.array-trigger-lstn-8.0.0` [case](../cases/lst/array-trigger-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_array_trigger.py) |
| LST-SHW-04 | Saturation, gain switching | sim_telarray | `saturated_charge_rel` -6.03e-05 ± 0.00383 (0 ± 0.01) | UNDERPOWERED LSTN-01 | UNDERPOWERED | caught | `lst.shw.saturation-lstn01-8.0.0` [case](../cases/lst/saturation-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_chain_params.py) |
| LST-SHW-05 | Off-axis images | sim_telarray | `hillas_width_rel` 0.0357 ± 0.0116 (0 ± 0.01) | FAIL LSTN-01 | UNDERPOWERED | caught | `lst.shw.offaxis-lstn01-diffuse-8.0.0` [case](../cases/lst/hillas-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_chain_params.py) |
| LST-SHW-06 | Muon rings | sim_telarray | `ring_arc_pe_rel_worst` -0.0179 ± 0.00249 (0 ± 0.01) | FAIL LSTN-01; PASS | ok | caught | `lst.shw.muon-ring-camera-lstn01-8.0.0` [case](../cases/lst/muon-ring-camera-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_muon_ring.py) |

## Requirements

Instrument-team observables (mirror area, θ80, time spread, intensity and time resolution, UV
fraction), computed with the same analysis on both tools.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| LST-REQ-01 | Total efficiency 300–550 nm (A-PERF-2025 definition: detected signal over incident Cherenkov photons) … | model | – | RECORDED LSTN-01, LSTN-02, LSTS-01 | – | – | `lst.req.efficiency-lstn01` [case](../cases/elements/efficiency.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| LST-REQ-02 | Camera FoV (CTA-GLOS-195 definition) | model | `fov_obdeect_minus_documented_deg` 0.00031 (0 ± 0.01) | PASS LSTN-01 | – | – | `lst.import.fov-lstn01` [case](../cases/elements/import-fov.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| LST-REQ-03 | Effective focal length from obdeect PSF centroids | sim_telarray | `psf_d80_rel_worst` 0.016 ± 0.00106 (0 ± 0.02) | FAIL LSTN-01, LSTN-02, LSTS-01 | FAIL | caught | `optics.scan-lstn-01-10km` [case](../cases/optics/scan-lst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| LST-REQ-05 | Time resolution (B-TEL-1030 method) and pixel timing (B-TEL-1380) | sim_telarray | `lin_resolution_rel_worst` -0.531 ± 0.019 (0 ± 0.03) | FAIL LSTN-01, LSTN-02, LSTS-01 | ok | caught | `camera.linearity-lstn01-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |

## Diagnostics

Stage-by-stage checks used to localise SST differences.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| LST-CAL-01 | CaliBox stimulus (see calibration-devices.md): pe uniformity across camera | measurement | `uniformity_rms_over_mean_2p5deg` 0.00717 (≤ 0.02) | PASS | ok | caught | `cal.flasher.uniformity-lsfn` [case](../cases/cal/flasher-uniformity-lsfn.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| – | README §2a: atmosphere table A vs B differential response of the obdeect-to-sim_telarray bias (LSTN-01, … | sim_telarray | `differential_value` -0.0029 ± 0.00382 (0 ± 0.002) | UNDERPOWERED LSTN-01 | UNDERPOWERED | caught | `lst.shw.differential-atmosphere-lstn01-8.0.0` [case](../cases/lst/differential-atmosphere-lstn01-8.0.0.json) [code](../src/obdeect_validation/adapters/shower_differential.py) |
