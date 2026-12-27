# MST with FlashCam (MSTS)

[Index](README.md)

3 ERROR, 6 FAIL, 4 UNDERPOWERED, 32 PASS, 7 RECORDED, 1 not run (cases).

**Read with these caveats**

- Group turn-on: pixel-to-pixel variations switched off in both tools.
- No measured FlashCam turn-on data: FC-TRG-06/09 record only.
- MST-OPT-07 facet sets (84–90) were constructed for this test.
- MST-OPT-11: explicit structure without the 110 polyhedra.

## Model import

The compiled obdeect model is compared item by item with the model files and analytic formulas
(`import_checks`): mirrors, pixels, obscurers, focal surface, field of view.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| MST-IMP-01 | 86 facet positions on the 19.2 m sphere; z positions vs FEM list at 90° elevation (Appendix Fig. 1) | model | `max_focal_length_error_um` 2.27e-09 (0 ± 1) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.mirrors-msts02` [case](../cases/elements/import-mirrors.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| MST-IMP-02 | Alignment: facets aimed so 10 km light focuses on the central pixel entrance; `focus_offset` | model | `sigma_rel_error` -0.0096 (0 ± 0.05) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.alignment-msts02` [case](../cases/mst/import-alignment.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| MST-IMP-03 | Random draws: facet focal length (σ = `random_focal_length`), alignment distance 2 cm | model | `sigma_rel_error` 0.0219 (0 ± 0.05) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.random-focal-msts02` [case](../cases/mst/import-random-focal.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| MST-IMP-04 | Structure obscurers (`telescope_structure`) | analytic | `count_difference` 0 (0 ± 0) | PASS MSTS-02 | ok | caught | `mst.import.structure-msts02` [case](../cases/mst/import-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| – | mst hexagon sum of facet areas vs mirror_list (MSTS-02) | model | `hexagon_area_rel_error` 0 (0 ± 1e-09) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.area-msts02` [case](../cases/elements/import-area.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst pixel centres, size, rotation, module ids, QE/gain groups vs camera layout (MSTS-02) | model | `max_position_error_um` 1.42e-10 (0 ± 1) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.camera-msts02` [case](../cases/elements/import-camera.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst compiled focus offset vs model focus_offset (MSTS-02) | model | `compiled_minus_model_mm` 1.82e-12 (0 ± 1) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.focus-msts02` [case](../cases/elements/import-focus.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst camera FoV by the simtools edge-pixel rule: obdeect camera model vs simtools (MSTS-03) | model | `fov_obdeect_minus_simtools_deg` 0 (0 ± 0.01) | PASS MSTS-03 | – | – | `mst.import.fov-msts03` [case](../cases/elements/import-fov.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst camera body obscurer vs camera_body_diameter (MSTS-02) | model | `camera_body_diameter_error_cm` 0 (0 ± 1e-09) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.obscurer-msts02` [case](../cases/elements/import-obscurer.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst camera model: provenance.ignored is empty (MSTS-02) | model | `ignored_count` 0 (0 ± 0) | PASS MSTS-02, MSTS-03 | – | – | `mst.import.provenance-msts02` [case](../cases/elements/import-provenance.json) [code](../src/obdeect_validation/adapters/import_checks.py) |

## Optics

Ray tracing of the same source geometry in both tools. Scans (`optics_scan`): K seed pairs, relative
differences of D80, effective area and focal length per off-axis angle; value = seed mean, error =
spread over seeds; the worst offset decides. Margins: area 0.5 %, D80 2 %, focal length 0.05 %,
centroid 0.002°. Several rows of this block are analytic or model-value checks of obdeect alone.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| MST-OPT-01 | D80 (fixed centroid and free centroid) vs off-axis, per axis | sim_telarray | `psf_d80_rel_worst` 0.000858 ± 0.005 (0 ± 0.02) | FAIL MSTS-02, MSTS-03 | FAIL | caught | `optics.scan-msts-02-10km` [case](../cases/optics/scan-mst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| MST-OPT-02 | Plate scale; f_eff fit | sim_telarray | `eff_flen_rel_worst` -0.00054 ± 0.000665 (0 ± 0.0005) | FAIL MSTS-02, MSTS-03 | FAIL | caught | `optics.scan-msts-02-10km` [case](../cases/optics/scan-mst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| MST-OPT-03 | Effective area vs off-axis (sim_telarray parametrised shadowing vs obdeect explicit structure) | measurement | `area_0_m2` 89.3 (90.7 ± 1) | FAIL MSTS-02, MSTS-03 | FAIL | caught | `mst.optics.explicit-structure-msts02` [case](../cases/mst/explicit-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-OPT-04 | Shadow azimuthal structure (explicit mode only) | sim_telarray | `structure_ratio_diff_worst` 0.0111 ± 4.46e-05 (0 ± 0.02) | PASS MSTS-01; RECORDED MSTS-02 | ok | caught | `optics.structure-shadowing-msts01-8.0.0` [case](../cases/optics/optics-structure-shadowing.json) [code](../src/obdeect_validation/adapters/optics_obscurers.py) |
| MST-OPT-05 | Isochronicity: DC dish arrival-time spread (≈ few ns) vs off-axis | model | – | RECORDED MSTS-02 | – | – | `mst.optics.arrival-time-msts02` [case](../cases/elements/arrival-time.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-06 | Single facet 2f test | model | – | RECORDED MSTS-02 | – | – | `mst.optics.single-facet-2f-msts02` [case](../cases/elements/single-facet-2f.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-07 | Number of facets 84/86/88/90 (Appendix Fig.) | sim_telarray | – | ERROR MSTS-02 | ERROR | error | `mst.optics.facet-number-msts02` [case](../cases/mst/facet-number.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-OPT-08 | Wavelength chain: mirror reflectivity North and South tables | analytic | `response_vs_table_max_abs_rel` 4.44e-16 (0 ± 0.005) | PASS MSTS-02 | ok | caught | `mst.optics.chain-msts02` [case](../cases/elements/optics-chain.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-09 | Incidence angle on camera plane | model | – | RECORDED MSTS-02 | – | – | `mst.optics.incidence-msts02` [case](../cases/mst/incidence.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-11 | Explicit structure: obdeect `telescope_structure` vs sim_telarray built with `RAYTRACING_INTERSECT_RODS` | sim_telarray | – | ERROR MSTS-02 | ERROR | error | `mst.optics.structure-rods-msts02` [case](../cases/mst/structure-rods.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-OPT-12 | Mirror reflectivity (300–550 nm mean) used per site | model | – | RECORDED MSTS-02 | – | – | `mst.optics.reflectivity-msts02` [case](../cases/mst/reflectivity.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| – | Obscurer mass balance with the traced telescope structure (MSTS-01, model 8.0.0): area ratio with obscurers … | analytic | `analytic_max_abs_residual` 1.11e-16 (0 ± 1e-06) | PASS MSTS-01 | ok | caught | `optics.structure-analytic-msts01-8.0.0` [case](../cases/optics/optics-structure-analytic.json) [code](../src/obdeect_validation/adapters/optics_obscurers.py) |

## Camera

The same photons are given to the native obdeect camera and to sim_telarray in camera-only mode
(`Bypass_Optics=3`), so differences are electronics, not optics. Compared per event: p.e., charge,
pedestal, peak and trigger times, linearity and gain switching. Margins typically 1 % in charge,
0.1 ns in mean time, 0.5 ADC / 2 % in pedestal mean / RMS.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| FC-CAM-01 | Single pe and afterpulse tail (`spe_FlashCam_7dynode`) | sim_telarray | `spe_charge_bias` 0.00211 ± 0.00064 (0 ± 0.01) | PASS MSTS-02 | ok | caught | `camera.single-pe-msts02-8.0.0` [case](../cases/camera/single-pe-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| FC-CAM-02 | Pedestal, DC coupling: baseline rises with NSB by amplitude × gain × rate × ∫pulse | sim_telarray | `trigger_time_diff_ns` -0.00434 ± 0.0257 (0 ± 0.1) | UNDERPOWERED MSTS-02; PASS MSTS-02; not run MSTS-02 | UNDERPOWERED | caught | `camera.timing-msts02-8.0.0` [case](../cases/camera/timing-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_timing.py) |
| FC-CAM-03 | 250 MHz sampling and 1/40 phase quantisation | sim_telarray | `sample_residual_rel_max` 0 (≤ 1e-06) | PASS MSTS-02 | ok | caught | `flashcam.cam.pulse-sampling-msts02-8.0.0` [case](../cases/camera/pulse-sampling-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_time_offsets.py) |
| FC-CAM-04 | Linearity and 16-bit range | sim_telarray | `lin_resolution_rel_worst` -0.291 ± 0.0202 (0 ± 0.03) | FAIL MSTS-02 | ok | caught | `camera.linearity-msts02-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| FC-CAM-05 | Timing | sim_telarray | `peak_time_mean_diff_ns` -0.0543 ± 0.0348 (0 ± 0.1) | UNDERPOWERED MSTS-02 | UNDERPOWERED | caught | `flashcam.cam.peak-time-msts02-8.0.0` [case](../cases/camera/peak-time-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_pixel_tests.py) |
| FC-CAM-06 | PMT timing spread model | sim_telarray | `offset_rms_rel` -0.00438 ± 0.00497 (0 ± 0.03) | PASS MSTS-02 | ok | caught | `flashcam.cam.time-offsets-msts02-8.0.0` [case](../cases/camera/time-offsets-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_time_offsets.py) |
| FC-CAM-07 | Transit-time compensation (step 1.0 ns, error 0.2 ns in Prod5) | sim_telarray | `offset_rms_rel` 0.00112 ± 0.00433 (0 ± 0.03) | PASS MSTS-02 | ok | caught | `flashcam.cam.transit-compensation-msts02-8.0.0` [case](../cases/camera/transit-compensation-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_time_offsets.py) |

## Trigger

Same camera-level method. Turn-on: trigger fraction against light level (margin 0.02) and 50 % point
(1 %). Accidentals: NSB-only events counted against threshold (rate margin 10 %). Topology: trigger
groups compared with the model design.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| FC-TRG-01 | Digital-sum arithmetic | independent | `kernel_mismatches` 0 (0 ± 0) | PASS | ok | caught | `flashcam.trg.digital-sum-kernel` [case](../cases/camera/trigger-kernels.json) [code](../src/obdeect_validation/adapters/trigger_kernels.py) |
| FC-TRG-02 | Patch topology | sim_telarray | `topology_unmatched_groups` 0 (0 ± 0) | PASS MSTS-02 | ok | caught | `camera.trigger-topology-msts02-8.0.0` [case](../cases/camera/trigger-topology-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_topology.py) |
| FC-TRG-03 | Turn-on curve | sim_telarray | `trigger_fraction_diff_worst` 0.0105 ± 0.00431 (0 ± 0.02) | PASS MSTS-02 | UNDERPOWERED | caught | `flashcam.trg.turnon-patch-msts02-8.0.0` [case](../cases/camera/turnon-group-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_group_turnon.py) |
| FC-TRG-04 | NSB bias curve | sim_telarray | `bias_worst_ratio_minus_1_x1` 0.304 ± 0.361 (0 ± 0.1) | UNDERPOWERED MSTS-02 | UNDERPOWERED | caught | `flashcam.trg.bias-curve-msts02` [case](../cases/flashcam/flashcam.trg.bias-curve-msts02.json) [code](../src/obdeect_validation/adapters/trigger_bias_run.py) |
| FC-TRG-05 | Trigger time vs light arrival | sim_telarray | `trigger_time_diff_ns` -0.00434 ± 0.0257 (0 ± 0.1) | UNDERPOWERED MSTS-02 | UNDERPOWERED | caught | `camera.timing-msts02-8.0.0` [case](../cases/camera/timing-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_timing.py) |
| FC-TRG-06 | Measured trigger efficiency | sim_telarray | – | RECORDED MSTS-02 | – | – | `flashcam.trg.measured-efficiency-msts02-8.0.0` [case](../cases/camera/turnon-measured-flashcam-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_group_turnon.py) |
| FC-TRG-07 | Current limit 2000 µA | model | `disabled_star_x1` 0 (0 ± 0) | PASS | – | – | `flashcam.trg.current-limit` [case](../cases/flashcam/flashcam.trg.current-limit.json) [code](../src/obdeect_validation/adapters/trigger_current_limit.py) |
| FC-TRG-08 | Digital-sum parameter sets of three generations (appendix 54 / 36:256 / 1276; Prod5 doc 50 / 40:256 / 127; … | independent | `kernel_mismatches` 0 (0 ± 0) | PASS | ok | caught | `flashcam.trg.digital-sum-kernel` [case](../cases/camera/trigger-kernels.json) [code](../src/obdeect_validation/adapters/trigger_kernels.py) |
| FC-TRG-09 | Trigger efficiency vs light level, measured vs MC agreement | sim_telarray | – | RECORDED MSTS-02 | – | – | `flashcam.trg.measured-efficiency-msts02-8.0.0` [case](../cases/camera/turnon-measured-flashcam-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_group_turnon.py) |
| – | MSTS-02 trigger turn-on, native vs sim_telarray, 2000 events per intensity (model 8.0.0) | sim_telarray | `trigger_fraction_diff_worst` 0.023 ± 0.0119 (0 ± 0.02) | UNDERPOWERED MSTS-02 | UNDERPOWERED | caught | `camera.trigger-msts02-8.0.0` [case](../cases/camera/trigger-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_trigger.py) |

## Shower chain

Both chains read the same CORSIKA file; differences are paired per telescope event, errors are
clustered per event. Chains: direct sim_telarray against obdeect optics followed by the sim_telarray
camera. Quantities: p.e., Hillas parameters, time gradient, trigger and multiplicity (margin 1 %).

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| MST-SHW-01 | MST-SHW-01 MSTS-01 (model 8.0.0), South 20 deg: obdeect optics chain vs direct sim_telarray | sim_telarray | `chain_time_bias_ns` 0.0199 ± 0.00292 (0 ± 0.1) | PASS MSTS-01 | ok | caught | `chain.optics-bypass1-msts01-8.0.0` [case](../cases/chain/optics-bypass1.json) [code](../src/obdeect_validation/adapters/chain_optics.py) |

## Requirements

Instrument-team observables (mirror area, θ80, time spread, intensity and time resolution, UV
fraction), computed with the same analysis on both tools.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| FC-REQ-01 | Total efficiency 300–550 nm (A-PERF-2025) | model | – | RECORDED MSTS-02 | – | – | `mst.req.efficiency-msts02` [case](../cases/elements/efficiency.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| FC-REQ-02 | Camera FoV | model | `fov_obdeect_minus_documented_deg` 0.000383 (0 ± 0.01) | PASS MSTS-02 | – | – | `mst.import.fov-msts02` [case](../cases/elements/import-fov.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| MST-REQ-01 | Effective mirror area vs off-axis, shadowing included (B-MST-0110) | measurement | `area_0_m2` 89.3 (90.7 ± 1) | FAIL MSTS-02, MSTS-03 | FAIL | caught | `mst.optics.explicit-structure-msts02` [case](../cases/mst/explicit-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-REQ-02 | θ80 over 80 % of the FoV diameter (B-MST-0130) | sim_telarray | `f_eff_model_rel_obd` 0.00102 (0 ± 0.001) | FAIL MSTS-02, MSTS-03 | FAIL | caught | `optics.scan-msts-02-10km` [case](../cases/optics/scan-mst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| MST-REQ-03 | rms optical time spread over 80 % of FoV (B-MST-0140) | sim_telarray | – | ERROR MSTS-02 | ERROR | error | `mst.req.time-spread-msts02` [case](../cases/mst/time-spread.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-REQ-05 | PSF vs mirror radius and shadowing (table, 86 mirrors, 60° elevation) | measurement | `d80_free_0_deg` 0.0646 (0.0569 ± 0.00171) | FAIL MSTS-02 | FAIL | caught | `mst.optics.explicit-structure-msts02` [case](../cases/mst/explicit-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
