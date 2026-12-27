# MST with NectarCam (MSTN)

[Index](README.md)

3 ERROR, 9 FAIL, 3 UNDERPOWERED, 32 PASS, 6 RECORDED (cases).

**Read with these caveats**

- Group turn-on: pixel-to-pixel variations switched off in both tools.
- MST-OPT-07 facet sets (84–90) were constructed for this test.
- MST-OPT-11: explicit structure without the 110 polyhedra.

## Model import

The compiled obdeect model is compared item by item with the model files and analytic formulas
(`import_checks`): mirrors, pixels, obscurers, focal surface, field of view.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| MST-IMP-01 | 86 facet positions on the 19.2 m sphere; z positions vs FEM list at 90° elevation (Appendix Fig. 1) | model | `max_focal_length_error_um` 2.27e-09 (0 ± 1) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.mirrors-mstn02` [case](../cases/elements/import-mirrors.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| MST-IMP-02 | Alignment: facets aimed so 10 km light focuses on the central pixel entrance; `focus_offset` | model | `sigma_rel_error` -0.0096 (0 ± 0.05) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.alignment-mstn02` [case](../cases/mst/import-alignment.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| MST-IMP-03 | Random draws: facet focal length (σ = `random_focal_length`), alignment distance 2 cm | model | `sigma_rel_error` 0.0219 (0 ± 0.05) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.random-focal-mstn02` [case](../cases/mst/import-random-focal.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| MST-IMP-04 | Structure obscurers (`telescope_structure`) | analytic | `count_difference` 0 (0 ± 0) | PASS MSTN-02 | ok | caught | `mst.import.structure-mstn02` [case](../cases/mst/import-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| – | mst hexagon sum of facet areas vs mirror_list (MSTN-02) | model | `hexagon_area_rel_error` 0 (0 ± 1e-09) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.area-mstn02` [case](../cases/elements/import-area.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst pixel centres, size, rotation, module ids, QE/gain groups vs camera layout (MSTN-02) | model | `max_position_error_um` 2.84e-10 (0 ± 1) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.camera-mstn02` [case](../cases/elements/import-camera.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst compiled focus offset vs model focus_offset (MSTN-02) | model | `compiled_minus_model_mm` 1.82e-12 (0 ± 1) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.focus-mstn02` [case](../cases/elements/import-focus.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst camera FoV by the simtools edge-pixel rule: obdeect camera model vs simtools (MSTN-03) | model | `fov_obdeect_minus_simtools_deg` 1.78e-15 (0 ± 0.01) | PASS MSTN-03 | – | – | `mst.import.fov-mstn03` [case](../cases/elements/import-fov.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst camera body obscurer vs camera_body_diameter (MSTN-02) | model | `camera_body_diameter_error_cm` 0 (0 ± 1e-09) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.obscurer-mstn02` [case](../cases/elements/import-obscurer.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| – | mst camera model: provenance.ignored is empty (MSTN-02) | model | `ignored_count` 0 (0 ± 0) | PASS MSTN-02, MSTN-03 | – | – | `mst.import.provenance-mstn02` [case](../cases/elements/import-provenance.json) [code](../src/obdeect_validation/adapters/import_checks.py) |

## Optics

Ray tracing of the same source geometry in both tools. Scans (`optics_scan`): K seed pairs, relative
differences of D80, effective area and focal length per off-axis angle; value = seed mean, error =
spread over seeds; the worst offset decides. Margins: area 0.5 %, D80 2 %, focal length 0.05 %,
centroid 0.002°. Several rows of this block are analytic or model-value checks of obdeect alone.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| MST-OPT-01 | D80 (fixed centroid and free centroid) vs off-axis, per axis | sim_telarray | `psf_d80_rel_worst` 0.000641 ± 0.00552 (0 ± 0.02) | FAIL MSTN-01, MSTN-02, MSTN-03 | FAIL | caught | `optics.scan-mstn-01-10km` [case](../cases/optics/scan-mst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| MST-OPT-02 | Plate scale; f_eff fit | sim_telarray | `eff_flen_rel_worst` -0.000541 ± 0.000665 (0 ± 0.0005) | FAIL MSTN-01, MSTN-02, MSTN-03 | FAIL | caught | `optics.scan-mstn-01-10km` [case](../cases/optics/scan-mst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| MST-OPT-03 | Effective area vs off-axis (sim_telarray parametrised shadowing vs obdeect explicit structure) | measurement | `area_0_m2` 89.1 (90.7 ± 1) | FAIL MSTN-01, MSTN-02, MSTN-03 | FAIL | caught | `mst.optics.explicit-structure-mstn02` [case](../cases/mst/explicit-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-OPT-04 | Shadow azimuthal structure (explicit mode only) | sim_telarray | `structure_ratio_diff_worst` 0.0112 ± 4.89e-05 (0 ± 0.02) | PASS MSTN-01; RECORDED MSTN-02 | ok | caught | `optics.structure-shadowing-mstn01-8.0.0` [case](../cases/optics/optics-structure-shadowing.json) [code](../src/obdeect_validation/adapters/optics_obscurers.py) |
| MST-OPT-05 | Isochronicity: DC dish arrival-time spread (≈ few ns) vs off-axis | model | – | RECORDED MSTN-02 | – | – | `mst.optics.arrival-time-mstn02` [case](../cases/elements/arrival-time.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-06 | Single facet 2f test | model | – | RECORDED MSTN-02 | – | – | `mst.optics.single-facet-2f-mstn02` [case](../cases/elements/single-facet-2f.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-07 | Number of facets 84/86/88/90 (Appendix Fig.) | sim_telarray | – | ERROR MSTN-02 | ERROR | error | `mst.optics.facet-number-mstn02` [case](../cases/mst/facet-number.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-OPT-08 | Wavelength chain: mirror reflectivity North and South tables | analytic | `response_vs_table_max_abs_rel` 3.33e-16 (0 ± 0.005) | PASS MSTN-02 | ok | caught | `mst.optics.chain-mstn02` [case](../cases/elements/optics-chain.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-09 | Incidence angle on camera plane | model | – | RECORDED MSTN-02 | – | – | `mst.optics.incidence-mstn02` [case](../cases/mst/incidence.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| MST-OPT-11 | Explicit structure: obdeect `telescope_structure` vs sim_telarray built with `RAYTRACING_INTERSECT_RODS` | sim_telarray | – | ERROR MSTN-02 | ERROR | error | `mst.optics.structure-rods-mstn02` [case](../cases/mst/structure-rods.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-OPT-12 | Mirror reflectivity (300–550 nm mean) used per site | model | – | RECORDED MSTN-02 | – | – | `mst.optics.reflectivity-mstn02` [case](../cases/mst/reflectivity.json) [code](../src/obdeect_validation/adapters/optics_details.py) |
| – | Obscurer mass balance with the traced telescope structure (MSTN-01, model 8.0.0): area ratio with obscurers … | analytic | `analytic_max_abs_residual` 1.11e-16 (0 ± 1e-06) | PASS MSTN-01 | ok | caught | `optics.structure-analytic-mstn01-8.0.0` [case](../cases/optics/optics-structure-analytic.json) [code](../src/obdeect_validation/adapters/optics_obscurers.py) |

## Camera

The same photons are given to the native obdeect camera and to sim_telarray in camera-only mode
(`Bypass_Optics=3`), so differences are electronics, not optics. Compared per event: p.e., charge,
pedestal, peak and trigger times, linearity and gain switching. Margins typically 1 % in charge,
0.1 ns in mean time, 0.5 ADC / 2 % in pedestal mean / RMS.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| NC-CAM-01 | Single pe (`spe_afterpulse_pdf_NectarCam`) | sim_telarray | `spe_charge_bias` 0.0147 ± 0.0018 (0 ± 0.01) | FAIL MSTN-02 | ok | **missed** | `camera.single-pe-mstn02-8.0.0` [case](../cases/camera/single-pe-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-CAM-02 | Pedestal per gain, NSB off/on (AC coupling residual) | sim_telarray | `pe_bias` -0.00195 ± 0.000351 (0 ± 0.01) | PASS MSTN-02 | ok | caught | `camera.flasher-mstn02-8.0.0` [case](../cases/camera/flasher-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_flasher.py) |
| NC-CAM-03 | Linearity and dynamic range, HG/LG ratio, saturation at 4095 | sim_telarray | `lin_resolution_rel_worst` -0.0954 ± 0.0342 (0 ± 0.03) | FAIL MSTN-02 | ok | caught | `camera.linearity-mstn02-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-CAM-04 | Timing (transit error 0.5 ns, voltage variation) | sim_telarray | `lin_resolution_rel_worst` -0.0954 ± 0.0342 (0 ± 0.03) | FAIL MSTN-02 | ok | caught | `camera.linearity-mstn02-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-CAM-05 | Flat-field coefficients | sim_telarray | `ff_coefficient_rms_rel` -0.0102 ± 0.0107 (0 ± 0.05) | PASS MSTN-02 | ok | caught | `nectarcam.cam.flatfield-coefficients-mstn02-8.0.0` [case](../cases/camera/flatfield-coefficients-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_pixel_tests.py) |

## Trigger

Same camera-level method. Turn-on: trigger fraction against light level (margin 0.02) and 50 % point
(1 %). Accidentals: NSB-only events counted against threshold (rate margin 10 %). Topology: trigger
groups compared with the model design.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| NC-TRG-01 | Discriminator kernel | independent | `kernel_mismatches` 0 (0 ± 0) | PASS | ok | caught | `nectarcam.trg.discriminator-kernel` [case](../cases/camera/trigger-kernels.json) [code](../src/obdeect_validation/adapters/trigger_kernels.py) |
| NC-TRG-02 | 3NN group topology | sim_telarray | `topology_unmatched_groups` 0 (0 ± 0) | PASS MSTN-02 | ok | caught | `camera.trigger-topology-mstn02-8.0.0` [case](../cases/camera/trigger-topology-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_topology.py) |
| NC-TRG-03 | Turn-on curve | sim_telarray | `trigger_fraction_diff_worst` 0.01 ± 0.00499 (0 ± 0.02) | PASS MSTN-02 | ok | caught | `nectarcam.trg.turnon-3nn-mstn02-8.0.0` [case](../cases/camera/turnon-group-8.0.0.json) [code](../src/obdeect_validation/adapters/trigger_group_turnon.py) |
| NC-TRG-04 | NSB bias curve | sim_telarray | `bias_worst_ratio_minus_1_x1` 0.0833 ± 0.434 (0 ± 0.1) | UNDERPOWERED MSTN-02 | UNDERPOWERED | caught | `nectarcam.trg.bias-curve-mstn02` [case](../cases/nectarcam/nectarcam.trg.bias-curve-mstn02.json) [code](../src/obdeect_validation/adapters/trigger_bias_run.py) |
| NC-TRG-05 | Trigger time | sim_telarray | `trigger_time_diff_ns` -0.0212 ± 0.0111 (0 ± 0.1) | PASS MSTN-02 | ok | caught | `camera.timing-mstn02-8.0.0` [case](../cases/camera/timing-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_timing.py) |
| NC-TRG-06 | Variations: threshold spread, output amplitude spread | model | – | RECORDED MSTN-02 | – | – | `nectarcam.trg.variations-mstn02` [case](../cases/nectarcam/nectarcam.trg.variations-mstn02.json) [code](../src/obdeect_validation/adapters/trigger_variations.py) |
| – | MSTN-02 trigger turn-on, native vs sim_telarray, 2000 events per intensity (model 8.0.0) | sim_telarray | `trigger_fraction_diff_worst` -0.0215 ± 0.0136 (0 ± 0.02) | UNDERPOWERED MSTN-02 | UNDERPOWERED | caught | `camera.trigger-mstn02-8.0.0` [case](../cases/camera/trigger-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_trigger.py) |

## Shower chain

Both chains read the same CORSIKA file; differences are paired per telescope event, errors are
clustered per event. Chains: direct sim_telarray against obdeect optics followed by the sim_telarray
camera. Quantities: p.e., Hillas parameters, time gradient, trigger and multiplicity (margin 1 %).

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| MST-SHW-01 | MST-SHW-01 MSTN-01 (model 8.0.0), 20 deg: obdeect optics chain vs direct sim_telarray | sim_telarray | `chain_pe_bias` 0.000949 ± 0.00365 (0 ± 0.01) | UNDERPOWERED MSTN-01 | UNDERPOWERED | caught | `chain.optics-bypass1-mstn01-8.0.0` [case](../cases/chain/optics-bypass1.json) [code](../src/obdeect_validation/adapters/chain_optics.py) |

## Requirements

Instrument-team observables (mirror area, θ80, time spread, intensity and time resolution, UV
fraction), computed with the same analysis on both tools.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| MST-REQ-01 | Effective mirror area vs off-axis, shadowing included (B-MST-0110) | measurement | `area_0_m2` 89.1 (90.7 ± 1) | FAIL MSTN-01, MSTN-02, MSTN-03 | FAIL | caught | `mst.optics.explicit-structure-mstn02` [case](../cases/mst/explicit-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-REQ-02 | θ80 over 80 % of the FoV diameter (B-MST-0130) | sim_telarray | `f_eff_model_rel_obd` 0.00105 (0 ± 0.001) | FAIL MSTN-01, MSTN-02, MSTN-03 | FAIL | caught | `optics.scan-mstn-01-10km` [case](../cases/optics/scan-mst.json) [code](../src/obdeect_validation/adapters/optics_scan.py) |
| MST-REQ-03 | rms optical time spread over 80 % of FoV (B-MST-0140) | sim_telarray | – | ERROR MSTN-02 | ERROR | error | `mst.req.time-spread-mstn02` [case](../cases/mst/time-spread.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| MST-REQ-05 | PSF vs mirror radius and shadowing (table, 86 mirrors, 60° elevation) | measurement | `d80_free_0_deg` 0.0646 (0.0569 ± 0.00171) | FAIL MSTN-02 | FAIL | caught | `mst.optics.explicit-structure-mstn02` [case](../cases/mst/explicit-structure.json) [code](../src/obdeect_validation/adapters/structure_checks.py) |
| NC-REQ-01 | Camera FoV, edge radius | model | `fov_obdeect_minus_documented_deg` 0.000458 (0 ± 0.01) | PASS MSTN-02 | – | – | `mst.import.fov-mstn02` [case](../cases/elements/import-fov.json) [code](../src/obdeect_validation/adapters/import_checks.py) |
| NC-REQ-02 | HG/LG ratio in simulated data (charge ratio in the overlap 20–400 pe) | sim_telarray | `hg_lg_ratio_rel_diff` 5.81e-05 ± 0.000551 (0 ± 0.005) | PASS MSTN-02 | ok | error | `nectarcam.cam.hg-lg-ratio-mstn02` [case](../cases/nectarcam/nectarcam.cam.hg-lg-ratio-mstn02.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-REQ-03 | Linearity ranges (± 5 %) | sim_telarray | `lin_resolution_rel_worst` -0.0954 ± 0.0342 (0 ± 0.03) | FAIL MSTN-02 | ok | caught | `camera.linearity-mstn02-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-REQ-04 | Single-pixel timing vs intensity | sim_telarray | `lin_resolution_rel_worst` -0.0954 ± 0.0342 (0 ± 0.03) | FAIL MSTN-02 | ok | caught | `camera.linearity-mstn02-8.0.0` [case](../cases/camera/linearity-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-REQ-05 | Gain recovery: fit the two-Gaussian SPE model (thesis ch. 5) to low-intensity simulated data of both tools | sim_telarray | `spe_charge_bias` 0.0147 ± 0.0018 (0 ± 0.01) | FAIL MSTN-02 | ok | **missed** | `camera.single-pe-mstn02-8.0.0` [case](../cases/camera/single-pe-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-REQ-06 | Photostatistics gain (σ² − σ_ped² = g (1 + β²) ⟨x⟩) on simulated flat-field data | sim_telarray | `spe_charge_bias` 0.0147 ± 0.0018 (0 ± 0.01) | FAIL MSTN-02 | ok | **missed** | `camera.single-pe-mstn02-8.0.0` [case](../cases/camera/single-pe-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| NC-REQ-07 | Flat-field light front: 2-D Gaussian fit to simulated MSFx-NectarCam images | analytic | `fit_chi2_ndf` 0.989 (≥ 0.7 ≤ 1.3) | PASS | ok | caught | `cal.flasher.lightfront-nectarcam` [case](../cases/cal/flasher-lightfront-nectarcam.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| NC-REQ-08 | Flat-field coefficient spread | sim_telarray | `pixel_spread_rel_diff` 0.00676 ± 0.00685 (0 ± 0.05) | PASS MSTN-02 | ok | caught | `camera.pixel-flat-mstn02-8.0.0` [case](../cases/camera/pixel-flat-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
