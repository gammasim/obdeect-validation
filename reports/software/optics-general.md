# Optics checks outside the telescope pages

## Scope

Regression, analytic and software checks of the ray tracing. The point-source scans of the CTAO telescopes are on the telescope pages.

## Summary

| Test | Result |
|---|---|
| LSTN-01, model 7.0.0: point source against sim_telarray | agrees |
| LSTN-01 D80 and SSTS-01 incidence angles, 3 seeds | agrees |
| MSTN-01 shadow of the support structure | agrees |
| MSTS-01 shadow of the support structure | agrees |
| MSTN-01 photon balance of the shadowing elements | agrees |
| MSTS-01 photon balance of the shadowing elements | agrees |
| SCT photon balance of the shadowing elements | agrees |
| mirror alignment spread, LSTN-design | agrees |
| mirror alignment spread, MSTx-FlashCam | agrees |
| telescope transmission formula, MSTx-FlashCam | agrees |
| telescope transmission formula, SSTS-design | agrees |
| ray tracing from the telescope sphere equals from a plane | agrees |
| light from below does not reach the camera by reflection | agrees |
| SCT point source against sim_telarray | **did not run (error)** |
| SCT baffle and structure shadow against sim_telarray | **did not run (error)** |
| LST window study: without window | reported, no limit |
| LST window study: with window | **did not run (error)** |
| LST window study: focus scan | **did not run (error)** |

## LSTN-01, model 7.0.0

![D80 and effective area against off-axis angle](figures/optics-lst7.png)

Largest differences: D80 -0.56 % at 2°, effective area +0.09 % at 3° (accepted ± 2 %). Effective focal length: +0.018 % (accepted ± 0.05 %). One random seed; no statistical errors for D80 and area.

## D80 and incidence angles, three seeds

D80 on axis, LSTN-01: +0.05 ± 0.12 % (accepted ± 2 %).

| SSTS-01 quantity, 1° off axis | sim_telarray | obdeect | difference |
|---|---|---|---|
| mean incidence angle, primary | 9.901° | 9.901° | +0.0008 ± 0.0018° |
| mean incidence angle, secondary | 33.166° | 33.166° | -0.0001 ± 0.0052° |
| mean incidence angle, focal | 46.627° | 46.627° | -0.0005 ± 0.0069° |

## Shadow of the support structure

sim_telarray uses a transmission formula; obdeect traces 3-D structure elements.

![Shadowing against off-axis angle](figures/optics-structure.png)

Difference of the area ratio with / without structure (obdeect − sim_telarray): -0.008 to +0.011 (accepted ± 0.02), mean of 3 seeds. The obdeect ratio depends on the offset direction; the sim_telarray ratio does not. MSTN-01 and MSTS-01 agree within 0.0001 and are not independent evidence. The model values come from the development model set.

## Tests that did not run

- **SCT point source against sim_telarray** (`optics.sct-7.0.0`): `CAMERA_PIXELs: integer upper bound violation for 11328 <= 2368` / `File 'camera-SCTS-design.dat' line 2372: pixel number out of range` / `Cannot configure camera for telescope 1 from file 'camera-SCTS-design.dat'.`
- **SCT baffle and structure shadow against sim_telarray** (`optics.obscurer-shadowing-sct-7.0.0`): `CAMERA_PIXELs: integer upper bound violation for 11328 <= 2368` / `File 'camera-SCTS-design.dat' line 2372: pixel number out of range` / `Cannot configure camera for telescope 1 from file 'camera-SCTS-design.dat'.`
- **LST window study: with window** (`optics.lst-window-fixed`): `LST window optics study: window parameter /models/simulation-models/model_parameters/LSTN-design/camera_window_internal_transmittance/camera_window_internal_transmittance-1.0.0.json is missing`
- **LST window study: focus scan** (`optics.lst-window-focus-scan`): `LST window optics study: window parameter /models/simulation-models/model_parameters/LSTN-design/camera_window_internal_transmittance/camera_window_internal_transmittance-1.0.0.json is missing`

For 2 SCT tests the messages are from sim_telarray: the camera has more pixels than the maximum of this sim_telarray build. No SCT comparison with sim_telarray exists.

## Window study

Without window, on-axis D80 = 3.05 cm (reported, no limit). 2 tests with window need a model parameter that the release model set does not contain.

## Limits of these tests

- Analytic and photon-balance tests use obdeect alone and check its internal consistency or a formula; the transmission formula is evaluated in Python, not in the C++ code used for tracing.
- A reference self-test (second sim_telarray seed) exists for the model 7.0.0 comparison only. The structure-shadow tests have neither a self-test nor a sensitivity test; where other tests have one, it acts on the final number.

Test names: `optics.lst-7.0.0`, `optics.cumulative-psf-and-angles`, `optics.structure-shadowing-mstn01-8.0.0`, `optics.structure-shadowing-msts01-8.0.0`, `optics.structure-analytic-mstn01-8.0.0`, `optics.structure-analytic-msts01-8.0.0`, `optics.obscurer-analytic-sct-7.0.0`, `optics.analytic-alignment-LSTN-design`, `optics.analytic-alignment-MSTx-FlashCam`, `optics.analytic-transmission-MSTx-FlashCam`, `optics.analytic-transmission-SSTS-design`, `optics.sphere-vs-plane`, `optics.upward-absorption`, `optics.sct-7.0.0`, `optics.obscurer-shadowing-sct-7.0.0`, `optics.lst-window-reference`, `optics.lst-window-fixed`, `optics.lst-window-focus-scan`.

## Sources

Definitions: [optics](../../cases/optics), [elements](../../cases/elements).

Analysis code: [simtools_validate_optics.py](../../src/obdeect_validation/adapters/simtools_validate_optics.py), [optics_psf_angles.py](../../src/obdeect_validation/adapters/optics_psf_angles.py), [optics_obscurers.py](../../src/obdeect_validation/adapters/optics_obscurers.py), [optics_analytic.py](../../src/obdeect_validation/adapters/optics_analytic.py), [optics_window_study.py](../../src/obdeect_validation/adapters/optics_window_study.py).

Raw output (`<run>/gate/<test name>/`): `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`.
