# Photon propagation: geometry, refraction, extinction

## Scope

Numerical correctness of the obdeect atmosphere step for geometries beyond the standard downward, plane-parallel one. References are analytic expressions, independent numerical integrations or CORSIKA; sim_telarray is not involved. Tests with a site requirement identifier are on the atmosphere page.

## Summary

| Test | Conditions met | Result |
|---|---|---|
| straight lines and refraction from the telescope sphere | 13 of 13 | agrees |
| extinction from the sphere, incl. near-horizontal photons | 9 of 9 | agrees |
| upward photons: crossing point and time | 5 of 5 | agrees |
| upward photons: refraction | 10 of 10 | agrees |
| upward photons: extinction | 6 of 6 | agrees |
| upward laser with single scattering against the lidar equation | 12 of 12 | agrees |
| CORSIKA shower → sky frame → single scattering: bookkeeping | 6 of 6 | agrees |
| spherical refraction and delay against a numerical ray tracer | 9 of 9 | agrees |
| plane-parallel refraction at 60–87° against Snell integration | 8 of 14 | **differs** |
| spherical geometry of emission altitude and arrival | 6 of 6 | agrees |
| CORSIKA curved files: altitude, directions, headers | 4 of 4 | agrees |
| extinction of curved CORSIKA photons | 2 of 3 | inconclusive (statistics) |
| CORSIKA curved tables interpolate consistently | 2 of 2 | agrees |
| invalid curvature settings are refused | 2 of 2 | agrees |

![Residuals relative to the accepted maximum](figures/prop-margins.png)

Tests with exact counts only, or without a residual, are not in the figure.

## Refraction at large zenith angle

![Refraction error against zenith angle](figures/prop-refraction.png)

**The position error exceeds the accepted maximum at 70°, 75°, 80°, 82°, 85°, 87°.** Largest error relative to the maximum: 387 µm at 87° (accepted 4 µm). The time error is within its maximum at all angles. Reference: Snell ray integration. CORSIKA deviates from the same reference by 26 m at 87°. Cause of the obdeect excess not investigated.

## Upward laser light

![Arrival-time distribution of scattered laser light](figures/prop-lidar.png)

Collected fraction per arrival-time bin. Total yield deviations in standard deviations: -1.0 (100 m), -1.5 (1 km), +0.2 (downward). Largest deviation of a single time bin: 2.1 standard deviations. Accepted: ± 4.

## Extinction of curved CORSIKA showers

| Zenith | obdeect transmission | curved expectation | plane-parallel | obdeect − curved |
|---|---|---|---|---|
| 65° | 0.4452 | 0.4436 | 0.4430 | +0.0016 |
| 75° | 0.3359 | 0.3352 | 0.3333 | +0.0007 |

Result: inconclusive (statistics); worst difference +0.0016 [+0.0009, +0.0022] against ± 0.001. The central value lies outside the accepted range.

## Bookkeeping on a real shower

4,078,099 photons converted to the sky frame: 1,574 dropped, 1,574 expected.

## Limits of these tests

- No reference self-test. The sensitivity test adds an offset to one final number per test, which checks the comparison step and not the computation.
- The effect of the refraction excess on photo-electrons or images is not evaluated.

Test names: `propagation.sphere-geometry`, `propagation.sphere-extinction`, `propagation.upward-geometry`, `propagation.upward-refraction`, `propagation.upward-extinction`, `propagation.upward-lidar`, `propagation.corsika-to-sky-scattering`, `propagation.refraction-curved-ray`, `propagation.refraction-high-zenith`, `propagation.curvature-geometry`, `propagation.curvature-corsika-geometry`, `propagation.curvature-corsika-extinction`, `propagation.curvature-corsika-tables`, `propagation.curvature-input-guards`.

## Sources

Definitions: [propagation](../../cases/propagation).

Analysis code: [refraction_high_zenith.py](../../src/obdeect_validation/adapters/refraction_high_zenith.py), [upward_lidar.py](../../src/obdeect_validation/adapters/upward_lidar.py), [sphere_geometry.py](../../src/obdeect_validation/adapters/sphere_geometry.py), [curvature_corsika_extinction.py](../../src/obdeect_validation/adapters/curvature_corsika_extinction.py), [refraction_curved_reference.py](../../src/obdeect_validation/adapters/refraction_curved_reference.py).

Raw output (`<run>/gate/<test name>/`): `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`.
