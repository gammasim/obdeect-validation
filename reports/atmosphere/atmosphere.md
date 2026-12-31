# Atmosphere

Scope: extinction, refraction, curved atmosphere and atmospheric profiles used by obdeect for OBS-North (La Palma) and OBS-South (Paranal). Simulation models 8.0.0 unless a test definition states another input. CORSIKA shower development is an input, not tested.

## Summary

| Test | Reference | Result | Outcome | Test definition |
|---|---|---|---|---|
| Extinction, constant optical depth (ATM-01) | analytic | max. transmission error 0.0e+00 | agrees | [propagation.extinction-analytic](../../cases/propagation/extinction-analytic.json) |
| Extinction from the sim_telarray table, thinning (ATM-02) | sim_telarray table | max. transmission error 4.5e-08; thinned count 2.8 σ | agrees | [propagation.extinction-simtel-table](../../cases/propagation/extinction-simtel-table.json) |
| Telescope and illuminator heights (ATM-05, 16) | independent interpolation | max. transmission error 2.2e-16 | agrees | [site.atmosphere.platform-heights](../../cases/site/atm-platform-heights.json) |
| Photon loss accounting by reason (ATM-09) | analytic | max. count imbalance 0 | agrees | [propagation.loss-accounting](../../cases/propagation/loss-accounting.json) |
| simtools synthetic atmosphere tables (ATM-10) | analytic | needed simtools program not in the software image | not possible | [propagation.simtools-synthetic-atmosphere](../../cases/propagation/simtools-synthetic-atmosphere.json) |
| Refraction, lateral shift and time (ATM-03) | CORSIKA code | 0.44 mm, 1.6 ps | agrees | [propagation.atmosphere-corsika](../../cases/propagation/atmosphere-corsika.json) |
| Refraction, flat atmosphere, 60–87° | numerical ray equation | max. shift error 3.9e-04 m (limit 1 µm at 60°, 70°, 75°, 80°, 82°, 4 µm at 85°, 87°) | **differs** | [propagation.refraction-high-zenith](../../cases/propagation/refraction-high-zenith.json) |
| Refraction, spherical shells, dispersion (ATM-04) | independent ray tracer | largest error / limit: 0.84 | agrees | [propagation.refraction-curved-ray](../../cases/propagation/refraction-curved-ray.json) |
| Curved-atmosphere slant depth (ATM-04) | integral and Chapman function | transmission vs integral 4.1e-06 | agrees | [propagation.curvature-chapman](../../cases/propagation/curvature-chapman.json) |
| Curved geometry: emission height, position, time | analytic | 0.92 mm, 0.88 ps | agrees | [propagation.curvature-geometry](../../cases/propagation/curvature-geometry.json) |
| CORSIKA CURVED photons: transmission at 65°, 75° | curved-atmosphere expectation | largest difference +0.0016 ± 0.0004 (limit 0.001) | inconclusive (statistics) | [propagation.curvature-corsika-extinction](../../cases/propagation/curvature-corsika-extinction.json) |
| CORSIKA CURVED: directions, headers, tables | CORSIKA output | mean zenith error 0.028° | agrees (2 of 2) | [propagation.curvature-corsika-geometry](../../cases/propagation/curvature-corsika-geometry.json), [propagation.curvature-corsika-tables](../../cases/propagation/curvature-corsika-tables.json) |
| Rejection of inconsistent curvature settings | specified behaviour | unexpected outcomes: 0 | agrees | [propagation.curvature-input-guards](../../cases/propagation/curvature-input-guards.json) |
| Spherical telescope volume: extinction and geometry | analytic, independent | max. transmission error 7.5e-08 | agrees (2 of 2) | [propagation.sphere-extinction](../../cases/propagation/sphere-extinction.json), [propagation.sphere-geometry](../../cases/propagation/sphere-geometry.json) |
| Upward light: extinction, geometry, refraction | analytic, independent | max. transmission error 3.8e-08 | agrees (3 of 3) | [propagation.upward-extinction](../../cases/propagation/upward-extinction.json), [propagation.upward-geometry](../../cases/propagation/upward-geometry.json), [propagation.upward-refraction](../../cases/propagation/upward-refraction.json) |
| CORSIKA shower to sky frame and scattering | CORSIKA file | drop-rule mismatches: 0 | agrees | [propagation.corsika-to-sky-scattering](../../cases/propagation/corsika-to-sky-scattering.json) |
| Seasonal molecular profiles, North (ATM-06) | sim_telarray | p.e. response +0.04 ± 0.09 % (limit 1 %) | agrees | [site.atmosphere.season-north](../../cases/site/atm-season-north.json) |
| Five seasonal profiles (ATM-12), limit 0.2 % | sim_telarray | largest p.e. response difference 0.06 % | inconclusive (statistics) | [site.atmosphere.season-profiles](../../cases/site/atm-season-profiles.json) |
| Aerosol layer at 5 km, optical depth 0.3 (ATM-07) | analytic | table identities only; no photon or p.e. comparison | agrees | [site.atmosphere.layer-5km](../../cases/site/atm-layer-5km.json) |
| Aerosol power law and volcanic episode (ATM-14) | none | added optical depth 0.035–0.193 | reported, no limit | [site.atmosphere.aerosol-pair](../../cases/site/atm-aerosol-pair.json) |
| Response of LST p.e. to that aerosol change | sim_telarray | bias change -0.29 ± 0.38 % (limit 0.2 %) | inconclusive (statistics) | [lst.shw.differential-atmosphere-lstn01-8.0.0](../../cases/lst/differential-atmosphere-lstn01-8.0.0.json) |
| South extinction vs Paranal measurement (ATM-13) | measurement | model higher by up to 0.078 mag | reported, no limit | [site.atmosphere.patat-south](../../cases/site/atm-patat-south.json) |
| Geometric to geopotential height (ATM-15), limit 5 m | EGM2008 integration | max. difference 5.52 m | **differs** | [site.atmosphere.geopotential-heights](../../cases/site/atm-geopotential-heights.json) |

## Extinction

obdeect applies the transmission table of sim_telarray to each photon: 9 wavelengths, 5 emission heights, 4 zenith angles.

![Transmission](figures/extinction.png)

The figure shows the expected table values at the tested points. The run stores only the largest obdeect − table difference (summary table), not each point.

## Refraction and travel time

![obdeect − CORSIKA](figures/refraction_corsika.png)

obdeect − CORSIKA refraction code for 24 rays. Shaded: accepted range (1 mm, 3 ps).

![Errors at high zenith](figures/refraction_high_zenith.png)

Flat atmosphere against a numerical solution of the ray equation. Lateral-shift limit exceeded at zenith 70, 75, 80, 82, 85, 87 (deg); time limits are met. At 87° the obdeect shift error is 3.9e-04 m, that of CORSIKA 26 m. Shift limits: 1 µm at 60°, 70°, 75°, 80°, 82°, 4 µm at 85°, 87°.

## Curved atmosphere

![Curved atmosphere](figures/curved.png)

Left: obdeect curved-mode transmission of a synthetic exponential atmosphere (8 km scale height) and its difference to the integral of the same table. Right: spherical refraction against an independent ray tracer.

Transmission of CORSIKA CURVED showers: 65°: observed 0.4452, expected 0.4436, plane-parallel 0.4430; 75°: observed 0.3359, expected 0.3352, plane-parallel 0.3333. Limit on obdeect − expected: 0.001. Outcome: inconclusive (statistics).

## Seasonal molecular profiles

100 North CORSIKA showers, reused with five ECMWF profiles (Rayleigh only) for both sites. Compared quantity: change of p.e. with the profile in obdeect minus the same change in sim_telarray.

![Seasonal profiles](figures/seasons.png)

Five-profile test (limit 0.2 %): inconclusive (statistics); summer/winter test (limit 1 %): agrees. Ozone and aerosol components of the seasonal profiles are not tested.

## Aerosol and cloud layers

![Added optical depth](figures/aerosols.png)

Synthetic tables. The layer test checks the table difference only. The response test applies the aerosol and volcanic table to LST gamma showers; its record states that the obdeect atmosphere stage is not exercised (`obdeect_atmosphere_exercised = False`). No test of a cloud layer compares photons or p.e. between the tools.

## Model inputs against measurement and standard

![South extinction](figures/patat.png)

Both tools read this table: the difference concerns the model, not obdeect. Shaded: ±0.01 mag, the quoted measurement uncertainty. Wavelengths inside it: 0 of 5. Cause not investigated.

![Geopotential height](figures/geopotential.png)

Height conversion used in atmospheric profile generation, a model input. The test compares the two conversion methods only; neither obdeect nor sim_telarray is run. Shaded: ±5 m.

## Reliability of the tests

- A deliberate error in the simulated data was detected in 1 test: `lst.shw.differential-atmosphere-lstn01-8.0.0`.
- For 26 of 27 tests no sensitivity test of the physics exists: either none is defined, or only the computed result was altered, which checks the comparison arithmetic and not the ability to see a simulation error.
- No test of this page has a sim_telarray self-comparison.

## Source files

Test definitions are linked in the summary table. Numbers and figures are read from the run directories `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release` (per test: `summary.json` with limits, `<identifier>/details.json` and work files). Page generator: `scripts/review/` and `scripts/review_reports.py`.
