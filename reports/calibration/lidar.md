# Lidar, laser and muon light

Scope: light scattered from laser beams (Raman lidar, upward and satellite lasers) and muon light as a calibration source. Scattering is single and plane-parallel.

## Summary

| Test | Reference | Result | Outcome | Test definition |
|---|---|---|---|---|
| Raman lidar position: scattered yield and time profile (LAS-02) | analytic integral | yield deviation up to 1.1 σ | agrees | [cal.lidar.rldn-01](../../cases/cal/lidar-rldn-01.json) |
| Upward laser, three viewing geometries (LAS-01) | analytic integral | yield deviation up to 1.5 σ | agrees | [propagation.upward-lidar](../../cases/propagation/upward-lidar.json) |
| Scattered laser light: yield, angles, emission altitude (LAS-01) | analytic integral | yield -0.007 %, altitude -0.09 ± 0.28 m | inconclusive (statistics) | [sources.laser-beam-scattered](../../cases/sources/laser-beam-scattered.json) |
| Laser pulse: entry point, direction, photon number | LightEmission ls-beam | entry offset 0.47 mm | agrees | [sources.laser-beam](../../cases/sources/laser-beam.json) |
| Satellite laser geometry and timing | analytic | time error 0.066 ns | agrees | [sources.satellite-laser](../../cases/sources/satellite-laser.json) |
| Beam scan, emission only | LightEmission xyls | photon ratio − 1 = 0 | agrees | [sources.beam-scan](../../cases/sources/emission-stage1.json) |
| Muon Cherenkov yield on the telescope (MU-01), limit 2 % | analytic Frank–Tamm | yield -0.01 ± 0.06 % | agrees | [cal.muon.ring-yield](../../cases/cal/muon-ring-yield.json) |
| Muon track: yield, angle, spectrum, time, camera p.e. | analytic, fake-muon | camera p.e. +0.2 ± 1.1 % | inconclusive (statistics) | [sources.muon-track](../../cases/sources/muon-track.json) |
| Line and point sources near the telescope | analytic | largest statistical deviation 0.7 σ | agrees | [sources.ground-muon](../../cases/sources/ground-muon.json) |

## Time profile of scattered laser light

![Lidar time profiles](figures/lidar_profiles.png)

Shaded: accepted range of ±4 standard errors per bin. The reference is a numerical integral of the same scattering and transmission tables: it tests the sampling, not the atmospheric physics. Transmission through the north table (RLDN) or a test table (others).

## Limits of the tests

- No lidar test compares with a measurement. The laser pulse entry is compared with LightEmission `ls-beam`; its scattering model differs, so scattered light is not compared.
- Scattered laser light: the altitude comparison is inconclusive (statistics) against its 1 m limit.
- Beam scan: the camera stage did not run; the outcome "agrees" covers the emission stage only.
- Muon yield is at the telescope aperture; optical efficiency and ring images are not included.

## Reliability of the tests

- For 9 of 9 tests no sensitivity test of the physics exists: either none is defined, or only the computed result was altered, which checks the comparison arithmetic and not the ability to see a simulation error.
- No test of this page has a sim_telarray self-comparison.

## Source files

Test definitions are linked in the summary table. Numbers and figures are read from the run directories `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release` (per test: `summary.json` with limits, `<identifier>/details.json` and work files). Page generator: `scripts/review/` and `scripts/review_reports.py`.
