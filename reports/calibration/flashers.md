# Flat-field flashers

Scope: light emission of the telescope flashers (LST CaliBox, NectarCAM and FlashCam flashers, SST flasher via the secondary mirror), light on the camera plane and camera response. LightEmission is the light-source package of sim_telarray. Model 8.0.0 unless stated.

## Summary

| Test | Reference | Result | Outcome | Test definition |
|---|---|---|---|---|
| Emission time, pulse shape, angles, wavelength (FL-01), limit 0.1 % | analytic | largest moment difference 0.026 % | agrees (4 of 4) | [cal.flasher.emission-lsfn](../../cases/cal/flasher-emission.json), [cal.flasher.emission-nectarcam](../../cases/cal/flasher-emission.json), [cal.flasher.emission-flashcam](../../cases/cal/flasher-emission.json), [cal.flasher.emission-ssfs](../../cases/cal/flasher-emission.json) |
| Photon density and time at the camera plane (FL-02/03/09), limits 0.5 %, 0.05 ns | LightEmission | density 0.91 %, time 0.027 ns | inconclusive (statistics) (5 of 5) | [cal.flasher.map-element-lsfn](../../cases/cal/flasher-map.json), [cal.flasher.map-element-msfn](../../cases/cal/flasher-map.json), [cal.flasher.map-element-msff](../../cases/cal/flasher-map.json), [cal.flasher.map-ssfs](../../cases/cal/flasher-map.json), [cal.flasher.map-dish](../../cases/cal/flasher-map.json) |
| Camera p.e., charge, pulse width, 200 flashes (FL-04/06/11) | sim_telarray | p.e. 0.65 %, charge 0.48 %, width 0.14 % | agrees (6 of 6) | [camera.flasher-lstn01-8.0.0](../../cases/camera/flasher-8.0.0.json), [camera.flasher-lstn02-8.0.0](../../cases/camera/flasher-8.0.0.json), [camera.flasher-lsts01-8.0.0](../../cases/camera/flasher-8.0.0.json), [camera.flasher-mstn02-8.0.0](../../cases/camera/flasher-8.0.0.json), [camera.flasher-msts02-8.0.0](../../cases/camera/flasher-8.0.0.json), [camera.flasher-ssts01-8.0.0](../../cases/camera/flasher-8.0.0.json) |
| Same, model 7.0.0 (regression) | sim_telarray | p.e. 0.17 % | agrees | [camera.flasher-lstn01-7.0.0](../../cases/camera/flasher-8.0.0.json) |
| Camera response at 1–100 p.e. (FL-04), limit 1 % | sim_telarray | largest p.e. 0.71 %, charge 1.80 % | agrees (2), **differs** (2) | [cal.flasher.response-lstn01](../../cases/cal/flasher-response.json), [cal.flasher.response-mstn02](../../cases/cal/flasher-response.json), [cal.flasher.response-msts02](../../cases/cal/flasher-response.json), [cal.flasher.response-ssts01](../../cases/cal/flasher-response.json) |
| Event-to-event photon number (FL-07/10), limit 3 % | model value | relative RMS 0.0 % | agrees (4 of 4) | [cal.flasher.photons-lsfn](../../cases/cal/flasher-photons-lsfn.json), [cal.flasher.photons-lsfs](../../cases/cal/flasher-photons-lsfn.json), [cal.flasher.photons-nectarcam](../../cases/cal/flasher-photons-lsfn.json), [cal.flasher.photons-flashcam](../../cases/cal/flasher-photons-lsfn.json) |
| LST flasher uniformity within 2.5° (FL-05) | Poisson expectation | RMS/mean 0.72 % | agrees | [cal.flasher.uniformity-lsfn](../../cases/cal/flasher-uniformity-lsfn.json) |
| NectarCAM light front, 2-D Gaussian fit (FL-12) | measurement | σ = 10.94°, χ²/ndf 0.99 | agrees | [cal.flasher.lightfront-nectarcam](../../cases/cal/flasher-lightfront-nectarcam.json) |
| SST M2 flasher beam fit (FL-13) | none | σ = 8.2°, χ²/ndf 685 | reported, no limit | [cal.flasher.beamfit-ssfs](../../cases/cal/flasher-beamfit-ssfs.json) |
| Flasher light blocked by telescope structure (FL-08/14) | none | LST 11 %; NectarCam 94 %; FlashCam 53 % | reported, no limit (3 of 3) | [cal.flasher.blocked-lst](../../cases/cal/flasher-blocked-lst.json), [cal.flasher.blocked-nectarcam](../../cases/cal/flasher-blocked-nectarcam.json), [cal.flasher.blocked-flashcam](../../cases/cal/flasher-blocked-flashcam.json) |
| Flasher chain through simtools, total p.e. and pixel shares | LightEmission chain | largest p.e. difference 0.14 % | agrees (7 of 7) | [sources.simtools-flasher-chain](../../cases/sources/simtools-flasher-chain.json), [sources.simtools-flasher-chain-lsfn](../../cases/sources/simtools-flasher-chain.json), [sources.simtools-flasher-chain-nectarcam](../../cases/sources/simtools-flasher-chain.json), [sources.simtools-flasher-chain-flashcam](../../cases/sources/simtools-flasher-chain.json), [sources.simtools-flasher-chain-sst](../../cases/sources/simtools-flasher-chain-sst.json), [sources.simtools-flasher-chain-traced-window-lsfn](../../cases/sources/simtools-flasher-chain.json), [sources.simtools-flasher-chain-traced-window-lsfs](../../cases/sources/simtools-flasher-chain.json) |
| Generic dish flasher, emission and camera | LightEmission ff-1m | p.e. +0.04 ± 0.22 %; time RMS -3.9 ± 0.3 % | **differs** | [sources.flasher-dish](../../cases/sources/emission-camera.json) |
| Generic flasher via secondary mirror, emission only | LightEmission ff-gct | photons +0.00 ± 0.22 % | agrees | [sources.flasher-secondary](../../cases/sources/emission-stage1.json) |
| LED light file: event, photon numbers, positions | independent reading | count differences: 0 | agrees | [sources.led-reference](../../cases/sources/led-reference.json) |

## Emission

40·10⁶ photons per flasher from the obdeect source, compared with the analytic distributions of the model parameters.

![Emission moments](figures/flasher_emission.png)

| Flasher | Wavelength | Angular distribution | Pulse |
|---|---|---|---|
| LST | 355 nm | FilledCone 2.5° | Gauss-Exponential [0.4, 1.59] ns |
| NectarCam | 390 nm | Gauss 11° | Gauss-Exponential [1.2879, 2.0961] ns |
| FlashCam | 400 nm | Lambertian 5.5° | TopHat [2.5, 0.0] ns |
| SST | 405 nm | FilledCone 25° | Gauss [1.06, 0.0] ns |

The FlashCam values in the run differ from the test title and the validation plan (385 nm, filled cone 11°).

## Light on the camera plane

![Radial density and time](figures/flasher_maps.png)

Error bars: 90 % interval. Shaded: accepted range. Density is inconclusive for LST, NectarCam, FlashCam, SST (via M2), generic dish: the statistical error of the radial bin with the largest difference is too large for the 0.5 % limit. LightEmission stores times in steps of 1/32 ns.

## Camera response

The same photons at the camera are processed by the obdeect camera and by sim_telarray without its optics (200 flashes). The light is a set of LEDs at random positions on the camera plane (100 photons each), not a flat field. The flasher optics path is not part of this comparison.

![Camera differences](figures/flasher_camera.png)

![Pixel maps](figures/flasher_pixel_maps.png)

Mean p.e. per pixel over 200 flashes; one telescope per type. Grey: less than 5 p.e. No per-pixel limit is defined. Pixel-to-pixel differences compared with the counting statistics:

| Telescope | obdeect vs sim_telarray (RMS) | sim_telarray second seed vs sim_telarray (RMS) | Counting only |
|---|---|---|---|
| LSTN-02 | 9.0 % | 9.0 % | 1.6 % |
| LSTS-01 | 9.0 % | 9.0 % | 1.6 % |
| MSTN-02 | 5.1 % | 5.1 % | 1.5 % |
| MSTS-02 | 5.2 % | 5.1 % | 1.5 % |
| SSTS-01 | 4.4 % | 4.2 % | 1.4 % |

The pixel differences between the tools are of the same size (within 10 %) as those between two sim_telarray seeds.

![Response against intensity](figures/flasher_response.png)

600 flashes per level. Charge exceeds 1 % for: MSTS-02, SSTS-01; photoelectron numbers do not. Cause not investigated.

## Flasher to p.e. through the full chain

![p.e. per flash](figures/flasher_chains.png)

Flasher simulated with simtools: obdeect emission up to the camera entrance against LightEmission, both followed by the sim_telarray camera. Pixel shares agree (reduced χ² 0.54–1.07).

A repeat of the SSTS SSFS comparison with unchanged settings does not agree: pixel-share p-value 0.0007, limit 0.001 (first run 0.02).

## Generic dish flasher: arrival-time width

![Arrival times](figures/flasher_dish_time.png)

ff-1m times take 6 values spaced 1/32 ns. Time RMS: ff-1m 0.0454 ns, obdeect 0.0437 ns, obdeect rounded to 1/32 ns 0.0448 ns. The -3.9 % difference reduces to -1.4 % after rounding (limit 3 %): within the limit once the time step of the reference file is applied. A known, unfixed sim_telarray LightEmission bug in the bunch times produces such a step.

## Limits of the tests

- Photon-number fluctuation: the model value is 0, so the RMS is 0 by construction.
- Blocked fractions have no reference; a comparison with the projected area of the obstructions is open. The NectarCam value is large; cause not investigated. The FlashCam request uses 400 nm and a 5.5° Lambertian profile.
- SST beam fit: a Gaussian does not describe a filled cone, hence the large χ²/ndf.
- Measured NectarCAM light front: σ = 0.1928 rad (11.05°). The light-front test compares with this measurement, not with sim_telarray.
- Flasher via secondary: the camera stage did not run; the outcome "agrees" covers the emission stage only.

## Reliability of the tests

- A deliberate error in the simulated data was detected in 17 tests: `cal.flasher.emission-lsfn`, `cal.flasher.emission-nectarcam`, `cal.flasher.emission-flashcam`, `cal.flasher.emission-ssfs`, `camera.flasher-lstn01-8.0.0`, `camera.flasher-lstn02-8.0.0`, `camera.flasher-lsts01-8.0.0`, `camera.flasher-mstn02-8.0.0`, `camera.flasher-msts02-8.0.0`, `camera.flasher-ssts01-8.0.0`, `camera.flasher-lstn01-7.0.0`, `cal.flasher.response-lstn01`, `cal.flasher.response-mstn02`, `cal.flasher.photons-lsfn`, `cal.flasher.photons-lsfs`, `cal.flasher.photons-nectarcam`, `cal.flasher.photons-flashcam`.
- A deliberate error says nothing where the test already differs without it: `cal.flasher.response-msts02`, `cal.flasher.response-ssts01`.
- For 21 of 40 tests no sensitivity test of the physics exists: either none is defined, or only the computed result was altered, which checks the comparison arithmetic and not the ability to see a simulation error.
- Reference self-test (sim_telarray with a second seed in place of obdeect) passed: `camera.flasher-lstn01-8.0.0`, `camera.flasher-lstn02-8.0.0`, `camera.flasher-lsts01-8.0.0`, `camera.flasher-mstn02-8.0.0`, `camera.flasher-msts02-8.0.0`, `camera.flasher-ssts01-8.0.0`, `camera.flasher-lstn01-7.0.0`, `cal.flasher.response-lstn01`, `cal.flasher.response-mstn02`, `cal.flasher.response-msts02`, `cal.flasher.response-ssts01`.

## Source files

Test definitions are linked in the summary table. Numbers and figures are read from the run directories `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release` (per test: `summary.json` with limits, `<identifier>/details.json` and work files). Page generator: `scripts/review/` and `scripts/review_reports.py`.
