# SST camera

SSTS-01, simulation models 8.0.0. Reference: the sim_telarray camera simulation fed with the same photons; candidate: the obdeect camera.

## Summary

| Plan | Test | Result | Reference self-test | Sensitivity test |
|---|---|---|---|---|
| CAL-FL-04 | Flat-field response at five levels | **differs** | passed | detected |
| CAM-02 | Flasher events | agrees | passed | detected |
| CAM-05 | Charge up to 5000 p.e. | **differs** | passed | detected |
| CAM-03 | Saturation and linearity | **did not run (error)** | error | none |
| CAM-01 | Single p.e. spectrum | **differs** | passed | missed |
| REQ-04 | Intensity resolution | **differs** | passed | detected |
| REQ-05 | Time resolution | **differs** | passed | detected |
| CAM-06 | Pulse-time spread, flash | agrees | passed | detected |
| CAM-02 | Pedestal with NSB | agrees | passed | detected |
| — | NSB pixel rate | agrees | passed | detected |
| — | NSB pixel rate against zenith angle | agrees | passed | detected |
| — | NSB ×5, ×20: pedestal and accidental rate | inconclusive (statistics) | inconclusive | detected |
| CAM-04 | Baseline with AC coupling | **differs** | failed | detected |
| CAM-08 | Moonlight operation | inconclusive (statistics) | passed | detected |
| CAM-07 | Pixel of each photon | **differs** | failed | detected |

## Flat-field response

LED flasher light, identical photons for both camera simulations: five light levels of 600 events (response test) and a 200-event run at one level. The read-out of the five levels is forced.

![camera response differences against light level](figures/camera-response.png)

- Photoelectrons: +0.60 to +0.71 % over the levels (accepted ±1 %).
- Integrated charge, levels with a 90 % interval reaching beyond ±1 %: -1.22 % ± 0.19 % at 1 p.e.; -1.09 % ± 0.07 % at 3 p.e.
- Trigger times of this test are not compared: with forced read-out sim_telarray reports the median photoelectron time, not a trigger time. See the trigger page.
- 200-event run: p.e. +0.65 %, charge +0.48 %, pulse width +0.14 % (accepted ±1, ±1, ±3 %).

## Large signals

Charge from 1 to 5000 p.e. per pixel (pulse shape deformation is modelled by neither tool).

![charge difference up to 5000 p.e.](figures/camera-range.png)

- Largest difference -0.99 % ± 0.16 % at 1 p.e. (accepted ±1 %): estimate inside the range, 90 % interval reaches beyond it.
- Limit of the test: the largest ADC sample is 38812 (obdeect) and 38875 (sim_telarray), below the clipping value 65535; **clipping is not tested**.
- **Cell saturation, linearity and transfer function (CAM-03): no result.** The test did not run: its highest light level exceeds the sim_telarray limit of photoelectrons per event, so the test definition has to be changed.

## Single photoelectron spectrum

Flat illumination, 10000 events; charge of every pixel and event.

![single photoelectron charge spectrum](figures/camera-spe.png)

- Mean light level: 0.34 p.e. per pixel and event (sim_telarray).
- **Mean charge differs: +2.15 % ± 0.18 %** (accepted ±1 %). Cause not investigated.
- Spectrum shape: smallest corrected p-value 0.057 (limit 0.001: agrees).
- Gain from photon statistics: -0.51 % (accepted ±1 %: agrees). Gain from the spectrum fit: +8.5 % ± 9.1 % (result: inconclusive (statistics)).
- The sensitivity test (obdeect charge × 0.98) was **missed** by the mean-charge check: the injected error reduced the measured difference into the accepted range.

## Intensity and time resolution

Flasher light of fixed intensity with night-sky background (NSB) of 40 and 750 MHz; resolution is the standard deviation over the mean of the pixel charge.

![intensity resolution against photons per pixel](figures/camera-resolution.png)

- Resolution: largest difference -2.64 % ± 0.36 % (accepted ±3 %): estimate inside the range, 90 % interval reaches beyond it.
- Mean charge: largest difference +0.99 % ± 0.05 % (accepted ±1 %): estimate inside the range, 90 % interval reaches beyond it.
- 40 events per condition and one realisation of the channel-to-channel spreads per tool; the quoted errors do not include the realisation-to-realisation scatter.

![pulse time spread differences](figures/camera-timing.png)

Points: obdeect − sim_telarray with 90 % interval; green: accepted range; orange squares: interval reaches beyond the range. Labels: spread of sim_telarray / obdeect.

**At 5 p.e. the pulse-time spread differs: 0.74 ns (obdeect) against 0.68 ns.** Both meet the requirement of < 2 ns. Higher light levels agree. Cause not investigated.

## Pedestal and night-sky background

Forced read-out without signal light at NSB 0, ×1, ×5 and ×20 of the nominal rate.

![pedestal RMS against NSB level](figures/camera-pedestal.png)

Pedestal RMS: largest difference 0.08 % (accepted ±2 %).

Pedestal mean differences at NSB 0, ×1, ×5, ×20 (ADC counts, accepted ±0.5): +0.01, +0.01, +0.01, +0.01.

Accidental trigger rate at moonlight NSB, worst threshold, obdeect − sim_telarray (accepted ±10 %): ×5: +300.0 % ± 316.2 %; ×20: +1.5 % ± 4.0 %. ×5: inconclusive (statistics). ×20: inconclusive (statistics).

![NSB pixel rate differences](figures/camera-nsb-rate.png)

Points: obdeect − sim_telarray with 90 % interval; green: accepted range; orange squares: interval reaches beyond the range. Rate derived from the pedestal variance; band ±2 % where the run states no range for a line.

The dark/moon ratio and reference-spectrum folding tests compare two simtools calculations and do not involve obdeect: see the atmosphere and site report.

## Baseline around a bright flash (AC coupling)

About 500 p.e. per pixel at NSB ×20; baseline shift against no NSB, before the pulse and after it.

| Window | sim_telarray (ADC) | obdeect (ADC) | Difference (ADC) |
|---|---|---|---|
| before the pulse | -3.20 | +0.02 | +3.22 ± 0.12 |
| after the pulse | +143.85 | +147.71 | +3.85 ± 0.53 |

**Both differences exceed ±0.5 ADC counts.** Before the pulse the shift is -3.20 ADC counts in sim_telarray and +0.02 in obdeect (zero expected with AC coupling). Cause not investigated. The reference self-test applies the same ±0.5 limit to the shift itself, which sim_telarray does not meet.

## Moonlight operation (NSB ×1, ×5, ×20)

Pedestal, accidental trigger rate and flash trigger fraction, threshold raised per level. Trigger runs set the random gain, efficiency, threshold and discriminator-width spreads to zero in both tools.

![moonlight differences per NSB level](figures/camera-moon.png)

Points: obdeect − sim_telarray with 90 % interval; green: accepted range; orange squares: interval reaches beyond the range.

Trigger fraction, accidental rate and pedestal mean agree at all levels. Not agreed: pedestal RMS at ×20 inconclusive (statistics), -0.15 % ± 0.64 %.

## Pixel of each photon on the curved focal surface

Same photon hits located by obdeect and sim_telarray, mirror scatter off.

**413323 of 1462003 photons (28.3 %) are assigned differently** (accepted 0.001 %). Not traced by obdeect: 1.1e-05 (accepted 1e-5), which also fails the reference self-test. The obdeect camera model used here has flat modules (see [optics page](optics.md#model-import)); whether this causes the mismatch has not been tested.

## Not simulated by either tool

Electrical and window-reflected cross talk, SiPM gain and efficiency drop under high NSB, recovery above saturation, angle dependence of the photon detection efficiency, pulse shape deformation. Agreement here says nothing about these effects; no test exists.

## Source files

| Test | Definition | Analysis code | Run directory name |
|---|---|---|---|
| Flat field | [flasher-response.json](../../cases/cal/flasher-response.json) | [camera_stimuli.py](../../src/obdeect_validation/adapters/camera_stimuli.py) | `cal.flasher.response-ssts01` |
| Flasher, single p.e., pedestal | [single-pe-8.0.0.json](../../cases/camera/single-pe-8.0.0.json) | [camera_stimuli.py](../../src/obdeect_validation/adapters/camera_stimuli.py) | `camera.flasher-ssts01-8.0.0`, `camera.single-pe-ssts01-8.0.0`, `camera.pedestal-nsb-ssts01-8.0.0-c*` |
| Linearity | [linearity-8.0.0.json](../../cases/camera/linearity-8.0.0.json) | [camera_stimuli.py](../../src/obdeect_validation/adapters/camera_stimuli.py) | `camera.linearity-ssts01-8.0.0-c*` |
| Range, resolution, timing, baseline, moonlight | [camera-moon-ssts01.json](../../cases/sst/camera-moon-ssts01.json) | [sst_camera.py](../../src/obdeect_validation/adapters/sst_camera.py) | `sst.camera.range-ssts01`, `sst.req.intensity-resolution-ssts01`, `sst.req.time-resolution-ssts01`, `sst.camera.ac-baseline-ssts01`, `sst.camera.moon-ssts01` |
| NSB rates | [nsb-pixel-rate.json](../../cases/site/nsb-pixel-rate.json) | [site_nsb_rate.py](../../src/obdeect_validation/adapters/site_nsb_rate.py) | `site.nsb.pixel-rate-ssts01`, `site.nsb.zenith-ssts01` |
| Pixel assignment | [camera-pixel-assignment-ssts01.json](../../cases/sst/camera-pixel-assignment-ssts01.json) | [sst_optics.py](../../src/obdeect_validation/adapters/sst_optics.py) | `sst.camera.pixel-assignment-ssts01` |

Run output: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release` (a later run replaces an earlier one per test).
