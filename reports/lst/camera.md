# LST camera

Camera-only comparison: obdeect camera model and sim_telarray (optics bypassed) receive the same photons.
Model 8.0.0, flasher-type light. Differences are obdeect relative to sim_telarray. Pedestal and pixel
tests use random numbers of their own in each tool.

## Summary

- **Light-guide angular response differs** for LSTN-01, LSTN-02 and LSTS-01: up to +0.64 %.
- **Single-p.e. mean charge differs** for LSTN-01, LSTN-02 and LSTS-01: +0.94 to +1.34 %.
- **Intensity resolution σ/mean at 1000 p.e. differs**, obdeect relative to sim_telarray: LSTN-01 -53 %; LSTN-02 +24 %; LSTS-01 +24 %.
- **Pixel-to-pixel spread differs** for LSTS-01.
- **Night-sky source preset of obdeect differs** from the pixel rate of the model: -12.8 % (LSTN-01).
- Pedestal mean and RMS, flasher charge, mean trigger time and quantum-efficiency groups agree.
- The trigger-time spread is 18 to 23 % larger in obdeect; no limit was applied.

"Value inside the limit, interval crosses it": the difference itself is within the accepted range,
its 90 % confidence interval is not entirely.

| Quantity (accepted range) | LSTN-01 | LSTN-02 | LSTS-01 |
|---|---|---|---|
| Single p.e.: mean charge (± 1 %) | +0.94 %, **differs** (value inside the limit, interval crosses it) | +1.34 %, **differs** | +1.34 %, **differs** |
| Single p.e.: fitted gain (± 1 %) | +1.7 %, inconclusive (statistics) | +4.7 %, inconclusive (statistics) | +4.7 %, inconclusive (statistics) |
| Single p.e.: gain from photon statistics (± 1 %) | -0.13 %, agrees | +0.16 %, agrees | +0.16 %, agrees |
| Flat field 1–1000 p.e.: charge (± 1 %) | +0.45 %, agrees | +0.38 %, agrees | +0.38 %, agrees |
| Flat field: intensity resolution σ/mean (± 3 %) | -53.1 %, **differs** | +23.8 %, **differs** | +23.8 %, **differs** |
| Flat field: low-gain pixel fraction (± 2 %) | -0.02 %, agrees | -0.07 %, agrees | -0.07 %, agrees |
| Flasher: photo-electrons (± 1 %) | -0.13 %, agrees | -0.15 %, agrees | -0.15 %, agrees |
| Flasher: charge (± 1 %) | +0.20 %, agrees | +0.17 %, agrees | +0.20 %, agrees |
| Flasher: pulse width (FWHM) (± 3 %) | +0.05 %, agrees | -0.01 %, agrees | -0.00 %, agrees |
| Pixel-to-pixel spread (± 5 %) | -1.01 %, agrees | +0.20 %, agrees | -4.90 %, **differs** (value inside the limit, interval crosses it) |
| Pedestal mean, nominal NSB (± 0.5 ADC) | +0.01 ADC, agrees | -0.01 ADC, agrees | +0.00 ADC, agrees |
| Pedestal RMS, nominal NSB (± 2 %) | +0.19 %, agrees | +0.05 %, agrees | -0.03 %, agrees |
| Mean trigger time (± 0.1 ns) | -0.05 ns, agrees | -0.03 ns, agrees | -0.03 ns, agrees |
| Low/high quantum-efficiency pixel ratio against the model (± 0.3 %, obdeect) | +0.08 %, agrees | +0.08 %, agrees | +0.08 %, agrees |
| Light-guide angular response (± 0.5 %) | +0.64 %, **differs** | +0.62 %, **differs** | +0.62 %, **differs** |

## Single photo-electron response

Set-up: 10000 events, about 0.26 p.e. per pixel, no night-sky background, forced readout.

![Pixel charge spectra](figures/camera-single-pe.png)

Findings:

- Mean charge difference (90 % interval, %): LSTN-01 +0.72 to +1.16; LSTN-02 +1.04 to +1.64; LSTS-01 +1.04 to +1.64; accepted ± 1 %. Cause not investigated.
- Sensitivity test misses for LSTN-02 and LSTS-01: with the introduced error the mean-charge difference is -0.69 %, inside the accepted range. The error offsets the existing difference.
- The stored pixel charges of LSTN-02 and LSTS-01 are identical event by event. They are one measurement, not two.
- The fitted gain is inconclusive for all telescopes: its statistical error exceeds the accepted range.
- Spectrum shape test (smallest corrected p-value): 0.029, 0.146, 0.146; limit 0.001.

Limits: reference self-test exactly zero (identical runs): no information. Sensitivity test (obdeect charge × 0.98 after the simulation): **not detected** in `camera.single-pe-lstn02-8.0.0`, `camera.single-pe-lsts01-8.0.0`.

## Linearity, resolution and gain switching

Set-up: flat field at 1, 10, 100, 1000 p.e. per pixel, forced readout. The planned 3000 p.e. level was not run.
Upper panels: difference with 90 % interval and accepted range. Lower panels: both tools.

![Linearity, resolution and low-gain fraction](figures/camera-linearity.png)

Findings:

- Charge and photo-electrons stay inside the accepted range at all levels.
- obdeect gives the same resolution for LSTN-02 and LSTS-01 at all levels, sim_telarray only at the highest; their flat-field rows in the summary table are not independent.
- Resolution at 1000 p.e., sim_telarray / obdeect (%): LSTN-01 0.080 / 0.038; LSTN-02 0.048 / 0.060; LSTS-01 0.048 / 0.060. Cause not investigated.
- High-gain samples clipped in one tool only, at 100 and 1000 p.e. (1855 pixels per event): LSTN-01 6.75e+05 and 1.91e+06; LSTN-02 5.79e+05 and 2.12e+06; LSTS-01 5.79e+05 and 2.12e+06. The plan asks for none; no limit is applied. Cause not investigated.
- Trigger times recorded in this forced-readout run differ by 0.08 to 7.06 ns (all three telescopes, obdeect relative to sim_telarray). No limit is applied; this is not the trigger-time test. Cause not investigated.
- Flat field 1–100 p.e., LSTN-01, calibration set-up: largest charge difference +0.12 %, agrees.

Limits: reference self-test exactly zero (identical runs): no information. Sensitivity test (obdeect charge × 0.98 after the simulation): detected in all runs.

## Pedestals and night-sky background

Set-up: forced readout, no light, night-sky background (NSB) off, nominal, ×3 and ×10.

![Pedestal RMS and differences against NSB level](figures/camera-pedestal.png)

| Telescope | Baseline shift at 10 × NSB, sim / obdeect (ADC) | Fraction of pulses ≥ 4 p.e., sim / obdeect | RMS without NSB, sim / obdeect (ADC) | Outcome |
|---|---|---|---|---|
| LSTN-01 | 0.300 / 0.282 | 1.85e-04 / 1.97e-04 | 6.75 / 6.72 | agrees |
| LSTN-02 | 0.205 / 0.197 | 2.47e-04 / 2.31e-04 | 6.74 / 6.72 | agrees |
| LSTS-01 | 0.227 / 0.232 | 2.33e-04 / 2.31e-04 | 6.74 / 6.75 | agrees |

Model 7.0.0, LSTN-01: inconclusive (statistics). Reference self-test: exactly zero (identical runs): no information.
Sensitivity test (obdeect ADC × 0.98): detected in all runs.

## Pixel-to-pixel spread and trigger timing

Upper row: mean charge of each pixel under flat illumination. Lower row: trigger time of 200 flasher events.

![Pixel charge spread and trigger-time distributions](figures/camera-pixels-timing.png)

Trigger-time spread (RMS, ns). The test limits the mean only; the planned 3 % limit on the spread was not applied.

| Telescope | sim_telarray | obdeect | Difference | Same-distribution p-value (Anderson–Darling) |
|---|---|---|---|---|
| LSTN-01 | 0.118 | 0.143 | +21 % | ≤ 0.001 |
| LSTN-02 | 0.104 | 0.128 | +23 % | 0.0034 |
| LSTS-01 | 0.102 | 0.121 | +18 % | 0.0037 |

Sensitivity tests: 1.2 × charge on every second pixel, detected in all runs; trigger time shifted by 0.3 ns, detected in all runs.

## Light-guide angular response

Set-up: parallel light on every pixel at fixed incidence angles; response relative to normal incidence.

![Response against incidence angle](figures/camera-light-guide.png)

obdeect responds more than sim_telarray at all angles. Outside the accepted range: LSTN-01 at 10, 15, 25 deg; LSTN-02 at 10, 15, 25 deg; LSTS-01 at 10, 15, 25 deg. Cause not investigated.
Reference self-test: agrees. Sensitivity test: detected in all runs.

## Further camera tests

| Test | Result | Outcome |
|---|---|---|
| LSTS-01 to 04, 3000 gamma showers (model 7.0.0): photo-electrons, image size | -0.38 %, +0.40 % | agrees |
| Model 7.0.0, LSTN-01 flasher: charge | +0.08 % | agrees |
| Model 7.0.0, LSTN-01 mean trigger time | -0.051 ns | agrees |
| Calibration light from the dish centre: fraction blocked by the camera (LSTN-01) | 10.8 % | reported, no limit |
| Single-photo-electron time resolution (requirement method) | not implemented | not run |

## Night-sky background rate (LSTN-01)

| Comparison | Difference | Outcome |
|---|---|---|
| Pixel rate from the pedestal variance, zenith 20 deg | +0.27 % | agrees |
| Zenith scaling of the rate, 60 deg | +0.47 % | agrees |
| Spectral folding against the reference | -0.64 % | agrees |
| Moonlight over dark sky | +0.00 % | agrees |
| Preset source rate against the model rate | -12.82 % | **differs** |

Preset source: 0.204 GHz per pixel; model value 0.234 GHz. This compares obdeect with the model, not with sim_telarray. Cause not investigated.

## Source files

Run output under `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`: `gate/<test>/<test>/` (comparison), `null/` (reference self-test),
`injection/` (sensitivity test). Figures and tables are built by [lst.py](../../scripts/review/lst.py).

Analysis code: [camera_stimuli.py](../../src/obdeect_validation/adapters/camera_stimuli.py), [camera_flasher.py](../../src/obdeect_validation/adapters/camera_flasher.py), [camera_timing.py](../../src/obdeect_validation/adapters/camera_timing.py), [camera_pixel_tests.py](../../src/obdeect_validation/adapters/camera_pixel_tests.py), [camera_shower.py](../../src/obdeect_validation/adapters/camera_shower.py).

Settings, limits and test names:

- [flasher-blocked-lst.json](../../cases/cal/flasher-blocked-lst.json): `cal.flasher.blocked-lst`
- [flasher-response.json](../../cases/cal/flasher-response.json): `cal.flasher.response-lstn01`
- [flasher-8.0.0.json](../../cases/camera/flasher-8.0.0.json): `camera.flasher-lstn01-8.0.0`, `camera.flasher-lstn02-8.0.0`, `camera.flasher-lsts01-8.0.0`, `camera.flasher-lstn01-7.0.0`
- [light-guide-angle-8.0.0.json](../../cases/camera/light-guide-angle-8.0.0.json): `lst.cam.light-guide-angle-lstn01-8.0.0`, `lst.cam.light-guide-angle-lstn02-8.0.0`, `lst.cam.light-guide-angle-lsts01-8.0.0`
- [linearity-8.0.0.json](../../cases/camera/linearity-8.0.0.json): `camera.linearity-lstn01-8.0.0`, `camera.linearity-lstn02-8.0.0`, `camera.linearity-lsts01-8.0.0`
- [pedestal-nsb-8.0.0.json](../../cases/camera/pedestal-nsb-8.0.0.json): `camera.pedestal-nsb-lstn01-8.0.0`, `camera.pedestal-nsb-lstn02-8.0.0`, `camera.pedestal-nsb-lsts01-8.0.0`, `camera.pedestal-nsb-lstn01-7.0.0`
- [pixel-flat-8.0.0.json](../../cases/camera/pixel-flat-8.0.0.json): `camera.pixel-flat-lstn01-8.0.0`, `camera.pixel-flat-lstn02-8.0.0`, `camera.pixel-flat-lsts01-8.0.0`
- [qe-groups-8.0.0.json](../../cases/camera/qe-groups-8.0.0.json): `lst.cam.qe-groups-lstn01-8.0.0`, `lst.cam.qe-groups-lstn02-8.0.0`, `lst.cam.qe-groups-lsts01-8.0.0`
- [shower-lsts-release.json](../../cases/camera/shower-lsts-release.json): `camera.shower-lsts-release`
- [single-pe-8.0.0.json](../../cases/camera/single-pe-8.0.0.json): `camera.single-pe-lstn01-8.0.0`, `camera.single-pe-lstn02-8.0.0`, `camera.single-pe-lsts01-8.0.0`
- [timing-8.0.0.json](../../cases/camera/timing-8.0.0.json): `camera.timing-lstn01-8.0.0`, `camera.timing-lstn02-8.0.0`, `camera.timing-lsts01-8.0.0`, `camera.timing-lstn01-7.0.0`
- [nsb-dark-moon.json](../../cases/site/nsb-dark-moon.json): `site.nsb.dark-moon-lstn01`
- [nsb-pixel-rate.json](../../cases/site/nsb-pixel-rate.json): `site.nsb.pixel-rate-lstn01`
- [nsb-source-preset.json](../../cases/site/nsb-source-preset.json): `site.nsb.source-preset-lstn01`
- [nsb-spectral-folding.json](../../cases/site/nsb-spectral-folding.json): `site.nsb.spectral-folding-lstn01`
- [nsb-zenith.json](../../cases/site/nsb-zenith.json): `site.nsb.zenith-lstn01`
