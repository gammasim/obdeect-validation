# MST FlashCam: camera

Camera of MSTS-02 (MSTx-FlashCam), simulation models 8.0.0. obdeect camera simulation against sim_telarray with the optics bypassed: both receive the same photons. The random noise is drawn independently in the two tools.

## Principal findings

- **Pedestal test did not run:** sim_telarray had no pixel enabled for trigger at 30 × nominal night-sky background; no pedestal result at any level.
- **Integrated charge differs:** +1.6 % (obdeect relative to sim_telarray) at 10 photo-electrons.
- **Intensity resolution (relative) differs:** -29.1 % (obdeect relative to sim_telarray) at 1000 photo-electrons.
- Trigger times in the flat-field runs differ by 5.9–10.8 ns (reported without limit).
- **Charge response to flat-field calibration light differs:** +1.80 % (accepted ± 1 %).
- 27 results: 3 differ, 1 did not run, 1 inconclusive, 20 agree, 1 reported without limit, 1 not run or not possible.

## Single photo-electron response

Uniform light of 0.31 photo-electrons per pixel, 10000 events, high gain.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Mean integrated charge | +0.21 % (+0.11 to +0.32) | ±1 % | agrees |
| Charge spectrum: smallest p-value of the distribution test | 0.0332 | ≥ 0.001 | agrees |
| Gain from a two-Gaussian fit of the spectrum | -0.01 % (-0.36 to +0.35) | ±1 % | agrees |
| Gain from photon statistics | -0.03 % (-0.11 to +0.06) | ±1 % | agrees |
| Fitted gain, sim_telarray and obdeect | 55.46 and 55.46 ADC counts per photo-electron | no limit | reported, no limit |

![Charge spectrum of the single photo-electron run](figures/single-pe.png)

Limits of the test: the charge integrated over the readout window shows one broad distribution without a separate single photo-electron peak, so the two-Gaussian gain fit is weakly constrained. Lower panel: bins with more than 200 entries, approximate counting errors.

## Pedestals under night-sky background

Forced readout of the camera without light and with night-sky background at 1, 3 and 10 times the nominal rate, 1000 events per level.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Pedestal mean and rms, all night-sky levels | no result | ±0.5 ADC, ±2 % | **did not run (error)** |

**The test produced no result.** In both parts of the run, sim_telarray stopped at the 30 × nominal level. Its log states:

    No pixels enabled for trigger in telescope 1.
    Check the nightsky backgrounds and current limits.

No level of this test, including those below 30 ×, was evaluated. The DC-coupled baseline rise with background (FC-CAM-02) is untested.

## Linearity, gain channels and intensity resolution

Flat-field flashes of 1, 10, 100 and 1000 photo-electrons per pixel, 504 events each. Intensity resolution: rms over mean of the summed camera charge per event. Each row gives the level with the worst result.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Integrated charge, at 10 p.e. per pixel | +1.58 % (+1.51 to +1.65) | ±1 % | **differs** |
| Intensity resolution (relative), at 1000 p.e. per pixel | -29.09 % (-32.42 to -25.77) | ±3 % | **differs** |
| Deviation of the transfer function from a straight line | -0.06 % (-0.19 to +0.08) | ±3 % | agrees |
| Clipping at the 16-bit limit (65535 counts) | not reached and not compared | exact | not run |

![Charge difference, intensity resolution and trigger time](figures/linearity.png)

- **Trigger times of the flat-field runs differ by 5.9–10.8 ns, depending on intensity.** No limit is applied here; the dedicated trigger-time test (trigger page) uses a different time definition and does not show this difference. Cause not investigated.
- The obdeect intensity resolution is smaller than that of sim_telarray by up to 29 %. The self-comparison uses identical seeds, so the difference between two independent sim_telarray runs is not known. Cause not investigated.

## Flasher and flat-field response

Same photons on the camera in both tools: a flasher run of 200 events, and the response to the flat-field calibration light at 1 to 100 photo-electrons.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Flasher: photo-electrons | +0.11 % (+0.05 to +0.17) | ±1 % | agrees |
| Flasher: integrated charge | +0.15 % (+0.07 to +0.22) | ±1 % | agrees |
| Flasher: pulse width (FWHM) | +0.03 % (-0.16 to +0.23) | ±3 % | agrees |
| Flasher: pixels without signal in one tool only | 0 | ±0 | agrees |
| Flasher: difference in event count | 0 | ±0 | agrees |
| Flat-field light: integrated charge, worst intensity | +1.80 % (+1.68 to +1.92) | ±1 % | **differs** |

## Sampling and pixel timing

250 MHz sampling of the pulse, per-pixel transit-time offsets and the arrival time of flashes of 5 to 200 photo-electrons.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Samples against the model pulse table, largest relative residual | 0.0000 | ≤ 1e-6 | agrees |
| Transit-time offsets: mean | -0.000 ns (-0.003 to +0.002) | ±0.1 ns | agrees |
| Transit-time offsets: spread | -0.44 % (-1.25 to +0.38) | ±3 % | agrees |
| Transit-time offsets: p-value of the distribution test | 0.2500 | ≥ 0.001 | agrees |
| Offsets after compensation: mean | +0.000 ns (-0.002 to +0.002) | ±0.1 ns | agrees |
| Offsets after compensation: spread | +0.11 % (-0.60 to +0.82) | ±3 % | agrees |
| Offsets after compensation: p-value of the distribution test | 0.2500 | ≥ 0.001 | agrees |
| Peak time of the highest sample: mean | -0.054 ns (-0.112 to +0.003) | ±0.1 ns | inconclusive (statistics) |
| Peak time of the highest sample: rms | -0.55 % (-1.48 to +0.39) | ±3 % | agrees |
| Pulse-fit time: mean | -0.036 ns (-0.074 to +0.002) | ±0.1 ns | agrees |
| Pulse-fit time: rms | -0.95 % (-1.73 to -0.16) | ±3 % | agrees |

![Arrival-time spread and mean difference](figures/peak-time.png)

## Night-sky and calibration-source inputs

Tests with this telescope or camera that belong to the atmosphere and calibration reports. Outcome only; not counted on this page.

| Test | Result |
|---|---|
| Night-sky spectrum folded with the efficiency | agrees |
| Night-sky rate per pixel | agrees |
| Night-sky rate with moon | agrees |
| Night-sky rate against zenith angle | agrees |
| Flasher emission | agrees |
| Flasher photon numbers | agrees |
| Flasher with blocked dish | reported, no limit |
| Flasher simulation chain of simtools | agrees |

Sources: [nsb-spectral-folding.json](../../cases/site/nsb-spectral-folding.json), [flasher-emission.json](../../cases/cal/flasher-emission.json).

## Test reliability

- Self-comparison of sim_telarray gives exactly zero, so it carries no information on random scatter: Mean integrated charge; Gain from a two-Gaussian fit of the spectrum; Gain from photon statistics; integrated charge; intensity resolution (relative); Deviation of the transfer function from a straight line; Flat-field light: integrated charge, worst intensity.
- Self-comparison of sim_telarray inconclusive: Peak time of the highest sample: mean.
- **Introduced error not detected**: Deviation of the transfer function from a straight line; flasher response; Transit-time offsets: mean; Offsets after compensation: mean; Peak time of the highest sample: rms; Pulse-fit time: rms.

## Source files

- [single-pe-8.0.0.json](../../cases/camera/single-pe-8.0.0.json), [camera_methods.py](../../src/obdeect_validation/adapters/camera_methods.py), [pedestal-nsb-8.0.0.json](../../cases/camera/pedestal-nsb-8.0.0.json), [camera_stimuli.py](../../src/obdeect_validation/adapters/camera_stimuli.py), [linearity-8.0.0.json](../../cases/camera/linearity-8.0.0.json), [camera_event_data.py](../../src/obdeect_validation/adapters/camera_event_data.py), [flasher-8.0.0.json](../../cases/camera/flasher-8.0.0.json), [flasher-response.json](../../cases/cal/flasher-response.json), [pulse-sampling-8.0.0.json](../../cases/camera/pulse-sampling-8.0.0.json), [time-offsets-8.0.0.json](../../cases/camera/time-offsets-8.0.0.json), [transit-compensation-8.0.0.json](../../cases/camera/transit-compensation-8.0.0.json), [peak-time-8.0.0.json](../../cases/camera/peak-time-8.0.0.json)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full14-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full14-dev`
