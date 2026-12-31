# MST NectarCam: camera

Camera of MSTN-02 (MSTx-NectarCam), simulation models 8.0.0. obdeect camera simulation against sim_telarray with the optics bypassed: both receive the same photons. The random noise is drawn independently in the two tools.

## Principal findings

- **Single photo-electron charge differs:** obdeect is +1.47 % from sim_telarray (accepted ± 1 %). Cause not investigated.
- **Intensity resolution (relative) differs:** -9.5 % (obdeect relative to sim_telarray) at 100 photo-electrons.
- 38 results: 2 differ, 1 inconclusive, 27 agree, 5 reported without limit, 3 not run or not possible.

## Single photo-electron response

Uniform light of 0.3 photo-electrons per pixel, 10000 events, high gain.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Mean integrated charge | +1.47 % (+1.18 to +1.77) | ±1 % | **differs** |
| Charge spectrum: smallest p-value of the distribution test | 0.9296 | ≥ 0.001 | agrees |
| Gain from a two-Gaussian fit of the spectrum | +6.99 % (-6.88 to +20.87) | ±1 % | inconclusive (statistics) |
| Gain from photon statistics | +0.06 % (-0.25 to +0.38) | ±1 % | agrees |
| Fitted gain, sim_telarray and obdeect (measured 56–58 ADC counts) | 47.29 and 50.59 ADC counts per photo-electron | no limit | reported, no limit |

![Charge spectrum of the single photo-electron run](figures/single-pe.png)

Limits of the test: the charge integrated over the readout window shows one broad distribution without a separate single photo-electron peak. The two-Gaussian gain fit is weakly constrained and its gains are not a measurement. Lower panel: bins with more than 200 entries, approximate counting errors.

## Pedestals under night-sky background

Forced readout of the camera without light and with night-sky background at multiples of the nominal rate, 1000 events per level.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Pedestal mean, without background | +0.08 ADC counts (+0.08 to +0.09) | ±0.5 ADC counts | agrees |
| Pedestal rms, without background | -0.02 % (-0.30 to +0.25) | ±2 % | agrees |
| Pedestal mean, 1 × nominal background | +0.08 ADC counts (+0.07 to +0.10) | ±0.5 ADC counts | agrees |
| Pedestal rms, 1 × nominal background | -0.00 % (-0.65 to +0.64) | ±2 % | agrees |
| Pedestal mean, 3 × nominal background | +0.08 ADC counts (+0.05 to +0.11) | ±0.5 ADC counts | agrees |
| Pedestal rms, 3 × nominal background | -0.20 % (-0.92 to +0.52) | ±2 % | agrees |
| Pedestal mean, 10 × nominal background | +0.10 ADC counts (+0.04 to +0.15) | ±0.5 ADC counts | agrees |
| Pedestal rms, 10 × nominal background | +0.03 % (-0.54 to +0.61) | ±2 % | agrees |
| obdeect baseline shift at 1 × background (AC coupling) | +0.01 ADC counts | 0 ± 0.5 ADC counts | agrees |
| obdeect baseline shift at 3 × background (AC coupling) | +0.07 ADC counts | 0 ± 0.5 ADC counts | agrees |
| obdeect baseline shift at 10 × background (AC coupling) | +0.17 ADC counts | 0 ± 0.5 ADC counts | agrees |

![Pedestal rms and differences against background rate](figures/pedestal.png)

- Pedestal rms rises from 3.6 to 44.0 ADC counts (sim_telarray) between no and 10 × nominal background.

## Linearity, gain channels and intensity resolution

Flat-field flashes of 1, 10, 100 and 1000 photo-electrons per pixel, 504 events each, read out with a forced trigger. Intensity resolution: rms over mean of the summed camera charge per event. Each row gives the level with the worst result.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Integrated charge, at 1 p.e. per pixel | +0.22 % (-0.15 to +0.59) | ±1 % | agrees |
| Intensity resolution (relative), at 100 p.e. per pixel | -9.54 % (-15.16 to -3.93) | ±3 % | **differs** |
| Fraction of pixels switched to low gain, at 100 p.e. per pixel | -0.20 % (-0.24 to -0.15) | ±2 % | agrees |
| Deviation of the transfer function from a straight line | -0.01 % (-0.14 to +0.13) | ±3 % | agrees |
| High-gain to low-gain charge ratio | +0.01 % (-0.08 to +0.10) | ±0.5 % | agrees |
| High-gain to low-gain ratio, sim_telarray and obdeect (measured 13.1) | 13.98 and 13.98 | no limit | reported, no limit |
| High-gain samples at 4095 counts in one tool only (100 and 1000 photo-electrons) | 524442 and 3791653 | no limit applied (plan: exact) | reported, no limit |
| Pixel events with clipped high gain, sim_telarray / obdeect (100 and 1000 photo-electrons) | 14.1 % / 13.9 % and 58.8 % / 58.8 % | no limit | reported, no limit |
| Linearity and timing against front-end board measurements | not implemented |  | not run |
| Linearity ranges of the requirement (high gain 0.04–400, low gain 20–3000 p.e.) | not implemented |  | not run |
| Single-pixel time resolution against intensity (requirement < 1 ns) | not implemented |  | not run |

![Charge difference and intensity resolution](figures/linearity.png)

- No trigger time is tested here. The readout reference times recorded for the forced readout differ by 3.3–8.9 ns between the tools. Whether both readout windows cover the same part of the pulse was not checked.
- The obdeect intensity resolution differs from that of sim_telarray by -10 to +4 % over the four intensities. The self-comparison of this test compares one sim_telarray run with itself, so the difference between two independent sim_telarray runs is not known. Cause not investigated.

## Flasher and flat-field response

Same photons on the camera in both tools: a flasher run of 200 events, and the response to the flat-field calibration light.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Flasher: photo-electrons | -0.20 % (-0.25 to -0.14) | ±1 % | agrees |
| Flasher: integrated charge | +0.19 % (+0.12 to +0.25) | ±1 % | agrees |
| Flasher: pulse width (FWHM) | +0.07 % (+0.03 to +0.12) | ±3 % | agrees |
| Flasher: pixels without signal in one tool only | 0 | ±0 | agrees |
| Flasher: difference in event count | 0 | ±0 | agrees |
| Flat-field light: integrated charge, worst intensity | +0.28 % (+0.13 to +0.43) | ±1 % | agrees |
| Flat-field coefficients: mean | -0.0000 (-0.0008 to +0.0008) | ±0.01 | agrees |
| Flat-field coefficients: spread | -1.02 % (-2.77 to +0.73) | ±5 % | agrees |
| Flat-field coefficients: p-value of the distribution test | 0.2500 | ≥ 0.001 | agrees |
| Pixel-to-pixel charge spread | +0.68 % (-0.45 to +1.80) | ±5 % | agrees |
| Pixel-to-pixel spread, sim_telarray and obdeect (measured coefficient spread 2 %) | 2.01 % and 2.02 % | no limit | reported, no limit |

The implementation of the distribution test reports no p-value above 0.25.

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
| Flat-field light front shape | agrees |

Sources: [nsb-spectral-folding.json](../../cases/site/nsb-spectral-folding.json), [flasher-emission.json](../../cases/cal/flasher-emission.json).

## Test reliability

- Self-comparison of sim_telarray gives exactly zero, so it carries no information on random scatter: Mean integrated charge; Gain from a two-Gaussian fit of the spectrum; Gain from photon statistics; pedestal mean; pedestal rms; integrated charge; intensity resolution (relative); fraction of pixels switched to low gain; Deviation of the transfer function from a straight line; Flat-field light: integrated charge, worst intensity; Pixel-to-pixel charge spread.
- **Introduced error not detected**: Mean integrated charge; Gain from a two-Gaussian fit of the spectrum; Deviation of the transfer function from a straight line; flasher response; Flat-field coefficients: mean.

## Source files

- [single-pe-8.0.0.json](../../cases/camera/single-pe-8.0.0.json), [camera_methods.py](../../src/obdeect_validation/adapters/camera_methods.py), [pedestal-nsb-8.0.0.json](../../cases/camera/pedestal-nsb-8.0.0.json), [camera_stimuli.py](../../src/obdeect_validation/adapters/camera_stimuli.py), [linearity-8.0.0.json](../../cases/camera/linearity-8.0.0.json), [camera_event_data.py](../../src/obdeect_validation/adapters/camera_event_data.py), [flatfield-coefficients-8.0.0.json](../../cases/camera/flatfield-coefficients-8.0.0.json), [pixel-flat-8.0.0.json](../../cases/camera/pixel-flat-8.0.0.json), [flasher-8.0.0.json](../../cases/camera/flasher-8.0.0.json), [flasher-response.json](../../cases/cal/flasher-response.json)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`
