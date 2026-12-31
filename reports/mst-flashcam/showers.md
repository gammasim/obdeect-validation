# MST FlashCam: air showers

Cherenkov light of simulated air showers through MSTS telescopes (MSTx-FlashCam), simulation models 8.0.0. Only the obdeect optics is tested here.

## Principal findings

- These tests cover the obdeect optics only; the camera is simulated by sim_telarray.
- **Image width (mean) of shower images differs:** +1.9 % (gamma rays, 20°), +2.9 % (protons, 20°).
- obdeect images are wider (+1.4 to +2.9 %) and longer (+1.1 to +1.5 %) than sim_telarray images in all 3 data sets (90 % intervals above zero). Cause not investigated.
- **Data sets below the planned minimum of 1600 images:** protons, 20° (1356). 3 of their 4 image quantities are inconclusive.
- **sim_telarray compared with itself differs** in: Image size (mean), gamma rays, 40°.
- Photo-electrons per gamma-ray image (MSTS-01): -0.08 % (-0.21 to +0.04, accepted ±1 %).
- 26 results: 2 differ, 7 inconclusive, 10 agree, 6 reported without limit, 1 not run or not possible.

## Image parameters of air showers

Simulated showers through MSTS-02: photons traced by obdeect or by sim_telarray, camera simulated by sim_telarray in both. Same image cleaning (8 and 4 photo-electrons) and Hillas analysis. Images per data set: gamma rays, 20°: 2988, gamma rays, 40°: 1998, protons, 20°: 1356.
Table: obdeect − sim_telarray (90 % interval).

| Quantity | Accepted | Gamma rays, 20° | Gamma rays, 40° | Protons, 20° |
|---|---|---|---|---|
| Image size (mean) | ±1 % | +0.48 % (+0.25 to +0.71): agrees | +0.44 % (+0.08 to +0.81): agrees | +0.91 % (+0.48 to +1.35): inconclusive (statistics) |
| Image width (mean) | ±1 % | +1.91 % (+1.41 to +2.41): **differs** | +1.37 % (+0.79 to +1.96): inconclusive (statistics) | +2.87 % (+1.86 to +3.88): **differs** |
| Image length (mean) | ±1 % | +1.53 % (+0.99 to +2.08): inconclusive (statistics) | +1.07 % (+0.44 to +1.70): inconclusive (statistics) | +1.53 % (+0.73 to +2.32): inconclusive (statistics) |
| Time gradient (ns/deg) | ±0.13 | 0.0486 (+0.0145 to +0.0826): agrees | 0.0036 (-0.0662 to +0.0734): inconclusive (statistics) | 0.0722 (-0.0347 to +0.1791): inconclusive (statistics) |
| Parameter distributions: smallest p-value | ≥ 0.001 | 0.1113: agrees | 0.1862: agrees | 1.0000: agrees |
| Skewness (absolute difference) | no limit | 0.0163: reported, no limit | -0.0068: reported, no limit | 0.0058: reported, no limit |
| Triggered fraction of showers | no limit | 0.0000: reported, no limit | 0.0000: reported, no limit | -0.0040: reported, no limit |

- Gamma rays, 60°: not run for FlashCam.

![Difference of the image parameters with 90 % intervals; accepted range shaded](figures/hillas-differences.png)

![Distributions of size, width and length](figures/hillas-distributions.png)

Limits of the test: the obdeect camera simulation is not part of it; the atmosphere is replaced by full transmission in both tools. The introduced error removes 2 % of the obdeect photo-electrons.

## Photo-electrons per shower image

Gamma rays at 20°, MSTS-01: obdeect optics followed by the sim_telarray camera, against sim_telarray for the whole chain.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Photo-electrons per image (mean) | -0.08 % (-0.21 to +0.04) | ±1 % | agrees |
| Mean arrival time | +0.020 ns (+0.015 to +0.025) | ±0.1 ns | agrees |
| Camera trigger probability | 0.0000 (+0.0000 to +0.0000) | ±0.02 | agrees |
| Pixel-by-pixel image difference (reduced χ²) | 1.1495 | ≤ 2 | agrees |

The limit of the pixel-by-pixel χ² is a provisional upper bound; it was not derived from a comparison of sim_telarray with itself.

![Photo-electrons per image in both tools](figures/chain-photoelectrons.png)

2988 images. The right panel omits the 2 % largest differences.

## Test reliability

- Self-comparison of sim_telarray gives exactly zero, so it carries no information on random scatter: Camera trigger probability.
- Self-comparison of sim_telarray inconclusive: Image width (mean), gamma rays, 20°; Image width (mean), gamma rays, 40°; Image width (mean), protons, 20°; Image length (mean), gamma rays, 20°; Image length (mean), gamma rays, 40°; Image length (mean), protons, 20°; Time gradient (ns/deg), gamma rays, 40°; Time gradient (ns/deg), protons, 20°.
- **Self-comparison of sim_telarray differs**: Image size (mean), gamma rays, 40°.
- **Introduced error not detected**: Time gradient (ns/deg), gamma rays, 20°; Time gradient (ns/deg), gamma rays, 40°; Time gradient (ns/deg), protons, 20°; Parameter distributions: smallest p-value, protons, 20°; Camera trigger probability; Pixel-by-pixel image difference (reduced χ²).

## Source files

- [hillas-8.0.0.json](../../cases/mst/hillas-8.0.0.json), [shower_chain_params.py](../../src/obdeect_validation/adapters/shower_chain_params.py), [optics-bypass1.json](../../cases/chain/optics-bypass1.json), [chain_optics.py](../../src/obdeect_validation/adapters/chain_optics.py)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`
