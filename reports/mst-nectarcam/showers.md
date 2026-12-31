# MST NectarCam: air showers

Cherenkov light of simulated air showers through MSTN telescopes (MSTx-NectarCam), simulation models 8.0.0. Only the obdeect optics is tested here.

## Principal findings

- These tests cover the obdeect optics only; the camera is simulated by sim_telarray.
- **Data sets below the planned minimum of 1600 images:** gamma rays, 20° (99). 4 of their 4 image quantities are inconclusive.
- Photo-electrons per gamma-ray image (MSTN-01): +0.09 % (-0.51 to +0.69, accepted ±1 %).
- 14 results: 6 inconclusive, 3 agree, 2 reported without limit, 3 not run or not possible.

## Image parameters of air showers

Simulated showers through MSTN-02: photons traced by obdeect or by sim_telarray, camera simulated by sim_telarray in both. Same image cleaning (8 and 4 photo-electrons) and Hillas analysis. Images per data set: gamma rays, 20°: 99.
Table: obdeect − sim_telarray (90 % interval).

| Quantity | Accepted | Gamma rays, 20° |
|---|---|---|
| Image size (mean) | ±1 % | +1.04 % (-0.31 to +2.39): inconclusive (statistics) |
| Image width (mean) | ±1 % | +1.24 % (-0.98 to +3.45): inconclusive (statistics) |
| Image length (mean) | ±1 % | +2.32 % (-0.63 to +5.28): inconclusive (statistics) |
| Time gradient (ns/deg) | ±0.13 | 0.0763 (-0.0639 to +0.2165): inconclusive (statistics) |
| Parameter distributions: smallest p-value | ≥ 0.001 | 1.0000: agrees |
| Skewness (absolute difference) | no limit | -0.0021: reported, no limit |
| Triggered fraction of showers | no limit | 0.0100: reported, no limit |

- Gamma rays, 40°: not run for NectarCam.
- Protons, 20°: not run for NectarCam.
- Gamma rays, 60°: not run for NectarCam.

![Difference of the image parameters with 90 % intervals; accepted range shaded](figures/hillas-differences.png)

![Distributions of size, width and length](figures/hillas-distributions.png)

Limits of the test: the obdeect camera simulation is not part of it; the atmosphere is replaced by full transmission in both tools. The introduced error removes 2 % of the obdeect photo-electrons.

## Photo-electrons per shower image

Gamma rays at 20°, MSTN-01: obdeect optics followed by the sim_telarray camera, against sim_telarray for the whole chain.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Photo-electrons per image (mean) | +0.09 % (-0.51 to +0.69) | ±1 % | inconclusive (statistics) |
| Mean arrival time | +0.005 ns (-0.031 to +0.041) | ±0.1 ns | agrees |
| Camera trigger probability | 0.0000 (-0.0233 to +0.0233) | ±0.02 | inconclusive (statistics) |
| Pixel-by-pixel image difference (reduced χ²) | 1.1714 | ≤ 2 | agrees |

The limit of the pixel-by-pixel χ² is a provisional upper bound; it was not derived from a comparison of sim_telarray with itself.

![Photo-electrons per image in both tools](figures/chain-photoelectrons.png)

98 images. The right panel omits the 2 % largest differences.

## Test reliability

- Self-comparison of sim_telarray inconclusive: Image size (mean), gamma rays, 20°; Image width (mean), gamma rays, 20°; Image length (mean), gamma rays, 20°; Time gradient (ns/deg), gamma rays, 20°; Photo-electrons per image (mean); Camera trigger probability.
- **Introduced error not detected**: Image length (mean), gamma rays, 20°; Time gradient (ns/deg), gamma rays, 20°; Parameter distributions: smallest p-value, gamma rays, 20°; Camera trigger probability; Pixel-by-pixel image difference (reduced χ²).

## Source files

- [hillas-8.0.0.json](../../cases/mst/hillas-8.0.0.json), [shower_chain_params.py](../../src/obdeect_validation/adapters/shower_chain_params.py), [optics-bypass1.json](../../cases/chain/optics-bypass1.json), [chain_optics.py](../../src/obdeect_validation/adapters/chain_optics.py)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`
