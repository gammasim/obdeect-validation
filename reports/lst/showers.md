# LST showers

Paired comparison on the same CORSIKA showers. In the main comparison only the **optics** differ: obdeect traces the
photons, sim_telarray provides camera and trigger in both branches, and no atmosphere is applied.
The obdeect camera is tested separately ([camera page](camera.md)).

## Summary

- **Images are wider and longer in obdeect** in the largest sample, LSTS-01 γ 20° (2989 images): width +1.18 %, length +0.87 % (accepted ± 1 %).
- Width also differs for LSTN-01 γ 20° (+3.4 %), LSTN-01 γ diffuse 20° (+3.6 %) and LSTS-01 p 20° (+2.3 %).
- **Muon rings in the LSTN-01 camera differ**: photo-electrons per arc -1.79 %, ring width -0.85 %.
- **With the obdeect atmosphere the trigger probability differs** by up to +0.017; 244 and 240 camera events against 227 in sim_telarray. These tests have no independent self-comparison.
- 6 of 10 image-parameter samples have an inconclusive width. The plan asks for at least 3000 showers.
- Image size agrees for LSTS-01 γ 20°, LSTS-01 γ 40° and LSTS-01 p 20°. With optics-only differences, telescope trigger probability and multiplicity of four LSTs agree.
- The sim_telarray self-comparison differs for LSTN-01 γ 60° (image parameters) and the LSTN-01 γ 60° chain (photo-electrons).

## Image parameters

Points: difference of the sample means with 90 % interval; green: accepted range. Numbers in brackets: image pairs.

![Image parameter differences per shower sample](figures/showers-hillas.png)

| Sample | Images | Size (± 1 %) | Width (± 1 %) | Length (± 1 %) | Time gradient (± 0.17 ns/deg) | Skewness difference (no limit) | Reference self-test |
|---|---|---|---|---|---|---|---|
| LSTN-01 γ 20° | 100 | +0.23 %, inconclusive (statistics) | +3.38 %, **differs** | +1.30 %, inconclusive (statistics) | +0.13 ns/deg, inconclusive (statistics) | +0.128 | inconclusive (statistics) |
| LSTN-01 γ 20°, az. 180° | 100 | +0.77 %, inconclusive (statistics) | +4.90 %, inconclusive (statistics) | +3.17 %, inconclusive (statistics) | +0.00 ns/deg, inconclusive (statistics) | -0.119 | inconclusive (statistics) |
| LSTN-01 γ 40° | 100 | +0.16 %, inconclusive (statistics) | +0.98 %, inconclusive (statistics) | -1.38 %, inconclusive (statistics) | +0.07 ns/deg, inconclusive (statistics) | +0.010 | inconclusive (statistics) |
| LSTN-01 γ 60° | 100 | +0.86 %, inconclusive (statistics) | +0.85 %, inconclusive (statistics) | +1.02 %, inconclusive (statistics) | -0.40 ns/deg, inconclusive (statistics) | -0.132 | **differs** |
| LSTN-01 p 20° | 216 | -0.37 %, inconclusive (statistics) | +1.55 %, inconclusive (statistics) | +1.13 %, inconclusive (statistics) | -0.06 ns/deg, inconclusive (statistics) | -0.004 | inconclusive (statistics) |
| LSTN-01 γ diffuse 20° | 355 | +1.03 %, inconclusive (statistics) | +3.57 %, **differs** | +0.32 %, inconclusive (statistics) | +0.01 ns/deg, inconclusive (statistics) | -0.053 | inconclusive (statistics) |
| LSTN-02 γ 20° | 100 | -0.61 %, inconclusive (statistics) | +1.95 %, inconclusive (statistics) | +1.85 %, inconclusive (statistics) | +0.03 ns/deg, inconclusive (statistics) | +0.055 | inconclusive (statistics) |
| LSTS-01 γ 20° | 2989 | +0.26 %, agrees | +1.18 %, **differs** (interval crosses the limit) | +0.87 %, **differs** (value inside the limit, interval crosses it) | +0.03 ns/deg, agrees | +0.025 | agrees |
| LSTS-01 γ 40° | 2000 | +0.52 %, agrees | +0.60 %, inconclusive (statistics) | +0.88 %, inconclusive (statistics) | +0.04 ns/deg, agrees | +0.024 | inconclusive (statistics) |
| LSTS-01 p 20° | 1443 | +0.35 %, agrees | +2.30 %, **differs** | +1.23 %, inconclusive (statistics) | +0.06 ns/deg, inconclusive (statistics) | -0.006 | inconclusive (statistics) |

Width and length against image size (the parameter closest to energy in the stored data):

![Width and length differences against image size](figures/showers-size.png)

- LSTS-01 protons: the width excess is larger for small images: +12 ± 7 % at 200–400 p.e. and +4 ± 2 % at 400–800 p.e. (90 % intervals;
  binned in sim_telarray size, not a predefined test). Above 800 p.e. the width difference of both LSTS-01 samples is at most 1.6 % per bin.
- Cause of the width excess not investigated. The point-source PSF D80 differs by at most 1.8 % ([optics page](optics.md)).
- The 3–10 TeV sample in the figure has no limit on image parameters.
- Sensitivity test (obdeect photo-electrons × 0.98 after the simulation): detected in all runs. It tests the size limit only; no error in width or length is introduced.

Off-axis images (diffuse γ, LSTN-01) in bins of 0.5 deg. No per-bin limit was set before the run;
the green band is the limit of the whole-sample mean.

![Image size and width against distance from the camera centre](figures/showers-offaxis.png)

## Photo-electrons and arrival times

Gamma showers, 100 to 3000 GeV at 20° and 300 to 5000 GeV at 60°.

| Sample | Telescope events | Photo-electrons (± 1 %) | Mean arrival time (± 0.1 ns) | Image χ²/pixel (limit 2) | Reference self-test |
|---|---|---|---|---|---|
| LSTN-01 γ 20° | 100 | -0.03 %, agrees | +0.03 ns, agrees | 1.054 | inconclusive (statistics) |
| LSTN-01 γ 60° | 100 | +0.21 %, inconclusive (statistics) | +0.03 ns, agrees | 1.044 | **differs** |
| LSTN-01 γ 20°, model 7.0.0 | 100 | -0.03 %, agrees | +0.03 ns, agrees | 1.054 | inconclusive (statistics) |

The 7.0.0 and 8.0.0 rows give identical numbers. It has not been checked that the two versions differ in the optics.

## Trigger and multiplicity, four LSTs

Set-up: 5000 showers, 30 to 1000 GeV, LSTN-01 to 04, sim_telarray trigger in both branches.

![Trigger probability against energy and impact distance](figures/showers-array-trigger.png)

Telescope triggers: 17445 (sim_telarray), 17458 (obdeect). Fraction with two or more telescopes: +0.0016, agrees.
Outcome: agrees. Reference self-test: agrees. Sensitivity test (10 % of triggers removed): detected.

## Chains with the obdeect atmosphere

LSTN-01, model 7.0.0, γ 100 to 3000 GeV.

| Set-up | Camera events sim / obdeect | Photo-electrons (± 1 %) | Trigger probability (± 0.02) | Reference self-test |
|---|---|---|---|---|
| obdeect atmosphere and optics, sim_telarray camera and trigger (optics bypassed) | 227 / 244 | +0.44 %, inconclusive (statistics) | +0.017, **differs** (value inside the limit, interval crosses it) | repeats the obdeect numbers: not a self-comparison |
| obdeect atmosphere and optics, sim_telarray camera only | 227 / 240 | +0.17 %, inconclusive (statistics) | +0.013, **differs** (value inside the limit, interval crosses it) | repeats the obdeect numbers: not a self-comparison |
| Production set-up with photon thinning | 100 / 100 | +0.35 %, inconclusive (statistics) | 0 mismatches, no limit | repeats the obdeect numbers: not a self-comparison |

The atmosphere alone, replaced inside sim_telarray (all telescope events: 300): photo-electrons +0.05 %, agrees.

## Muon rings

Camera: 2880 arcs of CORSIKA muons (LSTN-01). Dish: obdeect muon source against the analytic Cherenkov yield.

![Muon ring intensity per arc](figures/showers-muon.png)

- Camera: obdeect has fewer photo-electrons in 8 of 8 sectors. Ring width -0.85 %, **differs** (value inside the limit, interval crosses it). Cause not investigated. Reference self-test: agrees.
- Dish: largest deviation from the analytic value -0.56 %, agrees.

## Saturation and response to changed conditions

| Test | Result | Outcome | Reference self-test |
|---|---|---|---|
| 3–10 TeV γ within 100 m: fraction of low-gain pixels, obdeect − sim | +0.00008 | agrees | inconclusive (statistics) |
| Same sample: charge of saturated pixels | -0.006 % | inconclusive (statistics) | inconclusive (statistics) |
| Change of the photo-electron difference between two atmospheres (± 0.2 %) | -0.29 % | inconclusive (statistics) | repeats the obdeect numbers: not a self-comparison |
| Change of the photo-electron difference between azimuth 0° and 180° (± 1 %) | -0.18 % | inconclusive (statistics) | repeats the obdeect numbers: not a self-comparison |

## Source files

Run output under `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`: `gate/<test>/<test>/` (comparison), `null/` (reference self-test),
`injection/` (sensitivity test). Figures and tables are built by [lst.py](../../scripts/review/lst.py).

Analysis code: [shower_camera.py](../../src/obdeect_validation/adapters/shower_camera.py), [shower_chain_params.py](../../src/obdeect_validation/adapters/shower_chain_params.py), [chain_optics.py](../../src/obdeect_validation/adapters/chain_optics.py), [shower_array_trigger.py](../../src/obdeect_validation/adapters/shower_array_trigger.py), [shower_muon_ring.py](../../src/obdeect_validation/adapters/shower_muon_ring.py), [shower_differential.py](../../src/obdeect_validation/adapters/shower_differential.py), [simtools_chain.py](../../src/obdeect_validation/adapters/simtools_chain.py).

Settings, limits and test names:

- [atmosphere-substitution.json](../../cases/chain/atmosphere-substitution.json): `chain.atmosphere-substitution`
- [mode3-envelope.json](../../cases/chain/mode3-envelope.json): `chain.mode3-envelope`
- [optics-bypass1.json](../../cases/chain/optics-bypass1.json): `chain.optics-bypass1-lstn01-8.0.0`, `chain.optics-bypass1-lstn01-60deg-8.0.0`, `chain.optics-bypass1-lstn01-7.0.0`
- [simtools-bypass1.json](../../cases/chain/simtools-bypass1.json): `chain.simtools-bypass1`
- [simtools-bypass3.json](../../cases/chain/simtools-bypass3.json): `chain.simtools-bypass3`
- [array-trigger-8.0.0.json](../../cases/lst/array-trigger-8.0.0.json): `lst.shw.array-trigger-lstn-8.0.0`
- [differential-atmosphere-lstn01-8.0.0.json](../../cases/lst/differential-atmosphere-lstn01-8.0.0.json): `lst.shw.differential-atmosphere-lstn01-8.0.0`
- [differential-azimuth-lstn01-8.0.0.json](../../cases/lst/differential-azimuth-lstn01-8.0.0.json): `lst.shw.differential-azimuth-lstn01-8.0.0`
- [hillas-8.0.0.json](../../cases/lst/hillas-8.0.0.json): `lst.shw.hillas-lstn01-gamma20-8.0.0`, `lst.shw.hillas-lstn01-az180-8.0.0`, `lst.shw.hillas-lstn01-gamma40-8.0.0`, `lst.shw.hillas-lstn01-gamma60-8.0.0`, `lst.shw.hillas-lstn01-proton20-8.0.0`, `lst.shw.offaxis-lstn01-diffuse-8.0.0`, `lst.shw.hillas-lstn02-gamma20-8.0.0`, `lst.shw.hillas-lsts01-gamma20-8.0.0`, `lst.shw.hillas-lsts01-gamma40-8.0.0`, `lst.shw.hillas-lsts01-proton20-8.0.0`
- [muon-ring-aperture.json](../../cases/lst/muon-ring-aperture.json): `lst.shw.muon-ring-aperture`
- [muon-ring-camera-8.0.0.json](../../cases/lst/muon-ring-camera-8.0.0.json): `lst.shw.muon-ring-camera-lstn01-8.0.0`
- [saturation-8.0.0.json](../../cases/lst/saturation-8.0.0.json): `lst.shw.saturation-lstn01-8.0.0`
