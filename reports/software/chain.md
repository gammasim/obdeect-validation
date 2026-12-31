# End-to-end comparisons on air showers

## Scope

Identical CORSIKA showers are simulated twice. Reference: sim_telarray with full optics. obdeect replaces part of the chain and hands the photons to the sim_telarray camera. Both use the same model parameters. The two chains draw independent random numbers, except in the file-format comparison (identical photons and seeds).

Accepted ranges: photo-electrons ± 1 %, mean arrival time ± 0.1 ns, trigger probability ± 2 %. Brackets are 90 % intervals, showers being the statistical unit. A quantity agrees if the interval lies inside the range. It is inconclusive if the standard error exceeds a quarter of the limit. It differs if the interval lies outside the range, or crosses a limit although the standard error is small; the central value can then be inside.

## Summary

| Comparison | Images | Photo-electrons (%) | Arrival time (ns) | Trigger probability (%) | Image χ² | Overall |
|---|---|---|---|---|---|---|
| LSTN-01, 20° | 100 | -0.03 [-0.44, +0.37] agrees | +0.026 [+0.012, +0.040] agrees | +0.00 [+0.00, +0.00] agrees | 1.05 | agrees |
| LSTN-01, 60° | 100 | +0.21 [-0.38, +0.81] inconclusive (statistics) | +0.029 [-0.006, +0.063] agrees | +0.00 [+0.00, +0.00] agrees | 1.04 | inconclusive (statistics) |
| MSTN-01, 20° | 98 | +0.09 [-0.51, +0.69] inconclusive (statistics) | +0.005 [-0.031, +0.041] agrees | +0.00 [-2.33, +2.33] inconclusive (statistics) | 1.17 | inconclusive (statistics) |
| MSTS-01, 20° | 2988 | -0.08 [-0.21, +0.04] agrees | +0.020 [+0.015, +0.025] agrees | +0.00 [+0.00, +0.00] agrees | 1.15 | agrees |
| SSTS-01, 20° | 1465 | -0.72 [-1.20, -0.24] inconclusive (statistics) | -0.005 [-0.019, +0.010] agrees | +0.40 [-0.78, +1.58] inconclusive (statistics) | 1.05 | inconclusive (statistics) |
| LSTN-01, 20°, model 7.0.0 | 100 | -0.03 [-0.44, +0.37] agrees | +0.026 [+0.012, +0.040] agrees | +0.00 [+0.00, +0.00] agrees | 1.05 | agrees |
| atmosphere only, 20° | 300 | +0.05 [-0.15, +0.26] agrees | -0.003 [-0.013, +0.007] agrees | — | 1.03 | agrees |
| atmosphere + optics, thinned | 100 | +0.35 [-0.08, +0.77] inconclusive (statistics) | +0.012 [-0.005, +0.028] agrees | — | 1.06 | inconclusive (statistics) |
| simtools chain, unit atmosphere in camera | 224 | +0.44 [-0.08, +0.96] inconclusive (statistics) | -0.033 [-0.062, -0.004] agrees | +1.70 [+0.92, +2.48] **differs** | 1.05 | **differs** |
| simtools chain, camera-only sim_telarray | 222 | +0.17 [-0.30, +0.64] inconclusive (statistics) | -0.026 [-0.057, +0.005] agrees | +1.30 [+0.51, +2.09] **differs** | 1.05 | **differs** |
| file format only, 20–100 GeV | 288 | +0.00 [-0.01, +0.01] agrees | — | — | 0.01 | agrees |

Image χ²: mean reduced χ² per pixel between paired images (1 for pure counting noise). — : no accepted range applied.

## Findings

- Photo-electron yield: no comparison differs. The largest difference is -0.72 % [-1.20, -0.24].
- Inconclusive yield comparisons: LSTN-01, 60°; MSTN-01, 20°; SSTS-01, 20°; atmosphere + optics, thinned; simtools chain, unit atmosphere in camera; simtools chain, camera-only sim_telarray.
- SSTS-01, 20°: the interval of the yield difference (-0.72 %) excludes zero. sim_telarray with a second random seed differs from itself by -0.67 % [-1.09, -0.25].
- **Trigger probability differs, simtools chain, unit atmosphere in camera:** +1.7 % [+0.9, +2.5]; the interval crosses the accepted ± 2 %. obdeect triggers 244 events, the reference 227, of 1000 simulated: 224 in both, 20 only with obdeect, 3 only in the reference (McNemar p = 0.00049). Cause not investigated.
- **Trigger probability differs, simtools chain, camera-only sim_telarray:** +1.3 % [+0.5, +2.1]; the interval crosses the accepted ± 2 %. obdeect triggers 240 events, the reference 227, of 1000 simulated: 222 in both, 18 only with obdeect, 5 only in the reference (McNemar p = 0.011). Cause not investigated.
- The two simtools comparisons (model 7.0.0) share the reference simulation. They are not independent evidence.
- **Reference reproducibility, LSTN-01, 60°:** sim_telarray with a second random seed differs from itself by +3.2 % [+2.3, +4.1] in photo-electrons. The statistical error from shower-to-shower scatter does not cover this. Cause not investigated.
- The model 7.0.0 and 8.0.0 comparisons of LSTN-01 give numerically identical results. They are not independent evidence.

## Photo-electron yield

![Photo-electron difference of each comparison](figures/chain-yield.png)

## Arrival time and trigger

![Arrival time and trigger probability](figures/chain-time-trigger.png)

## Image amplitudes

![Difference per image against image size](figures/chain-images.png)

## Curved atmosphere, 65° and 75° zenith

sim_telarray has a plane-parallel atmosphere, obdeect uses the CORSIKA curved treatment. The detected ratio obdeect / sim_telarray is compared with the ratio predicted from the same photon bunches (± 1 % accepted).

| Zenith | Measured ratio | Predicted ratio | Difference (%) | Result |
|---|---|---|---|---|
| 65° | 1.0086 | 1.0021 | +0.65 [-0.08, +1.37] | inconclusive (statistics) |
| 75° | 1.0214 | 1.0106 | +1.08 [-0.18, +2.35] | inconclusive (statistics) |

## Shower images against CORSIKA

`shower.corsika-pilot` (1 TeV, 20°): not possible. Missing inputs: `/shower-input/arrival-comparison.json`, `/shower-input/focal-comparison.json`, `/shower-input/camera-all-comparison.json`.

## Limits of these tests

- Reference self-test (second sim_telarray seed): only the optics comparisons have one (open circles). The other comparisons have none.
- Sensitivity test, optics comparisons: a yield loss and a delay applied to the obdeect result (LSTN-01, 20° then reads -2.0 % and +0.33 ns) are detected in 6 of 6 (yield) and 6 of 6 (time). Nothing tests the sensitivity of the trigger comparison.
- Sensitivity test, other comparisons: an offset is added to one final number (yield or yield ratio). This checks the comparison step only.
- One telescope per comparison. The array trigger is treated in [performance](performance.md).
- The file-format comparison uses obdeect only as a converter; no physics is replaced.

Test names: `chain.optics-bypass1-lstn01-8.0.0`, `chain.optics-bypass1-lstn01-60deg-8.0.0`, `chain.optics-bypass1-mstn01-8.0.0`, `chain.optics-bypass1-msts01-8.0.0`, `chain.optics-bypass1-ssts01-8.0.0`, `chain.optics-bypass1-lstn01-7.0.0`, `chain.atmosphere-substitution`, `chain.mode3-envelope`, `chain.simtools-bypass1`, `chain.simtools-bypass3`, `chain.stream-roundtrip-threshold`, `chain.curvature-high-zenith`.

## Sources

Definitions: [chain](../../cases/chain), [shower](../../cases/shower).

Analysis code: [chain_optics.py](../../src/obdeect_validation/adapters/chain_optics.py), [chain_mode3.py](../../src/obdeect_validation/adapters/chain_mode3.py), [atmosphere_chain.py](../../src/obdeect_validation/adapters/atmosphere_chain.py), [chain_curvature.py](../../src/obdeect_validation/adapters/chain_curvature.py).

Raw output (`<run>/gate/<test name>/`): `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`.
