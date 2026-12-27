# SST air showers

SSTS-01, simulation models 8.0.0. **These tests exercise the obdeect optics only:** both chains use the sim_telarray camera. The obdeect camera has no shower test for the SST.

## Summary

| Plan | Test | Result | Reference self-test | Sensitivity test |
|---|---|---|---|---|
| DBG-01, SHW | p.e., time, image shape, trigger | inconclusive (statistics) | inconclusive | detected |
| DBG-03 | Efficiency factors | agrees | passed | detected |
| SHW | Image parameters, gamma, zenith 20° | **differs** | inconclusive | detected |
| SHW | Image parameters, gamma, zenith 40° | inconclusive (statistics) | inconclusive | detected |
| SHW | Image parameters, proton, zenith 20° | inconclusive (statistics) | inconclusive | detected |
| SHW | Zenith 60° | no test | none | none |
| SHW | Large impact distance, images cut at the camera edge | no test | none | none |
| SHW | Array trigger, effective area against energy | no test | none | none |

## Photoelectrons per shower image

CORSIKA gamma rays, 0.1–3 TeV, zenith 20°: obdeect ray tracing followed by the sim_telarray camera, against sim_telarray alone. No atmospheric absorption in either.

![photoelectrons per image, both chains](figures/showers-pe.png)

- p.e. per image: -0.72 % ± 0.29 % (accepted ±1 %), inconclusive: the error exceeds a quarter of the range.
- Mean arrival time: -0.005 ± 0.009 ns (accepted ±0.1). Pixel image χ²/ndf 1.054 (loose limit 2, not derived from a self-comparison).
- Trigger probability: +0.4 ± 0.7 points (3000 events, 1465 trigger in both; accepted ±2), inconclusive.
- 1465 paired images from 442 distinct showers (showers are reused at several core positions). The plan asks for at least 3000 showers.
- The reference self-test is also inconclusive: the sample is too small for these ranges.

## Image parameters

The same two chains; Hillas parameters of images after tail-cut cleaning (8 / 4 p.e., not tuned for this camera), paired by event.

![image parameter differences](figures/showers-hillas.png)

Points: obdeect − sim_telarray with 90 % interval; green: accepted range; orange squares: interval reaches beyond the range.

Time gradient, mean difference in ns/deg (provisional range ±0.12): gamma, zenith 20° +0.03 ± 0.03; gamma, zenith 40° +0.14 ± 0.13; proton, zenith 20° -0.03 ± 0.07.

![Hillas distributions, gamma rays at 20 degrees](figures/showers-distributions.png)

- **Gamma rays at 20°: size differs by +2.12 % and length by +2.84 %** (accepted ±1 %). Cause not investigated.
- The photoelectron test above, on the same shower file, gives -0.72 %: the opposite sign. It counts simulated p.e. per image; this test sums the cleaned pixel signal. The two have not been reconciled.
- The other two samples are inconclusive, as is the reference self-test of all three.

## Efficiency factors in the combined chain

Each factor is halved in the configuration; response = p.e. ratio to the unchanged run. A factor applied once gives 0.5 in the chain that owns it.

| Halved sim_telarray setting | sim_telarray alone | Combined chain | Owner in the chain |
|---|---|---|---|
| telescope transmission | 0.499 | 1.000 | applied by obdeect ray tracing |
| degraded mirror reflection | 0.501 | 1.000 | applied by obdeect ray tracing |
| camera transmission | — | 0.499 | applied by the sim_telarray camera |

A value of 1.000 in the combined chain means sim_telarray ignores its own setting there, so the factor is not applied twice. Halving the same factors inside obdeect gives 0.250 (both together). Camera filter: response differs between the chains by +0.32 % ± 0.17 %.

## Source files

| Test | Definition | Analysis code | Run directory name |
|---|---|---|---|
| p.e. and trigger | [optics-bypass1.json](../../cases/chain/optics-bypass1.json) | [chain_optics.py](../../src/obdeect_validation/adapters/chain_optics.py) | `chain.optics-bypass1-ssts01-8.0.0` |
| Image parameters | [hillas-8.0.0.json](../../cases/sst/hillas-8.0.0.json) | [shower_chain_params.py](../../src/obdeect_validation/adapters/shower_chain_params.py) | `sst.shw.hillas-ssts01-gamma20-8.0.0`, `sst.shw.hillas-ssts01-gamma40-8.0.0`, `sst.shw.hillas-ssts01-proton20-8.0.0` |
| Efficiency factors | [dbg-bookkeeping-ssts01.json](../../cases/sst/dbg-bookkeeping-ssts01.json) | [sst_bookkeeping.py](../../src/obdeect_validation/adapters/sst_bookkeeping.py) | `sst.dbg.bookkeeping-ssts01` |

Run output: `/lustre/fs24/group/cta/users/maierg/tmp/full14-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full14-dev` (a later run replaces an earlier one per test).
