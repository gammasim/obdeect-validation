# SST trigger

SSTS-01, simulation models 8.0.0: majority trigger on super pixels. Reference: the sim_telarray camera fed with the same photons.

## Summary

| Plan | Test | Result | Reference self-test | Sensitivity test |
|---|---|---|---|---|
| TRG-01 | Topology against camera design | agrees | passed | detected |
| TRG-01 | Topology against camera file | agrees | passed | detected |
| TRG-02 | Turn-on, flasher | inconclusive (statistics) | inconclusive | detected |
| TRG-02, REQ-03 | Turn-on and 50 % point, compact image | agrees | passed | detected |
| TRG-03 | Accidental rate against threshold | inconclusive (statistics) | inconclusive | detected |
| TRG-04 | Trigger time | agreement not established | passed | detected |
| REQ-07 | Safe threshold | not derived (no proton rate) | none | none |

## Trigger topology

Design: analog sum of 4 neighbouring pixels, coincidence of 2 neighbouring 4-pixel patches. Both model descriptions are compared group by group.

![example trigger groups, two 4-pixel patches each](figures/trigger-topology.png)

Each colour is one group: two patches (dark and light shade).

1910 groups in obdeect, 1910 in the sim_telarray camera file; unmatched: 0; groups not of the design shape: 0; non-neighbouring: 0.

## Turn-on, full-camera flasher

Trigger fraction against flasher intensity, 2000 events per intensity, all channel spreads on.

![trigger fraction against flasher intensity](figures/trigger-turnon.png)

- Worst difference +1.1 ± 1.2 points (accepted ±2): inconclusive (statistics).
- **Weak test:** only 1 intensity lies between 0 and 100 %, so the turn-on shape and 50 % point are not measured. About 11576 events would be needed for the accepted range.

## Turn-on and 50 % point, compact image

A few neighbouring pixels are illuminated; design: 50 % efficiency below 200 photons. Random gain, efficiency, threshold and discriminator-width spreads are set to zero in both tools, so that one random realisation per tool does not shift the turn-on.

![turn-on of a compact image](figures/trigger-turnon-image.png)

- 50 % point: 75.0 photons (sim_telarray), 74.6 (obdeect), difference -0.60 % ± 0.18 % (accepted ±1 %). Both meet the design value.
- Trigger fraction: largest difference +1.3 ± 0.4 points (accepted ±2): agrees.

## Accidental trigger rate (NSB only)

Trigger rate against discriminator threshold without signal light, at nominal and 5 times nominal NSB; 2 ms exposure per point.

![accidental trigger rate against threshold](figures/trigger-bias.png)

- NSB ×1: worst rate difference +38 % ± 37 % (accepted ±10 %): inconclusive (statistics).
- NSB ×5: worst rate difference +10 % ± 9 % (accepted ±10 %): inconclusive (statistics).
- **Weak test:** at nominal NSB only 2 of 6 thresholds give any trigger, so the rate at the model threshold (8.05) is not measured. A safe threshold was not derived.
- NSB ×20: see the pedestal and moonlight sections of the [camera page](camera.md).

## Trigger time

Camera trigger time for flasher events, 4040 events in 10 independent runs.

![trigger time distribution and difference per run](figures/trigger-time.png)

- Recorded result: +0.079 ± 0.003 ns (accepted ±0.1 ns), standard deviation 0.12 ns (sim_telarray), 0.10 ns (obdeect).
- **The recorded error is too small:** the run means scatter from -0.07 to +0.21 ns. With the error from that scatter (0.032 ns) the 90 % interval is [+0.03, +0.13] ns and does not lie inside the accepted range. The agreement is not established.

## Source files

| Test | Definition | Analysis code | Run directory name |
|---|---|---|---|
| Topology | [trg-topology-design-ssts01.json](../../cases/sst/trg-topology-design-ssts01.json) | [sst_design.py](../../src/obdeect_validation/adapters/sst_design.py) | `sst.trg.topology-design-ssts01`, `camera.trigger-topology-ssts01-8.0.0` |
| Flasher turn-on | [trigger-8.0.0.json](../../cases/camera/trigger-8.0.0.json) | [camera_trigger.py](../../src/obdeect_validation/adapters/camera_trigger.py) | `camera.trigger-ssts01-8.0.0` |
| Compact image | [trg-turnon-image-ssts01.json](../../cases/sst/trg-turnon-image-ssts01.json) | [sst_camera.py](../../src/obdeect_validation/adapters/sst_camera.py) | `sst.trg.turnon-image-ssts01` |
| Accidental rate | [sst.trg.bias-curve-ssts01.json](../../cases/sst/sst.trg.bias-curve-ssts01.json) | [trigger_bias_run.py](../../src/obdeect_validation/adapters/trigger_bias_run.py) | `sst.trg.bias-curve-ssts01` |
| Trigger time | [timing-8.0.0.json](../../cases/camera/timing-8.0.0.json) | [camera_timing.py](../../src/obdeect_validation/adapters/camera_timing.py) | `camera.timing-ssts01-8.0.0` |

Run output: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release` (a later run replaces an earlier one per test).
