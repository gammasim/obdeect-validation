# LST trigger

Analog-sum trigger of the LST camera, obdeect camera model against sim_telarray (optics bypassed), model 8.0.0.
Shower trigger probabilities and array multiplicity are on the [shower page](showers.md).

## Summary

- **The turn-on of one trigger group differs** for LSTN-01 and LSTS-01: obdeect triggers more often, by up to +0.0134 in triggered fraction. The difference itself is inside the ± 0.02 limit; its 90 % interval is not.
- The 50 % points differ by at most 0.66 %.
- **Whole-camera turn-on is inconclusive** (too few events): largest fraction difference +0.032. The sim_telarray self-comparison differs for LSTN-01.
- **The accidental trigger rate is inconclusive** (too few counts): least favourable difference -16 %.
- Trigger-group membership agrees exactly with the sim_telarray camera file, the analog-sum processing with a re-implementation of its code.

## Turn-on of one trigger group

Set-up: the 21 pixels of one analog sum are flashed, NSB on, 20000 events per level.
Pixel-to-pixel variations are switched off in both tools.

![Triggered fraction of one analog-sum group](figures/trigger-group-turnon.png)

| Telescope | 50 % point sim_telarray (photons) | 50 % point obdeect (photons) | 50 % point difference (± 1 %) | Fraction difference, least favourable (± 0.02) | Reference self-test |
|---|---|---|---|---|---|
| LSTN-01 | 48.53 | 48.21 | -0.66 %, inconclusive (statistics) | +0.0125, **differs** (value inside the limit, interval crosses it) | inconclusive (statistics) |
| LSTN-02 | 50.94 | 50.98 | +0.07 %, agrees | +0.0097, agrees | agrees |
| LSTS-01 | 66.70 | 66.68 | -0.03 %, agrees | +0.0134, **differs** (value inside the limit, interval crosses it) | agrees |

Sensitivity test (obdeect threshold × 1.05): detected in all runs.

## Turn-on of the whole camera

Set-up: flat light on all pixels, NSB off, 2000 events per level.

![Triggered fraction of the camera](figures/trigger-camera-turnon.png)

| Telescope | Largest fraction difference (± 0.02) | Events needed per level | Reference self-test |
|---|---|---|---|
| LSTN-01 | +0.0155, inconclusive (statistics) | 17891 | **differs** |
| LSTN-02 | +0.0190, inconclusive (statistics) | 17546 | inconclusive (statistics) |
| LSTS-01 | +0.0320, inconclusive (statistics) | 14760 | inconclusive (statistics) |
| LSTN-01, model 7.0.0 (200 events) | +0.0600, inconclusive (statistics) | 17456 | inconclusive (statistics) |

Limits of the test: only 1 light level lies in the transition, so the curve shape is not tested.
Sensitivity test (obdeect photons × 0.75): detected in all runs.

## Accidental trigger rate (LSTN-01)

Set-up: NSB only at the nominal level, total exposure 20 ms per threshold and tool.

![Accidental trigger rate against threshold](figures/trigger-bias.png)

- Counts, sim_telarray: 3608, 1206, 356, 91, 25; obdeect: 3801, 1194, 333, 91, 21.
- Least favourable rate difference: -16 %, inconclusive (statistics) (accepted ± 10 %).
- The curve covers one NSB level. The planned threshold range of 0.5 to 2 × nominal and exposure were not reached.
- The safe threshold (NSB rate against proton rate) was not determined: no proton rate table.
- Reference self-test: inconclusive (statistics). Sensitivity test (obdeect threshold × 0.9): detected.

## Trigger logic and pixel current limit

| Check | Result | Outcome |
|---|---|---|
| Trigger groups of LSTN-01 against the sim_telarray camera file | 474 groups, 0 unmatched | agrees |
| Trigger groups of LSTN-02 against the sim_telarray camera file | 474 groups, 0 unmatched | agrees |
| Trigger groups of LSTS-01 against the sim_telarray camera file | 474 groups, 0 unmatched | agrees |
| Analog-sum shaping and clipping against a re-implementation of the sim_telarray code | 120 step and double pulses, 0 mismatches | agrees |
| Pixel disabled by a bright star, 1 / 10 / 100 × NSB (LSTN-01): analytic rule only | 2.3 / 12.8 / 117 µA, limit 20 µA; disabled at 100 × | agrees; obdeect not compared |

The pixel-current check does not test obdeect: the set of disabled pixels is not written by the obdeect run.

## Source files

Run output under `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`: `gate/<test>/<test>/` (comparison), `null/` (reference self-test),
`injection/` (sensitivity test). Figures and tables are built by [lst.py](../../scripts/review/lst.py).

Analysis code: [trigger_group_turnon.py](../../src/obdeect_validation/adapters/trigger_group_turnon.py), [camera_trigger.py](../../src/obdeect_validation/adapters/camera_trigger.py), [trigger_bias_run.py](../../src/obdeect_validation/adapters/trigger_bias_run.py), [trigger_kernels.py](../../src/obdeect_validation/adapters/trigger_kernels.py), [trigger_topology.py](../../src/obdeect_validation/adapters/trigger_topology.py), [trigger_current_limit.py](../../src/obdeect_validation/adapters/trigger_current_limit.py).

Settings, limits and test names:

- [trigger-8.0.0.json](../../cases/camera/trigger-8.0.0.json): `camera.trigger-lstn01-8.0.0`, `camera.trigger-lstn02-8.0.0`, `camera.trigger-lsts01-8.0.0`, `camera.trigger-lstn01-7.0.0`
- [trigger-kernels.json](../../cases/camera/trigger-kernels.json): `lst.trg.analog-sum-kernel`
- [trigger-topology-8.0.0.json](../../cases/camera/trigger-topology-8.0.0.json): `camera.trigger-topology-lstn01-8.0.0`, `camera.trigger-topology-lstn02-8.0.0`, `camera.trigger-topology-lsts01-8.0.0`
- [turnon-group-8.0.0.json](../../cases/camera/turnon-group-8.0.0.json): `lst.trg.turnon-group-lstn01-8.0.0`, `lst.trg.turnon-group-lstn02-8.0.0`, `lst.trg.turnon-group-lsts01-8.0.0`
- [lst.trg.current-limit.json](../../cases/lst/lst.trg.current-limit.json): `lst.trg.current-limit`
- [trg-bias-curve-lstn01.json](../../cases/lst/trg-bias-curve-lstn01.json): `lst.trg.bias-curve-lstn01`
