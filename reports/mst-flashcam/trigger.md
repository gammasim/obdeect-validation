# MST FlashCam: trigger

Camera trigger of MSTS-02 (MSTx-FlashCam), simulation models 8.0.0, digital-sum trigger. Both tools receive the same photons; noise is drawn independently. Dead time is simulated by neither tool.

## Principal findings

- Trigger logic, groups, turn-on and timing: 8 of 12 results agree. Others: Pixel current limit under bright starlight (trigger logic): not run; Trigger efficiency against the prototype measurement (< 5 %) (turn-on of one trigger group): reported, no limit; Triggered fraction, worst intensity (turn-on of the whole camera): inconclusive (statistics); Mean trigger time (trigger time): inconclusive (statistics).
- **The pixel current limit (FC-TRG-07) is not tested for obdeect**; the run status of the analytic rule is “agrees”.
- The accidental trigger rate is inconclusive (+30 %, 90 % interval -29 to +90 %) and no safe threshold was obtained.
- 14 results: 3 inconclusive, 8 agree, 1 reported without limit, 2 not run or not possible.

## Trigger logic

Digital-sum arithmetic for three generations of parameters and nine-pixel patches, against a re-implementation of the sim_telarray algorithm and against the sim_telarray camera definition.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Trigger kernel: disagreeing decisions in 180 test inputs | 0 | 0 | agrees |
| Trigger groups not matching (588) | 0 | 0 | agrees |
| Enabled pixels in no trigger group | 0 | 0 | agrees |
| Pixels with different enabled flag | 0 | 0 | agrees |
| Pixel current limit under bright starlight | analytic rule only; obdeect is not compared | exact | not run |

**The stored result of the current-limit test does not test obdeect:** the set of pixels disabled by obdeect is not accessible, and the test evaluates the rule itself (recorded status: agrees).

The introduced error of the kernel test inverts one stored result; it checks the comparison, not the sensitivity to a changed trigger parameter.

## Turn-on of one trigger group

Light on one nine-pixel patch, night-sky background on, ten intensities, 20000 events each.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Triggered fraction, worst intensity | 0.0105 (+0.0034 to +0.0176) | ±0.02 | agrees |
| Intensity of 50 % trigger probability | -0.04 % (-0.33 to +0.25) | ±1 % | agrees |
| Trigger efficiency against the prototype measurement (< 5 %) | measurement not available; tools compared only | no limit | reported, no limit |

![Turn-on curve of one trigger group](figures/turnon-group.png)

- 50 % point: 4.30 (sim_telarray) and 4.29 photo-electrons (obdeect).

## Turn-on of the whole camera

Uniform flashes on all pixels without night-sky background, 2000 events per intensity.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Triggered fraction, worst intensity | 0.0230 (+0.0034 to +0.0426) | ±0.02 | inconclusive (statistics) |

![Turn-on curve of the whole camera](figures/turnon-camera.png)

- Only 3 of 5 intensities lie in the transition region (2–98 %).
- Inconclusive: about 17940 events per intensity would be needed.

## Accidental trigger rate from night-sky background

Trigger rate without signal photons against threshold, nominal background, 2000 events (2 ms exposure) per threshold.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Rate ratio, worst threshold | +30.43 % (-29.03 to +89.90) | ±10 % | inconclusive (statistics) |
| Safe operating threshold (model: 55 counts) | not obtained | same count | not run |

![Accidental trigger rate against threshold](figures/bias-curve.png)

- At the highest threshold (45) only 6 (obdeect) and 5 (sim_telarray) events triggered. This is below the model threshold (55 counts); rates at the operating point were not simulated.

## Trigger time

Flashes of fixed intensity, 4040 events. Time of the camera trigger relative to the photon arrival, event by event.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Mean trigger time | -0.004 ns (-0.047 to +0.038) | ±0.1 ns | inconclusive (statistics) |
| Difference in number of triggered events | 0 | 0 | agrees |
| Time distribution: p-value of the distribution test | 0.2500 | ≥ 0.001 | agrees |

![Distribution of the trigger time](figures/trigger-time.png)

- rms: 1.155 ns (sim_telarray), 1.151 ns (obdeect).

## Test reliability

- Self-comparison of sim_telarray inconclusive: group turn-on fraction; whole-camera turn-on fraction; accidental trigger rate; Mean trigger time.
- **Introduced error not detected**: Difference in number of triggered events.

## Source files

- [flashcam.trg.current-limit.json](../../cases/flashcam/flashcam.trg.current-limit.json), [trigger-kernels.json](../../cases/camera/trigger-kernels.json), [trigger-topology-8.0.0.json](../../cases/camera/trigger-topology-8.0.0.json), [trigger_kernels.py](../../src/obdeect_validation/adapters/trigger_kernels.py), [turnon-measured-flashcam-8.0.0.json](../../cases/camera/turnon-measured-flashcam-8.0.0.json), [turnon-group-8.0.0.json](../../cases/camera/turnon-group-8.0.0.json), [trigger_group_turnon.py](../../src/obdeect_validation/adapters/trigger_group_turnon.py), [trigger-8.0.0.json](../../cases/camera/trigger-8.0.0.json), [camera_trigger.py](../../src/obdeect_validation/adapters/camera_trigger.py), [flashcam.trg.bias-curve-msts02.json](../../cases/flashcam/flashcam.trg.bias-curve-msts02.json), [timing-8.0.0.json](../../cases/camera/timing-8.0.0.json), [camera_timing.py](../../src/obdeect_validation/adapters/camera_timing.py)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`
