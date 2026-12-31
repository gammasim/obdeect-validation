# MST NectarCam: trigger

Camera trigger of MSTN-02 (MSTx-NectarCam), simulation models 8.0.0, majority trigger. Both tools receive the same photons; noise is drawn independently. Dead time is simulated by neither tool.

## Principal findings

- Trigger logic, groups, turn-on and timing: 8 of 10 results agree. Others: Spread of discriminator thresholds and amplitudes between pixels (trigger logic): not run; Triggered fraction, worst intensity (turn-on of the whole camera): inconclusive (statistics).
- The accidental trigger rate is inconclusive (+8 %, 90 % interval -63 to +80 %) and no safe threshold was obtained.
- 12 results: 2 inconclusive, 8 agree, 2 not run or not possible.

## Trigger logic

Discriminator and majority logic (three neighbouring pixels), against a re-implementation of the sim_telarray algorithm and against the sim_telarray camera definition.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Trigger kernel: disagreeing decisions in 18 test inputs | 0 | 0 | agrees |
| Trigger groups not matching (1855) | 0 | 0 | agrees |
| Enabled pixels in no trigger group | 0 | 0 | agrees |
| Pixels with different enabled flag | 0 | 0 | agrees |
| Spread of discriminator thresholds and amplitudes between pixels | not implemented (realised values not accessible) |  | not run |


The introduced error of the kernel test inverts one stored result; it checks the comparison, not the sensitivity to a changed trigger parameter.

## Turn-on of one trigger group

Light on three neighbouring pixels, night-sky background on, ten intensities, 20000 events each.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Triggered fraction, worst intensity | 0.0100 (+0.0018 to +0.0182) | ±0.02 | agrees |
| Intensity of 50 % trigger probability | -0.50 % (-0.87 to -0.12) | ±1 % | agrees |

![Turn-on curve of one trigger group](figures/turnon-group.png)

- 50 % point: 7.72 (sim_telarray) and 7.68 photo-electrons (obdeect).

## Turn-on of the whole camera

Uniform flashes on all pixels without night-sky background, 2000 events per intensity.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Triggered fraction, worst intensity | -0.0215 (-0.0439 to +0.0009) | ±0.02 | inconclusive (statistics) |

![Turn-on curve of the whole camera](figures/turnon-camera.png)

- Only 2 of 5 intensities lie in the transition region (2–98 %).
- Inconclusive: about 14882 events per intensity would be needed.

## Accidental trigger rate from night-sky background

Trigger rate without signal photons against threshold, nominal background, 2000 events (2 ms exposure) per threshold.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Rate ratio, worst threshold | +8.33 % (-63.00 to +79.67) | ±10 % | inconclusive (statistics) |
| Safe operating threshold (model: 28.6 mV) | not obtained | ±1 % | not run |

![Accidental trigger rate against threshold](figures/bias-curve.png)

- At threshold 10 every event triggered in both tools; these points carry no information.
- At the highest threshold (20) only 13 (obdeect) and 12 (sim_telarray) events triggered. This is below the model threshold (28.6 mV); rates at the operating point were not simulated.

## Trigger time

Flashes of fixed intensity, 200 events. Time of the camera trigger relative to the photon arrival, event by event.

| Quantity | Difference or value | Accepted | Result |
|---|---|---|---|
| Mean trigger time | -0.021 ns (-0.039 to -0.003) | ±0.1 ns | agrees |
| Difference in number of triggered events | 0 | 0 | agrees |

![Distribution of the trigger time](figures/trigger-time.png)

- rms: 0.100 ns (sim_telarray), 0.113 ns (obdeect).

## Test reliability

- Self-comparison of sim_telarray inconclusive: whole-camera turn-on fraction; accidental trigger rate.
- **Introduced error not detected**: Difference in number of triggered events.

## Source files

- [nectarcam.trg.variations-mstn02.json](../../cases/nectarcam/nectarcam.trg.variations-mstn02.json), [trigger-kernels.json](../../cases/camera/trigger-kernels.json), [trigger-topology-8.0.0.json](../../cases/camera/trigger-topology-8.0.0.json), [trigger_kernels.py](../../src/obdeect_validation/adapters/trigger_kernels.py), [turnon-group-8.0.0.json](../../cases/camera/turnon-group-8.0.0.json), [trigger_group_turnon.py](../../src/obdeect_validation/adapters/trigger_group_turnon.py), [trigger-8.0.0.json](../../cases/camera/trigger-8.0.0.json), [camera_trigger.py](../../src/obdeect_validation/adapters/camera_trigger.py), [nectarcam.trg.bias-curve-mstn02.json](../../cases/nectarcam/nectarcam.trg.bias-curve-mstn02.json), [timing-8.0.0.json](../../cases/camera/timing-8.0.0.json), [camera_timing.py](../../src/obdeect_validation/adapters/camera_timing.py)
- Run directories: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`
