# Run time and throughput

## Scope

Elapsed and CPU time of obdeect chains against sim_telarray with full optics on the same CORSIKA input (model 7.0.0, 20° zenith). No accepted range exists for run time; the values are measurements. Bars show the median of the repetitions, whiskers their range.

## Findings

- With one thread and the sim_telarray camera, the piped and thinned obdeect chain needs 1.05 (γ) and 1.08 (proton) times the CPU time of sim_telarray alone.
- The same chain on all 256 cores costs 7.5 (γ) and 8.1 (proton) times the reference CPU time. Its elapsed time changes by +0.6 % and -0.4 % against one thread.
- With the obdeect camera instead of the sim_telarray camera the CPU ratio is 0.63 (γ) and 0.70 (proton). This timing has no physics comparison in this test.
- Six telescopes: the shared-atmosphere layout takes 0.29 times the elapsed and 3.7 times the CPU time of one sim_telarray process (which uses one core).
- Six telescopes, one output: 0.95 (single-telescope trigger) and 1.01 (stereo trigger) times the elapsed, 4.6 and 4.9 times the CPU time of sim_telarray.
- The sim_telarray camera process is active for 90 % of the elapsed time of the piped chain.
- Ray tracing reaches a speed-up of 1.8 on 8 threads.
- **Photo-electron yield differs, array, LSTN-04:** +0.89 % [+0.54, +1.24]; the interval crosses the accepted ± 1 %. LSTN-04 in the one-output layout: +0.17 % (agrees). Cause not investigated.

## One telescope

![Run time per configuration](figures/perf-single.png)

Ratio obdeect / sim_telarray:

| Configuration | γ elapsed | γ CPU | proton elapsed | proton CPU |
|---|---|---|---|---|
| obdeect, separate steps, 1 thread | 1.61 | 1.20 | 2.02 | 1.33 |
| obdeect, separate steps, all cores | 1.36 | 7.90 | 1.57 | 8.12 |
| obdeect, piped, 1 thread | 0.92 | 1.20 | 0.97 | 1.32 |
| obdeect, piped + thinning, 1 thread | 0.88 | 1.05 | 0.83 | 1.08 |
| obdeect, piped + thinning, all cores | 0.88 | 7.49 | 0.83 | 8.06 |
| obdeect incl. obdeect camera, 1 thread | 0.63 | 0.63 | 0.67 | 0.70 |

## Six-telescope array (4 LSTs, 2 MSTs)

![Array run time, separate outputs](figures/perf-array.png)

![Array run time, one output and array trigger](figures/perf-array-joint.png)

One output, single-telescope trigger: 500 events in both, the set of telescopes with data differs in 15, the trigger pattern in 112; 2974 images in sim_telarray, 2971 with obdeect. These counts have no accepted range and no reference self-test. With separate outputs the array trigger is not compared.

## Physics agreement of the timed chains

![Photo-electron difference of the timed chains](figures/perf-physics.png)

| Chain | Photo-electrons (%) | Result |
|---|---|---|
| 1 LST, γ, thinned | +0.16 [-0.09, +0.40] | agrees |
| 1 LST, γ, not thinned | +0.25 [+0.02, +0.48] | reported, no limit |
| 1 LST, p, thinned | -0.15 [-0.46, +0.16] | agrees |
| 1 LST, p, not thinned | +0.02 [-0.26, +0.31] | reported, no limit |
| array, LSTN-01 | -0.11 [-0.50, +0.27] | agrees |
| array, LSTN-02 | +0.44 [+0.11, +0.78] | agrees |
| array, LSTN-03 | +0.46 [+0.09, +0.83] | agrees |
| array, LSTN-04 | +0.89 [+0.54, +1.24] | **differs** |
| array, MSTN-03 | +0.39 [-0.18, +0.97] | inconclusive (statistics) |
| array, MSTN-15 | -0.07 [-0.59, +0.45] | inconclusive (statistics) |
| array one output, LSTN-01 | -0.17 [-0.53, +0.18] | agrees |
| array one output, LSTN-02 | +0.35 [+0.07, +0.64] | agrees |
| array one output, LSTN-03 | +0.24 [-0.07, +0.56] | agrees |
| array one output, LSTN-04 | +0.17 [-0.14, +0.48] | agrees |
| array one output, MSTN-03 | +0.18 [-0.43, +0.78] | inconclusive (statistics) |
| array one output, MSTN-15 | +0.37 [-0.09, +0.83] | inconclusive (statistics) |

Outcomes of the physics comparisons: `performance.air-shower` agrees; `performance.air-shower-proton` agrees; `performance.air-shower-array` **differs**; `performance.air-shower-array-joint` inconclusive (statistics).

## Cost per processing step

![CPU time per step](figures/perf-stages.png)

Input: 61 million photons (100 showers). Throughput in million photons entering the step per second of elapsed time: atmosphere 102, ray tracing 2.4, sim_telarray with full optics 2.5 (including its camera). The ray tracing receives the 13 million photons (weighted) that survive the atmosphere. The single ray-tracing step runs without thinning; in the piped chain thinning is on. Photon weights are conserved between steps (agrees).

## Scaling with showers and threads

![Scaling](figures/perf-scaling.png)

## Light sources, file pipes, per-photon cost

| Light source | sim_telarray chain (s) | obdeect chain (s) | Elapsed ratio | CPU ratio |
|---|---|---|---|---|
| point source | 0.26 | 0.38 | 1.48 | 1.63 |
| flasher on a diffuser disc | 0.35 | 0.45 | 1.31 | 1.47 |

- Pipe throughput on the shower stream: 0.64 GB/s for a plain copy, 0.49 GB/s for conversion to sim_telarray input.
- CPU time per photon (obdeect only, best of 5): atmosphere 408 ns, with single scattering 5149 ns, ray tracing 1055 ns, stream conversion 107 ns, flasher source 209 ns.
- Regression against earlier builds: not evaluated. 5 of 5 steps have no stored reference for this machine.
- Profile: not produced (perf not found on PATH).

## Limits of these measurements

- Shared batch nodes. The measuring tool marks 7 of 7 timing tests as unreliable (load before the run above its limit, or repetitions scattering by more than 5 %).
- Compare times within one test only: load and CPU model differ between tests (table).
- The one-output array test has one repetition (table). No uncertainty on any ratio is derived.

| Test | CPU | Cores | Load | Repetitions |
|---|---|---|---|---|
| 1 LST, γ | AMD EPYC 9754 128-Core Processor | 256 | 46 | 3 |
| 1 LST, proton | AMD EPYC 9754 128-Core Processor | 256 | 49 | 3 |
| array | AMD EPYC 9754 128-Core Processor | 256 | 63 | 3 |
| array, one output | AMD EPYC 9754 128-Core Processor | 256 | 48 | 1 |
| single steps | AMD EPYC 9754 128-Core Processor | 256 | 45 | 3 |
| scaling | AMD EPYC 7713P 64-Core Processor | 128 | — | 3 |
| point source | AMD EPYC 9754 128-Core Processor | 256 | 50 | 3 |
| flasher | AMD EPYC 9754 128-Core Processor | 256 | 47 | 3 |

Test names: `performance.air-shower`, `performance.air-shower-proton`, `performance.air-shower-array`, `performance.air-shower-array-joint`, `performance.stages`, `performance.bottleneck`, `performance.scaling`, `performance.point-source`, `performance.flasher-dish`, `performance.stream-pipe`, `performance.regression`, `performance.profile`.

## Sources

Definitions: [performance](../../cases/performance).

Analysis code: [performance_chain.py](../../src/obdeect_validation/adapters/performance_chain.py), [performance_array.py](../../src/obdeect_validation/adapters/performance_array.py), [performance_array_joint.py](../../src/obdeect_validation/adapters/performance_array_joint.py), [performance_scaling.py](../../src/obdeect_validation/adapters/performance_scaling.py), [performance_bottleneck.py](../../src/obdeect_validation/adapters/performance_bottleneck.py).

Raw output (`<run>/gate/<test name>/`): `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`.
