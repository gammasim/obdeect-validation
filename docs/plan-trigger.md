# Trigger stage (S4): plan mapping and status

Package: trigger. Model version 8.0.0. Gates from the element plans (G-EXACT = atol 0).

## Plan test ID to case

| Plan ID | Case id | Adapter | Gate | Status |
| --- | --- | --- | --- | --- |
| FC-TRG-01 | flashcam.trg.digital-sum-kernel | adapters/trigger_kernels.py `--sweep dsum` | G-EXACT, dsum_mismatches = 0 | implemented, PASS (180 cases, 24 firing) |
| FC-TRG-08 | flashcam.trg.digital-sum-kernel | same, three parameter sets (appendix 54 / 36:256 / 1276, Prod5 50 / 40:256 / 127, model 8.0.0 42:256 / threshold 55) | G-EXACT per set | implemented, PASS (60 trials per set) |
| FC-TRG-02 | flashcam.trg.topology-msts02 | adapters/trigger_topology.py | G-EXACT membership, unmatched groups = 0 | implemented; local adapter run PASS (588 groups, 0 unmatched); harness case needs the container (generator) |
| FC-TRG-03 | camera.trigger-turnon-msts02 (existing) | camera_trigger | G-EQ | mapped, not duplicated (owned by the camera stage) |
| FC-TRG-04 | none yet (bias case for MSTS-02 not created) | trigger_bias_run.py + trigger_bias_curve.py | G-EQ 0.10 on rate ratio above 100 Hz | adapter written; not yet run (see section Bias curves) |
| FC-TRG-05 | camera.timing-msts02 (existing) | camera_timing | G-EQ 0.1 ns | mapped; trigger-time coverage to be confirmed by the camera owner |
| FC-TRG-07 | flashcam.trg.current-limit | adapters/trigger_current_limit.py | analytic disabled set (expected 0/0/1 at x1/x10/x100); obdeect side not observable | analytic part implemented; obdeect comparison NOT IMPLEMENTED (no output of pixel_trigger_disabled) |
| FC-REQ-03 | none (analysis `safe_threshold`) | trigger_bias_curve | G-EQ on the integer threshold | record-only until the proton table exists |
| NC-TRG-01 | nectarcam.trg.discriminator-kernel | adapters/trigger_kernels.py `--sweep majority` | G-EXACT, majority_mismatches = 0 | implemented, PASS (18 cases, 6 firing) |
| NC-TRG-02 | nectarcam.trg.topology-mstn02 | adapters/trigger_topology.py | G-EXACT membership | implemented; local adapter run PASS (1855 groups, 0 unmatched) |
| NC-TRG-03 | camera.trigger-turnon-mstn02 (existing) | camera_trigger | G-EQ | mapped, not duplicated |
| NC-TRG-04 | none yet | trigger_bias_run.py | G-EQ 0.10 above 100 Hz | adapter written; not yet run (see Bias curves) |
| NC-TRG-05 | camera.timing-mstn02 (existing) | camera_timing | G-EQ 0.1 ns | mapped |
| NC-REQ-09 | none (analysis `safe_threshold`) | trigger_bias_curve | G-EQ 1 % | record-only |
| LST-TRG-01 | camera.trigger-turnon-lsts01 (existing) | camera_trigger | G-EQ | mapped, not duplicated |
| LST-TRG-02 | none yet (LSTN-01 bias case to be run in the container) | trigger_bias_run.py | G-EQ 0.10 above 100 Hz | adapter written; not yet run (see Bias curves) |
| LST-TRG-03 | lst.trg.analog-sum-kernel; lst.trg.topology-lstn01 (also lstn02, lsts01) | trigger_kernels `--sweep asum`; trigger_topology | G-EXACT (sub-bin); G-EXACT membership | kernel PASS (120 cases, 53 firing); topology: local adapter PASS for LSTN-01, LSTN-02, LSTS-01 (474 groups each, 0 unmatched) |
| LST-TRG-04 | camera.timing-lsts01 (existing) | camera_timing | G-EQ 0.1 ns | mapped |
| LST-TRG-05 | lst.trg.current-limit | adapters/trigger_current_limit.py | analytic disabled set; obdeect side not observable | analytic part implemented; obdeect comparison NOT IMPLEMENTED |
| LST-REQ-04 | none (analysis `safe_threshold`) | trigger_bias_curve | G-EQ 1 % | record-only |
| SST-TRG-01 | sst.trg.topology-ssts01 | adapters/trigger_topology.py | G-EXACT membership | implemented; local adapter PASS (1910 groups, 2048 pixels, 0 unmatched) |
| SST-TRG-02 | camera.trigger-ssts01-8.0.0 (retrofit package, existing) | camera_trigger (other agent) | G-EQ | mapped, not duplicated |
| SST-TRG-03 | none yet (SSTS-01 bias case, x1 and x5 levels) | trigger_bias_run.py | G-EQ 0.10 above 100 Hz | adapter written; not yet run |
| SST-TRG-04 | camera.timing-ssts01-8.0.0 (retrofit package, existing; SST-CAM-06 photon-frame trigger time) | camera_timing (other agent) | G-EQ 0.1 ns | mapped, not duplicated |
| SST-REQ-07 | none (analysis `safe_threshold`) | trigger_bias_curve | G-EQ 1 % | record-only |

Statuses in this table are the implementation state of this package only. The mapped existing cases
keep their own verdicts.

## Reference and kernel access

- Reference: `adapters/trigger_kernels.py` is a numpy re-implementation of the sim_telarray algorithms
  written from `sim_telarray/common/sim_signal.c`: digital sum (block `with_dsum_trigger`, ~lines
  2638-2796; group sum trigger_mode 2, ~lines 3560-3680), discriminator (~lines 2275-2445), majority group
  logic branch (~lines 3228-3330), analog sum (~lines 2588-2634; group ~lines 3462-3500). It is not the
  compiled sim_telarray code: the reference class is sim_telarray source-level.
- obdeect kernel: `trigger.hpp` is header-only and has no Python binding. `trigger_kernel_driver.cpp`
  includes it and is compiled with clang++ at run time (`build_driver`). Inputs are the same arrays for
  both sides; G-EXACT on the fired flag and the first-sample time.
- Not exercised: majority amplitude mode (rise/fall, output amplitude), per-pixel threshold and gate
  variations (NC-TRG-06), digital-sum `dsum_offset` (the reference is run with 0 offset), interleaved FADCs.

## Findings from the source reading (to confirm in the container)

1. `dsum_presum_max = 0`: sim_signal.c tests `dsum_presum_max < 16777215`, so a literal 0 activates the
   clamp path with a limit of 0. obdeect treats 0 as "unlimited". Models set 127 (FlashCam), so no
   effect on the 8.0.0 set. Not tested.
2. `DSUM_DOUBLE` build variant: sim uses `/ (1 << shift)` instead of `>> shift` for the presum path and
   the no-presum path. Identical for non-negative values; differs for negative sums in the no-presum path.
   Default build (the `>>` branch) is what the reference implements.
3. obdeect logic-mode majority: the group's `q_min` is 0 when `output_amplitude` is 0, so
   `min_sigsum` is not applied to the group in logic mode. The sim_telarray logic branch of the group was not
   read to the end: check before claiming parity for `min_sigsum != 0` (no test case uses it yet).

## Topology (FC-TRG-02, NC-TRG-02, SST-TRG-01, LST-TRG-03)

Config side: `trigger_topology.parse_camera_triggers` parses the sim_telarray camera file named by the
telescope configuration (`camera_config_file`; syntax from sim_hessarray.tex). Obdeect side: the trigger
groups of the native camera model exported by simtools (`camera_common.export_model`). Key per group:
multiset of (pixel, required, sorted presum sources). Also checked: enabled-pixel coverage (each enabled
pixel in at least one group) and the enabled flag of every pixel.

Local results (adapter run on the generated telescope configurations, model 8.0.0):

| Telescope | Config groups | Obdeect groups | Unmatched | Uncovered enabled pixels (config / obdeect) |
| --- | --- | --- | --- | --- |
| MSTS-02 | 588 | 588 | 0 | 0 / 0 |
| MSTN-02 | 1855 | 1855 | 0 | 0 / 0 |
| SSTS-01 | 1910 | 1910 | 0 | 0 / 0 |
| LSTN-01 | 474 | 474 | 0 | 0 / 0 |
| LSTN-02 | 474 | 474 | 0 | 0 / 0 |
| LSTS-01 | 474 | 474 | 0 | 0 / 0 |

Notes: the six pixels of MSTS-02 without a group are disabled in the model (`enabled = 0`); the first
version of the check counted them and was corrected. The MSTS-02 model has 1764 pixels, 1758 enabled.
The generated array configuration (`CTAO.cfg`) of a local run is incomplete (the generator stops at the
CORSIKA settings, which are not set on the host), so the adapter reads the telescope configuration
`CTAO-<telescope>.cfg` directly. The harness cases run the generator in the container, where it completes.

## Current limit (FC-TRG-07, LST-TRG-05)

Analytic DC rule of `realize.hpp` on the exported model: current = (1 + k) x nsb_rate x collection_efficiency
x qe_scale x gain_scale x pm_gain x e x 1e6 x spe_norm (uA), star of k x NSB added to one pixel (median NSB
pixel), limit `electronics.pixel_current.limit_ua` = 20 uA. Local values:

| Telescope | star pixel current x1 / x10 / x100 (uA) | disabled at x1 / x10 / x100 |
| --- | --- | --- |
| MSTS-02 | 2.66 / 14.6 / 134.2 | no / no / yes |
| LSTN-01 | 2.33 / 12.8 / 117.4 | no / no / yes |

The obdeect side is not compared: the realized `pixel_trigger_disabled` flags are not written to the
`obdeect camera run` npz and are not exposed in the Python API (`_core.pyi`). The G-EXACT comparison
needs an obdeect output of the disabled set; this is a request to the obdeect owner.

## Bias curves (FC-TRG-04, NC-TRG-04, LST-TRG-02, SST-TRG-03)

`adapters/trigger_bias_run.py`: zero signal photons, one empty event per exposure window (1 us per event,
plan). Zero-photon stream: `obdeect sources run led --photons 0`, then `obdeect stream to-simtel` WITHOUT
`--bypass-optics 3` (that option refuses a stream without photons). For each NSB level and threshold:

- native: `obdeect camera run --nsb` on the exported model with `trigger.threshold` and `pixels.nsb_rate` x level.
  The zenith auto-scale is kept; `--nsb-scale` is not used because it conflicts with the auto-scale.
- reference: sim_telarray Bypass_Optics = 3, `nsb_scaling_factor` = level, threshold via `-C` placed before the
  input file (`asum_threshold`, `discriminator_threshold` or `dsum_threshold`, by trigger kind).

Analysis: `trigger_bias_curve.analyse_table` (rate, Poisson errors, worst ratio minus 1 above 100 Hz, threshold at
the nominal rate, safe threshold record-only without the proton table). Gate: equivalence, margin 0.10, on
`bias_worst_ratio_minus_1_x<level>` with `bias_worst_se_x<level>`.

Cases (not all run):
- `lst.trg.bias-curve-lstn01` (LST-TRG-02): container run (reference sim_telarray confirmed), thresholds 150/200/250,
  2000 events, NSB x1. Verdict FAIL. Counts native / sim_telarray: 150 mV 352 / 358 (ratio -1.7 %), 200 mV 16 / 44
  (ratio -64 %, about 3.6 sigma), 250 mV 1 / 1. The worst point (200 mV) drives the gate: bias_worst_ratio_minus_1_x1
  = -0.636 (se 0.106). Not explained yet; candidates: the native trigger at this threshold (analog-sum group timing or
  NSB pulse shape) vs sim_telarray; needs the 1e5-event statistics and an injection check before a conclusion.
- `flashcam.trg.bias-curve-msts02` (FC-TRG-04): thresholds 40-80 (dsum), 2000 events: NOT RUN.
- `nectarcam.trg.bias-curve-mstn02` (NC-TRG-04): thresholds 20-40 mV: NOT RUN.
- `sst.trg.bias-curve-ssts01` (SST-TRG-03): thresholds 7.5-8.5 (model threshold 8.05), NSB x1 and x5: NOT RUN.
  The FC/NC/SST threshold values are plan values, not checked against a run.

Statistics: at 2000 events (2 ms of exposure) a rate of 100 Hz gives 0.2 counts, so the smoke case is
UNDERPOWERED by design; a gate-grade run needs about 1e5 events per threshold (plan). Native timing on the host
was about 1.5 to 5 minutes per 2000 events.

Fixes made while running the bias case: (1) empty stream without `--bypass-optics`; (2) `-C` before the input
file; (3) zero-count points are log -inf in `threshold_at_rate`; (4) the output directory must be new per run
(the generator refuses an existing array configuration).

## Container verdicts (image obdeect-validation:mode3, reference sim_telarray 65363872)

Run with SKIP_BUILD=1, ENVIRONMENT=camera, one case at a time. All PASS: flashcam.trg.topology-msts02,
nectarcam.trg.topology-mstn02, sst.trg.topology-ssts01, lst.trg.topology-lstn01, lst.trg.topology-lstn02,
lst.trg.topology-lsts01, flashcam.trg.current-limit, lst.trg.current-limit. The topology cases do not call
sim_telarray; the current-limit cases do not either. The reference build was confirmed
(`/opt/mode3/REFERENCE_COMMIT` = 65363872913cb8ea533266504a68378a1c23a094) before these runs.


## LST NSB bias discrepancy: input comparison (LSTN-01 and LSTN-02)

Compared inputs (native = exported obdeect model 8.0.0; sim = generated sim_telarray telescope configuration):

| Item | native (obdeect model) | sim_telarray | match |
| --- | --- | --- | --- |
| Trigger kind / threshold | analog_sum, 200 | asum_threshold 200 | yes |
| Analog-sum shaping | no kernel (delta) | asum_shaping_file = none (delta) | yes |
| Analog-sum offset / clipping | 0 / 9999 | asum_offset 0 / asum_clipping 9999 | yes |
| Discriminator pulse | amplitude 6.5, 400-sample shape, gate 2.0 ns | discriminator_amplitude 6.5, discriminator_pulse_shape file (400 rows), gate 2.0 | yes |
| AC coupling (disc / FADC) | true / true | disc_ac_coupled 1, fadc_ac_coupled 1 | yes |
| Sampling / trace | 1.024 GHz, 40 samples, time_step 0.2441 ns | fadc_mhz 1024, 40 bins, DISC_BITS_PER_BIN 4 | yes |
| NSB per pixel | nsb_rate 0.1831 GHz (LSTN-01), x zenith auto-scale 1.033 at 20 deg | nightsky_background all: 0.233591 (LSTN-01), 0.241539 (LSTN-02), auto-scale airmass 0.84 0.29 | NO: ratio 1.276 |
| NSB ratio LSTN-02 | median 0.18937 | 0.241539 | ratio 1.276 |

Interpretation so far:
- The NSB normalisation differs by a constant factor 1.276 (1.235 after the auto-scale) in both LST camera
  configurations. A 24 to 28 % NSB excess in sim_telarray would raise the rates at every threshold; the 150 mV
  point agrees (352 vs 358), so the factor is probably a convention difference (unit or the altitude-dependent NSB
  spectrum correction) rather than a physical difference. Not yet resolved.
- AC coupling: obdeect subtracts an expected NSB baseline for AC-coupled discriminators (telescope.hpp: amplitude
  x area x gain x saturation x rate x spe mean); sim_telarray subtracts disc_off_scale x background (sim_signal.c).
  The two baselines are estimated differently; a threshold-dependent shift is possible.
- Analog-sum shaping, clipping, offset and the discriminator pulse are identical in the inputs.


## Bias-curve results, round 3 (container, reference sim_telarray 65363872)

| Case | Events / exposure | Points (threshold: native / sim_telarray) | Worst ratio - 1 (se) | Verdict |
| --- | --- | --- | --- | --- |
| lst.trg.bias-curve-lstn01-long | 20000 / 20 ms | 150: 3801/3696 (+2.8 %), 175: 1240/1277 (-2.9 %), 200: 365/351 (+4.0 %), 225: 103/83 (+24 %), 250: 28/22 (+27 %) | +0.273 (0.363) | UNDERPOWERED |
| flashcam.trg.bias-curve-msts02 (thresholds 40-80, first run) | 2000 / 2 ms | 40: 30/23; 50: 0/1; 60-80: 0/0 | +0.304 (0.362) | UNDERPOWERED (counts only at 40 mV) |
| nectarcam.trg.bias-curve-mstn02 (thresholds 20-40, first run) | 2000 / 2 ms | 20: 13/12; 25-40: 0/0 | +0.083 (0.434) | UNDERPOWERED |

The smoke-run discrepancy of LSTN-01 (16 native vs 44 sim at 200 mV, 2000 events) is NOT reproduced at 20000
events: 365 native vs 351 sim at 200 mV. Within the Poisson errors of the 2000-event run and the small-number
statistics, the first result is most likely a statistical fluctuation of the short run; the NSB normalisation
difference (below) does not show up as a threshold-dependent effect in the long run.

Power: the gate needs se <= margin / 4 = 0.025, i.e. about 1600 triggers per side at each point that carries the
worst case. At 2 ms exposure, rates of 100 kHz are needed; the plan's 1e5 events x 1 us (0.1 s) with
thresholds giving 10 kHz to 1 MHz is the gate-grade setting. The FC and NC cases were run at 2000 events and
are UNDERPOWERED by design.

NC-TRG-06 (threshold and output-amplitude variations): `nectarcam.trg.variations-mstn02` (adapters/trigger_variations.py)
records the model sigmas that the realisation draws from: discriminator_threshold_sigma 2.0 mV on a threshold of
28.6 mV (7.0 %), discriminator_output_var_percent 5.0 %. obdeect does not expose the realised per-pixel threshold
or output amplitude (no binding, no npz output), so the G-DIST comparison over 20 run-level realisations is NOT
IMPLEMENTED. Record-only.



### Round 3 final rerun results (container)

| Case | Events / exposure | Points (threshold: native / sim_telarray) | Worst ratio - 1 (se) | Verdict |
| --- | --- | --- | --- | --- |
| flashcam.trg.bias-curve-msts02 (40-80 first run, not repeated) | 2000 / 2 ms | 40: 30/23 | +0.304 (0.362) | UNDERPOWERED |
| nectarcam.trg.bias-curve-mstn02 (10-20 mV) | 2000 / 2 ms | 10: 2000/2000 (saturated); 12: 2000/1995; 15: 950/959; 20: 13/12 | +0.083 (0.434) at 20 mV | UNDERPOWERED |
| sst.trg.bias-curve-ssts01 (x1: 5-8.5 mV; x5: 5-8.5 mV) | 2000 / 2 ms | x1: 5: 33/24; 6: 1/1; 7-8.5: 0/0. x5: 5: 2000/2000; 6: 1999/1995; 7: 1445/1304 (+10.8 %); 7.5: 802/701 (+14.4 %); 8: 364/277 (+31.4 %); 8.5: 149/122 (+22.1 %) | x5: +0.314 (0.105); x1: +0.375 (0.369) | FAIL (x5: interval outside the 0.10 margin) |
| lst.trg.bias-curve-lstn01-long | 20000 / 20 ms | see above | +0.273 (0.363) | UNDERPOWERED |

SST interpretation: at x5 the native side is consistently above sim_telarray at every threshold (+11 % to +31 %,
the 8.0 mV point about 3 sigma), a systematic excess, not a fluctuation. The x1 counts are too small to decide.
The LST 200 mV discrepancy of the first run does not reproduce at 20000 events. The SST and LST excesses at
higher thresholds have the same sign; a common cause in the AC-coupled baseline or in the NSB normalisation
(LST: nightsky_background vs nsb_rate ratio 1.276; SST not yet compared) is the first thing to check.

Retry note: the first NectarCAM rerun ended with "truncated record payload" in the native stream read; the
second run completed (same inputs).

Remaining: NC-TRG-06 is record-only (see above). The FC, NC and SST cases need 1e5 events per point to be gate-grade.

## Limits of this package

- The bias-curve analysis (`trigger_bias_curve.py`) takes count tables. The native NSB-only run and the
  sim_telarray Bypass_Optics=3 NSB-only run are not wired, so no bias-curve case is in the suite.
- `safe_threshold` needs the proton rate table (science tests). Without it the metric is record-only.
- Topology (FC-TRG-02, NC-TRG-02, LST-TRG-03 membership, SST-TRG-01) and the current-limit check need
  the obdeect model export in the container; not run here.
