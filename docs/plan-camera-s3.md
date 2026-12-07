# Camera stage S3: single pe, linearity, pedestal NSB, pixel flat field, analysis methods

Package `camera-s3`. Scope: camera stimuli of LSTN-01, LSTN-02, LSTS-01, MSTN-02, MSTS-02, SSTS-01
(model 8.0.0). Retrofit flasher, pedestal, timing and trigger cases are unchanged (see
`plan-retrofit.md`); this package imports their functions (camera_timing.timing_metrics,
camera_pedestal.pedestal_metrics) and does not edit their files.

## Files

- `src/obdeect_validation/adapters/camera_methods.py`: pure analysis (no simulation); paired event
  bootstrap (`paired_bootstrap_se`), transfer-function bootstrap, gain and photostatistics ratios.
- `src/obdeect_validation/adapters/camera_stimuli.py`: run adapter, modes `single-pe`, `linearity`,
  `pedestal-nsb`, `pixel-flat`. Reuses camera_common (photons with automatic bunching, model export,
  alignment, null and injection) and the timing/pedestal metric functions of the retrofit adapters.
  Adds a per-run NSB scale (`native_run`, `simtel_run`).
- Tests: `tests/test_camera_methods.py`, `tests/test_camera_stimuli.py` (49 tests, synthetic data).
- Cases: `cases/camera/{single-pe,linearity,pedestal-nsb}-{lstn01,lstn02,lsts01,mstn02,msts02,ssts01}-8.0.0.json`,
  `cases/camera/pixel-flat-{lstn01,lstn02,lsts01,mstn02}-8.0.0.json`, and `cases/camera/*-lstn01-smoke.json`
  for each mode (4 smoke cases; the smoke linearity uses 1 and 10 pe, 200 events). Generator: a scratchpad
  script (not in the repo).

## Plan ID mapping

| Plan ID | Case id(s) | Function / mode | Gate (margin, reference) | Status |
| --- | --- | --- | --- | --- |
| LST-CAM-01, NC-CAM-01, FC-CAM-01, SST-CAM-01 | `camera.single-pe-*-8.0.0` | single-pe | charge bias G-EQ 1 %; spectrum AD+Holm reject = 0 | implemented |
| NC-REQ-05 | `camera.single-pe-mstn02-8.0.0` | single-pe, gain | two-Gaussian gain ratio G-EQ 1 % (paired bootstrap se). The G-ANA 2 % recovery needs the input gain: record only | partly |
| NC-REQ-06 | single-pe | photostatistics gain | ratio G-EQ 1 % (paired bootstrap se). G-ANA 2 % recovery: record only | partly |
| LST-CAM-04, NC-CAM-03, FC-CAM-04, SST-CAM-03/05 | `camera.linearity-*-8.0.0` | linearity | worst-level charge bias G-EQ 1 %; switch fraction diff G-EQ 0.02 (two-gain); clipping mismatch G-EXACT 0 (recorded per level); SST saturation G-ANA 1e-3 | implemented |
| LST-CAM-06, NC-CAM-04, SST-CAM-06 | linearity cases | linearity, camera_timing.timing_metrics per level | worst trigger-time difference G-EQ 0.1 ns (se: event cluster) | implemented |
| B-TEL-1010 (NC-REQ-03/SST-REQ-04 part) | linearity cases | intensity resolution per level sigma/mean of charge sum | worst relative difference G-EQ 3 % (paired bootstrap) | implemented (requirement curve: record) |
| B-TEL-1390 (LST-REQ-05, SST-REQ-04/05) | linearity cases | transfer-function deviation from the photon/pe levels | difference of the deviations G-EQ 3 % (bootstrap over events per level) | implemented |
| LST-CAM-03, NC-CAM-02, FC-CAM-02, SST-CAM-02/04/08 | `camera.pedestal-nsb-*-8.0.0` | pedestal-nsb | pedestal mean G-EQ 0.5 ADC, RMS G-EQ 2 % per NSB level; AC residual G-ANA 0.5 ADC (AC cameras); DC rise linearity G-ANA 0.02 (FlashCam) | implemented |
| LST-CAM-09 | `camera.pedestal-nsb-lstn01-8.0.0` (and LSTN-02, LSTS-01) | pedestal-nsb, afterpulse tail (>= 4 pe, NSB x1) | ratio G-EQ 5 % (paired) | implemented (LED light ~1 photon per LED, so the tail is NSB/afterpulse dominated) |
| LST-CAM-05, NC-REQ-08 | `camera.pixel-flat-{lstn01,lstn02,lsts01,mstn02}-8.0.0` | pixel-flat | relative pixel spread difference G-EQ 5 % (paired bootstrap) | implemented; "with flat-field coefficients" not implemented (no coefficient input) |
| LST-CAM-07 | - | none | - | NOT IMPLEMENTED: the QE group of each pixel (low/high pixel scale group) is not in the case inputs; needs the camera definition's group labels |
| LST-CAM-08 | - | none | - | NOT IMPLEMENTED: needs a parallel-beam angle source; the LED stream is camera-frame, not angle-scanned |
| FC-CAM-03 | - | functions only (`phase_quantisation_deviation`) | G-ANA 1e-6 | NOT IMPLEMENTED as a case: needs single-pe at fixed sub-sample times, not in the stimuli |
| FC-CAM-06, FC-CAM-07 | - | functions only (`transit_residual_ns`, `transit_residual_ks`) | G-DIST vs analytic | NOT IMPLEMENTED as a case: needs per-pixel transit offsets from both tools |
| SST-CAM-07 | - | functions only (`curved_assignment`) | assignment mismatch <= 1e-5 | NOT IMPLEMENTED as a case: needs the photon-to-pixel map from sim_telarray (save_photons) and obdeect |
| B-TEL-1030 (LST-REQ-05, SST-REQ-05) | - | functions only (`time_resolution_pair`) | < 2 ns at 5 pe, 0.125 pe/ns NSB | NOT IMPLEMENTED as a case: needs NSB runs with two independent time measurements per event |
| B-TEL-1380 (LST-REQ-05, SST-REQ-05) | - | functions only (`pixel_timing_resolution`) | < 1 ns for 20-2000 photons | NOT IMPLEMENTED as a case: needs a per-pixel photon-count scan of timing |
| B-TEL-0095 (SST-REQ-06) | - | none | UV fraction of muon images | NOT IMPLEMENTED here: a muon source stimulus, not a camera stimulus |

## Metric names (metrics.json)

- single-pe: `spe_charge_bias{,_se,_n}`, `spe_spectrum_reject`, `spe_spectrum_min_p`, `spe_gain_{native,sim}_adc`,
  `spe_gain_fit_ok`, `spe_gain_rel_diff{,_se}`, `spe_photostat_gain_{native,sim}_adc`, `spe_photostat_rel_diff{,_se}`,
  `spe_pe_per_pixel_{native,sim}`, `spe_bootstrap_replicas`.
- linearity (per level `lin<L>`): `_charge_bias{,_se,_n}`, `_pe_bias{,_se}`, `_pe_{native,sim}_mean`,
  `_event_count_delta`, `_trigger_time_diff_ns{,_se,_n}`, `_resolution_{native,sim,rel_diff,rel_diff_se}`;
  two-gain: `_switch_fraction_{diff,diff_se,native,sim}`, `_clip_mismatch`, `_above_max`, `_lg_hg_ratio_native`.
  Worst over levels: `lin_charge_bias_worst{,_se,_n}`, `lin_trigger_time_worst_ns`, `lin_trigger_time_worst_se_ns`,
  `lin_resolution_rel_worst{,_se}`, `lin_switch_fraction_diff_worst{,_se}`. Transfer: `tf_dev_native`, `tf_dev_sim`,
  `tf_dev_diff{,_se}`. SiPM cells: `sat_scale_dev_{native,sim}`.
- pedestal-nsb: `pedestal_<tag>_*` (camera_pedestal), `ac_residual_{native,sim}_nsb<k>_adc` (native `_se`),
  `dc_rise_linearity_native`, `ap_tail_rel{,_se}`, `ap_tail_{native,sim}_fraction`.
- pixel-flat: `pixel_spread_{native,sim}`, `pixel_spread_rel_diff{,_se}`, `pixel_flat_charge_{native,sim}_adc`.

## Conventions and limits

- Photon streams: `--photons` is LED photons per event; flat-field photons scale with LEDs x photons x events. obdeect
  limits rows; `make_photons` now bunches automatically, so high levels run (bunching is handled by camera_common).
- Photons per pe are not calibrated: `--photons-per-pe 4` (linearity, pixel-flat) and `--photons 1` (single pe,
  pedestal). The single-pe level is recorded as achieved pe (plan target 0.1 pe/pixel); the calibration is taken from the smoke run.
- Paired errors: the two tools share events in each run; ratios, fractions and bootstrap errors are paired (same resampled
  event indices for both tools). Identical inputs give zero error. The transfer-function bootstrap resamples events
  independently per level (levels are separate runs).
- Bootstrap: 30 replicas (`--bootstrap` changes it). Gain fits make the single-pe bootstrap the slowest part.
- Anderson-Darling p-values are floored at 0.001 by scipy. A floored value counts as below 0.001 before Holm.
- NSB multiples: sim_telarray `nsb_scaling_factor = k` and native `--nsb-scale k` (with `--nsb`). Whether both multiply the
  zenith auto-scale identically is checked by the pedestal RMS versus k in the smoke run.
- Injection variants: `--inject-scale 0.98` (analysis level, pe and ADC incl. pedestal). Charge and pedestal injections FAIL by construction.
- B-TEL-1030 "RMS x sqrt(2)": implemented as RMS of the difference of two measurements divided by sqrt(2); the plan wording
  is ambiguous and needs confirmation before a requirement verdict.

## Verdicts

See the final report of this round (smoke runs, LSTN-01). Full-statistics runs: not run.
