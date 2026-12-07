# Retrofit of the sim_telarray comparisons to the equivalence gates

Package `retrofit`. Scope: the existing obdeect-vs-sim_telarray comparison adapters. The 7.0.0 cases are
unchanged (regression); their metric keys are unchanged. Nothing here was run in the container (no
sim_telarray, simtools or CORSIKA locally): all analysis code is unit-tested with synthetic data
(`tests/test_retrofit.py`).

## Metric names (written to metrics.json)

Gate quantities: `<q>` = signed value (relative difference obdeect/reference - 1, or absolute difference
[ns] where the plan margin is absolute), `<q>_se` = standard error (event-cluster), `<q>_n` = events
(clusters) used. Worst case = largest |value| / margin, with its se.

| Adapter | Metric names | se method |
| --- | --- | --- |
| camera_flasher | `pe_bias`, `pe_bias_se`, `pe_bias_n`, `charge_bias`, `charge_bias_se`, `charge_bias_n` | ratio cluster se (existing) |
| camera_pedestal (per tag `off`, `nsb`) | `pedestal_<tag>_mean_diff_adc`, `_se`, `_n`; `pedestal_<tag>_rms_ratio_minus_one`, `_se`, `_n` | paired event se; jackknife over events for the median RMS |
| camera_timing | `trigger_time_diff_ns`, `trigger_time_diff_ns_se`, `trigger_time_diff_ns_n` | event cluster (existing) |
| camera_trigger | `trigger_fraction_diff_worst`, `_worst_se`, `_worst_n`, `_worst_photons_per_led` (all intensities in details.json `points[].fraction_diff`, `fraction_diff_se`) | paired discordant formula |
| camera_shower | `pe_bias`, `pe_bias_se`, `pe_bias_n`; `local_time_diff_ns`, `_se`, `_n` (only with >= 2 clusters) | existing cluster se |
| chain_optics | `chain_pe_bias`, `_se`, `_n`; `chain_time_bias_ns`, `_se`, `_n`; `chain_image_chi2`, `_se`, `_n` (record); `chain_trigger_prob_diff_worst`, `_se`, `_n` | event cluster |
| simtools_validate_optics | `psf_d80_rel_worst`, `_n`; `eff_area_rel_worst`, `_n`; `eff_flen_rel_worst`, `_worst_se` = `eff_flen_rel_worst_se`, `eff_flen_rel_n` | eff_flen only (simtools `eff_flen_err`); psf and area have no uncertainty |
| source_comparison muon-track | `yield_ratio_minus_one`, `_se`, `_n`; `time_bias_ns`, `_se`, `_n` | yield: existing Poisson-type se of weight sums; time: unpaired se (existing) |
| source_comparison night-sky | `yield_ratio_minus_one`, `_se`, `_n`; `time_bias_ns`, `_se`, `_n` | yield: Poisson-type se of weight sums; time: unpaired se (existing) |
| laser-beam | none (no yield or time gate in this adapter) | - |

Note: the names are the keys of the adapter; the case JSON references the same keys.

## Flags

| Adapter | `--null-reference` | injection flag |
| --- | --- | --- |
| camera_flasher, camera_pedestal, camera_timing, camera_trigger (base parser in camera_common) | second sim_telarray run (seed `SIMTEL_RANDOM_SEED + 1`) replaces the candidate | `--inject-scale f`: candidate detected pe and ADC amplitude x f (analysis level, `camera_common.injection_scale_native`); trigger uses the candidate photon count round(f n) (photon level, trigger decision made by obdeect); `--inject-time-shift-ns dt` (timing, analysis level) |
| camera_shower | not implemented: raises "null test not implemented" (candidate is the native npz with EventIO; a converter is needed); the run is BLOCKED | `--inject-scale f`: native pe x f (analysis level) |
| chain_optics | second direct sim_telarray run (seed `NULL_SEED`) replaces the candidate | `--inject-scale f`, `--inject-time-shift-ns dt`: candidate photoelectrons x f and photon-frame times + dt (analysis level, `inject_candidate`) |
| simtools_validate_optics | sim_telarray with `simulation_seed` 2 replaces obdeect | `--inject-scale f`: obdeect effective area x f; `--inject-psf-scale f`: obdeect D80 x f |
| source_comparison muon-track | RuntimeError: fake-muon has no seed option | `--inject-scale`, `--inject-time-shift-ns` (candidate weights / times, analysis level) |
| source_comparison night-sky | nsbls run 2 (`--run 2`) replaces the candidate | same as muon-track |
| source_comparison laser-beam | no flags | no flags |

## Cases (model 8.0.0)

Equivalence margins: pe / charge 1 %, pedestal 0.5 ADC and RMS 2 %, trigger fraction 0.02, timing 0.1 ns,
f_eff 0.05 %, chain pe 1 %, chain time 0.1 ns, chain trigger 0.02. Every case has a null variant and an
injection variant with expect FAIL.

| Plan ID | Case id | Adapter | Gate | Status |
| --- | --- | --- | --- | --- |
| LST-CAM-04 | `camera.flasher-lstn01-8.0.0`, `camera.flasher-lstn02-8.0.0`, `camera.flasher-lsts01-8.0.0` | camera_flasher | pe_bias, charge_bias: G-EQ 1 % | implemented, not run |
| NC-CAM-03 | `camera.flasher-mstn02-8.0.0` | camera_flasher | G-EQ 1 % | implemented, not run |
| FC-CAM-04 | `camera.flasher-msts02-8.0.0` | camera_flasher | G-EQ 1 % | implemented, not run |
| SST-CAM-05 | `camera.flasher-ssts01-8.0.0` | camera_flasher | G-EQ 1 % | implemented, not run |
| LST-CAM-02 / -03 | `camera.pedestal-lstn01-8.0.0`, `-lstn02-`, `-lsts01-` | camera_pedestal | G-EQ 0.5 ADC / 2 % (off and nsb) | implemented, not run |
| NC-CAM-02 | `camera.pedestal-mstn02-8.0.0` | camera_pedestal | G-EQ 0.5 ADC / 2 % | implemented, not run |
| FC-CAM-02 | `camera.pedestal-msts02-8.0.0` | camera_pedestal | G-EQ 0.5 ADC / 2 % | implemented, not run |
| SST-CAM-02 | `camera.pedestal-ssts01-8.0.0` (new) | camera_pedestal | G-EQ 0.5 ADC / 2 % | implemented, not run |
| LST-CAM-06 | `camera.timing-lstn01-8.0.0`, `-lstn02-`, `-lsts01-` | camera_timing | G-EQ 0.1 ns | implemented, not run |
| NC-CAM-04 | `camera.timing-mstn02-8.0.0` | camera_timing | G-EQ 0.1 ns | implemented, not run |
| FC-CAM-05 | `camera.timing-msts02-8.0.0` | camera_timing | G-EQ 0.1 ns | implemented, not run |
| SST-CAM-06 | `camera.timing-ssts01-8.0.0` (new) | camera_timing | G-EQ 0.1 ns | implemented, not run |
| LST-TRG-01 | `camera.trigger-turnon-lstn01-8.0.0`, `-lstn02-`, `-lsts01-` | camera_trigger | G-EQ 0.02 | implemented, not run |
| NC-TRG-03 | `camera.trigger-turnon-mstn02-8.0.0` | camera_trigger | G-EQ 0.02 | implemented, not run |
| FC-TRG-03 | `camera.trigger-turnon-msts02-8.0.0` | camera_trigger | G-EQ 0.02 | implemented, not run |
| SST-TRG-02 | `camera.trigger-turnon-ssts01-8.0.0` (new) | camera_trigger | G-EQ 0.02 | implemented, not run |
| LST-SHW-01 | `chain.optics-bypass1-8.0.0`, `-40deg-`, `-60deg-`, `-az180-`, `-proton-`, `-south-` | chain_optics | G-EQ pe 1 %, time 0.1 ns, trigger 0.02; chi2 recorded | implemented, not run |
| MST-OPT-01 | `chain.optics-bypass1-mstn-8.0.0`, `chain.optics-bypass1-msts-8.0.0` | chain_optics | as above | implemented, not run |
| SST-DBG-01 | `chain.optics-bypass1-ssts-8.0.0` | chain_optics | as above | implemented, not run; input size to confirm (>= 3000 showers needed) |
| SST-DBG-00 | `sst.dbg.chain-reference-fix` (file `cases/chain/sst-dbg-chain-reference-fix-8.0.0.json`) | chain_optics | as above | implemented; the reference build is chosen by the container (`SIMTEL_BINARY`), not by the case |
| LST-OPT-02 | `optics.lst-8.0.0`, `optics.lsts-8.0.0` | simtools_validate_optics | eff_flen G-EQ 0.05 %; psf and area recorded (no se) | implemented, not run |
| MST-OPT-01 | `optics.mst-8.0.0`, `optics.mstn02-8.0.0`, `optics.msts02-8.0.0` | simtools_validate_optics | as above | implemented, not run |
| SST-OPT-02 | `optics.sst-8.0.0` | simtools_validate_optics | as above | implemented, not run |
| (not a plan gate) | `camera.shower-lsts-*-8.0.0` | camera_shower | not created (null test blocked, see below) | NOT IMPLEMENTED |

Fixtures: `fixtures/optics-inputs/optics-{lst,lsts,mst,mstn02,msts02,sst}-8.0.0.json` (copies, model 8.0.0).

## Not implemented, blocked, or limited

- camera_shower null test: candidate side is the native npz plus EventIO; needs a converter like
  `camera_common.simtel_as_native`. The run is BLOCKED with a clear message.
- PSF D80 and effective area: the simtools table has no uncertainty, so no `_se` is written and the
  2 % / 0.5 % equivalence gates cannot be evaluated; the optics cases record them and keep the 7.0.0
  acceptance limits as gates. Injection on optics uses area x 0.9 (caught by the 2 % acceptance limit).
- Muon null test: fake-muon has no seed option; the adapter raises.
- Image chi2 (chain): no plan margin; recorded with its se.
- Trigger injection: the candidate photon count is rounded, so 0.98 does not change 4..8 photons; the
  injection case uses 0.75.
- Yield se (muon, night sky) is the Poisson-type error of weight sums, not an event-cluster error,
  because per-event weights are not read by these adapters.
- Null test of the sim_telarray second seed relies on `-C random_seed=...` given after the base options
  (same pattern as the existing `maximum_telescopes` override); to be confirmed in the container.
- SST camera pedestal, timing and trigger: the case copies use the same camera adapter and simtel
  command as SST flasher (`camera_common.simtel_argv` has no SST-specific define). Not verified in
  the container.
- Not run: no container, no sim_telarray; only the synthetic tests and case JSON validation were run.
