# S5 showers: image parameters, SST debugging and differential response

Package `showers`. Scope: stage S5 of the validation plan (lst.md, mst-*.md, sst.md, README section 2a).
Modules: `adapters/shower_images.py` (pure analysis), `adapters/shower_chain_params.py` (chain adapter with
saturation and book-keeping), `adapters/shower_differential.py` (differential gate and case entry point).
`adapters/chain_optics.py` got one option (`--atmosphere-table`, default unchanged; owner finished, allowed by the coordinator).
Unit tests: `tests/test_showers_images.py`, `..._chain_params.py`, `..._saturation.py`, `..._differential.py`,
`..._atmosphere.py`: 34 passed locally (`python -m pytest -q -p no:cacheprovider tests/test_showers_*.py`).

## Plan test ID -> case -> adapter -> gate -> status

| Plan ID | Case id | Adapter | Gate | Status |
| --- | --- | --- | --- | --- |
| LST-SHW-02 Hillas (size, width, length, time gradient) | `lst.shw.hillas-{lstn01-gamma20,lstn01-gamma40,lstn01-gamma60,lstn01-proton20,lstn01-az180,lstn02-gamma20,lsts01-gamma20}-8.0.0`, `mst.shw.hillas-{mstn02,msts02}-gamma20-8.0.0`, `sst.shw.hillas-ssts01-gamma20-8.0.0` | shower_chain_params | `hillas_{size,width,length,time_gradient}_rel` G-EQ 1 %; `hillas_dist_rejected` = 0 (G-DIST, KS p, Holm) | implemented; **not run in the container** |
| LST-SHW-03 trigger multiplicity | same cases | shower_chain_params | `trigger_multiplicity_diff`: record (no plan margin); trigger probability gated in chain_optics | implemented |
| LST-SHW-04 saturation | same cases (LSTN-01 and LSTN-02 etc. with LST camera) | shower_chain_params `saturation_metrics` | `lg_fraction_diff` (absolute), `saturated_charge_rel` (G-EQ 1 %) as record | implemented; **layout of adc_samples not verified** (see below); 3-10 TeV selection not applied |
| LST-SHW-05 off-axis pe | per case, `pe_ratio_vs_cog_distance` | shower_chain_params | gate needs diffuse gammas | **BLOCKED**: no diffuse input in fixtures/inputs.json; recorded only |
| LST-SHW-06 muon rings | none | shower_images `ring_fit` (unit-tested) | G-EQ 1 %, G-ANA 2 % | **BLOCKED**: no muon input; `cases/cal/muon-ring-yield.json` is the calibration muon case, not LST-SHW-06 |
| LST-SHW-01 / SST-DBG-00/01 chain | `sst.dbg.chain-reference-fix` (existing), `chain.optics-bypass1-*` | chain_optics | chain_pe_bias G-EQ 1 % | see container section |
| Differential, azimuth 0/180 (README 2a), ratio of responses 1 % | `lst.shw.differential-azimuth-lstn01-8.0.0` (+ injection) | shower_differential | `differential_value` G-EQ 1 % | implemented; container run below |
| Differential, atmosphere aerosol pair A/B (README 2a), absolute 0.2 % | `lst.shw.differential-atmosphere-lstn01-8.0.0` (+ injection) | shower_differential + site_atmosphere.make_aerosol_pair | `differential_value` G-EQ 0.2 % | implemented; **not run**. The obdeect atmosphere stage is not exercised (see limits) |
| SST-DBG-02 optics-only photon comparison | none | - | - | **NOT IMPLEMENTED**: needs a Bypass_Optics=0 photon dump from sim_telarray; not checked whether it writes one |
| SST-DBG-03 factor book-keeping | `details.json` of every chain case (`bookkeeping_sst_dbg_03`) | shower_chain_params `bookkeeping` | report, no gate | implemented as a report; the camera filter angle convention and focal-surface z are marked "to be confirmed" |
| SST-DBG-04 point source 0/2/4 deg | none | - | - | **NOT IMPLEMENTED**: `sources.point-source` is an isotropic emission check, not an off-axis point source into a telescope; a new stage-2 adapter is needed. **Not run** |
| SST-DBG-05 camera-body shadow M1->M2 | none | - | - | **NOT IMPLEMENTED**: needs obdeect obscurer options on the M1->M2 leg (not in the CLI wrapper used by chain_optics); the SST-DBG-00 result (below) stays the input |

## Cases (8.0.0)

Chain cases (`cases/{lst,mst,sst}/hillas-*-8.0.0.json`): each has a `null` variant (second sim_telarray seed) and an
`injection` variant (`--inject-scale 0.98`, expect FAIL: size -2 % > 1 % margin). Saturation metrics are
record-only. Differential cases (`cases/lst/differential-*-8.0.0.json`): injection variant
(`--inject-scale-b 0.98`, expect FAIL); no null variant (two equal runs are trivially equal).

Zenith and variants: inputs exist for North gamma 20/40/60 deg (LSTN-01; LSTN-02 at 20 deg only), North proton 20 deg,
North az180 20 deg, South gamma 20 deg (LSTS-01, MSTS-02, SSTS-01). Not created: South 40/60 deg and any South
proton (no inputs). South 3000-event input `gamma-20deg-South-100-3000GeV-n3000.iact` was installed (CORSIKA finished)
but no case was pointed at it in this round.

## Container runs

Reference: `obdeect-validation:mode3`, `/opt/mode3/REFERENCE_COMMIT` = 65363872913cb8ea533266504a68378a1c23a094 (checked).
Runs are one at a time; intermediates are removed by the runner after each case.

- `sst.dbg.chain-reference-fix` (SSTS-01 South, 100 showers, earlier run in this package, before the coordinator's
  reference re-check): chain_pe_bias +0.1194 +- 0.0339 (n = 46): FAIL against 1 %; chain_trigger_prob_diff_worst
  +0.100 +- 0.044: FAIL against 0.02; time bias -0.015 +- 0.076 ns; image chi2 1.18. The coordinator reports a re-run
  with the pinned reference at -0.16 % +- 1.77 % (n = 52, UNDERPOWERED); that run is not repeated here.
- Azimuth differential `lst.shw.differential-azimuth-lstn01-8.0.0` (LSTN-01; variant A = az180 input, telescope azimuth
  0 deg; variant B = default input, 180 deg; 100 showers each; reference 65363872): chain_pe_bias A = +0.09 % +- 0.38 %,
  B = -0.37 % +- 0.24 %; ratio of responses -0.46 % +- 0.45 % (90 % CI [-1.20 %, +0.27 %]): **UNDERPOWERED** against the
  1 % margin (se must be <= 0.25 %, i.e. about 4x the events; the 3000-event South input is not LSTN-01 North).
  The injection variant was not run. Runtime about 2 minutes for the case.
- Not run in the container: SST-DBG-04 (not implemented), the atmosphere differential, the injection variants, the Hillas cases.

## Known limits

- adc_samples layout: `(gains, pixels, samples)` with gain 0 high and gain 1 low is assumed from `camera_common`;
  the single-gain 2-D case returns no saturation. Not yet verified on an LST camera file (no local file, see container output).
- The atmosphere option changes the sim_telarray atmospheric_transmission of both runs only. The obdeect propagation
  keeps the zero-depth table, so the atmosphere differential does not test the obdeect atmosphere stage.
- Hillas relative differences use the mean of per-event relative differences (cluster se), not a ratio of means.
- Tail-cut thresholds are the conventional 8/4 pe for all cameras (assumption, recorded in details.json).

## Requested changes to shared files

Done in this package: `chain_optics.py` gained `--atmosphere-table` (default unchanged, tested). Still needed:
a point-source adapter for SST-DBG-04; obdeect obscurer options for SST-DBG-05.

## Changelog

`docs/changes/31.feature.showers.md`.
