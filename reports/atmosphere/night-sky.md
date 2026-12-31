# Night-sky background

Scope: pixel rates from night-sky light (NSB) in the obdeect camera, the spectral folding used to derive the model rates, and the obdeect night-sky photon sources. Spatially resolved sky (stars, Milky Way, NSB-05) is not implemented and not tested.

## Summary

| Test | Reference | Result | Outcome | Test definition |
|---|---|---|---|---|
| Pixel p.e. rate from pedestal variance, 4 telescopes (NSB-01), limit 2 % | sim_telarray | largest difference 0.59 % | agrees (4 of 4) | [site.nsb.pixel-rate-lstn01](../../cases/site/nsb-pixel-rate.json), [site.nsb.pixel-rate-mstn02](../../cases/site/nsb-pixel-rate.json), [site.nsb.pixel-rate-msts02](../../cases/site/nsb-pixel-rate.json), [site.nsb.pixel-rate-ssts01](../../cases/site/nsb-pixel-rate.json) |
| Pixel rate at 20°, 40°, 60° (NSB-09), limit 1 % | sim_telarray | largest difference 0.47 % | agrees (4 of 4) | [site.nsb.zenith-lstn01](../../cases/site/nsb-zenith.json), [site.nsb.zenith-mstn02](../../cases/site/nsb-zenith.json), [site.nsb.zenith-msts02](../../cases/site/nsb-zenith.json), [site.nsb.zenith-ssts01](../../cases/site/nsb-zenith.json) |
| Zenith scaling factor (NSB-03) | closed form | max. difference 2.2e-16; factor at 20° 1.033 | agrees | [site.nsb.autoscale-formula](../../cases/site/nsb-autoscale-formula.json) |
| Moonlight ×5, ×20: pedestal and accidental trigger rate (NSB-06) | sim_telarray | pedestal RMS within 0.09 %; trigger-rate comparison lacks counts | inconclusive (statistics) | [site.nsb.moon-levels-ssts01](../../cases/site/nsb-moon-levels.json) |
| Spectrum folded with telescope efficiencies (NSB-02), limit 1 % | sim_telarray testeff | LST -0.6 %; MST NectarCam -0.2 %; MST FlashCam +0.2 %; SST -3.1 % | agrees (3), **differs** (1) | [site.nsb.spectral-folding-lstn01](../../cases/site/nsb-spectral-folding.json), [site.nsb.spectral-folding-mstn02](../../cases/site/nsb-spectral-folding.json), [site.nsb.spectral-folding-msts02](../../cases/site/nsb-spectral-folding.json), [site.nsb.spectral-folding-ssts01](../../cases/site/nsb-spectral-folding.json) |
| Moonlit to dark ratio (NSB-08), limit 1 % | sim_telarray testeff | largest difference 4.28 % | agrees (3), **differs** (1) | [site.nsb.dark-moon-lstn01](../../cases/site/nsb-dark-moon.json), [site.nsb.dark-moon-mstn02](../../cases/site/nsb-dark-moon.json), [site.nsb.dark-moon-msts02](../../cases/site/nsb-dark-moon.json), [site.nsb.dark-moon-ssts01](../../cases/site/nsb-dark-moon.json) |
| Night-sky source preset through obdeect optics (NSB-04), limit 2 % | model pixel rate | rate -12.8 ± 0.3 % | **differs** | [site.nsb.source-preset-lstn01](../../cases/site/nsb-source-preset.json) |
| Dark-sky level of the model spectrum (NSB-07) | LONS measurement | model / LONS 1.10 | reported, no limit | [site.nsb.dark-sky](../../cases/site/nsb-dark-sky.json) |
| Night-sky photon generator: rate, directions, impact parameters, times | analytic; rate and directions also nsbls | photon yield obdeect / nsbls − 1 = +0.00 ± 0.08 % | agrees | [sources.night-sky](../../cases/sources/night-sky.json) |
| Night-sky photons to camera p.e. | analytic | p.e. / expectation 1.010 | agrees | [sources.night-sky-camera](../../cases/sources/night-sky-camera.json) |

## Pixel rates and pedestals

Camera-only comparison: both cameras receive the model pixel rate; the p.e. rate is derived from the pedestal variance (1000 events per zenith setting; 300 per moonlight level). The optics and the atmosphere are not involved.

![Pixel rate and pedestal differences](figures/nsb_rates.png)

Error bars: 90 % interval. Shaded: accepted range. Left: pixel rate. Right: pedestal RMS at moonlight levels.

Accidental trigger rates at ×5 and ×20: largest relative difference 300 % ± 316 % (×5) and 1.5 % ± 4.0 % (×20) (standard errors), limit 10 %. The statistics do not suffice: no statement on the accidental trigger rate is possible.

## Spectral folding

The simtools efficiency calculation is compared with sim_telarray `testeff` for the same spectrum and efficiency files. obdeect ray tracing is not involved.

![Spectral folding](figures/nsb_spectra.png)

Shaded: ±1 %. Outside the limit: SST (dark rate), SST (moonlit ratio). Cause not investigated.

## Night-sky photon sources

- The source preset traced through obdeect optics gives 0.204 GHz per pixel; the LST model value is 0.234 GHz. Outcome against the 2 % limit: **differs**. Cause not investigated. The pixel-rate tests above use the model pixel rate, not this preset.
- The generator test uses one wavelength (400 nm). Photon yield and arrival directions of obdeect and `nsbls` agree.
- Impact parameters and arrival times differ between obdeect and `nsbls` (reported, no limit): mean arrival time difference 1.37 ns, arrival time standard deviation 0.29 ns (obdeect) and 3.62 ns (`nsbls`). The obdeect distributions agree with the analytic expectation; those of `nsbls` do not. The test record attributes this to two geometry sampling errors in `nsbls` (listed in the run's `details.json`); they are not verified independently here.

## Reliability of the tests

- A deliberate error in the simulated data was detected in 9 tests: `site.nsb.pixel-rate-lstn01`, `site.nsb.pixel-rate-mstn02`, `site.nsb.pixel-rate-msts02`, `site.nsb.pixel-rate-ssts01`, `site.nsb.zenith-lstn01`, `site.nsb.zenith-mstn02`, `site.nsb.zenith-msts02`, `site.nsb.zenith-ssts01`, `site.nsb.moon-levels-ssts01`.
- For 13 of 22 tests no sensitivity test of the physics exists: either none is defined, or only the computed result was altered, which checks the comparison arithmetic and not the ability to see a simulation error.
- Reference self-test (sim_telarray with a second seed in place of obdeect) passed: `site.nsb.pixel-rate-lstn01`, `site.nsb.pixel-rate-mstn02`, `site.nsb.pixel-rate-msts02`, `site.nsb.pixel-rate-ssts01`, `site.nsb.zenith-lstn01`, `site.nsb.zenith-mstn02`, `site.nsb.zenith-msts02`, `site.nsb.zenith-ssts01`.
- Reference self-test not passed: `site.nsb.moon-levels-ssts01` (inconclusive (statistics)).

## Source files

Test definitions are linked in the summary table. Numbers and figures are read from the run directories `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release` (per test: `summary.json` with limits, `<identifier>/details.json` and work files). Page generator: `scripts/review/` and `scripts/review_reports.py`.
