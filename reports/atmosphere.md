# Atmosphere, site, night sky

[Index](README.md)

4 FAIL, 2 UNDERPOWERED, 1 BLOCKED, 28 PASS, 4 RECORDED (cases).

**Read with these caveats**

- SITE-NSB-02/08 for SSTS-01: the simtools pixel rate appears to use the primary reflectivity for the
  secondary mirror (unverified finding).

## Atmosphere

Atmospheric transmission and profiles: tables and interpolation against independent calculations,
and response of the chain to a profile change.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SITE-ATM-01 | Extinction vs Beer–Lambert | model | `max_transmission_absolute_error` 0 (0 ± 1e-12) | PASS | – | – | `propagation.extinction-analytic` [case](../cases/propagation/extinction-analytic.json) [code](../src/obdeect_validation/adapters/extinction_analytic.py) |
| SITE-ATM-02 | Extinction vs sim_telarray tables (North and South, 8.0.0 `atmospheric_transmission`) | sim_telarray | `thinning_count_residual_sigma` 2.77 (0 ± 5) | PASS | ok | caught | `propagation.extinction-simtel-table` [case](../cases/propagation/extinction-simtel-table.json) [code](../src/obdeect_validation/adapters/extinction_reference.py) |
| SITE-ATM-03 | Refraction and timing vs CORSIKA atmprof (North winter/summer, South winter/summer) | corsika | `max_travel_time_absolute_error_ns` 0.00163 (0 ± 0.003) | PASS | ok | caught | `propagation.atmosphere-corsika` [case](../cases/propagation/atmosphere-corsika.json) [code](../src/obdeect_validation/adapters/atmosphere_reference.py) |
| SITE-ATM-04 | Curved atmosphere 60–87° | analytic | `max_transmission_relative_error_vs_chapman` 0.00271 (0 ± 0.0028) | PASS | ok | caught | `propagation.curvature-chapman` [case](../cases/propagation/curvature-chapman.json) [code](../src/obdeect_validation/adapters/curvature_chapman.py) |
| SITE-ATM-05 | Telescope altitude between table levels (telescopes at different heights in the layouts) | model | `south_max_transmission_absolute_error` 2.22e-16 (0 ± 1e-06) | PASS | – | – | `site.atmosphere.platform-heights` [case](../cases/site/atm-platform-heights.json) [code](../src/obdeect_validation/adapters/site_atmosphere.py) |
| SITE-ATM-06 | Seasonal molecular profiles (Rayleigh, O₃, NOx; `Molecular_extinction...`) | sim_telarray | `extinction_node_max_error` 5e-08 (0 ± 1e-06) | PASS | ok | caught | `site.atmosphere.season-north` [case](../cases/site/atm-season-north.json) [code](../src/obdeect_validation/adapters/site_season.py) |
| SITE-ATM-07 | Aerosol / cloud layer table (stress: layer at 5 km, τ = 0.3) | model | `layer_difference_max_abs_error` 5.55e-17 (0 ± 1e-06) | PASS | – | – | `site.atmosphere.layer-5km` [case](../cases/site/atm-layer-5km.json) [code](../src/obdeect_validation/adapters/site_atmosphere.py) |
| SITE-ATM-09 | Wavelength sampling: photons outside table range rejected, not clamped | model | `scatter_sphere_control_weight_vs_stream_rel` 7.1e-16 (0 ± 1e-09) | PASS | – | – | `propagation.loss-accounting` [case](../cases/propagation/loss-accounting.json) [code](../src/obdeect_validation/adapters/direction_losses.py) [code](../src/obdeect_validation/adapters/loss_accounting.py) |
| SITE-ATM-10 | Synthetic simtools ECSV atmosphere | analytic | – | BLOCKED | BLOCKED | BLOCKED | `propagation.simtools-synthetic-atmosphere` [case](../cases/propagation/simtools-synthetic-atmosphere.json) [code](../src/obdeect_validation/adapters/synthetic_atmosphere_tables.py) |
| SITE-ATM-12 | Seasonal molecular profiles (3 North, 2 South; deviations up to 9 % from the Prod3 profiles, `atmohead…`) | sim_telarray | `season_north_intermediate_over_winter` -0.000625 ± 0.000914 (0 ± 0.002) | UNDERPOWERED | UNDERPOWERED | caught | `site.atmosphere.season-profiles` [case](../cases/site/atm-season-profiles.json) [code](../src/obdeect_validation/adapters/site_season.py) |
| SITE-ATM-13 | Vertical extinction of the South transmission table vs Patat et al. 2011 (Paranal, 2635 m; scale Rayleigh … | model | – | RECORDED | – | – | `site.atmosphere.patat-south` [case](../cases/site/atm-patat-south.json) [code](../src/obdeect_validation/adapters/site_atmosphere.py) |
| SITE-ATM-14 | Aerosol stress table: power law k ∝ λ^−1.39 (La Silla), plus a volcanic episode (+0.04–0.09 mag in V) | model | – | RECORDED | – | – | `site.atmosphere.aerosol-pair` [case](../cases/site/atm-aerosol-pair.json) [code](../src/obdeect_validation/adapters/site_atmosphere.py) |
| SITE-ATM-15 | Profile heights: geometric vs geopotential conversion of the atmospheric profiles (`geopot.cc`, EGM2008 … | independent | `north_closed_form_max_abs_difference_m` 5.51 (≤ 5) | FAIL | FAIL | caught | `site.atmosphere.geopotential-heights` [case](../cases/site/atm-geopotential-heights.json) [code](../src/obdeect_validation/adapters/site_geopotential.py) |
| SITE-ATM-16 | Telescope platform heights 2143–2215 m (layout document) and illuminator heights (ILLN-01 +137 m, ILLN-02 … | model | `south_max_transmission_absolute_error` 2.22e-16 (0 ± 1e-06) | PASS | – | – | `site.atmosphere.platform-heights` [case](../cases/site/atm-platform-heights.json) [code](../src/obdeect_validation/adapters/site_atmosphere.py) |

## Night-sky background

Night-sky background: spectrum folded with the telescope response, pixel rates and their response to
zenith angle and brightness. Reference: model value or sim_telarray `testeff`.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SITE-NSB-01 | Pixel pe rate from `nsb_pixel_rate` (per telescope) in obdeect camera vs sim_telarray pedestal events | sim_telarray | `nsb1_z20_rate_ratio_minus_one` 0.00272 ± 0.00399 (0 ± 0.02) | PASS LSTN-01, MSTN-02, MSTS-02, SSTS-01 | ok | caught | `site.nsb.pixel-rate-lstn01` [case](../cases/site/nsb-pixel-rate.json) [code](../src/obdeect_validation/adapters/site_nsb_rate.py) |
| SITE-NSB-02 | Spectrum folding: B&E reference spectrum × reflectivity × filter × light guide × QE → pixel rate … | sim_telarray | `nsb_reference_relative_difference` -0.0306 (0 ± 0.01) | FAIL SSTS-01; PASS LSTN-01, MSTN-02, MSTS-02 | FAIL | caught | `site.nsb.spectral-folding-ssts01` [case](../cases/site/nsb-spectral-folding.json) [code](../src/obdeect_validation/adapters/site_nsb_spectrum.py) |
| SITE-NSB-03 | Zenith dependence `nsb_autoscale_airmass` (X = (1 − 0.96 sin²z)^−½) | analytic | `autoscale_formula_at_zenith_20deg` 1.03 (1.03 ± 0.0005) | PASS | ok | caught | `site.nsb.autoscale-formula` [case](../cases/site/nsb-autoscale-formula.json) [code](../src/obdeect_validation/adapters/site_nsb.py) |
| SITE-NSB-04 | Night-sky source preset (photons in the sky frame, through optics) vs `nsb_pixel_rate` route | simtools | `preset_over_model_rate_minus_one` -0.128 ± 0.00317 (0 ± 0.02) | FAIL LSTN-01 | FAIL | caught | `site.nsb.source-preset-lstn01` [case](../cases/site/nsb-source-preset.json) [code](../src/obdeect_validation/adapters/site_nsb_preset.py) |
| SITE-NSB-06 | Moon levels ×5, ×20 (SiPM telescopes) | sim_telarray | `bias_worst_ratio_minus_1_x5` 3 ± 3.16 (0 ± 0.1) | UNDERPOWERED SSTS-01 | UNDERPOWERED | caught | `site.nsb.moon-levels-ssts01` [case](../cases/site/nsb-moon-levels.json) [code](../src/obdeect_validation/adapters/site_nsb_rate.py) [code](../src/obdeect_validation/adapters/trigger_bias_run.py) |
| SITE-NSB-07 | Dark-sky level used by the model vs measurements | model | – | RECORDED | – | – | `site.nsb.dark-sky` [case](../cases/site/nsb-dark-sky.json) [code](../src/obdeect_validation/adapters/site_nsb.py) |
| SITE-NSB-08 | Spectral shape: dark (airglow-dominated, red) vs moonlit (blue, peak ~450 nm) spectrum through PMT and SiPM … | sim_telarray | `moon_over_dark_relative_difference` 0.0428 (0 ± 0.01) | FAIL SSTS-01; PASS LSTN-01, MSTN-02, MSTS-02 | FAIL | caught | `site.nsb.dark-moon-ssts01` [case](../cases/site/nsb-dark-moon.json) [code](../src/obdeect_validation/adapters/site_nsb_spectrum.py) |
| SITE-NSB-09 | Zenith dependence (airglow ~1/cos z, airmass 1.5 → +0.25 mag) per telescope type | sim_telarray | `nsb1_z60_rate_ratio_minus_one` 0.00472 ± 0.00191 (0 ± 0.01) | PASS LSTN-01, MSTN-02, MSTS-02, SSTS-01 | ok | caught | `site.nsb.zenith-lstn01` [case](../cases/site/nsb-zenith.json) [code](../src/obdeect_validation/adapters/site_nsb_rate.py) |

## Site geometry

Telescope positions, platform heights, geomagnetic field and azimuth response.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| SITE-GEO-01 | Telescope positions from layouts / coordinate documents → ground frame used by stream and array trigger (UTM … | model | `north_simtools_vs_model_max_cm` 3.64e-12 (0 ± 1e-09) | PASS | ok | caught | `site.geometry.telescope-positions` [case](../cases/site/geo-telescope-positions.json) [code](../src/obdeect_validation/adapters/site_layout.py) |
| SITE-GEO-02 | Azimuth conventions (sources N→E, shower N→W, CORSIKA PHIP) | model | `convention_violation_count` 0 (0 ± 0) | PASS | ok | caught | `sources.azimuth-convention` [case](../cases/sources/azimuth-convention.json) [code](../src/obdeect_validation/adapters/azimuth_convention.py) |
| SITE-GEO-03 | Geomagnetic field values used for CORSIKA inputs (8.0.0 vs WMM epoch) | model | – | RECORDED | – | – | `site.geometry.geomagnetic-field` [case](../cases/site/geo-geomagnetic-field.json) [code](../src/obdeect_validation/adapters/site_geomag.py) |
| SITE-GEO-04 | Differential response to pointing azimuth (geomagnetic effect in CORSIKA input): North vs South trigger-area … | sim_telarray | `trigger_area_ratio_of_ratios_minus_one` -0.00112 ± 0.00225 (0 ± 0.01) | PASS | ok | caught | `site.geometry.azimuth-trigger-area` [case](../cases/site/geo-azimuth-trigger-area.json) [code](../src/obdeect_validation/adapters/site_azimuth.py) |
| SITE-GEO-05 | Layout coordinates: UTM 28R / 19J (EPSG 32628 / 32719), reference points 0A0 and A0A (= MSTS-01), 10 m … | measurement | `north_model_vs_doc_m` 2.52 (0 ± 10) | PASS | ok | caught | `site.geometry.reference-points` [case](../cases/site/geo-reference-points.json) [code](../src/obdeect_validation/adapters/site_geometry.py) |
