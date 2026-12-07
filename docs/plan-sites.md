# Sites, atmosphere, NSB and geometry: implementation status

Plan: `project-notes/projects/cta/202612/obdeect-validation/validation-plan/sites-atmosphere.md`.
Model version 8.0.0 (production inherits 7.0.0 atmosphere, NSB and layout parameters; versions used:
OBS-South atmospheric_transmission 1.0.0, OBS-North 2.0.0, atmospheric_profile 1.0.0, array_layouts
South 5.0.0 / North 3.0.0, reference points 2.0.0). Models are read from `VALIDATION_MODELS`.

| Plan ID | Case id | Adapter | Gate | Status |
| --- | --- | --- | --- | --- |
| SITE-ATM-05/16 | `site.atmosphere.platform-heights` | `site_atmosphere platform` | G-ANA 1e-6 (obdeect vs numpy) | implemented, PASS (max error about 1e-16) |
| SITE-ATM-13 | `site.atmosphere.patat-south` | `site_atmosphere` | REC (max difference mag) | implemented, REC: model 0.05-0.08 mag above Patat |
| SITE-ATM-14 | `site.atmosphere.aerosol-pair` | `site_atmosphere aerosol` (generator) | pair generator only | generator implemented; response comparison needs the container |
| SITE-ATM-11/12 | none | `site_atmosphere.response_difference` | G-EQ 0.002 | BLOCKED: ozone absorption cross sections and the STT / seasonal molecular profile tables are not in the repo (only the paper text in sources.md); only one atmprof per site (South 1.0.0, North 1.0.0), so no seasonal profiles. Response helper implemented and unit-tested; no chain run |
| SITE-ATM-15 | `site.geometry.geopotential` | `site_geometry` | G-ANA 5 m (closed form vs integral) | implemented, PASS; geopot.cc fit recorded (fails above 10 km) |
| SITE-GEO-05 | `site.geometry.reference-points` | `site_geometry` | 10 m vs layout document | implemented, PASS |
| SITE-GEO-01 | none | `site_geometry.compare_positions` | G-EXACT 1 cm | BLOCKED: `simtools-generate-array-config` (this simtools clone) writes no telescope positions into the sim_telarray configuration (checked: CTAO-South-subsystem_lsts.cfg, CTAO-LSTS-01..04.cfg, North CTAO.cfg, CTAO-LSTN-01.cfg). Positions need another source (array-layout to sim_telarray step). Function unit-tested |
| SITE-NSB-03 | `site.nsb.autoscale-formula` | `site_nsb` (exported camera model, LSTN-01 8.0.0) | G-ANA 1e-9 (obdeect minus formula); 5e-4 at 20 deg | PASS on host: max difference 0.0 with a=0.84, e=0.29 from the exported model; container run see below |
| SITE-NSB-07 | `site.nsb.dark-sky` | `site_nsb` | REC (LONS) | implemented, REC: 1.10 x LONS |
| SITE-NSB-01 | none (existing `camera.pedestal-lstn01-smoke` covers pedestal RMS only) | - | pixel rate from pedestal variance, G-EQ 2 % | NOT IMPLEMENTED: no pixel-rate-from-variance adapter yet |
| SITE-NSB-02 | none | - | G-EQ 1 % vs testeff | NOT IMPLEMENTED: numpy folding and testeff comparison not written |
| SITE-NSB-08/09 | none | - | - | NOT IMPLEMENTED (container runs) |
| SITE-NSB-04/05/06 | none | - | - | NOT IMPLEMENTED (plan: future or container) |
| SITE-GEO-04 | none | `site_atmosphere.response_difference` | G-EQ 1 % (ratio of ratios) | NOT RUN (container) |
| SITE-ATM-01..04, 09, 10 | existing `propagation.*`, `curvature` | - | - | kept, not edited; no 8.0.0 copies created (no 7.0.0 table tie found in those cases) |

Tests: `tests/test_sites_atmosphere.py`, `tests/test_sites_geometry.py`, `tests/test_sites_nsb.py`.

Findings
- SITE-ATM-13: the South 8.0.0 table is 0.078, 0.077, 0.055, 0.053, 0.048 mag above Patat et al. 2011
  (332.5 to 597.5 nm), outside the 0.01 mag uncertainty. Both tools share the table; model issue.
- SITE-ATM-15: the closed form R h/(R+h) with Somigliana gravity and the gravity-integral method agree
  to quadrature error (identical analytically). Geometric minus geopotential height reaches about
  1.7 km at 100 km. geopot.cc's fit differs by about 3.1 km at 100 km and is not usable above 10 km.
- SITE-GEO-05: North reference point (UTM 2.0.0) is 2.5 m from the 0A0 layout document value; South
  reference point is 0.02 m from A0A (MSTS-01).
- The South atmospheric_transmission table is ragged for wavelengths below 291 nm (levels above a cut
  absent). Only complete wavelengths are used (obdeect range then starts at 291 nm).

Not done locally
- Chain executions (ATM-11/12/14 responses, GEO-04, NSB-01/02) and the simtools-generated array config
  (GEO-01) need the container. The response helper and the position comparator are unit-tested only.
- Ozone STT and seasonal molecular profiles are not in the repo; no ozone generator was written.
- Null and injection variants are not defined for the site cases yet.

Update 2026-12-07 (wave 2b)
- Container: `site.nsb.autoscale-formula` run with `containers/run-validation.sh` (smoke suite, CASE set,
  VALIDATION_MODELS_DIR=simulation-models, SKIP_BUILD=1). The models mount must be the repository root
  containing simulation-models/ (the simtools reader expects it). Result: PASS (obdeect minus formula 0.0, gate 1e-9; 20 deg value 1.0330, gate 5e-4). Output: `runs/sites/site.nsb.autoscale-formula` under the scratchpad.
- SITE-GEO-01 generator check: the sim_telarray configuration from simtools has no telescope position keys
  in this simtools clone (both South subsystem and North LSTN-01 configs). Generator needed a placeholder
  CORSIKA build_opts.yml (metadata only; no CORSIKA was run).
- Not run: ATM-11/12 chain, NSB-01/02, GEO-04 (see table above).

Round 3 (container reference check and remaining items)
- Image check: `podman run --rm obdeect-validation:mode3 cat /opt/mode3/REFERENCE_COMMIT` prints
  65363872913cb8ea533266504a68378a1c23a094 (pinned reference). Earlier container verdicts before the rebuild
  (NSB-03 run) are not sim_telarray runs and are not affected; treat sim_telarray-based verdicts from before
  the rebuild as preliminary.

| Plan ID | Case id | Adapter | Gate | Status |
| --- | --- | --- | --- | --- |
| SITE-ATM-07 | `site.atmosphere.layer-5km` | `site_atmosphere layer` (gray layer, +0.3 at >= 5 km, from the 8.0.0 South table) | G-ANA 1e-6 on the table difference | table check PASS (max error 5.6e-17); differential response on the chain NOT RUN (needs the atmosphere-table option of chain_optics, in progress in the showers package) |
| SITE-NSB-01 | `camera.pedestal-lstn01-smoke` (existing 7.0.0 case, container) | `camera_pedestal` | pedestal RMS/mean (existing gates) | container PASS (image obdeect-validation:mode3, sim_telarray 65363872913cb8ea533266504a68378a1c23a094; 6 gates PASS, pedestal NSB on/off mean and RMS within limits); pixel rate from pedestal variance NOT IMPLEMENTED (no adapter) |
| SITE-NSB-02 | none | - | G-EQ 1 % vs testeff | NOT IMPLEMENTED. testeff interface found: `testeff -fnsb <nsb spectrum> -alt-nsb <m> -fatm-sc <atm> -fmir <mirror config>` (plus camera/QE options in the config path) prints per-wavelength columns (light eff, QE, filter, funnel, atm.trans., NSB rate) and "NSB rate at site ... p.e./ns" |
| SITE-NSB-06 | none | - | - | NOT IMPLEMENTED (x5/x20 needs NSB-scaled pedestal runs) |
| SITE-NSB-08 | none | - | record | NOT IMPLEMENTED (no moonlit spectrum in the 8.0.0 repo files checked; PMT/SiPM QE ratio not computed) |
| SITE-NSB-09 | none | - | G-EQ 1 % between tools | NOT IMPLEMENTED (needs sim_telarray and obdeect NSB runs at 20/40/60 deg; the zenith formula itself is SITE-NSB-03 PASS) |
| SITE-GEO-01 | none | `site_geometry.compare_positions` | G-EXACT 1 cm | BLOCKED: positions are absent from the simtools sim_telarray config (checked again this round: North CTAO.cfg, South subsystem file, per-telescope cfg). Other sources (sim_telarray hdata/run header, simtools CORSIKA telescope list) not yet searched |
| SITE-ATM-06 | none | - | - | BLOCKED: seasonal molecular profiles and O3/NOx data not in the repo (only one atmprof per site) |
| SITE-ATM-11/12 | none | response helper only | G-EQ 0.002 | BLOCKED: ozone cross sections and STT/seasonal profile tables not in the repo |
