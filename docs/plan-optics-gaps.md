# Optics gaps (package optics-gaps)

Adapter `src/obdeect_validation/adapters/optics_details.py` (checks selected by `--check`, telescope by
`--telescope`), unit tests `tests/test_optics_details.py` (19 synthetic tests, all passing), and 24 cases
under `cases/lst`, `cases/mst`, `cases/sst` (name prefixes `lst.optics.*`, `mst.optics.*`, `mst.req.*`,
`sst.optics.*`, `sst.req.*`). Model 8.0.0 for LSTN-01, MSTN-02, MSTS-02 and SSTS-01. Reference class:
analytic (table checks) or record only. No sim_telarray run is part of these cases.

## Plan IDs to cases

| Plan ID | Case(s) | Gate | Status (local run) |
| --- | --- | --- | --- |
| LST-OPT-04 cumulative PSF | `lst.optics.psf-cumulative-lstn-01` | record (LST-1 curve not digitised, placeholder comment) | RECORDED |
| LST-OPT-05, MST-OPT-06 single facet 2f (10 facets) | `lst.optics.single-facet-2f-lstn-01`, `mst.optics.single-facet-2f-mstn02`, `-msts02` | record; sim_telarray 2f side not run | RECORDED |
| LST-OPT-07, MST-OPT-08 wavelength chain 20 nm, 0/1/2 deg | `lst.optics.chain-lstn-01`, `mst.optics.chain-mstn02`, `-msts02` | G-ANA: traced responses vs reflectivity x on-axis transmission, atol 1e-3; injection reflectivity x 0.98 must FAIL; per-bin G-EQ vs sim_telarray not run | PASS; injection FAIL as expected (all three) |
| LST-OPT-08, MST-OPT-05, MST-REQ-03, SST-OPT-08 arrival time | `lst.optics.arrival-time-lstn-01`, `mst.optics.arrival-time-mstn02`, `-msts02`, `sst.optics.arrival-time-ssts-01` | record; sim_telarray side not run (see below) | RECORDED |
| LST-OPT-10, MST-OPT-09, SST-OPT-04 incidence | `lst.optics.incidence-lstn-01` (G-ANA 16 deg, atol 0.5), `mst.optics.incidence-mstn02`, `-msts02` (record), `sst.optics.incidence-ssts-01` (G-ANA 44 deg, atol 1) | G-DIST vs sim_telarray not run | LST PASS, MST RECORDED, SST FAIL |
| MST-OPT-04 explicit-structure lost-photon map | `mst.optics.structure-mstn02`, `-msts02` | record: 8.0.0 has no structure | RECORDED |
| MST-OPT-07 facets 84/86/88/90 | none | not implemented: no 84/88/90-facet lists in 8.0.0 | NOT IMPLEMENTED |
| MST-OPT-12 reflectivity 300-550 nm | `mst.optics.reflectivity-mstn02`, `-msts02` | record vs 88.6 % / 91.4 % (site mapping unconfirmed) | RECORDED |
| SST-OPT-06 loss-reason counts | `sst.optics.loss-reasons-ssts-01` | record; sim_telarray counts not run | RECORDED |
| SST-OPT-09 segment misalignment | none | not implemented: the 8.0.0 SST primary is one asphere, no segment poses | NOT IMPLEMENTED |
| SST-REQ-02 fraction of Cherenkov light 300-550 nm | `sst.req.detected-ssts-01` | record vs ~40 % (design includes PDE) | RECORDED |
| SST-REQ-08 D68 about centroid and optimised centre | `sst.req.d68-ssts-01` | record; ROBAST / sim_telarray G-EQ 2 % not run | RECORDED |
| LST-REQ-01 total efficiency 300-550 nm | `lst.req.efficiency-lstn-01` | record vs 0.513 | RECORDED |
| FC-REQ-01 total efficiency 300-550 nm | `mst.req.efficiency-msts-02` (MSTS-02 camera tables) | record vs 0.510 | RECORDED |

## Results (local runs, obdeect only)

| Quantity | LSTN-01 | MSTN-02 | MSTS-02 | SSTS-01 |
| --- | --- | --- | --- | --- |
| Cumulative PSF R50 / R80 / R95 (cm) | 1.96 / 2.96 / 4.02 | - | - | - |
| 2f D80, 10 facets, median (mm) (range) | 36.0 (35.5-36.9) | 13.5 (13.5-13.5) | 13.5 (13.5-13.5) | - |
| Arrival-time RMS on axis / at 2 deg (ns) | 0.011 / 0.048 | 0.69 / 0.69 | 0.69 / 0.69 | 0.006 / 0.005 |
| Mean delay at 2 deg vs axis (ns) | 0.062 | 0.038 | 0.039 | -0.0004 |
| Focal-plane incidence mean over FoV (deg) | 15.9 (PASS vs 16) | 15.7 | 15.6 | 46.5 (FAIL vs 44) |
| M1 incidence mean (deg) | 8.0 | 8.1 | 8.1 | 10.3 |
| Mirror reflectivity mean 300-550 nm | - | 93.8 % | 93.3 % | - |
| Total efficiency 300-550 nm, with QE / optics only (no QE) | 0.171 / 0.483 (vs 0.513) | - | 0.230 / 0.641 (vs 0.510) | - |
| Detected fraction, Cherenkov-weighted 300-550 nm | - | - | - | 0.44 (design ~0.40) |
| D68 on axis: centroid / optimised centre (mm) | - | - | - | 5.91 / 5.90 |
| Explicit structure | no | no | - | - |

Injection variants: `chain` cases with the reflectivity factor 0.98 give the response-vs-table deviation 0.02 and a
metric FAIL in all three; the case-level status of the variant is PASS, which is the expected outcome.

## Findings to review

1. SST focal-plane incidence over the FoV is 46.5 deg, 2.5 deg above the filter mean of 44 deg in sst.md (gate FAIL, atol 1 deg). Either the FoV sampling (uniform disc, 31 points) or the reference definition differs; the ASTRI comparison noted in SST-OPT-04 is still open.
2. MST mirror reflectivity mean from the 8.0.0 tables is 93.3-93.8 %, 2 to 5 percentage points above the measured 88.6 % (MLT) and 91.4 % (KPS1). The site mapping is an assumption; both values are recorded for both telescopes.
3. LST total efficiency without QE is 0.483 against the 0.513 A-PERF value (-3 pp); with QE it is 0.171. The definition (QE and filter inclusion) must be fixed before this is gated; the MST value shows a larger gap (0.641 vs 0.510 without QE).
4. Single-facet 2f D80 of the LST (36 mm) is roughness-dominated (mirror_reflection_random_angle 0.0075 deg core, 22 % at 0.022 deg in 8.0.0). The MST (13.5 mm) lies inside the measured MLT range 9.9-18.7 mm. The LST value is not comparable to the LST-1 measurement without the matching parameter set.
5. Arrival-time RMS of the MST is 0.69 ns, inside the B-MST-0140 requirement of 0.8 ns (record). The LST and SST spreads are below 0.05 ns.
6. The SST detected fraction (0.44) is above the ~40 % design value even without the camera PDE; the difference is recorded, not interpreted.
7. The MSTN-02 and MSTS-02 single-facet D80 values are identical to four digits, as expected from the shared MST design mirror list and scatter; they are not independent measurements.

## sim_telarray side (not run)

- Arrival times: the sim_telarray ray-tracing photon list (IMAGING_LIST, kept by simtools
  `save_photons`) has column 8 = arrival time at the pixel entrance plane [ns] and column 2 = pixel
  hit (-1 if none). `store_photoelectrons` writes pe times only in shower-mode event output, so it is not
  the right option here. `read_imaging_list` and `arrival_comparison` in the adapter parse and compare
  these; no case drives the run yet.
- Chains, 2f single mirror, incidence G-DIST, loss counts and testeff: need per-bin or single-mirror
  sim_telarray runs; not wired.
- SST chain: the SST camera filter is a 2-D table (wavelength x angle); `chain_tables` refuses it, so the
  SST chain and efficiency are not computed.

## Efficiency definition

Efficiency per photon is the detected optical weight per incident photon: sampled disc scaled to the
aperture (hexagon areas of the facets, flat-to-flat diameter, giving 390 m2 for LST; disc of the SST
asphere). Cherenkov weight 1/lambda^2, 300-550 nm, on axis. The camera chain uses the telescope's own
filter, QE and light-guide tables at the focal incidence of each photon. Atmosphere excluded.

## Not run

- No container case was run in this package. The one container case allowed by the coordinator is left
  for the arrival-time comparison once the sim_telarray driver is wired.
- No sim_telarray comparison result exists yet; all G-EQ and G-DIST gates of the plan are open.
