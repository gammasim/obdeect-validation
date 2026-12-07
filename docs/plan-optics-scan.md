# Optics scan with seed uncertainties and requirement observables

Package `optics-scan`. Adapter `src/obdeect_validation/adapters/optics_scan.py` (imports the simtools
IO helpers of `simtools_validate_optics.py`, which is not edited), unit tests `tests/test_optics_scan.py`
(28 synthetic tests), cases `cases/optics/scan-<telescope>-{10km,inf}.json` (8 telescopes x 2 source
distances; each with null and injection variants) and `cases/optics/scan-mstn-02-smoke.json` (plumbing
check, no variants). Reference class: sim_telarray (class B, parity); measurement values are class C,
record only. Model 8.0.0.

## Method

- K seed pairs (default 5). Pair k: instrument seed 1000+k and simulation seed 2000+k, the same for
  both backends. Each pair runs simtools-validate-optics with sim_telarray and with obdeect.
- Offsets: centre, then steps of 0.25 deg along +x, -x, +y, -y up to FoV edge + 0.5 deg (rounded up to
  the step); diagonals for SST. Source distance 10 km, and 1e7 km for infinity (1e7 km: the parallax
  correction is 1e-6 relative, below the 0.05 % margin).
- Per offset and seed: relative differences obdeect/sim_telarray - 1 of D80, R80, effective area and
  effective focal length; centroid shift in deg = atan(f_obd tan(theta)/f_ref) - atan(f_sim tan(theta)/f_ref),
  with f_ref the model focal length.
- Value = mean over the seeds; se = std/sqrt(K) (sample std). Worst offset = largest |mean| / margin.
  Margins: D80 and R80 2 %, area 0.5 %, f_eff 0.05 %, centroid 0.002 deg (plan).
- Requirement observables from the same per-seed output: theta80 = largest D80 (deg) over offsets within
  0.4 x FoV diameter (= 0.8 x FoV radius); minimum effective area over offsets within the FoV radius;
  mean effective focal length. Status flags (B-MST-0130 < 0.18 deg, B-MST-0110 > 88 m2 MST, > 5 m2 SST)
  are record only.
- Injection: candidate area x 0.98 and D80 x 1.1 (analysis level, after simtools). Null: sim_telarray with
  simulation seed + 500 replaces obdeect.

## Metric names (metrics.json)

| Name | Meaning |
| --- | --- |
| `psf_d80_rel_worst`, `_worst_se`, `_worst_angle_deg`, `_margin`, `_n_offsets`, `_exceeded_offsets` | worst D80 relative difference and its seed se |
| `psf_r80_rel_worst` (same suffixes) | identical to D80 by construction (R80 = D80 / 2 in both backends) |
| `eff_area_rel_worst`, `eff_flen_rel_worst`, `centroid_shift_deg_worst` (same suffixes) | worst offset of each quantity |
| `theta80_sim_deg`, `theta80_obd_deg`, `theta80_rel`, `theta80_rel_se`, `theta80_req_met_{sim,obd}` | B-MST-0130 |
| `area_min_fov_{sim,obd}_m2`, `area_min_fov_rel`, `_rel_se`, `area_req_met_{sim,obd}` (MST, SST) | B-MST-0110 / SST area |
| `f_eff_{sim,obd}_cm`, `f_eff_model_rel_{sim,obd}` | effective focal length vs model (LST 2923.7, MST 1644.51, SST 215.191 cm) |
| `meas_<name>_{obd,sim,ref}` | measurement comparisons (MST, SST) |

## Plan IDs to cases

| Plan ID | Case(s) | Gate | Status |
| --- | --- | --- | --- |
| LST-OPT-01 (PSF vs off-axis) | `optics.scan-lstn-01-*`, `-lstn-02-*`, `-lsts-01-*` | D80 and R80 G-EQ 2 % (worst offset) | implemented, not yet run in the container (smoke only) |
| LST-OPT-02 (centroid, f_eff) | same | centroid G-EQ 0.002 deg, f_eff G-EQ 0.05 % | implemented; LST-REQ-03 f_eff vs model recorded (not gated) |
| LST-OPT-03 (area) | same | G-EQ 0.5 % (worst offset) | implemented; shadow 21.7 m2 not separated (recorded only through the area at 0 deg) |
| LST-OPT-04 (cumulative PSF) | - | - | NOT IMPLEMENTED: the LST-1 curve cannot be digitised from the text; no cumulative curve written |
| LST-OPT-05, -07, -08, -10 | - | - | NOT IMPLEMENTED (single-mirror 2f, wavelength chain, arrival times, incidence histogram) |
| MST-OPT-01 (D80) | `optics.scan-mstn-02-*`, `-msts-02-*`, `-mstn-03-*`, `-msts-03-*` | G-EQ 2 % | implemented (fixed centroid only; free centroid not computed) |
| MST-OPT-02 (f_eff, plate scale) | same | f_eff G-EQ 0.05 %; model 1644.51 cm record | implemented |
| MST-OPT-03 (area) | same | G-EQ 0.5 % parametrised mode; explicit mode not run | implemented (parametrised only) |
| MST-OPT-04..09, -12 | - | - | NOT IMPLEMENTED (outside the scan: explicit shadow map, isochronicity, 2f, facet count, wavelength chain, incidence, reflectivity) |
| MST-OPT-11 (explicit structure) | - | - | NOT CREATED: `telescope_structure` is absent from the 8.0.0 model parameters of the simulation-models checkout (grep over the whole repo); nothing to compare |
| MST-REQ-01 (area over FoV) | MST cases | G-EQ 0.5 % (min area over FoV), requirement record | implemented |
| MST-REQ-02 (theta80) | MST cases | G-EQ 2 %, status record | implemented (theta80 = D80 in deg, as in mst-structure.md) |
| MST-REQ-03 (time spread) | - | - | NOT IMPLEMENTED (see below) |
| MST-REQ-05 (PSF table) | MST cases | record: D80 at 0 and 2.8 deg vs 0.0569 / 0.0599, 0.1683 / 0.1743 deg | measurement record; not gated, different zenith (20 vs 60 deg) |
| SST-OPT-01 (D80, R80) | `optics.scan-ssts-01-*` | G-EQ 2 % | implemented; prototype R80 0.090 deg recorded (definition to confirm) |
| SST-OPT-02 (f_eff) | same | G-EQ 0.05 % (worst offset); model 215.191 cm record | implemented |
| SST-OPT-03 (area) | same | G-EQ 0.5 %; on-axis 7.913 m2 record | implemented |
| SST-OPT-04, -06, -08, -09 | - | - | NOT IMPLEMENTED |
| SST-REQ-01 (area map) | SST case | min area over FoV record (> 5 m2) and G-EQ 0.5 % | implemented (min only, not the map) |
| SST-REQ-02 (40 % detected) | - | - | NOT IMPLEMENTED (needs camera efficiency) |
| SST-REQ-08 (PSF D68/D80) | SST case | D80 only | partial (no D68) |
| LST-REQ-01, FC-REQ-01 (total efficiency) | - | - | NOT IMPLEMENTED: needs the camera detection workflow and the A-PERF-2025 definition (0.513 LST, 0.510 FlashCam) |
| LST-REQ-03 (f_eff vs model) | LST cases | record, G-ANA 0.1 % not gated | implemented as record |
| MST-REQ-04 | done by optics-analytic | - | not duplicated |

## Not implemented and why

- Photon arrival-time spread (B-MST-0140, LST-OPT-08, MST-OPT-05, SST-OPT-08): simtools optics validation
  writes no arrival times. A separate obdeect-vs-sim_telarray point-source time adapter is needed. Not written
  in this pass.
- D95 and the free (azimuthal) centroid: simtools writes only the 80 % containment; the centroid radius is
  the only centroid information (eff_flen). Photon lists (`save_photons`) would give both.
- Total efficiency (A-PERF-2025): separate camera workflow; not started.
- Explicit telescope structure (MST-OPT-11): no `telescope_structure` parameter in 8.0.0; no case.

## Caveats

- The worst-case gate selects the largest |mean| over offsets, so the equivalence test is taken at a
  selected offset. The null test (sim_telarray vs sim_telarray) is the check of this selection bias; a
  null FAIL means the gate or K must change before any parity verdict is used.
- K = 5 gives 4 degrees of freedom for se; the 1.6449 se rule is approximate for small K.
- The per-seed values share seeds between backends (paired), so se is the seed-to-seed spread of the
  difference, not of each backend.
- R80 relative values equal D80 values (not independent).
- The MST class-C values are from a 60 deg elevation study and the SST ones from the prototype; recorded only.

## Runtime

See the run record below (filled after the container run).
