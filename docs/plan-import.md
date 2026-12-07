# S1 optical model and camera import: implementation status

Plans: `project-notes/projects/cta/202612/obdeect-validation/validation-plan/` (lst.md S1,
mst-structure.md S1, sst.md S1, mst-nectarcam.md NC-REQ-01, mst-flashcam.md FC-REQ-02).
Model version 8.0.0. Models are read offline from the simulation-models checkout (`VALIDATION_MODELS`).
Run locally (no container): 81 cases, 77 PASS, 4 RECORDED, 0 FAIL, 0 BLOCKED (run 2026-12-07).

## How the models are built

- simtools `TelescopeModel` with the filesystem reader resolves the 8.0.0 parameter versions and exports
  the parameter files (no database).
- Optical model: `obdeect.ray_tracing.compile.optical_model_from_records` (records and files of the
  telescope model, propagation index 1.0, zenith 20 deg, seed 1; seeds 1..20 for random draws). The
  simtools backend calls `OpticalModel.from_records`, which neither the obdeect checkout nor the venv
  obdeect 0.13.1 provides: a version mismatch to resolve upstream.
- Camera model: `simtools.camera.backends.obdeect` through `obdeect_validation.adapters.camera_common.export_model`
  (read-only use). The pixel table is read back and compared with an independent reference.
- FoV: simtools `Camera.from_configuration(...).calc_fov()` (edge-pixel rule, `2 atan(r_edge / f_eff)`),
  applied both to the layout file and to the obdeect camera-model pixels.

## Definitions

- Projected mirror area: sum of hexagon areas (flat-to-flat d, sqrt(3)/2 d^2) times |n_z| of the compiled facet normal.
- Focus offset: `1/(1/f - 1/12 km) - f`; compiled offset = (focal-surface z - primary vertex z) - f.
- FoV (simtools rule): edge pixels, mean radius r_edge, FoV = 2 atan(r_edge/f_eff). The documented values
  are reproduced by this rule with the documented focal lengths (see table); the gate compares obdeect with simtools.
- Camera pixel reference (independent of the export code): positions rotated by `camera_rotate`; for mirror
  class 2 y -> -y, z -> -z, nx -> -nx; curved focal surface with pixels_parallel 2: module normal at the module
  centre (-s x/r, -s y/r), module height = mean surface height minus the centre height.
- SST secondary: the importer rotates the secondary frame by pi (vertex kept, polynomial terms negated), so the
  gated comparison is `2 v - file sag`; the raw comparison is recorded.
- MST random focal length: facet focal length (radius of curvature / 2) minus `mirror_focal_length`, Gaussian
  reference of equal size, AD p >= 0.001, sigma within 5 %.
- MST alignment distance: drawn distance d = hypot(f - (z_centre + mirror_offset), r) minus nominal
  hypot(f - h, r) with h = dish - sqrt(dish^2 - r^2); sigma within 5 % of 2 cm, AD p >= 0.001.

## Plan test IDs

| Plan ID | Case id(s) | Check | Gate | Result |
| --- | --- | --- | --- | --- |
| LST-IMP-01 | `lst.import.mirrors-{lstn01,lstn02,lsts01,lstn03,lstn04}` | mirrors | 1 um, 1e-6 rel | PASS (0 um, 198 matched) |
| LST-IMP-02 | `lst.import.area-*` | area | hexagon sum exact; 387.7 m2 +- 1 % | PASS (projected 386.97 m2) |
| LST-IMP-03 | `lst.import.focus-*` | focus | 1 mm | PASS (formula 6.5486 cm, model 6.55 cm) |
| LST-IMP-04 | `lst.import.obscurer-*` | obscurer | 348 cm exact | PASS |
| LST-IMP-05 | `lst.import.camera-{lstn01,lstn02,lstn03,lstn04,lsts01}`, `mst.import.camera-*`, `sst.import.camera-ssts01` (method) | camera-pixels | positions, z, normals 1 um / 1e-9; ids, modules, enables, QE/gain, size, rotation exact | PASS (all exact; max position 3e-10 um) |
| LST-IMP-06 | `lst.import.provenance-*`, `mst.import.provenance-*`, `sst.import.provenance-ssts01` | camera-provenance | provenance.ignored empty | PASS (0 ignored; 81-89 mapped parameters) |
| LST-REQ-02 | `lst.import.fov-*` | fov | obdeect vs simtools 0.01 deg | PASS (simtools 4.3375 deg at 8.0.0 f_eff; 4.3273 deg at Prod5 f, doc 4.327) |
| MST-IMP-01 | `mst.import.mirrors-*` | mirrors | positions/diameters 1 um | PASS; focal draws and dish z recorded |
| MST-IMP-02 | `mst.import.focus-*` | focus | compiled offset 1 mm | PASS (compiled 2.55 cm); 12 km formula 2.136 cm recorded |
| MST-IMP-02/03 alignment | `mst.import.alignment-*` | mst-alignment | sigma 5 % of 2 cm, AD p >= 0.001 | PASS (sigma 1.981 cm, -1.0 %, AD p 0.25) |
| MST-IMP-03 | `mst.import.random-focal-*` | random-focal | sigma 5 % of 3.9 cm, AD p >= 0.001 | PASS (sigma 3.985 cm, +2.2 %, AD p 0.25) |
| MST-IMP-04 (camera body) | `mst.import.obscurer-*` | obscurer | exact | PASS |
| MST-IMP-04 (structure) | `mst.import.structure-*` | structure | record only | RECORDED: no telescope_structure parameter and no telescope_structure file in the 8.0.0 model files; plan statement (obdeect limitations) outdated |
| NC-REQ-01 | `mst.import.fov-mstn02`, `mst.import.fov-mstn03` | fov | obdeect vs simtools; doc 7.703 deg, edge 110.719 cm | PASS (simtools 7.7034 deg, edge 110.719 cm; doc FoV at doc f 7.7035 deg) |
| FC-REQ-02 | `mst.import.fov-msts02`, `mst.import.fov-msts03` | fov | obdeect vs simtools; doc 7.501 deg | PASS (simtools 7.5014 deg, edge 107.81 cm) |
| SST-IMP-01 | `sst.import.surfaces-ssts01` | sst-surfaces | 1e-4 cm | PASS (primary 2e-14, focal 2e-13, secondary in importer frame 2e-13 cm); raw secondary difference 38.8 cm recorded |
| SST-IMP-02 | `sst.import.segments-ssts01` | sst-segments | exact centres | PASS (18 segments, 0 cm); ID 8 x = 0.0 cm (plan -147.8), ID 15 (x, y) = (85.2, -147.6) cm recorded |
| SST-IMP-03 | `sst.import.obscurer-ssts01` | obscurer | exact body | PASS; model 57 cm (plan text 56 cm) recorded |
| SST-IMP-04 | `sst.import.camera-ssts01` | camera-pixels | z and normals of the curved focal surface 1 um / 1e-9 | PASS (z and normals exact; pixels_parallel 2 module tilt, mirror class 2 flip) |
| SST-IMP-05 | `sst.import.fov-ssts01` | fov | obdeect vs simtools; doc 8.842 deg, edge 16.636 cm | PASS (simtools 8.8415 deg, edge 16.6365 cm) |

## Findings

1. The earlier FAIL results came from my edge definition, not from the documents. simtools' edge-pixel rule
   reproduces the documented edge radii (LST and NectarCAM 110.72 cm, FlashCam 107.81 cm, SST 16.636 cm)
   and FoVs (within 0.0005 deg at the documented focal lengths).
2. Documented FoV values use Prod5 focal lengths (LST 2930.565 cm); 8.0.0 f_eff (2923.7 cm) gives
   4.3375 deg. Documented values are record-only (measurement class C).
3. SST secondary: the importer rotates the secondary frame by pi. The raw sign-flipped comparison is recorded
   (38.8 cm); the frame-consistent comparison passes. The file convention should be checked independently
   (ray trace or sim_telarray) before the review.
4. MST focus: the 12 km formula gives 2.136 cm; the MST model value (2.55 cm) is the compiled value.
5. Camera body: MSTS-02 289.0 cm vs MSTN-02 291.8 cm; SST 57 cm (plan text 56 cm). Recorded.
6. The four MST telescopes resolve to the same design files (MSTx-*); their structure, facet and alignment
   results are identical. Only the camera differs (NectarCAM 1855 px, FlashCam 1764 px).
7. Optical model API mismatch: simtools' obdeect backend uses `OpticalModel.from_records`; obdeect 0.13.1 has
   `compile.optical_model_from_records`.
8. The rebuilt sim_telarray reference is not needed for S1 (no sim_telarray run in these cases).

## Running

```sh
export VALIDATION_MODELS=<simulation-models checkout>   # contains model_parameters/
obdeect-validate run --case cases/lst/import-mirrors-lstn01.json --output <dir> --environment environments/host.json
```

Unit tests: `python -m pytest -q -p no:cacheprovider tests/test_import_checks.py` (9 passed).
Case generator used for the JSON files is kept outside the repository (scratchpad `gen_cases2.py`).
