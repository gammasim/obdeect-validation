## index
Question: can obdeect replace sim_telarray (with LightEmission and CORSIKA inputs) for CTAO
simulation model 8.0.0?

Gate types (margins fixed in the case JSON; defaults in the validation plan, §2):

- **Equivalence (G-EQ, margin δ):** passes only if the 90 % CI of (obdeect − reference) lies inside
  ±δ and the standard error is ≤ δ/4. Outside ±δ: FAIL. Error too large: UNDERPOWERED (not a pass).
  Errors are event-cluster or seed-to-seed, never per pixel.
- **Analytic / exact:** |value − expected| ≤ numerical tolerance.
- **Record only:** number reported, no decision.

**Null:** the same case with sim_telarray against itself (another seed); it must pass, otherwise the
gate or the statistics are wrong. **Injection:** a deliberate error is applied to obdeect; "caught"
means the gate failed as it should. A PASS with a failed null or a missed injection is no evidence.

Agreement with sim_telarray does not show that either tool is right: both read the same model files.

## optics
Ray tracing of the same source geometry in both tools. Scans (`optics_scan`): K seed pairs, relative
differences of D80, effective area and focal length per off-axis angle; value = seed mean, error =
spread over seeds; the worst offset decides. Margins: area 0.5 %, D80 2 %, focal length 0.05 %,
centroid 0.002°. Several rows of this block are analytic or model-value checks of obdeect alone.

## import
The compiled obdeect model is compared item by item with the model files and analytic formulas
(`import_checks`): mirrors, pixels, obscurers, focal surface, field of view.

## camera
The same photons are given to the native obdeect camera and to sim_telarray in camera-only mode
(`Bypass_Optics=3`), so differences are electronics, not optics. Compared per event: p.e., charge,
pedestal, peak and trigger times, linearity and gain switching. Margins typically 1 % in charge,
0.1 ns in mean time, 0.5 ADC / 2 % in pedestal mean / RMS.

## trigger
Same camera-level method. Turn-on: trigger fraction against light level (margin 0.02) and 50 % point
(1 %). Accidentals: NSB-only events counted against threshold (rate margin 10 %). Topology: trigger
groups compared with the model design.

## showers
Both chains read the same CORSIKA file; differences are paired per telescope event, errors are
clustered per event. Chains: direct sim_telarray against obdeect optics followed by the sim_telarray
camera. Quantities: p.e., Hillas parameters, time gradient, trigger and multiplicity (margin 1 %).

## requirements
Instrument-team observables (mirror area, θ80, time spread, intensity and time resolution, UV
fraction), computed with the same analysis on both tools.

## diagnostics
Stage-by-stage checks used to localise SST differences.

## atm
Atmospheric transmission and profiles: tables and interpolation against independent calculations,
and response of the chain to a profile change.

## nsb
Night-sky background: spectrum folded with the telescope response, pixel rates and their response to
zenith angle and brightness. Reference: model value or sim_telarray `testeff`.

## geo
Telescope positions, platform heights, geomagnetic field and azimuth response.

## fl
Flat-field flashers: emission against analytic distributions, pixel maps and camera response against
LightEmission + sim_telarray.

## il
Illuminators: full chain against LightEmission + sim_telarray; p.e. sum and image shape.

## las
Lidar and laser light paths.

## software
Data formats, streaming, determinism, robustness, propagation kernels, simtools integration and
computing performance. Not tied to a validation-plan ID.

## caveat lstn
- Turn-on of one trigger group: LED at 600 nm with 36–86 photons per pixel (plan: 1–30 p.e.);
  pixel-to-pixel variations switched off in both tools.
- Muon camera case: `qe_variation` and `gain_variation` set to 0 in both tools.

## caveat mst-nectarcam
- Group turn-on: pixel-to-pixel variations switched off in both tools.
- MST-OPT-07 facet sets (84–90) were constructed for this test.
- MST-OPT-11: explicit structure without the 110 polyhedra.

## caveat mst-flashcam
- Group turn-on: pixel-to-pixel variations switched off in both tools.
- No measured FlashCam turn-on data: FC-TRG-06/09 record only.
- MST-OPT-07 facet sets (84–90) were constructed for this test.
- MST-OPT-11: explicit structure without the 110 polyhedra.

## caveat sst
- Turn-on and moonlight cases switch off channel-to-channel spreads (gain, QE, threshold, gate).
- SST-IMP-04 / CAM-07: the obdeect camera export has flat modules; sim_telarray inclines them
  (up to 4.5 mm in z).
- SST-CAM-02: the flasher case listed for it does not test pedestals.
- SST-CAM-08 and SST-TRG-02: not run (over the 16 GB job limit with the old code).

## caveat atmosphere
- SITE-NSB-02/08 for SSTS-01: the simtools pixel rate appears to use the primary reflectivity for the
  secondary mirror (unverified finding).

## caveat calibration
- sim_telarray LightEmission has two known bugs, not fixed (near-horizontal light, bunch times):
  affects ILLS-04 and light timing. See `sim_telarray-bugs/` in the project notes.
- CAL-FL-04 uses 600 events (plan: 200).

## caveat software
- None.
