# Calibration devices (flashers, illuminators, muons, lidar): plan mapping and status

Package: calibration. Model version 8.0.0. Gates from validation-plan/calibration-devices.md.
Adapters: `adapters/cal_flasher.py` (modes emission, lightfront, photons, uniformity, blocked, map,
plausibility), `adapters/cal_illuminator.py` (geometry, flux, timing, pulse, muon, lidar, image; `image`
imports `adapters/illuminator.py`), pure analysis in `adapters/cal_methods.py`. Unit tests:
`tests/test_cal_methods.py` (16 tests, synthetic inputs). Models: `VALIDATION_MODELS` or the workspace
checkout (`common.models_root()`).

Reference classes: analytic (emission, flux, timing, pulse, muon yield, photon numbers, geometry),
measurement (light-front sigma, uniformity, CaliBox pulse, lidar position: record only), and
LightEmission/sim_telarray parity (container only).

## Statistics (power requirement se <= margin/4)

- Emission moments (margin 1e-3): 4e7 photons per element. se(mean) = 1/sqrt(N) = 1.6e-4;
  se(std) from the fourth moment ~2e-4. The first run at 2e5 photons was UNDERPOWERED (se 2e-3).
- Illuminator pulse (margin 1e-3): 1.5e8 photons, ~1.6e7 hits at 20 m (11 % acceptance).
- Illuminator flux: the counted fraction would need ~1e9 hits for 1e-4 (not feasible), so the gate is
  geometric and deterministic (see below); the counted fraction is recorded.
- Muon yield (G-ANA 2 %): 100 events (2.3e6 photons), se 6e-4.

## Plan test ID to case

| Plan ID | Case id | Mode / adapter | Gate | Status (local run) |
| --- | --- | --- | --- | --- |
| CAL-FL-01 (LSFN) | cal.flasher.emission-lsfn | cal_flasher emission | KS Holm p >= 0.001; moments margin 1e-3 (se <= margin/4); injection FAIL | PASS |
| CAL-FL-01 (MSFx-NectarCam) | cal.flasher.emission-nectarcam | same | same | PASS |
| CAL-FL-01 (MSFx-FlashCam) | cal.flasher.emission-flashcam | same | same | PASS |
| CAL-FL-01 (SSFS-design) | cal.flasher.emission-ssfs | cal_flasher emission (secondary preset, fiducial 2 m) | same; injection cone x1.04 FAIL | PASS |
| CAL-FL-02, CAL-FL-03 | cal.flasher.map-dish | cal_flasher map (source_camera flasher-dish + ff-1m) | per-ring density 0.5 % and time 0.05 ns: decisive bins outside margin = 0; worst ring equivalence | UNDERPOWERED (time PASS, density statistics) |
| CAL-FL-09 (SSF via ff-gct) | cal.flasher.map-ssfs | cal_flasher map (source_camera flasher-secondary + ff-gct, plane projection) | as CAL-FL-02/03 | UNDERPOWERED (agrees within 1.3 % and 0.008 ns) |
| CAL-FL-04 | - | - | camera response pe per pixel, native vs sim_telarray mode 3, 5 intensities x 200 events (camera_common) | NOT IMPLEMENTED (needs per-flasher sim_telarray mode-3 runs; not run in this round) |
| CAL-FL-06 | - | - | reconstructed pulse FWHM per pixel (NectarCAM ~5 ns, CaliBox 2.8 ns) | NOT IMPLEMENTED (needs sim_telarray pixel pulses; the CaliBox model width is in CAL-FL-11) |
| CAL-FL-05, LST-CAL-01 | cal.flasher.uniformity-lsfn | cal_flasher uniformity (0.1 deg pixels) | record vs Poisson floor, requirement 2 %, measured < 1 % | RECORDED |
| CAL-FL-05 (NectarCAM) | cal.flasher.lightfront-nectarcam | cal_flasher lightfront | - | PASS (fit chi2) |
| CAL-FL-07, CAL-FL-10 | cal.flasher.photons-lsfn | cal_flasher photons (1e4 events) | event RMS/mean <= 3 %; injection 10 % FAIL | PASS |
| CAL-FL-14 | cal.flasher.blocked-lst | cal_flasher blocked (simtools flasher_stream, LSTN-01 8.0.0) | record blocked fraction; projected-obscurer-area reference (G-ANA) | RECORDED; reference NOT IMPLEMENTED (obscurer list not exported by the stage) |
| CAL-FL-08 | - | - | flasher light shadowed by the camera support (the same obscurers as CAL-FL-14) | NOT IMPLEMENTED (depends on CAL-FL-14 reference) |
| CAL-FL-11 | cal.flasher.plausibility-calibox | cal_flasher plausibility | record | RECORDED |
| CAL-FL-12, NC-REQ-07 | cal.flasher.lightfront-nectarcam | cal_flasher lightfront | chi2/ndf 1 +- 0.3, sigma vs model recorded with Jacobian expectation | PASS |
| CAL-FL-13 | cal.flasher.beamfit-ssfs | cal_flasher beamfit (2-D Gaussian of the 25 deg M2 beam) | record fit; G-EQ 0.5 % on parameters between tools (container, RIX) | RECORDED; chi2/ndf 685 (filled cone is not Gaussian) |
| CAL-IL-01, CAL-IL-09 | cal.illuminator.geometry | cal_illuminator geometry | plan positions within 0.5 m; targets | PASS |
| CAL-IL-02, CAL-IL-08 (near field) | cal.illuminator.flux | cal_illuminator flux (20, 50, 100 m) | cone edge excess <= 1e-4 (exact geometry); uniformity of hits (KS Holm) | PASS; counted fraction recorded (1.8e-5, se 5e-3) |
| CAL-IL-02 (horizontal extinction) | - | - | horizontal-path integral vs obdeect (1e-5) | NOT IMPLEMENTED (obdeect propagation has no horizontal geometry run here) |
| CAL-IL-03, CAL-IL-04, CAL-IL-07 | cal.illuminator.image-illn-01 | cal_illuminator image (imports illuminator.py, 20 events, 1e8 photons) | photon ratio, pe ratio, pixel-map chi2 (limit flags) | FAIL (photon ratio 1.00086 +- 0.00033); pe and chi2 pass |
| CAL-IL-03 D80 and centroid | - | - | | NOT IMPLEMENTED (adapter gives pixel-map chi2 only) |
| CAL-IL-05 | cal.illuminator.timing | cal_illuminator timing | 0.01 ns | PASS (time convention check) |
| CAL-IL-06 | cal.illuminator.pulse | cal_illuminator pulse (gauss 0.25 ns jitter, tophat 2 ns) | KS Holm; moments margin 1e-3 | PASS |
| CAL-IL-10 | - | - | absolute calibration chain photodiode -> pe per pixel, G-EQ 1 % between tools | NOT IMPLEMENTED (needs the photodiode flux chain and the sim_telarray camera stage) |
| CAL-MU-01 | cal.muon.ring-yield | cal_illuminator muon (head-on track, aperture) | yield vs Frank-Tamm within 2 % (G-ANA) | PASS (aperture level); optical efficiency (ray tracing of the 8.0.0 LST) NOT implemented |
| CAL-LAS-02 | cal.lidar.raman-position | cal_illuminator lidar | layout position recorded; no RLDN element in model 8.0.0 | PASS (record) |

## Numbers (local run, model 8.0.0)

- Emission, 4e7 photons: LSFN angular KS p 0.07, pulse KS p 0.66, 0 Holm rejections; moments
  |normalised deviation| <= 2e-4 with se <= 2.5e-4. NectarCAM and FlashCam similar (KS p 0.15-0.67).
  SSFS (cone 25 deg about -z, max angle 25.0 deg; time = emission time): angular p 0.18, pulse p 0.23.
- Injections detected: pulse decay x1.1 and cone x1.04 (LSFN, NectarCAM, FlashCam, SSFS).
- Light front (NectarCAM, 4e7 photons, polar-angle coordinates): chi2/ndf 0.99. sigma fit is 0.55 %
  below the 11 deg model; the solid-angle Jacobian predicts sigma (1 - sigma^2/6) = -0.61 %. Measured
  0.1928 +- 0.0003 rad (record). With the gnomonic cx/cz coordinates the fit chi2 was 19.6 (biased by
  sigma^2/3), so the polar-angle map is used.
- LST CaliBox uniformity (0.1 deg pixels, 4e7 photons): inside 2.5 deg RMS/mean 0.72 % against a
  Poisson floor of 0.70 % (flat within statistics). Inside 3.4 deg the RMS/mean (0.91, 43 % of the pixels
  empty at the cone edge) is not a camera uniformity. No QE/gain flat-field, so not the pe uniformity.
- Photon numbers: 1e4 events x 500 photons, RMS/mean 0.000 (model var_photons = 0).
- CaliBox pulse (record): model Gauss-Exponential 0.4 / 1.59 ns (10-90 / 90-10) fitted to sigma 0.19 ns,
  tau 0.72 ns, FWHM 0.92 ns against the measured 2.8 +- 0.03 ns: model plausibility issue.
- Flux (point source, isotropic): cone-edge excess max -1.4e-7 (exact); hit directions uniform in solid
  angle (KS p 0.16 min); counted fraction 1.8e-5 relative at 100 m with se 5e-3 (recorded).
- Illuminator geometry: plan positions reproduced within 0.25 m; nearest targets 80 m to 1120 m.
- Pulse (illuminator, 1.5e8 photons): gauss 0.25 ns KS p 0.36, top-hat 2 ns KS p 0.36, 0 Holm rejections,
  moments within 3.3e-4 (se <= 2.5e-4).
- Timing: arrival at the plane = D/c exactly (0.0 ns) at 1000 m.
- Muon (head-on, 100 events): yield / analytic (Frank-Tamm x R/sin theta_c) - 1 = -8e-5 +- 6e-4;
  azimuth KS p 0.61; max emission height 519 m matches the stream.
- CAL-FL-14 (blocked, simtools flasher stage, LSTN-01 8.0.0, 2e5 photons): written fraction 0.9992,
  blocked 8e-4 (a second probe gave 3.7e-4). Recorded.
- Lidar: RLDN-01 layout 217381.0 / 3185155.0 / 2158.5 m; no lidar element in model 8.0.0.

## Container runs (podman, obdeect-validation:mode3, SKIP_BUILD=1, one at a time)

- REFERENCE_COMMIT 65363872913cb8ea533266504a68378a1c23a094; LightEmission programs load the reference
  library (coordinator fix). Each case run took 16-36 s.
- `cal.flasher.map-dish` (CAL-FL-02/03, LSFN config of source_camera flasher-dish vs ff-1m, 20 events):
  UNDERPOWERED. Time: worst ring -0.0145 ns (margin 0.05 ns) PASS; no ring fails decisively; the worst
  density ring is 4.9 % +- 6.9 % (margin 0.5 %, underpowered: 70k photons in the plane, too few per ring).
  Photon totals: native 70413, reference 70347. Exit 4 (UNDERPOWERED).
- `cal.flasher.map-ssfs` (CAL-FL-09, SSFS secondary vs ff-gct, 20 events): UNDERPOWERED after projecting the
  native emission points to the plane z = 0 (the secondary stream stores emission points; ff-gct writes
  impacts). Before the projection the native density was empty in 9 of 10 rings (frame mismatch). After it:
  density differences within -1.0 .. +1.3 %, time differences 0.001 .. 0.008 ns; worst ring
  1.35 % +- 0.92 % (underpowered at 0.5 %).
- `cal.illuminator.image-illn-01` (CAL-IL-03/04/07, ILLN-01 nominal, 20 events of 1e8 photons): FAIL on
  one gate, `nominal_photon_ratio_limit_exceeded`: photon ratio 1.00086 +- 0.00033 (0.09 % off, the
  adapter's limit is tighter). pe ratio camera 1.0024 (not flagged), pixel-map reduced chi2 1.10 (not
  flagged), arrival-time mean delta 0.0003 ns. 1e6 photons per event gave no triggered events (BLOCKED).
  D80 and centroid of CAL-IL-03 are not in the adapter.

## Flasher map statistics (CAL-FL-02/03)

Requirement for the 0.5 % per-ring margin at se <= margin/4: two Poisson samples need
N = 2 / (1.25e-3)^2 = 1.3e6 hits per ring per side. Measured yield: about 3.5e3 hits per event (2.5e6
emitted photons per event, dish preset), about 850 hits per event within 0.6 m. Four rings within 0.6 m need
about 6000 events, i.e. 1.5e10 emitted photons; one integrated bin within 0.6 m needs about 1500 events,
3.8e9 emitted photons. Both are above the 1e9 limit, so the map stays at 4 rings / 1 m (10 rings) with
the decisive and worst-ring gates; the verdict is UNDERPOWERED. Reruns differ (worst ring +4.9 % then
-8.2 %), as expected for statistics of this size. Not done: radial fit with fewer parameters (would
still need the same photon count per ring).

## Decisions and limits

- Stream time is an arrival time at the camera plane for dish flashers: emission time = t - |r - r_src|/c.
  The SSFS (secondary) stream time is the emission time.
- Dish emission axis is the camera-frame +z (cone centred on z for the 11 deg FlashCam cone at offset).
  SSFS axis is -z (flasher at z = 3.1084 m pointing down).
- Gauss-Exponential model parameters are 10-90 % rise and 90-10 % fall times; sigma and tau are fitted
  to these edges (obdeect `complex` pulse, exponential mean removed).
- Injection variants perturb only what obdeect samples; the analytic reference stays at model values.
- Flux gate: the Monte Carlo counted fraction is not gated (1e9 hits needed for 1e-4); the deterministic
  cone edge and solid-angle uniformity are gated instead.
- Light-front sigma: fit in polar-angle coordinates; model-to-fit difference recorded with the Jacobian
  expectation.
