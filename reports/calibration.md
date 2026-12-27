# Calibration devices

[Index](README.md)

1 ERROR, 2 FAIL, 9 UNDERPOWERED, 30 PASS, 4 RECORDED (cases).

**Read with these caveats**

- sim_telarray LightEmission has two known bugs, not fixed (near-horizontal light, bunch times):
  affects ILLS-04 and light timing. See `sim_telarray-bugs/` in the project notes.
- CAL-FL-04 uses 600 events (plan: 200).

## Flashers

Flat-field flashers: emission against analytic distributions, pixel maps and camera response against
LightEmission + sim_telarray.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| CAL-FL-01 | Photon emission vs analytic | analytic | `pulse_std_normalised_deviation` -0.000156 ± 7.07e-05 (0 ± 0.001) | PASS | ok | caught | `cal.flasher.emission-flashcam` [case](../cases/cal/flasher-emission.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-02 | Photon density at camera plane vs LightEmission | lightemission | `radial_worst_difference` -0.000948 ± 0.00226 (0 ± 0.005) | UNDERPOWERED | UNDERPOWERED | caught | `cal.flasher.map-dish` [case](../cases/cal/flasher-map.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-03 | Arrival-time map | lightemission | `time_worst_difference_ns` -0.0146 ± 1.44e-06 (0 ± 0.05) | UNDERPOWERED | UNDERPOWERED | caught | `cal.flasher.map-dish` [case](../cases/cal/flasher-map.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-04 | Camera response (pe, charge per pixel) | sim_telarray | `lin_charge_bias_worst` 0.018 ± 0.00074 (0 ± 0.01) | FAIL MSTS-02, SSTS-01; PASS LSTN-01, MSTN-02 | ok | caught | `cal.flasher.response-msts02` [case](../cases/cal/flasher-response.json) [code](../src/obdeect_validation/adapters/camera_stimuli.py) |
| CAL-FL-05 | Uniformity at camera | measurement | `uniformity_rms_over_mean_2p5deg` 0.00717 (≤ 0.02) | PASS | ok | caught | `cal.flasher.uniformity-lsfn` [case](../cases/cal/flasher-uniformity-lsfn.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-06 | Pulse at pixel | sim_telarray | `charge_bias` 0.00203 ± 0.000472 (0 ± 0.01) | PASS LSTN-01, LSTN-02, LSTS-01, MSTN-02, MSTS-02, SSTS-01 | ok | caught | `camera.flasher-lstn01-8.0.0` [case](../cases/camera/flasher-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_flasher.py) |
| CAL-FL-07 | Photon-number fluctuation `flasher_var_photons` and photons-at-pixel normalisation … | analytic | `event_rms_over_mean` 0 (0 ± 0.03) | PASS | ok | caught | `cal.flasher.photons-flashcam` [case](../cases/cal/flasher-photons-lsfn.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-09 | SSF only: path via secondary, incidence on curved focal surface | lightemission | `radial_worst_difference` 0.008 ± 0.00329 (0 ± 0.005) | UNDERPOWERED | UNDERPOWERED | caught | `cal.flasher.map-ssfs` [case](../cases/cal/flasher-map.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-10 | CaliBox (LSF) stability and range as simulated: photon number per event and its spread over 10⁴ events | analytic | `event_rms_over_mean` 0 (0 ± 0.03) | PASS | ok | caught | `cal.flasher.photons-lsfn` [case](../cases/cal/flasher-photons-lsfn.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-11 | CaliBox pulse: model Gauss-Exponential (σ 0.4 ns, τ 1.59 ns) vs measured 2.8 ± 0.03 ns at diffuser exit | sim_telarray | `charge_bias` 0.00203 ± 0.000472 (0 ± 0.01) | PASS LSTN-01, LSTN-02, LSTS-01, MSTN-02, MSTS-02, SSTS-01 | ok | caught | `camera.flasher-lstn01-8.0.0` [case](../cases/camera/flasher-8.0.0.json) [code](../src/obdeect_validation/adapters/camera_flasher.py) |
| CAL-FL-12 | NectarCAM flasher light front: 2-D Gaussian fit to the simulated camera image | analytic | `fit_chi2_ndf` 0.989 (≥ 0.7 ≤ 1.3) | PASS | ok | caught | `cal.flasher.lightfront-nectarcam` [case](../cases/cal/flasher-lightfront-nectarcam.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-13 | SST M2 flasher (SSFS, via secondary): beam pattern fitted with a smooth 2-D function; SiPMs matched ~5 % | model | – | RECORDED | – | – | `cal.flasher.beamfit-ssfs` [case](../cases/cal/flasher-beamfit-ssfs.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |
| CAL-FL-14 | Flasher light on the camera body and support from the dish centre (CaliBox, NectarCAM flasher at −75 cm, … | model | – | RECORDED | – | – | `cal.flasher.blocked-flashcam` [case](../cases/cal/flasher-blocked-flashcam.json) [code](../src/obdeect_validation/adapters/cal_flasher.py) |

## Illuminators

Illuminators: full chain against LightEmission + sim_telarray; p.e. sum and image shape.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| CAL-IL-01 | Geometry: illuminator position vs telescope (layout), beam direction toward target telescope | analytic | `ills_01_position_max_abs_diff_m` 0.26 (0 ± 0.5) | PASS | ok | caught | `cal.illuminator.geometry` [case](../cases/cal/illuminator-geometry.json) [code](../src/obdeect_validation/adapters/cal_illuminator.py) |
| CAL-IL-02 | Photon flux at dish: 1/d² and atmospheric extinction over horizontal path at 2.1 km | analytic | `cone_edge_excess_max` -1.35e-07 (0 ± 0.0001) | PASS | ok | caught | `cal.illuminator.flux` [case](../cases/cal/illuminator-flux.json) [code](../src/obdeect_validation/adapters/cal_illuminator.py) |
| CAL-IL-03 | Image in camera: point-source image at finite distance (defocus, d ≈ km) | lightemission | – | ERROR; UNDERPOWERED; PASS | ERROR | error | `sources.simtools-illuminator-chain-ills-04` [case](../cases/sources/simtools-illuminator-chain.json) [code](../src/obdeect_validation/adapters/simtools_flasher_chain.py) |
| CAL-IL-04 | Total pe vs `xyzls` path | lightemission | – | ERROR; UNDERPOWERED; PASS | ERROR | error | `sources.simtools-illuminator-chain-ills-04` [case](../cases/sources/simtools-illuminator-chain.json) [code](../src/obdeect_validation/adapters/simtools_flasher_chain.py) |
| CAL-IL-05 | Timing: arrival time = d/c (+ refraction negligible: few arcsec) | analytic | `emission_time_mean_ns` 0 (0 ± 0.01) | PASS | ok | caught | `cal.illuminator.timing` [case](../cases/cal/illuminator-timing.json) [code](../src/obdeect_validation/adapters/cal_illuminator.py) |
| CAL-IL-06 | Pulse jitter 0.25 ns, width ≥ 2 ns options | analytic | `tophat_2ns_mean_normalised_deviation` 0.000328 ± 0.000247 (0 ± 0.001) | PASS | ok | caught | `cal.illuminator.pulse` [case](../cases/cal/illuminator-pulse.json) [code](../src/obdeect_validation/adapters/cal_illuminator.py) |
| CAL-IL-07 | End-to-end throughput: flux from calibrated photodiode → pe per pixel (absolute calibration use case) | lightemission | – | ERROR; PASS | ERROR | error | `sources.simtools-illuminator-chain-ills-04` [case](../cases/sources/simtools-illuminator-chain.json) [code](../src/obdeect_validation/adapters/simtools_flasher_chain.py) |
| CAL-IL-08 | Illuminator flux law Φ = K P e^{−μD} / D² vs distance (near and far field) | analytic | `cone_edge_excess_max` -1.35e-07 (0 ± 0.0001) | PASS | ok | caught | `cal.illuminator.flux` [case](../cases/cal/illuminator-flux.json) [code](../src/obdeect_validation/adapters/cal_illuminator.py) |
| CAL-IL-09 | Illuminator geometry from the model: ILLN-01 at (−587, 3, +137) m, ILLN-02 (−541, −671, +221) m, ILLS-01 … | analytic | `ills_01_position_max_abs_diff_m` 0.26 (0 ± 0.5) | PASS | ok | caught | `cal.illuminator.geometry` [case](../cases/cal/illuminator-geometry.json) [code](../src/obdeect_validation/adapters/cal_illuminator.py) |
| CAL-IL-10 | Illuminator absolute calibration chain: NIST photodiode (1–2 %) → pe per pixel | lightemission | – | ERROR; PASS | ERROR | error | `sources.simtools-illuminator-chain-ills-04` [case](../cases/sources/simtools-illuminator-chain.json) [code](../src/obdeect_validation/adapters/simtools_flasher_chain.py) |

## Lasers and lidar

Lidar and laser light paths.

| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |
|---|---|---|---|---|---|---|---|
| CAL-LAS-01 | Laser / lidar single scattering (existing `propagation.upward-lidar`, `sources.laser-beam-scattered`) | analytic | `altitude_mean_delta_m` -0.0902 ± 0.28 (0 ± 1) | UNDERPOWERED; PASS | UNDERPOWERED | caught | `sources.laser-beam-scattered` [case](../cases/sources/laser-beam-scattered.json) [code](../src/obdeect_validation/adapters/scattered_light.py) |
| CAL-LAS-02 | Raman lidar RLDN-01 position (layout document) for upward-laser and single-scattering cases | analytic | `rldn_20deg_total_yield_pull` -1.06 (0 ± 4) | PASS | ok | caught | `cal.lidar.rldn-01` [case](../cases/cal/lidar-rldn-01.json) [code](../src/obdeect_validation/adapters/cal_lidar.py) |
