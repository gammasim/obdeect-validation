# obdeect validation against sim_telarray

Subject of the review: whether obdeect can replace sim_telarray for CTAO simulation models 8.0.0.

## Conventions

- **Reference** is sim_telarray (with LightEmission and CORSIKA inputs) unless a page names a model
  value or an analytic expectation.
- **Accepted range:** fixed before the run. A difference *agrees* if its 90 % confidence interval
  lies inside the range and the statistical error is below a quarter of the range. It *differs* if
  the interval lies entirely outside, or if the error is that small and the interval still crosses
  a limit (the central value can then be inside the range). Otherwise it is *inconclusive*.
- **Reference self-test:** sim_telarray compared with itself. **Sensitivity test:** a deliberate
  error is introduced in obdeect and the test has to detect it. A page states where either is
  missing or failed.
- Agreement does not show that either tool is correct: both read the same model files.

## Principal differences

obdeect compared with sim_telarray, unless stated otherwise.

- **LST optics:** the effective focal length and the light-guide angular response differ
  ([LST optics](lst/optics.md)).
- **MST optics:** the spot size with the measured number of facets and the effective area with the
  cylinder structure differ
  ([NectarCam](mst-nectarcam/optics.md), [FlashCam](mst-flashcam/optics.md)).
- **SST camera geometry:** the obdeect export places the modules flat, sim_telarray inclines them;
  a large fraction of traced photons is assigned to a different pixel
  ([SST optics and model import](sst/optics.md)).
- **Single photo-electron charge** differs for LST, NectarCam and SST
  ([LST](lst/camera.md), [NectarCam](mst-nectarcam/camera.md), [SST](sst/camera.md)).
- **Intensity resolution** differs for the LST and both MST cameras
  ([LST](lst/camera.md), [NectarCam](mst-nectarcam/camera.md),
  [FlashCam](mst-flashcam/camera.md)).
- **Shower images** are wider or longer in obdeect in several data sets
  ([LST](lst/showers.md), [FlashCam](mst-flashcam/showers.md), [SST](sst/showers.md)).
- **Trigger probability** of the LST (model 7.0.0) is higher in both chains run through simtools
  ([end-to-end comparisons](software/chain.md)).
- **Night-sky light:** traced through the obdeect optics it gives a lower pixel rate than the
  model value. The simtools SST rate differs from sim_telarray `testeff`
  ([night sky](atmosphere/night-sky.md)).
- **Refraction** at 70 deg zenith and above: the position error of obdeect against an analytic
  reference exceeds its limit ([propagation](software/propagation.md)).
- **Both tools miss model or requirement values:** LST and MST focal length, MST PSF size
  ([LST](lst/optics.md), [NectarCam](mst-nectarcam/optics.md),
  [FlashCam](mst-flashcam/optics.md)).

## Limitations of the tests

- **Unconfirmed:** the readout time forced on obdeect may be in the wrong time frame. Until this is
  checked, the MST camera charge and intensity-resolution differences are provisional.
- Many reference self-tests reuse the same seeds or compare a run with itself. They carry no
  information on statistical scatter.
- sim_telarray compared with itself with a second seed differs for some LST shower and trigger
  quantities at large zenith angle or for the whole camera: the errors of these comparisons are
  probably too small ([chain](software/chain.md), [LST trigger](lst/trigger.md),
  [LST showers](lst/showers.md)).
- Many sensitivity tests change only the result numbers, not the simulation.
- Telescopes of one type often share identical results (for example the MST ray tracing); they are
  not independent tests.
- Shower comparisons use the sim_telarray camera in both chains: they test the obdeect optics only.
- Several shower, trigger and accidental-rate comparisons are inconclusive for lack of statistics.
- Among the tests that did not run: SCT against sim_telarray, SST saturation and linearity,
  FlashCam pedestals and the camera-window studies.

## Pages

### Atmosphere, night sky, site

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [Atmosphere](atmosphere/atmosphere.md) | 19 | 2 | 3 | 2 | 1 |
| [Night-sky background](atmosphere/night-sky.md) | 17 | 3 | 1 | 1 |  |
| [Site geometry](atmosphere/site.md) | 5 |  |  | 1 |  |

### LST

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [LST optics](lst/optics.md) | 44 | 6 |  | 11 | 2 |
| [LST camera](lst/camera.md) | 22 | 11 | 1 | 1 |  |
| [LST trigger](lst/trigger.md) | 6 | 2 | 5 |  |  |
| [LST showers](lst/showers.md) | 5 | 7 | 11 |  |  |

### MST with NectarCam

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [MST NectarCam: optics](mst-nectarcam/optics.md) | 19 | 12 | 4 | 5 | 6 |
| [MST NectarCam: camera](mst-nectarcam/camera.md) | 27 | 2 | 1 | 5 | 3 |
| [MST NectarCam: trigger](mst-nectarcam/trigger.md) | 8 |  | 2 |  | 2 |
| [MST NectarCam: air showers](mst-nectarcam/showers.md) | 3 |  | 6 | 2 | 3 |

### MST with FlashCam

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [MST FlashCam: optics](mst-flashcam/optics.md) | 21 | 12 | 4 | 6 | 4 |
| [MST FlashCam: camera](mst-flashcam/camera.md) | 20 | 3 | 1 | 1 | 2 |
| [MST FlashCam: trigger](mst-flashcam/trigger.md) | 8 |  | 3 | 1 | 2 |
| [MST FlashCam: air showers](mst-flashcam/showers.md) | 10 | 2 | 7 | 6 | 1 |

### SST

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [SST optics and model import](sst/optics.md) | 11 | 2 | 2 | 9 |  |
| [SST camera](sst/camera.md) | 5 | 7 | 2 |  | 1 |
| [SST trigger](sst/trigger.md) | 3 |  | 3 |  | 1 |
| [SST air showers](sst/showers.md) | 1 | 1 | 3 |  | 3 |

### Calibration devices

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [Flat-field flashers](calibration/flashers.md) | 28 | 3 | 5 | 4 |  |
| [Ground illuminators](calibration/illuminators.md) | 11 |  | 4 |  | 1 |
| [Lidar, laser and muon light](calibration/lidar.md) | 7 |  | 2 |  |  |

### Software and computing

| Page | Status |
|---|---|
| [Run time and throughput](software/performance.md) | Piped, thinned one-thread chain at 1.05–1.08 times the sim_telarray CPU time (timings on shared nodes); photo-electron yield differs for array, LSTN-04 (+0.89 %). |
| [End-to-end comparisons on air showers](software/chain.md) | Trigger probability differs in 2 simtools-chain comparisons (+1.3 to +1.7 %); no photo-electron yield differs, 6 of 11 are inconclusive. |
| [File formats, reproducibility, error handling](software/formats-and-robustness.md) | All exact conditions met except the stored reference outputs (15 of 23 differ). |
| [Photon propagation geometry](software/propagation.md) | 12 of 14 tests agree; the plane-parallel refraction position error exceeds its maximum at 70–87° (up to 0.4 mm); 1 inconclusive. |
| [Optics checks outside the telescope pages](software/optics-general.md) | 13 of 18 tests agree; 4 did not run (2 SCT: camera too large for this sim_telarray build; 2 window study: model parameter missing). |

Runs: `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release`.
