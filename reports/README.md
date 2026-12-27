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

- **LST effective focal length** of obdeect differs from sim_telarray
  ([LST optics](lst/optics.md)).
- **Single photo-electron charge** differs for LST, NectarCam and SST
  ([LST](lst/camera.md), [NectarCam](mst-nectarcam/camera.md), [SST](sst/camera.md)).
- **Shower images** are wider or longer in obdeect ([LST](lst/showers.md),
  [FlashCam](mst-flashcam/showers.md), [SST](sst/showers.md)).
- **SST camera geometry:** the obdeect export places the modules flat, sim_telarray inclines them
  ([SST optics and model import](sst/optics.md)).
- **Intensity resolution** differs for both MST cameras
  ([NectarCam](mst-nectarcam/camera.md), [FlashCam](mst-flashcam/camera.md)).
- **Night-sky light traced through the optics** gives a lower rate than the model value, and the
  simtools SST rate differs from testeff ([night sky](atmosphere/night-sky.md)).
- **Refraction** above 70 deg zenith: lateral shift outside its limit
  ([propagation](software/propagation.md)).
- **Both tools miss model or requirement values:** LST and MST focal length, MST PSF size
  ([LST](lst/optics.md), [NectarCam](mst-nectarcam/optics.md)).

## Limitations of the tests

- Many reference self-tests reuse the same seeds or repeat the nominal numbers and carry no
  information on statistical scatter.
- The sim_telarray self-comparison of the LST full chain at 60 deg zenith differs: the errors of the
  chain comparisons are probably too small ([chain](software/chain.md)).
- Many sensitivity tests change only the result numbers, not the simulation.
- Several telescopes share identical results (for example MSTN-01/02/03 ray tracing); they are not
  independent tests.
- Shower comparisons use the sim_telarray camera in both chains: they test the obdeect optics only.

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
| [LST camera](lst/camera.md) | 21 | 11 | 1 | 1 | 1 |
| [LST trigger](lst/trigger.md) | 6 | 2 | 5 |  |  |
| [LST showers](lst/showers.md) | 5 | 7 | 11 |  |  |

### MST with NectarCam

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [MST NectarCam: optics](mst-nectarcam/optics.md) | 19 | 9 | 3 | 4 | 9 |
| [MST NectarCam: camera](mst-nectarcam/camera.md) | 27 | 2 | 1 | 4 | 3 |
| [MST NectarCam: trigger](mst-nectarcam/trigger.md) | 8 |  | 2 |  | 2 |
| [MST NectarCam: air showers](mst-nectarcam/showers.md) | 3 |  | 6 | 2 | 3 |

### MST with FlashCam

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [MST FlashCam: optics](mst-flashcam/optics.md) | 21 | 9 | 3 | 5 | 7 |
| [MST FlashCam: camera](mst-flashcam/camera.md) | 20 | 3 | 1 | 1 | 2 |
| [MST FlashCam: trigger](mst-flashcam/trigger.md) | 8 |  | 3 | 1 | 2 |
| [MST FlashCam: air showers](mst-flashcam/showers.md) | 10 | 2 | 7 | 6 | 1 |

### SST

| Page | Agree | Differ | Inconclusive | No limit | Not run |
|---|---|---|---|---|---|
| [SST optics and model import](sst/optics.md) | 11 | 2 | 2 | 9 |  |
| [SST camera](sst/camera.md) | 4 | 7 | 1 |  | 3 |
| [SST trigger](sst/trigger.md) | 3 |  | 2 |  | 1 |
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
| [Run time and throughput](software/performance.md) | Piped one-thread chain at 1.05–1.17 times the sim_telarray CPU time; timings on shared nodes. |
| [End-to-end comparisons on air showers](software/chain.md) | Trigger probability differs in the simtools chain; photo-electron yields show no difference, several are inconclusive. |
| [File formats, reproducibility, error handling](software/formats-and-robustness.md) | All exact conditions met except the stored reference outputs (15 of 23 differ). |
| [Photon propagation geometry](software/propagation.md) | 12 of 14 tests agree; refraction above 60° exceeds its accepted maximum; 1 inconclusive. |
| [Optics checks outside the telescope pages](software/optics-general.md) | 13 of 18 tests agree; 4 did not run (SCT camera size, missing window parameter). |

Runs: `/lustre/fs24/group/cta/users/maierg/tmp/full14-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full14-dev`.
