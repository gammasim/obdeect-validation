# Camera validation

The camera suite compares the native camera with sim_telarray in mode 3, using the
same focal-surface photons. It tests LSTN-01, LSTS-01, MSTN-02 (NectarCam) and
MSTS-02 (FlashCam) and SSTS-01 (dual-mirror SST), using simulation models 8.0.0 (the LSTN-01
regression rows and the shower case use 7.0.0).
The SST case compares flasher photoelectrons and integrated charge. Each
calibration case uses 200 events; each trigger scan uses five intensities and 200 events per point. The LSTS
shower case uses 3,000 paired 100 GeV gamma showers at 40 degrees zenith, four LSTs,
and seed 1745. The case files specify the model, inputs and commands.

| Comparison | Quantities and acceptance |
| --- | --- |
| Flasher | Photoelectron and window charge bias equivalent within 1 % (90 % interval of the event-cluster standard error inside the margin); zero-pixel and event-count mismatches are exact. |
| Pedestal, NSB off and on | Mean difference equivalent within 0.5 ADC counts; median pixel RMS ratio within 2 % (jackknife standard error). |
| Trigger turn-on | Paired trigger-fraction difference equivalent within 0.02 at every intensity (the worst intensity decides; no multiplicity correction needed), 2000 events per intensity in the 8.0.0 cases (see below); per-intensity z within 3 sigma family-wise (Bonferroni over the intensities, 3.46 for five); unexpected reference event IDs are forbidden. |
| Single-pe spectrum | k-sample Anderson-Darling test per pixel group on one value per event (the group mean charge), Holm over 8 groups at alpha 0.001. |
| Trigger timing | Mean photon-frame time difference equivalent within 0.1 ns (event standard error). |
| LSTS shower chain | Shower-trigger McNemar p-value at least 0.0027; worst telescope trigger-efficiency difference equivalent within 0.02; photoelectron bias within 1 %; per-pixel chi-squared at most 2; image size within 1 %; local and central trigger time within 0.1 ns. Cluster quantities need at least ten showers with matched data. |

Trigger turn-on events (8.0.0 cases). Equivalence needs a standard error of at most margin / 4
= 0.005, so n >= 4e4 x (discordant fraction). The 8.0.0 cases use 2000 events per intensity,
which covers up to 5 % discordant events at an intensity (`gates.required_events(sqrt(0.05),
0.02)` = 2000); the case records `trigger_fraction_events_required` from the measured
discordance and ends UNDERPOWERED if more is needed. The 5 % is an assumption: no
8.0.0 trigger report exists yet. The run is ten times longer than with 200 events.

Distribution tests (G-DIST) use one test, the k-sample Anderson-Darling test
(`gates.distribution_pvalue`). SciPy clamps its p-value to [0.001, 0.25]; a floored value
counts as p <= 0.001 in Holm and is recorded as floored. Pixels of one event share the light, gain and
noise draw and are not independent, so the single-pe test uses one value per event and pixel
group (the group mean) and its sample size is the number of events. The import checks
(random focal length, alignment) use one value per seed (the standard deviation of that
seed's facet draws), so their sample size is the number of seeds.

The implementation and precise limits are in the camera adapters and case files.
Cases report missing inputs as blocked; a pass does not establish parity outside the
chosen conditions. Remaining coverage includes SST pedestal and trigger comparisons, saturation and
gain switching, NSB-only accidental rates, and qualified hard-stereo arrays.
The shower case generates its CORSIKA file for each run, using fixed seeds, a checked-in
7.0.0 LSTS array-trigger configuration, the South atmospheric profile from the reference
checkout, and the mounted interaction tables. The effective CORSIKA card, log and hashes
are saved in the case output; input provenance is also included in the compact report.
CORSIKA embeds the run date, so regenerated files need not have identical hashes.


## Matched optical and camera comparisons

The optics and camera suites use the same representative telescope and model
version for each non-SCT variant. The optics cases compare PSF, effective
area and effective focal length. The flasher cases compare camera response
to shared focal-plane photons.

| Telescope | Ray tracing | Camera |
| --- | --- | --- |
| LST North | [LSTN-01 optics](../cases/optics/optics-lst.json) | [LSTN-01 flasher](../cases/camera/flasher-8.0.0.json) |
| LST South | [LSTS-01 optics](../cases/optics/optics-lsts.json) | [LSTS-01 flasher](../cases/camera/flasher-8.0.0.json) |
| MST with NectarCAM | [MSTN-02 optics](../cases/optics/optics-mstn02.json) | [MSTN-02 flasher](../cases/camera/flasher-8.0.0.json) |
| MST with FlashCam | [MSTS-02 optics](../cases/optics/optics-msts02.json) | [MSTS-02 flasher](../cases/camera/flasher-8.0.0.json) |
| SST | [SSTS-01 optics](../cases/optics/optics-sst.json) | [SSTS-01 flasher](../cases/camera/flasher-8.0.0.json) |
