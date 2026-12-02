# Camera validation

The camera suite compares the native camera with sim_telarray in mode 3, using the
same focal-surface photons. It tests LSTN-01, LSTS-01, MSTN-02 (NectarCam) and
MSTS-02 (FlashCam), using simulation models 7.0.0. Each calibration case uses 200
events; each trigger scan uses five intensities and 200 events per point. The LSTS
shower case uses 3,000 paired 100 GeV gamma showers at 40 degrees zenith, four LSTs,
and seed 1745. The case files specify the model, inputs and commands.

| Comparison | Quantities and acceptance |
| --- | --- |
| Flasher | Photoelectron and window charge bias within the larger of 1% and three event-cluster standard errors; zero-pixel mismatches are forbidden. |
| Pedestal, NSB off and on | Mean difference within the larger of 0.5 ADC counts and three standard errors; median pixel RMS within 2%. |
| Trigger turn-on | Trigger fractions within three standard errors at each intensity; unexpected reference event IDs are forbidden. |
| Trigger timing | Mean photon-frame time difference within the larger of 0.05 ns and three standard errors. |
| LSTS shower chain | Paired shower trigger McNemar test, telescope trigger efficiency, photoelectron bias and pixel chi-squared, image size, and local and central timing. Clustered quantities require at least ten showers with matched data. |

The implementation and precise limits are in the camera adapters and case files.
Cases report missing inputs as blocked; a pass does not establish parity outside the
chosen conditions. The suite does not yet cover SST camera parity, saturation and
gain switching, NSB-only accidental rates, or a qualified hard-stereo array comparison.
The shower case generates its CORSIKA file for each run, using fixed seeds, a checked-in
7.0.0 LSTS array-trigger configuration, the South atmospheric profile from the reference
checkout, and the mounted interaction tables. The effective CORSIKA card, log and hashes
are saved in the case output; input provenance is also included in the compact report.
CORSIKA embeds the run date, so regenerated files need not have identical hashes.
