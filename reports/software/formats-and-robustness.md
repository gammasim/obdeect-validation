# File formats, reproducibility and error handling

## Scope

Software behaviour of the obdeect photon stream and command line tools. Pass criteria are exact (zero differences), except the camera photo-electron yield (± 1 %) and numerical bounds such as the storage precision. The expectation is the input itself, an independent reader, or a stored earlier output.

## Summary

| Group | Requirement | Conditions met | Result |
|---|---|---|---|
| File format and conversion | CORSIKA → obdeect → sim_telarray input: same bunches, same camera result | 14 of 14 | agrees |
| File format and conversion | same for showers near threshold (see [chain](chain.md)) | 6 of 6 | agrees |
| File format and conversion | all photon directions survive a write/read cycle bit by bit | 10 of 10 | agrees |
| File format and conversion | CORSIKA 3-D bunches, compared row by row with an independent reader | 16 of 16 | agrees |
| File format and conversion | curved-atmosphere flag is taken from the CORSIKA header | 7 of 7 | agrees |
| File format and conversion | shower input files: headers equal the steering cards | 2 of 2 | agrees |
| File format and conversion | LED source written as sim_telarray input, read by an independent reader | 9 of 9 | agrees |
| Reproducibility | same photons for any thread count, chunk size, file or pipe | 4 of 4 | agrees |
| Reproducibility | outputs equal a stored earlier version | 3 of 4 | **differs** |
| Reproducibility | one stream feeding several telescopes equals separate runs | 14 of 14 | agrees |
| Error handling | event numbers from 1 to 2³² − 1 | 2 of 2 | agrees |
| Error handling | truncated, corrupted and empty files are not accepted silently | 4 of 4 | agrees |
| Error handling | invalid content is rejected | 2 of 2 | agrees |
| Error handling | an efficiency applied twice or left out is detected | 3 of 3 | agrees |

## Difference to the stored reference outputs

**15 of 23 outputs differ** from the reference frozen on 2026-12-11 with obdeect 0.17.1.dev8+g4984c492a; this run used 0.19.2.dev11+gb9a4c01f2.d20261226. The test cannot tell an intended change from a regression. Each difference has to be explained before the reference is renewed. Cause not investigated.

| Output | Difference |
|---|---|
| `LSTN-01.json` | JSON content (without provenance) differs |
| `MSTN-01.json` | JSON content (without provenance) differs |
| `SSTS-01.json` | JSON content (without provenance) differs |
| `corsika-prop.pst` | first_interaction_m: -27035.8925 → 27035.8925 |
| `corsika.grisu` | line count 690 → 691 |
| `corsika.pst` | first_interaction_m: -27035.8925 → 27035.8925 |
| `events12-trace.pst` | model hash in the metadata |
| `ground-trace.pst` | model hash in the metadata |
| `lst-trace.pst` | model hash in the metadata; photon rows 9167 → 9169; sum of weights 9167.0 → 9169.0; photon values differ in cx, cy, cz, t, w, wavelength, x |
| `lst.simtel` | content differs |
| `mstn-trace.pst` | photon rows 2339 → 2342; sum of weights 2339.0 → 2342.0 |
| `mstn.simtel` | content differs |
| `prop.pst` | photon rows 18014 → 18019; sum of weights 18014.0 → 18019.0 |
| `ssts-trace.pst` | model hash in the metadata; sum of weights 35.051318883895874 → 35.0; sign reversed in the sums of cy, cz, y, z; photon values differ in w |
| `ssts.simtel` | content differs |

## Round trip through the obdeect format

![Camera result after a round trip](figures/formats-roundtrip.png)

- 100 GeV – 3 TeV: 300 images, photo-electron difference 0.000 %, bunch count difference 0. Coded values stay within 8 % of the storage precision bound.
- 20 – 100 GeV: 288 images, difference 0.000 %. Although photons and seeds are identical, 3 images differ in photo-electrons (figure, right). Largest summed pixel difference of one image: 49 % of its amplitude; largest mean arrival-time difference: 0.18 ns. These have no accepted range. Cause not investigated.
- 3-D bunches: 9 rows compared, largest column difference 0 units of single precision. This sample is very small.

## Further numbers

- Thread and chunk variations: 0 mismatching photons. A changed seed changes the result (control of the comparison).
- Event numbers: the largest deviation of the detected fraction between event numbers is 0.9 standard deviations (limit 5).

## Limits of these tests

- No sensitivity test or reference self-test exists for these tests, except the seed-change control of the reproducibility test, the accepted control inputs of the error-handling tests and an offset test of the near-threshold round trip.
- Damaged and invalid inputs cover a fixed list of variants, not random corruption.
- Reproducibility is shown on one platform (Linux x86_64).

Test names: `stream.corsika-roundtrip`, `chain.stream-roundtrip-threshold`, `stream.direction-roundtrip`, `stream.corsika-photons3d`, `stream.corsika-curved-flag`, `stream.matrix-inputs-headers`, `stream.led-eventio`, `determinism.photons`, `determinism.golden-outputs`, `fanout.tee-and-models`, `robustness.event-numbers`, `robustness.stream-damage`, `robustness.stream-rejections`, `ledger.efficiency-tamper`.

## Sources

Definitions: [stream](../../cases/stream), [determinism](../../cases/determinism), [fanout](../../cases/fanout), [robustness](../../cases/robustness), [ledger](../../cases/ledger).

Analysis code: [stream_chain.py](../../src/obdeect_validation/adapters/stream_chain.py), [determinism_chain.py](../../src/obdeect_validation/adapters/determinism_chain.py), [golden_outputs.py](../../src/obdeect_validation/adapters/golden_outputs.py), [robustness_stream.py](../../src/obdeect_validation/adapters/robustness_stream.py), [robustness_rejections.py](../../src/obdeect_validation/adapters/robustness_rejections.py), [ledger_tamper.py](../../src/obdeect_validation/adapters/ledger_tamper.py).

Raw output (`<run>/gate/<test name>/`): `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`.
