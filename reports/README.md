# obdeect validation: review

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

## Pages

| Category | ERROR | FAIL | UNDERPOWERED | BLOCKED | PASS | RECORDED | not run |
|---|---|---|---|---|---|---|---|
| [Atmosphere, site, night sky](atmosphere.md) |  | 4 | 2 | 1 | 28 | 4 |  |
| [LST (LSTN-01; LSTN-02 and LSTS-01 named where different)](lstn.md) |  | 23 | 16 |  | 71 | 10 | 1 |
| [MST with NectarCam (MSTN)](mst-nectarcam.md) | 3 | 9 | 3 |  | 32 | 6 |  |
| [MST with FlashCam (MSTS)](mst-flashcam.md) | 3 | 6 | 4 |  | 32 | 7 | 1 |
| [SST (SSTS-01)](sst.md) |  | 9 | 8 |  | 18 | 9 | 4 |
| [Calibration devices](calibration.md) | 1 | 2 | 9 |  | 30 | 4 |  |
| [Software and computing](software.md) | 4 | 6 | 6 | 1 | 49 | 8 |  |

Counts are cases (one per test and telescope).

**Plan IDs without a test (8):** CAL-FL-08, FC-REQ-03, LST-REQ-04, NC-REQ-09, SITE-ATM-08, SITE-ATM-11, SITE-NSB-05, SST-REQ-07.

## Digging into one result

1. **case** link: inputs, commands, seeds and every limit (JSON).
2. **code** link: what is computed. Pass rules: [gates.py](../src/obdeect_validation/gates.py).
3. Raw output: `<run>/gate/<case id>/` holds `report.html`, `metrics.json`, logs and work files;
   `null/` and `injection/` likewise.

Runs used here: `/lustre/fs24/group/cta/users/maierg/tmp/full14-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full14-dev`.

Older runs: [0.11.0](0.11.0/full/README.md), [0.10.2 development](0.10.2.dev54+ge0ee51fa8/full/README.md).
