# CORSIKA inputs: new files (package inputs)

Inputs are not in Git. Files are in `inputs/` (gitignored, mounted at `/validation/inputs`).
Each file has its CORSIKA log next to it (`<name>.corsika.log`). Hashes are in `fixtures/inputs.json`.
Generated 2026-12-07 in the validation image (CORSIKA 7.8010, qgs2 urqmd flat, South profile copied as
`atmprof99.dat` for South). Runs at most 4 in parallel on the 6-CPU host; runtimes are wall-clock.

"Events" = IACT events in the file. With CSCAT 5 each primary is reused 5 times (5 events).

| File | Purpose | Primaries | IACT events | Size | Runtime | sha256 |
|---|---|---|---|---|---|---|
| gamma-20deg-South-100-3000GeV-n3000.iact | SST-DBG chain, SSTS-01 hillas, MSTS-02 and LSTS-01 hillas (South 20 deg) | 600 | 3000 | 8.90 GB | 1191 s (alone) | 28910efddbdb032c83d98ee7dee3ff9a8b19c6a0f6eb2920584a2063b318a9b6 |
| gamma-40deg-South-100-3000GeV.iact | South 40 deg gamma (hillas copies) | 400 | 2000 | 2.49 GB | 1101 s | e145ead7aa4da38ef3914275a690ee1a32163ed12afef21cf8b2f489a2f65021 |
| proton-20deg-South-300-10000GeV.iact | South proton (hillas copies) | 300 | 1500 | 6.45 GB | 1480 s | 916ce76758745ec77a5258b3887686d6d1f62d3c14025512823ce2aae1fa53f9 |
| gamma-diffuse-20deg-North-100-3000GeV.iact | diffuse gamma, view cone 6 deg (shower and calibration packages) | 2000 | 2000 | 5.43 GB | 4562 s | dd9ecdd2635e9d0a6c2681c5a7498a76eb91079b84dc1896e9ffa215728a0cf4 |
| muon-20deg-North.iact | muons 10-100 GeV, impact within 1200 cm (LST-SHW-06, CAL-MU-01) | 400 | 2000 | 0.19 GB | 87 s | 3b2d1310b59faf524c3a0c50b77d29058bef525da68eaa7b63d4537bcf40aa84 |

Total new data: about 23.5 GB (budget 30 GB).

Cards are in `fixtures/corsika/` with the same names. Notes:

- n3000: 3000 events, not 3000 primaries. 3000 primaries (15000 events) would be about 55 GB; the
  disk could not hold it. The repo names count events ("100 showers" = 100 events).
- gamma 40 deg: 2.5 GB, not 6 to 7 GB, because the per-event size at 40 deg is smaller. The count is
  2000 events, above the 1000 events the brief asked for.
- diffuse: CSCAT 1, so one event per shower; 2000 showers = 2000 events; VIEWCONE 0 6 around THETAP 20.
  The South diffuse file is not produced.
- muon: PRMPAR 5 (mu+), 400 primaries with CSCAT 5 within 1200 cm; single LST at origin, sphere 1300 cm.

Not produced: gamma-60deg-South-300-5000GeV (brief item 2, not in the current budget) and gamma-diffuse
South. Hillas copies for the 40 deg and proton inputs are not written yet; the SST and MSTS/LSTS cases
use the n3000 file.

Cases using the new files: `cases/chain/sst-dbg-chain-reference-fix-8.0.0.json`,
`cases/chain/optics-bypass1-ssts-8.0.0.json`, `cases/sst/hillas-ssts01-gamma20-8.0.0.json`,
`cases/mst/hillas-msts02-gamma20-8.0.0.json`, `cases/lst/hillas-lsts01-gamma20-8.0.0.json` (n3000 input).
The diffuse and muon inputs are for the shower and calibration packages (recorded here only).
