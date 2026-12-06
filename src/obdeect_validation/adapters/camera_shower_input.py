"""Generate the LSTS camera comparison's CORSIKA input in the case directory."""

import argparse
import json
import os
from pathlib import Path

from obdeect_validation.adapters import common
from obdeect_validation.adapters.chain_showers import prepare_data


def corsika_card(root: Path, profile: Path, array: dict, showers: int = 3000) -> str:
    """Build a fixed 100 GeV South shower run; CORSIKA positions are in cm."""
    telescopes = "".join(
        f"TELESCOPE {t['x'] * 100:.3f} {t['y'] * 100:.3f} {t['z'] * 100:.3f} 1250\n"
        for t in array["telescopes"]
    )
    return f"""RUNNR 7
EVTNR 1
NSHOW {showers}
PRMPAR 1
ESLOPE -2.0
ERANGE 100 100
THETAP 40 40
PHIP 355.467 355.467
VIEWCONE 0 0
CSCAT 1 10000 0
OBSLEV 214700
ATMOSPHERE 99 Y
IACT ATMOFILE {profile}
MAGNET 20.552 -9.367
ARRANG -4.533
SEED 534 0 0
SEED 220 0 0
SEED 1104 0 0
SEED 382 0 0
{telescopes}HADFLG 0 0 0 0 0 2
ECUTS 0.3 0.1 0.02 0.02
ELMFLG F F
TSTART T
CERSIZ 5
CWAVLG 240 1000
DATDIR {root / "data"}/
DIRECT {root}/
TELFIL {root / "showers.iact"}
IACT SPLIT_AUTO 0
IACT IO_BUFFER 800MB
IACT MAX_BUNCHES 1000000
EXIT
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--array-config", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=Path("/corsika-data"))
    parser.add_argument("--showers", type=int, default=3000)
    args = parser.parse_args()
    if args.showers < 1:
        parser.error("--showers must be positive")
    root = Path("generated-corsika").resolve()
    root.mkdir(exist_ok=True)
    if (root / "showers.iact").exists():
        raise FileExistsError(
            f"{root} already contains a shower run; use a new output directory"
        )
    profile = args.profile.resolve()
    if not profile.is_file():
        raise FileNotFoundError(profile)
    os.environ["CORSIKA_DATA_DIR"] = str(args.data_dir.resolve())
    array = json.loads(args.array_config.read_text())
    card = root / "corsika.card"
    card.write_text(corsika_card(root, profile, array, args.showers))
    hashes = prepare_data(root)
    binary = Path("/workdir/simulation_software/corsika7/corsika_qgs2_urqmd_flat")
    common.command([binary], root / "corsika.log", cwd=root, stdin_file=card)
    shower = root / "showers.iact"
    if not shower.is_file():
        raise RuntimeError(f"CORSIKA did not produce {shower}")
    (root / "provenance.json").write_text(
        json.dumps(
            {
                "corsika_binary_sha256": common.sha256(binary),
                "corsika_card_sha256": common.sha256(card),
                "atmospheric_profile_sha256": common.sha256(profile),
                "array_config_sha256": common.sha256(args.array_config),
                "interaction_table_sha256": hashes,
                "shower_sha256": common.sha256(shower),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
