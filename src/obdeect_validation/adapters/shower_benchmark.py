"""Time matched CORSIKA and obdeect shower generation on one host."""

import argparse
import json
import os
import resource
import subprocess
import time
from pathlib import Path
from statistics import median

from obdeect_validation.adapters import common
from obdeect_validation.adapters.chain_showers import prepare_data


def _measure(argv, *, cwd, stdin=None, stdout=None):
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    input_path = Path(stdin) if stdin else Path(os.devnull)
    output_path = Path(stdout) if stdout else Path(os.devnull)
    with input_path.open("rb") as source, output_path.open("wb") as target:
        subprocess.run(argv, cwd=cwd, stdin=source, stdout=target, check=True)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    return {
        "wall_s": time.perf_counter() - start,
        "cpu_s": after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime,
    }


def run(config_path, card_path, profile_path, binary, repetitions):
    config = json.loads(config_path.read_text())
    events = config["events"]
    if len(events) != 12 or any(event["energy_gev"] != 1000 for event in events):
        raise ValueError("benchmark expects the 12 matched 1 TeV events")
    root = Path.cwd()
    measurements = []
    for index in range(repetitions):
        work = root / f"repetition-{index + 1}"
        work.mkdir(parents=True, exist_ok=True)
        prepare_data(work)
        card = card_path.read_text().replace("DIRECT ./", f"DIRECT {work}/")
        (work / "run.card").write_text(card)
        candidate = dict(config)
        candidate["model"] = "/obdeect/src/shower/models/de-naurois-rolland-v1.json"
        candidate["atmosphere"] = str(profile_path)
        (work / "config.json").write_text(json.dumps(candidate))
        # The effective card names the output in this directory.
        output_name = next(
            line.split()[1] for line in card.splitlines() if line.startswith("TELFIL ")
        )
        ref = work / output_name
        ref_stream = work / "reference.pst"
        cand_stream = work / "candidate.pst"
        ground = work / "candidate-ground.pst"
        shower = _measure(
            [binary], cwd=work, stdin=work / "run.card", stdout=work / "corsika.log"
        )
        if not ref.is_file():
            raise RuntimeError("CORSIKA did not write the EventIO output")
        importer = _measure(
            ["obdeect", "stream", "from-corsika", str(ref)], cwd=work, stdout=ref_stream
        )
        toy = _measure(
            [
                "obdeect",
                "shower",
                "run",
                str(work / "config.json"),
                "-o",
                str(cand_stream),
            ],
            cwd=work,
        )
        transport = _measure(
            [
                "obdeect",
                "propagation",
                "run",
                "--profile",
                str(profile_path),
                "--site-altitude",
                "2156",
                "--no-extinction",
                "--seed",
                "42",
                "--mode",
                "weighted",
                "--threads",
                "1",
                "--ground-representation",
                "sphere",
                "-i",
                str(cand_stream),
                "-o",
                str(ground),
            ],
            cwd=work,
        )
        measurements.append(
            {
                "corsika": shower,
                "import": importer,
                "obdeect_shower": toy,
                "obdeect_to_ground": transport,
                "reference_pst_bytes": ref_stream.stat().st_size,
                "candidate_pst_bytes": cand_stream.stat().st_size,
                "candidate_ground_pst_bytes": ground.stat().st_size,
            }
        )
    result = {
        "events": len(events),
        "repetitions": measurements,
        "medians_s": {
            stage: {
                kind: median(item[stage][kind] for item in measurements)
                for kind in ("wall_s", "cpu_s")
            }
            for stage in ("corsika", "import", "obdeect_shower", "obdeect_to_ground")
        },
        "scope": "CORSIKA and EventIO import produce ground-plane rows. Obdeect writes sky-frame rows; propagation produces ground-sphere rows. Outputs include different sampling weights and representations.",
        "inputs": {
            "config_sha256": common.sha256(config_path),
            "card_sha256": common.sha256(card_path),
            "atmosphere_sha256": common.sha256(profile_path),
            "shower_model_sha256": common.sha256(
                Path("/obdeect/src/shower/models/de-naurois-rolland-v1.json")
            ),
            "corsika_binary_sha256": common.sha256(Path(binary)),
        },
    }
    common.write_json(root / "timing.json", result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--card", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--binary", required=True)
    parser.add_argument("--repetitions", type=int, default=3)
    args = parser.parse_args()
    if args.repetitions < 1:
        parser.error("repetitions must be positive")
    run(
        args.config.resolve(),
        args.card.resolve(),
        args.profile.resolve(),
        args.binary,
        args.repetitions,
    )


if __name__ == "__main__":
    main()
