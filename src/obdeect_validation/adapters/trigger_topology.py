"""Trigger topology: obdeect camera model groups vs the sim_telarray camera file (plan FC-TRG-02,
NC-TRG-02, SST-TRG-01, LST-TRG-03 membership).

The sim_telarray side is parsed here from the camera definition file that the generated configuration
names (camera_common.camera_config_path); the obdeect side is the trigger block of the native camera
model exported by simtools (camera_common.export_model). Both are reduced to the same key per group:
the multiset of members (pixel id, required flag, sorted presum sources). The membership gate is exact
(G-EXACT, atol 0): the number of config groups without an identical obdeect group, and the reverse.

Syntax of the camera file (sim_telarray doc_src/sim_hessarray.tex, "Trigger" keywords): a line
`<Kind> <multiplicity> of <items>` with Kind in MajorityTrigger, AnalogSumTrigger, DigitalSumTrigger
(or the default keyword Trigger = MajorityTrigger), multiplicity `*` = the telescope's trigger_pixels;
items are `[+]pixel[ [slave,...] ]`: a leading `+`
marks a required member, the bracketed list is the presum (slave) pixels of a super pixel.

Metrics: topology_unmatched_groups (groups with no identical obdeect group, plus the reverse; kind,
multiplicity and members must agree), topology_uncovered_enabled_pixels (enabled pixels in no group,
config plus obdeect), topology_enabled_flag_mismatches (pixel enabled flags that differ), and the
records topology_config_groups, topology_obdeect_groups, topology_pixels.
"""

from __future__ import annotations

import argparse
import re
from collections import Counter
from pathlib import Path

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common

KEYWORDS = ("MajorityTrigger", "AnalogSumTrigger", "DigitalSumTrigger", "Trigger")
TRIGGER_LINE = re.compile(r"^(" + "|".join(KEYWORDS) + r")\s+(\S+)\s+of\s+(.*)$")
ITEM = re.compile(r"\s*(\+?)(\d+)(?:\[([\d,\s]*)\])?")


def default_multiplicity(telescope_config: Path) -> str | None:
    """trigger_pixels of the telescope configuration: the multiplicity written `*` in the camera file."""
    values = re.findall(
        r"(?im)^\s*trigger_pixels\s*=\s*(\d+)",
        telescope_config.read_text(encoding="utf-8"),
    )
    return values[-1] if values else None


def parse_camera_triggers(text: str, default: str | None = None) -> dict:
    """Trigger groups of a sim_telarray camera file, independent of obdeect.

    Returns {"groups": [{"kind", "multiplicity", "members": [{"pixel", "required", "presum"}]}],
    "pixels": number of Pixel lines}. Raises ValueError for a trigger line that is not fully parsed.
    """
    groups = []
    for number, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        match = TRIGGER_LINE.match(line)
        if not match:
            continue
        kind, multiplicity, rest = match.groups()
        if multiplicity == "*":
            if default is None:
                raise ValueError(
                    f"line {number}: multiplicity * without trigger_pixels"
                )
            multiplicity = default
        members, pos = [], 0
        while pos < len(rest):
            item = ITEM.match(rest, pos)
            if not item or item.end() == pos:
                if rest[pos:].strip() == "":
                    break
                raise ValueError(
                    f"line {number}: cannot parse trigger items in {raw!r}"
                )
            required, pixel, slaves = item.groups()
            presum = (
                sorted(int(s) for s in slaves.replace(" ", "").split(",") if s)
                if slaves
                else []
            )
            members.append(
                {"pixel": int(pixel), "required": required == "+", "presum": presum}
            )
            pos = item.end()
        if not members:
            raise ValueError(f"line {number}: trigger line without pixels: {raw!r}")
        groups.append({"kind": kind, "multiplicity": multiplicity, "members": members})
    enabled = {}
    for raw in text.splitlines():
        fields = raw.split()
        if fields and fields[0] == "Pixel" and len(fields) > 9:
            # Pixel <id> <group> <x> <y> <drawer> <board> <channel> <type> <enabled> ...
            enabled[int(fields[1])] = fields[9] != "0"
    return {"groups": groups, "pixels": len(enabled), "enabled": enabled}


def obdeect_groups(model: dict) -> dict:
    """Trigger groups of an exported obdeect camera model (same key structure as parse_camera_triggers)."""
    trig = model["trigger"]
    ids = model["pixels"]["id"]
    groups = []
    for group in trig["groups"]:
        presum = group.get("presum_from") or [[] for _ in group["pixels"]]
        members = []
        for j, index in enumerate(group["pixels"]):
            members.append(
                {
                    "pixel": int(ids[index]),
                    "required": bool(group["required"][j]),
                    "presum": sorted(int(ids[q]) for q in presum[j]),
                }
            )
        groups.append(
            {
                "kind": trig["kind"],
                "multiplicity": group["multiplicity"],
                "members": members,
            }
        )
    return {
        "groups": groups,
        "pixels": len(ids),
        "enabled": {int(i): bool(e) for i, e in zip(ids, model["pixels"]["enabled"])},
    }


#: Trigger kind of the camera file keyword and of the obdeect model (same kind, two spellings).
KIND_OF_KEYWORD = {
    "Trigger": "majority",
    "MajorityTrigger": "majority",
    "AnalogSumTrigger": "analog_sum",
    "DigitalSumTrigger": "digital_sum",
}


def group_key(group: dict) -> tuple:
    """Identity of a trigger group: kind, multiplicity and the sorted members (pixel, required, presum)."""
    kind = KIND_OF_KEYWORD.get(group["kind"], group["kind"])
    members = tuple(
        sorted(
            (m["pixel"], m["required"], tuple(m["presum"])) for m in group["members"]
        )
    )
    return (kind, str(group["multiplicity"]), members)


def compare(config: dict, obdeect: dict) -> dict:
    """Membership comparison of two parsed groups lists (multisets of group keys)."""
    cfg = Counter(group_key(g) for g in config["groups"])
    obd = Counter(group_key(g) for g in obdeect["groups"])
    unmatched = sum((cfg - obd).values()) + sum((obd - cfg).values())

    def covered(groups):
        return {m["pixel"] for g in groups for m in g["members"]} | {
            q for g in groups for m in g["members"] for q in m["presum"]
        }

    npix = config["pixels"]
    enabled_cfg = {p for p, on in config["enabled"].items() if on}
    enabled_obd = {p for p, on in obdeect["enabled"].items() if on}
    uncovered_cfg = len(enabled_cfg - covered(config["groups"]))
    uncovered_obd = len(enabled_obd - covered(obdeect["groups"]))
    return {
        "topology_enabled_flag_mismatches": len(
            {
                p
                for p in config["enabled"]
                if config["enabled"][p] != obdeect["enabled"].get(p)
            }
        ),
        "topology_unmatched_groups": unmatched,
        "topology_uncovered_enabled_pixels": uncovered_cfg + uncovered_obd,
        "topology_config_groups": len(config["groups"]),
        "topology_obdeect_groups": len(obdeect["groups"]),
        "topology_pixels": npix,
    }


def variant_side(
    config: dict, obdeect: dict, null_reference: bool, drop_group: bool
) -> dict:
    """The candidate side of the comparison under the null and injection variants."""
    if null_reference:
        return config
    if drop_group:
        return {**obdeect, "groups": obdeect["groups"][1:]}
    return obdeect


def camera_file_of(telescope_config: Path) -> Path:
    """Camera file named by the telescope configuration (key camera_config_file, same rule as camera_common)."""
    names = cc.CAMERA_CONFIG_KEY.findall(telescope_config.read_text(encoding="utf-8"))
    if len(names) != 1:
        raise RuntimeError(
            f"expected one camera_config_file in {telescope_config}, found {len(names)}"
        )
    camera = telescope_config.parent / names[0]
    if not camera.is_file():
        raise RuntimeError(
            f"camera file named by {telescope_config} not found: {camera}"
        )
    return camera


def export_setup(
    telescope: str, site: str, model_version: str, config: Path, models_root: Path
) -> cc.Setup:
    """Setup for the model export only (run fields are unused by export_model)."""
    return cc.Setup(
        telescope=telescope,
        model_version=model_version,
        site=site,
        config=config.resolve(),
        telescope_id=1,
        focal_length_m=1.0,
        events=1,
        photons=1,
        pulse_mean_ns=30.0,
        leds_fraction=0.9,
        seed=1,
        zenith_deg=20.0,
        pedestal_samples=slice(0, 7),
        window=slice(0, 40),
        models_root=models_root.resolve(),
        candidate_binary="",
    )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--telescope", required=True)
    parser.add_argument("--site", choices=sorted(cc.SITES), required=True)
    parser.add_argument("--model-version", default="8.0.0")
    parser.add_argument(
        "--telescope-config",
        type=Path,
        required=True,
        help="CTAO-<telescope>.cfg of the generated configuration (names the camera file)",
    )
    parser.add_argument("--models-root", type=Path, default=None)
    parser.add_argument(
        "--null-reference",
        action="store_true",
        help="null test: the camera-file groups are compared with themselves",
    )
    parser.add_argument(
        "--inject-drop-group",
        action="store_true",
        help="injected error: the first trigger group is removed from the obdeect model side",
    )
    args = parser.parse_args(argv)
    root = Path.cwd()
    models_root = args.models_root or common.models_root()
    setup = export_setup(
        args.telescope,
        args.site,
        args.model_version,
        args.telescope_config,
        models_root,
    )
    camera_file = camera_file_of(args.telescope_config)
    config = parse_camera_triggers(
        camera_file.read_text(encoding="utf-8"),
        default_multiplicity(args.telescope_config),
    )
    export = cc.export_model(setup, root / f"{args.telescope}-model.json")
    import json

    model = json.loads(Path(export["path"]).read_text(encoding="utf-8"))
    obdeect = obdeect_groups(model)
    if export["missing_parameters"]:
        # An incomplete model export is not compared: the command fails (case ERROR).
        raise RuntimeError(
            f"model export misses parameters: {export['missing_parameters'][:5]}"
        )
    obdeect = variant_side(config, obdeect, args.null_reference, args.inject_drop_group)
    metrics = compare(config, obdeect)
    kinds = Counter(g["kind"] for g in config["groups"])
    details = {
        "telescope": args.telescope,
        "model_version": args.model_version,
        "camera_file": str(camera_file),
        "camera_file_sha256": common.sha256(camera_file),
        "model_file": export["path"],
        "model_sha256": export["sha256"],
        "config_kinds": dict(kinds),
        "obdeect_trigger_kind": model["trigger"]["kind"],
        "reference_class": "sim_telarray camera definition (parsed independently)",
        "key": "multiset of (pixel, required, sorted presum sources) per group",
        "missing_parameters": export["missing_parameters"],
    }
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
