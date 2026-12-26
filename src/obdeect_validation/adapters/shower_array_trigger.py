"""Triggers and telescope multiplicity of an array of equal telescopes (LST-SHW-03).

The same CORSIKA showers go through direct sim_telarray and through obdeect (optics, trace-stream)
followed by the sim_telarray camera (Bypass_Optics), with every telescope of the configuration.
Each telescope triggers on its own (trigger_telescopes=1), so the multiplicity of a camera event is
the number of telescopes with a local trigger. Both sides use the unit atmosphere.

Metrics (clusters = CORSIKA showers: reuses and telescopes of one shower are correlated):
- trigger_prob_diff_energy_worst / _impact_worst (+ _se): paired trigger-fraction difference
  (candidate - reference) of the worst energy or impact-distance bin;
- multiplicity_2plus_diff (+ _se): difference of the fraction of showers with two or more
  triggered telescopes; multiplicity_mean_diff (+ _se): of the mean number of triggered telescopes;
- trigger_mcnemar_p_min: smallest exact McNemar p of the bins (recorded).
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import chain_optics as co
from obdeect_validation.adapters import chain_showers as cs
from obdeect_validation.adapters import common
from obdeect_validation.adapters import obdeect_cli as cli

ENERGY_EDGES_GEV = (30.0, 100.0, 300.0, 1000.0)
IMPACT_EDGES_M = (0.0, 100.0, 200.0, 1000.0)


def impact_distance_m(telescope_cm, core_cm, zenith_rad, azimuth_rad) -> float:
    """Distance [m] of a telescope from the shower axis (CORSIKA ground frame, cm input)."""
    delta = np.asarray(telescope_cm, float)[:2] - np.asarray(core_cm, float)[:2]
    axis = np.sin(zenith_rad) * np.array([np.cos(azimuth_rad), np.sin(azimuth_rad)])
    return float(np.sqrt(max(delta @ delta - (delta @ axis) ** 2, 0.0)) / 100.0)


def binned_rows(value, reference, candidate, clusters, edges) -> list[dict]:
    """Paired trigger comparison per bin of value; empty and one-cluster bins are left out."""
    value, clusters = np.asarray(value, float), np.asarray(clusters)
    reference, candidate = np.asarray(reference, bool), np.asarray(candidate, bool)
    rows = []
    for low, high in itertools.pairwise(edges):
        pick = (value >= low) & (value < high)
        if np.unique(clusters[pick]).size < 2:
            continue
        ref, cand = reference[pick], candidate[pick]
        difference, se = gates.clustered_mean_se(
            cand.astype(float) - ref, clusters[pick]
        )
        only_c, only_r = int(np.sum(cand & ~ref)), int(np.sum(ref & ~cand))
        rows.append(
            {
                "low": low,
                "high": high,
                "n": int(pick.sum()),
                "reference_fraction": float(ref.mean()),
                "candidate_fraction": float(cand.mean()),
                "value": difference,
                "se": se,
                "mcnemar_p": float(gates.mcnemar_exact_p(only_c, only_r)),
            }
        )
    return rows


def shower_table(source, telescopes: int):
    """Per camera event of source: key, shower, energy [GeV], impact distance [m] per telescope."""
    from eventio.iact import IACTFile

    keys, showers, energy, impact, reuse = [], [], [], [], {}
    with IACTFile(str(source)) as stream:
        positions = stream.telescope_positions
        if len(positions) != telescopes:
            raise ValueError(f"{source}: {len(positions)} telescopes, not {telescopes}")
        for event in stream:
            shower = int(event.event_number)
            index = reuse.get(shower, 0)
            reuse[shower] = index + 1
            keys.append(str(100 * shower + index))
            showers.append(shower)
            energy.append(float(event.header["total_energy"]))
            impact.append(
                [
                    impact_distance_m(
                        (p["x"], p["y"]),
                        (event.impact_x, event.impact_y),
                        float(event.header["zenith"]),
                        float(event.header["azimuth"]),
                    )
                    for p in positions
                ]
            )
    return keys, np.array(showers), np.array(energy), np.array(impact)


def flags(events, keys, telescopes: int) -> np.ndarray:
    """(events, telescopes) bool: local trigger of each telescope."""
    return np.array(
        [
            [co.triggered(events, key, tel) for tel in range(1, telescopes + 1)]
            for key in keys
        ]
    )


def candidate_iact(root, source, args, rotations, altitude, zenith, azimuth):
    """showers -> obdeect optics of every telescope -> camera-frame IACT and its Bypass_Optics."""
    native, propagated, traced = (
        root / name for name in ("showers.gst", "propagated.gst", "traced.gst")
    )
    iact = root / "candidate.iact"
    common.command(
        cli.from_corsika(source), root / "from-corsika.log", stdout_file=native
    )
    common.command(
        cli.propagation_run(
            native,
            propagated,
            transmission=co.propagation_table(root),
            pathlen="0",
            site_altitude=f"{altitude:g}",
            seed=co.SEED,
            mode="weighted",
        ),
        root / "propagate.log",
    )
    models = []
    for index, telescope in enumerate(args.telescopes, start=1):
        model = root / f"{telescope}.model"
        common.command(
            cli.compile_model(
                model, telescope, args.model_version, seed=co.SEED, zenith_deg=zenith
            ),
            root / f"compile-{telescope}.log",
        )
        models += ["--model", f"{index}={model}"]
    ids = range(1, len(args.telescopes) + 1)
    common.command(
        [
            "obdeect", "ray-tracing", "trace-stream", *models,
            "--seed", co.SEED,
            "--threads", "2",
            "--telescopes", ",".join(map(str, ids)),
            "--pointing-zenith-deg", zenith,
            "--pointing-azimuth-deg", azimuth,
            "--telescope-transmission", "full",
            "-i", propagated,
            "-o", traced,
        ],
        root / "trace.log",
    )  # fmt: skip
    camera = root / "camera-map.txt"
    camera.write_text(
        "# telescope_id mirror_class camera_rotation_deg\n"
        + "".join(f"{tel} 1 {rotation}\n" for tel, rotation in zip(ids, rotations))
    )
    common.command(
        cli.obdeect(
            "stream",
            "to-simtel",
            camera_map=camera,
            bypass_optics="1",
            o=iact,
            extra=[traced],
        ),
        root / "to-simtel.log",
    )
    for path in (native, propagated, traced):
        path.unlink()
    return iact, co.bypass_from_log(root / "to-simtel.log")


def analyse(root, args):
    root = Path(root).resolve()
    source = args.input.resolve()
    config = args.config.resolve()
    config_dir = config.parent
    altitude = float(co.cfg_value(config.read_text(), "altitude"))
    number = len(args.telescopes)
    rotations = [
        co.camera_rotation_deg(
            config_dir, (config_dir / f"CTAO-{name}.cfg").read_text()
        )
        for name in args.telescopes
    ]
    zenith, azimuth, header = co.pointing(source, args.zenith, args.azimuth)
    unit = common.write_zero_depth_table(root, co.UNIT_ATMOSPHERE)

    def simulate(input_file, name, bypass, seed=None):
        options = {
            "maximum_telescopes": number,
            "trigger_telescopes": 1,
            "altitude": f"{altitude:g}",
            "telescope_theta": zenith,
            "telescope_phi": azimuth,
            "Bypass_Optics": bypass,
            "atmospheric_transmission": unit,
        }
        if seed is not None:
            options["random_seed"] = seed
        output = common.sim_telarray(
            root,
            input_file,
            name,
            options,
            config=config,
            defines=("-DCTA_NORTH", f"-DNUM_TELESCOPES={number}"),
            extra=["-I" + str(config_dir)],
        )
        return cs.camera_events(output)

    keys, showers, energy, impact = shower_table(source, number)
    reference = flags(simulate(source, "direct", 0), keys, number)
    if args.null_reference:
        events = simulate(source, "direct-null", 0, seed=co.NULL_SEED)
    else:
        iact, bypass = candidate_iact(
            root, source, args, rotations, altitude, zenith, azimuth
        )
        events = simulate(iact, f"bypass{bypass}", bypass)
        iact.unlink()
    candidate = flags(events, keys, number)
    if args.inject_loss:
        rng = np.random.default_rng(1)
        candidate &= rng.random(candidate.shape) >= args.inject_loss
    for name, side in (("reference", reference), ("candidate", candidate)):
        if not side.any():
            raise RuntimeError(f"no telescope trigger in the {name} run")

    ref_flat, cand_flat = reference.ravel(), candidate.ravel()
    cluster_flat = np.repeat(showers, number)
    metrics, details = {}, {}
    p_values = []
    for name, value, edges in (
        ("energy", np.repeat(energy, number), ENERGY_EDGES_GEV),
        ("impact", impact.ravel(), IMPACT_EDGES_M),
    ):
        rows = binned_rows(value, ref_flat, cand_flat, cluster_flat, edges)
        worst = gates.worst_by_verdict(rows, args.margin)
        metrics[f"trigger_prob_diff_{name}_worst"] = worst["value"]
        metrics[f"trigger_prob_diff_{name}_worst_se"] = worst["se"]
        details[f"bins_{name}"] = rows
        p_values += [row["mcnemar_p"] for row in rows]
    ref_mult, cand_mult = reference.sum(axis=1), candidate.sum(axis=1)
    for name, a, b in (
        ("multiplicity_2plus_diff", ref_mult >= 2, cand_mult >= 2),
        ("multiplicity_mean_diff", ref_mult, cand_mult),
    ):
        value, se = gates.clustered_mean_se(b.astype(float) - a.astype(float), showers)
        metrics[name], metrics[f"{name}_se"] = value, se
    metrics["trigger_mcnemar_p_min"] = min(p_values)
    metrics["camera_events_thrown"] = len(keys)
    metrics["telescope_triggers_reference"] = int(reference.sum())
    metrics["telescope_triggers_candidate"] = int(candidate.sum())
    details |= {
        "input": str(source),
        "telescopes": args.telescopes,
        "pointing": {"zenith_deg": zenith, "azimuth_deg": azimuth, "header": header},
        "multiplicity_reference": np.bincount(ref_mult, minlength=number + 1).tolist(),
        "multiplicity_candidate": np.bincount(cand_mult, minlength=number + 1).tolist(),
        "null_reference": args.null_reference,
        "injected_trigger_loss": args.inject_loss,
    }
    return metrics, details


def _add_arguments(parser):
    cli.input_argument(parser)
    parser.add_argument("--config", type=Path, required=True, help="CTAO.cfg")
    parser.add_argument(
        "--telescopes",
        nargs="+",
        required=True,
        help="array elements in the order of the CORSIKA TELESCOPE lines",
    )
    parser.add_argument("--model-version", default="8.0.0")
    parser.add_argument("--zenith", type=float, default=None)
    parser.add_argument("--azimuth", type=float, default=None)
    parser.add_argument("--margin", type=float, default=0.02)
    parser.add_argument("--null-reference", action="store_true")
    parser.add_argument(
        "--inject-loss",
        type=float,
        default=0.0,
        help="injected error: fraction of candidate telescope triggers removed",
    )


def main():
    common.results_main(
        analyse, "LST-SHW-03 array trigger", add_arguments=_add_arguments
    )


if __name__ == "__main__":
    main()
