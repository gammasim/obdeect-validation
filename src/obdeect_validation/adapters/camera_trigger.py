"""Local trigger turn-on vs intensity: native camera vs sim_telarray mode 3 (NSB off).

For each intensity (photons per LED per event, case --intensities) the same photons go to both
simulators. The triggered fraction of each side is compared with the binomial agreement
(camera_common.binomial_z; limit 3 sigma, the plan's trigger-efficiency criterion).

Metrics:
- candidate_pipeline_complete: 1 when every intensity ran on both sides.
- turnon_points: number of intensities.
- turnon_points_outside_3sigma: intensities whose triggered fractions differ by more than 3 sigma
  (expected 0).
- turnon_max_abs_z: largest |z| over the intensities (information).
- turnon_discordant_triggers: input events triggered on one side only (information).
- turnon_unexpected_reference_events: reference triggers without a corresponding input event.

Details hold the triggered counts and fractions of every intensity. Accidental (NSB-only) trigger
rates are not in this adapter (design note, not yet implemented).
"""

from __future__ import annotations

from pathlib import Path

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common

SIGMA = cc.SIGMA


def turnon_point(chain: dict, setup) -> dict:
    """Triggered counts of both sides for one intensity (events of the native stream)."""
    native = cc.read_native(chain["native"])
    native_numbers = [int(n) for n in native["event"]]
    triggered_native = {n for n, t in zip(native_numbers, native["triggered"]) if t}
    sim_numbers = {
        cc.sim_event_number(i)
        for i in cc.telescope_events(
            cc.read_eventio(chain["simtel"]), setup.telescope_id
        )
    }
    input_numbers = set(native_numbers)
    triggered_sim = sim_numbers & input_numbers
    n = len(native_numbers)
    reference_flags = [number in sim_numbers for number in native_numbers]
    candidate_flags = [number in triggered_native for number in native_numbers]
    fraction_diff, fraction_se = cc.paired_fraction_difference(
        reference_flags, candidate_flags
    )
    return {
        "events": n,
        "fraction_diff": fraction_diff,
        "fraction_diff_se": fraction_se,
        "triggered_sim": len(triggered_sim),
        "triggered_native": len(triggered_native),
        "fraction_sim": len(triggered_sim) / n,
        "fraction_native": len(triggered_native) / n,
        "z": cc.binomial_z(len(triggered_sim), n, len(triggered_native), n),
        "only_native": len(triggered_native - triggered_sim),
        "only_sim": len(triggered_sim - triggered_native),
        "unexpected_reference_events": len(sim_numbers - input_numbers),
    }


#: Absolute margin of the trigger efficiency comparison (plan README: 0.02 absolute).
TRIGGER_FRACTION_MARGIN = 0.02


def turnon_metrics(points: list[dict]) -> dict:
    outside = sum(1 for p in points if abs(p["z"]) > SIGMA)
    # Worst intensity: largest |difference| / margin (margin is the same for all points).
    scored = [p for p in points if "fraction_diff" in p]
    worst = max(
        scored,
        key=lambda p: abs(p["fraction_diff"]) / TRIGGER_FRACTION_MARGIN,
        default=None,
    )
    extra = {}
    if worst is not None and "fraction_diff" in worst:
        extra = {
            "trigger_fraction_diff_worst": worst["fraction_diff"],
            "trigger_fraction_diff_worst_se": worst["fraction_diff_se"],
            "trigger_fraction_diff_worst_n": worst["events"],
            "trigger_fraction_diff_worst_photons_per_led": worst.get("photons_per_led"),
        }
    return {
        **extra,
        "turnon_points": len(points),
        "turnon_points_outside_3sigma": outside,
        "turnon_max_abs_z": max((abs(p["z"]) for p in points), default=0.0),
        "turnon_discordant_triggers": sum(
            p["only_native"] + p["only_sim"] for p in points
        ),
        "turnon_unexpected_reference_events": sum(
            p["unexpected_reference_events"] for p in points
        ),
    }


def main(argv=None) -> int:
    parser = cc.base_parser(
        "Trigger turn-on vs intensity, native camera vs sim_telarray mode 3"
    )
    parser.add_argument(
        "--intensities",
        default="4,5,6,7,8",
        help="photons per LED per event, comma separated (the case's turn-on scan)",
    )
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    intensities = [int(value) for value in args.intensities.split(",") if value.strip()]
    root = Path.cwd().resolve()
    metrics = {"candidate_pipeline_complete": 0}
    details = cc.collect_details(
        setup, {"case": "trigger turn-on", "intensities": intensities}
    )
    points = []
    try:
        for photons in intensities:
            # Injection (--inject-scale) changes the candidate photon count, not the photoelectrons:
            # the trigger decision is made by obdeect, so it must see the scaled photon stream.
            chain = cc.run_chain(
                setup,
                root,
                f"turnon-{photons}",
                photons,
                setup.events,
                nsb=False,
                photon_injection=True,
            )
            points.append({"photons_per_led": photons, **turnon_point(chain, setup)})
        metrics.update(turnon_metrics(points))
        metrics["candidate_pipeline_complete"] = 1
        details["points"] = points
    except (
        RuntimeError,
        OSError,
        ValueError,
    ) as error:  # reported in details, never a pass
        details["points"] = points
        cc.write_blocked(root, metrics, details, error)
        return 0
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
