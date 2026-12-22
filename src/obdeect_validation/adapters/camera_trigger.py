"""Local trigger turn-on vs intensity: native camera vs sim_telarray mode 3 (NSB off).

For each intensity (photons per LED per event, case --intensities) the same photons go to both
simulators. The triggered fraction of each side is compared event by event (paired: the same input
events), so the equivalence uses the paired cluster standard error of the fraction difference.

Metrics:
- trigger_fraction_diff_worst (+ _se): fraction difference (native - sim_telarray) of the intensity with
  the worst equivalence verdict (gates.worst_by_verdict) at the margin given by --fraction-margin.
- trigger_fraction_events_required: events per intensity for power at every point (record only).
- turnon_unexpected_reference_events: reference triggers without a corresponding input event (exact).

Details hold the triggered counts and fractions of every intensity. Accidental (NSB-only) trigger
rates are not in this adapter (design note, not yet implemented).
"""

from __future__ import annotations

import math
from pathlib import Path

from obdeect_validation import gates
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common


def turnon_point(chain: dict, setup) -> dict:
    """Triggered counts of both sides for one intensity (events of the native stream)."""
    native = cc.read_camera_npz(chain["native"])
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
    fraction_diff, fraction_se = gates.paired_flag_difference(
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
        "unexpected_reference_events": len(sim_numbers - input_numbers),
    }


def turnon_metrics(points: list[dict], margin: float) -> dict:
    """Worst-point fraction difference at the case margin and the unexpected reference triggers."""
    rows = [
        {"value": p["fraction_diff"], "se": p["fraction_diff_se"], **p}
        for p in points
        if "fraction_diff" in p
    ]
    extra = {}
    if rows:
        worst = gates.worst_by_verdict(rows, margin)
        extra = {
            "trigger_fraction_diff_worst": worst["value"],
            "trigger_fraction_diff_worst_se": worst["se"],
        }
        sigmas = [
            p["fraction_diff_se"] * math.sqrt(p["events"])
            for p in points
            if "fraction_diff" in p and math.isfinite(p["fraction_diff_se"])
        ]
        if sigmas:
            extra["trigger_fraction_events_required"] = gates.required_events(
                max(sigmas), margin
            )
    return {
        **extra,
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
    parser.add_argument(
        "--fraction-margin",
        type=float,
        required=True,
        help="equivalence margin of the triggered-fraction difference (case gate)",
    )
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    intensities = [int(value) for value in args.intensities.split(",") if value.strip()]
    root = Path.cwd().resolve()
    details = cc.collect_details(
        setup, {"case": "trigger turn-on", "intensities": intensities}
    )
    points = []
    for photons in intensities:
        # Injection (--inject-scale) changes the candidate photon count, not the photoelectrons:
        # the trigger decision is made by obdeect, so it must see the scaled photon stream.
        # An incomplete run raises: the command fails and the case is an ERROR, never a pass.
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
    metrics = turnon_metrics(points, args.fraction_margin)
    if metrics["turnon_unexpected_reference_events"]:
        # A sim_telarray trigger without an input event is an event-number mismatch of the run.
        raise RuntimeError(
            f"{metrics['turnon_unexpected_reference_events']} sim_telarray triggers have no "
            "input event (event numbering broken)"
        )
    details["points"] = points
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
