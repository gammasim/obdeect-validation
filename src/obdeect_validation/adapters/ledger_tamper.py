"""Efficiency ledger end to end: tampered and untampered chains through obdeect stream to-simtel and
trace-stream, built with the obdeect.stream Python API.

Each must-reject case must exit with an error (exit status 1 or 2, a message, no traceback) that names the
factor. Each positive control must be accepted. Limits: zero accepted tampered chains, zero rejections
without the factor in the message, zero rejected positive controls, zero crashes or hangs.

Tampered chains (LSTN-01, telescope 1, 20 showers, zenith 20 deg):
  missing_atmosphere   from-corsika -> trace-stream -> to-simtel; no propagation stage, so no
                       atmosphere record (camera frame needs atmosphere applied upstream)
  camera_mirror_pending  camera-frame stream with mirror_reflectivity set back to pending
  ground_mirror_applied  ground stream with mirror_reflectivity already applied (sim_telarray applies it again)
  ground_tt_applied      ground stream with telescope_transmission already applied
  qe_envelope_undeclared ground stream with qe at envelope, no --scaled-factor
  qe_applied             ground stream with qe already applied
  trace_on_applied_mirror  ground stream with mirror_reflectivity applied, traced again
  angular_t0_undeclared  telescope_transmission_constant pending, no --allow-pending
  retrace_camera_frame   camera-frame stream traced again: refused on its applied mirror factor (trace-stream
                         checks the efficiency status before the frame, so the message names mirror_reflectivity)
Writer refusal (backward state): the stream Writer refuses the efficiency status transition
  qe envelope -> pending ("invalid transition from envelope to pending") when the tampered stream is
  written. The case checks that the Writer refuses it with that message, and that to-simtel refuses
  the partial output the failed write leaves behind (no stream_end). It is not a to-simtel factor
  check, so no factor name is required in that message.
Valid transition (writer accepts): qe pending -> envelope in one run record, which to-simtel accepts
  with --scaled-factor qe.
Positive controls: genuine camera chain; qe envelope with --scaled-factor qe; angular with --allow-pending.
"""

import argparse
from pathlib import Path

from obdeect_validation.adapters import atmosphere_chain as atm
from obdeect_validation.adapters import common
from obdeect_validation.adapters import endtoend_common as e2e

LST, VERSION, ZENITH_DEG, AZIMUTH_DEG, SEED = "LSTN-01", "7.0.0", 20, 180, 5
PROPAGATION_SEED = 123
SOURCE_NAME = "endtoend-ledger tamper"


def status_editor(name, state, *, add=False):
    """Edit function for rewrite(): set factor name to state in the efficiency_status records that name it.

    add=True also adds the factor to the first record that does not name it (a run record of a stream
    that never had the factor).
    """

    def edit(record):
        if record["type"] != "efficiency_status":
            return None
        metadata = dict(record["metadata"])
        named = name in str(metadata.get("factors", "")).split(",")
        if not named and not add:
            return None
        return [
            (
                "meta",
                "efficiency_status",
                e2e.with_status_factor(metadata, name, state, SOURCE_NAME),
            )
        ]

    return edit


def sequence_editor(first, second):
    """Keep the run status and add two qe-only records in order: first, then second.

    backward: envelope, then pending (refused by the Writer). forward: pending, then envelope (valid).
    """

    def edit(record):
        if record["type"] != "efficiency_status":
            return None
        metadata = dict(record["metadata"])
        records = [
            {"factors": "qe", "qe.state": state, "qe.source": SOURCE_NAME}
            for state in (first, second)
        ]
        return [("meta", "efficiency_status", metadata)] + [
            ("meta", "efficiency_status", item) for item in records
        ]

    return edit


WRITER_REFUSAL = "invalid transition from envelope to pending"


def write_checked(source, destination, edit):
    """rewrite(); returns the Writer's error text if the Writer refuses the stream, else None."""
    try:
        e2e.rewrite(source, destination, edit)
    except (
        RuntimeError,
        ValueError,
    ) as error:  # Writer refusal: 'malformed stream' (ValueError)
        return str(error)
    return None


def tool_argv_to_simtel(camera_map, stream, output, flags=()):
    """to-simtel; camera_map None for ground-frame streams (telescope 1 is then a ground telescope)."""
    mapping = ["--camera-map", camera_map, "--bypass-optics", "1"] if camera_map else []
    return ["obdeect", "stream", "to-simtel", *mapping, *flags, stream, "-o", output]


def tool_argv_trace(model, stream, output):
    return [
        "obdeect",
        "ray-tracing",
        "trace-stream",
        "--model",
        model,
        "--seed",
        SEED,
        "--telescopes",
        "1",
        "--pointing-zenith-deg",
        ZENITH_DEG,
        "--pointing-azimuth-deg",
        AZIMUTH_DEG,
        "-i",
        stream,
        "-o",
        output,
    ]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        type=Path,
        default=common.VALIDATION / "inputs/gamma-20deg-20-100GeV.iact",
    )
    args = parser.parse_args()
    root = Path.cwd().resolve()
    source = args.input.resolve()
    band = atm.cherenkov_band(
        source.with_suffix(".corsika.log").read_text(errors="replace")
    )
    cut = root / "cut-transmission.dat"
    cut.write_text(
        atm.cut_table(common.TRANSMISSION_TABLE.read_text(), atm.MAX_LAMBDA_NM)
    )
    camera_map = root / "camera-map.txt"
    camera_map.write_text("1 1 0.0\n")
    model = root / "model.json"
    common.command(
        [
            "obdeect",
            "ray-tracing",
            "compile",
            "--simulation-models",
            common.models_root(),
            "--model",
            LST,
            "--version",
            VERSION,
            "--seed",
            1,
            "--zenith-deg",
            ZENITH_DEG,
            "--output",
            model,
        ],
        root / "compile.log",
    )

    stages = {}
    native = root / "native.gst"
    stages["from-corsika"] = e2e.run_stage(
        ["obdeect", "stream", "from-corsika", source],
        log=root / "from-corsika.log",
        output=native,
    )
    prop = root / "prop.gst"
    stages["propagation"] = e2e.run_stage(
        [
            "obdeect",
            "propagation",
            "run",
            "--transmission",
            cut,
            "--pathlen",
            "0",
            "--site-altitude",
            atm.SITE_ALTITUDE_M,
            "--seed",
            123,
            "--mode",
            "weighted",
            "--wavelength-range",
            band[0],
            band[1],
            "-i",
            native,
            "-o",
            prop,
        ],
        log=root / "propagation.log",
    )
    # Streams with the chain's own records and with the tampered records.
    stages["trace-from-prop"] = e2e.run_stage(
        tool_argv_trace(model, prop, root / "lst.gst"), log=root / "trace-lst.log"
    )
    camera = root / "lst.gst"
    stages["trace-angular"] = e2e.run_stage(
        [
            *tool_argv_trace(model, prop, root / "lst-angular.gst"),
            "--telescope-transmission",
            "angular",
        ],
        log=root / "trace-angular.log",
    )
    angular = root / "lst-angular.gst"
    no_atmosphere = root / "nat-lst.gst"
    stages["trace-no-atmosphere"] = e2e.run_stage(
        tool_argv_trace(model, native, no_atmosphere), log=root / "trace-no-atm.log"
    )

    e2e.rewrite(
        camera,
        root / "t-camera-mirror-pending.gst",
        status_editor("mirror_reflectivity", "pending"),
    )
    e2e.rewrite(
        prop,
        root / "t-ground-mirror-applied.gst",
        status_editor("mirror_reflectivity", "applied", add=True),
    )
    e2e.rewrite(
        prop,
        root / "t-ground-tt-applied.gst",
        status_editor("telescope_transmission", "applied", add=True),
    )
    e2e.rewrite(
        prop, root / "t-qe-envelope.gst", status_editor("qe", "envelope", add=True)
    )
    e2e.rewrite(
        prop, root / "t-qe-applied.gst", status_editor("qe", "applied", add=True)
    )
    # Writer refusal: envelope then pending (backward). The partial output stays on disk, without stream_end.
    backward_refusal = write_checked(
        prop, root / "t-backward.gst", sequence_editor("envelope", "pending")
    )
    # Valid transition: pending then envelope (must be written and accepted by to-simtel).
    forward_refusal = write_checked(
        prop, root / "t-forward.gst", sequence_editor("pending", "envelope")
    )
    e2e.rewrite(
        prop,
        root / "t-trace-applied-mirror.gst",
        status_editor("mirror_reflectivity", "applied", add=True),
    )

    # (name, argv, expected factor in the message, must_reject)
    checks = [
        (
            "missing_atmosphere",
            tool_argv_to_simtel(camera_map, no_atmosphere, root / "o.iact"),
            "atmosphere",
            True,
        ),
        (
            "camera_mirror_pending",
            tool_argv_to_simtel(
                camera_map, root / "t-camera-mirror-pending.gst", root / "o.iact"
            ),
            "mirror_reflectivity",
            True,
        ),
        (
            "ground_mirror_applied",
            tool_argv_to_simtel(
                None, root / "t-ground-mirror-applied.gst", root / "o.iact"
            ),
            "mirror_reflectivity",
            True,
        ),
        (
            "ground_tt_applied",
            tool_argv_to_simtel(
                None, root / "t-ground-tt-applied.gst", root / "o.iact"
            ),
            "telescope_transmission",
            True,
        ),
        (
            "qe_envelope_undeclared",
            tool_argv_to_simtel(None, root / "t-qe-envelope.gst", root / "o.iact"),
            "qe",
            True,
        ),
        (
            "qe_applied",
            tool_argv_to_simtel(None, root / "t-qe-applied.gst", root / "o.iact"),
            "qe",
            True,
        ),
        (
            "trace_on_applied_mirror",
            tool_argv_trace(model, root / "t-trace-applied-mirror.gst", root / "o.gst"),
            "mirror_reflectivity",
            True,
        ),
        (
            "angular_t0_undeclared",
            tool_argv_to_simtel(camera_map, angular, root / "o.iact"),
            "telescope_transmission_constant",
            True,
        ),
        (
            "backward_partial_to_simtel",
            tool_argv_to_simtel(None, root / "t-backward.gst", root / "o.iact"),
            None,
            True,
        ),
        (
            "retrace_camera_frame",
            tool_argv_trace(model, camera, root / "o.gst"),
            "mirror_reflectivity",
            True,
        ),
        (
            "control_forward_pending_envelope",
            tool_argv_to_simtel(
                None,
                root / "t-forward.gst",
                root / "o.iact",
                flags=("--scaled-factor", "qe"),
            ),
            None,
            False,
        ),
        (
            "control_camera_chain",
            tool_argv_to_simtel(camera_map, camera, root / "o.iact"),
            None,
            False,
        ),
        (
            "control_qe_scaled",
            tool_argv_to_simtel(
                None,
                root / "t-qe-envelope.gst",
                root / "o.iact",
                flags=("--scaled-factor", "qe"),
            ),
            None,
            False,
        ),
        (
            "control_angular_allow_pending",
            tool_argv_to_simtel(
                camera_map,
                angular,
                root / "o.iact",
                flags=("--allow-pending", "telescope_transmission_constant"),
            ),
            None,
            False,
        ),
    ]
    metrics, details = (
        {},
        {
            "stage_verdicts": {n: e2e.describe(s) for n, s in stages.items()},
            "checks": {},
        },
    )
    metrics["setup_stage_failures"] = sum(
        e2e.classify(s) != "ok" for s in stages.values()
    )
    # Writer checks: the backward step is refused with the transition message; the valid step is written.
    details["writer"] = {
        "backward_partial_output_exists": (root / "t-backward.gst").exists(),
        "backward_refusal": backward_refusal,
        "forward_refusal": forward_refusal,
        "expected_refusal_text": WRITER_REFUSAL,
    }
    metrics["writer_backward_not_refused_with_transition"] = int(
        backward_refusal is None or WRITER_REFUSAL not in backward_refusal
    )
    metrics["writer_forward_refused"] = int(forward_refusal is not None)
    crashes = 0
    for name, argv, factor, must_reject in checks:
        stage = e2e.run_stage(argv, log=root / f"{name}.log", timeout=120)
        verdict = e2e.classify(stage)
        details["checks"][name] = {"verdict": verdict, "message": e2e.describe(stage)}
        if verdict in ("crash", "hang"):
            crashes += 1
        if must_reject:
            metrics[f"{name}_accepted"] = int(verdict == "ok")
            if factor is not None:
                metrics[f"{name}_no_factor_in_message"] = int(
                    verdict != "ok" and factor not in stage.stderr
                )
        else:
            metrics[f"{name}_rejected"] = int(verdict != "ok")
    metrics["crash_or_hang_total"] = crashes
    common.write_results(metrics, details, root)
    e2e.summary_figure(
        root / "summary.png", metrics, "efficiency ledger (tampered chains)"
    )


if __name__ == "__main__":
    main()
