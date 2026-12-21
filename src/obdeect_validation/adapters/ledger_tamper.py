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
  backward_state         qe envelope then pending in a second run record (state moves backwards)
  retrace_camera_frame   camera-frame stream traced again (frame rejected)
Positive controls: genuine camera chain; qe envelope with --scaled-factor qe; angular with --allow-pending.
"""

from obdeect_validation.adapters import common
from obdeect_validation.adapters import endtoend_common as e2e
from obdeect_validation.adapters import obdeect_cli as cli

ZENITH_DEG, AZIMUTH_DEG, SEED = 20, 180, 5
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


def backward_editor():
    """Keep the run status and add a qe-only envelope record (valid; see write_backward)."""

    def edit(record):
        if record["type"] != "efficiency_status":
            return None
        metadata = dict(record["metadata"])
        envelope = {"factors": "qe", "qe.state": "envelope", "qe.source": SOURCE_NAME}
        return [
            ("meta", "efficiency_status", metadata),
            ("meta", "efficiency_status", envelope),
        ]

    return edit


def write_backward(source, destination):
    """The backward-state stream: qe envelope, then qe pending (a backward step).

    The obdeect Writer refuses to write an invalid status transition, so the stream is written up
    to the envelope record by the Writer and the pending record is spliced in as raw bytes after
    it (the tampering under test).
    """
    from obdeect_validation.adapters import robustness_rejections as raw

    valid = destination.with_name(destination.name + ".valid")
    e2e.rewrite(source, valid, backward_editor())
    records = raw.split_records(valid.read_bytes())
    status = raw.RECORD_TYPE["efficiency_status"]
    last = max(i for i, (kind, _) in enumerate(records) if kind == status)
    pending = {"factors": "qe", "qe.state": "pending", "qe.source": SOURCE_NAME}
    spliced = raw.raw_record(status, raw.encode_metadata(pending))
    data = [bytes(r) for _, r in records]
    data.insert(last + 1, spliced)
    destination.write_bytes(b"".join(data))
    valid.unlink()
    return destination


def tool_argv_to_simtel(camera_map, stream, output, flags=()):
    """to-simtel; camera_map None for ground-frame streams (telescope 1 is then a ground telescope)."""
    # Camera-frame streams (a camera map is given) need the sim_telarray Bypass_Optics mode.
    bypass = "1" if camera_map is not None else None
    return cli.obdeect(
        "stream",
        "to-simtel",
        camera_map=camera_map,
        bypass_optics=bypass,
        extra=[*flags, stream, "-o", output],
    )


def tool_argv_trace(model, stream, output, extra=()):
    return cli.trace_stream(
        model,
        stream,
        output,
        seed=SEED,
        telescopes="1",
        pointing_zenith_deg=ZENITH_DEG,
        pointing_azimuth_deg=AZIMUTH_DEG,
        extra=extra,
    )


def analyse(root, args):
    source = args.input.resolve()
    chain = cli.prepare_chain(root, source, zenith_deg=ZENITH_DEG)
    camera_map, model = chain.camera_map, chain.model

    stages = {}
    native = root / "native.gst"
    stages["from-corsika"] = e2e.run_stage(
        cli.from_corsika(source),
        log=root / "from-corsika.log",
        output=native,
    )
    prop = root / "prop.gst"
    stages["propagation"] = e2e.run_stage(
        cli.weighted_propagation(
            chain.cut, chain.band, native, prop, seed=PROPAGATION_SEED
        ),
        log=root / "propagation.log",
    )
    # Streams with the chain's own records and with the tampered records.
    stages["trace-from-prop"] = e2e.run_stage(
        tool_argv_trace(model, prop, root / "lst.gst"), log=root / "trace-lst.log"
    )
    camera = root / "lst.gst"
    stages["trace-angular"] = e2e.run_stage(
        tool_argv_trace(
            model,
            prop,
            root / "lst-angular.gst",
            extra=["--telescope-transmission", "angular"],
        ),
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
    write_backward(prop, root / "t-backward.gst")
    e2e.rewrite(
        prop,
        root / "t-trace-applied-mirror.gst",
        status_editor("mirror_reflectivity", "applied", add=True),
    )

    # Writer checks: the Writer must refuse a backward status transition (envelope, then pending)
    # and accept the forward one (pending, then envelope). The partial stream written before the
    # backward record (envelope only, no scaled factor) must be refused by to-simtel.
    writer_backward = root / "w-backward.gst"
    backward_refusal = write_checked(
        prop, writer_backward, sequence_editor("envelope", "pending")
    )
    writer_forward = root / "w-forward.gst"
    forward_refusal = write_checked(
        prop, writer_forward, sequence_editor("pending", "envelope")
    )
    partial = root / "partial-backward.gst"
    e2e.rewrite(prop, partial, backward_editor())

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
            "backward_state",
            tool_argv_to_simtel(None, root / "t-backward.gst", root / "o.iact"),
            "qe",
            True,
        ),
        (
            "retrace_camera_frame",
            tool_argv_trace(model, camera, root / "o.gst"),
            # Either reason proves the stream was traced already: the run's efficiency status
            # (read first) has the optics factors applied, or the telescope frame is the camera.
            ("frame", "already applied"),
            True,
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
            "control_forward_pending_envelope",
            tool_argv_to_simtel(
                None,
                writer_forward,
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
    failed_setup = [name for name, s in stages.items() if e2e.classify(s) != "ok"]
    if failed_setup:
        raise RuntimeError(f"setup stages failed: {', '.join(failed_setup)}")
    crashes = 0
    # Totals (the case gates): tampered chains accepted or rejected without naming the factor,
    # positive controls rejected, crashes or hangs.
    tampered_bad = 0
    control_rejected = 0
    for name, argv, factor, must_reject in checks:
        stage = e2e.run_stage(argv, log=root / f"{name}.log", timeout=120)
        verdict = e2e.classify(stage)
        details["checks"][name] = {"verdict": verdict, "message": e2e.describe(stage)}
        if verdict in ("crash", "hang"):
            crashes += 1
        if must_reject:
            reasons = factor if isinstance(factor, tuple) else (factor,)
            tampered_bad += int(verdict == "ok") + int(
                verdict != "ok"
                and not any(reason in stage.stderr for reason in reasons)
            )
        else:
            control_rejected += int(verdict != "ok")
    writer_backward_unrefused = int(
        backward_refusal is None or WRITER_REFUSAL not in backward_refusal
    )
    control_rejected += int(forward_refusal is not None)
    details["writer"] = {
        "backward_refusal": backward_refusal,
        "forward_refusal": forward_refusal,
    }
    partial_stage = e2e.run_stage(
        tool_argv_to_simtel(None, partial, root / "o.iact"),
        log=root / "partial-backward.log",
        timeout=120,
    )
    tampered_bad += int(e2e.classify(partial_stage) == "ok") + writer_backward_unrefused
    metrics = {
        "tampered_not_detected_total": tampered_bad,
        "control_rejected_total": control_rejected,
        "crash_or_hang_total": crashes,
    }
    e2e.summary_figure(
        root / "summary.png", metrics, "efficiency ledger (tampered chains)"
    )
    return metrics, details


def main():
    common.results_main(
        analyse, __doc__.split("\n")[0], add_arguments=cli.input_argument
    )


if __name__ == "__main__":
    main()
