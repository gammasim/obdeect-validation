"""Camera CPU time per telescope type: obdeect camera run versus sim_telarray, on the same photons.

One telescope of one type (array element, e.g. LSTN-01, MSTN-02, MSTS-02, SSTS-01) gets uniform
LED photons in the camera frame (camera_common.make_photons); the same photons run through
`obdeect camera run` (native program, NSB on) and the camera-only sim_telarray (Bypass_Optics=3,
NSB on), alternating, `--reps` times each. The comparison is CPU time of the two programs
(wait4 rusage), not physics: the camera adapters compare the results. The photon load is
synthetic (events and photons per LED are options), the electronics work is that of the camera.

Metrics: native_cpu_s, simtel_cpu_s (medians), cpu_ratio = native / simtel (below 1: obdeect is
faster), the same per event, and the pixel count.
"""

from __future__ import annotations

import json
import statistics
from pathlib import Path

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import performance_chain as pc
from obdeect_validation.adapters import performance_common as pcm


def native_argv(setup: cc.Setup, model: Path, pst: Path, out: Path) -> list:
    """`obdeect camera run` as in camera_common.run_native, NSB on (native program via run_timed)."""
    return [
        "obdeect",
        "camera",
        "run",
        model,
        pst,
        "--seed",
        setup.seed,
        "--telescope",
        setup.telescope_id,
        "--output",
        out,
        "--zenith-deg",
        f"{setup.zenith_deg:g}",
        "--nsb",
    ]


def main() -> int:
    parser = cc.base_parser(__doc__.splitlines()[0])
    parser.add_argument("--reps", type=int, default=3)
    args = parser.parse_args()
    setup = cc.setup_from_args(args)
    work = Path.cwd() / f"types-{setup.telescope}"
    work.mkdir(parents=True, exist_ok=True)
    model = work / "model.json"
    cc.export_model(setup, model)
    pst, iact, n_pixels = cc.make_photons(
        setup, work, "led", setup.photons, setup.events
    )
    native_out = work / "native.npz"
    sim_dir = work / "sim"
    sim_dir.mkdir(exist_ok=True)
    records = {"native": [], "simtel": []}
    for _ in range(args.reps):
        native_out.unlink(missing_ok=True)
        records["native"].append(
            pc.run_timed(
                native_argv(setup, model, pst, native_out), work / "native.log"
            )
        )
        for stale in (sim_dir / "sim.simtel", sim_dir / "sim.hdata"):
            stale.unlink(missing_ok=True)
        records["simtel"].append(
            pcm.run_timed(
                cc.simtel_argv(setup, iact, sim_dir, 1.0),
                sim_dir / "sim_telarray.log",
                cwd=sim_dir,
            )
        )
    metrics = {"pixels": n_pixels, "events": setup.events}
    for name, runs in records.items():
        metrics[f"{name}_cpu_s"] = statistics.median(r["cpu_s"] for r in runs)
        metrics[f"{name}_cpu_s_min"] = min(r["cpu_s"] for r in runs)
        metrics[f"{name}_cpu_s_max"] = max(r["cpu_s"] for r in runs)
        metrics[f"{name}_cpu_ms_per_event"] = (
            1e3 * metrics[f"{name}_cpu_s"] / setup.events
        )
    metrics["cpu_ratio_native_over_simtel"] = (
        metrics["native_cpu_s"] / metrics["simtel_cpu_s"]
    )
    metrics["host"] = pcm.host_info()
    Path("metrics.json").write_text(json.dumps(metrics, indent=2))
    print(json.dumps(metrics, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
