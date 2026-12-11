"""Shower and stereo case: LSTS subsystem (4 telescopes, South, 40 deg), native camera vs sim_telarray mode 3.

Chain on one CORSIKA IACT file: obdeect stream from-corsika -> propagation (South atmosphere) ->
ray-tracing compile and trace-stream (LSTS-01..04) -> stream to-simtel --bypass-optics 3 ->
sim_telarray Bypass_Optics=3 (camera only, the same photons, sim config of the subsystem) and
obdeect camera run (native model, --array-config, --eventio, --nsb). Both EventIO outputs are read
with obdeect.camera.eventio.read. Reference = sim_telarray, candidate = native.

The metric functions at the end take arrays only and are unit-tested in tests/test_camera_shower.py.

Limits (the camera validation plan; none set to make a run pass):
- trigger efficiency per telescope: binomial difference within 3 sigma (camera_common.binomial_z).
- shower trigger (any telescope), paired over the same showers: exact McNemar test of the
  discordant showers, p < 2 (1 - Phi(3)) judged as the 3 sigma limits. The number of discordant
  showers is not a test (independent random numbers).
- photoelectron bias: sum(native) / sum(sim) - 1 over telescope events, se = max(cluster-robust SE,
  photon-count SE), |bias| <= max(1 %, 3 se). Cluster-limited metrics are judged only with at least
  MIN_CLUSTERS showers; below that they are information (details), see science-tests.md.
- per-pixel photoelectron reduced chi2 (chain_showers definition: mean of (n-s)^2/(n+s) over pixels
  with n+s > 0, averaged over telescope events) <= 2.
- image size from ADC: sum over signal pixels (pe >= 1 on either side) of the pedestal-subtracted
  window charge; bias limit as the pe bias.
- local trigger time: mean (native - sim) over telescope pairs, |mean| <= max(0.05 ns, 3 se).
- central time: mean over the telescopes triggered on both sides, same limit.

Metrics (judged ones are counts of failed checks, expected 0):
- candidate_pipeline_complete (1 when the chain ran and both outputs were read).
- shower_trigger_mcnemar_exceeded: exact McNemar p of the shower trigger below the 3 sigma tail.
- trigger_efficiency_outside_3sigma: telescopes with |z| > 3.
- pe_chi2_limit_exceeded (per-pixel, not cluster-limited: judged at any size).
- pe_bias_limit_exceeded, image_size_limit_exceeded, local_time_limit_exceeded,
  central_time_limit_exceeded: judged only with >= MIN_CLUSTERS showers (not in metrics otherwise).
Information (not judged): multiplicity histograms, readout-mask agreement, accepted fractions.
"""

from __future__ import annotations

import argparse
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common

SIGMA = cc.SIGMA
PE_BIAS_FLOOR = cc.PE_BIAS_FLOOR
TIME_BIAS_FLOOR_NS = cc.TIME_BIAS_FLOOR_NS
PE_CHI2_LIMIT = 2.0
SIGNAL_PE = 1.0
TELESCOPES = (1, 2, 3, 4)
#: Cluster-robust limits need at least this many showers (K - 1 degrees of freedom in the SE).
MIN_CLUSTERS = 10
#: Two-sided 3 sigma tail: the McNemar p-value limit (0.0027), as the binomial limits.
MCNEMAR_P_LIMIT = math.erfc(SIGMA / math.sqrt(2.0))
#: sim_telarray FADC sample interval of the LSTS model (electronics.sampling_rate 1.024 GHz), as in the
#: 3000-shower comparison (header relative_trigger_time + start_readout x sample = local trigger).
SAMPLE_NS = 1.0 / 1.024


# --------------------------------------------------------------------------------------------
# Metric functions (arrays only; unit-tested)
# --------------------------------------------------------------------------------------------


def multiplicity_histogram(triggered) -> dict[int, int]:
    """Showers by the number of triggered telescopes; triggered is (showers, telescopes) bool."""
    counts = np.asarray(triggered, dtype=bool).sum(axis=1)
    return {int(k): int(v) for k, v in sorted(Counter(counts.tolist()).items())}


def readout_mask_agreement(native, sim) -> dict:
    """Event-by-event readout masks (showers, telescopes): identical showers and discordant entries."""
    a = np.asarray(native, dtype=bool)
    b = np.asarray(sim, dtype=bool)
    if a.shape != b.shape:
        raise ValueError("readout masks must have the same shape")
    return {
        "showers": int(a.shape[0]),
        "identical_showers": int(np.all(a == b, axis=1).sum()),
        "identical_fraction": float(np.mean(np.all(a == b, axis=1))),
        "native_only": int(np.sum(a & ~b)),
        "sim_only": int(np.sum(~a & b)),
    }


def trigger_z(native, sim, showers: int) -> list[float]:
    """Per-telescope binomial z of the triggered counts (native vs sim) over showers."""
    a = np.asarray(native, dtype=bool)
    b = np.asarray(sim, dtype=bool)
    return [
        cc.binomial_z(int(b[:, k].sum()), showers, int(a[:, k].sum()), showers)
        for k in range(a.shape[1])
    ]


def pe_chi2_per_event(native_pe, sim_pe) -> float:
    """Mean over telescope events of the mean per-pixel (n-s)^2/(n+s), pixels with n+s > 0.

    native_pe, sim_pe: (events, pixels) photoelectron counts of the paired telescope events.
    """
    n = np.asarray(native_pe, dtype=float)
    s = np.asarray(sim_pe, dtype=float)
    values = []
    for a, b in zip(n, s):
        mask = (a + b) > 0
        if mask.any():
            values.append(
                float(np.mean((a[mask] - b[mask]) ** 2 / (a[mask] + b[mask])))
            )
    if not values:
        raise ValueError("no pixel with photoelectrons on either side")
    return float(np.mean(values))


def mean_pe_image_agreement(native_pe, sim_pe) -> dict:
    """Compare normalized mean images on the union of illuminated pixels."""
    native = np.asarray(native_pe, dtype=float).sum(axis=0)
    sim = np.asarray(sim_pe, dtype=float).sum(axis=0)
    lit = (native + sim) > 0
    a, b = native[lit], sim[lit]
    total_a, total_b = a.sum(), b.sum()
    variation = (
        float(0.5 * np.abs(a / total_a - b / total_b).sum())
        if total_a > 0 and total_b > 0
        else None
    )
    pearson = (
        float(np.corrcoef(a, b)[0, 1])
        if a.size > 1 and np.ptp(a) > 0 and np.ptp(b) > 0
        else None
    )
    return {
        "total_variation": variation,
        "pearson": pearson,
        "lit_pixels": int(lit.sum()),
    }


def signal_mask(native_pe, sim_pe, threshold: float = SIGNAL_PE) -> np.ndarray:
    """Signal pixels of a telescope event: at least threshold pe on either side."""
    return (np.asarray(native_pe, float) >= threshold) | (
        np.asarray(sim_pe, float) >= threshold
    )


def image_size(charge, mask) -> float:
    """Pedestal-subtracted window charge summed over the signal pixels (ADC)."""
    return float(np.asarray(charge, dtype=float)[np.asarray(mask, dtype=bool)].sum())


def time_difference_stats(native_times, sim_times, clusters) -> dict:
    """Mean (native - sim) of paired times over clusters (showers), cluster SE, and the limit flag."""
    diff = np.asarray(native_times, float) - np.asarray(sim_times, float)
    clusters = np.asarray(clusters)
    _, inv = np.unique(clusters, return_inverse=True)
    means = np.bincount(inv, weights=diff) / np.bincount(inv)
    k = len(means)
    se = float(np.std(means, ddof=1) / math.sqrt(k)) if k > 1 else float("nan")
    mean = float(diff.mean())
    return {
        "mean_ns": mean,
        "se_ns": se,
        "pairs": int(diff.size),
        "clusters": int(k),
        "exceeded": int(abs(mean) > max(TIME_BIAS_FLOOR_NS, SIGMA * se))
        if k > 1
        else 1,
    }


def mcnemar_exact_p(native_only: int, sim_only: int) -> float:
    """Two-sided exact McNemar p-value: discordant pairs split 1/2 : 1/2 under equal trigger rates."""
    n = native_only + sim_only
    if n == 0:
        return 1.0
    k = min(native_only, sim_only)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / 2.0**n
    return min(1.0, 2.0 * tail)


def shower_trigger_mcnemar(native_any, sim_any) -> dict:
    """Paired shower trigger (any telescope) of the same showers, native vs sim.

    b = native only, c = sim only. Equal expected trigger numbers (sum of P_native = sum of P_sim)
    means b ~ Binomial(b + c, 1/2) (exact McNemar). Judged like the 3 sigma binomial limits:
    exceeded when p < MCNEMAR_P_LIMIT. The count of discordant showers (b + c) is not a test:
    the two sides draw independent random numbers, so it is nonzero even for equal rates.
    """
    a = np.asarray(native_any, dtype=bool)
    s = np.asarray(sim_any, dtype=bool)
    native_only = int(np.sum(a & ~s))
    sim_only = int(np.sum(~a & s))
    p = mcnemar_exact_p(native_only, sim_only)
    return {
        "showers": int(a.size),
        "native_only": native_only,
        "sim_only": sim_only,
        "p_value": p,
        "exceeded": int(p < MCNEMAR_P_LIMIT),
    }


def photon_count_se(native_counts, sim_counts) -> float:
    """SE of sum(native)/sum(sim) - 1 from the photoelectron counts alone.

    The two sides detect the same photons with independent random draws, so var(N - S) ~ sum(N + S)
    (Poisson counts). Binomial thinning gives (1 - p) times this, so it is conservative. The cluster SE
    has K - 1 degrees of freedom and is not reliable at few showers; this is its floor.
    """
    n = np.asarray(native_counts, dtype=float)
    s = np.asarray(sim_counts, dtype=float)
    if s.sum() <= 0:
        raise ValueError("a ratio needs a positive reference")
    return float(math.sqrt(np.sum(n + s)) / s.sum())


def _cluster_sums(values, clusters) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    _, inv = np.unique(np.asarray(clusters), return_inverse=True)
    return np.bincount(inv, weights=values)


def ratio_limit(native, sim, clusters, native_counts, sim_counts) -> dict:
    """Relative bias sum(native)/sum(sim) - 1; se = max(cluster-robust SE, photon-count SE).

    native/sim: values per telescope event; native_counts/sim_counts: the photoelectron counts behind
    them (for the pe bias the same arrays). exceeded when |bias| > max(1 %, 3 se).
    """
    n_c = _cluster_sums(native, clusters)
    s_c = _cluster_sums(sim, clusters)
    bias, se_cluster = cc.clustered_ratio_bias(n_c, s_c)
    se_photon = photon_count_se(
        _cluster_sums(native_counts, clusters), _cluster_sums(sim_counts, clusters)
    )
    se = max(se_cluster, se_photon)
    return {
        "bias": bias,
        "se": se,
        "se_cluster": se_cluster,
        "se_photon": se_photon,
        "clusters": len(n_c),
        "exceeded": cc.limit_exceeded(bias, se, PE_BIAS_FLOOR),
    }


def pe_bias_exceeded(native_sum, sim_sum, clusters) -> dict:
    """Photoelectron bias of the telescope events (clusters = showers); see ratio_limit."""
    return ratio_limit(native_sum, sim_sum, clusters, native_sum, sim_sum)


#: Cluster-limited metrics: (judged name, stats key). Judged only with MIN_CLUSTERS clusters.
CLUSTER_LIMITED = (
    ("pe_bias_limit_exceeded", "pe_bias"),
    ("image_size_limit_exceeded", "image_size"),
    ("local_time_limit_exceeded", "local_time"),
    ("central_time_limit_exceeded", "central_time"),
)


def summarize_metrics(stats: dict) -> dict:
    """Judged counts (expected 0) from the stats dictionary of a shower comparison.

    Cluster-limited metrics appear only with at least MIN_CLUSTERS showers; at smaller sizes they stay
    in the stats (details) as information and are not judged.
    """
    metrics = {
        "candidate_pipeline_complete": 1,
        "showers": stats["showers"],
        "shower_trigger_mcnemar_exceeded": int(stats["shower_trigger"]["exceeded"]),
        "trigger_efficiency_outside_3sigma": int(
            sum(abs(z) > SIGMA for z in stats["trigger_z"])
        ),
        "pe_chi2_limit_exceeded": int(stats["pe_chi2"] > PE_CHI2_LIMIT),
    }
    # Gate quantities (signed native/sim - 1 and local time difference [ns]); se as the adapter computes.
    pe = stats.get("pe_bias", {})
    if "bias" in pe:
        metrics["pe_bias"] = float(pe["bias"])
        metrics["pe_bias_se"] = float(pe["se"])
        metrics["pe_bias_n"] = int(pe["clusters"])
    local = stats.get("local_time", {})
    if "mean_ns" in local and int(local.get("clusters", 0)) >= 2:
        metrics["local_time_diff_ns"] = float(local["mean_ns"])
        metrics["local_time_diff_ns_se"] = float(local["se_ns"])
        metrics["local_time_diff_ns_n"] = int(local["clusters"])
    if "worker_invariance" in stats:
        comparison = stats["worker_invariance"]
        metrics["worker_output_mismatch"] = int(
            bool(comparison["different_npz_fields"])
            or not comparison["eventio_identical"]
        )
    for name, key in CLUSTER_LIMITED:
        if int(stats[key].get("clusters", 0)) >= MIN_CLUSTERS:
            metrics[name] = int(stats[key]["exceeded"])
    return metrics


# --------------------------------------------------------------------------------------------
# Pipeline
# --------------------------------------------------------------------------------------------


def absolute_path(value: str) -> Path:
    """Resolve against the current directory: sim_telarray runs in another directory."""
    return Path(value).resolve()


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="LSTS shower and stereo comparison: native camera vs sim_telarray mode 3"
    )
    parser.add_argument("--corsika", type=Path, required=True, help="CORSIKA IACT file")
    parser.add_argument(
        "--corsika-sha256", default=None, help="expected sha256 of --corsika"
    )
    parser.add_argument("--models-root", type=Path, default=None)
    parser.add_argument(
        "--sim-config",
        type=absolute_path,
        required=True,
        help="CTAO-South-subsystem_lsts.cfg (sim_telarray, with array_triggers.dat in its directory)",
    )
    parser.add_argument("--candidate-binary", required=True)
    parser.add_argument("--zenith-deg", type=float, default=40.0)
    parser.add_argument("--azimuth-deg", type=float, default=180.0)
    parser.add_argument("--seed", type=int, default=1745)
    parser.add_argument("--focal-length", type=float, default=28.0)
    parser.add_argument("--site-altitude", type=float, default=2147.0)
    parser.add_argument(
        "--array-config",
        type=Path,
        required=True,
        help="array trigger JSON of the native run (the same multiplicity as the sim config)",
    )
    parser.add_argument("--camera-rotation-deg", type=float, default=10.893)
    parser.add_argument(
        "--camera-model",
        type=Path,
        default=None,
        help="native camera model JSON (default: exported from --models-root)",
    )
    parser.add_argument(
        "--check-workers",
        type=int,
        help="repeat the native run with this many workers and compare both outputs exactly",
    )
    parser.add_argument(
        "--null-reference",
        action="store_true",
        help="null test (not implemented here: the candidate is the native npz; the run is blocked)",
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="injected error: native detected photoelectrons x scale (analysis level)",
    )
    args = parser.parse_args(argv)
    if args.check_workers is not None and args.check_workers < 2:
        parser.error("--check-workers must be at least 2")
    return args


def verify_input(path: Path, expected: str | None) -> str:
    if not path.is_file():
        raise RuntimeError(f"CORSIKA input not found: {path}")
    digest = common.sha256(path)
    if expected and digest != expected:
        raise RuntimeError(
            f"CORSIKA input sha256 {digest} differs from the declared {expected}"
        )
    return digest


def generated_input_provenance(path: Path, digest: str) -> dict | None:
    """Retain generated-input provenance with the compact comparison report."""
    provenance = path.parent / "provenance.json"
    if not provenance.is_file():
        return None
    data = json.loads(provenance.read_text(encoding="utf-8"))
    if data.get("shower_sha256") != digest:
        raise ValueError("generated shower sha256 does not match provenance")
    return data


def prepare_corsika(path: Path, work: Path) -> Path:
    """IACT file for obdeect stream from-corsika; a .zst input is decompressed into work."""
    if path.suffix != ".zst":
        return path
    work.mkdir(parents=True, exist_ok=True)
    out = work / path.with_suffix("").name
    common.command(["zstd", "-d", "-f", "-q", path, "-o", out], work / "zstd.log")
    return out


def main(argv=None) -> int:
    args = parse_args(argv)
    root = Path.cwd().resolve()
    metrics = {"candidate_pipeline_complete": 0}
    details = {"case": "shower stereo LSTS subsystem", "corsika": str(args.corsika)}
    try:
        details["corsika_sha256"] = verify_input(args.corsika, args.corsika_sha256)
        provenance = generated_input_provenance(args.corsika, details["corsika_sha256"])
        if provenance is not None:
            details["generated_input_provenance"] = provenance
        stats = run_chain(args, root, details)
        metrics = summarize_metrics(stats)
        details["stats"] = stats
    except (
        RuntimeError,
        OSError,
        ValueError,
    ) as error:  # reported in details, never a pass
        cc.write_blocked(root, metrics, details, error)
        return 0
    common.write_results(metrics, details, root)
    return 0


def run_chain(args, root: Path, details: dict) -> dict:
    """CORSIKA -> stream -> propagation -> ray tracing -> to-simtel -> sim_telarray mode 3; native camera.

    Both sides are read with obdeect's EventIO reader; the comparison is the pure metric code above.
    """
    if args.null_reference:
        # The candidate here is the native npz with its EventIO (not a sim_telarray run), so a second
        # sim_telarray seed cannot take its place without a converter (see camera_common.simtel_as_native,
        # which covers the single-telescope camera chain only).
        raise RuntimeError(
            "null test not implemented for camera_shower: the candidate side is the native npz "
            "and EventIO layout; a second sim_telarray seed needs a converter for it"
        )
    work = root
    models = args.models_root or common.models_root()
    corsika = prepare_corsika(args.corsika, work / "corsika")
    cfg_dir = args.sim_config.parent
    atmosphere = work / "atmosphere-below-1000nm.dat"
    # propagation reads integer wavelengths below 1000 nm only (as the native chain of the comparison)
    rows = (
        (cfg_dir / "atmospheric_transmission-1.0.0-OBS-South.dat")
        .read_text(encoding="utf-8")
        .splitlines()
    )
    keep = [
        line
        for line in rows
        if line.startswith("#") or (line.split() and float(line.split()[0]) < 1000)
    ]
    work.mkdir(parents=True, exist_ok=True)
    atmosphere.write_text("\n".join(keep) + "\n", encoding="utf-8")
    telescopes = [f"LSTS-0{k}" for k in TELESCOPES]
    details["chain"] = (
        "from-corsika, propagation (thinned), ray-tracing compile, trace-stream, to-simtel --bypass-optics 3, sim_telarray Bypass_Optics=3, obdeect camera run"
    )
    common.command(
        ["obdeect", "stream", "from-corsika", corsika],
        work / "from-corsika.log",
        stdout_file=work / "showers.gst",
    )
    common.command(
        [
            "obdeect",
            "propagation",
            "run",
            "--transmission",
            atmosphere,
            "--site-altitude",
            args.site_altitude,
            "--pathlen",
            "28",
            "--seed",
            "123",
            "--mode",
            "thinned",
            "-i",
            work / "showers.gst",
            "-o",
            work / "prop.gst",
        ],
        work / "propagation.log",
    )
    models_argv = []
    for k, name in zip(TELESCOPES, telescopes):
        out = work / f"{name}.model"
        common.command(
            [
                "obdeect",
                "ray-tracing",
                "compile",
                "--simulation-models",
                models,
                "--model",
                name,
                "--version",
                "7.0.0",
                "--seed",
                args.seed,
                "--zenith-deg",
                args.zenith_deg,
                "--output",
                out,
            ],
            work / f"compile-{k}.log",
        )
        models_argv += ["--model", f"{k}={out}"]
    common.command(
        [
            "obdeect",
            "ray-tracing",
            "trace-stream",
            *models_argv,
            "--seed",
            args.seed,
            "--threads",
            2,
            "--telescopes",
            ",".join(str(k) for k in TELESCOPES),
            "--pointing-zenith-deg",
            args.zenith_deg,
            "--pointing-azimuth-deg",
            args.azimuth_deg,
            "--telescope-transmission",
            "full",
            "-i",
            work / "prop.gst",
            "-o",
            work / "traced.gst",
        ],
        work / "trace.log",
    )
    camera_map = work / "camera-map.txt"
    camera_map.write_text(
        "# telescope_id mirror_class camera_rotation_deg\n"
        + "".join(f"{k} 1 {args.camera_rotation_deg:g}\n" for k in TELESCOPES),
        encoding="utf-8",
    )
    iact = work / "photons.iact"
    common.command(
        [
            "obdeect",
            "stream",
            "to-simtel",
            "--camera-map",
            camera_map,
            "--bypass-optics",
            "3",
            "-o",
            iact,
            work / "traced.gst",
        ],
        work / "to-simtel.log",
    )
    # native: camera model of LSTS-01 (the four LSTS models differ only in name and provenance)
    if args.camera_model:
        # a camera model JSON already exported and checked (the same LSTS model for the four telescopes)
        native_camera = args.camera_model
        details["camera_model_sha256"] = common.sha256(native_camera)
    else:
        native_camera = work / "native-camera-model.json"
        model_out = cc.export_model(
            cc.Setup(
                telescope="LSTS-01",
                model_version="7.0.0",
                site="South",
                config=args.sim_config,
                telescope_id=1,
                focal_length_m=args.focal_length,
                events=0,
                photons=0,
                pulse_mean_ns=30.0,
                leds_fraction=0.0,
                seed=args.seed,
                zenith_deg=args.zenith_deg,
                pedestal_samples=slice(0, 7),
                window=slice(0, 40),
                models_root=models,
                candidate_binary=args.candidate_binary,
            ),
            native_camera,
        )
        details["native_model_sha256"] = model_out["sha256"]
        details["native_model_missing_parameters"] = model_out["missing_parameters"]
    native_npz, native_eventio = run_native(args, work, native_camera)
    simtel = run_simtel_mode3(args, iact, work / "sim")
    stats = compare_outputs(
        native_npz,
        native_eventio,
        simtel,
        details,
        inject_scale=args.inject_scale,
    )
    if args.check_workers is not None:
        parallel_npz, parallel_eventio = run_native(
            args, work, native_camera, workers=args.check_workers
        )
        stats["worker_invariance"] = {
            "workers": args.check_workers,
            "different_npz_fields": different_npz_fields(native_npz, parallel_npz),
            "eventio_identical": common.sha256(native_eventio)
            == common.sha256(parallel_eventio),
        }
    return stats


def different_npz_fields(serial: Path, parallel: Path) -> list[str]:
    """Name every missing or changed field, treating matching NaNs as equal."""
    with np.load(serial) as a, np.load(parallel) as b:
        different = set(a.files) ^ set(b.files)
        for key in set(a.files) & set(b.files):
            x, y = a[key], b[key]
            if x.dtype != y.dtype or not np.array_equal(
                x, y, equal_nan=x.dtype.kind == "f"
            ):
                different.add(key)
    return sorted(different)


def run_native(
    args, work: Path, native_camera: Path, *, workers: int = 1
) -> tuple[Path, Path]:
    """Run the same camera and array configuration at the given worker count."""
    stem = "native" if workers == 1 else f"native-workers-{workers}"
    native_npz = work / f"{stem}.npz"
    native_eventio = work / f"{stem}.simtel"
    common.command(
        [
            "obdeect",
            "camera",
            "run",
            native_camera,
            work / "traced.gst",
            "--seed",
            args.seed,
            "--nsb",
            "--zenith-deg",
            args.zenith_deg,
            "--pointing-zenith-deg",
            args.zenith_deg,
            "--pointing-azimuth-deg",
            args.azimuth_deg,
            "--array-config",
            args.array_config,
            "--focal-length",
            args.focal_length,
            "--eventio",
            native_eventio,
            "--output",
            native_npz,
            *(["--workers", workers] if workers > 1 else []),
        ],
        work / f"{stem}.log",
    )
    return native_npz, native_eventio


def run_simtel_mode3(args, iact: Path, out_dir: Path) -> Path:
    """sim_telarray camera only (Bypass_Optics=3) with the sim config of the subsystem."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in (out_dir / "simtel.simtel",):
        stale.unlink(missing_ok=True)
    cfg_dir = args.sim_config.parent
    argv = [
        args.candidate_binary,
        "-c",
        args.sim_config,
        f"-I{cfg_dir}",
        "-C",
        "histogram_file=/dev/null",
        "-W",
        "random_state=none",
        "-C",
        f"output_file={out_dir / 'simtel.simtel'}",
        "-C",
        f"random_seed={args.seed},290",
        "-C",
        f"telescope_theta={args.zenith_deg:g}",
        "-C",
        f"telescope_phi={args.azimuth_deg:g}",
        "-C",
        "power_law=2.5",
        "-C",
        "show=all",
        "-C",
        "Bypass_Optics=3",
        iact,
    ]
    common.command(argv, out_dir / "sim_telarray.log", cwd=out_dir)
    output = out_dir / "simtel.simtel"
    if not output.is_file():
        raise RuntimeError(f"no sim_telarray output: {out_dir / 'sim_telarray.log'}")
    return output


def shower_number(event_id: int) -> int:
    """Shower number of an event number: 100 x shower number + array index (reuse).

    sim_telarray and the native EventIO (obdeect >= v0.15.0) number events alike. The comparison
    pairs one array event per shower (CSCAT 1), so a reuse index above 0 is an error.
    """
    shower, reuse = divmod(int(event_id), 100)
    if reuse:
        raise ValueError(
            f"event number {event_id} is reuse {reuse} of shower {shower}; "
            "the comparison expects one array event per shower"
        )
    return shower


def dump_events(path) -> dict:
    """Per telescope event (shower number, telescope): decisions, pe truth and ADC summaries.

    Same content as the stage-A dump of the comparison (obdeect reader; gain 0; pedestal = samples 0:7,
    window = samples 0:40). Both sim_telarray and the native EventIO write 100 x shower number + reuse.
    """
    from obdeect.camera import eventio

    data = eventio.read(str(path), skip_unsupported=True)
    rows = {
        "event": [],
        "telescope": [],
        "triggered": [],
        "readout": [],
        "trigger_time": [],
        "local": [],
        "pe": [],
        "has_pe": [],
        "charge": [],
        "ped_rms": [],
        "peak": [],
    }
    for event in data["events"]:
        number = shower_number(event["event_id"])
        central = event["central"]
        trig = {}
        if central:
            trig = {
                int(t): float(x)
                for t, x in zip(
                    central["triggered_telescopes"], central["trigger_times"]
                )
            }
        mc = event["mc"]["photoelectrons"] if event["mc"] else {}
        for t in TELESCOPES:
            block = event["telescopes"].get(t)
            has_adc = bool(block) and block.get("adc_samples") is not None
            if not (has_adc or t in trig or t in mc):
                continue
            rows["event"].append(number)
            rows["telescope"].append(t)
            rows["triggered"].append(t in trig)
            rows["trigger_time"].append(trig.get(t, np.nan))
            # local trigger in the trace frame (as the 3000-shower comparison): header relative trigger
            # time + start of readout x sample interval; NaN without a telescope header
            header = block.get("header") if block else None
            local = np.nan
            if (
                header
                and "relative_trigger_time" in header
                and "start_readout" in header
            ):
                local = (
                    float(header["relative_trigger_time"])
                    + int(header["start_readout"]) * SAMPLE_NS
                )
            rows["local"].append(local)
            rows["readout"].append(has_adc)
            rows["has_pe"].append(t in mc)
            rows["pe"].append(np.asarray(mc[t]["pe_count"], float) if t in mc else None)
            if has_adc:
                s = np.asarray(block["adc_samples"]["samples"], float)[0]
                sub = s - s[:, 0:7].mean(axis=1, keepdims=True)
                rows["charge"].append(sub[:, 0:40].sum(axis=1))
                rows["ped_rms"].append(s[:, 0:7].std(axis=1, ddof=1))
                rows["peak"].append(np.argmax(sub, axis=1))
            else:
                rows["charge"].append(None)
                rows["ped_rms"].append(None)
                rows["peak"].append(None)
    return rows


def compare_outputs(
    native_npz: Path,
    native_eventio: Path,
    simtel: Path,
    details: dict,
    inject_scale: float = 1.0,
) -> dict:
    """Stats of the comparison over the showers of the native run (event numbers).

    inject_scale multiplies the native detected photoelectrons (injected error, analysis level).
    """
    native = read_native(native_npz)
    nat = dump_events(native_eventio)
    sim = dump_events(simtel)
    numbers = sorted({int(e) for e in native["event"]})
    showers = len(numbers)
    index_n = {
        (int(e), int(t)): i
        for i, (e, t) in enumerate(zip(native["event"], native["telescope"]))
    }
    index_nat = {
        (e, t): i for i, (e, t) in enumerate(zip(nat["event"], nat["telescope"]))
    }
    index_s = {
        (e, t): i for i, (e, t) in enumerate(zip(sim["event"], sim["telescope"]))
    }
    n_trig = np.array(
        [
            [bool(native["triggered"][index_n[(e, t)]]) for t in TELESCOPES]
            for e in numbers
        ]
    )
    n_ro = np.array(
        [
            [bool(native["array_readout"][index_n[(e, t)]]) for t in TELESCOPES]
            for e in numbers
        ]
    )
    s_trig = np.array(
        [
            [
                bool(sim["triggered"][index_s[(e, t)]]) if (e, t) in index_s else False
                for t in TELESCOPES
            ]
            for e in numbers
        ]
    )
    s_ro = np.array(
        [
            [
                bool(sim["readout"][index_s[(e, t)]]) if (e, t) in index_s else False
                for t in TELESCOPES
            ]
            for e in numbers
        ]
    )
    # pairs: telescope events read out on both sides
    pn, ps, cl, sizes = [], [], [], []
    pe_pairs = {t: ([], []) for t in TELESCOPES}
    tn, ts, tcl = [], [], []
    ctn, cts, ccl = [], [], []
    for a, e in enumerate(numbers):
        for k, t in enumerate(TELESCOPES):
            if n_ro[a, k] and s_ro[a, k] and (e, t) in index_s:
                ni, si = index_n[(e, t)], index_s[(e, t)]
                npe = native["pe_pixel"][ni].astype(float) * inject_scale
                if not sim["has_pe"][si]:
                    continue
                spe = sim["pe"][si]
                pe_pairs[t][0].append(npe)
                pe_pairs[t][1].append(spe)
                pn.append(npe)
                ps.append(spe)
                cl.append(e)
                mask = signal_mask(npe, spe)
                if mask.any():
                    sizes.append(
                        (
                            image_size(nat["charge"][index_nat[(e, t)]], mask),
                            image_size(sim["charge"][si], mask),
                            e,
                            float(npe[mask].sum()),
                            float(spe[mask].sum()),
                        )
                    )
            if n_trig[a, k] and s_trig[a, k]:
                # local trigger, both in the trace frame: native npz trigger_time vs sim header local
                t_nat = float(native["trigger_time"][index_n[(e, t)]])
                t_sim = float(sim["local"][index_s[(e, t)]])
                if np.isfinite(t_nat) and np.isfinite(t_sim):
                    tn.append(t_nat)
                    ts.append(t_sim)
                    tcl.append(e)
        both = [k for k in range(4) if n_trig[a, k] and s_trig[a, k]]
        if both:
            # central time: native array central time vs sim central trigger (both relative to the
            # earliest triggered telescope), as the 3000-shower comparison
            ctn.append(
                float(
                    np.mean(
                        [
                            native["array_central_time"][index_n[(e, TELESCOPES[k])]]
                            for k in both
                        ]
                    )
                )
            )
            cts.append(
                float(
                    np.mean(
                        [sim["trigger_time"][index_s[(e, TELESCOPES[k])]] for k in both]
                    )
                )
            )
            ccl.append(e)
    pe_native_sum = np.array([p.sum() for p in pn])
    pe_sim_sum = np.array([p.sum() for p in ps])
    stats = {
        "showers": showers,
        "shower_trigger": shower_trigger_mcnemar(
            n_trig.any(axis=1), s_trig.any(axis=1)
        ),
        "multiplicity_native": multiplicity_histogram(n_trig),
        "multiplicity_sim": multiplicity_histogram(s_trig),
        "readout_mask": readout_mask_agreement(n_ro, s_ro),
        "trigger_z": trigger_z(n_trig, s_trig, showers),
        "trigger_counts": {
            "native": n_trig.sum(axis=0).tolist(),
            "sim": s_trig.sum(axis=0).tolist(),
        },
        "pe_bias": pe_bias_exceeded(pe_native_sum, pe_sim_sum, cl),
        "pe_chi2": pe_chi2_per_event(np.array(pn), np.array(ps)),
        "mean_pe_image_by_telescope": {
            t: {"pairs": len(a), **mean_pe_image_agreement(a, b)}
            for t, (a, b) in pe_pairs.items()
            if a
        },
        "local_time": time_difference_stats(tn, ts, tcl)
        if tn
        else {
            "exceeded": 1,
            "mean_ns": float("nan"),
            "se_ns": float("nan"),
            "pairs": 0,
            "clusters": 0,
        },
        "central_time": time_difference_stats(ctn, cts, ccl)
        if ctn
        else {
            "exceeded": 1,
            "mean_ns": float("nan"),
            "se_ns": float("nan"),
            "pairs": 0,
            "clusters": 0,
        },
    }
    if sizes:
        stats["image_size"] = ratio_limit(
            [s[0] for s in sizes],
            [s[1] for s in sizes],
            [s[2] for s in sizes],
            [s[3] for s in sizes],
            [s[4] for s in sizes],
        )
    else:
        stats["image_size"] = {"bias": float("nan"), "se": float("nan"), "exceeded": 1}
    details["stats_note"] = (
        "readout masks, multiplicities, mean PE image agreement, and per-telescope times are "
        "diagnostics; the shower trigger "
        "(McNemar), trigger efficiency and pe chi2 are judged at any size; pe bias, image size and the "
        "times are judged only with at least MIN_CLUSTERS showers (see summarize_metrics)"
    )
    return stats


def read_native(path: Path) -> dict:
    return cc.read_native(path)


if __name__ == "__main__":
    raise SystemExit(main())
