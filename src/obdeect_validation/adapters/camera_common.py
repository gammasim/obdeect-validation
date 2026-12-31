"""Shared steps of the camera science tests (LSTN-01, MSTN-02, MSTS-02, ...).

A camera case runs the same camera-frame photons through two camera simulators:

1. The native model, exported from the simulation models with ``simtools.camera.backends.obdeect.backend``
   (inside the container, from the mounted ``/models``).
2. ``obdeect camera run``: detection, electronics, local trigger and readout, with EventIO output.
3. sim_telarray in camera-only mode (``Bypass_Optics=3``, candidate binary of the mode-3 image).

Reference = sim_telarray (the reference backend of the project plan), candidate = native.
Both EventIO outputs are read with ``obdeect.camera.eventio.read``. Photoelectron truth of
sim_telarray is read with pyeventio, because the obdeect reader skips the MC objects (the
exception is recorded in the case details). The native photoelectron truth is the npz output.

The pure metric functions at the end of this module take arrays only; they are unit-tested in
tests/test_camera_metrics.py without a simulation.
"""

from __future__ import annotations

import argparse
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import common
from obdeect_validation.adapters import obdeect_cli as cli

#: Site altitude (m a.s.l.) and atmosphere table of the validation cases (OBS-North / OBS-South).
SITES = {
    "North": {"altitude_m": 2156},
    "South": {"altitude_m": 2147},
}
#: sim_telarray site define of each site (the generated CTAO.cfg selects the telescope).
SITE_DEFINES = {"North": "-DCTA_NORTH", "South": "-DCTA_SOUTH"}
#: Run choices of the native export (simulation steps with no model counterpart).
ANALOG_STEP_NS = 0.1
TRACE_START_NS = -10.0
#: Pointing of the camera-only runs (sim_telarray telescope_phi; zenith = the case's --zenith-deg).
POINTING_AZIMUTH_DEG = 180.0
#: Seeds of the validation: same values as the other adapters (sim_telarray random_seed, LED disk).
SIMTEL_RANDOM_SEED = 20261113
LED_DISK_SEED = 20261129
#: Limits shared by the camera cases; the statistical term is in standard errors.
SIGMA = 3.0
#: Pixels with fewer mean photoelectrons than this are left out of the per-pixel ratios.
PIXEL_MIN_PE = 5.0


@dataclass
class Setup:
    """One telescope and its run choices (from the command line of a camera adapter)."""

    telescope: str
    model_version: str
    site: str
    config: Path
    telescope_id: int
    focal_length_m: float
    events: int
    photons: int
    pulse_mean_ns: float
    leds_fraction: float
    seed: int
    zenith_deg: float
    pedestal_samples: slice
    window: slice
    models_root: Path
    candidate_binary: str
    null_reference: bool = False
    inject_scale: float = 1.0
    inject_time_shift_ns: float = 0.0

    @property
    def config_dir(self) -> Path:
        return self.config.parent

    @property
    def camera_file(self) -> Path:
        """sim_telarray camera definition of the telescope (Pixel lines, positions in cm)."""
        return camera_config_path(self.config, self.telescope)

    @property
    def models_dir(self) -> Path:
        """Inner simulation-models directory (the one holding productions/ and model_parameters/)."""
        return self.models_root

    @property
    def altitude_m(self) -> int:
        return SITES[self.site]["altitude_m"]

    @property
    def is_lst(self) -> bool:
        return self.telescope.startswith("LST")


CAMERA_CONFIG_KEY = re.compile(r"^\s*camera_config_file\s*=\s*(\S+)\s*$", re.MULTILINE)


def camera_config_path(config: Path, telescope: str) -> Path:
    """Camera definition file that the generated sim_telarray configuration of a telescope names.

    simtools writes the camera under the design name (camera-MSTx-NectarCam.dat, camera-LSTS-design.dat)
    or the telescope name (camera-LSTN-01.dat). The file is read from the telescope configuration
    (CTAO-<telescope>.cfg, included by the array configuration), key camera_config_file.
    """
    array_text = config.read_text(encoding="utf-8")
    if f"<CTAO-{telescope}.cfg>" not in array_text:
        raise RuntimeError(
            f"{config} does not include the configuration of {telescope}"
        )
    telescope_cfg = config.parent / f"CTAO-{telescope}.cfg"
    if not telescope_cfg.is_file():
        raise RuntimeError(f"telescope configuration not found: {telescope_cfg}")
    names = CAMERA_CONFIG_KEY.findall(telescope_cfg.read_text(encoding="utf-8"))
    if len(names) != 1:
        raise RuntimeError(
            f"expected one camera_config_file in {telescope_cfg}, found {len(names)}"
        )
    camera = config.parent / names[0]
    if not camera.is_file():
        raise RuntimeError(f"camera file named by {telescope_cfg} not found: {camera}")
    return camera


ATMOSPHERE_KEY = re.compile(
    r"^\s*atmospheric_transmission\s*=\s*(\S+)\s*$", re.MULTILINE
)


def atmosphere_file(config: Path) -> str:
    """Atmospheric transmission table of the generated array configuration (site parameter).

    The file name carries the model version of the table (7.0.0 South: 1.0.0, North: 2.0.0), so it is
    read from the configuration, not from a fixed name.
    """
    names = ATMOSPHERE_KEY.findall(config.read_text(encoding="utf-8"))
    if len(names) != 1:
        raise RuntimeError(
            f"expected one atmospheric_transmission in {config}, found {len(names)}"
        )
    if not (config.parent / names[0]).is_file():
        raise RuntimeError(f"atmospheric table not found: {config.parent / names[0]}")
    return names[0]


def parse_slice(text: str) -> slice:
    """'a:b' -> slice(a, b) of sample indices (half-open)."""
    start, stop = (int(part) for part in text.split(":"))
    if stop <= start:
        raise argparse.ArgumentTypeError(f"empty sample range {text!r}")
    return slice(start, stop)


def base_parser(description: str) -> argparse.ArgumentParser:
    """Arguments shared by the camera adapters (values come from the case JSON)."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "--telescope", required=True, help="array element, e.g. LSTN-01"
    )
    parser.add_argument("--model-version", default="7.0.0")
    parser.add_argument("--site", choices=sorted(SITES), required=True)
    parser.add_argument(
        "--config",
        type=Path,
        required=True,
        help="CTAO.cfg written by simtools-generate-array-config for this telescope",
    )
    parser.add_argument("--telescope-id", type=int, default=1)
    parser.add_argument("--focal-length", type=float, required=True, help="m")
    parser.add_argument("--events", type=int, default=20)
    parser.add_argument(
        "--photons", type=int, default=100, help="photons per LED per event"
    )
    parser.add_argument("--pulse-mean-ns", type=float, default=30.0)
    parser.add_argument("--leds-fraction", type=float, default=0.9)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--zenith-deg", type=float, default=20.0)
    parser.add_argument("--pedestal-samples", type=parse_slice, default="0:7")
    parser.add_argument("--window", type=parse_slice, default="0:40")
    parser.add_argument(
        "--candidate-binary",
        required=True,
        help="sim_telarray with Bypass_Optics=3 (camera only), in the mode-3 image",
    )
    parser.add_argument(
        "--models-root",
        type=Path,
        default=None,
        help="simulation models (default: common.models_root())",
    )
    add_variant_arguments(parser)
    return parser


def add_variant_arguments(parser: argparse.ArgumentParser) -> None:
    """Null and injection variants (the candidate is the native obdeect side).

    --null-reference: the sim_telarray reference runs twice (seeds SIMTEL_RANDOM_SEED and
    SIMTEL_RANDOM_SEED + NULL_SEED_OFFSET); the second run replaces the candidate, so the case
    compares sim_telarray with itself. The native run is still made (event list, model check).
    --inject-scale f: candidate detected photoelectrons and ADC amplitudes multiplied by f
    (analysis level, injection_scale_native); adapters that cannot use this (trigger) scale the
    candidate photon count instead (run_chain, photon level).
    --inject-time-shift-ns dt: candidate trigger times shifted by dt (analysis level, timing).
    """
    parser.add_argument(
        "--null-reference",
        action="store_true",
        help="compare sim_telarray (second seed) with sim_telarray (first seed)",
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="candidate photoelectron and amplitude scale (injected error; default 1)",
    )
    parser.add_argument(
        "--inject-time-shift-ns",
        type=float,
        default=0.0,
        help="candidate trigger time shift [ns] (injected error; default 0)",
    )


def setup_from_args(args: argparse.Namespace) -> Setup:
    if not args.config.is_file():
        raise RuntimeError(f"config not found: {args.config}")
    return Setup(
        telescope=args.telescope,
        model_version=args.model_version,
        site=args.site,
        config=args.config.resolve(),
        telescope_id=args.telescope_id,
        focal_length_m=args.focal_length,
        events=args.events,
        photons=args.photons,
        pulse_mean_ns=args.pulse_mean_ns,
        leds_fraction=args.leds_fraction,
        seed=args.seed,
        zenith_deg=args.zenith_deg,
        pedestal_samples=_as_slice(args.pedestal_samples),
        window=_as_slice(args.window),
        models_root=(args.models_root or common.models_root()).resolve(),
        candidate_binary=args.candidate_binary,
        null_reference=bool(getattr(args, "null_reference", False)),
        inject_scale=float(getattr(args, "inject_scale", 1.0)),
        inject_time_shift_ns=float(getattr(args, "inject_time_shift_ns", 0.0)),
    )


def _as_slice(value) -> slice:
    return value if isinstance(value, slice) else parse_slice(value)


# --------------------------------------------------------------------------------------------
# Native model export (simtools.camera.backends.obdeect.backend)
# --------------------------------------------------------------------------------------------


def resolve_parameters(models_dir: Path, telescope: str, model_version: str):
    """Resolved parameters of one telescope: (parameters, missing) as simtools' exporter takes them.

    Order of precedence: telescope override, design model, site (site parameters only), as in
    sim_telarray's blocks (telescope over the global block).
    """
    import json

    production_dir = models_dir / "productions" / model_version
    production = json.loads(
        (production_dir / f"{telescope}.json").read_text(encoding="utf-8")
    )
    design_name = production["design_model"][telescope]
    design = json.loads(
        (production_dir / f"{design_name}.json").read_text(encoding="utf-8")
    )
    resolved = {
        name: (design_name, version)
        for name, version in design["parameters"][design_name].items()
    }
    resolved.update(
        {
            name: (telescope, version)
            for name, version in production["parameters"][telescope].items()
        }
    )
    site_name = f"OBS-{'North' if telescope[3:4] == 'N' else 'South'}"
    site = json.loads(
        (production_dir / f"{site_name}.json").read_text(encoding="utf-8")
    )
    for name in ("nsb_scaling_factor", "nsb_sky_map"):
        if name not in resolved and name in site["parameters"][site_name]:
            resolved[name] = (site_name, site["parameters"][site_name][name])
    parameters, missing = {}, []
    base = models_dir / "model_parameters"
    for name, (directory, version) in sorted(resolved.items()):
        folder = base / directory / name
        json_path = folder / f"{name}-{version}.json"
        if not json_path.exists():
            missing.append(f"{name} {version} ({directory})")
            continue
        entry = json.loads(json_path.read_text(encoding="utf-8"))
        if entry.get("file") and entry.get("value"):
            entry["path"] = str(folder / entry["value"])
        parameters[name] = entry
    return parameters, missing


def camera_mirror_class(parameters: dict) -> int:
    """Camera-frame mirror class (1 single, 2 dual) of the telescope's mirror_class parameter.

    Same rule as simtools (simtools.camera.backends.obdeect.model_geometry.mirror_class): sim_telarray 0 (segmented primary) is a
    single mirror, written as 1; 2 is the dual mirror. The LED command and the camera map take 1
    or 2.
    """
    if "mirror_class" not in parameters:
        raise RuntimeError(
            "mirror_class (design model parameter) is needed for the camera frame"
        )
    value = int(parameters["mirror_class"]["value"])
    if value not in (0, 1, 2):
        raise RuntimeError(f"mirror_class must be 0, 1 or 2, got {value}")
    return 2 if value == 2 else 1


def _read_table(parameter_data):
    from astropy.table import Table

    return Table.read(parameter_data["path"], format="ascii.ecsv")


def export_model(setup: Setup, out: Path) -> dict:
    """Write the native camera model of the telescope to out; return its path, hash and gaps."""
    from simtools.camera.backends.interface import CameraModelRequest, get_backend

    parameters, missing = resolve_parameters(
        setup.models_dir, setup.telescope, setup.model_version
    )
    if "fadc_bins" not in parameters or "fadc_mhz" not in parameters:
        raise RuntimeError("fadc_bins and fadc_mhz are needed for the trace length")
    # The exporter requires mirror_class (camera frame of a dual mirror); the value is the
    # telescope's design parameter, mapped as in camera_mirror_class.
    parameters["mirror_class"] = {
        **parameters["mirror_class"],
        "value": camera_mirror_class(parameters),
    }
    trace_length = float(parameters["fadc_bins"]["value"]) / (
        float(parameters["fadc_mhz"]["value"]) / 1000.0
    )
    request = CameraModelRequest(
        parameters=parameters,
        read_table=_read_table,
        telescope_name=setup.telescope,
        model_version=setup.model_version,
        settings={
            "analog_step_ns": ANALOG_STEP_NS,
            "trace_start_ns": TRACE_START_NS,
            "trace_length_ns": trace_length,
            "ignore_unsupported": [],
        },
    )
    written = get_backend("obdeect")().write(request, out)
    return {
        "path": str(written),
        "sha256": common.sha256(out),
        "missing_parameters": missing,
    }


# --------------------------------------------------------------------------------------------
# Photons: uniform LEDs in the camera frame (the same stream goes to both simulators)
# --------------------------------------------------------------------------------------------


def uniform_led_file(
    camera_file: Path, out: Path, fraction: float, positions_cm=None
) -> tuple[int, float]:
    """Write one LED per pixel at uniform random positions in a disk of fraction x max pixel radius.

    Returns (number of pixels, largest pixel radius in m). Positions are camera-frame, so both
    simulators read the same photons (no pixel rotation is applied to them).
    """
    lines = camera_file.read_text(encoding="utf-8").splitlines()
    pixels = [line.split() for line in lines if line.startswith("Pixel ")]
    if not pixels:
        raise RuntimeError(f"no Pixel lines in {camera_file}")
    xy = np.array([[float(p[3]), float(p[4])] for p in pixels])
    rmax = float(np.hypot(xy[:, 0], xy[:, 1]).max())
    rng = np.random.default_rng(LED_DISK_SEED)
    n = len(pixels)
    radius = fraction * rmax
    r = radius * np.sqrt(rng.uniform(0, 1, n))
    phi = rng.uniform(0, 2 * np.pi, n)
    x, y = r * np.cos(phi), r * np.sin(phi)
    if positions_cm is not None:  # one LED on each pixel (flat field)
        if len(positions_cm) != n:
            raise ValueError(f"{len(positions_cm)} pixel positions for {n} pixels")
        x, y = np.asarray(positions_cm, dtype=float).T
    rows = [
        f"# uniform random LED positions (camera frame, cm), {n} points in r < {radius:.3f} cm"
    ]
    for i in range(n):
        row = list(pixels[0])
        row[1], row[3], row[4] = str(i), f"{x[i]:.6f}", f"{y[i]:.6f}"
        rows.append(" ".join(row))
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return n, rmax / 100.0


# Photon rows per LED stream kept below obdeect's default --max-rows (1e8) with a margin.
MAX_LED_ROWS = 50_000_000
# Largest bunch the native camera treats as n photons with one Bernoulli trial each.
MAX_BUNCH_SIZE = 2048


def led_bunch_size(photons: int, n_pixels: int, events: int) -> int:
    """Photons per bunch for an LED stream: 1 unless the stream would exceed MAX_LED_ROWS rows.

    A bunch of n photons is detected photon by photon (binomial) in both programs, so bunching
    changes the number of rows, not the photoelectron statistics.
    """
    rows = int(photons) * int(n_pixels) * int(events)
    size = max(1, -(-rows // MAX_LED_ROWS))
    if size > MAX_BUNCH_SIZE:
        raise ValueError(
            f"{rows} LED photons need bunches of {size} > {MAX_BUNCH_SIZE} photons; "
            "reduce the events or the photons per pixel"
        )
    return size


def make_photons(
    setup: Setup, work: Path, tag: str, photons: int, events: int, positions_cm=None
) -> tuple[Path, Path, int]:
    """LED stream (.pst) and its sim_telarray EventIO form (.iact); returns (pst, iact, n_pixels)."""
    work.mkdir(parents=True, exist_ok=True)
    leds = work / f"{tag}-leds.dat"
    n_pixels, camera_radius_m = uniform_led_file(
        setup.camera_file, leds, setup.leds_fraction, positions_cm
    )
    parameters, _missing = resolve_parameters(
        setup.models_dir, setup.telescope, setup.model_version
    )
    mirror_class = camera_mirror_class(parameters)
    camera_map = work / "camera-map.txt"
    camera_map.write_text(
        "# telescope_id mirror_class camera_rotation_deg\n"
        f"{setup.telescope_id} {mirror_class} 0.0\n",
        encoding="utf-8",
    )
    pst, iact = work / f"{tag}.pst", work / f"{tag}.iact"
    bunch_size = led_bunch_size(photons, n_pixels, events)
    common.command(
        [
            "obdeect",
            "sources",
            "run",
            "led",
            "--camera-file",
            leds,
            "--mirror-class",
            str(mirror_class),
            "--use",
            " ".join(str(i) for i in range(n_pixels)),
            "--require",
            "0",
            "--observation-level",
            setup.altitude_m,
            "--seed",
            setup.seed,
            "--atmosphere-id",
            "-1",
            "--events",
            events,
            "--spectrum",
            "fixed:wavelength_nm=400",
            "--pulse",
            f"gauss:sigma_ns=0.5,mean_ns={setup.pulse_mean_ns:g}",
            "--photons",
            photons,
            "--bunch-size",
            str(bunch_size),
            "--camera-radius",
            f"{camera_radius_m:.4f}",
            "-o",
            pst,
        ],
        work / f"{tag}-led.log",
    )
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
            pst,
        ],
        work / f"{tag}-to-simtel.log",
    )
    return pst, iact, n_pixels


# --------------------------------------------------------------------------------------------
# The two simulators
# --------------------------------------------------------------------------------------------


def native_argv(
    setup: Setup,
    model: Path,
    pst: Path,
    out: Path,
    nsb: bool = False,
    pedestal_events: int = 0,
) -> list:
    """obdeect camera run command line (see run_native)."""
    return cli.camera_run(
        model,
        pst,
        seed=setup.seed,
        telescope=setup.telescope_id,
        output=out,
        # Always given: the model's NSB zenith auto-scale needs it, even with NSB off.
        zenith_deg=f"{setup.zenith_deg:g}",
        nsb=nsb,
        pedestal_events=pedestal_events or None,
    )


def run_native(
    setup: Setup,
    model: Path,
    pst: Path,
    out: Path,
    nsb: bool = False,
    pedestal_events: int = 0,
) -> Path:
    """obdeect camera run: npz with the truth, trigger and readout of every telescope event.

    No EventIO from the native side in this version: obdeect's EventIO writer refuses models with a
    nonzero pixel_rotation (the LST and MST models have one; see the design note, blockers).
    """
    out.unlink(missing_ok=True)
    common.command(
        native_argv(setup, model, pst, out, nsb, pedestal_events),
        out.with_suffix(".log"),
    )
    return out


def _option(argv: list, name: str):
    """Value after ``name`` in an argv list (None when absent)."""
    items = [str(item) for item in argv]
    return items[items.index(name) + 1] if name in items else None


def _simtel_define(argv: list, key: str):
    """Value of ``-C key=value`` in a sim_telarray argv (None when absent)."""
    prefix = f"{key}="
    values = [str(a)[len(prefix) :] for a in argv if str(a).startswith(prefix)]
    return values[-1] if values else None


def stimulus_settings(setup: Setup) -> dict:
    """The stimulus both simulators must share, stated once (recorded in details.json).

    Events and photons are shared by construction (one photon set, make_photons, feeds both runs);
    the orientation and the telescope are checked on the command lines (require_same_stimulus).
    """
    return {
        "events": setup.events,
        "telescope_id": setup.telescope_id,
        "zenith_deg": setup.zenith_deg,
        "azimuth_deg": POINTING_AZIMUTH_DEG,
    }


def require_same_stimulus(setup: Setup, native: list, simtel: list) -> dict:
    """Check that the candidate and the reference command lines carry the same stimulus.

    Compares telescope, zenith angle (when the native line states it; it does not with an explicit
    --nsb-scale), pointing azimuth and the NSB on/off state with stimulus_settings(setup);
    raises ValueError naming every difference. Returns the settings that were checked.
    """
    expected = stimulus_settings(setup)
    nsb_native = "--nsb" in [str(a) for a in native] or (
        _option(native, "--nsb-scale") is not None
    )
    factor = _simtel_define(simtel, "nsb_scaling_factor")
    found = {
        "telescope_id": {"native": _option(native, "--telescope")},
        "zenith_deg": {
            "native": _option(native, "--zenith-deg"),
            "simtel": _simtel_define(simtel, "telescope_theta"),
        },
        "azimuth_deg": {"simtel": _simtel_define(simtel, "telescope_phi")},
    }
    problems = []
    for key, sides in found.items():
        for side, value in sides.items():
            if value is None and key == "zenith_deg" and side == "native":
                continue
            if value is None or float(value) != float(expected[key]):
                problems.append(f"{key}: {side} {value}, expected {expected[key]}")
    if factor is None or (float(factor) > 0.0) != nsb_native:
        problems.append(f"NSB: native on={nsb_native}, sim_telarray scale {factor}")
    if problems:
        raise ValueError(
            "candidate and reference stimulus differ: " + "; ".join(problems)
        )
    return expected


def simtel_seed(setup: Setup) -> int:
    """sim_telarray random_seed of a run: follows --seed (default 1 gives SIMTEL_RANDOM_SEED), so
    the reference runs of the chunks of one case are independent."""
    return SIMTEL_RANDOM_SEED + setup.seed - 1


def simtel_argv(
    setup: Setup,
    iact: Path,
    out_dir: Path,
    nsb_scale: float,
    seed: int = SIMTEL_RANDOM_SEED,
    forced_trigger: bool = False,
) -> list[str]:
    """sim_telarray camera-only command line (as the validation runs of the camera comparisons)."""
    defines = [SITE_DEFINES[setup.site], "-DNUM_TELESCOPES=1", "-DTELESCOPE=1"]
    if setup.is_lst:
        defines.append("-DLST1")
    atmosphere = atmosphere_file(setup.config)
    return [
        setup.candidate_binary,
        "-c",
        setup.config,
        f"-I{setup.config_dir}",
        f"-I{common.REFERENCE / 'cfg/common'}",
        f"-I{common.REFERENCE / 'cfg/CTA'}",
        *defines,
        "-W",
        "random_state=none",
        "-C",
        f"histogram_file={out_dir / 'sim.hdata'}",
        "-C",
        f"output_file={out_dir / 'sim.simtel'}",
        "-C",
        f"random_seed={seed}",
        "-C",
        "save_photons=2",
        "-C",
        "store_photoelectrons=0",
        "-C",
        "min_photons=0",
        "-C",
        "min_photoelectrons=0",
        "-C",
        "maximum_telescopes=1",
        "-C",
        "trigger_telescopes=1",
        "-C",
        "Bypass_Optics=3",
        "-C",
        f"nsb_scaling_factor={nsb_scale:g}",
        "-C",
        f"altitude={setup.altitude_m}",
        "-C",
        f"atmospheric_transmission={atmosphere}",
        "-C",
        f"telescope_theta={setup.zenith_deg:g}",
        "-C",
        f"telescope_phi={POINTING_AZIMUTH_DEG:g}",
        *(
            ["-C", "force_fake_trigger=1", "-C", "fake_trigger=0"]
            if forced_trigger
            else []
        ),
        iact,
    ]


def simtel_output(argv: list, out_dir: Path, check=None) -> Path:
    """Run a sim_telarray command line; return its EventIO output (raises if none, or if input
    was dropped). check(log path) may raise for adapter-specific log messages."""
    out_dir.mkdir(parents=True, exist_ok=True)
    # sim_telarray appends to an existing output (a second run header), so it is removed first.
    for stale in (out_dir / "sim.simtel", out_dir / "sim.hdata"):
        stale.unlink(missing_ok=True)
    log = out_dir / "sim_telarray.log"
    common.command(argv, log, cwd=out_dir)
    if check is not None:
        check(log)
    output = out_dir / "sim.simtel"
    if not output.is_file():
        raise RuntimeError(f"no sim_telarray output: {log}")
    dropped = common.simtel_dropped_input(log.read_text(errors="replace"))
    if dropped:
        raise RuntimeError(f"sim_telarray dropped input ({dropped[0]})")
    return output


def run_simtel(
    setup: Setup,
    iact: Path,
    out_dir: Path,
    nsb: bool = False,
    seed: int = SIMTEL_RANDOM_SEED,
) -> Path:
    """Run the sim_telarray reference (random_seed = seed); return its EventIO output."""
    argv = simtel_argv(setup, iact, out_dir, 1.0 if nsb else 0.0, seed=seed)
    return simtel_output(argv, out_dir)


# --------------------------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------------------------


def read_eventio(path: Path) -> dict:
    """obdeect's EventIO reader. Objects it does not decode (newer versions) are skipped and counted."""
    from obdeect.camera import eventio

    return eventio.read(str(path), skip_unsupported=True)


def compact_samples(samples) -> np.ndarray:
    """ADC samples as uint16 when that holds every value exactly, else unchanged."""
    arr = np.asarray(samples)
    with np.errstate(invalid="ignore"):
        narrow = arr.astype(np.uint16, copy=False)
    return narrow if np.array_equal(narrow, arr) else arr


#: npz key of the injected error: per-pixel factor of the stored (unscaled) samples.
SAMPLES_FACTOR = "samples_factor"


class ScaledSamples:
    """ADC samples times a per-pixel factor, scaled only when a part is read.

    A float64 copy of all samples of an LST run needs 12 GB. The base array (events, gains, pixels,
    samples) keeps its integer dtype; indexing returns the selected part as float64 base * factor.
    """

    dtype = np.dtype(float)

    def __init__(self, base, factor):
        self.base = np.asarray(base)
        self.factor = np.asarray(factor, dtype=float)

    shape = property(lambda self: self.base.shape)
    ndim = property(lambda self: self.base.ndim)
    size = property(lambda self: self.base.size)

    def __len__(self) -> int:
        return len(self.base)

    def __getitem__(self, key):
        factor = np.broadcast_to(self.factor[:, None], self.base.shape)
        return np.multiply(self.base[key], factor[key], dtype=float)

    def __array__(self, dtype=None, copy=None):
        return np.asarray(self[...], dtype=dtype)

    def events(self, rows) -> ScaledSamples:
        """The samples of the events in rows (the base is copied, not scaled)."""
        return ScaledSamples(self.base[rows], self.factor)


def as_samples(samples):
    """samples as an array; ScaledSamples are kept (np.asarray would scale all of them at once)."""
    return samples if isinstance(samples, ScaledSamples) else np.asarray(samples)


#: Size (bytes) of the float64 copy made at once by the metric functions (block over events / pixels).
FLOAT_BLOCK_BYTES = 64 * 2**20


def event_blocks(samples, block_bytes: int = FLOAT_BLOCK_BYTES):
    """(start, stop) of blocks of events whose float64 copy is at most block_bytes."""
    n = len(samples)
    per_event = max(1, int(np.prod(np.shape(samples)[1:], dtype=np.int64)) * 8)
    step = max(1, block_bytes // per_event)
    for start in range(0, n, step):
        yield start, min(n, start + step)


def telescope_events(
    data: dict, telescope_id: int
) -> dict[int, tuple[dict, np.ndarray]]:
    """{event_id: (header, samples)} of one telescope; samples (gains, pixels, samples), exact integers."""
    out = {}
    for event in data["events"]:
        tel = event["telescopes"].get(telescope_id)
        if not tel or tel.get("adc_samples") is None:
            continue
        out[int(event["event_id"])] = (
            tel["header"],
            compact_samples(tel["adc_samples"]["samples"]),
        )
    return out


def read_camera_npz(path: Path) -> dict:
    with np.load(path) as data:
        out = {key: data[key] for key in data.files}
    if SAMPLES_FACTOR in out:
        out["samples"] = ScaledSamples(out["samples"], out.pop(SAMPLES_FACTOR))
    return out


def read_native_samples(path: Path):
    """The samples of a native npz (ScaledSamples when it holds an injected error)."""
    with np.load(path) as data:
        if SAMPLES_FACTOR in data.files:
            return ScaledSamples(data["samples"], data[SAMPLES_FACTOR])
        return data["samples"]


def telescope_index(telescope_ids, telescope_id: int) -> int:
    """0-based position of ``telescope_id`` in the file's telescope list (pyeventio's pe key).

    Without a list (header lacks ``tel_id``) ids 1..N in order are assumed; an unknown id raises.
    """
    if telescope_ids is None:
        return telescope_id - 1
    ids = [int(i) for i in telescope_ids]
    if telescope_id not in ids:
        raise ValueError(
            f"telescope id {telescope_id} not in the file's telescopes {ids}"
        )
    return ids.index(telescope_id)


def read_native_columns(path: Path) -> dict:
    """The native npz without its (large) samples array: the event table only."""
    with np.load(path) as data:
        skip = ("samples", SAMPLES_FACTOR)
        return {key: data[key] for key in data.files if key not in skip}


def sim_photoelectrons(path: Path, telescope_id: int) -> dict[int, np.ndarray]:
    """{sim event id: photoelectrons per pixel} of one telescope, from sim_telarray MC data (pyeventio)."""
    from eventio import SimTelFile

    out = {}
    with SimTelFile(str(path)) as stream:
        # pyeventio keys the photoelectrons by the 0-based index in the run header's telescope list;
        # the ADC data (telescope_events) are keyed by telescope id.
        index = telescope_index(stream.header.get("tel_id"), telescope_id)
        for event in stream:
            pe = event.get("photoelectrons") or {}
            if index not in pe:
                continue
            out[int(event["event_id"])] = np.asarray(
                pe[index]["photoelectrons"], dtype=float
            )
    return out


def sim_event_number(event_id: int) -> int:
    """Event number of the photon stream from a sim_telarray event id (to-simtel writes 100 x number)."""
    if event_id % 100 != 0:
        raise ValueError(
            f"sim_telarray event id {event_id} is not 100 x an event number"
        )
    return event_id // 100


#: Seed offset of the second sim_telarray run of a null test (same photons, other random draws).
NULL_SEED_OFFSET = 1


def run_chain(
    setup: Setup,
    work: Path,
    tag: str,
    photons: int,
    events: int,
    nsb: bool,
    photon_injection: bool = False,
) -> dict:
    """One photon set through both simulators: returns the paths of the outputs.

    The native model is exported once per work directory (model.json, reused by the other tags).

    Variants (see add_variant_arguments): with setup.null_reference the candidate ("native" key) is
    a second sim_telarray run with another seed, converted to the native npz layout. With
    setup.inject_scale != 1 the candidate is scaled at analysis level (injection_scale_native), or,
    when photon_injection is set (trigger turn-on, where the trigger decision is made by obdeect),
    the candidate photon count is round(photons * inject_scale) on its own photon stream.
    """
    work.mkdir(parents=True, exist_ok=True)
    model = work / "model.json"
    if not model.is_file():
        export_model(setup, model)
    pst, iact, n_pixels = make_photons(setup, work, tag, photons, events)
    native_photons = pst
    if photon_injection and setup.inject_scale != 1.0:
        scaled = max(1, round(photons * setup.inject_scale))
        native_photons, _, _ = make_photons(setup, work, f"{tag}-inj", scaled, events)
    require_same_stimulus(
        setup,
        native_argv(setup, model, native_photons, work / f"{tag}-native.npz", nsb),
        simtel_argv(setup, iact, work / f"{tag}-sim", 1.0 if nsb else 0.0),
    )
    native = run_native(
        setup, model, native_photons, work / f"{tag}-native.npz", nsb=nsb
    )
    simtel_dir = work / f"{tag}-sim"
    simtel = run_simtel(setup, iact, simtel_dir, nsb=nsb, seed=simtel_seed(setup))
    if setup.null_reference:
        second = run_simtel(
            setup,
            iact,
            work / f"{tag}-sim-null",
            nsb=nsb,
            seed=simtel_seed(setup) + NULL_SEED_OFFSET,
        )
        native = null_candidate(setup, native, second, work, tag)
    if not photon_injection and setup.inject_scale != 1.0:
        native = injection_scale_native(
            native, setup.inject_scale, work / f"{tag}-injected-native.npz"
        )
    return {
        "pixels": n_pixels,
        "native": native,
        "simtel": simtel,
        "simtel_log": simtel_dir / "sim_telarray.log",
        "model": model,
    }


def null_candidate(setup, native: Path, second: Path, work: Path, tag: str) -> Path:
    """Null test: the second sim_telarray run of one photon set in the native npz layout."""
    return simtel_as_native(
        native,
        second,
        second.parent / "sim_telarray.log",
        setup.telescope_id,
        work / f"{tag}-null-as-native.npz",
    )


def simtel_as_native(
    native_path: Path, simtel: Path, log: Path, telescope_id: int, out: Path
) -> Path:
    """Candidate npz (native layout) made from a sim_telarray run (null test).

    Event list and pixel count are taken from the native npz of the same photon stream; triggered
    events are those sim_telarray wrote, trigger_time = its photon-frame trigger time, time_origin 0.
    """
    template = read_camera_npz(native_path)
    numbers = np.asarray(template["event"])
    row_of = {int(number): i for i, number in enumerate(numbers)}
    samples_map = telescope_events(read_eventio(simtel), telescope_id)
    pe_map = sim_photoelectrons(simtel, telescope_id)
    times = sim_photon_frame_times(log.read_text(errors="replace"))
    ids = list(samples_map)
    if len(times) != len(ids):
        raise RuntimeError(
            f"{len(times)} sim_telarray trigger times for {len(ids)} triggered events"
        )
    n = len(numbers)
    triggered = np.zeros(n, dtype=bool)
    readout = -np.ones(n, dtype=int)
    pe = np.zeros((n, template["pe_pixel"].shape[1]))
    trigger_time = np.full(n, np.nan)
    samples = []
    for event_id, time in zip(ids, times):
        row = row_of.get(sim_event_number(event_id))
        if row is None or event_id not in pe_map:
            continue
        triggered[row] = True
        readout[row] = len(samples)
        samples.append(samples_map[event_id][1])
        pe[row] = pe_map[event_id]
        trigger_time[row] = time
    if times and not samples:
        # Trigger times were logged but none matches a candidate event: the parse is wrong.
        # No trigger at all (a low-light point) is a valid empty sample, as on the native side.
        raise RuntimeError(
            "sim_telarray trigger times, but no triggered event matches the candidate events"
        )
    trace_shape = np.shape(template.get("samples", []))[1:]
    trace_dtype = template["samples"].dtype if "samples" in template else float
    np.savez(
        out,
        event=numbers,
        triggered=triggered,
        readout_index=readout,
        samples=np.array(samples)
        if samples
        else np.zeros((0, *trace_shape), trace_dtype),
        pe_pixel=pe,
        trigger_time=trigger_time,
        time_origin=np.zeros(n),
    )
    return out


def _save_injected(data: dict, factor: np.ndarray, out: Path) -> Path:
    """Write the npz with unscaled samples and their per-pixel factor (see ScaledSamples)."""
    if np.ndim(data["samples"]) == 4:
        data[SAMPLES_FACTOR] = factor
    np.savez(out, **data)
    return out


def injection_scale_native(native_path: Path, scale: float, out: Path) -> Path:
    """Candidate npz with detected photoelectrons and ADC amplitudes multiplied by scale (injected error)."""
    data = read_camera_npz(native_path)
    data["pe_pixel"] = np.asarray(data["pe_pixel"], dtype=float) * scale
    factor = np.full(data["pe_pixel"].shape[-1], float(scale))
    return _save_injected(data, factor, out)


def injection_pixel_split_native(native_path: Path, scale: float, out: Path) -> Path:
    """Candidate npz with every second pixel (even index) scaled by scale (injected pixel-to-pixel error).

    A uniform scale leaves the relative pixel spread (std/mean) unchanged; scaling half of the pixels
    changes it, so the pixel-flat gate can see the injection.
    """
    data = read_camera_npz(native_path)
    pe = np.asarray(data["pe_pixel"], dtype=float)
    pe[..., ::2] *= scale
    data["pe_pixel"] = pe
    factor = np.ones(pe.shape[-1])
    factor[::2] = scale
    return _save_injected(data, factor, out)


#: Photon-frame trigger time lines of a sim_telarray log (local trigger and time offset).
LOCAL_TRIGGER = re.compile(r"trigger \(local\) time=\s*([-\d.]+)")
TIME_OFFSET = re.compile(r"time_offset=\s*([-\d.]+)")
STDERR_WARNING = re.compile(r"Requested raw data of \d+ bins .*?available \d+ bins\.\n")


def sim_photon_frame_times(log_text: str) -> list[float]:
    """Local trigger + time_offset of every triggered event, in the order of the log."""
    local, offset = [], []
    # sim_telarray warnings go to stderr and can split a stdout line of the combined log
    for line in STDERR_WARNING.sub("", log_text).splitlines():
        match = LOCAL_TRIGGER.search(line)
        if match:
            local.append(float(match.group(1)))
        if "time_offset=" in line and "nominal_delay" in line:
            found = TIME_OFFSET.search(line)
            if found:
                offset.append(float(found.group(1)))
    if len(local) != len(offset):
        raise RuntimeError(
            f"sim_telarray log: {len(local)} local trigger times but {len(offset)} time offsets"
        )
    return [a + b for a, b in zip(local, offset)]


def aligned_events(chain: dict, telescope_id: int) -> dict:
    """Events present on both sides, matched by event number.

    sim_telarray writes the events it triggers (EventIO); the native run covers every event of the
    stream. Returns the aligned arrays and the counts of events on one side only.
    """
    # Memory: the samples keep their integer dtype (uint16 ADC counts) and are copied once into an
    # array allocated for the matched events; each sim_telarray event is released as it is copied.
    native = read_native_columns(chain["native"])
    sim_samples = telescope_events(read_eventio(chain["simtel"]), telescope_id)
    sim_pe = sim_photoelectrons(chain["simtel"], telescope_id)
    native_row = {int(number): i for i, number in enumerate(native["event"])}
    sim_numbers = {sim_event_number(event_id) for event_id in sim_samples}
    n_sim = len(sim_samples)
    matched = []  # (event_id, native row) in the order of the sim_telarray event ids
    for event_id in sorted(sim_samples):
        row = native_row.get(sim_event_number(event_id))
        if row is not None and native["readout_index"][row] >= 0 and event_id in sim_pe:
            matched.append((event_id, row))
    rows = np.asarray([row for _, row in matched], dtype=np.intp)
    s_samp = s_pe = n_pe = native_samples = np.empty(0)
    if matched:
        first = sim_samples[matched[0][0]][1]
        s_samp = np.empty((len(matched), *first.shape), dtype=first.dtype)
        for i, (event_id, _) in enumerate(matched):
            s_samp[i] = sim_samples.pop(event_id)[1]
        del sim_samples, first
        s_pe = np.array([sim_pe[event_id] for event_id, _ in matched], dtype=float)
        n_pe = native["pe_pixel"][rows].astype(float)
        native_samples = read_native_samples(chain["native"])
        read_rows = native["readout_index"][rows].astype(np.intp)
        if not np.array_equal(read_rows, np.arange(len(native_samples))):
            # Not every read-out row is matched in order: copy the matched rows only.
            native_samples = (
                native_samples.events(read_rows)
                if isinstance(native_samples, ScaledSamples)
                else native_samples[read_rows]
            )
    # Native events that sim_telarray did not write (not triggered in sim).
    native_only = [
        int(number)
        for i, number in enumerate(native["event"])
        if int(number) not in sim_numbers and bool(native["triggered"][i])
    ]
    sim_only = sorted(sim_numbers - {int(n) for n in native["event"]})
    return {
        "numbers": np.asarray(native["event"], dtype=int)[rows],
        "sim_samples": s_samp,
        "native_samples": native_samples,
        "sim_pe": s_pe,
        "native_pe": n_pe,
        "sim_triggered": np.ones(len(matched), dtype=bool),
        "native_triggered": np.asarray(native["triggered"], dtype=bool)[rows],
        "native_events": len(native["event"]),
        "sim_events": n_sim,
        "native_only_triggered": native_only,
        "sim_only": sim_only,
    }


# --------------------------------------------------------------------------------------------
# Metric functions (arrays only; unit-tested)
# --------------------------------------------------------------------------------------------


def clustered_ratio_bias(numerator, denominator) -> tuple[float, float]:
    """Relative bias sum(num)/sum(den) - 1 and its cluster-robust standard error (clusters = events).

    residual_k = num_k - (1 + bias) den_k; se = sqrt(K/(K-1) sum residual_k^2) / sum(den).
    """
    return gates.ratio_bias(numerator, denominator)


def mean_se(values) -> tuple[float, float, float]:
    """Mean, standard deviation (ddof 1) and standard error of a sample (NaN-free input)."""
    arr = np.asarray(values, dtype=float)
    if arr.size < 2:
        raise ValueError("a mean error needs at least two values")
    sd = float(arr.std(ddof=1))
    return float(arr.mean()), sd, sd / math.sqrt(arr.size)


def pixel_ratio_stats(reference_mean, candidate_mean, min_value=PIXEL_MIN_PE) -> dict:
    """Per-pixel candidate/reference ratio of the pixels with enough signal, and the zero mismatches.

    zero_mismatch counts pixels that are empty on one side only (a pixel-assignment failure).
    """
    ref = np.asarray(reference_mean, dtype=float)
    cand = np.asarray(candidate_mean, dtype=float)
    zero_mismatch = int(np.sum((ref == 0) != (cand == 0)))
    good = (ref >= min_value) & (cand >= min_value)
    ratio = cand[good] / ref[good]
    if ratio.size == 0:
        return {"pixels": 0, "zero_mismatch": zero_mismatch}
    return {
        "pixels": int(ratio.size),
        "zero_mismatch": zero_mismatch,
        "median": float(np.median(ratio)),
        "p16": float(np.percentile(ratio, 16)),
        "p84": float(np.percentile(ratio, 84)),
        "std": float(ratio.std(ddof=1)) if ratio.size > 1 else 0.0,
    }


def binomial_z(k_ref: int, n_ref: int, k_cand: int, n_cand: int) -> float:
    """Difference of two efficiencies in units of its binomial standard deviation.

    Returns inf when both efficiencies are 0 or 1 and differ (no spread to judge them by).
    """
    fr, fc = k_ref / n_ref, k_cand / n_cand
    sigma = math.sqrt(fr * (1 - fr) / n_ref + fc * (1 - fc) / n_cand)
    if sigma == 0:
        return 0.0 if fr == fc else math.inf
    return (fc - fr) / sigma


def gain_charge_array(samples, gain: int, pedestal, window) -> np.ndarray:
    """Charge above the pedestal per event and pixel for one gain: (events, pixels).

    The samples stay in their integer dtype; a float64 copy is made per block of events only.
    """
    samples = as_samples(samples)
    if samples.ndim != 4:
        raise ValueError(
            f"no read-out events: samples of shape {samples.shape}, expected "
            "(events, gains, pixels, samples)"
        )
    out = np.empty((samples.shape[0], samples.shape[2]))
    width = len(range(*window.indices(samples.shape[-1])))
    for start, stop in event_blocks(samples):
        trace = np.asarray(samples[start:stop, gain], dtype=float)
        ped = trace[..., pedestal].mean(axis=-1)
        out[start:stop] = trace[..., window].sum(axis=-1) - width * ped
    return out


def pedestal_moments(samples, pedestal) -> tuple[np.ndarray, np.ndarray]:
    """Per event and pixel: sum and sum of squares of the high-gain pedestal samples.

    samples: (events, gains, pixels, samples). The sums of ADC integers are exact in float64.
    """
    arr = as_samples(samples)
    sums = np.empty((arr.shape[0], arr.shape[2]))
    squares = np.empty((arr.shape[0], arr.shape[2]))
    for start, stop in event_blocks(arr):
        high = np.asarray(arr[start:stop, 0][..., pedestal], dtype=float)
        sums[start:stop] = high.sum(axis=2)
        squares[start:stop] = (high**2).sum(axis=2)
    return sums, squares


def paired_difference(reference, candidate) -> tuple[float, float, float]:
    """Mean of candidate - reference over events, its standard deviation and its standard error."""
    diff = np.asarray(candidate, dtype=float) - np.asarray(reference, dtype=float)
    return mean_se(diff)


def pedestal_summary(samples, pedestal: slice) -> dict:
    """Pedestal of one simulator from (events, gains, pixels, samples), high gain (gain 0).

    mean_adc: mean over events and pixels of the pedestal-sample mean.
    rms_adc_median: median over pixels of the standard deviation over events and pedestal samples.
    """
    high = np.asarray(samples, dtype=float)[:, 0][
        ..., pedestal
    ]  # (events, pixels, ped samples)
    per_event = high.mean(axis=(1, 2))
    rms = np.array([high[:, p, :].std(ddof=1) for p in range(high.shape[1])])
    return {
        "mean_adc": float(high.mean()),
        "rms_adc_median": float(np.median(rms)),
        "per_event_mean_adc": per_event,
    }


def jackknife_se(n_events: int, statistic) -> float:
    """Event-cluster jackknife standard error of statistic(index_array) over n_events events."""
    if n_events < 2:
        raise ValueError("a jackknife error needs at least two events")
    everything = np.arange(n_events)
    estimates = np.array(
        [statistic(np.delete(everything, i)) for i in range(n_events)], dtype=float
    )
    centred = estimates - estimates.mean()
    return float(math.sqrt((n_events - 1) / n_events * np.sum(centred**2)))


NO_ENABLED_PIXELS = "No pixels enabled for trigger"


class NoEnabledPixels(RuntimeError):
    """The reference or the candidate reports that no pixel is enabled for the trigger."""


def check_enabled_pixels(log: Path, side: str) -> None:
    """Raise NoEnabledPixels when a run log says no pixel is enabled (the case is blocked, not failed)."""
    if not log.is_file():
        return
    for line in log.read_text(errors="replace").splitlines():
        if NO_ENABLED_PIXELS in line:
            raise NoEnabledPixels(
                f"{side} reports no enabled pixels: {line.strip()} ({log})"
            )


def write_blocked(
    root: Path,
    metrics: dict,
    details: dict,
    error: BaseException,
    verdict: str | None = None,
) -> None:
    """Record a blocked or failed case: metrics so far, and the reason (never a silent pass).

    verdict "BLOCKED" asks the runner to report the case as BLOCKED instead of ERROR.
    """
    details["blocked"] = str(error)[:800]
    if verdict is not None:
        details["verdict"] = verdict
    common.write_results(metrics, details, root)


def collect_details(setup: Setup, extra: dict | None = None) -> dict:
    """Settings every camera case records in details.json."""
    details = {
        "telescope": setup.telescope,
        "model_version": setup.model_version,
        "site": setup.site,
        "config": str(setup.config),
        "candidate_binary": setup.candidate_binary,
        "events": setup.events,
        "stimulus": stimulus_settings(setup),
        "photons_per_led": setup.photons,
        "pulse_mean_ns": setup.pulse_mean_ns,
        "seed": setup.seed,
        "reference": "sim_telarray (Bypass_Optics=3, camera only)",
        "candidate": "obdeect camera run (native model)",
        "altitude_m": setup.altitude_m,
        "sim_defines": [SITE_DEFINES[setup.site], "-DNUM_TELESCOPES=1", "-DTELESCOPE=1"]
        + (["-DLST1"] if setup.is_lst else []),
        "pedestal_samples": [setup.pedestal_samples.start, setup.pedestal_samples.stop],
        "window": [setup.window.start, setup.window.stop],
        "truth_reader": "pyeventio (sim_telarray MC photoelectrons; obdeect reader skips MC objects)",
        "null_reference": setup.null_reference,
        "inject_scale": setup.inject_scale,
        "inject_time_shift_ns": setup.inject_time_shift_ns,
        "reference_class": "B (parity: sim_telarray)",
    }
    if setup.null_reference:
        details["candidate"] = (
            "sim_telarray second seed (null test: reference vs itself)"
        )
    injections = []
    if setup.inject_scale != 1.0:
        injections.append(
            f"candidate photoelectrons and ADC amplitudes x {setup.inject_scale:g}"
        )
    if setup.inject_time_shift_ns:
        injections.append(
            f"candidate trigger times + {setup.inject_time_shift_ns:g} ns"
        )
    if injections:
        details["injection"] = "; ".join(injections)
    if extra:
        details.update(extra)
    return details


__all__ = [
    "NoEnabledPixels",
    "Setup",
    "add_variant_arguments",
    "aligned_events",
    "atmosphere_file",
    "base_parser",
    "binomial_z",
    "camera_config_path",
    "check_enabled_pixels",
    "clustered_ratio_bias",
    "collect_details",
    "export_model",
    "injection_pixel_split_native",
    "injection_scale_native",
    "jackknife_se",
    "make_photons",
    "mean_se",
    "paired_difference",
    "pedestal_moments",
    "pedestal_summary",
    "pixel_ratio_stats",
    "read_camera_npz",
    "read_eventio",
    "require_same_stimulus",
    "run_chain",
    "run_native",
    "run_simtel",
    "setup_from_args",
    "sim_event_number",
    "sim_photoelectrons",
    "sim_photon_frame_times",
    "simtel_as_native",
    "telescope_events",
    "write_blocked",
]
