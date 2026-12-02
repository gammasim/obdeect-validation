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

from obdeect_validation.adapters import common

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
PE_BIAS_FLOOR = 0.01
CHARGE_BIAS_FLOOR = 0.01
PEDESTAL_RMS_LIMIT = 0.02
TIME_BIAS_FLOOR_NS = 0.05
PEDESTAL_MEAN_FLOOR_ADC = 0.5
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
    return parser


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
    camera_file: Path, out: Path, fraction: float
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
    rows = [
        f"# uniform random LED positions (camera frame, cm), {n} points in r < {radius:.3f} cm"
    ]
    for i in range(n):
        row = list(pixels[0])
        row[1], row[3], row[4] = str(i), f"{x[i]:.6f}", f"{y[i]:.6f}"
        rows.append(" ".join(row))
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return n, rmax / 100.0


def make_photons(
    setup: Setup, work: Path, tag: str, photons: int, events: int
) -> tuple[Path, Path, int]:
    """LED stream (.pst) and its sim_telarray EventIO form (.iact); returns (pst, iact, n_pixels)."""
    work.mkdir(parents=True, exist_ok=True)
    leds = work / f"{tag}-leds.dat"
    n_pixels, camera_radius_m = uniform_led_file(
        setup.camera_file, leds, setup.leds_fraction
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
            "1",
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
    argv = [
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
        # Always given: the model's NSB zenith auto-scale needs it, even with NSB off.
        "--zenith-deg",
        f"{setup.zenith_deg:g}",
    ]
    if nsb:
        argv.append("--nsb")
    if pedestal_events:
        argv += ["--pedestal-events", pedestal_events]
    common.command(argv, out.with_suffix(".log"))
    return out


def simtel_argv(setup: Setup, iact: Path, out_dir: Path, nsb_scale: float) -> list[str]:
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
        f"random_seed={SIMTEL_RANDOM_SEED}",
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
        iact,
    ]


def run_simtel(setup: Setup, iact: Path, out_dir: Path, nsb: bool = False) -> Path:
    """Run the candidate sim_telarray; return its EventIO output (raises if none)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    # sim_telarray appends to an existing output (a second run header), so it is removed first.
    for stale in (out_dir / "sim.simtel", out_dir / "sim.hdata"):
        stale.unlink(missing_ok=True)
    argv = simtel_argv(setup, iact, out_dir, 1.0 if nsb else 0.0)
    common.command(argv, out_dir / "sim_telarray.log", cwd=out_dir)
    output = out_dir / "sim.simtel"
    if not output.is_file():
        raise RuntimeError(f"no sim_telarray output: {out_dir / 'sim_telarray.log'}")
    dropped = common.simtel_dropped_input(
        (out_dir / "sim_telarray.log").read_text(errors="replace")
    )
    if dropped:
        raise RuntimeError(f"sim_telarray dropped input ({dropped[0]})")
    return output


# --------------------------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------------------------


def read_eventio(path: Path) -> dict:
    """obdeect's EventIO reader. Objects it does not decode (newer versions) are skipped and counted."""
    from obdeect.camera import eventio

    return eventio.read(str(path), skip_unsupported=True)


def telescope_events(
    data: dict, telescope_id: int
) -> dict[int, tuple[dict, np.ndarray]]:
    """{event_id: (header, samples)} of one telescope; samples (gains, pixels, samples) as float."""
    out = {}
    for event in data["events"]:
        tel = event["telescopes"].get(telescope_id)
        if not tel or tel.get("adc_samples") is None:
            continue
        out[int(event["event_id"])] = (
            tel["header"],
            np.asarray(tel["adc_samples"]["samples"], dtype=float),
        )
    return out


def read_native(path: Path) -> dict:
    with np.load(path) as data:
        return {key: data[key] for key in data.files}


def sim_photoelectrons(path: Path, telescope_id: int) -> dict[int, np.ndarray]:
    """{sim event id: photoelectrons per pixel} of one telescope, from sim_telarray MC data (pyeventio)."""
    from eventio import SimTelFile

    out = {}
    with SimTelFile(str(path)) as stream:
        for event in stream:
            # pyeventio keys the telescopes by their 0-based index (telescope id 1 -> index 0).
            pe = event.get("photoelectrons") or {}
            index = telescope_id - 1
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


def run_chain(
    setup: Setup, work: Path, tag: str, photons: int, events: int, nsb: bool
) -> dict:
    """One photon set through both simulators: returns the paths of the outputs.

    The native model is exported once per work directory (model.json, reused by the other tags).
    """
    work.mkdir(parents=True, exist_ok=True)
    model = work / "model.json"
    if not model.is_file():
        export_model(setup, model)
    pst, iact, n_pixels = make_photons(setup, work, tag, photons, events)
    native = run_native(setup, model, pst, work / f"{tag}-native.npz", nsb=nsb)
    simtel_dir = work / f"{tag}-sim"
    simtel = run_simtel(setup, iact, simtel_dir, nsb=nsb)
    return {
        "pixels": n_pixels,
        "native": native,
        "simtel": simtel,
        "simtel_log": simtel_dir / "sim_telarray.log",
        "model": model,
    }


def aligned_events(chain: dict, telescope_id: int) -> dict:
    """Events present on both sides, matched by event number.

    sim_telarray writes the events it triggers (EventIO); the native run covers every event of the
    stream. Returns the aligned arrays and the counts of events on one side only.
    """
    native = read_native(chain["native"])
    sim_samples = telescope_events(read_eventio(chain["simtel"]), telescope_id)
    sim_pe = sim_photoelectrons(chain["simtel"], telescope_id)
    native_row = {int(number): i for i, number in enumerate(native["event"])}
    numbers, s_samp, n_samp, s_pe, n_pe, s_trig, n_trig = [], [], [], [], [], [], []
    sim_numbers = {sim_event_number(event_id) for event_id in sim_samples}
    for event_id in sorted(sim_samples):
        number = sim_event_number(event_id)
        row = native_row.get(number)
        if row is None or native["readout_index"][row] < 0 or event_id not in sim_pe:
            continue
        numbers.append(number)
        s_samp.append(sim_samples[event_id][1])
        n_samp.append(native["samples"][native["readout_index"][row]].astype(float))
        s_pe.append(sim_pe[event_id].astype(float))
        n_pe.append(native["pe_pixel"][row].astype(float))
        s_trig.append(True)
        n_trig.append(bool(native["triggered"][row]))
    # Native events that sim_telarray did not write (not triggered in sim).
    native_only = [
        int(number)
        for i, number in enumerate(native["event"])
        if int(number) not in sim_numbers and bool(native["triggered"][i])
    ]
    sim_only = sorted(sim_numbers - {int(n) for n in native["event"]})
    return {
        "numbers": np.array(numbers, dtype=int),
        "sim_samples": np.array(s_samp),
        "native_samples": np.array(n_samp),
        "sim_pe": np.array(s_pe),
        "native_pe": np.array(n_pe),
        "sim_triggered": np.array(s_trig, dtype=bool),
        "native_triggered": np.array(n_trig, dtype=bool),
        "native_events": int(len(native["event"])),
        "sim_events": int(len(sim_samples)),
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
    num = np.asarray(numerator, dtype=float)
    den = np.asarray(denominator, dtype=float)
    k = len(num)
    if k < 2 or den.sum() <= 0:
        raise ValueError("a ratio needs at least two events with a positive reference")
    ratio = num.sum() / den.sum()
    residual = num - ratio * den
    se = math.sqrt(k / (k - 1) * np.sum(residual**2)) / den.sum()
    return float(ratio - 1.0), float(se)


def limit_exceeded(value: float, se: float, floor: float, sigma: float = SIGMA) -> int:
    """1 if |value| > max(floor, sigma se), else 0."""
    return int(abs(value) > max(floor, sigma * se))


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


def paired_difference(reference, candidate) -> tuple[float, float, float]:
    """Mean of candidate - reference over events, its standard deviation and its standard error."""
    diff = np.asarray(candidate, dtype=float) - np.asarray(reference, dtype=float)
    return mean_se(diff)


def time_bias_exceeded(mean: float, se: float) -> int:
    return limit_exceeded(mean, se, TIME_BIAS_FLOOR_NS)


def write_blocked(
    root: Path, metrics: dict, details: dict, error: BaseException
) -> None:
    """Record a blocked or failed case: metrics so far, and the reason (never a silent pass)."""
    details["blocked"] = str(error)[:800]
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
    }
    if extra:
        details.update(extra)
    return details


__all__ = [
    "Setup",
    "base_parser",
    "setup_from_args",
    "camera_config_path",
    "atmosphere_file",
    "export_model",
    "make_photons",
    "run_native",
    "run_simtel",
    "read_eventio",
    "telescope_events",
    "read_native",
    "sim_photoelectrons",
    "sim_event_number",
    "run_chain",
    "aligned_events",
    "clustered_ratio_bias",
    "limit_exceeded",
    "mean_se",
    "pixel_ratio_stats",
    "binomial_z",
    "pedestal_summary",
    "paired_difference",
    "time_bias_exceeded",
    "write_blocked",
    "collect_details",
]
