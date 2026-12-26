"""SITE-NSB-02 / SITE-NSB-08: folding of an NSB spectrum with the telescope response.

    python -m obdeect_validation.adapters.site_nsb_spectrum --check folding|moon \
        --telescope LSTN-01 --site North --config-dir cfg/model/8.0.0

Reference: sim_telarray testeff on the sim_telarray configuration files of the telescope
(p.e. per m^2 ns sr, with -teltrans 1). Candidate: simtools CameraEfficiencyCalculator,
sum(nsb_detected) / telescope_transmission, the sum behind its NSB pixel rate. Both fold the
spectrum as given (testeff "at La Palma obs.") x mirror reflectivity x camera filter x light guide
x quantum efficiency. The calculator's pixel rate applies no zenith or altitude correction; the
testeff correction at 20 deg is recorded (site_correction). Mirror area and pixel solid angle are
not part of the folding (SITE-NSB-01 covers the pixel rate in the camera).

testeff has no two-dimensional (wavelength, angle) tables: they are averaged here with the photon
incidence-angle distribution of the model. A dual-mirror telescope without a mirror list gets one
round mirror of the primary diameter, a quarter diameter off axis; it enters only the light-guide angle weighting.

--check folding: calculator / testeff - 1 for the site reference spectrum (B&E).
--check moon: the spectra nsb_spectrum 1.0.0 (B&E dark) and 2.0.0 (skycalc with moon) of the
site; (moon / dark)_calculator / (moon / dark)_testeff - 1.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.table import Table

from obdeect_validation.adapters import common

MODEL_VERSION = "8.0.0"
ZENITH_DEG = 20.0
TESTEFF = Path("/workdir/simulation_software/sim_telarray/bin/testeff")
NSB_SUM = re.compile(
    r"NSB sum at site\s*=\s*([0-9.eE+-]+).*?at La Palma obs\.\s*=\s*([0-9.eE+-]+)"
)


def cfg_values(config_dir: Path, telescope: str) -> dict:
    """Array-wide (CTAO.cfg) and telescope settings; the telescope ones take precedence."""
    values = {}
    lines = []
    for name in ("CTAO.cfg", f"CTAO-{telescope}.cfg"):
        lines += (config_dir / name).read_text(errors="replace").splitlines()
    for line in lines:
        match = re.match(r"\s*([A-Za-z_0-9]+)\s*=\s*(.*?)\s*(?:%.*)?$", line)
        if match:
            values[match.group(1).lower()] = match.group(2)
    return values


def production(models: Path, name: str) -> dict:
    path = models / "productions" / MODEL_VERSION
    return json.loads((path / f"{name}.json").read_text())


def parameter(models: Path, telescope: str, name: str):
    """Value of a telescope parameter of the 8.0.0 production (telescope over design model)."""
    telescope_production = production(models, telescope)
    design = telescope_production["design_model"][telescope]
    for element in (telescope, design):
        version = production(models, element)["parameters"].get(element, {}).get(name)
        if version is not None:
            path = models / "model_parameters" / element / name
            return json.loads((path / f"{name}-{version}.json").read_text())["value"]
    return None


def one_dimensional(path: Path, distribution: Path, output: Path) -> Path:
    """path itself, or the angle average of a two-dimensional (RPOL) table."""
    lines = path.read_text(errors="replace").splitlines()
    header = [line for line in lines if line.startswith("ANGLE=")]
    if not header:
        return path
    angles = np.array([float(v) for v in header[0].split()[1:]])
    weights = Table.read(distribution, format="ascii.ecsv")
    at = np.asarray(weights["incidence_angle"], dtype=float)
    weight = np.asarray(weights["fraction"], dtype=float)
    rows = []
    for line in lines:
        fields = line.split()
        if not fields or line.startswith(("#", "ANGLE=")):
            continue
        values = np.array([float(v) for v in fields[1 : 1 + angles.size]])
        mean = np.sum(weight * np.interp(at, angles, values)) / np.sum(weight)
        rows.append(f"{fields[0]} {mean:.8g}")
    output.write_text("\n".join(rows) + "\n")
    return output


def write_nsb(ecsv: Path, output: Path) -> Path:
    """testeff NSB file: wavelength [nm], unused, flux [10^9 ph / (m^2 s sr nm)]."""
    table = Table.read(ecsv, format="ascii.ecsv")
    wavelength, flux = table[table.colnames[0]], table[table.colnames[1]]
    output.write_text(
        "".join(f"{w:.8g} {f:.8g} {f:.8g}\n" for w, f in zip(wavelength, flux))
    )
    return output


def nsb_file(models: Path, site: str, name: str, version: str) -> Path:
    directory = models / "model_parameters" / f"OBS-{site}" / name
    return directory / f"{name}-{version}.ecsv"


def testeff_sum(root: Path, args, spectrum: Path, label: str) -> tuple[float, float]:
    """(at site, spectrum as given) NSB sums printed by testeff."""
    config_dir = args.config_dir.resolve()
    cfg = cfg_values(config_dir, args.telescope)
    models = common.models_root()
    work = root / f"testeff-{label}"
    work.mkdir(exist_ok=True)

    def table(key: str, weighting: str) -> str:
        path = config_dir / cfg[key]
        found = sorted(config_dir.glob(f"{weighting}-*.ecsv"))
        return str(
            one_dimensional(path, found[0] if found else None, work / f"{key}.dat")
        )

    dual = int(cfg["mirror_class"]) == 2
    focal = float(cfg["focal_length"]) / 100.0
    mirror_list = cfg.get("mirror_list", "none")
    if mirror_list == "none":
        diameter = float(parameter(models, args.telescope, "primary_mirror_diameter"))
        mirrors = work / "one-mirror.dat"
        # off axis: testeff weights the light-guide angles by the mirror radius (0/0 at r = 0)
        mirrors.write_text(f"{25 * diameter} 0 {100 * diameter} {100 * focal} 0\n")
    else:
        mirrors = config_dir / mirror_list
    correction = min(
        config_dir.glob("correct_nsb_spectrum_to_telescope_altitude-*.dat")
    )
    altitude = 2156.0 if args.site == "North" else 2147.0
    argv = [
        TESTEFF,
        f"-I{config_dir}",
        "-nm",
        "-nsb-extra",
        "-fnsb",
        spectrum,
        "-fatm-sc",
        correction,
        "-alt",
        altitude,
        "-fatm",
        config_dir / cfg["atmospheric_transmission"],
        "-flen",
        focal,
        "-fmir",
        mirrors,
        "-fref",
        table("mirror_reflectivity", "primary_mirror_incidence_angle"),
        "-teltrans",
        1.0,
        "-camtrans",
        cfg["camera_transmission"],
        "-fflt",
        table("camera_filter", "camera_filter_photon_incident_angle"),
        "-fang",
        min(config_dir.glob("lightguide_efficiency_vs_incidence_angle-*.dat")),
        "-fqe",
        config_dir / cfg["quantum_efficiency"],
    ]
    if cfg.get("lightguide_efficiency_vs_wavelength", "none") != "none":
        argv += ["-fwl", config_dir / cfg["lightguide_efficiency_vs_wavelength"]]
    if dual:
        argv += [
            "-m2",
            "-fref2",
            table("secondary_mirror_reflectivity", "secondary_mirror_incidence_angle")
            if "secondary_mirror_reflectivity" in cfg
            else table_from(config_dir, work),
        ]
    # The atmospheric profile only converts Xmax for the Cherenkov columns, not the NSB sum.
    profile = common.REFERENCE / "cfg/CTA/atmprof_ecmwf_north_winter_fixed.dat"
    argv += [200, 1000, 300, profile, ZENITH_DEG]
    log = work / "testeff.log"
    common.command([str(a) for a in argv], log, cwd=common.REFERENCE)
    found = NSB_SUM.findall(log.read_text(errors="replace"))
    if not found:
        raise RuntimeError(f"testeff printed no NSB sum; see {log}")
    site, as_given = found[-1]
    return float(site), float(as_given)


def table_from(config_dir: Path, work: Path) -> str:
    """Secondary-mirror reflectivity file of the configuration directory."""
    path = min(config_dir.glob("secondary_mirror_reflectivity-*.dat"))
    weights = min(config_dir.glob("secondary_mirror_incidence_angle-*.ecsv"))
    return str(one_dimensional(path, weights, work / "secondary.dat"))


def calculator_sum(root: Path, args, spectrum: Path, label: str) -> float:
    from simtools.camera.camera_efficiency import CameraEfficiency
    from simtools.runtime.context import RunContext

    config = {
        "model_version": MODEL_VERSION,
        "site": args.site,
        "telescope": args.telescope,
        "zenith_angle": ZENITH_DEG * u.deg,
        "azimuth_angle": 0.0 * u.deg,
        "nsb_spectrum": str(spectrum),
    }
    efficiency = CameraEfficiency(
        label,
        config,
        "NSB",
        context=RunContext.from_arguments({"output_path": str(root / "simtools")}),
    )
    efficiency.simulate()
    efficiency.analyze(export=False, force=True)
    transmission = efficiency.telescope_model.get_parameter_value(
        "telescope_transmission"
    )[0]
    return float(np.sum(efficiency._results["nsb_detected"])) / float(transmission)


def analyse(root: Path, args):
    import os

    os.environ.setdefault(
        "SIMTOOLS_SIMULATION_MODELS_PATH", str(common.models_root().parent)
    )
    models = common.models_root()
    if args.check == "folding":
        spectra = {
            "reference": nsb_file(models, args.site, "nsb_reference_spectrum", "1.0.0")
        }
    else:
        spectra = {
            "dark": nsb_file(models, args.site, "nsb_spectrum", "1.0.0"),
            "moon": nsb_file(models, args.site, "nsb_spectrum", "2.0.0"),
        }
    metrics, values = {}, {}
    for label, ecsv in spectra.items():
        site_sum, reference = testeff_sum(
            root, args, write_nsb(ecsv, root / f"nsb-{label}.dat"), label
        )
        metrics[f"nsb_{label}_site_correction_testeff"] = site_sum / reference - 1.0
        candidate = calculator_sum(root, args, ecsv, label)
        values[label] = (candidate, reference)
        metrics[f"nsb_{label}_pe_sum_testeff"] = reference
        metrics[f"nsb_{label}_pe_sum_calculator"] = candidate
        metrics[f"nsb_{label}_relative_difference"] = candidate / reference - 1.0
    if args.check == "moon":
        metrics["moon_over_dark_testeff"] = values["moon"][1] / values["dark"][1]
        metrics["moon_over_dark_calculator"] = values["moon"][0] / values["dark"][0]
        metrics["moon_over_dark_relative_difference"] = (
            metrics["moon_over_dark_calculator"] / metrics["moon_over_dark_testeff"]
            - 1.0
        )
    details = {
        "spectra": {k: v.name for k, v in spectra.items()},
        "zenith_deg": ZENITH_DEG,
    }
    return metrics, details


def _add_arguments(parser):
    parser.add_argument("--check", choices=("folding", "moon"), required=True)
    parser.add_argument("--telescope", required=True)
    parser.add_argument("--site", required=True)
    parser.add_argument("--config-dir", type=Path, required=True)


if __name__ == "__main__":
    common.results_main(analyse, "SITE-NSB-02/08: NSB spectral folding", _add_arguments)
