"""Site NSB: zenith auto-scale (SITE-NSB-03) and dark-sky level (SITE-NSB-07).

SITE-NSB-03 compares the closed form X = (1 - 0.96 sin^2 z)^-1/2, scale = ((1-a) + aX) exp(-e(X-1))
with the obdeect camera implementation (``obdeect.camera._core.nsb_autoscale``) for a checked
camera model given with ``--camera-model``. Without a camera model only the formula is evaluated
(the obdeect metric is then absent and the case reports it as blocked).

SITE-NSB-07 integrates the model's NSB reference spectrum over 300-600 nm and compares it with the
La Palma LONS value (record only). The spectrum files are in 1e9 / (nm s sr m2) units.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common

# LSTN-01 zenith auto-scale coefficients [a, e] (obdeect camera tests; model 8.0.0 values
# for LSTN-01 in the camera model file are used when a camera model is supplied).
AUTOSCALE_EXAMPLE = (0.84, 0.29)
ZENITH_DEG = (0.0, 20.0, 40.0, 60.0, 80.0)
LONS_PHOTON_RATE = 1.75e12  # ph m^-2 s^-1 sr^-1, 300-600 nm
LONS_UNCERTAINTY = 0.4e12
DARK_BAND_NM = (300.0, 600.0)
SPECTRUM_UNIT_FACTOR = 1.0e9  # ECSV column unit: 1e9 / (nm s sr m2)


def autoscale_formula(zenith_rad, a: float, e: float):
    """Closed form of the zenith NSB auto-scale (same definition as obdeect)."""
    z = np.asarray(zenith_rad, dtype=float)
    s = np.sin(z)
    airmass = (1.0 - 0.96 * s * s) ** -0.5
    return ((1.0 - a) + a * airmass) * np.exp(-e * (airmass - 1.0))


def obdeect_autoscale(camera_model: Path, zenith_rad):
    """Auto-scale from obdeect for a checked camera model file (needs obdeect camera)."""
    from obdeect.camera import _core
    from obdeect.camera import model as camera_model_module

    checked = camera_model_module.load(camera_model)
    return np.asarray([_core.nsb_autoscale(checked, float(z)) for z in zenith_rad])


def read_spectrum(path: Path):
    """(wavelength nm, differential photon rate in 1e9/(nm s sr m2)) from an NSB ECSV spectrum."""
    lines = [
        line
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    data = np.asarray(
        [[float(v) for v in line.split()[:2]] for line in lines[1:]], dtype=float
    )
    return data[:, 0], data[:, 1]


def band_integral_photon_rate(wavelength_nm, rate, band=DARK_BAND_NM) -> float:
    """Integral of the differential rate over a band, in ph m^-2 s^-1 sr^-1 (trapezoid)."""
    lo, hi = band
    grid = np.linspace(lo, hi, 3001)
    values = np.interp(grid, wavelength_nm, rate)
    return float(np.trapezoid(values, grid)) * SPECTRUM_UNIT_FACTOR


def main() -> None:
    common.results_main(
        _analyse,
        "SITE-NSB-03 / SITE-NSB-07: zenith auto-scale and dark-sky level",
        add_arguments=_arguments,
    )


def _arguments(parser):
    parser.add_argument(
        "--camera-model",
        type=Path,
        default=None,
        help="checked obdeect camera model (JSON) for the obdeect comparison",
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="sim_telarray CTAO.cfg of the telescope; exports the native camera model",
    )
    parser.add_argument("--telescope", default="LSTN-01")
    parser.add_argument("--site", default="North")
    parser.add_argument("--model-version", default="8.0.0")
    parser.add_argument("--a", type=float, default=AUTOSCALE_EXAMPLE[0])
    parser.add_argument("--e", type=float, default=AUTOSCALE_EXAMPLE[1])


def export_camera_model(
    config: Path, telescope: str, site: str, model_version: str, out: Path
) -> dict:
    """Export the native obdeect camera model of a telescope with camera_common.export_model."""
    from obdeect_validation.adapters import camera_common as cc

    setup = cc.Setup(
        telescope=telescope,
        model_version=model_version,
        site=site,
        config=Path(config),
        telescope_id=1,
        focal_length_m=0.0,
        events=1,
        photons=1,
        pulse_mean_ns=1.0,
        leds_fraction=0.0,
        seed=1,
        zenith_deg=20.0,
        pedestal_samples=slice(0, 1),
        window=slice(0, 1),
        models_root=common.models_root(),
        candidate_binary="",
    )
    return cc.export_model(setup, out)


def _analyse(root: Path, args):
    import json as _json

    models = common.models_root()
    zeniths = np.deg2rad(np.asarray(ZENITH_DEG))
    details = {
        "reference_class": "analytic (formula) vs obdeect implementation",
        "zenith_deg": list(ZENITH_DEG),
    }
    camera_model = args.camera_model
    if args.config is not None:
        camera_model = root / "camera-model.json"
        details["export"] = export_camera_model(
            args.config, args.telescope, args.site, args.model_version, camera_model
        )
    a, e = args.a, args.e
    if camera_model is not None:
        electronics = _json.loads(Path(camera_model).read_text(encoding="utf-8"))[
            "electronics"
        ]
        if "nsb_autoscale_airmass" in electronics:
            a, e = (float(v) for v in electronics["nsb_autoscale_airmass"])
            details["coefficients_source"] = (
                "camera model electronics.nsb_autoscale_airmass"
            )
    else:
        details["coefficients_source"] = "command line defaults (no camera model)"
    formula = autoscale_formula(zeniths, a, e)
    metrics = {"autoscale_formula_at_zenith_20deg": float(formula[1])}
    details.update({"coefficients": {"a": a, "e": e}, "formula": formula.tolist()})
    if camera_model is not None:
        obd = obdeect_autoscale(camera_model, zeniths)
        metrics["obdeect_minus_formula_max_abs"] = float(np.max(np.abs(obd - formula)))
        details["obdeect"] = obd.tolist()
        details["camera_model"] = str(camera_model)
        details["camera_model_sha256"] = common.sha256(camera_model)
    for site in ("OBS-North", "OBS-South"):
        wl, rate = read_spectrum(
            next(
                (models / "model_parameters" / site / "nsb_reference_spectrum").glob(
                    "nsb_reference_spectrum-*.ecsv"
                )
            )
        )
        photon_rate = band_integral_photon_rate(wl, rate)
        key = site.split("-")[1].lower()
        metrics[f"{key}_dark_band_photon_rate"] = photon_rate
        metrics[f"{key}_dark_band_over_lons"] = photon_rate / LONS_PHOTON_RATE
        details[f"{key}_lons_deviation_sigma"] = (
            photon_rate - LONS_PHOTON_RATE
        ) / LONS_UNCERTAINTY
    return metrics, details


if __name__ == "__main__":
    main()
