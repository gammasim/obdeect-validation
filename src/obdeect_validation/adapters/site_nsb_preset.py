"""SITE-NSB-04: NSB pixel rate from the obdeect night-sky source preset vs nsb_pixel_rate.

Night-sky photons (obdeect sources night-sky, sky frame) with the B&E reference spectrum of the
site and its integral rate, 200-999 nm, are propagated (zero optical depth), ray traced by obdeect
through the telescope model, converted with obdeect stream to-simtel and recorded by the
sim_telarray camera (NSB of sim_telarray off). The pixel rate is

    detected photoelectrons / (events x number of camera pixels x 1 ns photon window)

and is compared with the model parameter nsb_pixel_rate (mean over pixels) that the camera
simulation takes as input. The standard error is the counting error of the photoelectrons.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from astropy.table import Table

from obdeect_validation.adapters import chain_optics as chain
from obdeect_validation.adapters import chain_showers as cs
from obdeect_validation.adapters import common, night_sky_camera, site_nsb_spectrum
from obdeect_validation.adapters import obdeect_cli as cli
from obdeect_validation.adapters import source_comparison as sc

SEED = 20261226
EVENTS = 200
#: Covers the camera field of view (radius 2.3 deg for LST-1) with margin.
VIEWCONE_DEG = 4.0
RADIUS_M = 15.0
WINDOW_NS = 1.0
ZENITH_DEG, AZIMUTH_DEG = 0, 0


def sky_spectrum(ecsv: Path, output: Path) -> float:
    """Write wavelength / photon flux at 200-999 nm; returns the rate [ph / (sr ns cm^2)]."""
    table = Table.read(ecsv, format="ascii.ecsv")
    wavelength = np.asarray(table[table.colnames[0]], dtype=float)
    flux = np.asarray(table[table.colnames[1]], dtype=float)  # 1 / (nm ns sr m^2)
    grid = np.arange(200.0, 1000.0)
    values = np.interp(grid, wavelength, flux, left=0.0, right=0.0)
    output.write_text("".join(f"{w:g} {v:.8g}\n" for w, v in zip(grid, values)))
    return float(np.trapezoid(values, grid)) * 1e-4


def analyse(root: Path, args):
    models = common.models_root()
    config = args.config.resolve()
    config_dir = config.parent
    array_text = config.read_text()
    altitude = float(chain.cfg_value(array_text, "altitude"))
    cfg_text = (config_dir / f"CTAO-{args.telescope}.cfg").read_text()
    spectrum = root / "nsb-spectrum.dat"
    rate = sky_spectrum(
        site_nsb_spectrum.nsb_file(
            models, args.site, "nsb_reference_spectrum", "1.0.0"
        ),
        spectrum,
    )
    photons = round(sc.night_sky_photons(rate, VIEWCONE_DEG, RADIUS_M, WINDOW_NS))
    native, propagated, traced = (
        root / "night.gst",
        root / "propagated.gst",
        root / "traced.gst",
    )
    model, iact = root / "telescope.model", root / "candidate.iact"
    common.command(
        cli.obdeect(
            "sources",
            "run",
            "night-sky",
            observation_level=f"{altitude:g}",
            atmosphere_id="1",
            seed=str(SEED),
            events=str(EVENTS),
            photons=str(photons),
            spectrum=f"table:{spectrum}",
            pulse=sc.NIGHT_PULSE,
            bunch_size="1",
            viewcone_deg=str(VIEWCONE_DEG),
            telescope_position="0,0,0",
            telescope_radius=str(RADIUS_M),
            o=str(native),
        ),
        root / "sources.log",
    )
    common.command(
        cli.propagation_run(
            native,
            propagated,
            transmission=chain.propagation_table(root),
            pathlen="0",
            site_altitude=f"{altitude:g}",
            seed=SEED,
            mode="weighted",
        ),
        root / "propagate.log",
    )
    native.unlink()
    common.command(
        cli.compile_model(
            model, args.telescope, "8.0.0", seed=SEED, zenith_deg=ZENITH_DEG
        ),
        root / "compile.log",
    )
    common.command(
        cli.trace_stream(
            model,
            propagated,
            traced,
            seed=SEED,
            threads=2,
            telescopes="1",
            pointing_zenith_deg=ZENITH_DEG,
            pointing_azimuth_deg=AZIMUTH_DEG,
            telescope_transmission="full",
        ),
        root / "trace.log",
    )
    propagated.unlink()
    mirror_class = chain.camera_class(cfg_text)
    common.command(
        cli.obdeect(
            "stream",
            "to-simtel",
            camera_map=chain.camera_map(
                root, chain.camera_rotation_deg(config_dir, cfg_text), mirror_class
            ),
            bypass_optics=str(2 if mirror_class == 2 else 1),
            o=iact,
            extra=[traced],
        ),
        root / "to-simtel.log",
    )
    traced.unlink()
    # Zero optical depth below every emission height (the sky sphere reaches below the site).
    table = common.write_zero_depth_table(
        root, chain.UNIT_ATMOSPHERE, bottom_m=altitude - 20.0, name="unit-camera.dat"
    )
    output = cs.simulate(
        root,
        iact,
        "camera",
        bypass=chain.bypass_from_log(root / "to-simtel.log"),
        config=str(config),
        extra=[
            "-I" + str(config_dir),
            "-DTELESCOPE=1",
            "-C",
            "maximum_telescopes=1",
            "-C",
            "trigger_telescopes=1",
            "-C",
            f"atmospheric_transmission={table}",
            "-C",
            "nsb_scaling_factor=0",
        ],
        zenith=ZENITH_DEG,
        azimuth=AZIMUTH_DEG,
        altitude=f"{altitude:g}",
    )
    # No trigger is expected for a 1 ns sky flash: the p.e. are taken from the run statistics.
    statistics = night_sky_camera.photon_statistics(root / "camera.log")
    if "Detected" not in statistics:
        raise RuntimeError(f"no photon statistics of sim_telarray in {output}")
    detected = float(statistics["Detected"])
    production = json.loads(
        (models / "productions/8.0.0" / f"{args.telescope}.json").read_text()
    )
    pixels = int(site_nsb_spectrum.parameter(models, args.telescope, "camera_pixels"))
    model_rate = float(
        np.mean(site_nsb_spectrum.parameter(models, args.telescope, "nsb_pixel_rate"))
    )
    scale = pixels * WINDOW_NS * EVENTS
    measured = detected / scale
    metrics = {
        "preset_pixel_rate_ghz": measured,
        "model_nsb_pixel_rate_ghz": model_rate,
        "preset_over_model_rate_minus_one": measured / model_rate - 1.0,
        # counting error of the detected photoelectrons
        "preset_over_model_rate_minus_one_se": measured
        / math.sqrt(detected)
        / model_rate,
        "detected_photoelectrons": int(detected),
    }
    details = {
        "spectrum_rate_ph_per_sr_ns_cm2": rate,
        "photons_per_event": photons,
        "pixels": pixels,
        "design_model": production["design_model"][args.telescope],
    }
    return metrics, details


def _add_arguments(parser):
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--telescope", default="LSTN-01")
    parser.add_argument("--site", default="North")


if __name__ == "__main__":
    common.results_main(
        analyse, "SITE-NSB-04: night-sky preset pixel rate", _add_arguments
    )
