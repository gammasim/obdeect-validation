"""SITE-ATM-06 / SITE-ATM-12: seasonal molecular profiles, extinction and shower response.

The models ship one MODTRAN transmission table per site and no seasonal tables. The seasonal
molecular extinction is therefore built here from the ECMWF seasonal profiles distributed with
sim_telarray (atmprof_ecmwf_<site>_<season>_fixed.dat): Rayleigh scattering only,
tau(lambda, h) = tau_R(lambda) (p(H2) - p(h)) / 1013.25 hPa, on the grid and observation level H2
of the North model table (the showers are North showers, also for the South profiles),
200-999 nm. Ozone, NO2 and aerosols are not included.

Checks:
- extinction (G-ANA): obdeect TransmissionTable.optical_depth at every table node against the
  formula evaluated directly, and between nodes against the independent numpy interpolation;
- shower response: the same CORSIKA photons through (a) sim_telarray with the seasonal table and
  (b) obdeect propagation with that table followed by sim_telarray with a zero-depth table.
  season_<site>_<season>_over_winter is (pe_season / pe_winter)_obdeect /
  (pe_season / pe_winter)_sim_telarray - 1, over the showers triggered in all four runs, with the
  paired shower-cluster standard error.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import atmosphere_chain as chain
from obdeect_validation.adapters import chain_showers as cs
from obdeect_validation.adapters import common, site_atmosphere
from obdeect_validation.adapters import obdeect_cli as cli

SHOWERS = common.VALIDATION / "inputs/gamma-20deg-100-3000GeV-100showers.iact"
MODEL_TABLES = {
    "north": "OBS-North/atmospheric_transmission/atmospheric_transmission-2.0.0.ecsv",
}
SEASONS = {"north": ("winter", "summer", "intermediate"), "south": ("winter", "summer")}
SEED = 20261226


def profile_path(site: str, season: str) -> Path:
    return common.REFERENCE / f"cfg/CTA/atmprof_ecmwf_{site}_{season}_fixed.dat"


def read_pressure(path: Path):
    """(altitude [m], pressure [hPa]) of a CORSIKA atmprof file."""
    rows = [
        [float(v) for v in line.split()]
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    data = np.asarray([row[:6] for row in rows])
    return data[:, 0] * 1000.0, data[:, 5]


def rayleigh_table(grid: dict, altitude_m, pressure) -> dict:
    """Molecular (Rayleigh) optical depth table on the altitude grid of a model table, at every
    integer wavelength 200-999 nm (the CORSIKA Cherenkov band starts below the model table)."""
    wavelength = np.arange(200.0, 1000.0)

    def p(h):
        return np.exp(np.interp(h, altitude_m, np.log(np.maximum(pressure, 1e-30))))

    column = (p(grid["h2_m"]) - p(grid["altitude_m"])) / site_atmosphere.RAYLEIGH_P0_HPA
    tau = site_atmosphere.rayleigh_tau_standard(wavelength)[:, None] * column[None, :]
    return {**grid, "wavelength_nm": wavelength, "tau": tau}


def extinction_errors(table: dict, path: Path) -> tuple[float, float]:
    """Largest |obdeect - reference| optical depth at the nodes and between them."""
    from obdeect.propagation import TransmissionTable

    obdeect = TransmissionTable(str(path), table["h2_m"])
    heights = table["altitude_m"]
    between = 0.5 * (heights[1:] + heights[:-1])
    node_error = between_error = 0.0
    for index in range(0, table["wavelength_nm"].size, 10):
        wl = table["wavelength_nm"][index]
        for h, reference, is_node in (
            (heights, table["tau"][index], True),
            (between, site_atmosphere.numpy_optical_depth(table, wl, between), False),
        ):
            value = np.asarray(obdeect.optical_depth(np.full(h.size, wl), h))
            error = float(np.max(np.abs(value - reference)))
            if is_node:
                node_error = max(node_error, error)
            else:
                between_error = max(between_error, error)
    return node_error, between_error


def pe_per_telescope(path) -> dict:
    """(shower, telescope) -> photoelectrons of the camera events of a sim_telarray file."""
    return {
        (int(key), int(tel)): float(value["n_pe"])
        for key, event in cs.camera_events(path).items()
        for tel, value in event.get("photoelectrons", {}).items()
    }


def run_season(work: Path, native: Path, band, table_path: Path, site_altitude: float):
    """sim_telarray (seasonal table) and obdeect + sim_telarray (zero table) on the same photons."""
    text = table_path.read_text(encoding="utf-8")
    zero = work / "zero-transmission.dat"
    zero.write_text(chain.zero_table(text), encoding="utf-8")
    propagated = work / "propagated.gst"
    common.command(
        cli.propagation_run(
            native,
            propagated,
            transmission=table_path,
            site_altitude=site_altitude,
            pathlen=chain.PATHLEN_M,
            seed=SEED,
            mode="weighted",
            wavelength_interpolation="floor",
            wavelength_range=band,
        ),
        work / "propagate.log",
    )
    candidate_input = work / "propagated.iact"
    common.command(cli.to_simtel(propagated, candidate_input), work / "to-simtel.log")
    propagated.unlink()
    direct = cs.simulate(
        work,
        SHOWERS,
        "direct",
        bypass=0,
        extra=["-C", f"atmospheric_transmission={table_path}"],
    )
    candidate = cs.simulate(
        work,
        candidate_input,
        "candidate",
        bypass=0,
        extra=["-C", f"atmospheric_transmission={zero}"],
    )
    candidate_input.unlink()
    return pe_per_telescope(direct), pe_per_telescope(candidate)


def season_response(candidate_s, candidate_w, reference_s, reference_w):
    """(value, se, n showers) of the ratio of seasonal pe ratios; clusters = showers."""
    keys = sorted(
        set(candidate_s) & set(candidate_w) & set(reference_s) & set(reference_w)
    )
    showers = sorted({k[0] // 100 for k in keys})
    sums = np.zeros((4, len(showers)))
    index = {s: i for i, s in enumerate(showers)}
    for key in keys:
        for row, data in enumerate(
            (candidate_s, candidate_w, reference_s, reference_w)
        ):
            sums[row, index[key[0] // 100]] += data[key]
    value, se = gates.paired_ratio_difference(*sums)
    return value, se, len(showers)


def analyse(root: Path, args):
    models = common.models_root() / "model_parameters"
    seasons = {
        "north-summer-winter": {"north": ("winter", "summer")},
        "all": SEASONS,
    }[args.profiles]
    native = root / "showers.gst"
    common.command(
        cli.from_corsika(SHOWERS), root / "from-corsika.log", stdout_file=native
    )
    band = chain.cherenkov_band(
        SHOWERS.with_suffix(".corsika.log").read_text(errors="replace")
    )
    metrics, details = {}, {"profiles": {}, "molecular_model": "Rayleigh only"}
    node_errors, between_errors = [], []
    for site, names in seasons.items():
        # The showers are North CORSIKA showers: every profile (also South) is applied on the
        # grid and observation level of the North model table.
        grid = site_atmosphere.read_ecsv_table(models / MODEL_TABLES["north"])
        events = {}
        for season in names:
            work = root / f"{site}-{season}"
            work.mkdir(exist_ok=True)
            table = rayleigh_table(grid, *read_pressure(profile_path(site, season)))
            path = site_atmosphere.write_dat(table, work / "molecular.dat")
            node, between = extinction_errors(table, path)
            node_errors.append(node)
            between_errors.append(between)
            events[season] = run_season(work, native, band, path, args.site_altitude)
            tau400 = site_atmosphere.numpy_optical_depth(table, 400.0, 10000.0)
            details["profiles"][f"{site}-{season}"] = {
                "file": profile_path(site, season).name,
                "sha256": common.sha256(profile_path(site, season)),
                "tau_400nm_to_10km": float(tau400),
                "camera_images_reference": len(events[season][0]),
                "camera_images_candidate": len(events[season][1]),
            }
        for season in names:
            if season == "winter":
                continue
            value, se, n = season_response(
                events[season][1],
                events["winter"][1],
                events[season][0],
                events["winter"][0],
            )
            key = f"season_{site}_{season}_over_winter"
            metrics[key] = value
            metrics[f"{key}_se"] = se
            metrics[f"{key}_showers"] = n
            reference_change = sum(events[season][0].values()) / sum(
                events["winter"][0].values()
            )
            metrics[f"{site}_{season}_pe_over_winter_reference"] = reference_change
    native.unlink()
    metrics["extinction_node_max_error"] = max(node_errors)
    metrics["extinction_between_nodes_max_error"] = max(between_errors)
    return metrics, details


def _add_arguments(parser):
    parser.add_argument(
        "--profiles", choices=("north-summer-winter", "all"), required=True
    )
    parser.add_argument("--site-altitude", type=float, default=chain.SITE_ALTITUDE_M)


if __name__ == "__main__":
    common.results_main(
        analyse, "SITE-ATM-06/12: seasonal molecular profiles", _add_arguments
    )
