"""Site atmosphere: transmission tables at telescope heights, Patat check, aerosol pairs, response helper.

Pure functions first (table reading and writing, independent interpolation, Rayleigh and Patat
reference, aerosol table generator, differential-response combination). obdeect is imported only
inside the analysis functions. The chain execution for the differential response runs through
``run_variant_pair`` (needs the container for obdeect/sim_telarray chains).
"""

from __future__ import annotations

import math
import re
import subprocess
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import common, site_geometry
from obdeect_validation.adapters import physics_constants as pc

# Rayleigh optical depth at standard pressure (1013.25 hPa), lambda in micrometre
# (Bucholtz 1995 form, as used for the vertical Rayleigh term of site tables).
RAYLEIGH_P0_HPA = 1013.25
MAG_PER_NEPER = 2.5 / math.log(10.0)
V_BAND_NM = 550.0
AEROSOL_ANGSTROM_EXPONENT = 1.39  # k proportional to lambda^-1.39 (La Silla power law)


def rayleigh_tau_standard(wavelength_nm):
    """Rayleigh vertical optical depth at 1013.25 hPa for wavelength(s) in nm."""
    lam = np.asarray(wavelength_nm, dtype=float) / 1000.0
    return 0.008569 * lam**-4 * (1.0 + 0.0113 * lam**-2 + 0.00013 * lam**-4)


# ---------------------------------------------------------------------------
# Transmission tables (ECSV model format <-> sim_telarray .dat format)
# ---------------------------------------------------------------------------


def read_ecsv_table(path: Path) -> dict:
    """Read an atmospheric_transmission ECSV table (wavelength nm, altitude km, extinction).

    Returns the observatory level H2 [m], the integer wavelengths [nm], the altitude levels H1 [m]
    and the optical depth matrix tau[wavelength, altitude] (vertical from H2).
    """
    table, meta = common.read_ecsv(path)
    match = re.search(r"H2=\s*([0-9.]+)\s*,\s*H1=", meta)
    if match is None:
        raise ValueError(f"{path}: no 'H2= ..., H1=' description in the table metadata")
    h2_km = float(match.group(1))
    columns = list(table)
    if columns != ["wavelength", "altitude", "extinction"]:
        raise ValueError(f"{path}: unexpected columns {columns}")
    data = np.column_stack([np.asarray(table[name], dtype=float) for name in columns])
    wavelengths = np.unique(data[:, 0])
    heights_km = np.unique(data[:, 1])
    tau = np.full((wavelengths.size, heights_km.size), np.nan)
    wl_index = np.searchsorted(wavelengths, data[:, 0])
    h_index = np.searchsorted(heights_km, data[:, 1])
    tau[wl_index, h_index] = data[:, 2]
    # The model table is ragged for short wavelengths (levels above a cut are absent). Only
    # wavelengths with the full altitude grid are kept; the number dropped is reported.
    complete = np.all(np.isfinite(tau), axis=1)
    return {
        "h2_m": h2_km * 1000.0,
        "wavelength_nm": wavelengths[complete],
        "altitude_m": heights_km * 1000.0,
        "tau": tau[complete],
        "source": str(path),
        "dropped_incomplete_wavelengths": int(np.sum(~complete)),
    }


def write_dat(table: dict, path: Path) -> Path:
    """Write the sim_telarray extinction-table format read by obdeect.TransmissionTable.

    Integer wavelengths only (obdeect accepts 0..999 nm); the header gives H2 and the H1 levels.
    """
    wavelengths = table["wavelength_nm"]
    if np.any(wavelengths != np.round(wavelengths)):
        raise ValueError("write_dat needs integer wavelengths")
    h1 = " ".join(f"{h / 1000.0:.4f}" for h in table["altitude_m"])
    lines = [f"# H2= {table['h2_m'] / 1000.0:.3f}, H1= {h1}"]
    for i, wavelength in enumerate(wavelengths):
        values = " ".join(f"{value:.8g}" for value in table["tau"][i])
        lines.append(f"{int(wavelength)} {values}")
    path = Path(path)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def numpy_optical_depth(table: dict, wavelength_nm, height_m):
    """Independent interpolation of the table: linear in wavelength between integer rows,
    linear in tau over log10(height) with tau = 0 at H2. Heights below H2 give 0."""
    wavelength = np.asarray(wavelength_nm, dtype=float)
    height = np.asarray(height_m, dtype=float)
    wl_grid = table["wavelength_nm"]
    h_grid = np.concatenate(([table["h2_m"]], table["altitude_m"]))
    tau_full = np.concatenate([np.zeros((wl_grid.size, 1)), table["tau"]], axis=1)
    per_row = np.empty(wavelength.shape + (h_grid.size,))
    clipped = np.clip(wavelength, wl_grid[0], wl_grid[-1])
    low = np.clip(np.floor(clipped).astype(int) - int(wl_grid[0]), 0, wl_grid.size - 1)
    high = np.clip(low + 1, 0, wl_grid.size - 1)
    frac = np.clip(clipped - wl_grid[low], 0.0, 1.0)
    per_row = (1.0 - frac)[..., None] * tau_full[low] + frac[..., None] * tau_full[high]
    out = np.empty(wavelength.shape + height.shape)
    flat_row = per_row.reshape(-1, h_grid.size)
    flat_h = height.reshape(-1)
    result = np.empty((flat_row.shape[0], flat_h.size))
    for i in range(flat_row.shape[0]):
        result[i] = pc.interp_log_height(np.maximum(flat_h, 1e-9), h_grid, flat_row[i])
    result[:, flat_h <= table["h2_m"]] = 0.0
    out[...] = result.reshape(wavelength.shape + height.shape)
    return out


# ---------------------------------------------------------------------------
# SITE-ATM-05 / SITE-ATM-16: telescope and illuminator platform heights
# ---------------------------------------------------------------------------


def telescope_transmission_numpy(
    table: dict, wavelength_nm: int, emission_m, telescope_m, airmass
):
    """exp(-|tau(emission) - tau(telescope)| * airmass) with the independent interpolation."""
    tau_e = numpy_optical_depth(table, wavelength_nm, emission_m)
    tau_t = numpy_optical_depth(table, wavelength_nm, telescope_m)
    return np.exp(-np.abs(tau_e - tau_t) * airmass)


def platform_altitude_metrics(
    table_path: Path, h2_m: float, telescope_altitudes_m, emission_m
):
    """Compare obdeect TransmissionTable with the numpy interpolation (SITE-ATM-05/16)."""
    from obdeect.propagation import TransmissionTable

    table = read_ecsv_table(table_path)
    # obdeect accepts integer wavelengths 0..999 nm; the 1000 nm row is outside the photon API.
    inside = table["wavelength_nm"] < 1000.0
    table = {
        **table,
        "wavelength_nm": table["wavelength_nm"][inside],
        "tau": table["tau"][inside],
    }
    dat_path = Path("site-transmission-table.dat")
    write_dat(table, dat_path)
    obdeect_table = TransmissionTable(str(dat_path), h2_m)
    wavelengths = np.array([350, 400, 450, 500, 550, 650, 800], dtype=np.int64)
    heights = np.asarray(emission_m, dtype=float)
    od_err = 0.0
    trans_err = 0.0
    telescope_err = 0.0
    samples = 0
    for telescope_m in telescope_altitudes_m:
        od_tel, od_focus = obdeect_table.telescope_depths(float(telescope_m), 0.0)
        for wl in wavelengths:
            ref_tel = numpy_optical_depth(table, wl, telescope_m)
            obd_tel = float(od_tel[int(wl)])
            telescope_err = max(telescope_err, abs(obd_tel - float(ref_tel)))
            for airmass in (1.0, 1.0 / math.cos(math.radians(20.0))):
                obd = np.asarray(
                    obdeect_table.transmission2(
                        np.full(heights.size, wl, dtype=np.float64),
                        heights,
                        np.full(heights.size, airmass),
                        np.full(heights.size, od_tel[int(wl)]),
                        np.full(heights.size, od_focus[int(wl)]),
                    )
                )
                ref = telescope_transmission_numpy(
                    table, wl, heights, telescope_m, airmass
                )
                trans_err = max(trans_err, float(np.max(np.abs(obd - ref))))
                samples += heights.size
            ref_od = numpy_optical_depth(table, wl, heights)
            obd_od = np.asarray(
                obdeect_table.optical_depth(
                    np.full(heights.size, wl, dtype=np.float64), heights
                )
            )
            od_err = max(od_err, float(np.max(np.abs(obd_od - ref_od))))
    return {
        "platform_count": len(telescope_altitudes_m),
        "emission_height_count": int(heights.size),
        "sample_count": int(samples),
        "max_optical_depth_absolute_error": od_err,
        "max_telescope_depth_absolute_error": telescope_err,
        "max_transmission_absolute_error": trans_err,
    }


# ---------------------------------------------------------------------------
# SITE-ATM-13: Patat et al. 2011 vertical extinction (record only)
# ---------------------------------------------------------------------------

PATAT_WAVELENGTH_NM = (332.5, 352.5, 402.5, 502.5, 597.5)
PATAT_MAG_2635 = (0.686, 0.526, 0.330, 0.156, 0.122)
PATAT_UNCERTAINTY_MAG = 0.01


def pressure_at(profile_altitude_km, profile_pressure_mbar, altitude_m: float) -> float:
    """Linear interpolation of the atmprof pressure [mbar] at an altitude [m]."""
    return float(
        np.interp(altitude_m / 1000.0, profile_altitude_km, profile_pressure_mbar)
    )


def patat_at_site(
    p_2635_mbar: float,
    p_2150_mbar: float,
    patat_mag_2635=PATAT_MAG_2635,
    wavelengths=PATAT_WAVELENGTH_NM,
):
    """Patat values moved from 2635 m to 2150 m: the Rayleigh term is scaled by the pressure ratio.

    tau_R(2635) = rayleigh_std(lambda) * P(2635)/P0; tau_R(2150) = tau_R(2635) * P(2150)/P(2635).
    The Patat total at 2150 m is Patat(2635) + (tau_R(2150) - tau_R(2635)).
    """
    out = []
    for wl, mag in zip(wavelengths, patat_mag_2635, strict=True):
        tau_r_2635 = float(rayleigh_tau_standard(wl)) * p_2635_mbar / RAYLEIGH_P0_HPA
        tau_r_2150 = tau_r_2635 * p_2150_mbar / p_2635_mbar
        out.append(mag + (tau_r_2150 - tau_r_2635) * MAG_PER_NEPER)
    return out


def vertical_extinction_mag(table: dict, wavelength_nm: float) -> float:
    """Vertical extinction from the observatory level to the top of the table [mag per airmass].

    Linear interpolation between the integer wavelength rows; top = last altitude level.
    """
    wl = table["wavelength_nm"]
    tau_top = table["tau"][:, -1]
    tau = float(np.interp(wavelength_nm, wl, tau_top))
    return tau * MAG_PER_NEPER


def patat_comparison(table: dict, p_2635: float, p_2150: float) -> dict:
    """Record-only comparison of the vertical extinction of a table with Patat et al. 2011."""
    expected = patat_at_site(p_2635, p_2150)
    rows = []
    for wl, patat_value in zip(PATAT_WAVELENGTH_NM, expected, strict=True):
        model = vertical_extinction_mag(table, wl)
        rows.append(
            {
                "wavelength_nm": wl,
                "model_mag": model,
                "patat_mag_at_2150m": patat_value,
                "difference_mag": model - patat_value,
            }
        )
    max_abs = max(abs(row["difference_mag"]) for row in rows)
    return {
        "rows": rows,
        "max_abs_difference_mag": max_abs,
        "patat_uncertainty_mag": PATAT_UNCERTAINTY_MAG,
    }


# ---------------------------------------------------------------------------
# SITE-ATM-14 (and SITE-ATM-11/12 inputs): aerosol / volcanic table pair generator
# ---------------------------------------------------------------------------


def aerosol_optical_depth(wavelength_nm, aerosol_tau_550: float) -> np.ndarray:
    """Aerosol optical depth tau(lambda) = tau_550 (lambda / 550 nm)^-1.39."""
    return (
        aerosol_tau_550
        * (np.asarray(wavelength_nm, dtype=float) / V_BAND_NM)
        ** -AEROSOL_ANGSTROM_EXPONENT
    )


def volcanic_tau_550_from_mag(delta_v_mag: float) -> float:
    """Optical depth at 550 nm of a +delta_v magnitude extinction increase in V."""
    return delta_v_mag / MAG_PER_NEPER


#: Scale height of the added aerosol + volcanic optical depth [m].
AEROSOL_SCALE_HEIGHT_M = 2000.0


def make_aerosol_pair(
    base: dict,
    out_dir: Path,
    delta_v_mag: float = 0.065,
    aerosol_tau_550: float = 0.02,
    scale_height_m: float = AEROSOL_SCALE_HEIGHT_M,
):
    """Write the reference table (A) and the table with the aerosol + volcanic term (B).

    The column of the added optical depth is distributed exponentially with height above H2 with
    scale_height_m (a stress profile, not a site model). Added in full at every level, it would
    all ramp up between H2 and the first level, 50 m above, and the telescope height would decide
    the response. Both
    tables are written in the sim_telarray .dat format with integer wavelengths.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    wl = base["wavelength_nm"]
    integer_wl = wl[(wl == np.round(wl)) & (wl <= 999)]
    keep = np.isin(wl, integer_wl)
    base_a = {**base, "wavelength_nm": wl[keep], "tau": base["tau"][keep]}
    added = aerosol_optical_depth(
        base_a["wavelength_nm"], aerosol_tau_550
    ) + aerosol_optical_depth(
        base_a["wavelength_nm"], volcanic_tau_550_from_mag(delta_v_mag)
    )
    height = np.clip(base_a["altitude_m"] - base_a["h2_m"], 0.0, None)
    profile = -np.expm1(-height / scale_height_m)
    perturbed = {**base_a, "tau": base_a["tau"] + added[:, None] * profile[None, :]}
    path_a = write_dat(base_a, out_dir / "table-a-reference.dat")
    path_b = write_dat(perturbed, out_dir / "table-b-aerosol-volcanic.dat")
    return (
        path_a,
        path_b,
        {
            "delta_v_mag": delta_v_mag,
            "aerosol_tau_550": aerosol_tau_550,
            "scale_height_m": scale_height_m,
            "added_tau_min": float(added.min()),
            "added_tau_max": float(added.max()),
        },
    )


# ---------------------------------------------------------------------------
# SITE-ATM-07: synthetic gray aerosol / cloud layer (stress table, no external data)
# ---------------------------------------------------------------------------

LAYER_HEIGHT_M = 5000.0
LAYER_TAU = 0.3


def make_layer_pair(
    base: dict, out_dir: Path, height_m: float = LAYER_HEIGHT_M, tau: float = LAYER_TAU
):
    """Write table A (base) and table B (base + gray layer: +tau for every level at or above height_m).

    The layer is gray (wavelength independent) and sits on the altitude grid of the table, so the
    optical depth difference between the two tables is exactly tau at levels >= height_m and zero
    below. Integer wavelengths 0..999 nm only (obdeect range).
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    keep = base["wavelength_nm"] < 1000.0
    base_a = {
        **base,
        "wavelength_nm": base["wavelength_nm"][keep],
        "tau": base["tau"][keep],
    }
    layer = np.where(base_a["altitude_m"] >= height_m, tau, 0.0)
    perturbed = {**base_a, "tau": base_a["tau"] + layer[None, :]}
    path_a = write_dat(base_a, out_dir / "table-a-base.dat")
    path_b = write_dat(perturbed, out_dir / "table-b-layer.dat")
    return path_a, path_b, {"layer_height_m": height_m, "layer_tau": tau}


def _analyse_layer(root: Path):
    from obdeect.propagation import TransmissionTable

    models = common.models_root()
    base = read_ecsv_table(
        models
        / "model_parameters"
        / "OBS-South"
        / "atmospheric_transmission"
        / "atmospheric_transmission-1.0.0.ecsv"
    )
    path_a, path_b, settings = make_layer_pair(base, root / "pair")
    table_a = TransmissionTable(str(path_a), 2150.0)
    table_b = TransmissionTable(str(path_b), 2150.0)
    heights = np.array([2250.0, 4500.0, 5000.0, 5500.0, 8000.0, 20000.0])
    wl = np.full(heights.size, 500.0)
    diff = np.asarray(table_b.optical_depth(wl, heights)) - np.asarray(
        table_a.optical_depth(wl, heights)
    )
    expected = np.where(
        heights >= settings["layer_height_m"], settings["layer_tau"], 0.0
    )
    metrics = {
        "layer_difference_max_abs_error": float(np.max(np.abs(diff - expected))),
        "layer_difference_at_5500m": float(diff[3]),
        "layer_difference_at_4500m": float(diff[1]),
    }
    details = {
        "reference_class": "analytic (gray layer added to the 8.0.0 South table)",
        "table_base": str(path_a),
        "table_layer": str(path_b),
        "settings": settings,
        "heights_m": heights.tolist(),
        "difference": diff.tolist(),
        "note": "differential chain response (SITE-ATM-07) needs the chain run in the container",
    }
    return metrics, details


# ---------------------------------------------------------------------------
# Differential response: helper for SITE-ATM-11/12/14, SITE-GEO-04 (container runs)
# ---------------------------------------------------------------------------

RESPONSE_MARGIN_ABS = 0.002


def response_difference(
    obdeect_a, obdeect_b, reference_a, reference_b, margin: float = RESPONSE_MARGIN_ABS
) -> dict:
    """Compare the response to a change A -> B between tools.

    Each argument is a per-event (or per-cluster) array of the observable measured for variant A
    (or B) with one tool. The response of a tool is mean(A) - mean(B); the statistic is
    (response_obdeect) - (response_reference) with its standard error from the four cluster means.
    Gate: G-EQ with ``margin`` (absolute).
    """
    mean_oa, se_oa = gates.cluster_mean_se(obdeect_a)
    mean_ob, se_ob = gates.cluster_mean_se(obdeect_b)
    mean_ra, se_ra = gates.cluster_mean_se(reference_a)
    mean_rb, se_rb = gates.cluster_mean_se(reference_b)
    response_obdeect = mean_oa - mean_ob
    response_reference = mean_ra - mean_rb
    se_obdeect = math.hypot(se_oa, se_ob)
    se_reference = math.hypot(se_ra, se_rb)
    difference = response_obdeect - response_reference
    se = math.hypot(se_obdeect, se_reference)
    verdict = gates.equivalence(difference, se, margin)
    return {
        "response_obdeect": response_obdeect,
        "response_reference": response_reference,
        "se_response_obdeect": se_obdeect,
        "se_response_reference": se_reference,
        "difference": difference,
        "difference_se": se,
        "margin": margin,
        "verdict": verdict["verdict"],
    }


def run_variant_pair(
    command_a: list[str], command_b: list[str], cwd: Path, timeout: float | None = None
):
    """Run the same chain command for variants A and B in separate directories (no shell).

    Returns the two output directories. Raises CalledProcessError if a run fails.
    """
    cwd = Path(cwd)
    outputs = []
    for name, command in (("variant-a", command_a), ("variant-b", command_b)):
        out = cwd / name
        out.mkdir(parents=True, exist_ok=True)
        subprocess.run(command, cwd=out, check=True, timeout=timeout)
        outputs.append(out)
    return outputs


def main() -> None:
    """``python -m ...site_atmosphere`` runs the Patat check; ``... platform`` runs SITE-ATM-05/16."""
    import sys

    if sys.argv[1:2] == ["platform"]:
        sys.argv.pop(1)
        common.results_main(
            _analyse_platform, "SITE-ATM-05/16: transmission at platform heights"
        )
        return
    if sys.argv[1:2] == ["layer"]:
        sys.argv.pop(1)
        common.results_main(
            _analyse_layer, "SITE-ATM-07: synthetic 5 km gray layer, tau 0.3"
        )
        return
    if sys.argv[1:2] == ["aerosol"]:
        sys.argv.pop(1)
        common.results_main(
            _analyse_aerosol, "SITE-ATM-14: generate the aerosol / volcanic table pair"
        )
        return
    common.results_main(
        _analyse_patat, "SITE-ATM-13: South table vs Patat et al. 2011 (record only)"
    )


def _analyse_aerosol(root: Path):
    models = common.models_root()
    table_path = (
        models
        / "model_parameters"
        / "OBS-South"
        / "atmospheric_transmission"
        / "atmospheric_transmission-1.0.0.ecsv"
    )
    base = read_ecsv_table(table_path)
    path_a, path_b, settings = make_aerosol_pair(base, root / "pair", delta_v_mag=0.065)
    metrics = {
        "table_pair_written": 2,
        "volcanic_delta_v_mag": settings["delta_v_mag"],
        "added_tau_min": settings["added_tau_min"],
        "added_tau_max": settings["added_tau_max"],
    }
    details = {
        "reference_class": "synthetic (aerosol + volcanic pair; response comparison in the chain)",
        "table_a": str(path_a),
        "table_b": str(path_b),
        "settings": settings,
        "law": "tau_aer = 0.02 (lambda/550)^-1.39 + volcanic tau for +0.065 mag in V, all levels",
    }
    return metrics, details


def _analyse_platform(root: Path):
    from obdeect_validation.adapters import site_geometry as geo

    models = common.models_root()
    metrics = {}
    details = {
        "reference_class": "analytic (independent numpy interpolation of the same table)",
        "tolerance_atol": 1e-6,
        "interpolation": "linear in wavelength between integer nm rows; "
        "linear in tau over log10(height), tau=0 at H2",
        "sites": {},
    }
    for site, table_name, h2 in (
        ("OBS-South", "atmospheric_transmission-1.0.0.ecsv", 2150.0),
        ("OBS-North", "atmospheric_transmission-2.0.0.ecsv", 2147.0),
    ):
        table = read_ecsv_table(
            models / "model_parameters" / site / "atmospheric_transmission" / table_name
        )
        heights = geo.platform_altitudes(models, site)
        platform_altitudes = heights
        telescope_m = sorted({round(v, 3) for v in platform_altitudes.values()})
        emission = np.concatenate(
            [
                table["altitude_m"],
                0.5 * (table["altitude_m"][1:] + table["altitude_m"][:-1]),
                # SITE-ATM-16: emission at the illuminator positions of the site
                [v for k, v in heights.items() if k.startswith("ILL")],
            ]
        )
        result = platform_altitude_metrics(
            models
            / "model_parameters"
            / site
            / "atmospheric_transmission"
            / table_name,
            h2,
            telescope_m,
            emission,
        )
        prefix = site.split("-")[1].lower()
        for key, value in result.items():
            metrics[f"{prefix}_{key}"] = value
        details["sites"][site] = {
            "table": table_name,
            "h2_m": h2,
            "telescope_altitudes_m": telescope_m,
            "elements": {k: float(v) for k, v in heights.items()},
            "dropped_incomplete_wavelengths": table["dropped_incomplete_wavelengths"],
        }
    return metrics, details


def _analyse_patat(root: Path):
    models = common.models_root()
    atm_dir = models / "model_parameters" / "OBS-South"
    table = read_ecsv_table(
        next(
            (atm_dir / "atmospheric_transmission").glob(
                "atmospheric_transmission-1.0.0.ecsv"
            )
        )
    )
    alt_km, pressure_hpa, _ = site_geometry.read_profile(
        next((atm_dir / "atmospheric_profile").glob("atmospheric_profile-1.0.0.ecsv"))
    )
    p_2150 = pressure_at(alt_km, pressure_hpa, 2150.0)
    p_2635 = pressure_at(alt_km, pressure_hpa, 2635.0)
    comparison = patat_comparison(table, p_2635, p_2150)
    common.write_json(root / "patat-comparison.json", comparison)
    metrics = {
        "max_abs_difference_mag": comparison["max_abs_difference_mag"],
        "within_patat_uncertainty_count": sum(
            abs(r["difference_mag"]) <= PATAT_UNCERTAINTY_MAG
            for r in comparison["rows"]
        ),
    }
    details = {
        "reference_class": "measurement",
        "method": "Rayleigh scaled by atmprof pressure 2635->2150 m",
        "pressure_2150_mbar": p_2150,
        "pressure_2635_mbar": p_2635,
        "rows": comparison["rows"],
        "model": "OBS-South atmospheric_transmission 1.0.0 (8.0.0 inherits 7.0.0 for this parameter)",
    }
    return metrics, details


if __name__ == "__main__":
    main()
