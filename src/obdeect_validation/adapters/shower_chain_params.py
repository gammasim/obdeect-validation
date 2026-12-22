"""S5 image parameters of the obdeect chain vs direct sim_telarray (package showers).

Runs the same two chains as chain_optics (direct sim_telarray; CORSIKA -> obdeect trace-stream ->
sim_telarray Bypass_Optics) by calling its helpers, then computes Hillas parameters of every
matched telescope image on both camera outputs (shower_images), with the pixel geometry read from
the sim_telarray camera settings of the same file.

Metrics (gate quantities with event-cluster standard errors; clusters = matched events):
  hillas_<p>_rel, hillas_<p>_rel_se, hillas_<p>_n for p in size, width, length, distance,
  time_gradient (mean of per-event candidate/reference - 1, G-EQ 1 %);
  hillas_skewness_diff, _se, _n (absolute, record);
  hillas_dist_holm_min_p: smallest Holm-adjusted Anderson-Darling p-value over the parameters
  (G-DIST; 0 when SciPy floors a p-value, None when no distribution test ran);
  trigger_multiplicity_diff, _se, _n (mean triggered telescopes per shower, candidate - reference; record).
Not implemented here (details.json says why): saturation (LST-SHW-04) needs gain-channel data that
the pe records do not carry; off-axis pe vs offset (LST-SHW-05) needs diffuse gamma inputs (none in
fixtures/inputs.json), so the pe ratio vs cog distance is recorded only.
"""

import itertools
from pathlib import Path

import numpy as np
from eventio import SimTelFile

from obdeect_validation import gates
from obdeect_validation.adapters import chain_optics as co
from obdeect_validation.adapters import chain_showers as cs
from obdeect_validation.adapters import common
from obdeect_validation.adapters import obdeect_cli as cli
from obdeect_validation.adapters import shower_images as si

#: Offset bins [deg] for the recorded pe ratio vs cog distance (LST-SHW-05 shape, no gate).
OFFSET_BINS_DEG = (0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.5)


def pixel_geometry(path, index):
    """Pixel x, y [deg] of photoelectron index (0-based) of a sim_telarray output file.

    Angles are arctan(position / focal length), as in shower_camera; sim_telarray stores metres.
    """
    with SimTelFile(str(path)) as stream:
        for _ in stream:
            break
        description = stream.telescope_descriptions[index + 1]
        settings = description["camera_settings"]
        focus = float(settings["focal_length"])
        x = np.degrees(np.arctan(np.asarray(settings["pixel_x"], float) / focus))
        y = np.degrees(np.arctan(np.asarray(settings["pixel_y"], float) / focus))
    return x, y


def pixel_mean_times(entry, n_pixels):
    """Mean arrival time per pixel [ns] from the per-photoelectron records (nan for empty pixels)."""
    ids = np.asarray(entry["pixel_id"], dtype=np.int64)
    times = np.asarray(entry["time"], dtype=float)
    counts = np.bincount(ids, minlength=n_pixels)[:n_pixels].astype(float)
    sums = np.bincount(ids, weights=times, minlength=n_pixels)[:n_pixels]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(counts > 0, sums / np.maximum(counts, 1.0), np.nan)


def image_pairs(reference, candidate, geometry, picture, boundary):
    """Matched cleaned images: (rows_ref, rows_cand, offsets, pe_ratio_rows) over events and telescopes.

    geometry: (x, y) of the pixel positions [deg] for each photoelectron index.
    rows_* hold Hillas dicts in the same order; offsets are the reference cog distances [deg].
    """
    keys = sorted(set(reference) & set(candidate), key=int)
    rows_ref, rows_cand, offsets, pe_pairs = [], [], [], []
    for key in keys:
        a, b = reference[key], candidate[key]
        for index in sorted(
            set(a.get("photoelectrons", {})) & set(b.get("photoelectrons", {})), key=int
        ):
            x, y = geometry[index]
            ap, bp = a["photoelectrons"][index], b["photoelectrons"][index]
            adjacent = si.neighbour_matrix(x, y)
            ra = si.image_parameters(
                ap["photoelectrons"],
                pixel_mean_times(ap, x.size),
                x,
                y,
                adjacent,
                picture,
                boundary,
            )
            rb = si.image_parameters(
                bp["photoelectrons"],
                pixel_mean_times(bp, x.size),
                x,
                y,
                adjacent,
                picture,
                boundary,
            )
            if ra is None or rb is None:
                continue
            rows_ref.append(ra)
            rows_cand.append(rb)
            offsets.append(ra["distance"])
            pe_pairs.append((ra["size"], rb["size"]))
    return rows_ref, rows_cand, offsets, pe_pairs


def multiplicity(events, keys):
    """Triggered telescopes per shower (count of telescope_events entries), in key order."""
    return [
        len(events[key].get("telescope_events", {})) if key in events else 0
        for key in keys
    ]


def offset_ratio_bins(offsets, pe_pairs):
    """Candidate/reference pe ratio per cog-distance bin (recorded, not gated)."""
    offsets = np.asarray(offsets, dtype=float)
    pairs = np.asarray(pe_pairs, dtype=float).reshape(-1, 2)
    bins = []
    for lo, hi in itertools.pairwise(OFFSET_BINS_DEG):
        sel = (offsets >= lo) & (offsets < hi) & (pairs[:, 0] > 0)
        if not sel.any():
            bins.append({"bin_deg": [lo, hi], "n": 0})
            continue
        ratio = float(pairs[sel, 1].sum() / pairs[sel, 0].sum())
        bins.append(
            {"bin_deg": [lo, hi], "n": int(sel.sum()), "pe_ratio_cand_over_ref": ratio}
        )
    return bins


def hillas_metrics(rows_ref, rows_cand):
    """Gate quantities and the G-DIST verdict from matched Hillas rows."""
    result = si.paired_comparison(rows_ref, rows_cand)
    metrics, details = {}, {}
    for name in si.RELATIVE_PARAMETERS:
        entry = result[name]
        metrics[f"hillas_{name}_rel"] = entry["value"]
        metrics[f"hillas_{name}_rel_se"] = entry["se"]
        metrics[f"hillas_{name}_n"] = entry["n"]
    for name in si.ABSOLUTE_PARAMETERS:
        entry = result[name]
        metrics[f"hillas_{name}_diff"] = entry["value"]
        metrics[f"hillas_{name}_diff_se"] = entry["se"]
        metrics[f"hillas_{name}_n"] = entry["n"]
    metrics["hillas_dist_holm_min_p"] = result["_dist"]["holm_min_p"]
    details["hillas_distribution"] = {
        name: {k: v for k, v in result[name].items() if k in ("ad_p", "ad_p_floored")}
        for name in si.HILLAS_PARAMETERS
    }
    details["hillas_distribution"]["_dist"] = result["_dist"]
    return metrics, details


#: Pedestal samples and integration window of the low-gain charge (as camera_shower).
PEDESTAL_SAMPLES = 7
CHARGE_SAMPLES = 40


def saturation_rows(adc, fadc_max):
    """Per event and telescope: pixels switched to low gain and the low-gain charge of those pixels.

    adc: sim_telarray adc samples, (gains, pixels, samples) with gain 0 high and gain 1 low; a
    single-gain (pixels, samples) array has no low gain and returns None. A pixel switches to low
    gain when its raw high-gain sample reaches fadc_max (sim_telarray fadc_max_signal). Charge is the
    pedestal-subtracted low-gain sum over CHARGE_SAMPLES samples.
    Returns dict(n_pixels, n_low, n_saturated_charge, charge_saturated) or None.
    """
    adc = np.asarray(adc, dtype=float)
    if adc.ndim != 3 or adc.shape[0] < 2:
        return None
    high, low = adc[0], adc[1]
    switched = high.max(axis=1) >= float(fadc_max)
    low_sub = low - low[:, :PEDESTAL_SAMPLES].mean(axis=1, keepdims=True)
    charge = low_sub[:, :CHARGE_SAMPLES].sum(axis=1)
    return {
        "n_pixels": int(high.shape[0]),
        "n_low": int(switched.sum()),
        "charge_saturated": float(charge[switched].sum()),
        "n_saturated_charge": int(switched.sum()),
    }


def saturation_metrics(reference, candidate, keys, fadc_max, telescope=1):
    """LST-SHW-04 gate quantities from the paired camera events (clusters = events).

    lg_fraction_diff: candidate - reference fraction of pixels in low gain (absolute, per event).
    saturated_charge_rel: candidate / reference - 1 of the mean low-gain charge per saturated pixel
    (events with saturated pixels on both sides). Returns (metrics, details); metrics are empty when
    the camera output has no low-gain samples.
    """
    fractions, charges, counted = [], [], 0
    for key in keys:
        a = reference.get(key, {}).get("telescope_events", {}).get(telescope)
        b = candidate.get(key, {}).get("telescope_events", {}).get(telescope)
        if not a or not b:
            continue
        ra = saturation_rows(a["adc_samples"], fadc_max)
        rb = saturation_rows(b["adc_samples"], fadc_max)
        if ra is None or rb is None:
            return {}, {"status": "no low-gain samples in the camera output"}
        counted += 1
        fractions.append((rb["n_low"] - ra["n_low"]) / ra["n_pixels"])
        if ra["n_saturated_charge"] > 0 and rb["n_saturated_charge"] > 0:
            charges.append(
                (
                    rb["charge_saturated"] / rb["n_saturated_charge"],
                    ra["charge_saturated"] / ra["n_saturated_charge"],
                )
            )
    if not fractions:
        return {}, {"status": "no telescope events with camera samples"}
    frac_mean, frac_se = gates.cluster_mean_se(fractions)
    metrics = {
        "lg_fraction_diff": frac_mean,
        "lg_fraction_diff_se": frac_se,
        "lg_fraction_n": counted,
    }
    if charges:
        rel, rel_se = gates.paired_relative_difference(
            [c for c, _ in charges], [r for _, r in charges]
        )
        metrics.update(
            {
                "saturated_charge_rel": rel,
                "saturated_charge_rel_se": rel_se,
                "saturated_charge_n": len(charges),
            }
        )
    return metrics, {"status": "computed", "fadc_max_signal": fadc_max}


def bookkeeping(cfg_text, factors):
    """SST-DBG-03 factor book-keeping: where each factor is applied, from the configuration values.

    Values are read from the telescope configuration; the 'applied' statements are those of
    chain_optics.factor_record (not independently verified here).
    """
    return {
        "telescope_transmission": {
            "value": factors["telescope_transmission"]["value"],
            "reference": factors["telescope_transmission"]["reference"],
            "candidate": factors["telescope_transmission"]["candidate"],
            "question": "applied once: the candidate uses t0 and t(theta) of obdeect; sim_telarray forces t0 = 1 "
            "under bypass, so t0 must not be applied again in the camera stage",
        },
        "mirror_degraded_reflection": {
            "value": factors["mirror_degraded_reflection"]["value"],
            "candidate": factors["mirror_degraded_reflection"]["candidate"],
        },
        "camera_filter_angle": {
            "convention": "to be confirmed: camera axis vs pixel normal (2-D filter table angle axis)",
            "config_camera_filter": co.cfg_value(cfg_text, "camera_filter"),
        },
        "focal_surface_z": {
            "convention": "to be confirmed: curved-surface photon height z used in the camera mapping",
            "config_camera_config_file": co.cfg_value(cfg_text, "camera_config_file"),
        },
        "mirror_class": factors["mirror_class"],
        "bypass_optics": 2 if factors["mirror_class"] == "2" else 1,
    }


def _add_arguments(parser):
    cli.input_argument(parser, default=common.SHOWERS)
    parser.add_argument(
        "--config",
        type=Path,
        required=True,
        help="sim_telarray config (CTAO.cfg) of the array element",
    )
    parser.add_argument(
        "--telescope", default=co.MODEL, help="array element, e.g. LSTN-01"
    )
    parser.add_argument(
        "--site", default=co.SITE, help="observatory of the configuration"
    )
    parser.add_argument(
        "--model-version", default=co.VERSION, help="production version"
    )
    parser.add_argument(
        "--camera",
        default="LST",
        help="camera family for the tail-cut thresholds (LST, MST, SST)",
    )
    parser.add_argument(
        "--picture",
        type=float,
        default=None,
        help="tail-cut picture threshold [pe] (default per camera)",
    )
    parser.add_argument(
        "--boundary",
        type=float,
        default=None,
        help="tail-cut boundary threshold [pe] (default per camera)",
    )
    parser.add_argument(
        "--azimuth",
        type=float,
        default=None,
        help="telescope azimuth [deg]; default 180 or header",
    )
    parser.add_argument(
        "--zenith",
        type=float,
        default=None,
        help="telescope zenith [deg]; default shower header",
    )
    parser.add_argument(
        "--null-reference",
        action="store_true",
        help="null test: second sim_telarray seed replaces the candidate",
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="injected error: candidate pe x scale (analysis level)",
    )


def analyse(root, args):
    """Chains of the telescope and Hillas comparison of matched images: (metrics, details)."""
    root = Path(root).resolve()
    source = args.input.resolve()
    config = args.config.resolve()
    config_dir = config.parent
    array_text = config.read_text()
    site = co.cfg_value(array_text, "site_config_name")
    if site != args.site:
        raise ValueError(f"configuration {config} is for site {site}, not {args.site}")
    altitude = float(co.cfg_value(array_text, "altitude"))
    cfg_text = (config_dir / f"CTAO-{args.telescope}.cfg").read_text()
    zenith, azimuth, header = co.pointing(source, args.zenith, args.azimuth)
    unit = common.write_zero_depth_table(root, co.UNIT_ATMOSPHERE)
    extra = [
        "-I" + str(config_dir),
        "-DTELESCOPE=1",
        "-C",
        f"maximum_telescopes={len(co.TELESCOPES)}",
        "-C",
        f"atmospheric_transmission={unit}",
        "-C",
        "trigger_telescopes=1",
    ]
    keys = co.camera_keys(source)
    mirror_class = co.camera_class(cfg_text)
    factors = co.factor_record(
        cfg_text, config_dir, bypass=2 if mirror_class == 2 else 1
    )
    reference_path = cs.simulate(
        root,
        source,
        "direct",
        bypass=0,
        config=str(config),
        extra=extra,
        zenith=zenith,
        azimuth=azimuth,
        altitude=f"{altitude:g}",
    )
    a = cs.camera_events(reference_path)
    iact, bypass = co.candidate_stream(
        root,
        source,
        factors["camera_rotation_deg"],
        telescope=args.telescope,
        model_version=args.model_version,
        zenith=zenith,
        azimuth=azimuth,
        mirror_class=mirror_class,
        site_altitude_m=altitude,
    )
    if args.null_reference:
        second = cs.simulate(
            root,
            source,
            "direct-null",
            bypass=0,
            config=str(config),
            extra=[*extra, "-C", f"random_seed={co.NULL_SEED}"],
            zenith=zenith,
            azimuth=azimuth,
            altitude=f"{altitude:g}",
        )
        b = cs.camera_events(second)
    else:
        output = cs.simulate(
            root,
            iact,
            f"bypass{bypass}",
            bypass=bypass,
            config=str(config),
            extra=extra,
            zenith=zenith,
            azimuth=azimuth,
            altitude=f"{altitude:g}",
        )
        b = cs.camera_events(output)
    if args.inject_scale != 1.0:
        co.inject_candidate(b, args.inject_scale, 0.0)
    picture, boundary = si.thresholds_for(args.camera)
    picture = picture if args.picture is None else args.picture
    boundary = boundary if args.boundary is None else args.boundary
    # One telescope per run (chain_optics TELESCOPES): photoelectron index 0.
    geometry = {0: pixel_geometry(reference_path, 0)}
    rows_ref, rows_cand, offsets, pe_pairs = image_pairs(
        a, b, geometry, picture, boundary
    )
    if len(rows_ref) < 2:
        raise ValueError("fewer than two matched cleaned images")
    metrics, details = hillas_metrics(rows_ref, rows_cand)
    metrics["image_pairs_n"] = len(rows_ref)
    fadc_max = co.cfg_value(cfg_text, "fadc_max_signal")
    if fadc_max is not None:
        sat_metrics, sat_details = saturation_metrics(
            a, b, sorted(set(a) & set(b), key=int), float(fadc_max)
        )
    else:
        sat_metrics, sat_details = (
            {},
            {"status": "fadc_max_signal missing in the telescope configuration"},
        )
    metrics.update(sat_metrics)
    ref_mult = np.asarray(multiplicity(a, keys), dtype=float)
    cand_mult = np.asarray(multiplicity(b, keys), dtype=float)
    diff_mean, diff_se = gates.cluster_mean_se(cand_mult - ref_mult)
    metrics.update(
        {
            "trigger_multiplicity_diff": diff_mean,
            "trigger_multiplicity_diff_se": diff_se,
            "trigger_multiplicity_n": len(keys),
        }
    )
    details.update(
        {
            "factors": factors,
            "input": str(source),
            "config": str(config),
            "telescope": args.telescope,
            "model_version": args.model_version,
            "site": site,
            "pointing": {
                "zenith_deg": float(zenith),
                "azimuth_deg": float(azimuth),
                "shower_header": header,
            },
            "bypass_optics_candidate": bypass,
            "null_reference": bool(args.null_reference),
            "injection": {"photoelectron_scale": args.inject_scale}
            if args.inject_scale != 1.0
            else None,
            "tail_cut": {
                "camera": args.camera,
                "picture_pe": picture,
                "boundary_pe": boundary,
                "neighbour_factor": si.NEIGHBOUR_FACTOR,
                "assumption": "conventional Hillas thresholds; not tuned per camera",
            },
            "pe_ratio_vs_cog_distance": offset_ratio_bins(offsets, pe_pairs),
            "saturation_lst_shw_04": sat_details,
            "bookkeeping_sst_dbg_03": bookkeeping(cfg_text, factors),
            "not_implemented": {
                "offset_lst_shw_05": "gated shape needs diffuse gamma inputs; none in fixtures/inputs.json; "
                "pe ratio vs cog distance above is recorded only",
                "muon_ring_lst_shw_06": "needs muon inputs (none in fixtures/inputs.json); see cases/cal/muon-ring-yield.json for the calibration muon case",
                "saturation_selection": "the plan's 3-10 TeV, impact < 100 m selection is not applied (energy and impact are not in the camera output); all events are used",
            },
            "reference_class": "sim_telarray",
        }
    )
    return metrics, details


def main():
    common.results_main(
        analyse,
        "S5 Hillas comparison of the obdeect chain vs sim_telarray",
        add_arguments=_add_arguments,
    )


if __name__ == "__main__":
    main()
