"""SST-DBG-03 (--check factors) and SST-REQ-06 (--check uv-fraction) on the SSTS-01 shower chain.

UV fraction: p.e. of muon showers with the quantum efficiency kept only below 290 nm over all p.e.,
obdeect candidate vs direct sim_telarray chain.

SST-DBG-03: factor book-keeping under Bypass_Optics=2.

The obdeect candidate stream (chain_optics) is run through sim_telarray once per setting, and the
direct sim_telarray chain with the same settings; the response of a setting is the total number of
photoelectrons relative to the unchanged run (same input and seed).

- telescope_transmission t0 x 0.5 and mirror_degraded_reflection 0.5: the direct run responds with
  0.5; the candidate must not respond (both are already in the obdeect weights, and sim_telarray
  must not apply them again under bypass).
- camera_transmission x 0.5: the candidate responds with 0.5 (applied in the camera stage, once).
- camera_filter none: candidate and direct response must agree (2-D filter table: applied once, at
  the same angle of incidence, at the same photon position on the curved focal surface).
- obdeect side: compiling the model with t0 x 0.5 and mirror_degraded_reflection 0.5 scales the
  summed photon weight by 0.25 (each applied once by obdeect).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from eventio import SimTelFile

from obdeect_validation import gates
from obdeect_validation.adapters import chain_optics as co
from obdeect_validation.adapters import chain_showers as cs
from obdeect_validation.adapters import common
from obdeect_validation.adapters import import_checks as ic

TELESCOPE = "SSTS-01"
FACTOR = 0.5
FIRST_SEED = 20261226
UV_CUT_NM = 290.0
SEED_OFFSET = {"direct": 0, "candidate": 1000, "null": 2000}
#: Metric names of the responses: side, setting of settings().
RESPONSES = {
    "direct_response_telescope_transmission": ("direct", "telescope_transmission"),
    "direct_response_mirror_degraded": ("direct", "mirror_degraded_reflection"),
    "candidate_response_telescope_transmission": (
        "candidate",
        "telescope_transmission",
    ),
    "candidate_response_mirror_degraded": ("candidate", "mirror_degraded_reflection"),
    "candidate_response_camera_transmission": ("candidate", "camera_transmission"),
}


def settings(cfg_text: str) -> dict[str, list[str]]:
    """sim_telarray -C options of every setting (empty: unchanged)."""
    t0, *rest = (
        co.cfg_value(cfg_text, "telescope_transmission").replace(",", " ").split()
    )
    camera = float(co.cfg_value(cfg_text, "camera_transmission", "1.0"))
    transmission = " ".join([f"{FACTOR * float(t0):g}", *rest])
    return {
        "base": [],
        "telescope_transmission": ["-C", f"telescope_transmission={transmission}"],
        "mirror_degraded_reflection": ["-C", f"mirror_degraded_reflection={FACTOR}"],
        "camera_transmission": ["-C", f"camera_transmission={FACTOR * camera:g}"],
        "camera_filter": ["-C", "camera_filter=none"],
    }


def total_pe(path: Path) -> float:
    """Photoelectrons of all telescope events of one run, read one event at a time.

    cs.camera_events would hold every event of every concurrent run (more than 16 GB).
    """
    total = summed = 0.0
    with SimTelFile(str(path)) as stream:
        for event in stream:
            for telescope in event.get("photoelectrons", {}).values():
                total += float(telescope["n_pe"])
            values = event.get("photoelectron_sums", {}).get("n_pe")
            if values is not None:
                summed += float(np.sum(np.clip(values, 0, None)))
    total = total or summed
    if total <= 0:
        raise RuntimeError("no photoelectrons in the sim_telarray output")
    return total


def obdeect_weight_response(root: Path, inject: float) -> float:
    """Summed weight with t0 x 0.5 and mirror_degraded_reflection 0.5 relative to the model."""
    from obdeect.ray_tracing.compile import optical_model_from_records

    loaded = ic.load_telescope(TELESCOPE, root)
    records, files = loaded["records"], loaded["files"]
    t0, *rest = records["telescope_transmission"]["value"]
    changed = {
        **records,
        "telescope_transmission": {
            **records["telescope_transmission"],
            "value": [FACTOR * float(t0), *rest],
        },
        "mirror_degraded_reflection": {
            **records["mirror_degraded_reflection"],
            "value": FACTOR,
        },
    }
    total = []
    for parameters in (records, changed):
        model = optical_model_from_records(
            parameters,
            lambda key: files[key].read_text(encoding="utf-8"),
            configuration_seed=1,
            propagation_group_index=1.0,
            zenith_deg=20.0,
            provenance={"telescope": TELESCOPE, "model_version": ic.MODEL_VERSION},
        )
        out = model.trace(model.star_photons(200_000, seed=1), seed=2)
        total.append(float(np.sum(out["weight"][out["status"] == 0])))
    return total[1] / total[0] * inject


def uv_efficiency(source: Path, out: Path, cut_nm: float = UV_CUT_NM) -> Path:
    """Copy of a quantum efficiency table with zero efficiency above cut_nm."""
    rows = [
        line.split()
        for line in source.read_text(encoding="utf-8").splitlines()
        if line.split() and not line.lstrip().startswith("#")
    ]
    wavelength = np.array([float(r[0]) for r in rows])
    value = np.array([float(r[1]) for r in rows])
    order = np.argsort(wavelength)
    wavelength, value = wavelength[order], value[order]
    at_cut = float(np.interp(cut_nm, wavelength, value, left=0.0, right=0.0))
    keep = wavelength < cut_nm
    table = list(zip(wavelength[keep], value[keep], strict=True))
    table += [(cut_nm, at_cut), (cut_nm + 0.001, 0.0)]
    table += [(float(wavelength[-1]), 0.0)] if wavelength[-1] > cut_nm + 0.001 else []
    out.write_text("".join(f"{w:.3f} {v:.6g}\n" for w, v in table), encoding="utf-8")
    return out


def run_jobs(chain: dict, jobs: list, options: dict, workers: int) -> dict:
    """{job: total p.e.} of the sim_telarray runs (side, setting, seed index)."""
    with ThreadPoolExecutor(workers) as pool:
        totals = pool.map(lambda job: run_one(chain, job, options), jobs)
        return dict(zip(jobs, totals, strict=True))


def analyse_uv(root: Path, args) -> tuple[dict, dict]:
    """SST-REQ-06: fraction of the p.e. of muon images from photons below 290 nm."""
    chain = prepare(root, args)
    efficiency = chain["config_dir"] / co.cfg_value(
        chain["cfg_text"], "quantum_efficiency"
    )
    uv = uv_efficiency(efficiency, root / "efficiency-below-cut.dat")
    options = {"full": [], "uv": ["-C", f"quantum_efficiency={uv}"]}
    sides = ["direct", "candidate"] + (["null"] if args.null_reference else [])
    seeds = range(args.filter_seeds)
    jobs = [(side, name, k) for side in sides for name in options for k in seeds]
    results = run_jobs(chain, jobs, options, args.workers)

    def fractions(side):
        return np.array(
            [results[side, "uv", k] / results[side, "full", k] for k in seeds]
        )

    reference = fractions("direct")
    other = fractions("null" if args.null_reference else "candidate") + (
        args.inject_scale - 1.0
    )
    (mean_ref, se_ref), (mean_other, se_other) = map(
        gates.cluster_mean_se, (reference, other)
    )
    metrics = {
        "uv_fraction_reference": mean_ref,
        "uv_fraction_candidate": mean_other,
        "uv_fraction_diff": mean_other - mean_ref,
        "uv_fraction_diff_se": float(np.hypot(se_ref, se_other)),
        "uv_fraction_max": max(mean_ref, mean_other),
        "pe_per_run": float(np.mean([results["direct", "full", k] for k in seeds])),
    }
    details = {
        "input": str(chain["sides"]["direct"][0]),
        "cut_nm": UV_CUT_NM,
        "quantum_efficiency": str(efficiency),
        "atmosphere": "unit table in both chains (no absorption: the UV fraction is an upper limit)",
        "reference_fractions": reference.tolist(),
        "candidate_fractions": other.tolist(),
    }
    return metrics, details


def analyse_factors(root: Path, args) -> tuple[dict, dict]:
    """SST-DBG-03: response of every setting, the ratio to the unchanged run of the same side and seed."""
    chain = prepare(root, args)
    options = settings(chain["cfg_text"])
    sides = ["direct", "candidate"]
    seeds = range(args.filter_seeds)
    jobs = [(side, name, k) for side in sides for name in options for k in seeds]
    if args.null_reference:  # a second reference sample replaces the candidate filter
        jobs += [("null", name, k) for name in ("base", "camera_filter") for k in seeds]
    results = run_jobs(chain, jobs, options, args.workers)
    inject = args.inject_scale

    def ratios(side, name):
        return np.array(
            [results[side, name, k] / results[side, "base", k] for k in seeds]
        )

    def response(side, name):
        """Mean over seeds and standard error."""
        factor = inject if side == "candidate" else 1.0
        return gates.cluster_mean_se(ratios(side, name) * factor)

    reference, reference_se = response("direct", "camera_filter")
    other_side = "null" if args.null_reference else "candidate"
    other, other_se = gates.cluster_mean_se(ratios(other_side, "camera_filter"))
    ratio = inject * other / reference
    totals = {
        side: {
            name: float(np.mean([results[side, name, k] for k in seeds]))
            for name in options
        }
        for side in sides
    }
    metrics = {"bypass_optics": chain["sides"]["candidate"][1]}
    for key, job in RESPONSES.items():
        metrics[key], metrics[f"{key}_se"] = response(*job)
    metrics |= {
        "filter_response_ratio_minus_one": float(ratio - 1.0),
        "filter_response_ratio_minus_one_se": float(
            ratio * np.hypot(reference_se / reference, other_se / other)
        ),
        "obdeect_weight_response": obdeect_weight_response(root, inject),
        "base_pe_ratio": totals["candidate"]["base"] / totals["direct"]["base"],
    }
    details = {
        "input": str(chain["sides"]["direct"][0]),
        "telescope": TELESCOPE,
        "model_version": ic.MODEL_VERSION,
        "settings": options,
        "total_pe": totals,
        "injection": inject,
    }
    return metrics, details


def prepare(root: Path, args) -> dict:
    """Configuration and both inputs (CORSIKA file and its obdeect candidate stream)."""
    source, config = args.input.resolve(), args.config.resolve()
    config_dir = config.parent
    cfg_text = (config_dir / f"CTAO-{TELESCOPE}.cfg").read_text()
    array_text = config.read_text()
    altitude = float(co.cfg_value(array_text, "altitude"))
    zenith, azimuth, _ = co.pointing(source, None, args.azimuth)
    unit = co.atmosphere_table(root, None)
    extra = [
        f"-I{config_dir}",
        "-DTELESCOPE=1",
        "-C",
        "maximum_telescopes=1",
        "-C",
        f"atmospheric_transmission={unit}",
        "-C",
        "trigger_telescopes=1",
        # only triggered events are written: trigger on every event with light, so that the
        # summed p.e. do not depend on the trigger
        "-C",
        "discriminator_threshold=0.01",
        "-C",
        "min_photons=0",
        "-C",
        "min_photoelectrons=0",
    ]
    mirror_class = co.camera_class(cfg_text)
    iact, bypass = co.candidate_stream(
        root,
        source,
        co.camera_rotation_deg(config_dir, cfg_text),
        telescope=TELESCOPE,
        model_version=ic.MODEL_VERSION,
        zenith=zenith,
        azimuth=azimuth,
        mirror_class=mirror_class,
        site_altitude_m=altitude,
    )
    sides = {"direct": (source, 0), "candidate": (iact, bypass), "null": (source, 0)}
    return {
        "root": root,
        "sides": sides,
        "config": config,
        "config_dir": config_dir,
        "cfg_text": cfg_text,
        "extra": extra,
        "zenith": zenith,
        "azimuth": azimuth,
        "altitude": altitude,
    }


def run_one(chain: dict, job: tuple, options: dict) -> float:
    """Total p.e. of one sim_telarray run (side, setting, seed index)."""
    side, name, k = job
    input_file, mode = chain["sides"][side]
    seed = ["-C", f"random_seed={FIRST_SEED + k + SEED_OFFSET[side]}"]
    output = cs.simulate(
        chain["root"],
        input_file,
        f"{side}-{name}-{k}",
        bypass=mode,
        config=str(chain["config"]),
        extra=[*chain["extra"], *options[name], *seed],
        zenith=chain["zenith"],
        azimuth=chain["azimuth"],
        altitude=f"{chain['altitude']:g}",
    )
    total = total_pe(output)
    output.unlink()
    return total


def analyse(root: Path, args) -> tuple[dict, dict]:
    check = analyse_uv if args.check == "uv-fraction" else analyse_factors
    return check(root.resolve(), args)


def _arguments(parser: argparse.ArgumentParser) -> None:
    add = parser.add_argument
    add("--filter-seeds", type=int, default=64, help="runs of the filter comparison")
    add("--workers", type=int, default=16)
    add("--null-reference", action="store_true")
    add("--check", choices=("factors", "uv-fraction"), default="factors")
    add("--config", type=Path, required=True, help="CTAO.cfg of SSTS-01")
    add("--input", type=Path, required=True, help="CORSIKA IACT showers")
    add("--azimuth", type=float, default=180.0)
    add("--inject-scale", type=float, default=1.0, help="on the candidate responses")


def main(argv=None) -> None:
    common.results_main(
        analyse, __doc__.splitlines()[0], add_arguments=_arguments, argv=argv
    )


if __name__ == "__main__":
    main()
