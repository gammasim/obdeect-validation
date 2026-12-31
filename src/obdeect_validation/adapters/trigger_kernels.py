"""Reference implementations of the sim_telarray trigger algorithms (numpy) and obdeect kernel access.

The reference follows the sim_telarray C source (sim_telarray/common/sim_signal.c) and is written
independently of obdeect's trigger.hpp. Citations are given per function. The obdeect kernel is
driven through trigger_kernel_driver.cpp (header-only trigger.hpp compiled with clang++), because
obdeect exposes no Python binding for evaluate_trigger().

Supported kinds (plan FC-TRG-01/08, NC-TRG-01, LST-TRG-03):
- digital_sum_samples / digital_sum_group: FlashCam digital sum (sim_signal.c, block "with_dsum_trigger",
  ~lines 2638-2796, and trigger_mode == 2 group sum, ~lines 3560-3680).
- majority_pixel / majority_group_logic: discriminator with threshold, time over threshold, sigsum,
  gate (strict or not), hysteresis, and the logic-mode group multiplicity (sim_signal.c ~lines
  2275-2445 discriminator, ~lines 3228-3330 majority group, logic branch).
- analog_sum: shaping and clipping of the analog sum (sim_signal.c ~lines 2588-2634 and the
  trigger_mode == 1 group, ~lines 3462-3500).

Simplifications: amplitude (rise/fall) mode of the majority
trigger is not implemented here; the NectarCAM/ FlashCam test sets use logic mode.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

#: 2^24 - 1: sim_telarray default presum maximum ("no limit"), sim_signal.c line ~3583.
DSUM_PRESUM_UNLIMITED = (1 << 24) - 1


@dataclass
class DigitalSumParams:
    """FlashCam digital sum parameters (names as in the model parameters, dsum_*)."""

    pedsub: bool = True
    pre_clipping: int = 0
    shape: list[int] = field(default_factory=lambda: [1])
    shape_offset: int = 0
    offset_ns: float = 0.0
    ignore_below: int = 0
    zero_clip: int = 0
    prescale: tuple[int, int] = (1, 1)
    presum_shift: int = 0
    presum_max: int = 0
    clipping: int = 0
    threshold: int = 0


def _trunc_div(numerator: np.ndarray, denominator: int) -> np.ndarray:
    """Integer division truncated toward zero (C semantics for signed integers)."""
    q = np.abs(numerator) // denominator
    return np.where(numerator < 0, -q, q)


def digital_sum_samples(
    counts: np.ndarray,
    pedestal: np.ndarray | float,
    params: DigitalSumParams,
    sampling_rate_ghz: float,
) -> np.ndarray:
    """Digital-sum samples per pixel, [pixel][sample], int64 (sim_signal.c ~lines 2640-2750).

    Order: pedestal subtraction (pedestal truncated to integer), pre-clipping, shaping with constant
    extension at the trace edges, ignore_below or zero_clip, prescale (num/den, truncated toward
    zero), clipping.
    """
    counts = np.asarray(counts, dtype=np.int64)
    n_pix, n = counts.shape
    ped = np.trunc(np.broadcast_to(np.asarray(pedestal, dtype=float), (n_pix,))).astype(
        np.int64
    )
    z = counts - (ped[:, None] if params.pedsub else 0)
    if params.pre_clipping > 0:
        z = np.minimum(z, params.pre_clipping)
    interval = 1.0 / sampling_rate_ghz
    ks = params.shape_offset + int(params.offset_ns / interval)
    shape = params.shape if params.shape else [1]
    out = np.zeros_like(z)
    for js in range(n):
        for i, coeff in enumerate(shape):
            idx = min(max(js - i + ks, 0), n - 1)
            out[:, js] += coeff * z[:, idx]
    if params.ignore_below > 0:
        out = np.where(out < params.ignore_below, 0, out)
    elif params.zero_clip > 0:
        out = np.where(out < 0, 0, out)
    num, den = params.prescale
    if num != den:
        out = _trunc_div(out * num, den)
    if params.clipping > 0:
        out = np.minimum(out, params.clipping)
    return out


def digital_sum_group(
    samples: np.ndarray,
    members: list[int],
    params: DigitalSumParams,
    presum_from: list[list[int]] | None = None,
) -> tuple[bool, int]:
    """Group decision on digital-sum samples (sim_signal.c trigger_mode 2, ~lines 3560-3680).

    With presum_from (one list per member, FlashCam 9-pixel patch layout), the patch of member j is
    its sample plus the listed sources; in the presum path the patch is clamped to [0, presum_max]
    and shifted right by presum_shift. Without presum, each sample is shifted by presum_shift
    (single shift, the DSUM_DOUBLE variant is not used). Fires where the sum is strictly above the
    threshold. Returns (fired, first sample index).
    """
    shift = params.presum_shift
    max_patch = params.presum_max if params.presum_max > 0 else DSUM_PRESUM_UNLIMITED
    presum_path = shift > 0 or max_patch < DSUM_PRESUM_UNLIMITED or params.zero_clip < 0
    n = samples.shape[1]
    total = np.zeros(n, dtype=np.int64)
    if presum_from:
        for j, head in enumerate(members):
            patch = samples[head].copy()
            for q in presum_from[j]:
                patch = patch + samples[q]
            if presum_path:
                patch = np.clip(patch, 0, max_patch)
                if shift != 0:
                    patch = patch >> shift
            total += patch
    else:
        for p in members:
            v = samples[p]
            if shift != 0:
                v = v >> shift
            total += v
    above = np.nonzero(total > params.threshold)[0]
    if above.size == 0:
        return False, -1
    return True, int(above[0])


@dataclass
class DiscriminatorParams:
    """Majority discriminator parameters in physical units (sim_telarray discriminator_*)."""

    threshold: float
    hysteresis: float = 0.0
    time_over_threshold: float = 0.0  # ns
    sigsum_over_threshold: float = 0.0  # mV ns
    gate_length: float = 0.0  # ns
    gate_strict: bool = False
    time_step: float = 1.0  # ns, one discriminator sub-bin


def _steps(ns: float, dt: float) -> int:
    """Steps in a duration rounded half up, as trigger.hpp (sim: DISC_BITS_PER_BIN grid)."""
    return math.floor(ns / dt + 0.5)


def discriminator_pixel(signal: np.ndarray, p: DiscriminatorParams) -> np.ndarray:
    """Output gate bits of one pixel (sim_signal.c ~lines 2275-2445, binary logic branch).

    The level is threshold, lowered by the hysteresis while an episode lasts. An episode fires when it
    has lasted min_over steps and its integrated excess over the level is at least sigsum. A firing
    sample opens the output gate for gate_length steps (strict: only when no gate is open).
    """
    dt = p.time_step
    min_over = _steps(p.time_over_threshold, dt)
    min_sig = p.sigsum_over_threshold / dt
    gate = max(1, _steps(abs(p.gate_length), dt))
    bits = np.zeros(signal.size, dtype=np.uint8)
    over = 0
    excess = 0.0
    close_gate = -1
    for k, v in enumerate(signal):
        below = p.threshold - (p.hysteresis if over > 0 else 0.0)
        if v < below:
            over = 0
            excess = 0.0
            if k > close_gate:
                close_gate = -1
            continue
        over += 1
        excess += v - p.threshold
        if (
            over >= min_over
            and excess >= min_sig
            and (not p.gate_strict or close_gate < 0)
        ):
            if p.gate_strict:
                close_gate = k + gate - 1
            bits[k : min(signal.size, k + gate)] = 1
    return bits


def majority_group_logic(
    gate_bits: np.ndarray,
    members: list[int],
    multiplicity: int,
    min_time: float,
    dt: float,
) -> tuple[bool, int]:
    """Logic-mode group decision (sim_signal.c ~lines 3228-3330): count set gates per sample.

    The group is over threshold when count >= multiplicity; it fires at the first sample over
    threshold that lasted min_time (steps). Returns (fired, first sample index).
    """
    counts = gate_bits[members].sum(axis=0)
    over = counts >= multiplicity
    need = _steps(min_time, dt)
    run = 0
    for k, flag in enumerate(over):
        run = run + 1 if flag else 0
        if flag and run >= max(need, 1):
            return True, k
    return False, -1


def analog_sum_group(
    signal: np.ndarray,
    members: list[int],
    threshold: float,
    shape: list[float] | None = None,
    clipping: float = 0.0,
    offset_ns: float = 0.0,
    dt: float = 1.0,
) -> tuple[bool, int]:
    """Analog sum (sim_signal.c ~lines 2588-2634 shaping and clipping, ~3462-3500 group sum).

    Each member is shaped (kernel shape, sample k takes input k + offset/dt - i), clipped per pixel,
    and the members are summed. Fires where the sum is strictly above the threshold.
    """
    taps = shape if shape else [1.0]
    off = int(offset_ns / dt)
    n = signal.shape[1]
    total = np.zeros(n)
    for p in members:
        row = signal[p]
        shaped = np.zeros(n)
        for k in range(n):
            for i, coeff in enumerate(taps):
                idx = k + off - i
                if 0 <= idx < n:
                    shaped[k] += row[idx] * coeff
        if clipping > 0:
            shaped = np.minimum(shaped, clipping)
        total += shaped
    above = np.nonzero(total > threshold)[0]
    if above.size == 0:
        return False, -1
    return True, int(above[0])


# ---------------------------------------------------------------------------------------------
# obdeect kernel access through trigger_kernel_driver.cpp
# ---------------------------------------------------------------------------------------------

DRIVER_SOURCE = Path(__file__).with_name("trigger_kernel_driver.cpp")


def default_obdeect_include() -> Path:
    """obdeect headers (src/camera/cpp/include) of an obdeect source checkout.

    Searched in order: ``$OBDEECT_SOURCE``, the workspace checkout next to this repository and
    a checkout inside it (``./obdeect``, as in CI). Returns the first that exists, else the
    workspace path.
    """
    relative = Path("src/camera/cpp/include")
    repo = Path(__file__).resolve().parents[3]
    # /opt/obdeect: the sources in the validation image
    candidates = [repo.parent / "obdeect", repo / "obdeect", Path("/opt/obdeect")]
    if os.environ.get("OBDEECT_SOURCE"):
        candidates.insert(0, Path(os.environ["OBDEECT_SOURCE"]))
    for root in candidates:
        if (root / relative / "obdeect/camera/trigger.hpp").is_file():
            return root / relative
    return repo.parent / "obdeect" / relative


def build_driver(
    out_dir: Path, include_dir: Path | None = None, compiler: str | None = None
) -> Path:
    """Compile trigger_kernel_driver.cpp against obdeect's trigger.hpp into out_dir.

    compiler None: clang++ if installed, else g++ (the validation image has only g++).

    The camera headers include headers of other obdeect components (e.g. obdeect/stream), so
    the include directories of all components next to include_dir (src/*/cpp/include) are added.
    """
    compiler = compiler or shutil.which("clang++") or "g++"
    include_dir = include_dir or default_obdeect_include()
    component_includes = sorted(include_dir.parents[2].glob("*/cpp/include"))
    includes = [include_dir, *(d for d in component_includes if d != include_dir)]
    out_dir.mkdir(parents=True, exist_ok=True)
    binary = out_dir / "trigger_kernel_driver"
    result = subprocess.run(
        [
            compiler,
            "-std=c++17",
            "-O1",
            *(f"-I{d}" for d in includes),
            str(DRIVER_SOURCE),
            "-o",
            str(binary),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(f"building {binary.name} failed:\n{result.stderr}")
    return binary


@dataclass
class KernelCase:
    """Input of the obdeect kernel (see the protocol in trigger_kernel_driver.cpp)."""

    kind: str  # analog_sum | majority | digital_sum
    signal: np.ndarray  # [pixel][sample]
    dt: float  # ns, trigger time step
    t0: float = 0.0
    sampling_rate_ghz: float = 0.25
    pedestal: float = 0.0
    enabled: list[int] | None = None
    trigger_disabled: list[int] | None = None
    threshold: float = 0.0
    clipping: float = 0.0
    gate_length: float = 0.0
    hysteresis: float = 0.0
    delay: float = 0.0
    time_over_threshold: float = 0.0
    sigsum_over_threshold: float = 0.0
    gate_strict: bool = False
    min_time: float = 0.0
    min_sigsum: float = 0.0
    multiplicity_offset: float = -0.5
    asum_shape: list[float] = field(default_factory=list)
    asum_offset: float = 0.0
    dsum: DigitalSumParams = field(default_factory=DigitalSumParams)
    groups: list[dict] = field(
        default_factory=list
    )  # {"multiplicity", "pixels", "required", "presum_from"}


def driver_input(case: KernelCase) -> str:
    """Text input of trigger_kernel_driver.cpp for a case."""
    n_pix, n = case.signal.shape
    enabled = case.enabled or [1] * n_pix
    disabled = case.trigger_disabled or [0] * n_pix
    d = case.dsum
    # obdeect reads the digital-sum threshold and clipping from the dsum parameters (trigger.hpp).
    threshold = d.threshold if case.kind == "digital_sum" else case.threshold
    clipping = d.clipping if case.kind == "digital_sum" else case.clipping
    lines = [
        case.kind,
        f"{case.sampling_rate_ghz!r} {n_pix} {n} {case.dt!r} {case.t0!r} {case.pedestal!r}",
        "enabled " + " ".join(str(int(x)) for x in enabled),
        "trigger_disabled " + " ".join(str(int(x)) for x in disabled),
        "params "
        + " ".join(
            [
                repr(float(threshold)),
                repr(float(clipping)),
                repr(case.gate_length),
                repr(case.hysteresis),
                repr(case.delay),
                repr(case.time_over_threshold),
                repr(case.sigsum_over_threshold),
                str(int(case.gate_strict)),
                "0.0",  # output_amplitude (logic mode)
                "0.0",  # output rise
                "0.0",  # output fall
                repr(case.multiplicity_offset),
                repr(case.min_time),
                repr(case.min_sigsum),
                repr(case.asum_offset),
            ]
        ),
        f"asum_shape {len(case.asum_shape)} "
        + " ".join(repr(float(x)) for x in case.asum_shape),
        "dsum_params "
        + " ".join(
            str(x)
            for x in [
                int(d.pedsub),
                d.pre_clipping,
                d.shape_offset,
                repr(d.offset_ns),
                d.ignore_below,
                d.zero_clip,
                d.prescale[0],
                d.prescale[1],
                d.presum_shift,
                d.presum_max,
            ]
        ),
        f"dsum_shape {len(d.shape)} " + " ".join(str(int(x)) for x in d.shape),
        str(len(case.groups)),
    ]
    for g in case.groups:
        pixels = g["pixels"]
        required = g.get("required", [0] * len(pixels))
        presum = g.get("presum_from")
        lines.append(
            f"{g['multiplicity']} {len(pixels)} "
            + " ".join(str(p) for p in pixels)
            + " "
            + " ".join(str(int(r)) for r in required)
            + (" 0" if presum is None else " 1")
        )
        if presum is not None:
            for lst in presum:
                lines.append(f"{len(lst)} " + " ".join(str(q) for q in lst))
    for row in case.signal:
        lines.append(
            " ".join(
                repr(float(x)) if case.kind != "digital_sum" else str(int(x))
                for x in row
            )
        )
    return "\n".join(lines) + "\n"


_RESULT = re.compile(r"group (\d+) fired (\d) time (\S+)")


#: Variant hook (--inject-flip): the first kernel result of the run has its fired flag inverted.
_INJECT = {"flip_pending": False}


def run_kernel(binary: Path, case: KernelCase) -> dict:
    """Evaluate the obdeect kernel: {"triggered", "time", "first_group", "groups": [(fired, time)]}."""
    result = _run_kernel(binary, case)
    if _INJECT["flip_pending"]:
        _INJECT["flip_pending"] = False
        result = {**result, "triggered": 1 - result["triggered"]}
    return result


def _run_kernel(binary: Path, case: KernelCase) -> dict:
    proc = subprocess.run(
        [str(binary)],
        input=driver_input(case),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"trigger kernel driver failed ({proc.returncode}): {proc.stderr.strip()}"
        )
    head = proc.stdout.splitlines()[0].split()
    groups = []
    for line in proc.stdout.splitlines()[1:]:
        m = _RESULT.match(line)
        if m:
            groups.append((int(m.group(2)), float(m.group(3))))
    return {
        "triggered": int(head[1]),
        "time": float(head[3]),
        "first_group": int(head[5]),
        "groups": groups,
    }


# ---------------------------------------------------------------------------------------------
# Sweeps: obdeect kernel vs reference on synthetic sample arrays (G-EXACT, atol 0)
# ---------------------------------------------------------------------------------------------

#: Digital-sum parameter generations (FC-TRG-08): appendix 54 / 36:256 / 1276, Prod5 50 / 40:256 / 127,
#: model 8.0.0 (MSTx-FlashCam production table: dsum_prescale 2.0.0 = 42/256, dsum_threshold 2.0.1 = 55,
#: dsum_clipping 85, dsum_presum_shift 1, dsum_presum_max 127, dsum_zero_clip 1, shaping [1, 1, -1, -1]).
DSUM_GENERATIONS = {
    "appendix_54_36_256_1276": {
        "shape": [1, 1, -1, -1],
        "presum_shift": 0,
        "presum_max": 1276,
        "clipping": 0,
        "zero_clip": 0,
        "prescale": (36, 256),
        "threshold": 54,
    },
    "prod5_50_40_256_127": {
        "shape": [1, 1, -1, -1],
        "presum_shift": 1,
        "presum_max": 127,
        "clipping": 85,
        "zero_clip": 1,
        "prescale": (40, 256),
        "threshold": 50,
    },
    "model_8_0_0": {
        "shape": [1, 1, -1, -1],
        "presum_shift": 1,
        "presum_max": 127,
        "clipping": 85,
        "zero_clip": 1,
        "prescale": (42, 256),
        "threshold": 55,
    },
}


def sweep_digital_sum(binary: Path, seed: int = 7, trials: int = 60) -> dict:
    """FC-TRG-01/08: fired flag and first-sample time, digital sum with and without presum."""
    rng = np.random.default_rng(seed)
    n = mism = fired = 0
    per_set = {}
    for name, kw in DSUM_GENERATIONS.items():
        set_mism = 0
        for trial in range(trials):
            npix, nst = 9, 48
            sig = rng.poisson(4.0, size=(npix, nst)).astype(float) + rng.integers(
                0, 3, (npix, 1)
            )
            for _ in range(rng.integers(0, 3)):
                p = rng.integers(0, npix)
                t = rng.integers(5, 40)
                sig[p, t : t + 3] += rng.integers(150, 500)
            sig = np.clip(sig, 0, 4095)
            presum_from = [list(range(1, 9))] if trial % 2 else None
            d = DigitalSumParams(pedsub=False, **kw)
            group = {"multiplicity": 1, "pixels": [0], "presum_from": presum_from}
            case = KernelCase(
                kind="digital_sum",
                signal=sig,
                dt=4.0,
                sampling_rate_ghz=0.25,
                dsum=d,
                groups=[group],
            )
            out = run_kernel(binary, case)
            samples = digital_sum_samples(sig, 0.0, d, 0.25)
            f, k = digital_sum_group(samples, [0], d, presum_from=presum_from)
            n += 1
            fired += int(f)
            if not (out["triggered"] == int(f) and (not f or out["time"] == k * 4.0)):
                mism += 1
                set_mism += 1
        per_set[name] = set_mism
    return {
        "dsum_cases": n,
        "dsum_fired": fired,
        "dsum_mismatches": mism,
        "dsum_mismatches_per_set": per_set,
    }


def sweep_majority(binary: Path) -> dict:
    """NC-TRG-01: rectangular pulse trains at ToT 1.9/2.1 ns, pairs 2.9/3.1 ns apart, 3-pixel group."""
    dt = 0.1
    n_samples = 400
    n = mism = fired = 0
    for tot in (1.9, 2.1):
        for sep in (None, 2.9, 3.1):
            for shift in range(3):
                sig = np.zeros((3, n_samples))
                _rect(sig[0], 5.0, tot, 20.0, dt)
                if sep is not None:
                    _rect(sig[0], 5.0 + sep, tot, 20.0, dt)
                _rect(sig[1], 6.0, tot, 20.0, dt)
                _rect(sig[2], 5.0 + shift, tot, 20.0, dt)
                p = DiscriminatorParams(
                    threshold=10.0, time_over_threshold=2.0, time_step=dt
                )
                bits = np.stack([discriminator_pixel(sig[i], p) for i in range(3)])
                f, k = majority_group_logic(bits, [0, 1, 2], 2, 0.0, dt)
                case = KernelCase(
                    kind="majority",
                    signal=sig,
                    dt=dt,
                    sampling_rate_ghz=0.25,
                    threshold=10.0,
                    time_over_threshold=2.0,
                    groups=[{"multiplicity": 2, "pixels": [0, 1, 2]}],
                )
                out = run_kernel(binary, case)
                n += 1
                fired += int(f)
                if not (
                    out["triggered"] == int(f)
                    and (not f or abs(out["time"] - k * dt) < 1e-9)
                ):
                    mism += 1
    return {"majority_cases": n, "majority_fired": fired, "majority_mismatches": mism}


def _rect(row: np.ndarray, start: float, width: float, amp: float, dt: float) -> None:
    k0 = round(start / dt)
    k1 = round((start + width) / dt)
    row[k0:k1] += amp


def sweep_analog_sum(binary: Path, seed: int = 3) -> dict:
    """LST-TRG-03: step and double pulses through shaping, clipping and offset (21-pixel group)."""
    rng = np.random.default_rng(seed)
    n = mism = fired = 0
    for shape in ([], [1.0, 0.5], [0.2, 0.6, 0.2]):
        for clip in (0.0, 15.0):
            for offset in (0.0, 2.0):
                for trial in range(10):
                    npix, nst = 21, 40
                    sig = np.zeros((npix, nst))
                    for _ in range(3):
                        p = rng.integers(0, npix)
                        t = rng.integers(3, 30)
                        w = rng.integers(1, 4)
                        sig[p, t : t + w] += rng.uniform(2, 25)
                    sig += rng.uniform(0, 0.5, size=sig.shape)
                    members = list(range(npix))
                    thr = 40.0 if trial % 2 else 20.0
                    f, k = analog_sum_group(
                        sig,
                        members,
                        thr,
                        shape=shape,
                        clipping=clip,
                        offset_ns=offset,
                        dt=1.0,
                    )
                    case = KernelCase(
                        kind="analog_sum",
                        signal=sig,
                        dt=1.0,
                        sampling_rate_ghz=0.25,
                        threshold=thr,
                        clipping=clip,
                        asum_shape=shape,
                        asum_offset=offset,
                        groups=[{"multiplicity": 1, "pixels": members}],
                    )
                    out = run_kernel(binary, case)
                    n += 1
                    fired += int(f)
                    if not (
                        out["triggered"] == int(f)
                        and (not f or abs(out["time"] - k) < 1e-9)
                    ):
                        mism += 1
    return {"asum_cases": n, "asum_fired": fired, "asum_mismatches": mism}


def main(argv=None) -> int:
    from obdeect_validation.adapters import common

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--include",
        type=Path,
        default=None,
        help="obdeect headers (default: the obdeect checkout next to this repository)",
    )
    parser.add_argument(
        "--sweep",
        choices=["all", "dsum", "majority", "asum"],
        default="all",
        help="which kernel family to run (each case gates its own family)",
    )
    parser.add_argument(
        "--inject-flip",
        action="store_true",
        help="injected error: invert the fired flag of the first kernel result",
    )
    args = parser.parse_args(argv)
    _INJECT["flip_pending"] = args.inject_flip
    root = Path.cwd()
    binary = build_driver(root / "driver", args.include)
    metrics = {}
    details = {
        "reference": "sim_telarray/common/sim_signal.c (numpy re-implementation, this module)",
        "obdeect_kernel": "obdeect/src/camera/cpp/include/obdeect/camera/trigger.hpp via trigger_kernel_driver.cpp",
        "driver_binary": str(binary),
        "reference_class": "sim_telarray (source-level)",
        "parameter_sets": DSUM_GENERATIONS,
    }
    if args.sweep in ("all", "dsum"):
        metrics.update(sweep_digital_sum(binary))
    if args.sweep in ("all", "majority"):
        metrics.update(sweep_majority(binary))
    if args.sweep in ("all", "asum"):
        metrics.update(sweep_analog_sum(binary))
    metrics["kernel_mismatches"] = sum(
        v for k, v in metrics.items() if k.endswith("_mismatches")
    )
    cases = sum(v for k, v in metrics.items() if k.endswith("_cases"))
    fired = sum(v for k, v in metrics.items() if k.endswith("_fired"))
    metrics["kernel_cases"] = cases
    # A sweep in which nothing fires would agree trivially: the gate needs a firing fraction.
    metrics["kernel_fired_fraction"] = fired / cases if cases else float("nan")
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
