"""Runtime validation of native photoelectron statistics for fractional photon rows."""

import numpy as np
import pytest
from obdeect.camera import simulate


def _one_pixel_model():
    pulse = {"x": [0.0, 1.0], "y": [1.0, 1.0]}
    gain = {
        "pulse_shape": pulse,
        "pedestal": 400.0,
        "noise": 0.0,
        "max_signal": 4095.0,
        "amplitude": 10.0,
    }
    return {
        "schema": "obdeect.camera.model",
        "schema_version": "0.1.0",
        "name": "fractional-bunch-statistics",
        "pixel_shape": "hexagon",
        "pixel_size": 0.05,
        "pixel_rotation": 0.0,
        "pixels": {
            "x": [0.0],
            "y": [0.0],
            "z": [0.0],
            "nx": [0.0],
            "ny": [0.0],
            "nz": [1.0],
            "id": [0],
            "module": [0],
            "enabled": [1],
            "qe_scale": [1.0],
            "gain_scale": [1.0],
            "nsb_rate": [0.0],
            "time_offset": [0.0],
        },
        "detection": {
            "quantum_efficiency": {"x": [300.0, 600.0], "y": [1.0, 1.0]},
            "filter": None,
            "light_guide": None,
            "collection_efficiency": 1.0,
        },
        "spe": {
            "amplitude_pdf": {"x": [0.0, 1.0, 2.0], "y": [0.0, 1.0, 0.0]},
            "time_jitter": 0.0,
        },
        "electronics": {
            "sampling_rate": 1.0,
            "n_samples": 40,
            "readout_offset": -10.0,
            "analog_step": 0.25,
            "trace_start": -20.0,
            "trace_length": 120.0,
            "gains": [gain, {**gain, "amplitude": 0.5}],
        },
        "trigger": {
            "kind": "analog_sum",
            "groups": [{"pixels": [0], "required": [0], "multiplicity": 1}],
            "pulse_shape": pulse,
            "amplitude": 2.0,
            "threshold": 20.0,
            "clipping": 0.0,
            "gate_length": 4.0,
            "hysteresis": 0.0,
            "time_step": 0.25,
            "delay": 0.0,
        },
        "provenance": {
            "model_version": "test",
            "telescope": "TEST-01",
            "parameters": {},
        },
    }


def test_native_half_photon_rows_have_poisson_overdispersion_against_reference():
    """Record native Poisson(.5) behavior; reference bunches allow at most one PE each."""
    camera = simulate.compile_camera(_one_pixel_model(), nominal=True)
    photons = {
        name: np.asarray([value], dtype=np.float32)
        for name, value in {
            "x": 0.0,
            "y": 0.0,
            "cx": 0.0,
            "cy": 0.0,
            "cz": 1.0,
            "t": 0.0,
            "w": 0.5,
            "wavelength": 400.0,
        }.items()
    }
    observed = np.asarray(
        [
            simulate.simulate_telescope(
                camera,
                photons,
                seed=20261206,
                event=event,
                telescope=1,
                readout=False,
                allow_weighted=True,
            ).photoelectrons_primary
            for event in range(1, 513)
        ],
        dtype=float,
    )

    # sim_telarray folds the fractional bunch into one Bernoulli trial: mean 0.5 and variance 0.25
    # at unit acceptance, and no row can yield more than one PE. Native currently uses Poisson,
    # whose mean and variance are both 0.5 but whose support includes multiple PEs per row.
    assert observed.mean() == pytest.approx(0.5, abs=0.08)
    assert observed.var(ddof=1) == pytest.approx(0.5, abs=0.08)
    assert np.count_nonzero(observed > 1) > 0
    assert observed.var(ddof=1) / 0.25 > 1.4  # >1.4x reference Bernoulli variance
