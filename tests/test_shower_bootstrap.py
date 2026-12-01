from obdeect_validation.adapters.shower_bootstrap import summarize


def test_camera_width_and_signal_use_matched_pixel_readout():
    arrivals = {
        "all_geometry_matches": True,
        "all_event_header_matches": True,
        "per_event_telescope": [
            {
                "event_number": event,
                "telescope_id": 1,
                "reference_density_photons_m2": 100.0,
                "candidate_density_photons_m2": 110.0,
                "arrival_difference_ns": -3.0,
            }
            for event in (1, 2)
        ],
    }
    focal = [
        {
            "event": event,
            "telescope": 1,
            "reference": {"weight_photons": 1000.0, "width_deg": 0.2},
            "candidate": {"weight_photons": 1100.0, "width_deg": 0.3},
        }
        for event in (1, 2)
    ]
    camera = [
        {
            "event": event,
            "telescope": 1,
            "reference": {"signal_photoelectrons": 100, "width_deg": 0.2},
            "candidate": {"signal_photoelectrons": 110, "width_deg": 0.21},
        }
        for event in (1, 2)
    ]
    result = summarize(arrivals, focal, seed=11, replicates=16, camera_readout=camera)
    metrics = result["telescopes"][1]
    assert metrics["width_deg"]["verdict"] == "outside tolerance"
    assert metrics["camera"]["width_deg"]["verdict"] == "within tolerance"
    assert (
        metrics["camera"]["signal_relative_difference"]["verdict"] == "within tolerance"
    )
    assert metrics["camera"]["centroid_displacement_deg"]["verdict"] == "unqualified"
    assert metrics["arrival_difference_ns"]["verdict"] == "outside tolerance"
