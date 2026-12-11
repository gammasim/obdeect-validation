import importlib.util
import json
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "collect_report.py"
SPEC = importlib.util.spec_from_file_location("collect_report", SCRIPT)
collect_report = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(collect_report)


def _report(tmp_path):
    report = tmp_path / "2026-01-01"
    case = report / "sources.flasher-dish"
    case.mkdir(parents=True)
    (case / "metrics.json").write_text(
        json.dumps({"photon_ratio": 1.0015, "photon_ratio_se": 0.0008})
    )
    (case / "stage1.png").write_bytes(b"png")
    (case / "extra.png").write_bytes(b"png")
    summary = {
        "suite": "full",
        "status": "FAIL",
        "cases": [
            {
                "id": "sources.flasher-dish",
                "name": "Dish flasher versus ff-1m",
                "status": "FAIL",
                "metrics": [
                    {"metric": "event_count_delta", "status": "PASS"},
                    {"metric": "t_mean_limit_exceeded", "status": "FAIL"},
                ],
            }
        ],
    }
    (report / "summary.json").write_text(json.dumps(summary))
    return report


def test_format_row_marks_missing_and_wrong_values():
    assert (
        collect_report.format_row("{a:.2f} ± {b:.2f}", {"a": 1, "b": 0.5})
        == "1.00 ± 0.50"
    )
    assert collect_report.format_row("{a:.2f}", {}) == collect_report.MISSING
    assert collect_report.format_row("{a:.2f}", {"a": "x"}) == collect_report.MISSING


def test_headline_drops_parts_with_missing_metrics():
    entry = {"headline": "photons {a:.1f}, camera {b:.1f}"}
    assert collect_report._headline(entry, {"a": 1.0}) == "photons 1.0"
    assert collect_report._headline(entry, {}) == collect_report.MISSING


def test_readme_has_step_sections_figures_and_failed_checks(tmp_path):
    report = _report(tmp_path)
    readme = collect_report.write_readme(report).read_text()
    assert "**Result: 1 FAIL**" in readme
    assert "## 1. Light sources" in readme
    assert "[Flasher on the dish vs ff-1m](#sources-flasher-dish)" in readme
    assert "photons 1.0015 ± 0.0008" in readme
    assert "failed: `t_mean_limit_exceeded`" in readme
    assert "(sources.flasher-dish/stage1.png)" in readme
    # Figures without a caption in the layout are still shown.
    assert "Other figures:" in readme and "(sources.flasher-dish/extra.png)" in readme


def test_rewrite_keeps_hand_written_notes(tmp_path):
    report = _report(tmp_path)
    readme = collect_report.write_readme(report)
    text = readme.read_text().replace(
        "<!-- notes:sources -->\n\n", "<!-- notes:sources -->\nff-1m finding.\n"
    )
    readme.write_text(text)
    rewritten = collect_report.write_readme(report).read_text()
    assert "<!-- notes:sources -->\nff-1m finding.\n<!-- /notes -->" in rewritten


def _run(tmp_path, name, case_ids):
    run = tmp_path / name
    for case_id in case_ids:
        (run / case_id).mkdir(parents=True)
        (run / case_id / "metrics.json").write_text("{}")
    summary = {"suite": "s", "status": "PASS", "cases": []}
    summary["cases"] = [{"id": c, "status": "PASS", "metrics": []} for c in case_ids]
    (run / "summary.json").write_text(json.dumps(summary))
    return run


def test_unlisted_case_directory_is_not_shown(tmp_path):
    report = _report(tmp_path)
    (report / "stale.case").mkdir()
    (report / "stale.case" / "metrics.json").write_text("{}")
    assert "stale.case" not in collect_report.write_readme(report).read_text()


def test_collect_replaces_stale_cases_and_keeps_notes(tmp_path):
    report = tmp_path / "report"
    collect_report.collect(_run(tmp_path, "old", ["sources.old", "stream.a"]), report)
    (report / "README.md").write_text("<!-- notes:intro -->\nkeep\n<!-- /notes -->\n")
    collect_report.collect(_run(tmp_path, "new", ["stream.a"]), report)
    assert not (report / "sources.old").exists()
    readme = collect_report.write_readme(report).read_text()
    assert "sources.old" not in readme and "keep" in readme


def test_add_records_report_only_cases(tmp_path):
    report = tmp_path / "report"
    collect_report.collect(_run(tmp_path, "full", ["stream.a"]), report)
    collect_report.collect(
        _run(tmp_path, "perf", ["performance.stages"]), report, add=True
    )
    assert (report / "stream.a").is_dir()  # adding keeps the main run
    listed = json.loads((report / collect_report.REPORT_ONLY).read_text())
    assert listed == {"cases": ["performance.stages"]}
    readme = collect_report.write_readme(report).read_text()
    assert "## 2. Performance" in readme and "REPORT ONLY" in readme
    assert json.loads((report / "summary.json").read_text())["suite"] == "s"


def test_reading_guide_and_differences_only_for_current_reports(tmp_path):
    report = _report(tmp_path)
    layout = collect_report._read_json(collect_report.LAYOUT)
    readme = collect_report.render_readme(report, layout, {})
    assert (
        "## How to read this report" not in readme
    )  # 2026-01-01 predates layout["since"]
    assert "predates the reading guide" in readme
    current = report.rename(tmp_path / "2099-01-01")
    metrics = {"t_mean_delta": 0.001, "photon_ratio": 1.0, "photon_ratio_se": 0.001}
    (current / "sources.flasher-dish" / "metrics.json").write_text(json.dumps(metrics))
    readme = collect_report.render_readme(current, layout, {})
    assert "## How to read this report" in readme
    assert "> **Expected differences.**" in readme and "+0.001 ns" in readme
    # Paragraphs of the guide are separated, list items are not.
    assert (
        "**What PASS means.**"
        in readme.split("**What is compared.**")[1].split("\n\n")[1]
    )


def test_links_are_listed_not_embedded(tmp_path):
    report = _report(tmp_path)
    entry = {"links": {"label": "simtools plots", "files": ["*.png"]}}
    lines = collect_report._figures(report / "sources.flasher-dish", entry, report)
    assert lines[0].startswith(
        "simtools plots: [extra.png](sources.flasher-dish/extra.png)"
    )
    assert not any(line.startswith("![") for line in lines)


def test_curvature_cases_have_their_own_step_and_detail_values(tmp_path):
    report = tmp_path / "2099-01-01"
    shower = {
        "pe_ratio": {
            "measured_ratio": 1.25,
            "predicted_ratio": 1.24,
            "ratio_error": 0.01,
        }
    }
    cases = {
        "propagation.extinction-analytic": ({"sample_count": 16}, {}),
        "propagation.curvature-chapman": ({"sample_count": 30}, {}),
        "chain.curvature-high-zenith": (
            {"file_count": 2, "pe_ratio_vs_prediction_limit_exceeded": 0},
            {"showers": [shower, shower]},
        ),
    }
    for case_id, (metrics, details) in cases.items():
        (report / case_id).mkdir(parents=True)
        (report / case_id / "metrics.json").write_text(json.dumps(metrics))
        (report / case_id / "details.json").write_text(json.dumps(details))
    summary = {"suite": "s", "status": "PASS", "cases": []}
    summary["cases"] = [{"id": c, "status": "PASS", "metrics": []} for c in cases]
    (report / "summary.json").write_text(json.dumps(summary))
    readme = collect_report.write_readme(report).read_text()
    atmosphere = readme.split("## 1. Atmosphere (propagation)")[1].split("## 2.")[0]
    curvature = readme.split("## 2. Earth curvature (large zenith angles)")[1]
    assert "extinction-analytic" in atmosphere and "curvature-chapman" not in atmosphere
    assert "curvature-chapman" in curvature and "curvature-high-zenith" in curvature
    assert "65°: p.e. ratio 1.2500 vs predicted 1.2400" in readme
    # A details field that is absent gives the missing mark, not an error.
    assert collect_report.format_row("{showers[5][x]}", {"showers": []}) == "–"


def test_table_fills_row_keys_and_marks_missing_cells():
    table = {
        "row_label": "Stage",
        "rows": [
            {"key": "propagation", "label": "propagation"},
            {"key": "compile_model", "label": "compile model"},
            {"key": "to_simtel", "label": "to-simtel"},
        ],
        "columns": [
            {"label": "Wall s", "metric": "{row}_wall_s_median", "format": ".2f"},
            {"label": "Share", "metric": "{row}_cpu_share", "format": ".0%"},
            {"label": "Profiled", "metric": "{row}_profiled"},
        ],
    }
    metrics = {
        "propagation_wall_s_median": 2.2372,
        "propagation_cpu_share": 0.25,
        "propagation_profiled": True,
        "to_simtel_wall_s_median": "x",
    }
    assert collect_report._table(table, metrics) == [
        "| Stage | Wall s | Share | Profiled |",
        "|---|---|---|---|",
        "| propagation | 2.24 | 25% | True |",
        "",
    ]
    # Missing or wrong-typed values give the missing mark; a row with no value is left out.
    assert collect_report._table(table, {"to_simtel_cpu_share": 0.5}) == [
        "| Stage | Share |",
        "|---|---|",
        "| to-simtel | 50% |",
        "",
    ]  # columns without any value are left out
    assert collect_report._table(table, {}) == []
    assert collect_report._table(table, {"to_simtel_wall_s_median": "x"}) == []


def test_performance_stage_table_in_readme(tmp_path):
    report = tmp_path / "2099-01-01"
    case = report / "performance.stages"
    case.mkdir(parents=True)
    metrics = {
        "trace_stream_wall_s_median": 12.1,
        "trace_stream_cpu_s_median": 10.31,
        "trace_stream_cpu_share": 0.8,
        "simtel_direct_wall_s_median": 11.68,
        "trace_stream_ns_per_photon_cpu": 103.3,
        "simtel_direct_ns_per_photon_cpu": 73.4,
        "timing_unreliable": False,
    }
    (case / "metrics.json").write_text(json.dumps(metrics))
    summary = {"suite": "performance", "status": "PASS", "cases": []}
    summary["cases"] = [{"id": "performance.stages", "status": "REPORT ONLY"}]
    (report / "summary.json").write_text(json.dumps(summary))
    readme = collect_report.write_readme(report).read_text()
    # Columns without any value (photons/s, spread) are left out.
    assert "| Program | Wall s | CPU s | CPU ns per photon |" in readme
    assert (
        "| ray-tracing: trace-stream (telescope optics) | 12.10 | 10.31 | 103 |"
        in readme
    )
    assert "| propagation: run (atmosphere) |" not in readme  # no values, so no row
    assert "trace-stream 103 ns/photon, sim_telarray 73 ns/photon (CPU)" in readme


def test_add_renders_gated_budget_checks_and_blocked_cases(tmp_path):
    run = tmp_path / "perf"
    case = run / "performance.air-shower"
    case.mkdir(parents=True)
    (case / "metrics.json").write_text(json.dumps({"ratio_wall_threads1": 2.5}))
    checks = [
        {
            "metric": "reference_completed",
            "expected": 1,
            "atol": 0,
            "actual": 1,
            "status": "PASS",
        },
        {
            "metric": "candidate_envelope_wall_budget_exceeded",
            "expected": 0,
            "atol": 0,
            "actual": 1,
            "status": "FAIL",
        },
    ]
    summary = {
        "suite": "performance",
        "status": "FAIL",
        "cases": [
            {"id": "performance.air-shower", "status": "FAIL", "metrics": checks},
            {
                "id": "performance.air-shower-proton",
                "status": "BLOCKED",
                "missing_inputs": ["/validation/inputs/proton.iact"],
            },
        ],
    }
    (run / "summary.json").write_text(json.dumps(summary))
    report = tmp_path / "2099-01-01"
    report.mkdir()
    collect_report.collect(run, report, add=True)
    readme = collect_report.write_readme(report).read_text()
    # Checks in words; the bookkeeping checks (runs completed) in one line.
    label = "obdeect chain wall ≤ sim_telarray wall (trace-stream on all cores)"
    assert f"| {label} | 1 | FAIL |" in readme
    assert "All runs completed with their repetitions (1 checks)." in readme
    assert "air-shower-proton" in readme
    assert "BLOCKED" in readme and "/validation/inputs/proton.iact" in readme
    assert "REPORT ONLY" not in readme.split("## 1.")[0]


def test_performance_is_a_separate_section_at_the_bottom(tmp_path):
    run = _run(tmp_path, "full", ["stream.a", "sources.b"])
    report = tmp_path / "2099-01-01"
    collect_report.collect(run, report)
    perf = _run(
        tmp_path,
        "perf",
        ["performance.stages", "performance.profile", "performance.air-shower"],
    )
    (perf / "performance.air-shower" / "metrics.json").write_text(
        json.dumps(
            {"reference_wall_s": 20.0, "reference_cpu_s": 19.0, "timing_unreliable": 0}
        )
    )
    collect_report.collect(perf, report, add=True)
    readme = collect_report.write_readme(report).read_text()
    top, bottom = readme.split("## Scope and limits")
    # Validation overview and result count: no performance cases.
    assert (
        "performance." not in top.split("## How to read")[0].split("[3. Performance")[0]
    )
    assert "**Result: 2 PASS**" in top
    title = "3. Performance: obdeect chain against sim_telarray"
    assert f"[{title}](#step-performance) is at the bottom: 3 REPORT ONLY." in top
    assert "## 3. Performance" not in top and '<a id="step-performance">' in bottom
    # Own overview table, then the cases in the layout's case_order.
    assert "| Case | Headline | Verdict |" in bottom
    order = [
        bottom.index(f'<a id="performance-{name}"></a>')
        for name in ("air-shower", "stages", "profile")
    ]
    assert order == sorted(order)
    # Quantity rows without a value are left out in the performance section.
    assert "| sim_telarray: wall s, CPU s | 20.00, 19.00 |" in bottom
    assert "| Reference CPU s |" not in bottom


def test_performance_section_shows_the_host_of_its_first_case(tmp_path):
    run = _run(tmp_path, "perf", ["performance.stages", "performance.profile"])
    (run / "performance.profile" / "details.json").write_text(
        json.dumps(
            {"host": {"host": "Apple M3 Pro (6 performance + 6 efficiency cores)"}}
        )
    )
    (run / "performance.stages" / "details.json").write_text(
        json.dumps({"host_info": {"nproc": 12}})
    )
    report = tmp_path / "2099-01-01"
    collect_report.collect(run, report)
    readme = collect_report.write_readme(report).read_text()
    assert "Host: Apple M3 Pro (6 performance + 6 efficiency cores)" in readme
    assert readme.count("Host: ") == 1


def test_no_host_line_without_host_value(tmp_path):
    run = _run(tmp_path, "perf", ["performance.stages"])
    (run / "performance.stages" / "details.json").write_text(
        json.dumps({"host_info": {"nproc": 12, "host": None}})
    )
    report = tmp_path / "2099-01-01"
    collect_report.collect(run, report)
    assert "Host: " not in collect_report.write_readme(report).read_text()


def test_camera_report_keeps_provenance_and_only_failed_checks(tmp_path):
    import subprocess
    import sys

    run = _run(tmp_path, "camera-run", ["camera.pass", "camera.fail"])
    summary = json.loads((run / "summary.json").read_text())
    summary["suite"] = "camera"
    summary["provenance"] = {"distributions": {"obdeect": {"version": "0.10.1"}}}
    summary["cases"][0]["metrics"] = [{"metric": "passing_check", "status": "PASS"}]
    summary["cases"][1].update(
        status="FAIL",
        metrics=[
            {
                "metric": "bad_charge",
                "actual": 2.0,
                "expected": 1.0,
                "atol": 0.1,
                "status": "FAIL",
            }
        ],
    )
    (run / "summary.json").write_text(json.dumps(summary))
    (run / "container.json").write_text('{"image": "test"}')
    (run / "camera.fail" / "details.json").write_text(
        '{"verbose": true, "blocked": "camera process failed"}'
    )
    (run / "camera.fail" / "figure.png").write_bytes(b"png")
    report = tmp_path / "reports" / "0.10.1" / "camera"
    script = tmp_path / "scripts" / SCRIPT.name
    script.parent.mkdir()
    script.write_bytes(SCRIPT.read_bytes())
    subprocess.run([sys.executable, str(script), "--camera", str(run)], check=True)
    text = (report / "README.md").read_text()
    assert "0.10.1" in text and "camera.pass" in text and "camera.fail" in text
    assert "bad_charge" in text and "2.0" in text and "0.1" in text
    assert "camera process failed" in text
    assert "passing_check" not in text
    assert (report / "summary.json").is_file() and (report / "container.json").is_file()
    assert (report / "camera.fail" / "metrics.json").is_file()
    assert not (report / "camera.fail" / "details.json").exists()
    assert not (report / "camera.fail" / "figure.png").exists()


def test_camera_report_handles_missing_version_and_failed_step(tmp_path):
    report = _run(tmp_path, "camera", ["camera.broken"])
    summary = json.loads((report / "summary.json").read_text())
    summary["provenance"] = {"distributions": {"obdeect": None}}
    summary["cases"][0].update(
        status="ERROR", steps=[{"name": "simulate", "returncode": 1}]
    )
    (report / "summary.json").write_text(json.dumps(summary))
    text = collect_report.write_camera_readme(report).read_text()
    assert "simulate" in text and "1" in text


# --- element reports -------------------------------------------------------------------

LAYOUT = collect_report._read_json(collect_report.LAYOUT)


def _eq(metric, actual, se, margin, status):
    return {
        "metric": metric,
        "equivalence": {
            "margin": margin,
            "se_metric": f"{metric}_se",
            "reference": 0,
            "power_factor": 4,
        },
        "actual": actual,
        "se": se,
        "status": status,
    }


ELEMENT_CASES = [
    (
        "lst.imp.mirror-list",
        "LST-IMP-01: mirror list vs ecsv",
        "PASS",
        [_eq("area_ratio", 0.0001, 0.0001, 0.005, "PASS")],
        {"reference_class": "analytic"},
    ),
    (
        "lst.opt.psf",
        "LST-OPT-01: PSF vs off-axis",
        "FAIL",
        [
            _eq("d80_bias", 0.03, 0.002, 0.02, "FAIL"),
            _eq("centroid_bias", 0.0001, 0.0001, 0.002, "PASS"),
        ],
        {"reference_class": "sim_telarray"},
    ),
    (
        "lst.cam.single-pe",
        "LST-CAM-01: single pe",
        "UNDERPOWERED",
        [_eq("pe_mean_bias", 0.001, 0.02, 0.01, "UNDERPOWERED")],
        {"reference_class": "sim_telarray"},
    ),
    (
        "lst.trg.turn-on",
        "LST-TRG-01: turn-on curve",
        "ERROR",
        [],
        {"error": "flasher run failed", "reference_class": "sim_telarray"},
    ),
    (
        "chain.optics-bypass1",
        "Full chain with optics bypass",
        "PASS",
        [_eq("pe_ratio", 0.002, 0.001, 0.01, "PASS")],
        {},
    ),
    (
        "chain.optics-bypass1-mstn",
        "NC-REQ-01: NectarCAM chain",
        "PASS",
        [_eq("hg_lg_ratio", 0.001, 0.001, 0.005, "PASS")],
        {},
    ),
    (
        "mst.imp.facets",
        "MST-IMP-01: facet positions",
        "PASS",
        [
            {
                "metric": "events_generated",
                "record": True,
                "reason": "context",
                "actual": 12,
                "status": "REC",
            }
        ],
        {"reference_class": "analytic"},
    ),
]


def _element_run(tmp_path):
    run = tmp_path / "run"
    cases = []
    for case_id, name, status, metrics, extra in ELEMENT_CASES:
        case_dir = run / case_id
        case_dir.mkdir(parents=True)
        (case_dir / "metrics.json").write_text(json.dumps({"value": 1.0}))
        details = {k: v for k, v in extra.items() if k in ("reference_class",)}
        (case_dir / "details.json").write_text(json.dumps(details))
        case = {"id": case_id, "name": name, "status": status, "metrics": metrics}
        case.update({k: v for k, v in extra.items() if k == "error"})
        cases.append(case)
    (run / "lst.imp.mirror-list" / "fig.png").write_bytes(b"png")
    summary = {
        "suite": "elements",
        "status": "FAIL",
        "provenance": {
            "platform": "test",
            "git": [{"path": "/models", "head": "0123456789abcdef"}],
        },
        "cases": cases,
    }
    (run / "summary.json").write_text(json.dumps(summary))
    container = {
        "obdeect": {"version": "0.11.1", "commit": "abc123"},
        "simtools": {"checkout": "simtools main"},
        "reference_sim_telarray": {"revision": "master 7a57b358", "build": "in image"},
        "simulation_models": "simulation-models main, productions/8.0.0",
    }
    (run / "container.json").write_text(json.dumps(container))
    coverage = tmp_path / "plan-coverage.json"
    coverage.write_text(
        json.dumps(
            {
                "elements": {
                    "lst": [
                        {"id": "LST-IMP-01", "stage": "S1", "file": "lst.md"},
                        {"id": "LST-OPT-01", "stage": "S2", "file": "lst.md"},
                        {"id": "LST-CAM-01", "stage": "S3", "file": "lst.md"},
                        {"id": "LST-TRG-01", "stage": "S4", "file": "lst.md"},
                        {"id": "LST-SHW-01", "stage": "S5", "file": "lst.md"},
                    ],
                    "mst-structure": [
                        {"id": "MST-IMP-01", "stage": "S1", "file": "mst-structure.md"}
                    ],
                }
            }
        )
    )
    return run, coverage


def _variant_run(tmp_path, name, cases):
    run = tmp_path / name
    run.mkdir()
    (run / "summary.json").write_text(json.dumps({"suite": name, "cases": cases}))
    return run


def test_case_ids_map_to_elements_and_stages():
    def elements(case_id):
        return collect_report._elements(LAYOUT, case_id)

    def stage(case_id):
        return collect_report._stage(LAYOUT, case_id)

    assert elements("lst.imp.mirror-list") == ["lst"]
    assert elements("mst.imp.facets") == ["mst-structure"]
    assert elements("flashcam.trg.x") == ["mst-flashcam"]
    assert elements("nectarcam.cam.x") == ["mst-nectarcam"]
    assert elements("sst.shw.x") == ["sst"]
    assert elements("sci.shw.x") == ["science"]
    assert elements("camera.flasher-lstn01") == ["lst"]
    assert elements("camera.flasher-mstn02") == ["mst-nectarcam"]
    assert elements("camera.flasher-msts02") == ["mst-flashcam"]
    assert elements("camera.flasher-ssts01") == ["sst"]
    assert elements("optics.lst-7.0.0") == ["lst"]
    assert elements("optics.mst-7.0.0") == ["mst-structure"]
    assert elements("optics.sst-7.0.0") == ["sst"]
    assert elements("chain.optics-bypass1-mstn") == ["mst-nectarcam", "mst-structure"]
    assert elements("chain.optics-bypass1-msts") == ["mst-flashcam", "mst-structure"]
    assert elements("chain.optics-bypass1-ssts") == ["sst"]
    assert elements("chain.optics-bypass1") == ["lst"]
    assert elements("chain.curvature-high-zenith") == ["sites"]
    assert elements("propagation.extinction-analytic") == ["sites"]
    assert elements("stream.led-eventio") == ["sites"]
    assert elements("sources.night-sky") == ["sites"]
    assert elements("sources.flasher-dish") == ["calibration"]
    assert elements("sources.laser-beam") == ["calibration"]
    assert elements("performance.stages") == []
    assert stage("lst.imp.mirror-list") == "S1"
    assert stage("lst.shw.x") == "S5"
    assert stage("sst.dbg.x") == "debugging"
    assert stage("optics.lst-7.0.0") == "S2"
    assert stage("propagation.extinction-analytic") == "environment"
    assert stage("performance.stages") == "-"


def test_element_reports_overall_counts_and_provenance(tmp_path):
    run, coverage = _element_run(tmp_path)
    out = tmp_path / "out"
    written = collect_report.write_element_reports(run, out, coverage_path=coverage)
    assert out / "overall" / "README.md" in written
    overall = (out / "overall" / "README.md").read_text()
    # verdicts per element: PASS, FAIL, UNDERPOWERED, ERROR, BLOCKED, REC-only, other, total
    assert "| LST (large-sized telescope) | 2 | 1 | 1 | 1 | 0 | 0 | 0 | 5 |" in overall
    assert (
        "| MST structure (optics, North and South) | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 2 |"
        in overall
    )
    assert "| MST NectarCAM | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |" in overall
    # coverage matrix: LST-IMP-01 passes (S1), LST-OPT-01 does not (S2)
    assert "| LST (large-sized telescope) | 1/1 | 0/1 | 0/1 | 0/1 | 0/1 |" in overall
    assert "| `lst.opt.psf` | lst | S2 optics | FAIL |" in overall
    assert "| `lst.trg.turn-on` | lst |" in overall
    assert "`chain.optics-bypass1` |" not in overall.split("## Open issues")[1]
    # six equivalence gates in the run: expected false failures 6 x 0.05
    assert "6 equivalence gates x 0.05 = 0.3 expected false FAIL verdicts" in overall
    assert "obdeect: 0.11.1 (commit abc123)" in overall
    assert "revision master 7a57b358" in overall and "model version 8.0.0" in overall
    assert collect_report.SIGN_OFF in overall


def test_element_report_summary_gaps_and_variants(tmp_path):
    run, coverage = _element_run(tmp_path)
    null = _variant_run(
        tmp_path,
        "null",
        [
            {"id": "lst.imp.mirror-list", "status": "PASS", "metrics": []},
            {
                "id": "lst.opt.psf",
                "status": "PASS",
                "metrics": [_eq("d80_bias", 0.001, 0.002, 0.02, "PASS")],
            },
        ],
    )
    injection = _variant_run(
        tmp_path,
        "injection",
        [
            {
                "id": "lst.opt.psf",
                "status": "PASS",
                "gated_status": "FAIL",
                "sensitivity": "detected",
                "metrics": [],
            },
            {
                "id": "lst.imp.mirror-list",
                "status": "FAIL",
                "gated_status": "PASS",
                "sensitivity": "missed",
                "metrics": [],
            },
        ],
    )
    out = tmp_path / "out"
    collect_report.write_element_reports(
        run, out, coverage_path=coverage, null_run=null, injection_run=injection
    )
    lst = (out / "lst" / "README.md").read_text()
    mst = (out / "mst-structure" / "README.md").read_text()
    # summary row: test id, stage, reference class, gate, verdict
    assert (
        "| LST-OPT-01 | [lst.opt.psf](#lst-opt-psf) | S2 optics | sim_telarray | G-EQ | "
        "`d80_bias` 0.03 ± 0.002; `centroid_bias` 0.0001 ± 0.0001 | ±0.02; ±0.002 | FAIL | – |"
        in lst
    )
    assert (
        "| LST-CAM-01 | [lst.cam.single-pe](#lst-cam-single-pe) | S3 camera stimuli | sim_telarray | G-EQ | "
        "`pe_mean_bias` 0.001 ± 0.02 | ±0.01 | UNDERPOWERED | – |" in lst
    )
    # plan gaps: failed, errored and not implemented IDs; passing IDs are not listed
    assert "| LST-OPT-01 | S2 optics | FAIL | lst.opt.psf |" in lst
    assert "| LST-TRG-01 | S4 trigger | ERROR | lst.trg.turn-on |" in lst
    assert "| LST-SHW-01 | S5 showers | not implemented | – |" in lst
    assert "| LST-IMP-01 | S1 model import |" not in lst.split("## Coverage gaps")[1]
    # null and injection results of this element
    assert (
        "| `lst.imp.mirror-list` | PASS |" in lst and "| `lst.opt.psf` | PASS |" in lst
    )
    assert "| `lst.opt.psf` | PASS | FAIL | detected |" in lst
    assert "| `lst.imp.mirror-list` | FAIL | PASS | missed |" in lst
    # recorded-only check with its reason, REC-only verdict, figure copied with the case
    assert "`events_generated` = 12 (context)" in mst and "REC-only" in mst
    assert (out / "lst" / "lst.imp.mirror-list" / "fig.png").is_file()
    assert "(lst.imp.mirror-list/fig.png)" in lst
    # a case of another element is not shown here, but a multi-element case is shown in both
    assert (
        "chain.optics-bypass1-mstn" in (out / "mst-nectarcam" / "README.md").read_text()
    )
    assert "chain.optics-bypass1-mstn" not in lst
    assert collect_report.SIGN_OFF in lst


def test_element_report_without_variant_runs_says_so(tmp_path):
    run, coverage = _element_run(tmp_path)
    out = tmp_path / "out"
    collect_report.write_element_reports(run, out, coverage_path=coverage)
    lst = (out / "lst" / "README.md").read_text()
    assert "No null run given (`--null-run`)." in lst
    assert "No injection run given (`--injection-run`)." in lst


def test_extract_plan_coverage_reads_plan_rows(tmp_path):
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "extract_plan_coverage", SCRIPT.with_name("extract_plan_coverage.py")
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    coverage = LAYOUT["coverage"]
    plans = tmp_path / "plans"
    plans.mkdir()
    for filename in coverage["plan_files"]:
        (plans / filename).write_text("")
    (plans / "lst.md").write_text(
        "| Test | Text |\n| LST-IMP-01 | Mirror |\n| LST-OPT-01 | PSF |\n"
        "not a row LST-CAM-01\n"
    )
    (plans / "sites-atmosphere.md").write_text("| SITE-ATM-11 | ozone |\n")
    data = module.extract(plans, coverage)
    assert [row["id"] for row in data["elements"]["lst"]] == [
        "LST-IMP-01",
        "LST-OPT-01",
    ]
    assert data["elements"]["lst"][0]["stage"] == "S1"
    assert data["elements"]["sites"][0]["stage"] == "differential"
    committed = json.loads(
        (SCRIPT.parents[1] / "fixtures" / "plan-coverage.json").read_text()
    )
    assert "lst" in committed["elements"] and "sst" in committed["elements"]
