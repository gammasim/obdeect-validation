#!/usr/bin/env python3
"""Write the review reports (reports/README.md, one directory per subject).

    python scripts/review_reports.py RUN [RUN ...] [--out reports] [--only NAME]

Each module scripts/review/<name>.py defines ``build(runs, out)``: it writes its pages below
``out`` and returns [(title, page path relative to out, one-sentence status)] for the index.
"""

import argparse
import importlib
import re
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from review.common import Runs, table, write_page

# order of the index
SUBJECTS = [
    "atmosphere",
    "lst",
    "mst_nectarcam",
    "mst_flashcam",
    "sst",
    "calibration",
    "software",
]

INDEX = """# obdeect validation against sim_telarray

Subject of the review: whether obdeect can replace sim_telarray for CTAO simulation models 8.0.0.

## Conventions

- **Reference** is sim_telarray (with LightEmission and CORSIKA inputs) unless a page names a model
  value or an analytic expectation.
- **Accepted range:** fixed before the run. A difference *agrees* if its 90 % confidence interval
  lies inside the range and the statistical error is below a quarter of the range. It *differs* if
  the interval lies entirely outside, or if the error is that small and the interval still crosses
  a limit (the central value can then be inside the range). Otherwise it is *inconclusive*.
- **Reference self-test:** sim_telarray compared with itself. **Sensitivity test:** a deliberate
  error is introduced in obdeect and the test has to detect it. A page states where either is
  missing or failed.
- Agreement does not show that either tool is correct: both read the same model files.
"""


# typed summary; the numbers behind each statement are on the linked pages
FINDINGS = """## Principal differences

- **LST effective focal length** of obdeect differs from sim_telarray
  ([LST optics](lst/optics.md)).
- **Single photo-electron charge** differs for LST, NectarCam and SST
  ([LST](lst/camera.md), [NectarCam](mst-nectarcam/camera.md), [SST](sst/camera.md)).
- **Shower images** are wider or longer in obdeect ([LST](lst/showers.md),
  [FlashCam](mst-flashcam/showers.md), [SST](sst/showers.md)).
- **SST camera geometry:** the obdeect export places the modules flat, sim_telarray inclines them
  ([SST optics and model import](sst/optics.md)).
- **Intensity resolution** differs for both MST cameras
  ([NectarCam](mst-nectarcam/camera.md), [FlashCam](mst-flashcam/camera.md)).
- **Night-sky light traced through the optics** gives a lower rate than the model value, and the
  simtools SST rate differs from testeff ([night sky](atmosphere/night-sky.md)).
- **Refraction** above 70 deg zenith: lateral shift outside its limit
  ([propagation](software/propagation.md)).
- **Both tools miss model or requirement values:** LST and MST focal length, MST PSF size
  ([LST](lst/optics.md), [NectarCam](mst-nectarcam/optics.md)).

## Limitations of the tests

- Many reference self-tests reuse the same seeds or repeat the nominal numbers and carry no
  information on statistical scatter.
- The sim_telarray self-comparison of the LST full chain at 60 deg zenith differs: the errors of the
  chain comparisons are probably too small ([chain](software/chain.md)).
- Many sensitivity tests change only the result numbers, not the simulation.
- Several telescopes share identical results (for example MSTN-01/02/03 ray tracing); they are not
  independent tests.
- Shower comparisons use the sim_telarray camera in both chains: they test the obdeect optics only.
"""

# column of the index table -> words of the module status lines
COLUMNS = {
    "Agree": r"agrees?",
    "Differ": r"differs?",
    "Inconclusive": r"inconclusive(?: \(statistics\))?",
    "No limit": r"(?:reported(?: without limit|, no limit)|without limit)",
    "Not run": r"(?:did not run(?: \(error\))?|not run(?: or not possible)?|not possible|no test)",
}


def index_table(rows):
    """One table per subject directory: outcome counts, or the module's sentence."""
    groups = {}
    for title, path, status in rows:
        counts = {
            column: sum(int(n) for n in re.findall(rf"\b(\d+) {words}", status))
            for column, words in COLUMNS.items()
        }
        groups.setdefault(path.split("/")[0], []).append(
            (f"[{title}]({path})", status, counts)
        )
    lines = []
    for name, group in groups.items():
        lines += [f"### {HEADINGS[name]}", ""]
        if name == "software":
            lines += table(
                ["Page", "Status"], [(link, status) for link, status, _ in group]
            )
        else:
            lines += table(
                ["Page", *COLUMNS],
                [(link, *(c[k] or "" for k in COLUMNS)) for link, _, c in group],
            )
        lines.append("")
    return lines


HEADINGS = {
    "atmosphere": "Atmosphere, night sky, site",
    "lst": "LST",
    "mst-nectarcam": "MST with NectarCam",
    "mst-flashcam": "MST with FlashCam",
    "sst": "SST",
    "calibration": "Calibration devices",
    "software": "Software and computing",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument(
        "--out", type=Path, default=Path(__file__).resolve().parents[1] / "reports"
    )
    parser.add_argument("--only", help="build one subject, without the index")
    args = parser.parse_args()
    runs, rows = Runs(args.runs), []
    for name in [args.only] if args.only else SUBJECTS:
        module = importlib.import_module(f"review.{name}")
        rows += module.build(runs, args.out)
    if args.only:
        return
    lines = [INDEX, FINDINGS, "## Pages", ""]
    lines += index_table(rows)
    lines += ["Runs: " + ", ".join(f"`{p}`" for p in runs.paths) + "."]
    write_page(args.out / "README.md", lines)


if __name__ == "__main__":
    main()
