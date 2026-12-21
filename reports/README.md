# Validation reports by obdeect version

| obdeect build | Reports |
| --- | --- |
| `0.11.0` | [Full](0.11.0/full/README.md) |
| `0.10.2.dev54+ge0ee51fa8` | [Full](0.10.2.dev54+ge0ee51fa8/full/README.md) |

The development report is historical and is not a 0.11.0 release result. Collect a new
`reports/0.11.0/full` report after running the released version; preserve the recorded
verdicts, including failures and blocked cases.

## Figures and HTML reports

Only summaries and verdicts (text, JSON, JUnit XML) are kept in Git. The HTML reports and the
PNG figures (about 16 MB, 2 `report.html` and 178 `*.png` files) are removed from the working
tree; the image and HTML links in the `README.md` files of the runs are therefore dead here.
They stay in Git history (commit `bb4b3a6`) and are to be attached as release assets:

| Run | Files |
| --- | --- |
| `0.11.0/full` | `report.html` and 96 PNG files in the case folders |
| `0.10.2.dev54+ge0ee51fa8/full` | `report.html` and 82 PNG files in the case folders |

List and restore them with `git ls-tree -r bb4b3a6 --name-only reports | grep -E '\.(png|html)$'`
and `git checkout bb4b3a6 -- <path>`.
