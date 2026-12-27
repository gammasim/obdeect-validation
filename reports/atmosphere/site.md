# Site geometry

Scope: telescope positions, coordinate and azimuth conventions, and the site inputs of the CORSIKA simulation (OBS-North, OBS-South, model 8.0.0).

## Summary

| Test | Reference | Result | Outcome | Test definition |
|---|---|---|---|---|
| Telescope positions, model → CORSIKA input → obdeect (GEO-01) | model 8.0.0 layouts | max. difference 0 m; missing telescopes 0 | agrees | [site.geometry.telescope-positions](../../cases/site/geo-telescope-positions.json) |
| Array reference points (GEO-05), limit 10 m | layout document | North 2.52 m, South 0.02 m | agrees | [site.geometry.reference-points](../../cases/site/geo-reference-points.json) |
| Azimuth convention of the obdeect sources (GEO-02) | specified convention | violations: 0 | agrees | [sources.azimuth-convention](../../cases/sources/azimuth-convention.json) |
| Azimuth convention of CORSIKA input (GEO-02) | CORSIKA file | azimuth error 5.0e-06° | agrees | [sources.azimuth-convention-corsika](../../cases/sources/azimuth-convention-corsika.json) |
| North/South pointing: trigger area ratio (GEO-04), limit 1 % | sim_telarray | ratio of ratios − 1 = -0.11 ± 0.22 % | agrees | [site.geometry.azimuth-trigger-area](../../cases/site/geo-azimuth-trigger-area.json) |
| Geomagnetic field of the model (GEO-03) | World Magnetic Model | declination differences up to 0.12° | reported, no limit | [site.geometry.geomagnetic-field](../../cases/site/geo-geomagnetic-field.json) |

## Positions and conventions

- Positions are followed from the model to the simtools CORSIKA telescope list, the CORSIKA IACT output and the obdeect run header. Residual of the UTM to array-frame transformation (reported, no limit): up to 0.18 m (North), 0.39 m (South).
- The azimuth convention tests are consistency tests of obdeect with a stated convention and with CORSIKA; they involve no sim_telarray comparison.

## Pointing azimuth and geomagnetic field

![Pointing azimuth and field](figures/site_geometry.png)

Left: difference of the trigger fraction between the tools for the same showers, per pointing azimuth (90 % interval). The plan asks for 45° zenith; only 20° inputs exist. Right: the field is a CORSIKA input, not an obdeect quantity.

## Reliability of the tests

- For 6 of 6 tests no sensitivity test of the physics exists: either none is defined, or only the computed result was altered, which checks the comparison arithmetic and not the ability to see a simulation error.
- No test of this page has a sim_telarray self-comparison.

## Source files

Test definitions are linked in the summary table. Numbers and figures are read from the run directories `/lustre/fs24/group/cta/users/maierg/tmp/full14-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full14-dev` (per test: `summary.json` with limits, `<identifier>/details.json` and work files). Page generator: `scripts/review/` and `scripts/review_reports.py`.
