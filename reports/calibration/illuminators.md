# Ground illuminators

Scope: the ILLN-01/02 and ILLS-01 to 04 light sources on the ground, at distances of up to about 1.1 km (2.3 km in the distance scan): geometry, flux, timing and camera images. LightEmission is the light-source package of sim_telarray.

## Summary

| Test | Reference | Result | Outcome | Test definition |
|---|---|---|---|---|
| Positions and beam directions (IL-01/09), limit 0.5 m | validation plan values | largest position difference 0.26 m | agrees | [cal.illuminator.geometry](../../cases/cal/illuminator-geometry.json) |
| Flux against distance: cone edge and uniformity (IL-02/08) | analytic | no photon outside the cone | agrees | [cal.illuminator.flux](../../cases/cal/illuminator-flux.json) |
| Arrival time distance / c (IL-05) | analytic | max. deviation 0 ns | agrees | [cal.illuminator.timing](../../cases/cal/illuminator-timing.json) |
| Pulse jitter 0.25 ns and 2 ns width (IL-06) | analytic | largest moment difference 0.033 % | agrees | [cal.illuminator.pulse](../../cases/cal/illuminator-pulse.json) |
| Photons and camera p.e. at three distances (IL-04), limit 1 % | LightEmission xyzls | largest p.e. difference 2.0 % | inconclusive (statistics) (2 of 2) | [sources.illuminator-illn-01](../../cases/sources/illuminator.json), [sources.illuminator-ills-01](../../cases/sources/illuminator.json) |
| Camera image through simtools (IL-03/04/07/10) | LightEmission chain | p.e. 0.15 %, centroid 0.0032°, D80 0.13 % | agrees (4), inconclusive (statistics) (1), **did not run (error)** (1) | [sources.simtools-illuminator-chain-north](../../cases/sources/simtools-illuminator-chain.json), [sources.simtools-illuminator-chain-illn-01](../../cases/sources/simtools-illuminator-chain-illn-01.json), [sources.simtools-illuminator-chain](../../cases/sources/simtools-illuminator-chain.json), [sources.simtools-illuminator-chain-ills-02](../../cases/sources/simtools-illuminator-chain.json), [sources.simtools-illuminator-chain-ills-03](../../cases/sources/simtools-illuminator-chain.json), [sources.simtools-illuminator-chain-ills-04](../../cases/sources/simtools-illuminator-chain.json) |
| Point source at finite distance, emission and camera | LightEmission xyzls | photons +0.6 ± 1.2 %, camera p.e. -1.0 ± 0.5 % | inconclusive (statistics) | [sources.point-source](../../cases/sources/emission-camera.json) |
| Source emission distributions and frames | analytic | smallest distribution p-value 0.009 | agrees | [sources.emission-profiles](../../cases/sources/emission-profiles.json) |
| Isotropic and plane-wave light, target sampling | analytic | largest statistical deviation 1.8 σ | agrees (2 of 2) | [sources.isotropic-to-plane](../../cases/sources/isotropic-to-plane.json), [sources.targets](../../cases/sources/targets.json) |

## Geometry

![Illuminator positions](figures/illuminator_positions.png)

Circles: illuminators; crosses: target telescopes; plus: array centre. Only ILLN-01, ILLN-02 and ILLS-01 positions are compared with a reference value.

## Flux and timing

![Flux against distance](figures/illuminator_flux.png)

Geometric flux only, no extinction. Error bars: 90 % interval from counting statistics; shaded: 1 %, for orientation. The test applies exact checks of the emission cone; the plan limit of 10⁻⁴ on the counted flux is not applied (largest counted difference 2e-05). Extinction over the horizontal light path (IL-02) is not tested.

## Comparison with LightEmission xyzls

Isotropic source, 300 nm, telescope pointed at the illuminator; distance halved, nominal and doubled. LST camera at both sites.

![Against xyzls](figures/illuminator_xyzls.png)

Differences obdeect − xyzls (time: against an exact bent-ray integral, not against xyzls). Error bars: 90 % interval. Several points are inconclusive: the statistical error exceeds a quarter of the limit.

## Camera images through simtools

Model 7.0.0, obdeect emission against LightEmission, both followed by sim_telarray optics and camera; 40 events.

![Image differences](figures/illuminator_chains.png)

Error bars: 90 % interval, often smaller than the symbols (ILLN-01 to MSTN-02: from the scatter of 8 instrument seeds). Shaded: accepted range.

Pixel-by-pixel reduced χ² (not judged): North ILLN-01 LSTN-01 36; South ILLS-01 LSTS-01 33; South ILLS-02 37; South ILLS-03 44.
Individual pixels differ far beyond statistics; total p.e., centroid and image size show no exceedance of their limits. The test code attributes this to different mirror-misalignment realisations of the two simulations and quotes a sim_telarray-against-itself check of similar size; that check is not part of this run.

Not completed: `sources.simtools-illuminator-chain-ills-04`. The comparison step found no telescope with p.e. in both samples. A known, unfixed sim_telarray LightEmission bug (limit for near-horizontal light) affects the ILLS-04 geometry; this run does not show that it causes the empty sample.

## Reliability of the tests

- For 16 of 16 tests no sensitivity test of the physics exists: either none is defined, or only the computed result was altered, which checks the comparison arithmetic and not the ability to see a simulation error.
- No test of this page has a sim_telarray self-comparison.

## Source files

Test definitions are linked in the summary table. Numbers and figures are read from the run directories `/lustre/fs24/group/cta/users/maierg/tmp/full15-release`, `/lustre/fs24/group/cta/users/maierg/tmp/full15-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-release`, `/lustre/fs24/group/cta/users/maierg/tmp/fix16-dev`, `/lustre/fs24/group/cta/users/maierg/tmp/fix17-release` (per test: `summary.json` with limits, `<identifier>/details.json` and work files). Page generator: `scripts/review/` and `scripts/review_reports.py`.
