# obdeect shower against CORSIKA

**Pilot unqualified.** 2 metrics are outside tolerance and 8 are inconclusive or unqualified.
The off-axis and energy matrix remains unrun.

Twelve paired 1 TeV gamma showers at 20° zenith, 300–600 nm, with one core
and 35 m collection spheres centred at 50, 100, and 150 m. Both paths use
the same atmospheric profile and LSTN-01 7.0.0 camera. Camera readout was
forced with night-sky background disabled. Results use 20,000 paired shower
bootstrap resamples, seed 20261130. Brackets give 95% percentile intervals.

| Core distance | Photon density | Camera signal | Camera width | Camera length | Centroid displacement | Arrival difference |
| --- | --- | --- | --- | --- | --- | --- |
| 50 m | +14.4% [+6.5, +23.8] | +14.0% [+5.6, +23.6] | +29.2% [+21.2, +36.8] | +12.7% [+5.6, +20.5] | +0.052 [+0.039, +0.066] ° | -0.225 [-0.734, +0.326] ns |
| 100 m | +23.5% [+15.8, +34.0] | +15.4% [+6.1, +26.7] | +8.2% [+1.2, +15.4] | -8.9% [-12.8, -5.1] | +0.055 [+0.033, +0.082] ° | +1.165 [+0.490, +1.843] ns |
| 150 m | +11.7% [+4.9, +18.6] | -10.0% [-15.3, -4.9] | +12.9% [+5.3, +19.5] | +0.8% [-3.4, +5.3] | +0.062 [+0.036, +0.094] ° | -4.233 [-4.812, -3.597] ns |

Density, signal, length and width are ratios of shower means minus one.
Centroid is the mean magnitude of the paired displacement. Arrival is the
mean paired candidate minus CORSIKA time at the telescope-centre plane.
The tolerances are 20% for density, signal, width and length, 0.05° for
centroid displacement and 2 ns for arrival time.

| Core distance | Density | Signal | Width | Length | Centroid | Arrival |
| --- | --- | --- | --- | --- | --- | --- |
| 50 m | inconclusive | inconclusive | outside tolerance | inconclusive | inconclusive | within tolerance |
| 100 m | inconclusive | inconclusive | within tolerance | within tolerance | inconclusive | within tolerance |
| 150 m | within tolerance | within tolerance | within tolerance | within tolerance | inconclusive | outside tolerance |

## Generation time

Three single-thread runs in the same container, 12 showers
per run. Times include process startup and stream writing.

| Stage | Median wall time | Median CPU time |
| --- | ---: | ---: |
| CORSIKA generation | 21.421 s | 17.818 s |
| CORSIKA EventIO import to ground-frame PST | 0.393 s | 0.219 s |
| obdeect shower generation to sky-frame PST | 4.215 s | 3.903 s |
| obdeect propagation to ground-frame PST | 1.567 s | 1.316 s |

CORSIKA plus import took 21.762 s median. Obdeect shower generation
took 4.215 s (5.16× faster) and generation
plus propagation took 5.794 s (3.76× faster).
The candidate is conditioned on the recorded CORSIKA first-interaction depths.
The timings exclude model preparation, camera tracing and the full pipeline.

CORSIKA and EventIO import produce ground-plane rows. Obdeect writes sky-frame rows; propagation produces ground-sphere rows. Outputs include different sampling weights and representations.
CORSIKA's EventIO file already contains propagation to the telescope.
The candidate ground stream uses sphere rows, and CORSIKA uses plane rows.
The benchmark is a workload comparison with matched primary events,
atmosphere, telescope centres and sampling radii.
The run used an arm64 Podman container with a one-CPU limit.

### Performance update, 1 December 2026

The shower sampler now reuses quantities within each energy band and uses
direct indexing for the angular-density table. The three optimized sky-frame
streams were byte-for-byte identical to the earlier streams for this pilot.
No sampling parameters or physics tolerances changed.

Five interleaved runs of each image, including container startup, gave median
shower times of 3.998 s before and 3.300 s after: a 17.5% reduction (1.21×).
The single-CPU arm64 runs used the same 12 events and configuration as above.
These are elapsed times, not an instrumented breakdown of CPU hotspots.
The baseline image ID was `a7a1ce615f19088b861019d66d1bb4b4791f519430c0a247657904840614d168`;
the optimized image ID was `d231785270e32b266b8010d6b2f8532da5333fd6d5868a2d74cbfc72e4f0156d`,
built from obdeect `3226080a6b1072587a2011c916470cf709e0509d` with these
sampler changes. The interleaved runner is at `/private/tmp/obdeect-interleaved-v2.py`;
it uses the benchmark configuration and image tags recorded in the timings.

In a separate three-run CORSIKA comparison after optimization, the median of
the paired CORSIKA-generation-plus-import times was 24.632 s, and the median
of shower-generation-plus-propagation times was 6.393 s: 3.85× faster for
this workload. Individual elapsed times varied substantially. These stages
still produce different ground representations, as described above; this is
not a full-pipeline comparison. The target of 10–20× has not been reached.

The shower stream contains 3,898,585 rows (155,956,637 bytes), of which
2,336,807 reach the collection spheres. Reducing the number of sampled rows
may improve speed further, but requires numerical convergence and independent
CORSIKA validation; the existing width and timing discrepancies remain.

**Bunch sizes were not matched.** The CORSIKA card does not set `CERSIZ`;
its IACT build uses a default maximum of 5 photons per bunch. In the first
optimized timing repetition, the imported CORSIKA ground stream has 4,078,099
rows, with mean weight 4.91 and median 4.93 photons per row. The obdeect
ground-sphere stream has 2,336,807 rows, mean weight 10.03 and median 0.061;
its 90th and 99th percentiles are 16.59 and 151.75 photons per row. These
are statistical importance weights, not a fixed bunch size. The different
ground representations and weight distributions mean that matching average
weight alone would not ensure equal statistical precision. The timing ratios
above do not establish equal-precision performance.

[Interleaved timings](timing-interleaved-2026-12-01.json) ·
[Optimized CORSIKA timings and input hashes](timing-2026-12-01.json)

[Bootstrap data](bootstrap-comparison.json) · [Timing data](timing.json)
