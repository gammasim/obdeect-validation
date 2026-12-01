# Satellite laser validation

The synthetic case `sources.satellite-laser` exercises the initial satellite-to-G workflow with an
independent geometric reference. Run it with:

```sh
VALIDATION_ROOT="$PWD" obdeect-validate run --case cases/sources/satellite-laser.json \
  --environment environments/host.json --output results/satellite-laser --non-interactive
```

Its radial equatorial beam starts 400 km above a spherical Earth. One receiver is at geodetic
latitude 0°, longitude 0.05°, and ellipsoidal height 1000 m, with a 2 m telescope sphere. The
exponential scattering table in `fixtures/scattering_exponential.dat` is synthetic. This setup checks
that each G record lands on the local sphere, recovers to the incident ECEF beam axis, has the
expected two-leg vacuum arrival time, and reports the outgoing path length. It also compares
polarized and polarization-averaged molecular weights for identical photon draws against
`p = 3/(8π) [1 - (e·q)²]` and `p_R = 3/(16π) [1 + (k·q)²]`.

The reference reconstructs the scattering point by reversing the outgoing ray from the telescope
sphere to the incident beam axis. It does not use obdeect's `zem` to construct the point or expected
time. The receiver axes use north, west, up, matching the G frame. This is a geometry and phase
convention check, not an absolute brightness comparison.

## ATLID overpass status

No source ATLID product for 2024-10-09 profile 6829 is included in this validation checkout. The
reported 9.99 km point and the workshop plot are not enough to reconstruct satellite attitude,
profile geolocation, pulse normalization, atmosphere, and detector response. Therefore this suite
contains no fabricated ATLID fixture and does not claim station-level agreement. Add an ATLID adapter
only after a real product is available and its field names, units, epoch, height datum, attitude, and
multi-shot aggregation are documented. Keep the measured beam direction in that adapter; a fixed
3° off-nadir beam belongs in a separately named comparison case.

For a real overpass, preserve the input product version and source checksum with the fixture. Compare
WGS84 ECEF direction, ellipsoid footprint, station azimuth (east of north) and zenith, arrival times,
and polarized-to-averaged molecular weights. Treat the slide's polarization orientation as a
qualitative benchmark until the attitude and instrument-axis data establish it. Absolute station
brightness additionally needs calibrated pulse energy, atmosphere, and receiver response.
