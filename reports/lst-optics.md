# LST optics: does obdeect reproduce sim_telarray?

**What is done.** Both tools ray-trace a point source through the same telescope model (simulation
models 8.0.0): source at 10 km, zenith 20 deg, 45 positions out to 2.75 deg from the axis (along x
and y), 5 independent random seeds. The same simtools analysis measures PSF size, effective area and
focal length for both.

**Result for LSTN-01**

| Quantity | Largest difference | Allowed | Agreement |
|---|---|---|---|
| PSF size (D80) | +1.6 % at 0.00 deg | ± 2 % | yes |
| Effective area | -0.33 % at 2.50 deg | ± 0.5 % | yes |
| Focal length (plate scale) | -0.064 % at 2.00 deg | ± 0.05 % | **no** |

The camera field of view ends at 2.16 deg from the axis.

**What the reviewers should discuss**

1. **Focal length differs between the tools.** obdeect is about 0.06 % shorter than sim_telarray
   everywhere up to 2.25 deg (about 2 arcsec at 1 deg off axis); beyond that the two agree. The
   difference is systematic, not noise. Cause unknown.
2. **PSF on axis is slightly larger in obdeect** (+1.6 %, within the limit), and the
   difference falls to zero by 1.25 deg. Cause unknown.
3. **Area at 2.5 deg:** obdeect drops by 1.2 m² relative to sim_telarray and recovers at 2.75 deg.
   This is outside the camera. Cause unknown.
4. **Neither tool matches the model focal length of 29.237 m within 0.1 %:** sim_telarray is
   +0.20 %, obdeect +0.15 %.
5. **Area across the field:** the design expectation is a change below 1 m²; it is 1.1 m² in
   sim_telarray and 2.0 m² in obdeect (the latter because of point 3).

## PSF size

![PSF D80 against field angle](figures/lstn-d80.png)

In all figures: upper panel, mean over the four directions at each field angle (bars: range over the
directions); lower panel, difference at every field position (bars: scatter between seeds) with the
allowed band in green.

## Effective optical area

![Effective area against field angle](figures/lstn-area.png)

## Effective focal length

![Effective focal length against field angle](figures/lstn-flen.png)

## The other LSTs and a source at infinity

Largest difference obdeect − sim_telarray over all field positions:

| Telescope | Source distance | PSF D80 (± 2 %) | Area (± 0.5 %) | Focal length (± 0.05 %) |
|---|---|---|---|---|
| LSTN-01 | 10 km | +1.6 % | -0.33 % | -0.064 % |
| LSTN-01 | infinity | -1.8 % | -0.26 % | -0.069 % |
| LSTN-02 | 10 km | +1.6 % | -0.33 % | -0.064 % |
| LSTN-02 | infinity | -1.8 % | -0.24 % | -0.070 % |
| LSTS-01 | 10 km | +1.5 % | -0.32 % | -0.064 % |
| LSTS-01 | infinity | -1.8 % | -0.25 % | -0.070 % |

## How much to trust this test

- **It reacts to differences:** when obdeect's measured area was reduced by 2 % and its PSF
  enlarged by 10 %, the test failed. This changed the numbers after the simulation, so it checks the
  comparison, not the simulation.
- **It has not been checked against itself:** the run of sim_telarray against sim_telarray gave
  exactly zero difference, so it says nothing about random scatter.
- Agreement does not show that either tool is right: both use the same model files.

## Look deeper

- Settings and limits: [cases/optics/scan-lst.json](../cases/optics/scan-lst.json)
- Analysis code:
  [optics_scan.py](../src/obdeect_validation/adapters/optics_scan.py)
- Full output of this run: `/lustre/fs24/group/cta/users/maierg/tmp/full14-release/gate/optics.scan-lstn-01-10km`
