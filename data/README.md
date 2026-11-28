# Data

Measured losses, the effective conductivities identified from them, and
everything the finite-element identification needs to run again.

## Directory names

The case directories keep the identifiers used in the laboratory records, so
that any number here can be traced back to the run that produced it.

| Directory | Configuration | Peak flux density | Identification driver |
|---|---|---|---|
| `fem/T10_fullT_01` | ungapped core | 0.2 T | `Script_optim03all.m`, GNU Octave |
| `fem/T10_gap017` | two symmetrical 0.17 mm gaps | 0.2 T | `Script_optim03all.m`, GNU Octave |
| `fem/T10_gap047_02_corrected` | two symmetrical 0.47 mm gaps | 0.1 T | `run_sweep.sh` with `run_sweep.py`, Python and MPI |
| `fem/T10_gap047_01T_superseded` | the same, with the superseded 0.32 mm spacer geometry | 0.1 T | results only |
| `fem/T13_2026_02` | the Octave analysis script that the data matrices were transcribed from; it holds no model and will not run as archived, see its README | | |
| `fem/permeability_sensitivity` | the identification repeated with other core permeabilities and with the flux amplitude as the controlled quantity; the archived conductivities belong to the initial permeability of `HB` | as the cases | `run_sensitivity.py` (three-dimensional), `axisymmetric_model.py` (ungapped core) and `flux_measure.py`, Python; see its README |

The superseded case is kept for one check. The conductivity identified with
the earlier, incorrect spacer width has its minimum at 5 kHz at five of the
six temperatures and rises towards 20 kHz by 15.5 to 24.6 %, against 18.4 to
27.5 % for the corrected geometry, so the shape of the curve does not come
from the spacer-width error. None of its numbers is used anywhere else.

## Result files

Each case carries four matrices of 7 frequency rows by 6 temperature
columns. Rows are 50 Hz, 500 Hz, 1 kHz, 5 kHz, 10 kHz, 15 kHz and 20 kHz;
columns are 20, 40, 60, 80, 100 and 120 °C.

| File | Quantity | Unit |
|---|---|---|
| `res_step_Pc_IMN.txt` | measured core loss, the target of the identification | W |
| `res_step_ST.txt` | identified effective conductivity | S/m |
| `res_step_HT.txt` | converged magnetising field amplitude | A/m |
| `res_step_Pc.txt` | loss computed by the converged model | W |

A zero entry means the point is not recorded in that file, not that the
quantity is zero. `res_step_Pc.txt` agrees with `res_step_Pc_IMN.txt` to
within the 2 % convergence criterion wherever both are populated, so the
convergence of every recorded point can be checked without rerunning
anything; `analysis/verify_data.py` makes that check.

The ungapped case is the one hole in the archive. Its `res_step_*.txt` files
hold 17 of the 42 points: the 80 and 100 °C columns in full, and the first
three frequencies at 120 °C. They are the record of a resumed run, and its
`Script_optim03all.m` still carries the `for j = 4:size(Pc_IMN,2)` that
started it at the fourth temperature. The complete 42-point result for that
case survives in `fem/T13_2026_02/Script_analyse_02_26_01.m`, which is where
`analysis/core_data.py` takes it from, and the two agree exactly on the 17
points both contain.

The measured losses in `res_step_Pc_IMN.txt` are the primary data. Everything
else here is derived from them.

## Model files

| File | Content |
|---|---|
| `pierscien01.geo` | NETGEN constructive-solid-geometry description: the core as an annulus of inner radius 15.5 mm, outer radius 24.5 mm and height 10 mm, the spacer blocks of the gapped cases, the central magnetising conductor of 5 mm radius, and an air sphere of 1000 mm radius. Element size inside the core is capped at 0.50 mm. |
| `pierscien01.sif.src` | Elmer solver-input template. The driver substitutes frequency, field amplitude, conductivity and linear-solver tolerances **by line number**, so editing the template means updating those numbers in `Fun_Prepare_Sif.m` in the same directory, or in `write_sif()` of `run_sweep.py` for the 0.47 mm case. |
| `HB` | Measured apparent B(H) curve of the ungapped core, B in T against H in A/m, 23 points up to 1.05 T at 1500 A/m. The same curve is used for every temperature and every configuration. |
| `line000.dat` | Radial sampling line of the last converged run: 601 nodes at 0.1 mm spacing along the x axis at mid-height, midway between the two gaps, which lie on the y axis (90° from each). Column 4 (1-based) is x in metres and columns 16 to 21 hold the real and imaginary components of the flux density. |
| `do_mesh`, `do_elmer`, `do_elmer_clear` | Mesh, solve and clean drivers. `do_mesh` calls NETGEN in batch mode at the `fine` density and then `ElmerGrid`, and needs an X display. `run_sweep.sh` of the 0.47 mm case meshes without a display at the `moderate` density, the mesh of its archived results. |
| `Fun_*.m`, `Script_optim03all.m` | The Octave identification driver and its helpers. The helpers are copied into each case directory rather than shared, so a fix in one does not propagate to the others. |
| `run_sweep.sh`, `run_sweep.py`, `analyse_B.py` | The Python and MPI driver of the 0.47 mm case, which is resumable and memory-guarded. `sweep_log.txt` is the log of the run that produced the archived results. |

## The flux-normalisation convention

Understand this before reusing the tabulated conductivities anywhere else.

The identification controls neither the cross-section average of the flux
density nor the flux amplitude the instrument measures. It controls a flux
measure over a rectangular window around the core cross-section (wider than
the core, but missing 0.4 mm of its height): the magnitudes of the real and
imaginary parts of the complex flux density, each integrated over the window
and averaged over azimuth, combined in quadrature and divided by a fixed
reference area of 1 cm². That reference area is larger than the 0.90 cm²
geometric cross-section of the modelled ring, so driving the control quantity
to the target amplitude leaves the area average of |B| in the core above the
target, by a factor of 1.15 to 1.27 that depends on the field.

Where the field penetrates the core without shielding, the offset between
this measure and the flux the instrument measures is constant and rescales
the effective conductivity by a factor independent of frequency and
temperature, leaving the curvature, the local exponent and the shape of
σ_eff(f) alone. Where the field is shielded the offset depends on frequency:
for the 0.47 mm core at 20 °C the flux amplitude at 20 kHz is 12.7 % lower,
relative to this measure, than at 50 Hz (both on the element field). The tabulated conductivities
reproduce the measured losses when used with this convention, and only with
it. `docs/documentation.md` (sections 5.3 and 14) gives the arithmetic and
the effect on σ_eff.
