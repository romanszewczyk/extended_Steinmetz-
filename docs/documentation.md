# Documentation

`README.md` gives the overview and the rebuild recipe, `CHANGES.md` lists
the changes since version 1.0, and `data/README.md` describes the data files.
This is the reference: what each component contains, how the numbers were
produced, which conventions they carry, and what limits their reuse. Paths
are given relative to the repository root.

---

## 1. What was measured and computed

Core losses of one FINEMET-type nanocrystalline ribbon toroidal core were
measured in three states (no gap; two symmetrical 0.17 mm gaps; two
symmetrical 0.47 mm gaps) at 7 frequencies from 50 Hz to 20 kHz and 6
temperatures from 20 to 120 °C, giving 126 operating points. For each point
a finite-element model of the core was tuned until it reproduced the measured
loss; the tuned scalar is the effective conductivity σ_eff of the homogenised
core material.

Both the measured losses and the identified σ_eff are then described, at each
temperature separately, by four models: the classical Steinmetz power law, a
second-order polynomial in log-log coordinates, and two loss-separation
forms. In the archived identification σ_eff of the widest-gap core turns
out to be non-monotonic in frequency; section 14 shows how this depends on
the permeability given to the core and on the flux measure the
identification controls. Through the unshielded mapping P ∝ σ_eff f² B² no
loss-separation model can produce such a curve; the gapped cores leave that
limit at the top of the band (the ungapped core only slightly), so there the
models are compared on σ_eff directly. The power law fails empirically, and
the polynomial describes σ_eff to within 9.5 %.

## 2. Reproduction levels

| Level | What is re-run | Requirements | Time |
|---|---|---|---|
| A | All fits, statistics, tables and figures | Python 3 with numpy, scipy, matplotlib | about ten seconds |
| B | The finite-element identification of σ_eff(f,T) | Elmer with `ElmerSolver_mpi`, NETGEN, OpenMPI; GNU Octave for two of the three cases | hours to days |
| C | The identification with other core permeabilities or with the flux amplitude as the controlled quantity (section 14) | numpy and scipy for the axisymmetric model; Elmer, NETGEN and OpenMPI for the three-dimensional runs | about an hour for the axisymmetric model; up to several days for a three-dimensional column |

Level A is self-contained and deterministic. Level B regenerates the
`res_step_*.txt` matrices from the measured targets; because the
identification stops at 2 % tolerances, re-identified values may differ from
the archived ones by several per cent where the loss responds weakly to σ_eff
(section 14.2) without anything being wrong.

### Level A commands

From the repository root:

```bash
pip install -r requirements.txt
make            # everything below, then the self-check
```

or, step by step,

```bash
python3 analysis/run_analysis.py
python3 analysis/derived_quantities.py
python3 analysis/permeability_sensitivity.py
python3 analysis/make_figures.py
python3 analysis/verify_data.py
```

The scripts resolve their paths from their own location, so the working
directory does not matter.

## 3. Repository layout

```
.
├── README.md, CHANGES.md, LICENSE, CITATION.cff, Makefile, requirements.txt
├── analysis/
│   ├── paths.py                      where everything lives (section 4)
│   ├── core_data.py                  the identified data (section 6)
│   ├── loglog_fit.py                 regression library (section 7)
│   ├── loss_models.py                competing models (section 8)
│   ├── run_analysis.py               statistics driver (section 9)
│   ├── derived_quantities.py         derived quantities and checks (section 9.1)
│   ├── make_figures.py               figure builder (section 10)
│   ├── verify_data.py                the self-check (section 11)
│   └── permeability_sensitivity.py   permeability and flux-measure comparison (section 14)
├── data/
│   ├── README.md                     the data files, one by one
│   └── fem/                          the finite-element cases (section 5)
│       └── permeability_sensitivity/ identification with other
│                                     permeabilities and flux
│                                     measures (section 14)
├── docs/documentation.md             this file
├── figures/                          output of make_figures.py and
│                                     permeability_sensitivity.py
└── results/                          output of the analysis scripts
```

`make` writes every file in `results/` and `figures/`; `make distclean`
deletes them and `make` writes them again.

## 4. `analysis/paths.py`

Every path used by the pipeline is resolved from the position of that file,
so the scripts work from any working directory and the repository can be
cloned anywhere. `CASE` maps the three configuration keys used throughout the
code, `full`, `gap017` and `gap047`, onto the case directories under
`data/fem/`. Moving or renaming a directory means editing this one module and
nothing else.

## 5. The finite-element cases

Three production cases plus one superseded set:

| Directory | Configuration | Driver |
|---|---|---|
| `T10_fullT_01` | ungapped, B_max = 0.2 T | `Script_optim03all.m` (Octave) |
| `T10_gap017` | two 0.17 mm gaps, B_max = 0.2 T | `Script_optim03all.m` (Octave) |
| `T10_gap047_02_corrected` | two 0.47 mm gaps, B_max = 0.1 T | `run_sweep.sh` with `run_sweep.py` (Python and MPI) |
| `T10_gap047_01T_superseded` | the same, computed with 0.32 mm spacer blocks | results only, kept for one robustness check |

### 5.1 Files in a case

- `pierscien01.geo`: NETGEN CSG geometry. The core is an annulus of inner
  radius 15.5 mm, outer radius 24.5 mm and height 10 mm, so its geometric
  cross-section is 0.90 cm². The spacers of the gapped cases are
  `orthobrick` blocks on the ±y axis; in the corrected 0.47 mm geometry they
  span x from −0.235 to +0.235 mm, and in the 0.17 mm geometry from −0.085
  to +0.085 mm. The magnetising conductor is a cylinder of 5 mm radius on the
  axis. The air region is a sphere of 1000 mm radius. Element size is capped
  at 0.50 mm inside the core.
- `pierscien01.sif.src`: Elmer solver template. The driver substitutes the
  frequency (line 10), the field amplitude (line 11), the conductivity
  (line 83) and the linear-solver tolerances (lines 168 and 195) **by line
  number**, so editing the template means updating those numbers in
  `Fun_Prepare_Sif.m` in the same directory, or in `write_sif()` of
  `run_sweep.py` for the 0.47 mm case. `pierscien01.sif` is generated per run
  and removed by `do_elmer_clear`.
- `HB`: the measured apparent B(H) curve, B in T against H in A/m, 23 points
  up to 1.05 T at 1500 A/m. Recorded on the ungapped core, and the same curve
  is used for every temperature and every configuration.
- `do_mesh`, `do_elmer`, `do_elmer_clear`: mesh, solve and clean drivers.
  `do_mesh` calls NETGEN in batch mode at the `fine` density and then
  `ElmerGrid`; it needs an X display. `run_sweep.sh` of the 0.47 mm case
  meshes without a display at the `moderate` density, the mesh of its
  archived results.
- `res_step_HT.txt`, `res_step_ST.txt`, `res_step_Pc.txt`,
  `res_step_Pc_IMN.txt`: converged field amplitude (A/m), effective
  conductivity (S/m), computed loss (W) and measured target loss (W), each a
  7 by 6 matrix with frequency rows and temperature columns. A zero marks a
  point that the file does not record.
- `line000.dat`: the radial sampling line of the last converged run, 601
  nodes at 0.1 mm spacing along the x axis at mid-height, midway between the
  two gaps, which lie on the y axis (90° from each). Column 4 (1-based) is x
  in metres and columns 16 to 21 hold the real and imaginary parts of the
  flux density.

### 5.2 Solver configuration

Elmer 9.0, `MagnetoDynamics` / `WhitneyAVHarmonicSolver`, edge elements with
the Piola transform, BiCGStab(6) at a linear tolerance of 6·10⁻⁵. The core
material is given the measured B(H) curve (`HB`), from which the solver
evaluates a reluctivity at the local flux-density amplitude. The templates do
not set `Nonlinear System Max Iterations`, so the solver performs its default
single nonlinear iteration, and that iteration starts from zero field: the
reluctivity is evaluated at zero flux density, and the core carries the
initial slope of the curve, μ_r = 1.646·10⁴, at every operating point. Every
archived σ_eff belongs to that permeability. The amplitude permeability of
the same curve at the measured flux density is 6.0·10⁴ at 0.2 T and 4.5·10⁴
at 0.1 T; section 14 reports the identification repeated with the curve
iterated at the local flux density and with those constant values.

**There is no hysteresis in the model.** The whole measured loss, hysteretic
and excess components included, is therefore mapped onto Joule dissipation
and absorbed into σ_eff. At 50 Hz that makes σ_eff close to a restatement of
the hysteresis loss rather than a conductivity.

The excitation is a uniform current density in the central conductor, set to
give the field amplitude H at the mean radius of 20 mm. Inside the core this
matches a distributed toroidal winding; outside it does not, and the
difference acts on the fringing region near the gaps. Since σ_eff is tuned to
match the measured loss, that difference is absorbed into σ_eff.

Mesh of the corrected 0.47 mm case: 267 036 nodes, 1 564 209 tetrahedra,
141 224 boundary elements. The 20 kHz, 120 °C point recomputed on a finer
mesh (461 000 nodes, 2.7·10⁶ elements) changes σ_eff by 0.15 % and H by
0.32 %.

### 5.3 The flux normalisation, and why it matters for reuse

This is the one convention that has to be understood before the tabulated
conductivities are reused.

The identification controls neither the cross-section average of |B| nor
the flux amplitude that the instrument measures. It controls

    B_ctrl = (1/A0) * hypot(< integral over W of |Re B| dA >,
                            < integral over W of |Im B| dA >),   A0 = 1 cm²

where Re B and Im B are the real and imaginary parts of the complex
flux-density vector and |.| their magnitudes, W is the rectangular window
described in section 5.4, and < > is the mean over its 1440 azimuthal angles.
This is what `Fun_calc_rot.m` and `Fun_test_point.m` compute, and what
`analyse_B.py` replicates for the Python driver. Where the phase of B is the
same over the whole window, B_ctrl equals the window integral of the
amplitude |B| divided by A0.

The window is wider than the core, which spans r from 15.5 to 24.5 mm, but
misses 0.25 mm of its height at the bottom and 0.15 mm at the top. With A0 = 1 cm²
against the geometric cross-section of 0.90 cm², driving B_ctrl to B_max
leaves the area average of |B| in the core above B_max, by a factor that
depends on the field: 1.17 on the stored three-dimensional field of one point
of the 0.47 mm case (B_ctrl = 0.100001 T, mean |B| 0.1165 T over the core
within the window; the 0.110 T given before is the mean over the whole
window, air included), and
1.15 at 50 Hz and 1.26 at 20 kHz with the archived permeability, 1.20 and 1.27
with the iterated one, in the axisymmetric model of the ungapped core at 20 °C
(`axisymmetric_model.py meanflux`, `results/axisymmetric_mean_flux.csv`).

The instrument measures the peak flux linked by its secondary
winding and divides it by a cross-section, B = |Φ|/A (the Remacomp
was configured with the effective cross-section, 0.72 cm², which IEC
60404-6 prescribes for wound cores). Where the phase of B is uniform over the section, B_ctrl and
|Φ|/A differ by a constant factor, and a constant factor rescales σ_eff by a
factor that does not depend on frequency or temperature, because σ_eff ∝ P/B²
in the unshielded limit; it shifts the constant a₀ of the fits and leaves
a₂, a₁, n_eff and Δa₂ unchanged. Where the field is shielded the phase varies
across the section, |Φ| falls relative to B_ctrl, and the factor depends on
frequency. Section 14 gives its size for the 0.47 mm core and its effect on
σ_eff. The tabulated σ_eff values reproduce the measured losses when used
with the convention of B_ctrl, and only with it.

### 5.4 Running a case

```bash
cd data/fem/<case>
./do_mesh                        # NETGEN plus ElmerGrid, needs an X display
./do_elmer                       # one solve
./do_elmer_clear                 # remove generated artefacts
octave --eval "Script_optim03all"   # full sweep, ungapped and 0.17 mm cases
```

For the 0.47 mm case, from inside `T10_gap047_02_corrected`:

```bash
screen -S gap047
./run_sweep.sh
```

The sweep is resumable: interrupt it and re-run, and the points already in
`res_step_*.txt` are skipped. `SWEEP_NP` sets the MPI rank count (default
16), `NETGEN_PY` points at a Python interpreter that has the `netgen` module,
and `SWEEP_MIN_RUN_GB` and `SWEEP_MIN_START_GB` drive a memory watchdog that
exists because an earlier attempt on a finer mesh exhausted the machine. The
mesh is NETGEN `moderate`, not `fine`, and that choice is validated at the
reference point; see the case README.

The identification iterates on the pair (H, σ) until the control flux
density is within 2 % of B_max and the computed Joule loss within 2 % of the
measured loss. The Octave driver spends four solves per pass: three trial
amplitudes, inverse-interpolated onto B_max, then one solve with the
conductivity rescaled by the loss ratio. `run_sweep.py` instead updates both
in one proportional step per solve, which is why the archived 0.47 mm sweep
converged 17 of its 42 points on the first solve, 24 on the second and one on
the third. No point in any case failed to converge.

The window over which the control flux density is integrated is a 99 by 97
rectangle, r from 15.05 to 24.85 mm and z from −4.75 to +4.85 mm at 0.1 mm
step, rotated to 1440 azimuthal angles in 0.25° steps. Section 5.3 explains
why its area matters.

## 6. `analysis/core_data.py`

Frequencies, temperatures, the three loss matrices, the three conductivity
matrices, and the core geometry.

Provenance is in the module docstring. Everything except `S_gap047` comes
from `data/fem/T13_2026_02/Script_analyse_02_26_01.m`; `S_gap047` comes from
`data/fem/T10_gap047_02_corrected/res_step_ST.txt`, the complete 42-point
sweep of 2026-07-11 with the corrected spacer geometry.

**These matrices are a hand transcription, not a live link.** Re-running any
finite-element case means editing this file and regenerating everything
downstream. `verify_data.py` compares the two and fails if they have drifted.

`GEOM` carries the dimensions, the geometric and effective cross-sections,
the fill factor, the reference area A0 of the flux normalisation, the mean
radius at which the field amplitude is defined, and the derived layer count
(327).

## 7. `analysis/loglog_fit.py`

Ordinary least squares of ln y on a polynomial in ln f, which is the maximum
likelihood estimator when the relative error of y is constant.

`loglog_polyfit(x, y, degree)` returns coefficients, standard errors, 95 %
confidence intervals from Student's t with n−k degrees of freedom, the
coefficient covariance, R², the residual sum of squares, the hat-matrix
diagonal (leverage), the relative residuals in percent, and AIC together with
AICc.

AICc uses K = k + 1, counting the residual variance as an estimated
parameter, as Burnham and Anderson require for least squares. At n = 7 the
small-sample correction adds 8.0 to a two-parameter model and 20.0 to a
three-parameter one, so every ΔAICc is 12.0 below the corresponding ΔAIC.
No other detail of the statistics changes the model selection as much: with
the uncorrected AIC the extended model appears to win almost everywhere, and
with AICc it wins decisively only where the data support the extra
parameter.

`a2_difference_test(row1, row2)` runs a two-sided t test on the difference of
two curvature coefficients with Welch degrees of freedom; `run_analysis.py`
uses it instead of judging whether confidence intervals overlap.

## 8. `analysis/loss_models.py`

The competing physical descriptions, fitted on the same objective as the
log-log models so that AICc values are comparable.

Loss models: `k_h f + k_e f²` and `k_h f + k_x f^1.5 + k_e f²`.
Conductivity models: their images under P ∝ σ f² B², that is `c_h/f + c_e`
and `c_h/f + c_x f^−0.5 + c_e`.

All coefficients are constrained to be non-negative, which is what makes the
structural argument work: with non-negative coefficients both conductivity
forms are strictly decreasing in frequency and approach a positive constant,
so neither can produce a minimum followed by a rise.

Fitting minimises the sum of squared residuals of ln y, seeded from a
non-negative least-squares solution in linear space and from a
relative-error-weighted variant, then refined by
`scipy.optimize.least_squares` over log-parameters.

## 9. `analysis/run_analysis.py`

The single driver behind every derived number. It prints its report to the
console and writes the same text to `results/analysis_report.txt`:

1. Classical and extended fits of both quantities for all 18 datasets each,
   with b, R², a₂ ± CI, a₁, a₀, p(a₂), ΔAIC, ΔAICc and the 50 Hz leverage.
2. How the small-sample correction changes model selection, plus a Holm
   correction over the 36 simultaneous tests.
3. The practical size of the curvature, as the change of n_eff across the
   band.
4. The consistency relation with the unshielded limit and the curvature
   excess Δa₂.
5. The competing models, as AICc differences and pooled residuals.
6. Non-monotonicity of σ_eff read from the identified values.
7. Leverage of the 50 Hz point and every fit repeated without it.
8. The classical fit restricted to 50 Hz to 10 kHz.
9. Differences of a₂ between configurations, and its trend with temperature.
10. The change of the losses between 20 and 120 °C.
11. Local exponents at the band edges and the stationary point of σ_eff.
12. The 0.47 mm minimum against the superseded 0.32 mm geometry.
13. Radial flux profiles.
14. The uncertainty budget.
15. Penetration depth against the observed surface layer.

Outputs into `results/`:

| File | Content |
|---|---|
| `fit_coefficients.csv` | every coefficient of both log-log fits with its standard error, confidence interval, leverage and residual statistics |
| `model_comparison.csv` | pooled relative residuals and AICc differences of the four descriptions, per quantity and configuration |
| `curvature_excess.csv` | a₂ of P, a₂ of σ_eff and their difference with its 95 % half-width, per configuration and temperature |
| `sigma_minimum.csv` | where σ_eff(f) turns and how far it rises again |
| `fit_results.json` | the fits machine readable, plus Δa₂, the σ_eff rises and the uncertainty budget |
| `analysis_report.txt` | the full console report |

### 9.1 `analysis/derived_quantities.py`

Quantities derived from the data and checks on the loss matrices, written
to `results/derived_quantities_report.txt` and one CSV each: the measured losses per
unit volume of magnetic material (`losses_per_volume.csv`), the change of the
loss between neighbouring temperatures (`temperature_steps.csv`), the lower
bound on a₂ for a loss made of hysteresis, excess and classical eddy-current
terms compared with the fitted a₂ (`exponent_mixture_bound.csv`), the
effective permeability that the reluctance of the two gaps alone gives
(`gap_permeability.csv`), repeated entries in the loss matrices
(`repeated_entries.csv`), the penetration depth with the permeability the
solver used (`penetration_depth.csv`), an upper bound of the classical
eddy-current share of the 50 Hz loss (`eddy_share_bound_50Hz.csv`) and the
exponents of the losses between neighbouring frequencies
(`secant_exponents.csv`).

## 10. `analysis/make_figures.py`

Six figures as paired vector PDF and 500 dpi PNG:

| Figure | Content |
|---|---|
| `power_loss` | measured losses and the extended fits |
| `power_loss_per_volume` | the same per unit volume of magnetic material |
| `effective_conductivity` | identified effective conductivity and the extended fits |
| `local_exponent` | local exponent n_eff(f) of both quantities: the fits (lines and bands) and the measured exponents between neighbouring frequencies (symbols) |
| `curvature_excess` | a₂ of σ_eff and its excess Δa₂ over a₂ of P |
| `flux_profile` | radial flux profile at 20 kHz and 120 °C |

The three figures of section 14 are written by `permeability_sensitivity.py`
with the same style. Everything in `figures/` is written by these scripts;
nothing is copied in from elsewhere, and each panel names its configuration
and its flux density, so every figure can be read on its own. The PDF files
carry no creation date, so a rebuild with the same software versions
reproduces them byte for byte.

Colour system: temperature is an ordered quantity and gets a single-hue blue
ramp; the configuration is an identity and gets a fixed colour slot plus its
own marker shape, so colour never carries identity alone and the panels
survive greyscale printing. Multi-panel figures are 90 mm wide with the
panels stacked vertically.

Two details of the figures:

- `curvature_excess` draws no error bars on Δa₂. The two coefficients
  entering the difference come from the same measured losses and are strongly
  correlated, so combining their standard errors in quadrature would overstate
  the uncertainty. The spread of each curve across temperature, below 0.006,
  is the more realistic scale.
- `flux_profile` draws only the nodes inside the core, from r = 15.5 to
  24.45 mm. The SaveLine output holds the field of the core body,
  averaged between its elements by the VTU export (section 14.2), which is written
  as a near-zero placeholder in the surrounding air.
  Plotting the full window makes the field look as though it collapses at the
  core surface.

## 11. `analysis/verify_data.py`

`core_data.py` is a hand transcription, and every figure and statistic
descends from it, so the repository needs a way to tell whether the two
halves have drifted apart. This script makes that check, in eleven sections,
each printing PASS, FAIL or NOTE:

1. The grids are strictly increasing and every matrix is 7 by 6, positive and
   complete.
2. `core_data.py` matches the `res_step_*.txt` files it was transcribed from
   wherever those files are populated, and the superseded case was identified
   against the same targets.
3. Every recorded point reproduces the measured loss within its 2 %
   tolerance; for the 0.47 mm case `sweep_log.txt` also shows the flux
   measure within 2 % of B_max. The Octave cases did not archive the flux.
4. The geometry constants in `GEOM` follow from OD, ID and height, and the
   spacer widths in `pierscien01.geo` match the nominal gaps.
5. The B(H) curve is strictly increasing, identical across the three cases,
   and covers both measurement amplitudes.
6. The flux profiles are uniformly sampled, positive, largest at the inner
   edge; inside the core (r from 16 to 24 mm) the ungapped profile agrees
   with the axisymmetric model of the same core at the archived permeability
   to within 1 %, and the peak-to-trough contrast grows with the gap. The
   ratio of the edge values is fixed by the boundary condition and is not
   tested; the interior lies up to 12 % below the 1/r profile through the
   inner edge, so even the ungapped core is partly shielded at 20 kHz.
7. b_σ exceeds b_P − 2 by an amount that grows with the gap, which is the sign
   and the ordering shielding demands; σ_eff at 120 °C is below its 20 °C
   value at every frequency; the loss grows with frequency everywhere; and
   the penetration depth at 20 kHz is below half the radial build.
8. The minimum of σ_eff of the 0.47 mm core sits at 5 kHz at every
   temperature; the rise to 20 kHz is 0.7 to 1.3 times the expanded
   uncertainty of a ratio of two values computed with the loss sensitivity of
   section 14; the re-identification with 1 % criteria keeps the minimum and
   gives a rise above that uncertainty; the superseded geometry reproduces the
   same shape; and the turn-up of the 0.17 mm core lies inside the
   uncertainty of its ratio.
9. Every file the pipeline reads is present.
10. The runs of section 14 use the losses and flux amplitudes of
    `core_data.py`, every recorded point converged within 1 % in B and P,
    B_ctrl (on the element field) and the loss of the flux check at the
    archived σ_eff lie within 2 % of their targets, and the axisymmetric model at the archived permeability
    reproduces the archived σ_eff of the ungapped core within 1 %. The sampling of
    the flux density: the same loss and a larger B_ctrl on the element field,
    the archived B_ctrl with the VTU export on.
11. The numbers of the revised article that the sections above do not cover.

```bash
python3 analysis/verify_data.py    # exits 1 if any check fails
```

A NOTE is a property of the archive rather than an error. Sections 1 to 9
give ten, and they are the caveats of the dataset: the ungapped case records
only 17 of its 42 points; for the ungapped and 0.17 mm cases only the loss
half of the convergence criterion is archived; the ungapped flux profile at
20 kHz and 120 °C is partly shielded; in each configuration a few steps in
temperature run the wrong way at the level of the measurement scatter; the
ungapped core falls monotonically and the 0.17 mm core turns up by less than
the uncertainty resolves; the superseded geometry puts its minimum at 10 kHz
at 120 °C rather than 5 kHz; and the Octave provenance script calls a
function that is not archived with it. Section 10 adds one NOTE for every
run of section 14 that covers only part of the 42 operating points.

## 12. Provenance chain

```
measurement (Remacomp C-1200, IEC 60404-6)
  -> res_step_Pc_IMN.txt
  -> FEM identification (Octave or Python drivers)
  -> res_step_ST.txt, res_step_HT.txt
  -> analysis/core_data.py            hand transcription
  -> run_analysis.py, derived_quantities.py  ->  results/
  -> make_figures.py                         ->  figures/

data/fem/permeability_sensitivity/results/   repeated identification
  -> permeability_sensitivity.py             ->  results/, figures/
```

## 13. Known limits

- The measured losses are the primary data. Everything else is derived.
- σ_eff carries the flux-normalisation convention of section 5.3, which
  shapes its frequency dependence where the field is shielded (section 14),
  and absorbs every loss mechanism, hysteresis included. Combining these
  maps with a separate hysteresis model in a finite-element simulation
  double-counts.
- The three configurations were not all measured at the same flux density,
  and the amplitude dependence of the coefficients is not characterised.
- The ungapped case is archived incompletely: `res_step_*.txt` holds 17 of
  42 points, the record of a run resumed at the fourth temperature, and the
  rest survive only in the Octave analysis script.
- The Octave provenance script `Script_analyse_02_26_01.m` calls
  `loglog_lin_ident()`, which is not archived with it, so its fitting section
  will not run. Its data blocks are what `core_data.py` was transcribed from.
- Several experimental details a reader may want are recorded nowhere here:
  the number of turns and their distribution, the current source range, the
  loss resolution of the instrument, the stability of the thermal chamber,
  the excitation distortion, whether the anneal was field-free, and the core
  mass.
- The environment used for the archived runs: Elmer 9.0 (revision b5cfe83ca,
  built 2026-05-14), NETGEN 6.2.2606, ElmerGrid from the same Elmer build,
  Python 3.12 with numpy, scipy and matplotlib, GNU Octave for the two
  Octave-driven cases. Octave is not installed on the machine that produced
  the corrected 0.47 mm sweep, which is why that case was reimplemented in
  Python.

## 14. Sensitivity to the core permeability and to the flux measure

The archived σ_eff belongs to the initial permeability of `HB`,
μ_r = 1.646·10⁴ (section 5.2). Because the shielding of the homogenised core
depends on the product of permeability and conductivity, the identification
was repeated with other permeabilities. `data/fem/permeability_sensitivity/`
holds the drivers, the results and a README with the models, their checks
and the run commands.

Models:

- `nl`: every element takes the secant permeability B/(μ₀H) of `HB` at its
  local flux-density amplitude, iterated to a fixed point (relaxation 0.35,
  tolerance 2·10⁻⁴). This is the model a harmonic solver with an effective
  reluctivity represents when its nonlinear iteration is allowed to converge.
- `mu60k`, `mu45k`: constant μ_r = 6.0·10⁴ or 4.5·10⁴, the secant
  permeability at 0.2 T and 0.1 T. Where the field is pushed to the surfaces
  |B| rises well above B_max and the secant permeability falls, so these runs
  are upper bounds.
- `lin`: the archived permeability.

The ungapped core is rotationally symmetric, and `axisymmetric_model.py`
solves it exactly as a two-dimensional problem; at the archived permeability
it reproduces the archived σ_eff of all 42 points within +0.32 % to +0.68 %.
The gapped cores need the three-dimensional model, at half an hour to about
7 hours per point in mode `nl`; they were recomputed at all six temperatures,
20 and 120 °C first and 40 to 100 °C later on two computers (README of
`data/fem/permeability_sensitivity/`).

Findings with the iterated permeability (mode `nl`):

| Core | σ_eff against the archived value | Shape of σ_eff(f) | Δa₂ (archived) |
|---|---|---|---|
| ungapped, 42 points | ×1.009 to ×1.039 at 50 Hz, ×1.64 to ×2.35 at 20 kHz | decreasing at every temperature | 0.026 to 0.033 (0.001 to 0.005) |
| 0.47 mm, 42 points | ×0.97 to ×1.30 at 50 Hz (below 1 only at 100 °C), ×2.72 to ×2.79 at 5 kHz, ×1.64 to ×1.77 at 20 kHz | largest at 5 kHz among the points from 1 to 20 kHz at every temperature, 7.6, 15.0, 27.0, 36.9, 41.2 and 57.4 % above 1 kHz from 20 to 120 °C; fall of 20.5 to 28.5 % from 5 to 20 kHz; −1.6 to +2.2 % from 15 to 20 kHz (archived: minimum at 5 kHz, rise of 18 to 28 %) | 0.036 to 0.054 (0.057 to 0.062) |
| 0.17 mm, 42 points | ×1.02 to ×1.07 at 50 Hz, ×2.04 to ×2.11 at 5 kHz, ×2.05 to ×2.19 at 20 kHz (includes the change from the archived `fine` to the `moderate` mesh) | decreasing up to 15 or 20 kHz at every temperature; −6.4 to +7.8 % from 15 to 20 kHz | 0.025 to 0.031 (0.018 to 0.023) |

Over the six temperatures Δa₂ is thus 0.026 to 0.033, 0.025 to 0.031 and
0.036 to 0.054 for the ungapped core and the 0.17 mm and 0.47 mm gaps. The
difference between the ungapped and the 0.17 mm core, −0.003 to +0.006
against 0.015 to 0.018 archived, is comparable to the range of 0.002 to
0.005 by which the mesh errors of these runs would shift Δa₂, so with this
permeability Δa₂ no longer separates those two cores clearly, while the
curvature excess of the widest gaps stays above that of the ungapped core at
every temperature, although its 95 % intervals contain zero. `results/sigma_eff_iterated.csv` lists σ_eff and H of
these runs at all 126 points.

With the iterated permeability the ungapped core is shielded at the top of
the band: at 20 kHz |B|/B_max falls to 0.45 inside the cross-section at
120 °C and to 0.11 at 20 °C, and b_σ − (b_P − 2) is 0.08 to 0.18 instead of
at most 0.02. The minimum of the 0.47 mm core at 5 kHz (the largest value
from 1 to 20 kHz with the iterated permeability at every temperature), its
rise towards
20 kHz and the clear separation of the ungapped from the 0.17 mm core by Δa₂
are therefore properties of the identification with the initial permeability.
Both identifications reproduce the measured losses, so the losses alone do
not decide between them; the magnetising field H they need does differ, most
for the ungapped core (at 50 Hz and 20 °C, 11.1 A/m with the initial
permeability and 3.9 A/m with the iterated one), and a measured H_m would
test it.

Numerical checks of the three-dimensional `nl` runs:

- the moderate mesh overstates the loss where the field is shielded; reducing
  the maximum element size in the core from 0.5 to 0.3 mm raises σ_eff of the
  0.47 mm core at 20 °C by 1.0 % at 50 Hz, 1.5 % at 500 Hz, 1.9 % at 1 kHz,
  4.3 % at 5 kHz, 5.7 % at 10 kHz, 7.1 % at 15 kHz and 7.6 % at 20 kHz; on
  that mesh the 5 kHz value lies 10.0 % above the 1 kHz value (7.6 % on the
  moderate mesh), the fall from 5 to 20 kHz is 26 % and Δa₂ is 0.039 (0.036);
  extrapolated from the two meshes these become 11 to 14 %, 23 to 25 % and
  0.040 to 0.042;
- with the linear-solver tolerances of the archived runs the nonlinear
  iteration can stop early. The 15 kHz point of the 0.47 mm core was
  therefore computed with tolerances ten times smaller, and the 120 °C runs
  bound them by 2·10⁻³. Repeating the 10 kHz and 20 kHz points at 20 °C
  with that bound changed σ_eff by −0.7 % and 0.0 % and H by −1.2 % and
  −6.8 %;
- the three-dimensional check of the axisymmetric `nl` model, at 20 kHz and
  20 °C, agrees within 0.03 % in B and 0.6 % in P with the nonlinear
  iteration converged in 13 iterations; a first run that stopped after 60
  iterations at a relative change of 7.4·10⁻³ gave 0.8 %.

The identification drives B_ctrl (section 5.3), not the flux amplitude that
the instrument measures. One solve of the 0.47 mm case at each archived
(H, σ_eff) (`flux_measure.py check`) gives the ratio c of |Φ|/(1 cm²), taken
over the whole core cross-section, to B_ctrl: at 20 °C 1.030 at 50 Hz, 0.962
at 5 kHz and 0.899 at 20 kHz, and at 120 °C 0.901 at 20 kHz. The
identification was repeated at the archived permeability with B = |Φ|/(C ·
1 cm²) driven to B_max (`flux_measure.py identify`, and `flux_measure.py axi`
for the ungapped core), for two normalisations: variant a, C = c(50 Hz),
keeps the archived convention at low frequency and removes only its frequency
dependence; variant b, C = 0.72, takes B_max as the flux divided by the
effective cross-section 0.72 cm². The measurement used
0.72 cm², so variant b corresponds to it.

| Core | Variant | σ_eff against the archived value | Shape of σ_eff(f) | Δa₂ |
|---|---|---|---|---|
| ungapped, 42 points | a | ×1.000 to ×1.019 (against the axisymmetric identification with B_ctrl) | decreasing at every temperature | 0.001 to 0.006 |
| ungapped, 42 points | b | ×2.06 to ×2.09 at 50 Hz, ×2.34 to ×3.46 at 20 kHz (same reference) | decreasing at every temperature | 0.006 to 0.027 |
| 0.47 mm, 20 °C | a | ×0.65 to ×0.99 | minimum at 15 kHz, rise of 14.3 % from there to 20 kHz; −1.3 % from 5 to 20 kHz | 0.042 |
| 0.47 mm, 20 °C | b | ×2.05 to ×2.75 | minimum at 15 kHz, rise of 12.3 % from there to 20 kHz; +3.6 % from 5 to 20 kHz | 0.061 |

In both variants σ_eff of the 0.47 mm core keeps an interior minimum and
rises towards 20 kHz, but the minimum moves from 5 to 15 kHz and the rise
falls from 18.4 % to 12 to 14 %, which the uncertainty of the ratio, about 21 %,
does not resolve. At 20 °C Δa₂ of the 0.47 mm core remains
larger than that of the ungapped core (0.042 against 0.006 in variant a,
0.061 against 0.027 in variant b). The position of the minimum therefore
depends on the flux measure as well as on the permeability. The iterated
permeability combined with the flux amplitude of variant b, with the B(H)
curve of the homogenised ring scaled by the fill factor (B → 0.8 B + 0.2 μ₀H),
is consistent with both the magnetisation curve and the instrument. It was
computed for the ungapped core (`flux_measure.py axinl`, all 42 points,
`results/axisymmetric_nlfluxb.json`) and, with the three-dimensional model at
20 and 120 °C, for the 0.47 mm core (`flux_measure.py identify --mode nl --fill 0.8`,
`results/gap047_nlfluxb.json`). For the ungapped core σ_eff is
2.11 to 3.69 times the archived value and decreases at every temperature,
b_σ − (b_P − 2) is 0.088 to 0.097, and Δa₂ is 0.0015 to 0.0105 with 95 %
intervals of ±0.0022 to ±0.0074, which contain zero at 20, 40 and 60 °C: the core
is shielded although its Δa₂ is small. B_max/(μ₀H) is 3.7·10⁴ to 5.3·10⁴ at
50 Hz and 0.9·10⁴ to 1.7·10⁴ at 20 kHz. In this model P/f depends on H only,
so points with equal P/f have equal H (`verify_data.py`, section 11).
For the 0.47 mm core at 20 °C σ_eff is 2.81 to 4.95 times the archived value and
1.69 to 2.65 times the value of the iterated permeability with B_ctrl, and it
decreases monotonically from 50 Hz to 20 kHz: by 21.9 % from 1 to 5 kHz and
by 32.8 % from 5 to 20 kHz, against expanded uncertainties of these ratios
of about 16 and 13 % (s of 0.56, 0.79 and 0.85 at 1, 5 and 20 kHz, estimated
from successive runs). The last step, 15 to 20 kHz, is −2.7 %.
On the 0.3 mm core mesh (`gap047_nlfluxb_core0.3.json`, 20 °C) σ_eff changes by
−5.2 % at 50 Hz, −5.2 % at 1 kHz, −5.1 % at 5 kHz and −7.1 % at 20 kHz.
The falls are 21.9 % from 1 to 5 kHz and 34.2 % from 5 to 20 kHz.
The 50 Hz point met the 1 % criteria at its first solve (B +0.30 %, P −0.45 %), at the
start value extrapolated from the other points, so its change is resolved to 1 to 2 %.
At 120 °C it changes by −8.4 % at 20 kHz. With the loss
residuals of the two runs (+0.9 and −0.6 %) taken out it is about −7 %, as at 20 °C. At 120 °C
the run at 5 kHz was stopped before it converged and the one at 500 Hz was not started.
At 20 °C, on the 0.5 mm mesh, Δa₂ is 0.020 ± 0.024 (95 %) and b_σ − (b_P − 2) is
0.19. B_max/(μ₀H) is 222 to
226. Neither the minimum at 5 kHz of the archived identification nor the
largest value at 5 kHz of the iterated permeability with B_ctrl is left at
20 °C.
At 120 °C σ_eff is 2.59 to 5.19 times the archived value and 1.72 to
2.61 times the value of the iterated permeability with B_ctrl. It decreases
from 50 to 500 Hz, increases by 22.2 % from 500 Hz to 5 kHz (expanded uncertainty about
17 %) and decreases by 28.0 % from 5 to 20 kHz (15 to 20 kHz +1.4 %). From 1 to 5 kHz the
increase is 12.4 %, not resolved, against 57 % with the iterated permeability and
B_ctrl. Δa₂ is 0.034 ± 0.044 (95 %) and
b_σ − (b_P − 2) is 0.25.

### 14.1 Loss sensitivity and the uncertainty of σ_eff

The uncertainty budget of `run_analysis.py` (3.5 % for the measured loss,
the 2 % identification criteria as rectangular distributions, 0.4 % for the
mesh; 4.4 % combined, 8.7 % expanded) refers to the loss at a given flux
density. It transfers unchanged into σ_eff only where P ∝ σ_eff at fixed
flux density, that is without shielding. In general a relative error of the
loss maps onto σ_eff divided by

    s = d ln(P/B²) / d ln σ_eff   at fixed B.

With a constant permeability the model is linear, P/B² does not depend on the
field amplitude, and two solutions at the same field and different σ_eff give
s exactly. `loss_sensitivity.py` takes the first solver runs of `lin_tight`
(archived H and σ_eff) and `lin_s105` (the same H, σ_eff × 1.05) for the
gapped cores and solves the axisymmetric model twice per point for the
ungapped core. s lies between 0.88 and 1.00 up to 1 kHz for all three cores.
Above 1 kHz it is 0.77 to 0.97 for the ungapped core, 0.49 to 0.80 for the
0.17 mm core and, for the 0.47 mm core, 0.54 to 0.59 at 5 kHz, 0.38 to 0.40
at 10 kHz and 0.43 to 0.52 at 15 and 20 kHz. The standard uncertainty of
σ_eff is therefore 4.4 % only where s is close to 1; it reaches 5.7 % for the
ungapped core, 8.9 % for the 0.17 mm core and 11.5 % for the 0.47 mm core
(`results/uncertainty_by_point.csv`).

For a ratio of two values with independent terms the expanded uncertainty is
the quadrature sum: 12.3 % where s = 1, but about 23 % for 20 kHz against
5 kHz on the 0.47 mm core. The archived rise of that core above its minimum,
18.4 to 27.5 %, is 0.8 to 1.2 times this value. Correlated terms, such as a
common calibration error, would reduce it.

With the iterated permeability the model is nonlinear, and s can only be
estimated from successive identification runs of a point whose field changed
little: about 0.5 at 1 kHz and 0.6 at 5 kHz for the 0.47 mm core, so the
expanded uncertainty of the ratio of these two values is about 20 % with 1 %
criteria, and the increase from 1 to 5 kHz is resolved from 60 °C upwards.

### 14.2 The archived values against a second identification

The archived runs stopped at 2 % criteria, with linear-solver tolerances of
up to 4·10⁻³ at 10 kHz and 2·10⁻² at 15 and 20 kHz on the 0.47 mm case.
They evaluated B_ctrl on the flux density that the VTU export of the template
averages between the neighbouring elements of a body; the runs of this section
have the export switched off and evaluate it on the element field, which at the
same H and σ_eff leaves the loss unchanged within 0.07 % and raises B_ctrl by 0.05 %
at 50 Hz, 0.3 % at 5 kHz and 1.4 to 1.8 % at 20 kHz, while the linear-solver
tolerance alters both by less than 0.02 % (`data/fem/permeability_sensitivity/`,
section Sampling of the flux density of its README, `vtu_check.py`).
`lin_tight` and `lin_s105` identify all 84 points of the gapped cores again
with the archived permeability on the `moderate` mesh (the archived mesh of
the 0.47 mm case; the archived 0.17 mm case used `fine`), 1 % criteria and a
tolerance of at most 2·10⁻³, from two different starts:

- 0.47 mm core: σ_eff changes by −4 to +8 % (`lin_tight`, 0.961 to 1.080 of
  the archived value; `lin_s105`, 0.964 to 1.065), mostly upwards from
  10 kHz. The minimum stays at 5 kHz at every temperature, and the rise to
  20 kHz becomes 27.0 to 34.4 % and 30.2 to 39.2 %, 1.35 to 2.01 times the
  expanded uncertainty of the ratio with 1 % criteria (19.5 to 20.0 %). Δa₂
  grows by at most 0.008.
- 0.17 mm core: σ_eff changes by at most 3.3 % below 20 kHz and rises by 1 to 9 %
  at 20 kHz; these ratios include the change of mesh.
- The two starts differ by up to 5.8 % at 10 kHz, where s is smallest: within
  the 1 % criteria the identified σ_eff is resolved only to about 1 %/s.

The archived values in `core_data.py` are unchanged; the difference between the
two identifications shows how far σ_eff is resolved by the criteria and on this
mesh.

### 14.3 Outputs

`analysis/permeability_sensitivity.py` reads every results file, writes
`results/permeability_sensitivity.csv` (each point with its ratio to the
archived value), `results/permeability_sensitivity_fits.csv` (a₂, Δa₂,
b_σ − (b_P − 2), frequency of the smallest value, rise to 20 kHz and interior
local extrema of every complete column) and
`results/uncertainty_by_point.csv`, `results/sigma_eff_iterated.csv` and
`results/permeability_sensitivity_report.txt`, and draws
`figures/effective_conductivity_permeability`,
`figures/effective_conductivity_flux_measure` and
`figures/flux_profile_permeability`.
