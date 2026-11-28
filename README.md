# Losses and effective conductivity of a gapped nanocrystalline toroidal core

Measured core losses, the effective conductivities identified from them by a
three-dimensional finite-element model, the finite-element cases themselves,
the identification repeated with other core permeabilities and with another
flux measure, and the code that fits and compares four descriptions of the
frequency dependence.

This is version 1.1 of the Zenodo record doi:10.5281/zenodo.22050196.
`CHANGES.md` lists what changed relative to version 1.0.

## The measurement

One FINEMET-type nanocrystalline ribbon toroidal core, 49 mm outer diameter,
31 mm inner diameter, 10 mm high, was measured on a Remacomp C-1200
according to IEC 60404-6 at seven frequencies from 50 Hz to 20 kHz and six
temperatures from 20 to 120 °C. The same core was measured in three states:
without a gap, with two symmetrical 0.17 mm air gaps, and with two
symmetrical 0.47 mm gaps. That is 126 operating points.

The ungapped core and the 0.17 mm gaps were measured at a peak flux density
of 0.2 T. The 0.47 mm core was measured at 0.1 T, because the magnetising
source could not reach 0.2 T against the wider gaps. Comparisons across the
three configurations therefore mix two amplitudes, and the amplitude
dependence of the fitted coefficients is not characterised here.

## The identification

At each operating point a finite-element model of that geometry was solved
repeatedly, adjusting the magnetising field and the conductivity, until the
modelled flux density and the modelled Joule loss both matched the
measurement within 2 %. The conductivity that comes out is the effective
conductivity σ_eff of the homogenised core material. The model has no
hysteresis, so the whole measured loss, hysteretic and excess components
included, ends up as Joule dissipation and is absorbed into σ_eff. At 50 Hz
that makes σ_eff closer to a restatement of the hysteresis loss than to a
conductivity.

The model gives the core the measured B(H) curve, but the solver templates
leave `Nonlinear System Max Iterations` at its default of one, and that
iteration starts from zero field. Every archived run therefore modelled the
core with the initial slope of the curve, μ_r = 1.646·10⁴, and every
conductivity in `analysis/core_data.py` belongs to that permeability. The
amplitude permeability of the same curve is 6.0·10⁴ at 0.2 T and 4.5·10⁴ at
0.1 T.

The identification drives B_ctrl to B_max: the window integrals of |Re B|
and |Im B| over the core cross-section, combined as hypot, averaged over the
azimuth and divided by 1 cm². This is not the flux amplitude that the
instrument measures. The conductivities carry this convention (section 5.3
of `docs/documentation.md`) and reproduce the measured losses only with it.
Since σ_eff already contains every loss mechanism, feeding these maps into a
simulation alongside a separate hysteresis model counts the hysteresis loss
twice.

## What the archived identification shows

For the widest gaps σ_eff is not monotonic in frequency. It falls to a
minimum at 5 kHz and rises again towards 20 kHz by 18 to 28 %, at all six
temperatures. At the top of the band the loss of this core responds weakly
to σ_eff: s = d ln(P/B²)/d ln σ_eff, which is 1 without shielding, is about
0.5 at 5 and 20 kHz. A relative error of the loss maps onto σ_eff divided by
s, so the expanded uncertainty (k = 2) of the ratio of the two values is
about 23 %, against 12.3 % for s = 1, and the rise is comparable to it.
Re-identified with 1 % criteria, a linear-solver tolerance of at most 2·10⁻³
and the flux density not averaged between elements, from two different starts, the minimum stays at 5 kHz at every
temperature and the rise becomes 27 to 39 %, 1.3 to 2.0 times the
uncertainty of the ratio with those criteria, about 20 %. The ungapped core
falls monotonically over the whole band; the 0.17 mm core turns up by at most
7.9 %, which the uncertainty does not resolve.

While the field penetrates the core without shielding, P ∝ σ f² B² maps
every loss-separation model onto a sum of non-negative terms in 1/f,
f^−1/2 and a constant, and any such sum decreases monotonically towards its
constant, so no such model can produce a minimum followed by a rise. In the
gapped cores the field at the top of the band is pushed towards the core
surfaces, well outside that limit, so there the models are compared on
σ_eff itself; the ungapped core departs from the limit much less (at 20 kHz
and 120 °C its flux profile lies up to 12 % below 1/r). A power law fitted
to σ_eff of the 0.47 mm core is in error by up to 113 %, where a
second-order polynomial in log-log coordinates stays within 9.5 % and AICc
prefers it at every temperature by 15 to 29.

`results/model_comparison.csv` carries the same comparison for the other two
configurations and for the losses themselves, where the verdict is less
one-sided. For the losses of the ungapped core the power law is already
adequate, and AICc prefers it at four of six temperatures.

σ_eff at 120 °C lies below its 20 °C value at every frequency in all three
configurations. Between neighbouring temperatures it rises in 1, 6 and 2 of
the 35 steps of the ungapped, 0.17 mm and 0.47 mm cores, at the level of the
scatter of the loss measurement.

## Sensitivity to the core permeability and to the flux measure

`data/fem/permeability_sensitivity/` repeats the identification with the
permeability of every element taken from the B(H) curve at its local
flux-density amplitude and iterated to convergence, and with constant
permeabilities as bounds. The ungapped core was recomputed at all 42 points
with an axisymmetric model, which reproduces the archived three-dimensional
σ_eff to within 0.7 % at the archived permeability and the three-dimensional
loss with the B(H) curve to within 0.6 % at 20 kHz and 20 °C; the gapped
cores were recomputed with the three-dimensional model at all six
temperatures.

With the iterated permeability σ_eff is larger at every point but one (the
0.47 mm core at 50 Hz and 100 °C, ×0.97), by up to 4 % at 50 Hz for the
ungapped core and by factors of 1.6 to 2.8 at and above 5 kHz for the gapped
cores. The ungapped core still falls monotonically, but at 20 kHz its flux is
pushed to the core surfaces and its curvature excess Δa₂ is 0.026 to 0.033
instead of 0.001 to 0.005. The 0.47 mm core has no minimum at 5 kHz at any
temperature: σ_eff is largest there among the points from 1 to 20 kHz and
falls by 20.5 to 28.5 % towards 20 kHz; its increase from 1 to 5 kHz grows
from 7.6 % at 20 °C to 57 % at 120 °C and exceeds the expanded uncertainty
of that ratio, about 20 % in this representation, from 60 °C upwards. On a
core mesh refined from 0.5 to 0.3 mm the increase at 20 °C becomes 10.0 %
and the fall 26 %. The 0.17 mm core decreases up to 15 or 20 kHz at every
temperature. Over the six temperatures Δa₂ is 0.026 to 0.033, 0.025 to 0.031
and 0.036 to 0.054 for the ungapped core and the 0.17 mm and 0.47 mm gaps
(archived 0.001 to 0.005, 0.018 to 0.023 and 0.057 to 0.062); the difference
between the first two, −0.003 to +0.006, is comparable to the mesh error of
these runs. The minimum, the rise and the clear separation of the ungapped
from the 0.17 mm core by Δa₂ are therefore properties of the identification
with the initial permeability. Both identifications reproduce the measured
losses, so the losses alone do not decide between them.
`results/sigma_eff_iterated.csv` lists σ_eff with the iterated permeability
at all 126 operating points, and `results/sigma_eff_combined.csv` σ_eff with the
iterated permeability, scaled by the fill factor, and the flux measure of the
instrument together, where it was computed.

For the 0.47 mm core at 20 °C the ratio of the flux amplitude to B_ctrl
falls by 12.7 % from 50 Hz to 20 kHz (on the element field). With the flux amplitude as the
controlled quantity, at the archived permeability, σ_eff of that core has
its minimum at 15 kHz instead of 5 kHz and rises towards 20 kHz by 12 to
14 % instead of 18 %, which the uncertainty of the ratio does not resolve. Its overall level depends on the cross-section that
converts the flux into B_max: 0.65 to 0.99 times the archived values if the
archived convention is kept at 50 Hz, 2.05 to 2.75 times with the effective
cross-section 0.72 cm², which the measurements used. At
20 °C Δa₂ of the 0.47 mm core stays above that of the ungapped core (0.042
against 0.006, 0.061 against 0.027).

`docs/documentation.md`, section 14, gives the tables and the numerical
checks, and the README of `data/fem/permeability_sensitivity/` gives the
models, their checks and the run commands.

## Rebuilding the results

The identified data are transcribed into `analysis/core_data.py`, and the
sensitivity runs are archived in `data/fem/permeability_sensitivity/results/`,
so nothing has to be re-solved to regenerate every figure and table.

```bash
pip install -r requirements.txt
make            # analysis, figures, then the consistency check
```

Individual steps:

```bash
make analysis   # fits, statistics, result tables and the three reports
make figures    # the six figures of analysis/make_figures.py
make verify     # rebuild, then check everything against the source data
make distclean  # delete every result and figure, so that make rebuilds them
make help       # every target
```

The whole build takes about ten seconds. With the versions listed in
`requirements.txt` it reproduces every file in `results/` and `figures/`
byte for byte.

`analysis/run_analysis.py` prints its report to the console and saves it to
`results/analysis_report.txt`. That file holds the residual statistics, the
model comparison, the robustness checks, the uncertainty budget and the
penetration depth, in the order they were computed, and it is the place to
look for any number quoted above. `analysis/derived_quantities.py` and
`analysis/permeability_sensitivity.py` write the other two reports.

`analysis/verify_data.py` is the self-check. It confirms that the matrices in
`core_data.py` still match the finite-element files they were transcribed
from, that every recorded point reproduces the measured loss within the 2 %
tolerance of the identification (the other half of the criterion, the flux
within 2 % of B_max, is logged and checked only for the 0.47 mm case), and
that the geometry constants agree with the CSG source. It then tests the data
against what the physics requires of them: inside the core the flux profile
of the ungapped core agrees with the axisymmetric model of the same core to
within 1 %, the departure of b_σ from b_P − 2 has the sign shielding demands
and grows with the gap, σ_eff at 120 °C lies below its 20 °C value at every
frequency, and the penetration depth at 20 kHz, computed with the
permeability the solver used, is below half the radial build, so all three
cores are partly shielded at the top of the band. Its sections 10 and 11
check the sensitivity runs and the statements of the article. Where the archive is incomplete rather than wrong, the
script says so in a note. It exits non-zero if any check fails.

Python 3.9 or later with numpy, scipy and matplotlib is enough. Tested
versions are in `requirements.txt`.

The shell scripts of the case directories (`do_mesh`, `do_elmer`,
`do_elmer_clear`, `run_sweep.sh`) are meant to be executable. If a download
has dropped that permission, run them as `sh do_mesh` or
`bash run_sweep.sh`.

## Layout

| Path | Content |
|---|---|
| `analysis/` | The pipeline: the locations module, the data module, the fitting library, the competing models, the statistics driver, the derived quantities, the comparison of the sensitivity runs, the figure builder and the self-check |
| `data/fem/` | The finite-element cases: geometries, solver templates, the measured B(H) curve, drivers, identification results, flux profiles and the run log of the 0.47 mm case |
| `data/fem/permeability_sensitivity/` | The identification repeated with other core permeabilities and with the flux amplitude as the controlled quantity: drivers, results and checks |
| `docs/documentation.md` | The reference: what every component contains, how the numbers were produced, which conventions they carry, and what limits their reuse |
| `figures/` | Figures, vector PDF and 500 dpi PNG, written by `make_figures.py` and `permeability_sensitivity.py` |
| `results/` | Result tables, the JSON dump of the fits and the three numerical reports |
| `CHANGES.md` | Changes of version 1.1 relative to version 1.0 |

`data/README.md` describes the measured and identified data file by file.

## Result files

| File | Content |
|---|---|
| `analysis_report.txt` | full report of `run_analysis.py` |
| `fit_coefficients.csv` | every coefficient of both log-log fits with its standard error, confidence interval, leverage and residual statistics |
| `model_comparison.csv` | pooled residuals and AICc differences of the four descriptions |
| `curvature_excess.csv` | a₂ of P, a₂ of σ_eff and their difference with its 95 % half-width, per configuration and temperature |
| `sigma_minimum.csv` | location and depth of the minimum of σ_eff(f) |
| `fit_results.json` | the fits in machine-readable form |
| `losses_per_volume.csv` | measured losses at all 126 points, in W and in W/m³ |
| `temperature_steps.csv` | change of the loss between neighbouring temperatures |
| `exponent_mixture_bound.csv` | fitted a₂ of the losses against the lower bound for a mixture of loss terms |
| `gap_permeability.csv` | effective permeability set by the reluctance of the two gaps |
| `repeated_entries.csv` | values of the loss matrices that repeat at another temperature |
| `penetration_depth.csv` | penetration depth at 20 kHz with the permeability the solver used and with the amplitude permeability |
| `eddy_share_bound_50Hz.csv` | upper bound of the classical eddy-current share of the 50 Hz loss |
| `secant_exponents.csv` | exponents of the losses between neighbouring frequencies, range over the six temperatures |
| `derived_quantities_report.txt` | report of `derived_quantities.py` |
| `permeability_sensitivity.csv` | every point of every sensitivity run with its ratio to the archived value |
| `permeability_sensitivity_fits.csv` | a₂, Δa₂ and the shape of σ_eff(f) of every complete column |
| `uncertainty_by_point.csv` | loss sensitivity s and standard uncertainty of σ_eff at every point, for 2 % and 1 % identification criteria |
| `sigma_eff_iterated.csv` | σ_eff and H with the iterated permeability at all 126 points, with the archived σ_eff |
| `sigma_eff_combined.csv` | σ_eff and H with the iterated permeability and the flux measure of the instrument: ungapped core (42 points), 0.47 mm core (20 and 120 °C, with five points on the 0.3 mm core mesh) |
| `permeability_sensitivity_report.txt` | report of `permeability_sensitivity.py` |

## Figures

| File | Content |
|---|---|
| `power_loss.pdf` / `.png` | measured losses and the extended fits |
| `power_loss_per_volume.pdf` / `.png` | measured losses per unit volume of magnetic material |
| `effective_conductivity.pdf` / `.png` | identified effective conductivity |
| `local_exponent.pdf` / `.png` | local exponent n_eff(f) of both quantities, fitted and between neighbouring measured frequencies |
| `curvature_excess.pdf` / `.png` | curvature of σ_eff and its excess over that of P |
| `flux_profile.pdf` / `.png` | radial flux profile at 20 kHz and 120 °C |
| `effective_conductivity_permeability.pdf` / `.png` | σ_eff identified with the archived permeability and with the B(H) curve |
| `effective_conductivity_flux_measure.pdf` / `.png` | σ_eff identified with the archived flux measure, with the flux amplitude (two normalisations) and with the B(H) curve |
| `flux_profile_permeability.pdf` / `.png` | radial flux profile of the ungapped core at 20 kHz for both permeabilities |

## Re-running the finite-element identification

Rebuilding the conductivities from the measured losses takes hours to days
and needs Elmer with `ElmerSolver_mpi`, NETGEN, OpenMPI, and GNU Octave for
two of the three cases. `docs/documentation.md` describes the cases, the
solver configuration and how to drive each one, and
`data/fem/T10_gap047_02_corrected/README.md` documents the Python and MPI
sweep in detail. The sensitivity runs need Elmer, NETGEN's Python module and
OpenMPI for the three-dimensional model and only numpy and scipy for the
axisymmetric one; `data/fem/permeability_sensitivity/README.md` gives the
commands.

## Provenance

```
measurement (Remacomp C-1200, IEC 60404-6)
  -> data/fem/*/res_step_Pc_IMN.txt      target losses, 7 frequencies by 6 temperatures
  -> finite-element identification        drivers in each case directory
  -> data/fem/*/res_step_ST.txt           effective conductivity
  -> analysis/core_data.py                transcribed by hand
  -> run_analysis.py, derived_quantities.py -> results/
  -> make_figures.py -> figures/
data/fem/permeability_sensitivity/results/
  -> permeability_sensitivity.py -> results/, figures/
```

`analysis/core_data.py` is a hand transcription, not a live link. Re-running
any case means editing that file and regenerating everything downstream, and
`make verify` will tell you if the two have drifted apart.

## Citing

Citation metadata is in `CITATION.cff`. Please cite the concept DOI of the
Zenodo record,

    doi:10.5281/zenodo.22050196

which resolves to the latest version. Each version also has its own DOI,
shown on the record; version 1.0 is doi:10.5281/zenodo.22050197.

## Licence

MIT. See `LICENSE`.
