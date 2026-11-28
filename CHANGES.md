# Changes

## Version 1.1 (2026-11-23)

Version 1.0 is doi:10.5281/zenodo.22050197. The numbers in
`analysis/core_data.py` and in every archived finite-element file are those
of version 1.0.

### Restored

- `data/`, with the finite-element cases and `data/README.md`. The README of
  version 1.0 describes this directory, but the archive of version 1.0 does
  not contain it. Without it `make` stops at `run_analysis.py`, which reads
  the B(H) curve from it, the self-check cannot run, and the figure
  `flux_profile` cannot be redrawn.
- `.gitignore`, which lists the run artefacts of the finite-element cases.

### Corrected

- The permeability of the core model. The solver templates leave
  `Nonlinear System Max Iterations` at its default of one, and that iteration
  starts from zero field. Every archived run therefore modelled the core with
  the initial slope of the measured B(H) curve, μ_r = 1.646·10⁴, and not with
  a permeability evaluated at the local flux density (the amplitude
  permeability is 6.0·10⁴ at 0.2 T and 4.5·10⁴ at 0.1 T). Every conductivity
  in `analysis/core_data.py` belongs to that permeability.
  `docs/documentation.md` (sections 1, 5.2 and 14), `data/README.md` and
  `README.md` say so.
- Penetration depth. `run_analysis.py` and `verify_data.py` compute the
  penetration depth at 20 kHz with the permeability the solver used and
  print the value with the amplitude permeability for comparison
  (`results/analysis_report.txt`).
- The flux measure of the identification. It is described as the code
  computes it: the window integrals of |Re B| and |Im B|, combined as hypot,
  over a window that misses 0.4 mm of the core height
  (`docs/documentation.md`, section 5.3; `data/README.md`; the docstring of
  `analysis/core_data.py`; the report of `run_analysis.py`). The factor
  between the area average of |B| and B_max is 1.15 to 1.27, depending on the
  field, and not 1.10. A difference between this measure and the flux that
  the instrument measures rescales σ_eff by a constant factor only in the
  unshielded limit.
- The scope of the argument against loss-separation models. Version 1.0
  states that no loss-separation model can reproduce a minimum of σ_eff
  followed by a rise. That holds through the mapping P ∝ σ f² B², that is
  while the field penetrates the core without shielding. In the gapped cores
  the field at the top of the band is pushed towards the core surfaces, well
  outside that limit, so there the models are compared on σ_eff itself; the
  ungapped core departs from the limit much less (at 20 kHz and 120 °C its
  flux profile lies up to 12 % below 1/r).
- The rise of σ_eff of the 0.47 mm core from 5 to 20 kHz is 18 to 28 %
  (version 1.0: 18 to 27 %, from 27.5 % truncated).
- The self-check. Version 1.0 tested the ungapped flux profile against 1/r
  through the ratio of its two edge values, which the boundary condition
  fixes. `verify_data.py` now compares the interior of the profile with the
  axisymmetric model of the same core and reports the departure from 1/r.
  The penetration-depth check names its threshold, half the radial build.
  The flux half of the convergence criterion is checked for the 0.47 mm
  case, the only one whose log records the flux. The temperature check tests
  σ_eff at 120 °C against 20 °C. Between neighbouring temperatures σ_eff
  rises in 1, 6 and 2 of the 35 steps of the ungapped, 0.17 mm and 0.47 mm
  cores, so "σ_eff falls with temperature at every frequency" in the README
  of version 1.0 holds only between the ends of the range.
- The radial sampling line of `line000.dat` lies midway between the two
  gaps, at 90° from each, not "in the limb perpendicular to the gaps".
- Meshing. `do_mesh` meshes at the NETGEN `fine` density. `run_sweep.sh` of
  the 0.47 mm case meshes at the `moderate` density, which is the mesh of its
  archived results; `docs/documentation.md` of version 1.0 called the two
  equivalent.

### Added

- `data/fem/permeability_sensitivity/`: the identification repeated with the
  B(H) curve iterated at the local flux density and with constant
  permeabilities, for all 42 points of the ungapped core (axisymmetric model,
  `axisymmetric_model.py`) and, with the iterated B(H) curve, for all 42
  points of each gapped core (three-dimensional model, `run_sensitivity.py`;
  20 and 120 °C in `<core>_nl.json`, 40 to 100 °C in `<core>_nl_T*.json`),
  with a mesh-refinement test of the 0.47 mm core at 20 °C (all seven
  frequencies) and of its combined variant (50 Hz, 1, 5 and 20 kHz at 20 °C,
  20 kHz at 120 °C), a test of the linear-solver tolerance and a three-dimensional
  check of the axisymmetric model with the B(H) curve;
  `flux_measure.py` compares B_ctrl with the flux amplitude and repeats the
  identification with the flux amplitude as the controlled quantity, for the
  ungapped core and, at 20 and 120 °C, for the 0.47 mm core also together with the
  iterated B(H) curve scaled by the fill factor. Its README gives the models, their checks and the run commands.
- `results/curvature_excess.csv`: the 95 % half-width of Δa₂
  (`curvature_excess_ci95`).
- `results/eddy_share_bound_50Hz.csv`, `results/secant_exponents.csv` and
  `results/sigma_eff_combined.csv`.
- `figures/local_exponent`: the measured exponents between neighbouring
  frequencies. The markers of version 1.0 lay on the fitted lines, at
  frequencies that were not measured.
- `analysis/verify_data.py`, section 11: the statements of the article on the
  measured exponents, the 15 kHz losses, the intervals of Δa₂, the combined
  variant and the mean flux density.
- `data/fem/permeability_sensitivity/results/<core>_lin_tight.json` and
  `<core>_lin_s105*.json`: all 84 points of the gapped cores identified again
  with the archived (initial) permeability, but with 1 % criteria for B and P
  and a linear-solver tolerance of at most 2·10⁻³, started from the archived
  values and from σ_eff times 1.05. They test how far σ_eff is resolved, and their
  first solver runs give the loss sensitivity. They evaluate B_ctrl on the element
  field, the archived runs on the flux density averaged between elements by the VTU
  export; `data/fem/permeability_sensitivity/vtu_check.py` measures the difference
  (0.05 % at 50 Hz to 1.8 % at 20 kHz in B_ctrl, none in the loss).
- `data/fem/permeability_sensitivity/loss_sensitivity.py`: the sensitivity
  s = d ln(P/B²)/d ln σ_eff at fixed flux density at every operating point
  (`results/loss_sensitivity.json`). Where s < 1 a relative error of the loss
  maps onto σ_eff divided by s.
- `data/fem/permeability_sensitivity/make_starts.py` and `starts/`: the
  start values of the runs above.
- `analysis/permeability_sensitivity.py`: compares those runs with the
  archived values and writes `results/permeability_sensitivity.csv`,
  `results/permeability_sensitivity_fits.csv`,
  `results/permeability_sensitivity_report.txt`, the uncertainty of σ_eff
  at every point with the loss sensitivity (`results/uncertainty_by_point.csv`),
  σ_eff with the iterated permeability at all 126 points
  (`results/sigma_eff_iterated.csv`) and the figures
  `effective_conductivity_permeability`, `effective_conductivity_flux_measure`
  and `flux_profile_permeability`.
- `analysis/derived_quantities.py`: the losses per unit volume of magnetic
  material, the changes of the loss between neighbouring temperatures, the
  lower bound on a₂ for a loss made of hysteresis, excess and classical
  eddy-current terms, the effective permeability set by the gaps alone,
  repeated entries in the loss matrices and the penetration depth; one CSV
  each and `results/derived_quantities_report.txt`.
- `analysis/make_figures.py`: the figure `power_loss_per_volume`.
- `analysis/verify_data.py`, section 8: the rise of the 0.47 mm core is
  compared with the expanded uncertainty of a ratio of two values computed
  with the loss sensitivity, about 23 % instead of 8.7 %, and the
  re-identification with 1 % criteria must keep the minimum at 5 kHz.
- `analysis/run_analysis.py`: the uncertainty budget states that it holds
  for s = 1.
- `analysis/verify_data.py`, section 10: the sensitivity runs use the
  targets of `core_data.py` and converged, B_ctrl and the loss of the flux check
  at the archived σ_eff lie within 2 % of their targets, and the axisymmetric model
  reproduces the archived ungapped σ_eff at the archived permeability.
- `CHANGES.md`, this file.

### Other changes

- `make` runs the three analysis scripts, the figure builder and the
  self-check, and leaves no `__pycache__` directories behind.
- The PDF figures are written without a creation date, so a rebuild with the
  same software versions reproduces them byte for byte. Their content is that
  of version 1.0, and the PNG files are identical to those of version 1.0,
  except for `local_exponent`.
- Comments in `run_sweep.py`, `run_sweep.sh` and `analyse_B.py` of the
  0.47 mm case were reworded; the code is unchanged. The docstring of
  `analyse_B.py` describes the flux measure as the code computes it.
- `CITATION.cff` gives version 1.1, the concept DOI of the record and the DOI
  of version 1.0.

### Files

Unchanged from version 1.0: `LICENSE`, `requirements.txt`,
`analysis/paths.py`, `analysis/loglog_fit.py`, `analysis/loss_models.py`,
`results/fit_coefficients.csv`, `results/model_comparison.csv`,
`results/sigma_minimum.csv`, `results/fit_results.json` and the PNG files of
four of the five figures of version 1.0 (`local_exponent` changed). Changed:
`results/curvature_excess.csv` (one column added), `README.md`, `CITATION.cff`, `Makefile`,
`docs/documentation.md`, `analysis/core_data.py` (docstring and one
comment), `analysis/run_analysis.py`, `analysis/make_figures.py`,
`analysis/verify_data.py`, `results/analysis_report.txt` and the PDF files
of the five figures (creation date only, and the content of
`local_exponent`). Everything else is new or restored.
