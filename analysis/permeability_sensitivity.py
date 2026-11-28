"""
Sensitivity of the identified effective conductivity to the permeability of
the core model.

The archived identification (core_data.py) ran the field solver with one
nonlinear iteration from zero field, so the core carried the initial slope of
the H-B curve, mu_r = 1.646e4, at every operating point. The runs read here
repeat the identification with other permeabilities
(data/fem/permeability_sensitivity/results/):

  ungapped core, axisymmetric 2D model (exact for this geometry):
    axisymmetric_lin.json     mu_r = 1.646e4, as the archived runs
    axisymmetric_mu60k.json   mu_r = 6.0e4, amplitude permeability at 0.2 T
    axisymmetric_nl.json      secant permeability of HB at the local amplitude
  3D model, file <core>_<tag>.json:
    tag mu60k / mu45k         mu_r = 6.0e4 (0.2 T) / 4.5e4 (0.1 T)
    tag nl, nl_T*             secant permeability of HB at the local amplitude
                              (20 and 120 C in <core>_nl.json, 40 to 100 C in
                              <core>_nl_T*.json)
    tag lin_tight             mu_r = 1.646e4 as the archived runs, 1 % criteria
                              and a linear-solver tolerance of at most 2e-3,
                              started from the archived values
    tag lin_s105, lin_s105b   the same, started from sigma_eff times 1.05
    tag nlfluxb               the iterated permeability together with the flux
                              amplitude over 0.72 cm2 as the controlled
                              quantity, with the H-B curve of the core scaled
                              by the fill factor (axisymmetric_nlfluxb.json,
                              ungapped core; gap047_nlfluxb.json, 0.47 mm
                              gaps at 20 and 120 C)
    tag nlfluxb_core0.3       the same on a 0.3 mm core mesh, check points
  identification controlled by the flux amplitude instead of B_ctrl
  (flux_measure.py), at the archived permeability:
    axisymmetric_fluxa.json, <core>_fluxa.json
                              |Phi| scaled to B_ctrl at 50 Hz (archived
                              convention kept at low frequency)
    axisymmetric_fluxb.json, <core>_fluxb.json
                              |Phi| / 0.72 cm2 (effective cross-section)
    <core>_fluxcheck.json     one solve at each archived (H, sigma_eff): the
                              ratio of |Phi| / 1 cm2 to B_ctrl

The loss sensitivity s = d ln(P/B^2) / d ln(sigma_eff) of every point comes
from data/fem/permeability_sensitivity/results/loss_sensitivity.json
(loss_sensitivity.py there); with it the report gives the uncertainty budget
of sigma_eff point by point and the uncertainty of the rise of the 0.47 mm
core above its minimum.

Outputs in results/: permeability_sensitivity.csv (every point of every run),
permeability_sensitivity_fits.csv (complete frequency columns),
uncertainty_by_point.csv, sigma_eff_iterated.csv (the iterated permeability
at all 126 points), sigma_eff_combined.csv (the iterated permeability with the
flux amplitude as the controlled quantity), permeability_sensitivity_report.txt;
figures/effective_conductivity_permeability,
figures/effective_conductivity_flux_measure and figures/flux_profile_permeability.

Run from anywhere:  python3 analysis/permeability_sensitivity.py
"""
import csv
import io
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from paths import FEM, FIGURES, RESULTS                # noqa: E402
from core_data import CORES, F, T                      # noqa: E402
from loglog_fit import summary_row                     # noqa: E402

SENS = FEM / "permeability_sensitivity" / "results"
ORDER = ["full", "gap017", "gap047"]
MU_SOLVER = 1.646e4
# (core, model label, file) in the order of the report
RUNS = [
    ("full", "2D, mu_r 1.65e4", "axisymmetric_lin.json"),
    ("full", "2D, mu_r 6.0e4", "axisymmetric_mu60k.json"),
    ("full", "2D, H-B curve", "axisymmetric_nl.json"),
    ("full", "3D, mu_r 6.0e4", "full_mu60k.json"),
    ("full", "3D, H-B curve", "full_nlcheck.json"),
    ("gap017", "3D, H-B curve", ["gap017_nl.json", "gap017_nl_T*.json"]),
    ("gap017", "3D, mu_r 1.65e4, 1 %", "gap017_lin_tight.json"),
    ("gap017", "3D, mu_r 1.65e4, 1 %, x1.05", ["gap017_lin_s105*.json"]),
    ("gap047", "3D, mu_r 4.5e4", "gap047_mu45k.json"),
    ("gap047", "3D, H-B curve", ["gap047_nl.json", "gap047_nl_T*.json"]),
    ("gap047", "3D, mu_r 1.65e4, 1 %", "gap047_lin_tight.json"),
    ("gap047", "3D, mu_r 1.65e4, 1 %, x1.05", ["gap047_lin_s105*.json"]),
    ("gap047", "3D, H-B, lin. tol. 2e-3", "gap047_nltight.json"),
    ("gap047", "3D, H-B, core mesh 0.3", "gap047_nl_core0.3.json"),
    ("full", "2D, H-B, flux b", "axisymmetric_nlfluxb.json"),
    ("gap047", "3D, H-B, flux b", "gap047_nlfluxb.json"),
    ("gap047", "3D, H-B, flux b, mesh 0.3", "gap047_nlfluxb_core0.3.json"),
    ("full", "2D, flux control a", "axisymmetric_fluxa.json"),
    ("full", "2D, flux control b", "axisymmetric_fluxb.json"),
    ("gap047", "3D, flux control a", "gap047_fluxa.json"),
    ("gap047", "3D, flux control b", "gap047_fluxb.json"),
]
RESULTS.mkdir(exist_ok=True)
out = io.StringIO()


def say(*a):
    print(*a)
    print(*a, file=out)


def load(names):
    """7 x 6 matrices of sigma_eff and H (NaN = missing), or None. names is a
    file name or a list of file names and glob patterns; a point found in
    several files is taken from the first."""
    if isinstance(names, str):
        names = [names]
    paths = []
    for n in names:
        paths += sorted(SENS.glob(n)) if "*" in n else [SENS / n]
    paths = [p for p in paths if p.exists()]
    if not paths:
        return None
    M = {k: np.full((len(F), len(T)), np.nan) for k in ("sigma", "H")}
    for path in paths:
        for d in json.load(open(path)):
            if np.isfinite(M["sigma"][d["i"], d["j"]]):
                continue
            for k in M:
                M[k][d["i"], d["j"]] = d.get(k, np.nan)
    return M


def minimum(s):
    """Frequency of the smallest value and the rise from it to 20 kHz."""
    k = int(np.argmin(s))
    return F[k], 100.0 * (s[-1] / s[k] - 1.0)


def extrema(s):
    """Interior local minima and maxima, e.g. 'min 1000, max 5000'."""
    out = []
    for k in range(1, len(s) - 1):
        if s[k] < s[k - 1] and s[k] < s[k + 1]:
            out.append(f"min {F[k]:.0f}")
        elif s[k] > s[k - 1] and s[k] > s[k + 1]:
            out.append(f"max {F[k]:.0f}")
    return ", ".join(out) if out else "none"


runs = [(c, lab, load(fn)) for c, lab, fn in RUNS]
runs = [r for r in runs if r[2] is not None]

say("=" * 78)
say("SENSITIVITY OF sigma_eff TO THE PERMEABILITY OF THE CORE MODEL")
say("=" * 78)
say(f"archived identification: mu_r = {MU_SOLVER:.4g} (initial slope of HB)")
for c, lab, M in runs:
    say(f"  {c:7s} {lab:24s}: {int(np.isfinite(M['sigma']).sum()):2d} of "
        f"{F.size * T.size} points")

# ---------------------------------------------------------- point by point
rows = []
say("\nRatio sigma_eff(run) / sigma_eff(archived)")
say(" " * 41 + "".join(f"{f:>8.0f}" for f in F))
for c, lab, M in runs:
    S0 = CORES[c]["S"]
    for j, t in enumerate(T):
        col = M["sigma"][:, j]
        if not np.isfinite(col).any():
            continue
        say(f"  {c:7s} {lab:24s} {t:4.0f} C" + "".join(
            f"{v:8.3f}" if np.isfinite(v) else f"{'-':>8s}" for v in col / S0[:, j]))
        for i, f in enumerate(F):
            if np.isfinite(col[i]):
                rows.append([c, lab, f"{f:.0f}", f"{t:.0f}", f"{S0[i, j]:.6g}",
                             f"{col[i]:.6g}", f"{M['H'][i, j]:.6g}",
                             f"{col[i] / S0[i, j]:.4f}"])
with open(RESULTS / "permeability_sensitivity.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["core", "model", "f_Hz", "T_C", "sigma_eff_archived_S_per_m",
                "sigma_eff_S_per_m", "H_A_per_m", "ratio_to_archived"])
    w.writerows(rows)

# ------------------------------------- flux measure against flux amplitude
for c in ORDER:
    path = SENS / f"{c}_fluxcheck.json"
    if not path.exists():
        continue
    say(f"\nFlux measure of the identification against the flux amplitude, {c}")
    say("  one solve (archived tolerances, no VTU export) at each archived (H, sigma_eff);")
    say("  c = (|Phi| / 1 cm2) / B_ctrl, |Phi| the peak flux through the whole")
    say("  core cross-section (azimuthal mean); c/c(50 Hz) is the change of the")
    say("  ratio that a constant offset of the flux normalisation would not give")
    say(" " * 18 + "".join(f"{f:>8.0f}" for f in F))
    chk = json.load(open(path))
    for j, t in enumerate(T):
        cc = np.full(len(F), np.nan)
        for d in chk:
            if d["j"] == j:
                cc[d["i"]] = d["big"]["B_flux"] / d["win"]["B_ctrl"]
        if not np.isfinite(cc).any():
            continue
        say(f"  {t:4.0f} C  c      " + "".join(
            f"{v:8.4f}" if np.isfinite(v) else f"{'-':>8s}" for v in cc))
        if np.isfinite(cc[0]):
            say(f"  {t:4.0f} C  c/c50  " + "".join(
                f"{v:8.4f}" if np.isfinite(v) else f"{'-':>8s}" for v in cc / cc[0]))

# ------------------------------------------- fits of complete columns
say("\nComplete frequency columns: curvature excess and power-law exponents")
say("  da2 = a2(sigma_eff) - a2(P); b_dev = b_sigma - (b_P - 2); f_min and the")
say("  rise to 20 kHz are read from the identified values; local extrema are")
say("  interior frequencies where sigma_eff is below (min) or above (max) both")
say("  neighbours")
frows = []
for c in ORDER:
    P = CORES[c]["P"]
    models = [("archived, mu_r 1.65e4", {"sigma": CORES[c]["S"]})]
    models += [(lab, M) for cc, lab, M in runs if cc == c]
    for lab, M in models:
        for j, t in enumerate(T):
            s = M["sigma"][:, j]
            if not np.all(np.isfinite(s)):
                continue
            rp, rs = summary_row(F, P[:, j]), summary_row(F, s)
            da2 = rs["a2"] - rp["a2"]
            bdev = rs["b_lin"] - (rp["b_lin"] - 2.0)
            fmin, rise = minimum(s)
            ext = extrema(s)
            frows.append([c, lab, f"{t:.0f}", f"{rp['a2']:.4f}", f"{rs['a2']:.4f}",
                          f"{da2:.4f}", f"{rs['b_lin']:.4f}", f"{bdev:.4f}",
                          f"{fmin:.0f}", f"{rise:.1f}", ext])
            say(f"  {c:7s} {lab:24s} {t:4.0f} C: a2 {rs['a2']:.4f}, da2 {da2:+.4f}, "
                f"b_dev {bdev:+.3f}, minimum {fmin:.0f} Hz, rise {rise:.1f} %, "
                f"local extrema: {ext}")
with open(RESULTS / "permeability_sensitivity_fits.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["core", "model", "T_C", "a2_P", "a2_sigma", "da2", "b_sigma",
                "b_dev", "f_min_Hz", "rise_to_20kHz_percent",
                "local_extrema_Hz"])
    w.writerows(frows)
by = {}
for r in frows:
    by.setdefault((r[0], r[1]), []).append(float(r[5]))
say("\nMean curvature excess over the complete columns")
for (c, lab), v in by.items():
    say(f"  {c:7s} {lab:24s}: da2 mean {np.mean(v):.4f}, range {min(v):.4f} to "
        f"{max(v):.4f} ({len(v)} temperatures)")

# ------------------------------- loss sensitivity and uncertainty of sigma
U_MEAS = 3.5                      # measured loss, k = 1 (docs, section 9)
U_MESH = 0.4 / np.sqrt(3.0)


def u_loss(crit):
    """Standard uncertainty (k = 1, %) of the loss at fixed flux density for
    identification criteria of crit % on the loss and on the flux density."""
    return float(np.sqrt(U_MEAS ** 2 + (crit / np.sqrt(3.0)) ** 2
                         + (2.0 * crit / np.sqrt(3.0)) ** 2 + U_MESH ** 2))


sens_path = SENS / "loss_sensitivity.json"
if sens_path.exists():
    sj = json.load(open(sens_path))
    SS = {c: np.array([[np.nan if x is None else x for x in row] for row in m])
          for c, m in sj["initial_permeability"].items()}
    say("\nLoss sensitivity s = d ln(P/B^2) / d ln(sigma_eff) at fixed B,")
    say("initial permeability (loss_sensitivity.json); min to max over the six")
    say("temperatures")
    say(" " * 10 + "".join(f"{f:>12.0f}" for f in F))
    for c in ORDER:
        say(f"  {c:7s} " + "".join(f"{np.nanmin(SS[c][i]):6.2f}-{np.nanmax(SS[c][i]):4.2f}"
                                   for i in range(len(F))))
    u2, u1 = u_loss(2.0), u_loss(1.0)
    say(f"\nStandard uncertainty of the loss at fixed B: {u2:.2f} % with the 2 % "
        f"criteria of the archived runs, {u1:.2f} % with 1 % criteria; that of")
    say("sigma_eff is this value divided by s (k = 1), min to max over temperature")
    urows = []
    for c in ORDER:
        uc = u2 / SS[c]
        say(f"  {c:7s} " + "".join(f"{np.nanmin(uc[i]):6.1f}-{np.nanmax(uc[i]):4.1f}"
                                   for i in range(len(F))))
        for i, f in enumerate(F):
            for j, t in enumerate(T):
                urows.append([c, f"{f:.0f}", f"{t:.0f}", f"{SS[c][i, j]:.4f}",
                              f"{u2 / SS[c][i, j]:.2f}", f"{u1 / SS[c][i, j]:.2f}"])
    with open(RESULTS / "uncertainty_by_point.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["core", "f_Hz", "T_C", "s", "u_sigma_percent_2pc_criteria",
                    "u_sigma_percent_1pc_criteria"])
        w.writerows(urows)

    # rise of the 0.47 mm core from its minimum to 20 kHz against the
    # expanded uncertainty (k = 2) of a ratio of two independent values
    s47 = SS["gap047"]
    byname = {(cc, lab): M for cc, lab, M in runs}
    say("\nRise of sigma_eff of the 0.47 mm core from its minimum to 20 kHz and")
    say("the expanded uncertainty U (k = 2) of that ratio, independent terms")
    for lab, crit, S0 in (("archived (2 % criteria)", 2.0, CORES["gap047"]["S"]),
                          ("1 %, start archived", 1.0,
                           byname.get(("gap047", "3D, mu_r 1.65e4, 1 %"), {}).get("sigma")),
                          ("1 %, start x1.05", 1.0,
                           byname.get(("gap047", "3D, mu_r 1.65e4, 1 %, x1.05"), {}).get("sigma"))):
        if S0 is None or not np.all(np.isfinite(S0)):
            continue
        uu = u_loss(crit)
        parts = []
        for j, t in enumerate(T):
            k = int(np.argmin(S0[:, j]))
            rise = 100.0 * (S0[-1, j] / S0[k, j] - 1.0)
            U = 2.0 * np.hypot(uu / s47[k, j], uu / s47[-1, j])
            parts.append(f"{t:.0f} C: min {F[k]:.0f} Hz, rise {rise:.1f} %, "
                         f"U {U:.1f} %, rise/U {rise / U:.2f}")
        say(f"  {lab}:")
        for q in parts:
            say(f"    {q}")
        if lab.startswith("archived"):
            continue
        d = S0 / CORES["gap047"]["S"]
        say(f"    sigma_eff / archived: {d.min():.3f} to {d.max():.3f}")

    # iterated permeability: increase from 1 to 5 kHz of the 0.47 mm core
    est = sj["iterated_permeability_estimates_by_frequency_index"]["gap047"]
    s1, s5 = np.mean(est["2"]), np.mean(est["3"])
    M = byname.get(("gap047", "3D, H-B curve"))
    if M is not None:
        U = 2.0 * np.hypot(u_loss(1.0) / s1, u_loss(1.0) / s5)
        say(f"\nIterated permeability, 0.47 mm core: s estimated from successive "
            f"runs {s1:.2f} at 1 kHz and {s5:.2f} at 5 kHz;")
        say(f"U (k = 2) of the ratio sigma(5 kHz) / sigma(1 kHz) with 1 % criteria "
            f"{U:.1f} %")
        for j, t in enumerate(T):
            s = M["sigma"][:, j]
            if not np.all(np.isfinite(s)):
                continue
            inc = 100.0 * (s[3] / s[2] - 1.0)
            say(f"  {t:4.0f} C: increase 1 -> 5 kHz {inc:5.1f} %, "
                f"{'resolved' if inc > U else 'not resolved'}; "
                f"5 -> 20 kHz {100.0 * (s[6] / s[3] - 1.0):6.1f} %; "
                f"15 -> 20 kHz {100.0 * (s[6] / s[5] - 1.0):+5.1f} %")

# -------------- iterated permeability with the flux measure of the instrument
say("\nIterated permeability together with the flux amplitude over 0.72 cm2")
say("(B(H) curve scaled by the fill factor; the representation consistent with")
say("the magnetisation curve and with the instrument)")
byname = {(cc, lab): M for cc, lab, M in runs}
crows = []
for c, base, labs in (("full", "2D, H-B curve", ["2D, H-B, flux b"]),
                      ("gap047", "3D, H-B curve",
                       ["3D, H-B, flux b", "3D, H-B, flux b, mesh 0.3"])):
    M0 = byname.get((c, base))
    for lab in labs:
        M = byname.get((c, lab))
        if M is None:
            continue
        for j, t in enumerate(T):
            s = M["sigma"][:, j]
            for i, f in enumerate(F):
                if np.isfinite(s[i]):
                    r0 = s[i] / CORES[c]["S"][i, j]
                    rn = (s[i] / M0["sigma"][i, j] if M0 is not None
                          and np.isfinite(M0["sigma"][i, j]) else np.nan)
                    crows.append([c, lab, f"{f:.0f}", f"{t:.0f}", f"{s[i]:.6g}",
                                  f"{M['H'][i, j]:.6g}", f"{r0:.4f}", f"{rn:.4f}"])
            if not np.all(np.isfinite(s)):
                continue
            rp, rs = summary_row(F, CORES[c]["P"][:, j]), summary_row(F, s)
            rd = summary_row(F, s / CORES[c]["P"][:, j])
            bdev = rs["b_lin"] - (rp["b_lin"] - 2.0)
            mue = CORES[c]["B"] / (4e-7 * np.pi * M["H"][:, j])
            say(f"  {c:7s} {lab:16s} {t:4.0f} C: sigma_eff/archived "
                f"{(s / CORES[c]['S'][:, j]).min():.2f} to "
                f"{(s / CORES[c]['S'][:, j]).max():.2f}, da2 "
                f"{rd['a2']:+.4f} +- {rd['a2_ci']:.4f} (95 %), b_dev {bdev:+.3f}, "
                f"extrema: {extrema(s)}; B_max/(mu0 H) {mue[0]:.0f} at 50 Hz to "
                f"{mue[-1]:.0f} at 20 kHz; "
                f"1 -> 5 kHz {100 * (s[3] / s[2] - 1):+.1f} %, "
                f"5 -> 20 kHz {100 * (s[6] / s[3] - 1):+.1f} %, "
                f"15 -> 20 kHz {100 * (s[6] / s[5] - 1):+.1f} %")
with open(RESULTS / "sigma_eff_combined.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["core", "model", "f_Hz", "T_C", "sigma_eff_S_per_m", "H_A_per_m",
                "ratio_to_archived", "ratio_to_iterated_with_Bctrl"])
    w.writerows(crows)
say(f"  wrote sigma_eff_combined.csv ({len(crows)} points)")

# changes of sigma_eff of the 0.47 mm core between frequencies in the combined
# variant, against the expanded uncertainty (k = 2) of a ratio of two values
M = byname.get(("gap047", "3D, H-B, flux b"))
est = (sj.get("combined_variant_estimates_by_frequency_index", {}).get("gap047", {})
       if sens_path.exists() else {})
if M is not None and all(str(i) in est for i in (2, 3, 6)):
    sc = {i: float(np.mean(est[str(i)])) for i in (2, 3, 6)}
    u1 = u_loss(1.0)
    U15 = 2.0 * np.hypot(u1 / sc[2], u1 / sc[3])
    U520 = 2.0 * np.hypot(u1 / sc[3], u1 / sc[6])
    say(f"  gap047: s estimated from successive runs {sc[2]:.2f} at 1 kHz, "
        f"{sc[3]:.2f} at 5 kHz, {sc[6]:.2f} at 20 kHz;")
    say(f"  U (k = 2) of the ratio of two values with 1 % criteria: "
        f"{U15:.1f} % for 1 and 5 kHz, {U520:.1f} % for 5 and 20 kHz")
    for j, t in enumerate(T):
        s = M["sigma"][:, j]
        if not np.all(np.isfinite(s)):
            continue
        d15, d520 = 100 * (s[3] / s[2] - 1), 100 * (s[6] / s[3] - 1)
        say(f"    {t:4.0f} C: 1 -> 5 kHz {d15:+.1f} % "
            f"({'resolved' if abs(d15) > U15 else 'not resolved'}), 5 -> 20 kHz "
            f"{d520:+.1f} % ({'resolved' if abs(d520) > U520 else 'not resolved'}); "
            f"steps " + ", ".join(f"{100 * (s[i + 1] / s[i] - 1):+.1f}"
                                  for i in range(len(F) - 1)) + " %")
    M3 = byname.get(("gap047", "3D, H-B, flux b, mesh 0.3"))
    if M3 is not None:
        q = M3["sigma"] / M["sigma"]
        for i, f in enumerate(F):
            for j, t in enumerate(T):
                if np.isfinite(q[i, j]):
                    say(f"    0.3 mm against 0.5 mm core mesh, {f:.0f} Hz, {t:.0f} C: "
                        f"{100 * (q[i, j] - 1):+.1f} % in sigma_eff, "
                        f"{100 * (M3['H'][i, j] / M['H'][i, j] - 1):+.2f} % in H")

# ---------------------------- sigma_eff with the iterated permeability
it_rows = []
for c, lab in (("full", "2D, H-B curve"), ("gap017", "3D, H-B curve"),
               ("gap047", "3D, H-B curve")):
    M = {(cc, ll): MM for cc, ll, MM in runs}.get((c, lab))
    if M is None:
        continue
    if c == "gap047":
        # 20 kHz, 20 C: with the archived linear-solver tolerance the nonlinear
        # iteration stopped early, at an H that is 7 % too large (README of
        # permeability_sensitivity); sigma_eff is the same in both runs
        M = {k: v.copy() for k, v in M.items()}
        tight = {(cc, ll): MM for cc, ll, MM in runs}[
            ("gap047", "3D, H-B, lin. tol. 2e-3")]
        for k in M:
            M[k][6, 0] = tight[k][6, 0]
    for i, f in enumerate(F):
        for j, t in enumerate(T):
            if np.isfinite(M["sigma"][i, j]):
                it_rows.append([c, CORES[c]["gap_mm"], f"{f:.0f}", f"{t:.0f}",
                                "axisymmetric" if c == "full" else "3D, 0.5 mm core mesh",
                                f"{M['sigma'][i, j]:.6g}", f"{M['H'][i, j]:.6g}",
                                f"{CORES[c]['S'][i, j]:.6g}",
                                f"{M['sigma'][i, j] / CORES[c]['S'][i, j]:.4f}"])
with open(RESULTS / "sigma_eff_iterated.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["core", "gap_mm", "f_Hz", "T_C", "model",
                "sigma_eff_iterated_S_per_m", "H_iterated_A_per_m",
                "sigma_eff_initial_permeability_S_per_m", "ratio"])
    w.writerows(it_rows)
say(f"\nwrote sigma_eff_iterated.csv ({len(it_rows)} points)")

(RESULTS / "permeability_sensitivity_report.txt").write_text(out.getvalue())
print("written", RESULTS / "permeability_sensitivity_report.txt")


# ------------------------------------------------------------------ figures
def figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import make_figures as mf                     # shared style and colours
    MM = 1 / 25.4
    LEGEND = {"mu_r 6.0e4": "$\\mu_r = 6.0\\times10^4$",
              "mu_r 4.5e4": "$\\mu_r = 4.5\\times10^4$",
              "H-B curve": "$B(H)$ curve"}
    style = {"2D, H-B curve": "--", "3D, H-B curve": "--",
             "2D, mu_r 6.0e4": ":", "3D, mu_r 6.0e4": ":", "3D, mu_r 4.5e4": ":"}
    fig, axes = plt.subplots(3, 1, figsize=(90 * MM, 175 * MM), sharex=True)
    fig.subplots_adjust(left=0.16, right=0.965, top=0.97, bottom=0.055,
                        hspace=0.2)
    for ax, c, letter in zip(axes, ORDER, "abc"):
        for j, col in ((0, mf.T_COLORS[1]), (len(T) - 1, mf.T_COLORS[-1])):
            ax.plot(F, CORES[c]["S"][:, j], "-", marker=mf.C_MARKS[c], ms=3.0,
                    color=col, mfc="white", lw=0.9,
                    label=f"{int(T[j])} $^\\circ$C, $\\mu_r = 1.65\\times10^4$")
            for cc, lab, M in runs:
                if cc != c or lab not in style or lab.startswith("3D") and c == "full":
                    continue
                s = M["sigma"][:, j]
                ok = np.isfinite(s)
                if not ok.any():
                    continue
                txt = LEGEND[lab.split(", ")[1]]
                ax.plot(F[ok], s[ok], style[lab], marker=mf.C_MARKS[c], ms=3.0,
                        color=col, lw=0.9, label=f"{int(T[j])} $^\\circ$C, {txt}")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.grid(True, which="both")
        ax.set_title(f"({letter}) {mf.C_LABEL[c]}, "
                     f"$B_{{\\max}}={CORES[c]['B']}$ T", loc="left", fontsize=9)
        ax.set_ylabel("$\\sigma_{\\mathrm{eff}}$ (S/m)")
        ax.legend(frameon=False, fontsize=5.5, loc="upper right")
    axes[-1].set_xlabel("$f$ (Hz)")
    mf.save(fig, "effective_conductivity_permeability")

    # sigma_eff with the archived flux measure, with the flux amplitude as
    # the controlled quantity (variants a and b), with the H-B curve and with
    # the H-B curve and the flux amplitude b together
    byname = {(cc, lab): M for cc, lab, M in runs}
    fig, axes = plt.subplots(2, 1, figsize=(90 * MM, 120 * MM), sharex=True)
    fig.subplots_adjust(left=0.16, right=0.965, top=0.955, bottom=0.085,
                        hspace=0.22)
    panels = (("full", (0, len(T) - 1), "2D"), ("gap047", (0,), "3D"))
    curves = (("flux control a", "--", "flux amplitude, a"),
              ("flux control b", ":", "flux amplitude, b"),
              ("H-B curve", "-.", "$B(H)$ curve"),
              ("H-B, flux b", (0, (3, 1, 1, 1, 1, 1)),
               "$B(H)$ curve, flux amplitude, b"))
    for ax, (c, cols, dim), letter in zip(axes, panels, "ab"):
        for j in cols:
            col = mf.T_COLORS[1] if j == 0 else mf.T_COLORS[-1]
            ax.plot(F, CORES[c]["S"][:, j], "-", marker=mf.C_MARKS[c], ms=3.0,
                    color=col, mfc="white", lw=0.9,
                    label=f"{int(T[j])} $^\\circ$C, archived")
            for key, ls, txt in curves:
                M = byname.get((c, f"{dim}, {key}"))
                if M is None:
                    continue
                sj = M["sigma"][:, j]
                ok = np.isfinite(sj)
                if ok.sum() < 2:
                    continue
                ax.plot(F[ok], sj[ok], ls=ls, marker=mf.C_MARKS[c], ms=3.0,
                        color=col, lw=0.9, label=f"{int(T[j])} $^\\circ$C, {txt}")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.grid(True, which="both")
        ax.set_title(f"({letter}) {mf.C_LABEL[c]}, "
                     f"$B_{{\\max}}={CORES[c]['B']}$ T", loc="left", fontsize=9)
        ax.set_ylabel("$\\sigma_{\\mathrm{eff}}$ (S/m)")
        if c == "full":                # room for the legend below the curves
            ax.set_ylim(bottom=1.5)
        ax.legend(frameon=False, fontsize=5.0 if c == "full" else 5.5,
                  ncol=2 if c == "full" else 1, columnspacing=1.0,
                  loc="lower left" if c == "full" else "upper right")
    axes[-1].set_xlabel("$f$ (Hz)")
    mf.save(fig, "effective_conductivity_flux_measure")

    prof = SENS / "axisymmetric_profile_f20000.csv"
    if prof.exists():
        d = np.genfromtxt(prof, delimiter=",", names=True)
        fig, ax = plt.subplots(figsize=(90 * MM, 68 * MM))
        fig.subplots_adjust(left=0.125, right=0.97, top=0.97, bottom=0.15)
        for key, col, ls, lab in (
                ("lin_T20C", mf.T_COLORS[1], "-", "20 $^\\circ$C, $\\mu_r = 1.65\\times10^4$"),
                ("lin_T120C", mf.T_COLORS[-1], "-", "120 $^\\circ$C, $\\mu_r = 1.65\\times10^4$"),
                ("nl_T20C", mf.T_COLORS[1], "--", "20 $^\\circ$C, $B(H)$ curve"),
                ("nl_T120C", mf.T_COLORS[-1], "--", "120 $^\\circ$C, $B(H)$ curve")):
            ax.plot(d["r_mm"], d[key], ls, color=col, lw=1.0, label=lab)
        ax.set_xlim(15.5, 24.5)
        ax.set_ylim(bottom=0.0)
        ax.set_xlabel("radial position $r$ (mm)")
        ax.set_ylabel("$|B|\\,/\\,B_{\\max}$")
        ax.grid(True)
        ax.legend(frameon=False, fontsize=6, loc="upper center", ncol=2)
        mf.save(fig, "flux_profile_permeability")


figures()
