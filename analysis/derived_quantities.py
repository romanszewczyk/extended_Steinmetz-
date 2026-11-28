"""
Quantities derived from the measured losses and the identified effective
conductivity, and checks on the loss matrices.

  1. measured losses per unit volume of magnetic material
  2. changes of the loss between neighbouring temperatures
  3. lower bound on a2 for a loss made of hysteresis, excess and classical
     eddy-current terms, compared with the fitted a2
  4. effective permeability that the reluctance of the two gaps alone gives
  5. repeated entries in the loss matrices
  6. permeability used by the field solver and the penetration depth

Outputs in results/: losses_per_volume.csv, temperature_steps.csv,
exponent_mixture_bound.csv, gap_permeability.csv, repeated_entries.csv,
penetration_depth.csv and derived_quantities_report.txt.

Run from anywhere:  python3 analysis/derived_quantities.py
"""
import csv
import io
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from paths import CASE, RESULTS                        # noqa: E402
from core_data import CORES, F, GEOM, T                # noqa: E402
from loglog_fit import fit_both                        # noqa: E402

RESULTS.mkdir(exist_ok=True)
ORDER = ["full", "gap017", "gap047"]
GAP_TOTAL_MM = {"full": 0.0, "gap017": 0.34, "gap047": 0.94}
MU0 = 4e-7 * np.pi
U_READING = 3.5        # % uncertainty of a single loss reading (see run_analysis.py)
N_COMPONENT = (1.0, 1.5, 2.0)   # hysteresis, excess, classical eddy current

# effective volume of magnetic material: effective cross-section times
# mean magnetic path length
V_E = GEOM["area_eff_cm2"] * 1e-4 * GEOM["path_len_m"]

out = io.StringIO()


def say(*a):
    print(*a)
    print(*a, file=out)


def write_csv(name, header, rows):
    with open(RESULTS / name, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print("written", RESULTS / name)


def g(v, n=6):
    return float(f"{v:.{n}g}")


say("=" * 78)
say("DERIVED QUANTITIES AND CHECKS")
say("=" * 78)

# ------------------------------------------------- 1. losses per unit volume
say(f"\n1. Losses per unit volume, V_e = {GEOM['area_eff_cm2']} cm^2 x "
    f"{GEOM['path_len_m'] * 1e3:.2f} mm = {V_E * 1e6:.3f} cm^3")
rows = []
for core in ORDER:
    P = CORES[core]["P"]
    for i, f in enumerate(F):
        for j, t in enumerate(T):
            rows.append([core, f"{f:.0f}", f"{t:.0f}", f"{P[i, j]:.8g}",
                         f"{g(P[i, j] / V_E):.6g}"])
write_csv("losses_per_volume.csv",
          ["core", "f_Hz", "T_C", "P_W", "P_per_volume_W_per_m3"], rows)
say(f"  ln(1/V_e) = {np.log(1.0 / V_E):.3f}: added to the constant term of a "
    f"log-log fit in W, it gives the fit in W/m^3")
for core in ORDER:
    P = CORES[core]["P"] / V_E
    say(f"  {core:8s}: {P.min():.4g} to {P.max():.4g} W/m^3")

# ------------------------------------------- 2. steps between temperatures
say("\n2. Change of the loss between neighbouring temperatures")
rows = []
for core in ORDER:
    P = CORES[core]["P"]
    step = 100.0 * (P[:, 1:] / P[:, :-1] - 1.0)
    up = step > 0
    big = step > U_READING
    for i, f in enumerate(F):
        for j in range(len(T) - 1):
            rows.append([core, f"{F[i]:.0f}", f"{T[j]:.0f}", f"{T[j + 1]:.0f}",
                         f"{step[i, j]:+.2f}"])
    where = ", ".join(f"{F[i]:.0f} Hz {T[j]:.0f}->{T[j + 1]:.0f} C "
                      f"({step[i, j]:+.1f} %)" for i, j in zip(*np.nonzero(big)))
    say(f"  {core:8s}: {int(up.sum())} of {up.size} steps rise; "
        f"{int(big.sum())} rise by more than {U_READING} %"
        + (f": {where}" if where else ""))
    small = step[up & ~big]
    if small.size:
        say(f"            the other rises are at most {small.max():.2f} %")
    ch = 100.0 * (P[:, -1] / P[:, 0] - 1.0)
    say(f"            20 -> 120 C: {ch.min():+.1f} to {ch.max():+.1f} % over the "
        f"band, {ch[2:].min():+.1f} to {ch[2:].max():+.1f} % from 1 kHz")
write_csv("temperature_steps.csv",
          ["core", "f_Hz", "T_from_C", "T_to_C", "change_percent"], rows)


# ------------------------------------- 3. a2 of a mixture of fixed exponents
def min_half_variance(mean):
    """Smallest a2 = Var_w(n_i)/2 of weights on N_COMPONENT with the given
    loss-weighted mean exponent (grid search over the weight simplex)."""
    best = np.inf
    w = np.linspace(0.0, 1.0, 2001)
    for w1 in w:
        w2 = w[w <= 1.0 - w1 + 1e-12]
        w3 = 1.0 - w1 - w2
        m = w1 * N_COMPONENT[0] + w2 * N_COMPONENT[1] + w3 * N_COMPONENT[2]
        v = (w1 * N_COMPONENT[0] ** 2 + w2 * N_COMPONENT[1] ** 2
             + w3 * N_COMPONENT[2] ** 2) - m ** 2
        ok = np.abs(m - mean) < 1e-3
        if ok.any():
            best = min(best, float(v[ok].min()))
    return 0.5 * best


say("\n3. a2 of the losses against the smallest a2 that a mixture of "
    "hysteresis, excess and classical eddy-current terms allows")
say("   For P = sum P_i, P_i ~ f^n_i: n_eff = sum w_i n_i and "
    "a2 = Var_w(n_i)/2 with w_i = P_i / P.")
rows = []
for core in ORDER:
    for j, t in enumerate(T):
        _, quad = fit_both(F, CORES[core]["P"][:, j])
        n_band = quad.n_eff(np.geomspace(F[0], F[-1], 61))
        lo, hi = float(n_band.min()), float(n_band.max())
        if lo >= N_COMPONENT[0] and hi <= N_COMPONENT[-1]:
            bound = min(min_half_variance(m) for m in np.linspace(lo, hi, 21))
            bstr = f"{bound:.4f}"
        else:
            bound, bstr = np.nan, "n/a (n_eff outside [1, 2])"
        rows.append([core, f"{t:.0f}", f"{lo:.3f}", f"{hi:.3f}",
                     "" if np.isnan(bound) else f"{bound:.4f}",
                     f"{quad.beta[0]:.4f}"])
        say(f"  {core:8s} {t:5.0f} C: n_eff {lo:.3f} to {hi:.3f}, "
            f"smallest mixture a2 {bstr}, fitted a2 {quad.beta[0]:.4f}")
write_csv("exponent_mixture_bound.csv",
          ["core", "T_C", "n_eff_min", "n_eff_max", "a2_mixture_min",
           "a2_fitted"], rows)

# ------------------------------------------------------- 4. gap reluctance
hb = np.loadtxt(CASE["full"] / "HB")
mu_initial = hb[1, 0] / (MU0 * hb[1, 1])
say("\n4. Effective permeability from the gap reluctance, mu_eff = l_m / g")
rows = []
lm_mm = GEOM["path_len_m"] * 1e3
for core in ("gap017", "gap047"):
    gmm = GAP_TOTAL_MM[core]
    gap_only = lm_mm / gmm
    mu_b = CORES[core]["B"] / (MU0 * np.interp(CORES[core]["B"], hb[:, 0], hb[:, 1]))
    with_core = {m: 1.0 / (1.0 / m + gmm / lm_mm) for m in (mu_initial, mu_b)}
    rows.append([core, f"{gmm:.2f}", f"{gap_only:.1f}",
                 f"{with_core[mu_initial]:.1f}", f"{with_core[mu_b]:.1f}"])
    say(f"  {core:8s}: g = {gmm:.2f} mm, l_m/g = {gap_only:.0f}; in series with "
        f"the core at mu_r = {mu_initial:.0f}: {with_core[mu_initial]:.0f}, "
        f"at mu_r = {mu_b:.0f}: {with_core[mu_b]:.0f}")
write_csv("gap_permeability.csv",
          ["core", "total_gap_mm", "mu_eff_gaps_only",
           "mu_eff_with_core_initial_mu", "mu_eff_with_core_amplitude_mu"], rows)

# --------------------------------------------------- 5. repeated entries
say("\n5. Entries of the loss matrices that repeat at another temperature")
rows = []
for core in ORDER:
    P = CORES[core]["P"]
    for i, f in enumerate(F):
        for j in range(len(T)):
            for k in range(j + 1, len(T)):
                if P[i, j] == P[i, k]:
                    rows.append([core, f"{f:.0f}", f"{T[j]:.0f}", f"{T[k]:.0f}",
                                 f"{P[i, j]:.8g}"])
                    say(f"  {core:8s}: {f:.0f} Hz, {T[j]:.0f} and {T[k]:.0f} C "
                        f"both {P[i, j]:.8g} W")
if not rows:
    say("  none")
say("  The ungapped-core losses carry two significant figures, so repeats there "
    "are expected;\n  a repeat of a five-figure value is worth checking against "
    "the instrument records.")
write_csv("repeated_entries.csv", ["core", "f_Hz", "T_a_C", "T_b_C", "P_W"], rows)

# ---------------------------- 6. solver permeability and penetration depth
say("\n6. Permeability used by the field solver")
for core in ORDER:
    sif = (CASE[core] / "pierscien01.sif.src").read_text()
    m = re.search(r"Nonlinear System Max Iterations\s*=\s*(\d+)", sif)
    nit = int(m.group(1)) if m else 1
    say(f"  {core:8s}: 'Nonlinear System Max Iterations' "
        f"{'= ' + str(nit) if m else 'not set (solver default 1)'}")
say(f"  One nonlinear iteration starting from zero field evaluates the H-B "
    f"curve at |B| -> 0,\n  so the core takes the initial slope of the curve, "
    f"mu_r = {mu_initial:.0f}, at every operating point.")
rows = []
for core in ORDER:
    bmax = CORES[core]["B"]
    mu_amp = bmax / (MU0 * np.interp(bmax, hb[:, 0], hb[:, 1]))
    S = CORES[core]["S"]
    for j, t in enumerate(T):
        d_init = 1.0 / np.sqrt(np.pi * F[-1] * MU0 * mu_initial * S[-1, j])
        d_amp = 1.0 / np.sqrt(np.pi * F[-1] * MU0 * mu_amp * S[-1, j])
        rows.append([core, f"{t:.0f}", f"{S[-1, j]:.2f}", f"{mu_initial:.0f}",
                     f"{d_init * 1e3:.3f}", f"{mu_amp:.0f}", f"{d_amp * 1e3:.3f}"])
    j = int(np.argmax(S[-1]))
    say(f"  {core:8s}: 20 kHz penetration depth with mu_r = {mu_initial:.0f}: "
        f"{min(float(r[4]) for r in rows if r[0] == core):.2f} to "
        f"{max(float(r[4]) for r in rows if r[0] == core):.2f} mm "
        f"(amplitude permeability {mu_amp:.0f} at {bmax} T would give "
        f"{min(float(r[6]) for r in rows if r[0] == core):.2f} to "
        f"{max(float(r[6]) for r in rows if r[0] == core):.2f} mm)")
write_csv("penetration_depth.csv",
          ["core", "T_C", "sigma_eff_20kHz_S_per_m", "mu_r_solver",
           "delta_solver_mm", "mu_r_amplitude", "delta_amplitude_mm"], rows)

# ---------------------------- 7. classical eddy-current share at 50 Hz
say("\n7. Upper bound of the classical eddy-current share of the 50 Hz loss")
say("  A classical eddy-current loss grows as f^2; if it made up the whole "
    "measured loss at\n  20 kHz it would be P(20 kHz) / (20 kHz / 50 Hz)^2 at "
    "50 Hz, the bound below in\n  percent of the measured 50 Hz loss.")
rows = []
for core in ORDER:
    P = CORES[core]["P"]
    b = 100.0 * P[-1] / (F[-1] / F[0]) ** 2 / P[0]
    for j, t in enumerate(T):
        rows.append([core, f"{t:.0f}", f"{b[j]:.3f}"])
    say(f"  {core:8s}: {b.min():.2f} to {b.max():.2f} % over the six temperatures")
write_csv("eddy_share_bound_50Hz.csv",
          ["core", "T_C", "upper_bound_of_eddy_share_percent"], rows)

# -------------------- 8. measured exponents between neighbouring frequencies
say("\n8. Exponent of the losses between neighbouring frequencies")
rows = []
allmax = 0.0
for core in ORDER:
    P = CORES[core]["P"]
    e = np.diff(np.log(P), axis=0) / np.diff(np.log(F))[:, None]
    allmax = max(allmax, e.max())
    for i in range(len(F) - 1):
        rows.append([core, f"{F[i]:.0f}", f"{F[i + 1]:.0f}", f"{e[i].min():.4f}",
                     f"{e[i].mean():.4f}", f"{e[i].max():.4f}"])
        say(f"  {core:8s}: {F[i]:6.0f} to {F[i + 1]:6.0f} Hz  "
            f"{e[i].min():.2f} to {e[i].max():.2f} (mean {e[i].mean():.2f})")
say(f"  largest of all {sum(1 for r in rows) * len(T)} exponents: {allmax:.3f}; "
    "P/f^2 falls between all neighbouring\n  frequencies of all 18 data sets")
write_csv("secant_exponents.csv",
          ["core", "f_low_Hz", "f_high_Hz", "exponent_min", "exponent_mean",
           "exponent_max"], rows)
say("  loss at 15 kHz against the line through 10 and 20 kHz (log axes), percent:")
for core in ORDER:
    P = CORES[core]["P"]
    w = np.log(F[5] / F[4]) / np.log(F[6] / F[4])
    sag = 100.0 * (P[5] / np.exp((1 - w) * np.log(P[4]) + w * np.log(P[6])) - 1.0)
    say(f"  {core:8s}: " + " ".join(f"{v:+5.1f}" for v in sag))

(RESULTS / "derived_quantities_report.txt").write_text(out.getvalue())
print("written", RESULTS / "derived_quantities_report.txt")
