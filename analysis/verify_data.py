"""
Internal consistency check of the repository.

core_data.py is a hand transcription of the finite-element output, and the
figures, tables and statistics all descend from it. This script checks that
the transcription still matches the files it came from, that the archived
finite-element results are converged and complete, that the geometry
constants agree with the CSG source, and that the data obey the relations
that the physics requires.

Every check prints PASS, FAIL or NOTE. A NOTE is a known property of the
archive, not an error. The script exits 1 if anything fails.

Run from anywhere:  python3 analysis/verify_data.py
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from paths import CASE, CASE_SUPERSEDED, FEM, ROOT        # noqa: E402
from core_data import CORES, F, GEOM, T                 # noqa: E402
from loglog_fit import summary_row                      # noqa: E402

CASE_LABEL = {"full": "no gap", "gap017": "2 x 0.17 mm",
              "gap047": "2 x 0.47 mm"}
GAP_HALF_WIDTH_MM = {"full": None, "gap017": 0.085, "gap047": 0.235}
TOL_CONVERGENCE = 0.02          # the identification stops at 2 %
U_EXPANDED = 8.7                # expanded uncertainty of sigma_eff, k = 2,
                                # from the budget in run_analysis.py
failures = []
notes = []


def check(ok, what, detail=""):
    tag = "PASS" if ok else "FAIL"
    print(f"  [{tag}] {what}" + (f"   {detail}" if detail else ""))
    if not ok:
        failures.append(what)


def note(what, detail=""):
    print(f"  [NOTE] {what}" + (f"   {detail}" if detail else ""))
    notes.append(what)


def head(title):
    print("\n" + "=" * 74)
    print(title)
    print("-" * 74)


# ------------------------------------------------------------ 1. the grids
head("1. Measurement grid and matrix shapes")
check(np.all(np.diff(F) > 0), "frequencies strictly increasing",
      f"{F[0]:.0f} Hz to {F[-1]:.0f} Hz, {len(F)} points")
check(np.all(np.diff(T) > 0), "temperatures strictly increasing",
      f"{T[0]:.0f} C to {T[-1]:.0f} C, {len(T)} points")
for core, c in CORES.items():
    check(c["P"].shape == (len(F), len(T)) and c["S"].shape == (len(F), len(T)),
          f"{core}: both matrices are {len(F)} by {len(T)}")
    check(np.all(c["P"] > 0) and np.all(c["S"] > 0),
          f"{core}: every loss and conductivity is positive")
    check(np.all(np.isfinite(c["P"])) and np.all(np.isfinite(c["S"])),
          f"{core}: no missing values")

# ------------------------------------------------- 2. against the FEM files
head("2. core_data.py against the archived finite-element output")
for core, path in CASE.items():
    tgt = np.loadtxt(path / "res_step_Pc_IMN.txt")
    st = np.loadtxt(path / "res_step_ST.txt")
    P, S = CORES[core]["P"], CORES[core]["S"]
    check(np.allclose(P, tgt, rtol=1e-9, atol=0),
          f"{core}: P matches res_step_Pc_IMN.txt",
          f"max deviation {np.max(np.abs(P / tgt - 1)):.2e}")
    filled = st != 0.0
    if filled.all():
        check(np.allclose(S[filled], st[filled], rtol=1e-9, atol=0),
              f"{core}: sigma_eff matches res_step_ST.txt (all 42 points)")
    else:
        check(np.allclose(S[filled], st[filled], rtol=1e-9, atol=0),
              f"{core}: sigma_eff matches res_step_ST.txt where the file is "
              f"populated ({int(filled.sum())}/{filled.size} points)")
        note(f"{core}: res_step_ST.txt records "
             f"{int(filled.sum())}/{filled.size} points, the archive of a "
             f"resumed run that began at the fourth temperature; the rest "
             f"survive only in T13_2026_02/Script_analyse_02_26_01.m")

sup_tgt = np.loadtxt(CASE_SUPERSEDED / "res_step_Pc_IMN.txt")
check(np.allclose(sup_tgt, CORES["gap047"]["P"], rtol=1e-9, atol=0),
      "superseded 0.47 mm case was identified against the same targets")

# --------------------------------------------------------- 3. convergence
head("3. Convergence of the identification")
for core, path in CASE.items():
    tgt = np.loadtxt(path / "res_step_Pc_IMN.txt")
    got = np.loadtxt(path / "res_step_Pc.txt")
    filled = got != 0.0
    dev = np.abs(got[filled] / tgt[filled] - 1.0)
    check(dev.max() <= TOL_CONVERGENCE,
          f"{core}: modelled loss within {TOL_CONVERGENCE:.0%} of the target "
          f"at all {int(filled.sum())} recorded points",
          f"worst {dev.max():.2%}")
# The other half of the criterion, the flux measure within 2 % of Bmax, is
# logged only by the Python sweep of the 0.47 mm case; the Octave cases kept
# the loss alone.
f_log = CASE["gap047"] / "sweep_log.txt"
if f_log.exists():
    last, devs = None, []
    for ln in open(f_log):
        m = re.search(r"B=[0-9.]+ \(([-+0-9.]+)%\)", ln)
        if m:
            last = float(m.group(1))
        elif "** CONVERGED" in ln and last is not None:
            devs.append(abs(last))
            last = None
    check(len(devs) > 0 and max(devs) <= 100 * TOL_CONVERGENCE,
          f"gap047: flux measure within {TOL_CONVERGENCE:.0%} of Bmax at the "
          f"{len(devs)} points of sweep_log.txt",
          f"worst {max(devs):.2f} %")
note("full, gap017: the flux half of the convergence criterion is not "
     "archived, only the loss")

# ----------------------------------------------------------- 4. geometry
head("4. Geometry constants against the CSG source")
r_in, r_out, h = GEOM["ID_mm"] / 2, GEOM["OD_mm"] / 2, GEOM["H_mm"]
area = (r_out - r_in) * h / 100.0                      # mm^2 -> cm^2
check(abs(area - GEOM["area_geom_cm2"]) < 5e-3,
      "geometric cross-section follows from OD, ID and height",
      f"{area:.3f} cm2 against {GEOM['area_geom_cm2']:.2f} cm2")
check(abs(GEOM["area_eff_cm2"] - GEOM["fill_factor"] * GEOM["area_geom_cm2"])
      < 5e-3, "effective cross-section is the fill factor times the geometric")
path_len = 2 * np.pi * GEOM["mean_radius_mm"] / 1000.0
check(abs(path_len - GEOM["path_len_m"]) < 1e-4,
      "magnetic path length is the mean circumference",
      f"{path_len:.5f} m against {GEOM['path_len_m']:.5f} m")
check(abs(GEOM["mean_radius_mm"] - 0.5 * (r_in + r_out)) < 1e-9,
      "mean radius is halfway between the bores")
layers = 0.5 * (GEOM["OD_mm"] - GEOM["ID_mm"]) * 1000.0 \
    / (GEOM["ribbon_um"] / GEOM["fill_factor"])
check(abs(layers - GEOM["n_layers"]) < 1.0,
      "ribbon layer count follows from the radial build and the pitch",
      f"{layers:.1f} against {GEOM['n_layers']}")

for core, path in CASE.items():
    geo = (path / "pierscien01.geo").read_text(encoding="utf-8")
    check(f"{r_in:.1f}" in geo and f"{r_out:.1f}" in geo,
          f"{core}: pierscien01.geo carries both core radii")
    half = GAP_HALF_WIDTH_MM[core]
    if half is None:
        check("spacer" not in geo, f"{core}: no spacer in the geometry")
    else:
        want = f"orthobrick  (-{half}, 13, -7; {half}, 27, 7)"
        check(want in geo,
              f"{core}: spacer is symmetric and {2 * half:.2f} mm wide")

# ------------------------------------------------------- 5. the B(H) curve
head("5. The measured B(H) curve")
hb_ref = None
for core, path in CASE.items():
    hb = np.loadtxt(path / "HB")
    check(hb.shape[1] == 2 and np.all(np.diff(hb[:, 0]) > 0)
          and np.all(np.diff(hb[:, 1]) > 0),
          f"{core}: HB is a strictly increasing B against H table",
          f"{hb.shape[0]} points, up to {hb[-1, 0]:.2f} T at "
          f"{hb[-1, 1]:.0f} A/m")
    if hb_ref is None:
        hb_ref = hb
    else:
        check(np.array_equal(hb, hb_ref),
              f"{core}: HB is the same curve as the ungapped case")
mu0 = 4e-7 * np.pi
mu_r = np.diff(hb_ref[:, 0]) / np.diff(hb_ref[:, 1]) / mu0
check(mu_r.max() < 1e6 and mu_r.min() > 0,
      "differential permeability stays positive and physical",
      f"{mu_r.min():.0f} to {mu_r.max():.0f} times mu0")
for core in CORES:
    bmax = CORES[core]["B"]
    check(bmax < hb_ref[-1, 0],
          f"{core}: Bmax = {bmax} T is inside the tabulated B(H) range")

# ------------------------------------------------------ 6. the flux profile
head("6. The radial flux profiles")
profiles = {}
for core, path in CASE.items():
    f_line = path / "line000.dat"
    if not f_line.exists():
        note(f"{core}: line000.dat absent, do_elmer_clear removes it")
        continue
    d = np.loadtxt(f_line)
    x = d[:, 3] * 1000.0
    check(d.shape[1] >= 21, f"{core}: line000.dat has the field columns",
          f"{d.shape[0]} nodes, {d.shape[1]} columns")
    step = np.diff(x)
    check(np.allclose(step, step[0], atol=1e-6),
          f"{core}: sampling line is uniform",
          f"{step[0]:.3f} mm spacing, x from {x[0]:.1f} to {x[-1]:.1f} mm")
    b = np.sqrt((d[:, 15:18] ** 2).sum(1) + (d[:, 18:21] ** 2).sum(1))
    sel = (x >= r_in) & (x <= r_out - 0.05)
    r, ratio = x[sel], b[sel] / CORES[core]["B"]
    profiles[core] = (r, ratio)
    check(np.all(ratio > 0) and np.all(np.isfinite(ratio)),
          f"{core}: |B| is positive across the core",
          f"{ratio.min():.2f} to {ratio.max():.2f} times Bmax")
    check(ratio[0] > np.interp(20.0, r, ratio),
          f"{core}: |B| is largest at the inner edge, as skin effect and "
          f"the 1/r fall of H both require")

# The edge values of the ungapped profile are fixed by the boundary condition
# H_phi = I / (2 pi r), so their ratio says nothing about shielding.  The
# interior is compared with the axisymmetric model of the same core at the
# archived permeability and (H, sigma_eff) (20 kHz, 120 C), and its departure
# from the 1/r profile through the inner edge is reported.
f_axi = (ROOT / "data" / "fem" / "permeability_sensitivity" / "results"
         / "axisymmetric_profile_f20000.csv")
if "full" in profiles and f_axi.exists():
    r, ratio = profiles["full"]
    axi = np.genfromtxt(f_axi, delimiter=",", names=True)
    inner = (r >= 16.0) & (r <= 24.0)
    dev = ratio[inner] / np.interp(r[inner], axi["r_mm"], axi["lin_T120C"]) - 1
    check(np.abs(dev).max() < 0.01,
          "ungapped profile agrees with the axisymmetric model inside the core",
          f"r = 16 to 24 mm: {100 * dev.min():+.1f} % to {100 * dev.max():+.1f} %")
    dev_r = ratio / (ratio[0] * r[0] / r) - 1
    note("ungapped profile at 20 kHz, 120 C is partly shielded",
         f"up to {-100 * dev_r.min():.1f} % below the 1/r profile through the "
         f"inner edge")
elif "full" in profiles:
    note("axisymmetric profile absent, ungapped profile not compared")
if len(profiles) == 3:
    contrast = [profiles[c][1].max() / profiles[c][1].min()
                for c in ("full", "gap017", "gap047")]
    check(contrast[0] < contrast[1] < contrast[2],
          "the flux becomes less uniform as the gap widens",
          "peak-to-trough " + ", ".join(f"{c:.1f}" for c in contrast))

# ------------------------------------------------- 7. physical consistency
head("7. Relations the physics requires")
dev_b = {}
for core in CORES:
    P, S = CORES[core]["P"], CORES[core]["S"]
    bP = np.array([summary_row(F, P[:, j])["b_lin"] for j in range(len(T))])
    bS = np.array([summary_row(F, S[:, j])["b_lin"] for j in range(len(T))])
    d = bS - (bP - 2.0)
    dev_b[core] = d
    check(np.all(d > 0) and d.max() < 0.5,
          f"{core}: b_sigma exceeds b_P - 2, the sign shielding demands",
          f"{d.min():+.3f} to {d.max():+.3f}")
check(dev_b["full"].mean() < dev_b["gap017"].mean() < dev_b["gap047"].mean(),
      "the departure from the unshielded relation grows with the gap",
      "mean " + ", ".join(f"{dev_b[c].mean():+.3f}"
                          for c in ("full", "gap017", "gap047")))

for core in CORES:
    S = CORES[core]["S"]
    check(np.all(S[:, -1] < S[:, 0]),
          f"{core}: sigma_eff at 120 C is below its value at 20 C at every "
          f"frequency",
          f"ratio {(S[:, -1] / S[:, 0]).min():.2f} to "
          f"{(S[:, -1] / S[:, 0]).max():.2f}")
    steps = np.diff(S, axis=1)
    up = int((steps > 0).sum())
    if up:
        note(f"{core}: {up}/{steps.size} steps in temperature go the other "
             f"way, which is the scatter of the loss measurement, not a trend")

for core in CORES:
    P = CORES[core]["P"]
    check(np.all(np.diff(P, axis=0) > 0),
          f"{core}: the loss grows with frequency at every temperature")

# The solver templates leave 'Nonlinear System Max Iterations' at its default
# of one, and that single iteration starts from zero field, so the core
# carries the initial slope of the H-B curve at every operating point.
for core, path in CASE.items():
    sif = (path / "pierscien01.sif.src").read_text()
    check("Nonlinear System Max Iterations" not in sif,
          f"{core}: one nonlinear iteration, so the solver used the initial "
          f"permeability of the H-B curve")
mu_solver = hb_ref[1, 0] / hb_ref[1, 1]
deltas = {}
for core in CORES:
    sig = CORES[core]["S"][-1, -1]
    deltas[core] = np.sqrt(2.0 / (2 * np.pi * F[-1] * mu_solver * sig))
    check(deltas[core] * 1000.0 < 0.5 * (r_out - r_in),
          f"{core}: 20 kHz penetration depth is below half the radial build, "
          f"so the field is partly shielded",
          f"{deltas[core] * 1000:.2f} mm at mu_r = {mu_solver / mu0:.0f} "
          f"against {0.5 * (r_out - r_in):.1f} mm, half of the "
          f"{r_out - r_in:.1f} mm ribbon stack")

# ---------------------------------------------------- 8. the sigma minimum
head("8. Non-monotonic sigma_eff of the widest-gap core")
# loss sensitivity s = d ln(P/B^2) / d ln(sigma_eff); a relative error of the
# loss maps onto sigma_eff divided by s (docs, section 9)
SENS_FILE = FEM / "permeability_sensitivity" / "results" / "loss_sensitivity.json"
SENS = None
if SENS_FILE.exists():
    SENS = {c: np.array([[np.nan if x is None else x for x in row] for row in m])
            for c, m in json.load(open(SENS_FILE))["initial_permeability"].items()}
check(SENS is not None and all(np.isfinite(SENS[c]).all() for c in CORES),
      "loss sensitivity available at all 126 points")
U_LOSS = {2: np.sqrt(3.5 ** 2 + (2 / np.sqrt(3)) ** 2 + (4 / np.sqrt(3)) ** 2
                     + (0.4 / np.sqrt(3)) ** 2),
          1: np.sqrt(3.5 ** 2 + (1 / np.sqrt(3)) ** 2 + (2 / np.sqrt(3)) ** 2
                     + (0.4 / np.sqrt(3)) ** 2)}


def u_ratio(core, i, k, j, crit):
    """Expanded uncertainty (k = 2, %) of sigma(i)/sigma(k), independent terms."""
    s = SENS[core]
    return 2.0 * np.hypot(U_LOSS[crit] / s[i, j], U_LOSS[crit] / s[k, j])


S = CORES["gap047"]["S"]
imin = np.argmin(S[1:, :], axis=0) + 1
rise = 100.0 * (S[-1, :] / S.min(axis=0) - 1.0)
check(np.all(F[imin] == F[imin][0]),
      "the minimum sits at one frequency at every temperature",
      f"{F[imin][0]:.0f} Hz")
check(abs(U_EXPANDED - 2 * U_LOSS[2]) < 0.05,
      "the budget of run_analysis.py gives 8.7 % (k = 2) where s = 1",
      f"{2 * U_LOSS[2]:.2f} %")
if SENS is not None:
    U = np.array([u_ratio("gap047", len(F) - 1, imin[j], j, 2) for j in range(len(T))])
    q = rise / U
    check(np.all((q > 0.7) & (q < 1.3)),
          "the archived rise is comparable to the expanded uncertainty of the "
          "ratio (0.7 to 1.3 times)",
          f"rise {rise.min():.1f} to {rise.max():.1f} %, U {U.min():.1f} to "
          f"{U.max():.1f} %, ratio {q.min():.2f} to {q.max():.2f}")
    for tag in ("lin_tight", "lin_s105"):
        path = FEM / "permeability_sensitivity" / "results" / f"gap047_{tag}.json"
        L = np.full(S.shape, np.nan)
        for d in json.load(open(path)):
            L[d["i"], d["j"]] = d["sigma"]
        lm = np.argmin(L[1:, :], axis=0) + 1
        lr = 100.0 * (L[-1, :] / L.min(axis=0) - 1.0)
        U1 = np.array([u_ratio("gap047", len(F) - 1, lm[j], j, 1) for j in range(len(T))])
        check(np.all(F[lm] == F[imin][0]) and np.all(lr > U1),
              f"re-identified with 1 % criteria ({tag}): the minimum stays at "
              f"{F[imin][0]:.0f} Hz and the rise exceeds the expanded uncertainty",
              f"rise {lr.min():.1f} to {lr.max():.1f} %, U {U1.min():.1f} to "
              f"{U1.max():.1f} %, sigma/archived {np.nanmin(L / S):.3f} to "
              f"{np.nanmax(L / S):.3f}")
old = np.loadtxt(CASE_SUPERSEDED / "res_step_ST.txt")
iold = np.argmin(old, axis=0)
agree = int((F[iold] == F[imin][0]).sum())
rise_old = 100.0 * (old[-1, :] / old.min(axis=0) - 1.0)
check(agree >= 5 and rise_old.min() > 10.0,
      "the superseded spacer geometry reproduces the same shape, so it is "
      "not an artefact of the spacer-width error",
      f"minimum at {F[imin][0]:.0f} Hz in {agree}/6 temperatures, "
      f"rise {rise_old.min():.1f} % to {rise_old.max():.1f} %")
if agree < len(T):
    note("superseded geometry: at "
         + ", ".join(f"{T[j]:.0f} C" for j in range(len(T))
                     if F[iold[j]] != F[imin][0])
         + f" its minimum sits at {F[iold[np.argmax(F[iold] != F[imin][0])]]:.0f}"
         f" Hz instead")
for core in ("full", "gap017"):
    Sc = CORES[core]["S"]
    r = 100.0 * (Sc[-1, :] / Sc.min(axis=0) - 1.0)
    if r.max() == 0.0:
        note(f"{core}: sigma_eff falls monotonically over the whole band")
    elif SENS is not None:
        km = np.argmin(Sc, axis=0)
        Uc = np.array([u_ratio(core, len(F) - 1, km[j], j, 2) for j in range(len(T))])
        check(np.all(r < Uc),
              f"{core}: sigma_eff turns up by at most {r.max():.1f} %, inside the "
              f"expanded uncertainty of the ratio, so the turn is not resolved",
              f"U {Uc.min():.1f} to {Uc.max():.1f} %")

# ------------------------------------------------------- 9. completeness
head("9. Files the pipeline needs")
for core, path in CASE.items():
    for f in ("res_step_Pc_IMN.txt", "res_step_ST.txt", "res_step_Pc.txt",
              "res_step_HT.txt", "pierscien01.geo", "pierscien01.sif.src",
              "HB"):
        check((path / f).exists(), f"{core}/{f}")
for f in ("README.md", "LICENSE", "CITATION.cff", "requirements.txt",
          "Makefile", "docs/documentation.md", "data/README.md",
          "analysis/loglog_fit.py", "analysis/loss_models.py"):
    check((ROOT / f).exists(), f)
prov = FEM / "T13_2026_02" / "Script_analyse_02_26_01.m"
check(prov.exists(), "data/fem/T13_2026_02/Script_analyse_02_26_01.m")
if prov.exists() and "loglog_lin_ident" in prov.read_text(encoding="utf-8") \
        and not list(prov.parent.glob("loglog_lin_ident.m")):
    note("the provenance script calls loglog_lin_ident(), an Octave function "
         "that is not archived, so its fitting section will not run; its "
         "data blocks are the part core_data.py was transcribed from")

# ------------------------------------ 10. permeability sensitivity runs
head("10. Identification repeated with other core permeabilities")
import importlib.util                                    # noqa: E402
SENS_DIR = FEM / "permeability_sensitivity"
spec = importlib.util.spec_from_file_location(
    "run_sensitivity", SENS_DIR / "run_sensitivity.py")
rs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rs)
for core in CORES:
    check(np.array_equal(rs.P_MEAS[core], CORES[core]["P"]),
          f"{core}: the sensitivity driver uses the losses of core_data.py")
    check(rs.B_TARGET[core] == CORES[core]["B"],
          f"{core}: the sensitivity driver uses Bmax = {CORES[core]['B']} T")
runs = sorted(r for r in (SENS_DIR / "results").glob("*.json")
              if r.stem != "loss_sensitivity")
check(len(runs) > 0, "sensitivity results are present",
      ", ".join(r.stem for r in runs))
for r in runs:
    pts = json.load(open(r))
    core = r.stem.split("_")[0]
    core = "full" if core == "axisymmetric" else core
    if r.stem.endswith("_fluxcheck"):
        # one solve at each archived point, no identification
        same = all(d["sigma"] == CORES[core]["S"][d["i"], d["j"]]
                   and d["P_target"] == CORES[core]["P"][d["i"], d["j"]]
                   for d in pts)
        db = [d["B_analyse"] / d["B_target"] - 1.0 for d in pts]
        dp = [d["P"] / d["P_target"] - 1.0 for d in pts]
        check(same and max(abs(v) for v in db + dp) <= 0.02 + 1e-9,
              f"{r.stem}: at the archived sigma_eff B_ctrl (element field) and the "
              "loss lie within 2 % of their targets",
              f"{len(pts)} points, B_ctrl {100 * min(db):+.2f} % to "
              f"{100 * max(db):+.2f} %, P {100 * min(dp):+.2f} % to "
              f"{100 * max(dp):+.2f} %")
        continue
    worst_b = max(abs(d["B"] / d["B_target"] - 1.0) for d in pts)
    worst_p = max(abs(d["P"] / d["P_target"] - 1.0) for d in pts)
    check(worst_b <= 0.01 + 1e-9 and worst_p <= 0.01 + 1e-9,
          f"{r.stem}: every point converged within 1 % in B and P",
          f"{len(pts)} points, worst {100 * worst_b:.2f} % in B, "
          f"{100 * worst_p:.2f} % in P")
    targets_ok = all(abs(d["P_target"] - CORES[core]["P"][d["i"], d["j"]])
                     < 1e-12 for d in pts)
    check(targets_ok, f"{r.stem}: targets are the measured losses")
    if len(pts) < F.size * T.size:
        note(f"{r.stem}: {len(pts)} of {F.size * T.size} operating points "
             f"identified")
for core in ("gap017", "gap047"):
    keys = set()
    for r in sorted((SENS_DIR / "results").glob(f"{core}_nl*.json")):
        if r.stem in (f"{core}_nl", ) or r.stem.startswith(f"{core}_nl_T"):
            keys |= {(d["i"], d["j"]) for d in json.load(open(r))}
    check(len(keys) == F.size * T.size,
          f"{core}: the iterated permeability covers all operating points",
          f"{len(keys)} of {F.size * T.size}")
lin = SENS_DIR / "results" / "axisymmetric_lin.json"
if lin.exists():
    dev = [d["sigma"] / CORES["full"]["S"][d["i"], d["j"]] - 1.0
           for d in json.load(open(lin))]
    check(max(abs(v) for v in dev) < 0.01,
          "axisymmetric model at mu_r = 1.646e4 reproduces the archived "
          "ungapped sigma_eff within 1 %",
          f"{100 * min(dev):+.2f} % to {100 * max(dev):+.2f} %")
# sampling of the flux density
arch, key = {}, None
for ln in open(CASE["gap047"] / "sweep_log.txt"):
    m = re.match(r"--- point f=(\d+) Hz, T=(\d+)", ln)
    if m:
        key = (list(F).index(float(m.group(1))), list(T).index(int(m.group(2))))
    m = re.match(r"\s+iter \d+: H=\s*([\d.]+)\s+sigma=\s*([\d.]+)\s+->\s+B=([\d.]+) "
                 r".*P=([-+\d.e]+)", ln)
    if m and key is not None:
        arch[key] = tuple(float(v) for v in m.groups())
first = {(d["i"], d["j"]): d["history"][0] for d in json.load(open(
    SENS_DIR / "results" / "gap047_lin_tight.json"))}
same = [k for k in first if k in arch and abs(first[k]["sigma"] / arch[k][1] - 1) < 1e-4
        and abs(first[k]["H"] / arch[k][0] - 1) < 1e-4]
dB = {k: 100.0 * (first[k]["B"] / arch[k][2] - 1.0) for k in same}
dP = {k: 100.0 * (first[k]["P"] / arch[k][3] - 1.0) for k in same}
lo = {i: min(v for k, v in dB.items() if k[0] == i) for i in (0, 3, 6)}
hi = {i: max(v for k, v in dB.items() if k[0] == i) for i in (0, 3, 6)}
check(len(same) >= 40 and max(abs(v) for v in dP.values()) < 0.07
      and 0.03 < lo[0] and hi[0] < 0.06 and 0.28 < lo[3] and hi[3] < 0.36
      and 1.45 < lo[6] and hi[6] < 1.76,
      "0.47 mm, same H and sigma_eff: the element field gives the loss of the archived "
      "log and a larger B_ctrl",
      f"{len(same)} points, P within {max(abs(v) for v in dP.values()):.3f} %, B_ctrl "
      + ", ".join(f"{lo[i]:+.2f} to {hi[i]:+.2f} % at {F[i]:.0f} Hz" for i in (0, 3, 6)))
fl = {(d["i"], d["j"]): d for d in json.load(open(
    SENS_DIR / "results" / "gap047_fluxcheck.json"))}
tb = [100.0 * (fl[k]["B_analyse"] / first[k]["B"] - 1.0) for k in fl if k in first]
tp = [100.0 * (fl[k]["P"] / first[k]["P"] - 1.0) for k in fl if k in first]
check(max(abs(v) for v in tb + tp) < 0.02,
      "0.47 mm, same H and sigma_eff: the linear-solver tolerance alters B_ctrl and the "
      "loss by less than 0.02 %",
      f"largest {max(abs(v) for v in tb):.4f} % and {max(abs(v) for v in tp):.4f} %")
vc = {(d["vtu"], d["i"], d["j"]): d for d in json.load(open(SENS_DIR / "vtu_check.json"))}
on = [100.0 * (d["B"] / arch[k[1:]][2] - 1.0) for k, d in vc.items() if k[0] == 1 and k[1:] in arch]
pn = [100.0 * (d["P"] / arch[k[1:]][3] - 1.0) for k, d in vc.items() if k[0] == 1 and k[1:] in arch]
check(len(on) > 0 and max(abs(v) for v in on + pn) < 0.03
      and abs(vc[0, 6, 0]["B"] / first[6, 0]["B"] - 1.0) < 1e-3,
      "0.47 mm: with the VTU export on, the solver reproduces the archived B_ctrl and loss; "
      "without it, the first solve of lin_tight",
      f"{len(on)} points, largest {max(abs(v) for v in on):.3f} % in B_ctrl")
d65 = 100.0 * (first[6, 5]["B"] / vc[1, 6, 5]["B"] - 1.0)
check(abs(d65 - 1.42) < 0.02 and abs(vc[1, 6, 5]["P"] / first[6, 5]["P"] - 1.0) < 1e-3,
      "0.47 mm, 20 kHz, 120 C (not in the log): B_ctrl 1.4 % larger without the VTU "
      "export, the same loss", f"{d65:+.2f} %")
# end of the sampling of the flux density

# ------------------------------------- 11. statements added in the revision
head("11. Statements of the revised article")
from loglog_fit import summary_row                       # noqa: E402
xl = np.log(F)
for core in CORES:
    P, Sx = CORES[core]["P"], CORES[core]["S"]
    e = np.diff(np.log(P), axis=0) / np.diff(xl)[:, None]
    check(e.max() < 2.0, f"{core}: the loss grows more slowly than f^2 between all "
          f"neighbouring frequencies", f"largest exponent {e.max():.3f}")
    w = np.log(F[5] / F[4]) / np.log(F[6] / F[4])
    sag = 100.0 * (P[5] / np.exp((1 - w) * np.log(P[4]) + w * np.log(P[6])) - 1.0)
    check(sag.max() < 0.0 and sag.min() > -8.0,
          f"{core}: the 15 kHz loss lies below the line through 10 and 20 kHz",
          f"{sag.min():+.1f} to {sag.max():+.1f} %")
    rr = [summary_row(F, Sx[:, j] / P[:, j]) for j in range(len(T))]
    check(all(r["a2"] - r["a2_ci"] > 0 for r in rr),
          f"{core}: no 95 % interval of da2 contains zero",
          "half-widths " + f"{min(r['a2_ci'] for r in rr):.4f} to "
          f"{max(r['a2_ci'] for r in rr):.4f}")
    b = 100.0 * P[-1] / (F[-1] / F[0]) ** 2 / P[0]
    check(b.max() < (1.5 if core == "full" else 5.0),
          f"{core}: bound of the classical eddy-current share at 50 Hz",
          f"{b.min():.2f} to {b.max():.2f} %")
e = np.diff(np.log(CORES["gap047"]["P"]), axis=0) / np.diff(xl)[:, None]
check(abs(e[0].min() - 0.98) < 0.006 and abs(e[0].max() - 1.27) < 0.006
      and abs(e[1:5].min() - 1.39) < 0.006 and abs(e[1:5].max() - 1.68) < 0.006
      and abs(e[5].min() - 1.74) < 0.006 and abs(e[5].max() - 1.82) < 0.006,
      "gap047: measured exponents 0.98 to 1.27, 1.39 to 1.68 and 1.74 to 1.82")
nn = [np.polyfit(xl[1:], np.log(CORES["gap047"]["P"][1:, j]), 2) for j in range(len(T))]
n20 = [q[1] + 2 * q[0] * xl[-1] for q in nn]
check(1.545 < min(n20) and max(n20) < 1.585,
      "gap047: without 50 Hz the fitted exponent at 20 kHz is 1.55 to 1.58",
      f"{min(n20):.3f} to {max(n20):.3f}")
it = np.full((len(F), len(T)), np.nan)
for r in sorted((SENS_DIR / "results").glob("gap047_nl*.json")):
    if r.stem == "gap047_nl" or r.stem.startswith("gap047_nl_T"):
        for d in json.load(open(r)):
            it[d["i"], d["j"]] = d["sigma"]
rr = [summary_row(F, it[:, j] / CORES["gap047"]["P"][:, j]) for j in range(len(T))]
check(all(r["a2"] - r["a2_ci"] < 0 for r in rr),
      "gap047, iterated permeability: every 95 % interval of da2 contains zero",
      "half-widths " + f"{min(r['a2_ci'] for r in rr):.3f} to {max(r['a2_ci'] for r in rr):.3f}")
comb = json.load(open(SENS_DIR / "results" / "axisymmetric_nlfluxb.json"))
Sc, Hc = np.full((len(F), len(T)), np.nan), np.full((len(F), len(T)), np.nan)
for d in comb:
    Sc[d["i"], d["j"]], Hc[d["i"], d["j"]] = d["sigma"], d["H"]
check(np.isfinite(Sc).all() and np.all(np.diff(Sc, axis=0) < 0),
      "ungapped, iterated permeability with the instrument flux measure: all 42 "
      "points, sigma_eff falls monotonically",
      f"{(Sc / CORES['full']['S']).min():.2f} to {(Sc / CORES['full']['S']).max():.2f} "
      "times the archived values")
rr = [summary_row(F, Sc[:, j] / CORES["full"]["P"][:, j]) for j in range(len(T))]
check(0.0014 < min(r["a2"] for r in rr) and max(r["a2"] for r in rr) < 0.0110,
      "ungapped, combined variant: da2 0.002 to 0.011",
      f"{min(r['a2'] for r in rr):.4f} to {max(r['a2'] for r in rr):.4f}")
# in this model P/f depends on H only, so equal P/f must give equal H
rat = CORES["full"]["P"] / F[:, None]
o = np.argsort(rat.ravel())
check(np.all(np.diff(Hc.ravel()[o]) > -1e-4 * Hc.max()),
      "ungapped, combined variant: H is a function of P/f, as the scaling of the "
      "field problem requires")
c47 = json.load(open(SENS_DIR / "results" / "gap047_nlfluxb.json"))
S47 = np.full((len(F), len(T)), np.nan)
H47 = S47.copy()
for d in c47:
    S47[d["i"], d["j"]], H47[d["i"], d["j"]] = d["sigma"], d["H"]
cols = [j for j in range(len(T)) if np.isfinite(S47[:, j]).all()]
check(0 in cols and np.isfinite(S47).sum() == len(F) * len(cols),
      "0.47 mm, combined variant: complete frequency columns",
      ", ".join(f"{T[j]:.0f} C" for j in cols))
check(np.all(np.diff(S47[:, 0]) < 0),
      "0.47 mm, combined variant, 20 C: sigma_eff falls monotonically from 50 Hz to "
      "20 kHz", ", ".join(f"{v:.0f}" for v in S47[:, 0]) + " S/m")
q47 = S47[:, 0] / CORES["gap047"]["S"][:, 0]
check(abs(q47.min() - 2.81) < 0.006 and abs(q47.max() - 4.95) < 0.006,
      "0.47 mm, combined variant, 20 C: 2.81 to 4.95 times the archived values",
      f"{q47.min():.3f} to {q47.max():.3f}")
d15, d520 = (100.0 * (S47[b, 0] / S47[a, 0] - 1.0) for a, b in ((2, 3), (3, 6)))
check(abs(d15 + 21.9) < 0.06 and abs(d520 + 32.8) < 0.06,
      "0.47 mm, combined variant, 20 C: 21.9 % fall from 1 to 5 kHz, 32.8 % from 5 to "
      "20 kHz", f"{d15:+.2f} %, {d520:+.2f} %")
r47 = summary_row(F, S47[:, 0] / CORES["gap047"]["P"][:, 0])
check(r47["a2"] - r47["a2_ci"] < 0 < r47["a2"],
      "0.47 mm, combined variant, 20 C: the 95 % interval of da2 contains zero",
      f"{r47['a2']:.4f} +- {r47['a2_ci']:.4f}")
m47 = CORES["gap047"]["B"] / (4e-7 * np.pi * H47[:, 0])
check(221.0 < m47.min() and m47.max() < 226.5,
      "0.47 mm, combined variant, 20 C: B_max/(mu0 H) 222 to 226",
      f"{m47.min():.1f} to {m47.max():.1f}")
q47 = S47[:, 5] / CORES["gap047"]["S"][:, 5]
check(abs(q47.min() - 2.59) < 0.006 and abs(q47.max() - 5.19) < 0.006,
      "0.47 mm, combined variant, 120 C: 2.59 to 5.19 times the archived values",
      f"{q47.min():.3f} to {q47.max():.3f}")
d05, d15, d520, d1520 = (100.0 * (S47[b, 5] / S47[a, 5] - 1.0)
                         for a, b in ((1, 3), (2, 3), (3, 6), (5, 6)))
check(abs(d05 - 22.2) < 0.06 and abs(d15 - 12.4) < 0.06 and abs(d520 + 28.0) < 0.06
      and abs(d1520 - 1.4) < 0.06,
      "0.47 mm, combined variant, 120 C: 22.2 % rise from 500 Hz and 12.4 % from 1 kHz to 5 kHz, "
      "28.0 % fall from 5 to 20 kHz",
      f"{d05:+.2f} %, {d15:+.2f} %, {d520:+.2f} %, 15 to 20 kHz {d1520:+.2f} %")
r47 = summary_row(F, S47[:, 5] / CORES["gap047"]["P"][:, 5])
check(r47["a2"] - r47["a2_ci"] < 0 < r47["a2"],
      "0.47 mm, combined variant, 120 C: the 95 % interval of da2 contains zero",
      f"{r47['a2']:.4f} +- {r47['a2_ci']:.4f}")
# 0.3 mm core mesh, combined variant
m03 = {d["i"]: d["sigma"] for d in json.load(open(
    SENS_DIR / "results" / "gap047_nlfluxb_core0.3.json")) if d["j"] == 0}
c03 = {i: 100.0 * (v / S47[i, 0] - 1.0) for i, v in sorted(m03.items())}
exp = {0: -5.2, 2: -5.2, 3: -5.1, 6: -7.1}
check(sorted(c03) == sorted(exp) and all(abs(c03[i] - exp[i]) < 0.06 for i in exp),
      "0.47 mm, combined variant, 20 C, 0.3 mm core mesh: -5.2 % at 50 Hz, -5.2 % at 1 kHz, -5.1 % at 5 kHz, -7.1 % at 20 kHz",
      ", ".join(f"{v:+.2f} %" for v in c03.values()))
d520 = 100.0 * (m03[6] / m03[3] - 1.0)
check(abs(d520 + 34.2) < 0.06,
      "0.47 mm, combined variant, 20 C, 0.3 mm core mesh: 34.2 % fall from 5 to 20 kHz",
      f"{d520:+.2f} %")
d15 = 100.0 * (m03[3] / m03[2] - 1.0)
check(abs(d15 + 21.9) < 0.06,
      "0.47 mm, combined variant, 20 C, 0.3 mm core mesh: 21.9 % fall from 1 to 5 kHz",
      f"{d15:+.2f} %")
h03 = {d["i"]: d["sigma"] for d in json.load(open(
    SENS_DIR / "results" / "gap047_nlfluxb_core0.3.json")) if d["j"] == 5}
c03 = {i: 100.0 * (v / S47[i, 5] - 1.0) for i, v in sorted(h03.items())}
exp = {6: -8.4}
check(sorted(c03) == sorted(exp) and all(abs(c03[i] - exp[i]) < 0.06 for i in exp),
      "0.47 mm, combined variant, 120 C, 0.3 mm core mesh: -8.4 % at 20 kHz",
      ", ".join(f"{v:+.2f} %" for v in c03.values()))
# end of the 0.3 mm core mesh
# review checks
bd = []
for core, name, Sc, js in (("full", "ungapped", None, range(len(T))),
                           ("gap047", "0.47 mm", S47, (0, 5))):
    if Sc is None:
        Sc = np.full((len(F), len(T)), np.nan)
        for d in json.load(open(SENS_DIR / "results" / "axisymmetric_nlfluxb.json")):
            Sc[d["i"], d["j"]] = d["sigma"]
    for j in js:
        y = np.log(Sc[:, j] / CORES[core]["P"][:, j])
        X = np.vstack([xl, np.ones_like(xl)]).T
        b, r2 = np.linalg.lstsq(X, y, rcond=None)[:2]
        ci = 2.5706 * np.sqrt(float(r2[0]) / 5.0 / np.sum((xl - xl.mean()) ** 2))
        bd.append((b[0] + 2.0, ci))
check(all(v - c > 0 and v > 0.08 for v, c in bd) and max(v for v, c in bd[:6]) < 0.105
      and abs(bd[6][0] - 0.19) < 0.006 and abs(bd[7][0] - 0.25) < 0.006,
      "combined variant: the deviation from the consistency relation is resolved from zero "
      "in all eight columns", ", ".join(f"{v:.3f} +- {c:.3f}" for v, c in bd))
est = json.load(open(SENS_DIR / "results" / "loss_sensitivity.json"))[
    "combined_variant_estimates_by_frequency_index"]["gap047"]
s05, s1, s5, s20 = (float(np.mean(est[k])) for k in ("1", "2", "3", "6"))
# standard uncertainty of the loss at fixed B, 1 % criteria (docs, section 9)
u1 = float(np.sqrt((3.5) ** 2 + (1.0 / np.sqrt(3.0)) ** 2
                   + (2.0 / np.sqrt(3.0)) ** 2 + (0.4 / np.sqrt(3.0)) ** 2))
Ur = [2.0 * u1 * np.hypot(1.0 / a, 1.0 / b) for a, b in ((s1, s5), (s5, s20), (s05, s5))]
check([round(v) for v in Ur] == [16, 13, 17],
      "0.47 mm, combined variant: expanded uncertainties 16, 13 and 17 % of the ratios "
      "1 to 5 kHz, 5 to 20 kHz and 500 Hz to 5 kHz",
      ", ".join(f"{v:.1f} %" for v in Ur))
import csv                                              # noqa: E402
Harch = np.loadtxt(CASE["gap047"] / "res_step_HT.txt")
dh = [100.0 * (float(q["H_iterated_A_per_m"])
               / Harch[list(F).index(float(q["f_Hz"])), list(T).index(float(q["T_C"]))]
               - 1.0)
      for q in csv.DictReader(open(ROOT / "results" / "sigma_eff_iterated.csv"))
      if q["core"] == "gap047"]
check(len(dh) == 42 and -6.7 < min(dh) and max(dh) < -0.4,
      "0.47 mm, iterated permeability: H is 0.4 to 6.7 % below the archived one",
      f"{min(dh):+.2f} to {max(dh):+.2f} %")
# end of the review checks
mf = np.genfromtxt(SENS_DIR / "results" / "axisymmetric_mean_flux.csv", delimiter=",",
                   names=True, dtype=None, encoding="ascii")
check(np.allclose([float(v) for v in mf["mean_B_over_Bmax"]],
                  [1.15, 1.26, 1.20, 1.27], atol=0.006),
      "ungapped, 20 C: mean |B| over the core window 1.15 and 1.26 (initial), 1.20 "
      "and 1.27 B_max (iterated) at 50 Hz and 20 kHz")

# ------------------------------------------------------------------ verdict
print("\n" + "=" * 74)
if failures:
    print(f"{len(failures)} check(s) FAILED:")
    for f in failures:
        print(f"  - {f}")
    sys.exit(1)
print(f"All checks passed. {len(notes)} note(s) on the archive.")
