"""Does a precursor-mediated adsorption step reconcile the channel and the planar sticking coefficients of TMA? (post hoc)

Kisliuk sticking: S(theta) = S0 (1 - theta) / (1 - (1 - K) theta). K = 1 is the Langmuir step of the article. K < 1 is a
precursor state: a molecule that lands on a filled site can still find an empty one, so the sticking stays near S0 until the
surface is nearly full. K > 1 makes the sticking fall faster than 1 - theta.

  kernels  single-exposure coverage of the hydraulic model with this sticking law, for K in KS and S0 on 21 values from 0.002
           to 0.2. Same equations, grid, boundary conditions, exposure ladder and number of steps as the hydraulic kernels
           of mechanism_test.py (aldconf.simulate_exposures), written in units of the gap: n'' = (3/4) S(theta) n. For a gas
           density fixed over a step the coverage is advanced exactly: G(theta) = (1 - K) theta - K ln(1 - theta) grows by
           S0 n d tau, with tau = (vbar / 4) n0 t / N0 = 3241 per Pa s (TMA monomer, 573.15 K, 4e18 sites per m2). The K = 1
           kernel is compared with that of mechanism_test.py (difference printed).
  fit      the profiles of joint_fit.py fitted exactly as there (hydraulic model, narrowing gap, both spots, both windows)
           for each K -> figures/precursor_curves.csv
  summary  random-effects median of S0 for each K (random_effects.py), the three least-filled profiles, the summed minima of
           -2 ln L, and the planar value read with the same K -> figures/precursor_summary.csv, precursor_profiles.csv
  planar   what the planar uptake curves of Vandalon and Kessels (2019), Fig. 4, allow: data/planar/vandalon2019_fig4_tma.csv
           (points read from the vector drawing) -> figures/precursor_planar.csv

Planar conversion (exact, no fit). In steady growth the single 20 ms pulse reaches the fraction r of the rise. An exponential
reading gives S_exp X = -ln(1 - r), with X the number of collisions per site in the pulse; a Kisliuk surface needs
(1 - K) r - K ln(1 - r) = S0 X. The planar S0 for a given K is therefore S_exp [(1 - K) r - K ln(1 - r)] / [-ln(1 - r)], with
S_exp = 3.9e-3 (Vandalon and Kessels 2019, Table 1).
  PYTHONPATH=src .venv/bin/python docs/paper/precursor_kinetics.py kernels|fit|summary|planar
"""
import sys, io, contextlib
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.linalg import solve_banded
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(Path(__file__).parent)); F = ROOT / "figures"
with contextlib.redirect_stdout(io.StringIO()):
    import mechanism_test as mt, profile_fits as pf, joint_fit as jf, random_effects as re_
KS = (0.03, 0.1, 0.3, 1.0, 3.0); S0 = np.round(np.geomspace(0.002, 0.2, 21), 6)
TAU_PER_PAS = (np.sqrt(8 * 1.380649e-23 * 573.15 / (np.pi * 72.09 * 1.66053907e-27)) / 4) / (1.380649e-23 * 573.15 * 4e18)
ROWS = mt.HYD_ROWS[True]; E_LADDER = 90.0 * (np.arange(1, ROWS + 1) / ROWS) ** 2; SUB = mt.HYD_STEPS // ROWS; ZZ = np.arange(1200) + 0.5
S_PLANAR = 3.9e-3; LOW = ("yim09_refl", "yim_eds_250_left", "yim_eds_250_right")


def _gas(S):
    """Gas density over the mouth value for the sticking S per cell (cells of one gap; Dirichlet ghost at the mouth, closed end)."""
    N = len(S); diag = 2.0 + 0.75 * S; diag[-1] -= 1.0; diag[0] += 1.0
    ab = np.zeros((3, N)); ab[0, 1:] = -1.0; ab[1] = diag; ab[2, :-1] = -1.0; rhs = np.zeros(N); rhs[0] = 2.0
    return solve_banded((1, 1), ab, rhs)


def _advance(y, dG, K):
    """y = -ln(1 - theta) after G = (1 - K)(1 - e^-y) + K y has grown by dG (Newton)."""
    target = (1 - K) * (1 - np.exp(-y)) + K * y + dG; z = y + dG
    for _ in range(60):
        e = np.exp(-z); z_new = np.maximum(z - ((1 - K) * (1 - e) + K * z - target) / ((1 - K) * e + K), 0.0)
        if np.max(np.abs(z_new - z) / np.maximum(1.0, z_new)) < 1e-13: return z_new
        z = z_new
    return z


def kernel(s0, K, E=E_LADDER, sub=SUB):
    """Coverage on ZZ after each exposure of E (Pa s), marched cumulatively with `sub` steps per interval."""
    y = np.zeros(len(ZZ)); t_prev = 0.0; out = np.empty((len(E), len(ZZ)), dtype=np.float32)
    for i, e in enumerate(E):
        dt = (e * TAU_PER_PAS - t_prev) / sub
        for _ in range(sub):
            th = 1 - np.exp(-y); y = _advance(y, s0 * _gas(s0 * (1 - th) / np.maximum(1 - (1 - K) * th, 1e-300)) * dt, K)
        t_prev = e * TAU_PER_PAS; out[i] = 1 - np.exp(-y)
    return out


def planar(k, K, t):
    """Coverage of a flat surface under a constant flux: k = S0 x collisions per site and unit time."""
    return 1 - np.exp(-_advance(np.zeros_like(np.asarray(t, float)), k * np.asarray(t, float), K))


def _kern_one(a): return a[0], a[1], kernel(a[1], a[0])


def kernels():
    with Pool(8) as pool: R = pool.map(_kern_one, [(K, s) for K in KS for s in S0], chunksize=1)
    for K in KS: np.savez_compressed(F / f"precursor_kernel_K{K:g}.npz", E=E_LADDER, z=ZZ, s=S0, **{f"th_{s}": th for k, s, th in R if k == K})
    ref = mt.kernel("hyd_deep"); print("K = 1 against the kernel of mechanism_test.py, largest difference of the coverage:")
    for s in (0.004, 0.01, 0.025, 0.06): print(f"   s = {s}: {np.abs(kernel(s, 1.0) - ref[s][1]).max():.1e}")


_K = {}
def _load(K):
    if K not in _K:
        z = np.load(F / f"precursor_kernel_K{K:g}.npz"); _K[K] = {float(s): (z["E"], z[f"th_{s}"], z["z"]) for s in z["s"]}
    return _K[K]


def _task(a):
    K, p, smear, wend = a; pf.kern = lambda name: _load(K)        # every hydraulic profile uses the deep kernel (joint_fit.kernel_name)
    rows = jf.one((p, "hydraulic", True, smear, wend))
    for r in rows: r["K"] = K
    return rows


def fit():
    P = jf.profiles(); tasks = [(K, p, sm, w) for K in KS for p in P for sm in (("stated", "15um") if p["inst"] == "optical" else ("stated",)) for w in jf.WINDOWS]
    print(len(P), "profiles,", len(tasks), "tasks", flush=True); out = []
    with Pool(8) as pool:
        for i, r in enumerate(pool.imap_unordered(_task, tasks, chunksize=1)):
            out += r
            if i % 100 == 0: print(i, "tasks done", flush=True)
    pd.DataFrame(out).to_csv(F / "precursor_curves.csv", index=False); print("written", len(out), "rows")


def steady_growth():
    """Fraction of the rise reached by the 20 ms pulse of the steady-growth curve, and its time constant (ms)."""
    d = pd.read_csv(ROOT / "data/planar/vandalon2019_fig4_tma.csv", comment="#"); g = d[d.panel == "steady_growth"]; th0 = float(g.theta.iloc[0]); top = float(g.theta.iloc[2:].mean())
    r = (float(g.theta.iloc[1]) - th0) / (top - th0); return r, -20.0 / np.log(1 - r), th0, top


def summary():
    V0 = pd.read_csv(F / "precursor_curves.csv"); e = V0[V0.inst != "optical"].copy(); e["smear"] = "15um"; V0 = pd.concat([V0, e], ignore_index=True)
    r, tau_sg, _, _ = steady_growth(); yr = -np.log(1 - r); rows, prof = [], []
    for (K, smear, wend), g in V0.groupby(["K", "smear", "window"]):
        bad = set(g[g.kernel_short].id) | {i for i, h in g.groupby("id") if h.s.max() < 0.2}; P = {}
        for pid, h in g.groupby("id"):
            if pid in bad: continue
            L, neff, h = jf.curve(h); P[pid] = dict(L=L, group=h.group.iloc[0], fill=float(h.fill_meas.iloc[0]), neff=neff, lnmse=float(np.log(h.mse.min()))); s, lo, hi, nl, nu = jf.interval(L)
            prof.append(dict(K=K, smear=smear, window=wend, id=pid, group=h.group.iloc[0], fill=round(float(h.fill_meas.iloc[0]), 3), s_best=float(f"{s:.3g}"), s_lo95=float(f"{lo:.3g}"), s_hi95=float(f"{hi:.3g}"), no_upper_limit=nu, min_m2lnL=round(float(np.nanmin(L)), 1)))
        ids = [i for i in P if P[i]["group"] in re_.MAIN]; f = re_.fit([re_.weights(P[i]["L"]) for i in ids], [P[i]["fill"] for i in ids])
        T = np.sum([P[i]["L"] for i in ids if i in LOW], 0); sl, l3, h3, _, _ = jf.interval(T); gp = ((1 - K) * r + K * yr) / yr
        rows.append(dict(K=K, smear=smear, window=wend, profiles=len(ids), left_out=" ".join(sorted(b for b in bad if not b.startswith(("arts", "haimi2021_A_epma")) and "gpc" not in b)),
                         S0_median=float(f"{f['s_median']:.3g}"), S0_lo95=float(f"{f['s_lo95']:.3g}"), S0_hi95=float(f"{f['s_hi95']:.3g}"), tau=float(f"{f['tau']:.3g}"), S0_three_least_filled=float(f"{sl:.3g}"), lo3=float(f"{l3:.3g}"), hi3=float(f"{h3:.3g}"),
                         fit={i: (P[i]["neff"], P[i]["lnmse"]) for i in ids}, planar_factor=round(gp, 4), planar_S0=float(f"{S_PLANAR * gp:.3g}"), channel_over_planar=round(f["s_median"] / (S_PLANAR * gp), 2)))
    S = pd.DataFrame(rows)
    for (sm, w), g in S.groupby(["smear", "window"]):                    # misfit against K = 1: each profile's best -2 ln L, with the effective number of points of its K = 1 fit for every K
        ref = g[g.K == 1.0].iloc[0]; S.loc[g.index, "S0_over_K1"] = (g.S0_median / ref.S0_median).round(3)
        for j, row in g.iterrows():
            d = {i: ref.fit[i][0] * (row.fit[i][1] - ref.fit[i][1]) for i in ref.fit if i in row.fit}; S.loc[j, "d_m2lnL_vs_K1"] = round(sum(d.values()), 1); S.loc[j, "profiles_better_than_K1"] = sum(v < -3.84 for v in d.values()); S.loc[j, "profiles_worse_than_K1"] = sum(v > 3.84 for v in d.values())
    S = S.drop(columns=["fit"])
    S.to_csv(F / "precursor_summary.csv", index=False); Pf = pd.DataFrame(prof); Pf.to_csv(F / "precursor_profiles.csv", index=False)
    pd.set_option("display.width", 260); pd.set_option("display.max_columns", 30); print(f"steady growth: r = {r:.3f}, tau = {tau_sg:.1f} ms"); print(S.drop(columns=["left_out"]).to_string(index=False)); print("left out:", sorted(set(S.left_out)))
    q = Pf[(Pf.smear == "stated")].pivot_table(index=["window", "id"], columns="K", values="s_best"); print("per profile, stated spot: S0(K)/S0(K=1)")
    for K in KS: print(f"   K = {K}: range {np.nanmin(q[K] / q[1.0]):.2f} to {np.nanmax(q[K] / q[1.0]):.2f}, median {np.nanmedian(q[K] / q[1.0]):.2f}")


def planar_fit():
    from scipy.optimize import least_squares
    from scipy.stats import f as fdist
    d = pd.read_csv(ROOT / "data/planar/vandalon2019_fig4_tma.csv", comment="#"); c1 = d[d.panel == "cycle1"]; t, th = c1.t_ms.values[1:], c1.theta.values[1:]; n, npar = len(t), 3
    def fitK(K):
        q = least_squares(lambda p: p[1] * planar(p[0], K, t) - th, [0.03, 1.0], bounds=([1e-5, 0.5], [10, 1.5])); return q.x, float(np.sum(q.fun ** 2))
    Kg = np.geomspace(0.01, 30, 121); SS = np.array([fitK(K)[1] for K in Kg]); j = int(np.argmin(SS)); ok = Kg[SS <= SS[j] * (1 + fdist.ppf(0.95, 1, n - npar) / (n - npar))]
    x1, ss1 = fitK(1.0); rms1 = float(np.sqrt(ss1 / n)); rows = [dict(curve="cycle 1 on SiO2", quantity="best K", value=round(float(Kg[j]), 2)), dict(curve="cycle 1 on SiO2", quantity="K, lower 95 %", value=round(float(ok.min()), 2)), dict(curve="cycle 1 on SiO2", quantity="K, upper 95 %", value=round(float(ok.max()), 2)),
                                                           dict(curve="cycle 1 on SiO2", quantity="time constant of the Langmuir fit, ms", value=round(float(1 / x1[0]), 1))]
    for K in (0.03, 0.1, 0.3, 1.0, 3.0, 10.0): rows.append(dict(curve="cycle 1 on SiO2", quantity=f"rms at K = {K:g}", value=round(float(np.sqrt(fitK(K)[1] / n)), 4)))
    r, tau_sg, th0, top = steady_growth(); rows += [dict(curve="steady growth", quantity="fraction of the rise at 20 ms", value=round(r, 3)), dict(curve="steady growth", quantity="time constant, ms", value=round(tau_sg, 1))]
    g = d[d.panel == "steady_growth"]; rng = np.random.default_rng(20261216); taus = []                  # scatter of the points taken as the rms of the cycle-1 Langmuir fit
    for _ in range(4000):
        y = g.theta.values + rng.normal(0, rms1, len(g)); rr = (y[1] - y[0]) / (y[2:].mean() - y[0])
        if 0 < rr < 1: taus.append(-20.0 / np.log(1 - rr))
    lo, hi = np.percentile(taus, [2.5, 97.5]); rows += [dict(curve="steady growth", quantity="time constant, lower 95 % (point scatter of cycle 1), ms", value=round(float(lo), 1)), dict(curve="steady growth", quantity="time constant, upper 95 %, ms", value=round(float(hi), 1)),
                                                         dict(curve="steady growth", quantity="S_exp at the upper time constant", value=float(f"{S_PLANAR * tau_sg / hi:.2g}")), dict(curve="steady growth", quantity="S_exp at the lower time constant", value=float(f"{S_PLANAR * tau_sg / lo:.2g}"))]
    R = pd.DataFrame(rows); R.to_csv(F / "precursor_planar.csv", index=False); print(R.to_string(index=False))


if __name__ == "__main__":
    {"kernels": kernels, "fit": fit, "summary": summary, "planar": planar_fit}[sys.argv[1]]()
