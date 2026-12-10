"""One sticking coefficient with scatter between profiles: a random-effects reading of the joint fit.

joint_fit.py asks whether one value of s serves every profile within each profile's own residual error. Repeat scans of one
sample and the two instruments on one sample differ by more than that error (sample 11: reflectometry and EDS a factor of about
ten apart; the eight scans of sample 8 a factor of about 1.5), so the question here is the one a scatter of that kind calls
for: profile p has its own value s_p, and ln s_p is normal around ln s_m + beta (f_p - mean f) with spread tau. s_m is the
median of the values (the geometric mean), beta the trend of ln s with the filled fraction (zero for one process, whatever the
filling, if the model is right), tau the scatter between profiles in ln s.

Likelihood: profile p enters through its own -2 ln L_p(s) of joint_fit.py (n_eff ln MSE on the grid of 81 values from 0.002
to 0.2), integrated over the normal density of ln s_p. Above 0.2 the single-exposure front is a step at the resolution of the
profiles and L_p is held at its value at 0.2 up to s = 1; below 0.002 it is held at its value at 0.002 down to 2e-4. tau = 0
returns the single-value fit of joint_fit.py. 95 % intervals: -2 ln L within 3.84 of its minimum, profiled over the other
parameters. Analyses: the main set of joint_fit.py (29 profiles at 300 C); profiles of one sample combined (summed -2 ln L);
n_eff halved; leave one sample out (smallest lower limit); EDS only; Yim reflectometry only; the eight scans of sample 8; the
Yim runs at the standard recipe and layout; and, from narrowing_strength.py, the narrowing at 0.9 and 1.1 of the measured
filling.
Also the power of the prediction test of joint_fit.py: how many profiles outside the low-filling set accept each of a range of
fixed values (figures/prediction_power.csv).
  PYTHONPATH=src .venv/bin/python docs/paper/random_effects.py  -> figures/random_effects_summary.csv, random_effects_profiles.csv,
                                                                  prediction_power.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as jf
F = jf.F; SG = jf.SG; U0 = np.log(SG); D = U0[1] - U0[0]
U = np.r_[U0[0] - D * np.arange(40, 0, -1), U0, U0[-1] + D * np.arange(1, 29)]                 # support 2e-4 to 1 in steps of the grid
C = np.arange(U[0], U[-1] + 1e-9, D / 2); TAU = np.r_[0.0, np.geomspace(0.05, 3.0, 60)]; BETA = np.arange(-20.0, 20.01, 0.5)
MAIN = ["Yim 2020 EDS", "Yim 2020 reflectometry", "Yim 2020 sample 8 single scans", "Ylilammi 2018", "Gao 2015", "Second reactor", "Haimi 2021"]
NONSTANDARD = {"yim01_refl", "yim03_refl", "yim13_refl", "yim15_refl", "yim16_refl"}                 # v1a, v2a layouts; 0.2 s pulse; 1 s and 10 s purge


def sample(pid):
    if pid.startswith("yim08_scan"): return "Yim8"
    if pid.startswith("yim_eds_"): return {"250": "Yim10", "500": "Yim2", "1000": "Yim11"}[pid.split("_")[2]]
    if pid.startswith("yim") and pid.endswith("_refl"): return "Yim" + str(int(pid[3:5]))
    if pid.startswith("haimi2021_A"): return "HaimiA"
    return pid


def weights(L):
    """exp(-(L - min)/2) on the extended support (held constant beyond the simulated range)."""
    L = np.asarray(L, float); ok = np.isfinite(L); Lf = np.interp(U0, U0[ok], L[ok]); w0 = np.exp(-(Lf - Lf.min()) / 2)
    return np.r_[np.full(40, w0[0]), w0, np.full(28, w0[-1])]


def table(w):
    """T[c, tau] = integral of w(u) N(u; c, tau) du on the support; tau = 0 is w at c."""
    T = np.empty((len(C), len(TAU))); T[:, 0] = np.interp(C, U, w)
    for j, t in enumerate(TAU[1:], 1):
        K = np.exp(-0.5 * ((U[None, :] - C[:, None]) / t) ** 2) / (t * np.sqrt(2 * np.pi)) * D; T[:, j] = K @ w
    return np.maximum(T, 1e-300)


def fit(Ws, fs):
    """Ws: weights per profile; fs: filled fractions. Returns the summary of the model without and with the trend beta."""
    Ts = [table(w) for w in Ws]; x = np.asarray(fs) - np.mean(fs); mu = C[(C >= np.log(1e-3)) & (C <= np.log(0.6))]
    A = np.zeros((len(mu), len(TAU)))                                                            # beta = 0
    for T in Ts: A += -2 * np.log(np.array([np.interp(mu, C, T[:, j]) for j in range(len(TAU))]).T)
    B = np.zeros((len(mu), len(BETA), len(TAU)))                                                 # beta free
    for T, xp in zip(Ts, x):
        for j in range(len(TAU)): B[:, :, j] += -2 * np.log(np.interp(mu[:, None] + BETA[None, :] * xp, C, T[:, j]))
    i, j = np.unravel_index(np.argmin(A), A.shape); pm = A.min(1); pt = A.min(0); ok_m = mu[pm <= A.min() + 3.84]; ok_t = TAU[pt <= A.min() + 3.84]
    pb = B.min((0, 2)); ok_b = BETA[pb <= B.min() + 3.84]; ib = int(np.argmin(pb)); m0 = int(np.argmin(A[:, 0])); mb, _, tb = np.unravel_index(np.argmin(B), B.shape)
    return dict(s_median=float(np.exp(mu[i])), s_lo95=float(np.exp(ok_m.min())), s_hi95=float(np.exp(ok_m.max())), tau=float(TAU[j]), tau_lo95=float(ok_t.min()), tau_hi95=float(ok_t.max()),
                factor_1sd=float(np.exp(TAU[j])), s_single=float(np.exp(mu[m0])), dev_tau0=round(float(A[:, 0].min() - A.min()), 1), misfit_single=round(float(A[:, 0].min()), 1),
                beta=float(BETA[ib]), beta_lo95=float(ok_b.min()), beta_hi95=float(ok_b.max()), dev_beta0=round(float(A.min() - B.min()), 1), s_trend_at_mean_f=float(np.exp(mu[mb])), tau_trend=float(TAU[tb]), f_mean=float(np.mean(fs)),
                s_at_low_open=bool(ok_m.min() <= mu.min() + 1e-9), s_at_high_open=bool(ok_m.max() >= np.log(0.2)), beta_at_edge=bool(ok_b.min() <= BETA[0] or ok_b.max() >= BETA[-1]))


def curves(path, kfilter=None):
    V = pd.read_csv(F / path)
    if kfilter is not None: V = V[np.isclose(V.k, kfilter)]
    e = V[V.inst != "optical"].copy(); e["smear"] = "15um"; V = pd.concat([V, e], ignore_index=True)
    if "narrowing" not in V: V["narrowing"] = True
    out = {}
    for key, g in V.groupby(["family", "narrowing", "smear", "window"]):
        bad = set(g[g.kernel_short].id) | {i for i, h in g.groupby("id") if h.s.max() < 0.2}; P = {}
        for pid, h in g.groupby("id"):
            if pid in bad: continue
            L, neff, h = jf.curve(h); fcol = "fill_meas" if "fill_meas" in h else "fill_measured"
            P[pid] = dict(L=L, neff=neff, group=h.group.iloc[0], inst=h.inst.iloc[0], fill=float(h[fcol].iloc[0]))
        out[key] = (P, sorted(bad))
    return out


def run():
    rows, prof = [], []
    def add(key, analysis, P, ids, scale=1.0, combine=False, note=""):
        if combine:
            S = {}
            for i in ids: S.setdefault(sample(i), []).append(i)
            Ws = [weights(np.sum([P[i]["L"] for i in v], 0) * scale) for v in S.values()]; fs = [np.mean([P[i]["fill"] for i in v]) for v in S.values()]; n = len(S)
        else:
            Ws = [weights(P[i]["L"] * scale) for i in ids]; fs = [P[i]["fill"] for i in ids]; n = len(ids)
        if n < 2: return None
        r = fit(Ws, fs); rows.append(dict(family=key[0], narrowing=key[1], smear=key[2], window=key[3], analysis=analysis, units=n, note=note, **r)); return r
    main = curves("joint_fit_curves.csv")
    for key, (P, bad) in main.items():
        ids = [i for i in P if P[i]["group"] in MAIN]
        r = add(key, "main", P, ids, note=("left out: " + " ".join(b for b in bad if not b.startswith(("arts", "haimi2021_A_epma")) and "gpc" not in b)) if bad else "")
        add(key, "one value per sample", P, ids, combine=True); add(key, "n_eff halved", P, ids, scale=0.5)
        add(key, "EDS only", P, [i for i in ids if P[i]["group"] == "Yim 2020 EDS"]); add(key, "Yim reflectometry only", P, [i for i in ids if P[i]["group"] == "Yim 2020 reflectometry"])
        add(key, "sample 8 scans only", P, [i for i in ids if P[i]["group"] == "Yim 2020 sample 8 single scans"])
        add(key, "Yim standard runs only", P, [i for i in ids if P[i]["group"].startswith("Yim") and i not in NONSTANDARD])
        lo = []
        for smp in sorted({sample(i) for i in ids}):
            q = [i for i in ids if sample(i) != smp]; rr = fit([weights(P[i]["L"]) for i in q], [P[i]["fill"] for i in q]); lo.append((rr["s_lo95"], rr["s_median"], smp))
        m = min(lo); rows.append(dict(family=key[0], narrowing=key[1], smear=key[2], window=key[3], analysis="leave one sample out (smallest lower limit)", units=len(ids) - 1, note=f"without {m[2]}", s_median=m[1], s_lo95=m[0]))
        for i in P:                                                                              # per-profile values, all profiles including the same-specimen EPMA check
            s, l, h, nl, nu = jf.interval(P[i]["L"])
            prof.append(dict(family=key[0], narrowing=key[1], smear=key[2], window=key[3], id=i, sample=sample(i), group=P[i]["group"], inst=P[i]["inst"], fill=round(P[i]["fill"], 3), n_eff=round(P[i]["neff"], 1),
                             s_best=float(f"{s:.3g}"), s_lo95=float(f"{l:.3g}"), s_hi95=float(f"{h:.3g}"), no_lower_limit=nl, no_upper_limit=nu, in_main_set=P[i]["group"] in MAIN))
    for k in (0.9, 1.1):
        for key, (P, bad) in curves("narrowing_strength_curves_measured.csv", k).items():
            add(key, f"narrowing {k} of the measured filling", P, [i for i in P if P[i]["group"] in MAIN])
    pw = []                                                                                      # what the prediction test of joint_fit.py can tell apart: profiles outside the
    LOW = {"yim09_refl", "yim_eds_250_left", "yim_eds_250_right"}                                 # low-filling set that accept a fixed s, for a range of s
    for key, (P, bad) in main.items():
        ids = [i for i in P if P[i]["group"] in MAIN and i not in LOW]
        for sv in (0.004, 0.006, 0.01, 0.02, 0.03, 0.06, 0.1, 0.2):
            j = int(np.argmin(abs(SG - sv))); acc = sum(float(P[i]["L"][j] - np.nanmin(P[i]["L"])) <= 3.84 for i in ids if np.isfinite(P[i]["L"][j]))
            pw.append(dict(family=key[0], narrowing=key[1], smear=key[2], window=key[3], s=float(f"{SG[j]:.3g}"), tested=len(ids), accepted=acc))
    pd.DataFrame(pw).to_csv(F / "prediction_power.csv", index=False)
    R = pd.DataFrame(rows)
    for c in ("s_median", "s_lo95", "s_hi95", "s_single", "tau", "tau_lo95", "tau_hi95", "factor_1sd", "s_trend_at_mean_f", "tau_trend", "f_mean"): R[c] = [float(f"{v:.3g}") if pd.notna(v) else v for v in R[c]]
    R.to_csv(F / "random_effects_summary.csv", index=False); pd.DataFrame(prof).to_csv(F / "random_effects_profiles.csv", index=False)
    pd.set_option("display.width", 260); pd.set_option("display.max_rows", 300)
    print(R[R.analysis == "main"].drop(columns=["note", "beta_at_edge"]).to_string(index=False))


if __name__ == "__main__":
    run()
