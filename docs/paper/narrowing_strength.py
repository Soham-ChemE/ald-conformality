"""The joint fit with the strength of channel narrowing as one free dial for all profiles.

joint_fit.py tests one s for all profiles with the depth axis stretched over the measured filled fraction f (eq 1, k = 1) or
not at all (fixed gap, k = 0). Here the stretch width is k f, with one k for all profiles, k from 0.5 to 1.1; everything else
(kernels, windows, smear, exposure, scale and floor per profile, n_eff from the residual correlation, -2 ln L = n_eff ln MSE)
is joint_fit.py unchanged, except that each profile keeps one n_eff (from its best fit over all k and s) so that
-2 ln L can be compared across k. For each variant: -2 ln L summed over the 29 profiles at 300 C as a function of (s, k), the best
(s, k), the 95 % range of k (profiled over s) and the p of one value of s at each k (misfit chi^2 on N - 1 degrees of freedom,
as in joint_fit.py; N - 2 at the best k).
  PYTHONPATH=src .venv/bin/python docs/paper/narrowing_strength.py run      -> figures/narrowing_strength_curves.csv
  PYTHONPATH=src .venv/bin/python docs/paper/narrowing_strength.py analyse  -> figures/narrowing_strength.csv, narrowing_strength_summary.csv
With "measured" as a second argument, k scales the filled fraction from measured inputs instead of the published ones: the ALD
film is the published thickness less the 1.9 nm native-oxide offset (Ylilammi's value already has it removed), and the gap of
the Yim 2020 chips is the measured 519 nm (other sources keep the nominal gap); outputs carry the suffix _measured.
"""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as jf
F = jf.F; MEAS = len(sys.argv) > 2 and sys.argv[2] == "measured"; SUF = "_measured" if MEAS else ""
# measured inputs: steps of 0.025 between 0.85 and 1.05, where both models have their best k (a 0.1 grid set the 95 % range by its own spacing)
KS = (0.7, 0.8, 0.85, 0.875, 0.9, 0.925, 0.95, 0.975, 1.0, 1.025, 1.05, 1.1, 1.2) if MEAS else (0.5, 0.6, 0.7, 0.8, 0.9, 1.1)
SETS = {"all": "MAIN", "EDS": ["Yim 2020 EDS"], "Yim reflectometry": ["Yim 2020 reflectometry"], "sample 8 scans": ["Yim 2020 sample 8 single scans"],
        "all optical": ["Yim 2020 reflectometry", "Yim 2020 sample 8 single scans", "Ylilammi 2018", "Gao 2015", "Second reactor", "Haimi 2021"]}
MAIN = ["Yim 2020 EDS", "Yim 2020 reflectometry", "Yim 2020 sample 8 single scans", "Ylilammi 2018", "Gao 2015", "Second reactor", "Haimi 2021"]


def fill_measured(p):
    return p["fill_meas"]          # joint_fit.fill_measured (identical for the 29 profiles to the inline version used for the earlier run)


def task(t):
    p, fam, smear, wend, k = t; q = dict(p); q["fill"] = q["fill_meas"] = k * (fill_measured(p) if MEAS else p["fill"])   # joint_fit.setup reads fill_meas (fixed 2026-12-10: only fill was scaled)
    rows = jf.one((q, fam, True, smear, wend))
    for r in rows: r["k"] = k; r["fill_published"] = round(p["fill"], 3); r["fill_measured"] = round(fill_measured(p), 3)
    return rows


def run():
    P = [p for p in jf.profiles() if p["group"] in MAIN]
    T = [(p, fam, sm, w, k) for k in KS for p in P for fam in ("hydraulic", "gas") for sm in (("stated", "15um") if p["inst"] == "optical" else ("stated",)) for w in jf.WINDOWS]
    print(len(P), "profiles,", len(T), "tasks", flush=True); out = []
    with Pool(8) as pool:
        for i, r in enumerate(pool.imap_unordered(task, T, chunksize=1)):
            out += r
            if i % 50 == 0: print(i, "of", len(T), flush=True)
    pd.DataFrame(out).to_csv(F / f"narrowing_strength_curves{SUF}.csv", index=False); print("written", len(out))


def analyse():
    from scipy.stats import chi2 as C
    A = pd.read_csv(F / f"narrowing_strength_curves{SUF}.csv")
    J = pd.read_csv(F / "joint_fit_curves.csv"); J = J[J.group.isin(MAIN)].copy(); J["k"] = np.where(J.narrowing, 1.0, 0.0)
    if MEAS: J = J[~J.narrowing]                                   # k = 1 of the published inputs is not k = 1 here; the fixed gap is the same
    D = pd.concat([A, J], ignore_index=True); e = D[D.inst != "optical"].copy(); e["smear"] = "15um"; D = pd.concat([D, e], ignore_index=True)
    out = []
    for (fam, smear, wend), V in D.groupby(["family", "smear", "window"]):
        # one profile set for every k: drop a profile wherever its kernel is short or partial at any k
        bad = set(V[V.kernel_short].id) | {i for (i, k), g in V.groupby(["id", "k"]) if g.s.max() < 0.2}
        ids = sorted(set(V.id) - bad)
        # one n_eff per profile for every k (from its best fit over all k and s): -2 ln L of different k are then comparable
        NE = {pid: max(g.n_points.iloc[0] / g.block.loc[g.mse.idxmin()], 3.0) for pid, g in V[V.id.isin(ids)].groupby("id")}
        for k, W in V.groupby("k"):
            Cs = {}
            for pid, g in W[W.id.isin(ids)].groupby("id"):
                g = g.sort_values("s"); Cs[pid] = (NE[pid] * np.interp(np.log(jf.SG), np.log(g.s.values), np.log(g.mse.values), left=np.nan, right=np.nan), NE[pid])
            if len(Cs) != len(ids): continue
            grp = W.drop_duplicates("id").set_index("id").group
            for name, groups in SETS.items():
                ii = [i for i in Cs if grp[i] in (MAIN if groups == "MAIN" else groups)]
                if len(ii) < 2: continue
                T = np.sum([Cs[i][0] for i in ii], 0); s, lo, hi, nolow, noup = jf.interval(T); j = int(np.nanargmin(T))
                dev = {i: float(Cs[i][0][j] - np.nanmin(Cs[i][0])) for i in ii}
                out.append(dict(set=name, family=fam, smear=smear, window=wend, k=k, profiles=len(ii), left_out=" ".join(sorted(bad)) if name == "all" else "", s_joint=float(f"{s:.3g}"), s_lo95=float(f"{lo:.3g}"), s_hi95=float(f"{hi:.3g}"),
                                m2lnL=round(float(T[j]), 1), misfit_chi2=round(sum(dev.values()), 1), profiles_rejecting_95=sum(v > 3.84 for v in dev.values()), worst=max(dev, key=dev.get), worst_dev=round(max(dev.values()), 1)))
    R = pd.DataFrame(out); R["dev_k"] = (R.m2lnL - R.groupby(["set", "family", "smear", "window"]).m2lnL.transform("min")).round(1)
    R["p_one_value"] = [float(f"{C.sf(c, p - 1):.2g}") for c, p in zip(R.misfit_chi2, R.profiles)]; R.to_csv(F / f"narrowing_strength{SUF}.csv", index=False); S = []
    for key, g in R.groupby(["set", "family", "smear", "window"]):
        g = g.sort_values("k"); b = g.loc[g.m2lnL.idxmin()]; ks = np.linspace(g.k.min(), g.k.max(), 221); L = np.interp(ks, g.k, g.dev_k); ok = ks[L <= 3.84]
        S.append(dict(set=key[0], family=key[1], smear=key[2], window=key[3], profiles=int(b.profiles), k_best=b.k, k_lo95=round(float(ok.min()), 2), k_hi95=round(float(ok.max()), 2), s_at_k_best=b.s_joint, s_lo95=b.s_lo95, s_hi95=b.s_hi95,
                      p_at_k_best=float(f"{C.sf(b.misfit_chi2, b.profiles - 2):.2g}"), dev_k1=float(g[g.k == 1.0].dev_k.iloc[0]), p_k1=float(g[g.k == 1.0].p_one_value.iloc[0]), dev_k0=float(g[g.k == 0.0].dev_k.iloc[0]), dev_kmax=float(g[g.k == g.k.max()].dev_k.iloc[0])))
    S = pd.DataFrame(S); S.to_csv(F / f"narrowing_strength_summary{SUF}.csv", index=False); pd.set_option("display.width", 250); print(S.to_string(index=False))
    print(R[R.set == "all"][["family", "smear", "window", "k", "profiles", "s_joint", "s_lo95", "s_hi95", "dev_k", "misfit_chi2", "p_one_value", "worst", "worst_dev"]].to_string(index=False))


if __name__ == "__main__":
    {"run": run, "analyse": analyse}[sys.argv[1]]()
