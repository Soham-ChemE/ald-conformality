"""Three checks of the random-effects reading of random_effects.py, for every variant with the narrowing gap.
  1. support: the likelihood of each profile is held constant from the end of the simulated range (s = 0.2) up to s = 1;
     here the support ends at 0.2 instead.
  2. the three fronts above the steepest front (the two EDS channels at 500 cycles and the 500-cycle scan of the second
     reactor) left out.
  3. only the profiles whose own 95 % interval has an upper limit below 0.2.
Also counts, profile by profile with s free, which gap has the lower rms residual (figures/joint_fit_profiles.csv).
A fourth check, for both gaps: the trend of the ten reflectometry profiles of Yim et al. (2020) alone, with the profile at
each end of their filling range left out (sample 9, f = 0.05; sample 11, f = 0.38).
Writes figures/random_effects_checks.csv, figures/gap_rms_comparison.csv and figures/reflectometry_trend_check.csv.
  PYTHONPATH=src .venv/bin/python docs/paper/random_effects_checks.py"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "docs/paper"))
import random_effects as re
F = ROOT / "figures"; ABOVE = {"yim_eds_500_left", "yim_eds_500_right", "second_reactor_500"}


def w_trunc(L):
    w = re.weights(L); w[-28:] = 0.0; return w


def run():
    rows = []; refl = []; C = re.curves("joint_fit_curves.csv")
    for key, (P, bad) in C.items():
        q0 = [i for i in P if P[i]["group"] == "Yim 2020 reflectometry"]
        for tag, q in (("all", q0), ("without sample 9", [i for i in q0 if i != "yim09_refl"]), ("without sample 11", [i for i in q0 if i != "yim11_refl"])):
            r = re.fit([re.weights(P[i]["L"]) for i in q], [P[i]["fill"] for i in q])
            refl.append(dict(family=key[0], narrowing=key[1], smear=key[2], window=key[3], subset=tag, units=len(q), s_median=float(f"{r['s_median']:.3g}"), beta=r["beta"], beta_lo95=r["beta_lo95"], beta_hi95=r["beta_hi95"]))
    pd.DataFrame(refl).to_csv(F / "reflectometry_trend_check.csv", index=False)
    for key, (P, bad) in C.items():
        if not key[1]: continue
        ids = [i for i in P if P[i]["group"] in re.MAIN]
        def go(tag, q, wf=re.weights):
            r = re.fit([wf(P[i]["L"]) for i in q], [P[i]["fill"] for i in q])
            rows.append(dict(family=key[0], smear=key[2], window=key[3], analysis=tag, units=len(q), **{c: float(f"{r[c]:.3g}") for c in ("s_median", "s_lo95", "s_hi95", "tau", "beta", "beta_lo95", "beta_hi95")}))
        go("main", ids); go("support ends at 0.2", ids, w_trunc); go("without the three fronts above the limit", [i for i in ids if i not in ABOVE])
        go("profiles with an upper limit only", [i for i in ids if not re.jf.interval(P[i]["L"])[4]])
    R = pd.DataFrame(rows); R.to_csv(F / "random_effects_checks.csv", index=False)
    J = pd.read_csv(F / "joint_fit_profiles.csv"); M = set(pd.read_csv(F / "random_effects_profiles.csv").query("in_main_set").id); J = J[J.id.isin(M) & ~J.kernel_too_short]; out = []
    for key, g in J.groupby(["family", "smear", "window"]):
        a = g[g.narrowing].set_index("id").rms_best; b = g[~g.narrowing].set_index("id").rms_best; q = (a / b).dropna()
        out.append(dict(family=key[0], smear=key[1], window=key[2], profiles=len(q), narrowing_lower_by_5pct=int((q < 0.95).sum()), fixed_lower_by_5pct=int((q > 1.05).sum()), within_5pct=int(((q >= 0.95) & (q <= 1.05)).sum()), median_ratio=round(float(q.median()), 3)))
    G = pd.DataFrame(out); G.to_csv(F / "gap_rms_comparison.csv", index=False)
    pd.set_option("display.width", 250); print(R.to_string(index=False)); print(G.to_string(index=False))


if __name__ == "__main__":
    run()
