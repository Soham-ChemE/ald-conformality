"""Same-specimen check outside the joint set: specimen A of Haimi et al. (2021), 1080 cycles, by ED-EPMA (Fig. 8 of that work,
digitised: data/lhar_profiles/haimi2021_fig8_A_xray.csv) and by reflectometry (the profile of the joint set). Each is fitted
alone with the machinery of joint_fit.py (stated spot; both transport models; both windows) at a narrowing strength k of 0.9,
1.0 and 1.1 times the filled fraction from measured inputs (joint_fit.fill_measured). Reports the rms of the best fit and the
interval of s at each k.
  PYTHONPATH=src .venv/bin/python docs/paper/haimi_epma_check.py   -> figures/haimi_epma_check.csv
"""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as jf
IDS = ("haimi2021_A_epma", "haimi2021_A_opt"); KS = (0.9, 1.0, 1.1)


def task(t):
    p, fam, w, k = t; q = dict(p); q["fill_meas"] = k * p["fill_meas"]; rows = jf.one((q, fam, True, "stated", w))
    for r in rows: r["k"] = k
    return rows


if __name__ == "__main__":
    P = {p["id"]: p for p in jf.profiles()}; T = [(P[i], fam, w, k) for i in IDS for fam in ("hydraulic", "gas") for w in jf.WINDOWS for k in KS]
    with Pool(8) as pool: D = pd.DataFrame(sum(pool.map(task, T), []))
    out = []
    for (pid, fam, w, k), g in D.groupby(["id", "family", "window", "k"]):
        if g.kernel_short.any(): out.append(dict(id=pid, family=fam, window=w, k=k, kernel_short=True)); continue
        L, neff, g = jf.curve(g); s, lo, hi, nl, nu = jf.interval(L)
        out.append(dict(id=pid, inst=g.inst.iloc[0], family=fam, window=w, k=k, fill_used=round(k * P[pid]["fill_meas"], 3), kernel_short=False, rms_best=round(float(np.sqrt(g.mse.min())), 4),
                        s_best=float(f"{s:.3g}"), s_lo95=float(f"{lo:.3g}"), s_hi95=float(f"{hi:.3g}"), no_lower_limit=nl, no_upper_limit=nu))
    R = pd.DataFrame(out); R.to_csv(jf.F / "haimi_epma_check.csv", index=False); pd.set_option("display.width", 220); print(R.to_string(index=False))
