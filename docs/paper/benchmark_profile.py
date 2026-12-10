"""The benchmark profile of Ylilammi et al. (2018), Fig. 6 (Al2O3, 500 cycles, 500 nm gap): what it says about the sticking
coefficient once the narrowing of the channel is included.

Ylilammi et al. fitted this profile with a model that narrows the gap cycle by cycle and obtained c = 0.00572 (their Table I,
rms 0.974 nm, four fitted parameters with reversible adsorption). The script places the profile against the steepest front
(1 - f/2)/(n f) and tabulates the rms of the forward models of this work, with and without narrowing, as a function of s at
the best exposure for each s (window to 0.3 and to 0.1 of the plateau).
  .venv/bin/python docs/paper/benchmark_profile.py   -> figures/benchmark_profile.csv, figures/benchmark_profile_rms.csv
"""
import sys, io, contextlib
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(Path(__file__).parent)); F = ROOT / "figures"
with contextlib.redirect_stdout(io.StringIO()):
    import profile_fits as pf, mechanism_test as mt
d = pd.read_csv(ROOT / "data/lhar_profiles/ylilammi2018_fig6_al2o3.csv"); GAP = 500.0; z = d.x_um.values * 1000 / GAP; t = d.thickness_nm.values
pl = float(np.median(t[(d.x_um > 20) & (d.x_um < 80)])); y = t / pl; SPOT = 5.0 * 1000 / GAP          # 5 um spot in gap heights
rows = []
for film, lab in ((pl, "plateau as read"), (pl - 1.9, "native oxide and roughness offset 1.9 nm removed")):
    f = 2 * film / GAP; i = np.where((y < 0.75) & (y > 0.25))[0]; c = np.polyfit(z[i], y[i], 1); x50 = (0.5 - c[1]) / c[0]
    for n in (1.0, 0.92): rows.append(dict(film=lab, film_nm=round(film, 1), fill=round(f, 3), x50=round(x50, 1), slope=round(-c[0], 5), slope_x_depth=round(-c[0] * x50, 2), gap_exponent=n, steepest=round((1 - f / 2) / (n * f), 2), v=round(-c[0] * x50 * n * f / (1 - f / 2), 2), s_slope_relation=float(f"{13.9 * c[0] ** 2:.3g}")))
A = pd.DataFrame(rows); A.to_csv(F / "benchmark_profile.csv", index=False); pd.set_option("display.width", 250); print(A.to_string(index=False))
fill = 2 * pl / GAP; out = []          # this source's film already excludes the native oxide (fixed 2026-12-10: was pl - 1.9)
for win in (0.3, 0.1):
    pf.CUT = win; o = np.argsort(z); zs, ys = z[o], y[o]; m = (ys < win) & (zs > 20); iend = int(np.argmax(m)) if m.any() else len(ys) - 1; w = (zs >= 5) & (np.arange(len(zs)) <= iend); zw, yw = zs[w], ys[w]
    for fam, kn in (("hydraulic", "hyd_deep"), ("gas", "gas300_deep")):
        K = pf.kern(kn)
        for narrow in (False, True):
            S0, T0 = pf.tables(zw, yw, fill, SPOT, K, mt.GAP_EXPONENT[fam], narrow); S, T = pf.refine(S0, T0); r = np.sqrt(((T - yw) ** 2).mean(2)); r = np.where(np.isfinite(r), r, np.nan); per = np.nanmin(r, 1); q = pf.fit(z, y, fill, SPOT, K, mt.GAP_EXPONENT[fam], narrow)
            for s_ref in (0.004, 0.00572, 0.0072, 0.01, 0.02, 0.04, 0.06):
                j = int(np.argmin(abs(np.log(S) - np.log(s_ref)))); out.append(dict(window=win, transport=fam, narrowing=narrow, s=float(f"{S[j]:.3g}"), rms_nm=round(float(per[j]) * pl, 2), best_s=q["s_fit"], best_rms_nm=round(q["rms"] * pl, 2), s_p16=q["s_p16"], s_p84=q["s_p84"], s_p2_5=q["s_p2_5"], s_p97_5=q["s_p97_5"], no_upper_limit=q["no_upper_limit"]))
R = pd.DataFrame(out); R.to_csv(F / "benchmark_profile_rms.csv", index=False)
print(R.pivot_table(index=["window", "transport", "narrowing", "best_s", "best_rms_nm", "s_p2_5", "s_p97_5"], columns="s", values="rms_nm").to_string())
