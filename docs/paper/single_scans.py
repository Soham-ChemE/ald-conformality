"""The individual reflectometer line scans of sample 8 of Yim et al. (2020) (open dataset, doi 10.5281/zenodo.3974438): four
channels of one chip (lengths 0.1, 0.5, 1 and 5 mm), each scanned one to three times, eleven scans in all; the three scans of the
0.1 mm channel end before the front and are left out, which leaves eight. Table 1 of that paper gives the slope of the
profile averaged over these scans. Here each scan is analysed on its own: half-thickness depth, front slope (least squares between
25 and 75 % of the plateau, and secant between 40 and 60 %), and slope x depth against the steepest front of a narrowing channel,
(1 - f/2)/(n f). The scans are then averaged on a common grid as in the paper, to see how much averaging broadens the front.
  .venv/bin/python docs/paper/single_scans.py   -> figures/single_scans.csv, figures/single_scans_summary.csv
"""
from pathlib import Path
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; F = ROOT / "figures"; GAP = 0.5      # um
X = pd.ExcelFile(ROOT / "data/zenodo_3974438/V0001_LHAR3_Al2O3_300C_500cyc.xlsx"); rows = []; prof = {}
def front(x, t, lo=None):
    o = np.argsort(x); x, t = x[o], t[o]; m = np.isfinite(t); x, t = x[m], t[m]
    pl = np.median(t[(x > 10) & (x < 60)]); fl = np.median(t[x > x.max() - 30]) if lo is None else lo
    return x, t, pl, fl
for sh in X.sheet_names:
    if not sh.startswith("W"): continue
    d = pd.read_excel(X, sh, header=None); hdr = d.index[d[0].astype(str).str.strip() == "X"][0]; body = d.iloc[hdr + 2:]
    # column F: x after the authors' redefinition of zero at the membrane edge (mm); column G: thickness with their unreliable points removed (nm)
    xs = pd.to_numeric(body[5], errors="coerce").values * 1000.0; th = pd.to_numeric(body[6], errors="coerce").values
    m = np.isfinite(xs) & np.isfinite(th); x, t, pl, fl = front(xs[m], th[m])
    if fl > 0.5 * pl: continue                                                              # the 0.1 mm channel ends before the front (its end level is the plateau): no front to read
    prof[sh.strip()] = (x, t, pl, fl)
    for name, base in (("as read", 0.0), ("floor subtracted", fl)):
        y = (t - base) / (pl - base); k = np.where((y[:-1] >= 0.5) & (y[1:] < 0.5) & (x[:-1] > 20))[0]
        if len(k) == 0: continue
        k = k[0]; x50 = x[k] + (y[k] - 0.5) / (y[k] - y[k + 1]) * (x[k + 1] - x[k]); b = (y <= 0.75) & (y >= 0.25) & (abs(x - x50) < 40)
        c = np.polyfit(x[b] / GAP, y[b], 1); cr = lambda l: np.interp(l, y[(abs(x - x50) < 40)][::-1], x[(abs(x - x50) < 40)][::-1])
        film = pl - base; f = 2 * film / 500.0; sl = -c[0]; z50 = x50 / GAP
        rows.append(dict(scan=sh.strip(), reading=name, points=int(len(x)), plateau_nm=round(float(pl), 1), floor_nm=round(float(fl), 1), fill=round(f, 3), x50_um=round(float(x50), 1), z50=round(z50, 1), n_25_75=int(b.sum()),
                         slope_ls_25_75=round(float(sl), 4), slope_secant_40_60=round(float(0.2 * GAP / (cr(0.4) - cr(0.6))), 4), slope_x_depth=round(float(sl * z50), 2), steepest_n1=round((1 - f / 2) / f, 2), over_steepest_n1=round(float(sl * z50 * f / (1 - f / 2)), 2), over_steepest_n092=round(float(0.92 * sl * z50 * f / (1 - f / 2)), 2)))
D = pd.DataFrame(rows); D.to_csv(F / "single_scans.csv", index=False); pd.set_option("display.width", 260); print(D.to_string(index=False))
out = []
for name, g in D.groupby("reading"):
    out.append(dict(reading=name, scans=len(g), x50_mean=round(g.x50_um.mean(), 1), x50_sd=round(g.x50_um.std(ddof=1), 2), x50_cv=round(g.x50_um.std(ddof=1) / g.x50_um.mean(), 4), slope_mean=round(g.slope_ls_25_75.mean(), 4), slope_sd=round(g.slope_ls_25_75.std(ddof=1), 4), slope_min=g.slope_ls_25_75.min(), slope_max=g.slope_ls_25_75.max(),
                    slope_x_depth_mean=round(g.slope_x_depth.mean(), 2), over_steepest_n1_mean=round(g.over_steepest_n1.mean(), 2), over_steepest_n1_min=g.over_steepest_n1.min(), over_steepest_n1_max=g.over_steepest_n1.max(), table1_slope=0.019, table1_x50_um=106))
# average of the scans on a common grid, as read
g = np.arange(0, 180, 2.0); Y = np.array([np.interp(g, p[0], p[1] / p[2], left=np.nan, right=np.nan) for p in prof.values()]); ya = np.nanmean(Y, 0)
k = np.where((ya[:-1] >= 0.5) & (ya[1:] < 0.5) & (g[:-1] > 20))[0][0]; x50 = g[k] + (ya[k] - 0.5) / (ya[k] - ya[k + 1]) * 2; b = (ya <= 0.75) & (ya >= 0.25) & (abs(g - x50) < 40); sl = -np.polyfit(g[b] / GAP, ya[b], 1)[0]
out.append(dict(reading="average of the scans on a 2 um grid (as read)", scans=len(prof), x50_mean=round(float(x50), 1), slope_mean=round(float(sl), 4), slope_x_depth_mean=round(float(sl * x50 / GAP), 2), table1_slope=0.019, table1_x50_um=106))
S = pd.DataFrame(out); S.to_csv(F / "single_scans_summary.csv", index=False); print(S.to_string(index=False))
