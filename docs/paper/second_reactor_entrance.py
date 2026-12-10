"""Where is the channel entrance in the two reflectometry scans of the second reactor, and what does that do to the front?

The scans (Chipmetrics LHAR4 guide V3, Fig. 20; 250 and 500 cycles) are plotted against a distance whose zero is the start of the
scan. Yim et al. (2020) start their scans about 13 um before the entrance and find the film 0.4 to 4.9 nm thicker inside the channel
than in front of it (their Table 1, S_I against S_IIb). Both scans of the guide show such a step. The script locates it, moves the
origin there, and gives half-thickness depth, front slope and slope x depth against the steepest front of a narrowing channel
(1 - f/2)/(n f), with the uncertainty from the entrance position (+-3 um), from the slope reading (bootstrap of the points between
25 and 75 %; secant between 40 and 60 % as a second measure), and from the filling (plateau as read; floor subtracted; native oxide
1.9 nm taken off). The guide states that the indicator line, 20 um before the membrane edge, is meant as the starting line of line scans (p. 12) and that a
step of about 5 nm lies about 5 um inside the edge (p. 11); both scans begin with a spike (the indicator line) and step up at 25-30 um.
The image-based depths of Utriainen et al. (2022) for the same runs are 149 +- 2 and 148 +- 2 um (greyscale half level).
  .venv/bin/python docs/paper/second_reactor_entrance.py   -> figures/second_reactor_entrance.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; F = ROOT / "figures"; rng = np.random.default_rng(3); GAP = 0.5; IMAGE = {250: 149.0, 500: 148.0}; rows = []
for cyc in (250, 500):
    d = pd.read_csv(ROOT / f"data/lhar_profiles/chipmetrics_guide_fig20_{cyc}cycles.csv").sort_values("x_um"); x, t = d.x_um.values, d.t_nm.values
    # entrance: the position that best splits 5..60 um into two levels (least squares step fit)
    c = np.arange(10, 50, 0.25); m = (x > 5) & (x < 60); sse = [((t[m & (x < u)] - t[m & (x < u)].mean()) ** 2).sum() + ((t[m & (x >= u)] - t[m & (x >= u)].mean()) ** 2).sum() for u in c]
    e = float(c[int(np.argmin(sse))]); outside = float(np.median(t[(x > 5) & (x < e - 2)])); plateau = float(np.median(t[(x > e + 10) & (x < e + 110)])); floor = float(np.median(t[x > 220]))
    for reading, base, film in (("as read", 0.0, plateau), ("native oxide 1.9 nm off", 1.9, plateau - 1.9), ("floor subtracted", floor, plateau - floor)):
        y = (t - base) / (plateau - base); k = np.where((y[:-1] >= 0.5) & (y[1:] < 0.5) & (x[:-1] > 100))[0][0]; x50 = x[k] + (y[k] - 0.5) / (y[k] - y[k + 1]) * (x[k + 1] - x[k])
        b = np.where((y <= 0.75) & (y >= 0.25) & (abs(x - x50) < 40))[0]; fit = lambda i: -np.polyfit(x[i] / GAP, y[i], 1)[0]; sl = fit(b); boot = np.array([fit(rng.choice(b, len(b))) for _ in range(3000)])
        w = abs(x - x50) < 40; cr = lambda l: np.interp(l, y[w][::-1], x[w][::-1]); sec = 0.2 * GAP / (cr(0.4) - cr(0.6)); f = 2 * film / 500.0
        for origin, e0 in (("start of the scan (as in the submitted manuscript)", 0.0), ("indicator line 20 um before the edge (guide p. 12)", 20.0), ("step - 5 um (step lies about 5 um inside the edge, guide p. 11)", e - 5), ("at the step", e)):
            z50 = (x50 - e0) / GAP; lim = (1 - f / 2) / f
            rows.append(dict(cycles=cyc, reading=reading, origin=origin, entrance_um=round(e0, 1), thickness_outside_nm=round(outside, 1), plateau_nm=round(plateau, 1), fill=round(f, 3), x50_um=round(x50 - e0, 1), image_pd50_um=IMAGE[cyc], points_25_75=len(b),
                             slope_ls=round(sl, 4), slope_boot_sd=round(float(boot.std()), 4), slope_secant_40_60=round(float(sec), 4), slope_x_depth=round(sl * z50, 2), over_steepest_n1=round(sl * z50 / lim, 2), over_steepest_n092=round(0.92 * sl * z50 / lim, 2),
                             over_steepest_n092_secant=round(0.92 * sec * z50 / lim, 2), rel_sd_from_slope=round(float(boot.std() / sl), 3)))
D = pd.DataFrame(rows); D.to_csv(F / "second_reactor_entrance.csv", index=False); pd.set_option("display.width", 280); print(D.drop(columns=["thickness_outside_nm", "image_pd50_um", "points_25_75"]).to_string(index=False))
print(D.groupby("cycles")[["entrance_um", "thickness_outside_nm", "plateau_nm"]].agg(lambda s: s[s > 0].iloc[0] if (s > 0).any() else 0).to_string())
