"""Third same-specimen pair, at the level of slopes only: sample 10 of Yim et al. (2020), 250 cycles.
The reflectometry profile of this sample did not enter (its markers in the front are hidden in the source figure), but its
tabulated line fit gives slope x depth = 0.021 x 230 = 4.83. The EDS line scan of the same chip (ESI Fig. S8, 250 cycles) is
smeared here with a top-hat of full width w and its slope x depth (least squares between 25 and 75 % of the plateau) is
compared with that value. Writes figures/paired_slope_sample10.csv.
  PYTHONPATH=src .venv/bin/python docs/paper/paired_slope_sample10.py"""
import json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; H = 0.5
E = {(c["cycles"], c["channel"]): c for c in json.loads((ROOT / "docs/blindtest/v2/posthoc/eds_cycle_series_curves.json").read_text())}
T = pd.read_csv(ROOT / "data/lhar_profiles/yim2020_table1.csv"); t = T[T["sample"] == 10].iloc[0]; TARGET = float(t.slope_dtheta_dxtilde * t.x50_tilde)


def smooth(x, y, w):
    if w <= 0: return y
    return np.array([y[np.abs(x - xi) <= w / 2].mean() for xi in x])


def measure(x, y):
    i = int(np.argmax(y < 0.5)); x50 = x[i - 1] + (y[i - 1] - 0.5) / (y[i - 1] - y[i]) * (x[i] - x[i - 1])
    m = (y > 0.25) & (y < 0.75) & (np.abs(x - x50) < 0.5 * x50); return x50, -np.polyfit(x[m], y[m], 1)[0] * x50


rows = []
for ch in ("left", "right"):
    c = E[(250, ch)]; o = np.argsort(c["z"]); x = np.array(c["z"])[o] * H; y = np.array(c["y"])[o]; g = np.arange(x.min(), x.max(), 0.5); y = np.interp(g, x, y); x = g
    x50, _ = measure(x, y); y = y / np.median(y[(x > 0.1 * x50) & (x < 0.4 * x50)]); W = np.arange(0.0, 30.5, 0.5); S = np.array([measure(x, smooth(x, y, w))[1] for w in W])
    wm = float(np.interp(-TARGET, -S, W))
    for w in (0.0, 5.5, 15.0): rows.append(dict(channel=ch, tophat_um=w, slope_x_depth=round(float(np.interp(w, W, S)), 2), reflectometry_table=round(TARGET, 2), ratio=round(float(np.interp(w, W, S)) / TARGET, 2)))
    rows.append(dict(channel=ch, tophat_um=round(wm, 1), slope_x_depth=round(TARGET, 2), reflectometry_table=round(TARGET, 2), ratio=1.0))
d = pd.DataFrame(rows); d.to_csv(ROOT / "figures/paired_slope_sample10.csv", index=False); print(d.to_string(index=False))
