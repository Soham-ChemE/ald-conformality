"""Reflectometry against EDS on the same samples (Yim 2020 samples 2 and 11), with no transport model.
The EDS line scan (1 um steps) is taken as the sharper record of the front. It is smeared with a kernel of width w, shifted
and compared with the reflectometry front of the same sample; w is the width that minimises the rms over the front. Done twice:
with the plateau scale free only, and with a free floor as well (the reflectometry curves keep a residual behind the front). Two
kernels: a top-hat of full width w (a measurement spot) and a width proportional to depth, w = a * x (a front that is not
straight across the channel). Writes figures/paired_broadening.csv.
  PYTHONPATH=src .venv/bin/python docs/paper/paired_broadening.py"""
import json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; H = 0.5                      # gap in um; curves are stored in gap units
E = {(c["cycles"], c["channel"]): c for c in json.loads((ROOT / "docs/blindtest/v2/posthoc/eds_cycle_series_curves.json").read_text())}
PAIR = {2: 500, 11: 1000}
def smooth(x, y, w):                                                     # top-hat of full width w (um); w may be an array (one width per x)
    w = np.broadcast_to(np.asarray(w, float), x.shape); out = np.empty_like(y)
    for i, (xi, wi) in enumerate(zip(x, w)):
        m = np.abs(x - xi) <= max(wi, 1e-6) / 2; out[i] = y[m].mean()
    return out
def front_slope(x, y):
    def cross(l):
        i = int(np.argmax(y < l)); return x[i - 1] + (y[i - 1] - l) / (y[i - 1] - y[i]) * (x[i] - x[i - 1])
    return cross(0.5), 0.2 / (cross(0.4) - cross(0.6))
rows = []
for FLOOR in (False, True):
  for sample, cyc in PAIR.items():
      r = pd.read_csv(ROOT / f"data/blind_revealed_v2/yim2020_s{sample:02d}.csv"); r = r[r.x_um > 2].sort_values("x_um"); xr, yr = r.x_um.values, r.thickness_over_plateau.values
      x50r, slr = front_slope(xr, pd.Series(yr).rolling(3, center=True, min_periods=1).median().values)
      for ch in ("left", "right"):
          c = E[(cyc, ch)]; o = np.argsort(c["z"]); xe = np.array(c["z"])[o] * H; ye = np.array(c["y"])[o]; g = np.arange(xe.min(), xe.max(), 0.5); ye = np.interp(g, xe, ye); xe = g
          ye = ye / np.median(ye[(xe > 0.1 * x50r) & (xe < 0.4 * x50r)]); x50e, sle = front_slope(xe, smooth(xe, ye, 3.0))
          win = (xr > 0.5 * x50r) & (xr < 1.5 * x50r)                      # the front and its shoulders
          def rms(w, dep):
              ys = smooth(xe, ye, w * xe / x50e if dep else w); best = np.inf
              for d in np.arange(-15, 15.01, 0.5):                         # shift in um: the two channels need not have the same depth
                  m = np.interp(xr[win] - d, xe, ys)
                  if FLOOR: c = np.linalg.lstsq(np.c_[m, np.ones_like(m)], yr[win], rcond=None)[0]; r = c[0] * m + c[1] - yr[win]   # free plateau scale and free floor (reflectometry keeps a residual behind the front)
                  else: r = min(((a * m - yr[win]) for a in (0.96, 0.98, 1.0, 1.02, 1.04)), key=lambda q: float((q ** 2).sum()))
                  best = min(best, float(np.sqrt(np.mean(r ** 2))))
              return best
          W = np.arange(0, 80.01, 2.0); R = np.array([rms(w, False) for w in W]); Rd = np.array([rms(w, True) for w in W]); j, jd = int(np.argmin(R)), int(np.argmin(Rd))
          ok = W[R <= 1.1 * R[j]]
          rows.append(dict(free_floor=FLOOR, sample=sample, cycles=cyc, eds_channel=ch, x50_refl_um=round(x50r, 1), x50_eds_um=round(x50e, 1), slope_refl_per_um=round(slr, 4), slope_eds_per_um=round(sle, 4), slope_ratio_eds_over_refl=round(sle / slr, 2),
                           rms_no_smear=round(R[0], 4), tophat_width_um=W[j], tophat_width_lo=ok.min(), tophat_width_hi=ok.max(), rms_tophat=round(R[j], 4), width_at_front_depth_scaled_um=W[jd], rms_depth_scaled=round(Rd[jd], 4), width_over_depth=round(W[j] / x50r, 3)))
D = pd.DataFrame(rows); D.to_csv(ROOT / "figures/paired_broadening.csv", index=False); pd.set_option("display.width", 250); print(D.T.to_string())
