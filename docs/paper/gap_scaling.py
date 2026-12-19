"""Gap exponent of the penetration, measured directly: pairs of Monte Carlo fronts at gaps of 400 and 500 nm in the same
cavity layout, at the same exposure. The half-coverage depth scales as gap^n, so n = ln(x50_400 / x50_500) / ln(0.8).
Frames (figures/pillar_mc, run_pillar_mc.py and pillar_mc_rerun.py): without gas h400_free and walls90_pillars49 at s = 0.025;
with nitrogen at 300 Pa h400_gas300 and gas300 at s = 0.02. Writes figures/mechanism_gap_scaling.csv.
  PYTHONPATH=src .venv/bin/python docs/paper/gap_scaling.py"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; MC = ROOT / "figures/pillar_mc"; rows = []
def x50(f, gap_um):
    d = np.loadtxt(f, delimiter=",", comments="#"); E, TH = d[:, 0], d[:, 1:]; z = (np.arange(TH.shape[1]) + 0.5) * gap_um; out = []
    for th in TH:
        i = int(np.argmax(th < 0.5)); out.append(np.nan if i == 0 else z[i - 1] + (th[i - 1] - 0.5) / (th[i - 1] - th[i]) * gap_um)
    return E, np.array(out)
for name, s, f500, f400 in (("gas 300 Pa", 0.02, "gas300_s0.02.csv", "h400_gas300_s0.02.csv"), ("no gas", 0.025, "walls90_pillars49_s0.025.csv", "h400_free_s0.025.csv")):
    E1, a = x50(MC / f500, 0.5); E2, b = x50(MC / f400, 0.4)
    for e in (2.0, 3.0, 4.0, 5.0):
        u, v = float(np.interp(e, E1, a)), float(np.interp(e, E2, b)); rows.append(dict(transport=name, s=s, exposure_Pa_s=e, x50_um_gap500=round(u, 2), x50_um_gap400=round(v, 2), ratio=round(v / u, 4), exponent=round(float(np.log(v / u) / np.log(0.8)), 3)))
d = pd.DataFrame(rows); d.to_csv(ROOT / "figures/mechanism_gap_scaling.csv", index=False); print(d.to_string(index=False)); print(d.groupby("transport").exponent.agg(["mean", "std"]).round(3))
