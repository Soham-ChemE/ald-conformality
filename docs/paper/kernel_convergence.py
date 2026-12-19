"""Numerical convergence of the hydraulic kernels of mechanism_test.py (deep ladder: 480 exposures to 90 Pa s, 24000 coverage
updates, 1200 cells of one gap), for the quantities the fits use: the half-thickness depth and the front slope of the
N-cycle model (eq 1 with the measurement spot) at a given exposure.

  time step     the same ladder with twice the number of updates
  grid          cells of half a gap
  ladder        1920 exposures instead of 480, compared at an exposure halfway between two rows of the 480-row ladder,
                where the interpolation between rows is at its worst
  average       the average over the narrowing stretch of eq 1 on 168 values of the remaining gap fraction instead of 21
  legacy        the kernels used before 2026-12-18 (one call of aldconf.simulate per exposure with 60 uniform steps, 120
                exposures), against the present ones: the exposure needed for the same depth, and the slope at that depth
Writes figures/kernel_convergence.csv.   PYTHONPATH=src .venv/bin/python docs/paper/kernel_convergence.py"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import brentq
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(Path(__file__).parent))
import mechanism_test as mt
from aldconf import Slit, Precursor, Process, simulate, simulate_exposures
CASES = ((0.05, 2.0, "filled 0.05, spot 1 um"), (0.09, 2.0, "filled 0.09, spot 1 um"), (0.19, 11.0, "filled 0.19, spot 5.5 um"), (0.38, 11.0, "filled 0.38, spot 5.5 um"), (0.38, 2.0, "filled 0.38, spot 1 um"), (0.42, 11.0, "filled 0.42, spot 5.5 um")); XG = np.arange(2.0, 700.0, 1.0)


def proc(s, cells=1200, sub=60, p=1.0):
    return Process(Slit(500e-9, 600e-6, knudsen_correction="none"), Precursor(sticking=s, site_density=4e18, mass_amu=72.09, gpc=1e-10), T=573.15, p_partial=p, t_dose=0.1, cycles=1, n_cells=cells, n_substeps=sub, knudsen_factor=1.0, narrowing=False)


def kernel(s, rows=480, updates=24000, cells=1200):
    E = 90.0 * (np.arange(1, rows + 1) / rows) ** 2; x, th = simulate_exposures(proc(s, cells), E, updates // rows); return E, th, x / 500e-9


def legacy(s, rows=120):
    E = 90.0 * (np.arange(1, rows + 1) / rows) ** 2; out = []
    for e in E: r = simulate(proc(s, sub=60, p=e / 0.1)); out.append(r.thickness / 1e-10)
    return E, np.array(out), r.x / 500e-9


def shape(run, e, fill, spot, nodes=21):
    y = mt.cumulative(run, e, fill, XG, spot, 1.0, nodes); y = y / y[:4].mean(); c = [np.interp(-l, -y, XG) for l in (0.6, 0.5, 0.4)]; return c[1], 0.2 / (c[2] - c[0])


def exposure_for(run, z50, fill, spot): return 10 ** brentq(lambda le: shape(run, 10 ** le, fill, spot)[0] - z50, np.log10(run[0][3]), np.log10(run[0][-2]), xtol=1e-7)


rows = []
for s in (0.002, 0.004, 0.01, 0.025, 0.06, 0.2):
    K = kernel(s); K2 = kernel(s, updates=48000); KG = kernel(s, cells=2400); KR = kernel(s, rows=1920); KL = legacy(s)
    for z50 in (150, 250, 350):
        for fill, spot, tag in CASES:
            i = int(np.argmin(np.abs(np.array([shape(K, e, fill, spot)[0] for e in K[0][40::8]]) - z50))) * 8 + 40; e = 0.5 * (K[0][i] + K[0][i + 1]); z0, s0 = shape(K, e, fill, spot); r = dict(s=s, profile=tag, half_depth_gaps=round(z0, 1))
            for name, run in (("updates_x2", K2), ("cells_x2", KG), ("rows_x4", KR)):
                z1, s1 = shape(run, e, fill, spot); r[f"depth_pct_{name}"] = round(100 * (z1 / z0 - 1), 3); r[f"slope_pct_{name}"] = round(100 * (s1 / s0 - 1), 3)
            z1, s1 = shape(K, e, fill, spot, 168); r["depth_pct_nodes_x8"] = round(100 * (z1 / z0 - 1), 3); r["slope_pct_nodes_x8"] = round(100 * (s1 / s0 - 1), 3)
            r["profile_diff_nodes_x8"] = round(float(np.abs(mt.cumulative(K, e, fill, XG, spot, 1.0, 168) - mt.cumulative(K, e, fill, XG, spot, 1.0)).max()), 4)
            try:
                el = exposure_for(KL, z0, fill, spot); r["legacy_exposure_pct"] = round(100 * (el / e - 1), 1); r["legacy_slope_pct"] = round(100 * (shape(KL, el, fill, spot)[1] / s0 - 1), 2)
            except ValueError: r["legacy_exposure_pct"] = r["legacy_slope_pct"] = np.nan          # the legacy ladder does not reach this depth
            rows.append(r)
    print("s =", s, "done", flush=True)
d = pd.DataFrame(rows); d.to_csv(ROOT / "figures/kernel_convergence.csv", index=False); pd.set_option("display.width", 250); print(d.to_string(index=False))
print(d.drop(columns=["s", "profile", "half_depth_gaps"]).abs().max().to_string())
