"""Is the Al K-alpha signal of the EDS line scans proportional to the Al2O3 thickness? A front read from a signal that rises
faster than the thickness would look steeper than it is.

Monte Carlo of 5 keV electrons (the accelerating voltage of Yim et al. 2020) in an Al2O3 film on silicon: screened Rutherford
elastic scattering, continuous slowing down with the Joy-Luo form of the Bethe stopping power, Al K ionisation with the Bethe
cross-section (proportional to ln(U)/U, U = E / 1.5596 keV), absorption of Al K-alpha on the way out at a take-off angle of 35 degrees.
For each film thickness t the emitted intensity I(t) is tallied; for a plateau thickness t_p the signal of a front is
I(theta t_p) / I(t_p), and the script reports where it crosses one half and by how much its slope there exceeds that of the thickness.
  .venv/bin/python docs/paper/eds_linearity.py   -> figures/eds_linearity.csv, figures/eds_linearity_fronts.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; F = ROOT / "figures"; rng = np.random.default_rng(7)
NA = 6.02214e23; E0 = 5.0; EC = 1.5596; TAKEOFF = np.radians(35.0)
FILM = dict(rho=3.0, elems=[(13, 26.98, 2), (8, 16.00, 3)])            # ALD Al2O3, g/cm3 (density varied below)
SUB = dict(rho=2.33, elems=[(14, 28.09, 1)])
MU_ALK_IN_AL2O3 = 1.1e3                                                  # cm2/g, mass absorption of Al K-alpha in Al2O3 (Al 386, O about 1750: weighted about 1.1e3)

def prep(m):
    M = sum(a * k for _, a, k in m["elems"]); m["n"] = [m["rho"] * NA * k / M for _, _, k in m["elems"]]     # atoms/cm3 of each element
    m["Z"] = np.array([z for z, _, _ in m["elems"]], float); m["A"] = np.array([a for _, a, _ in m["elems"]]); m["w"] = np.array([a * k / M for _, a, k in m["elems"]]); return m

def sigma_el(Z, E):                                                      # screened Rutherford total cross-section, cm2 (Joy)
    al = 3.4e-3 * Z ** 0.67 / E; return 5.21e-21 * Z ** 2 / E ** 2 * 4 * np.pi / (al * (1 + al)) * ((E + 511) / (E + 1022)) ** 2, al

def stopping(m, E):                                                      # keV/cm, Joy-Luo
    J = np.where(m["Z"] < 13, 11.5 * m["Z"], 9.76 * m["Z"] + 58.5 * m["Z"] ** -0.19) * 1e-3; k = 0.7 + 0.07 * np.log10(m["Z"])
    return 78500 * m["rho"] * np.sum(m["w"] * m["Z"] / m["A"] * np.log(1.166 * (E[:, None] + k * J) / J), 1) / E

def run(t_nm, rho_film, n_el=40000):
    film = prep(dict(FILM, rho=rho_film)); sub = prep(dict(SUB)); t = t_nm * 1e-7
    z = np.zeros(n_el); cz = np.ones(n_el); E = np.full(n_el, E0); alive = np.ones(n_el, bool); gen = 0.0; emit = 0.0
    nal = film["n"][0]
    while alive.any():
        i = np.where(alive)[0]; infilm = z[i] < t; step = np.empty(len(i)); newcz = np.empty(len(i)); dE = np.empty(len(i))
        for m, sel in ((film, infilm), (sub, ~infilm)):
            if not sel.any(): continue
            e = E[i][sel]; sig = np.array([sigma_el(Z, e)[0] for Z in m["Z"]]); al = np.array([sigma_el(Z, e)[1] for Z in m["Z"]]); rate = sig * np.array(m["n"])[:, None]; tot = rate.sum(0)
            s = -np.log(rng.random(sel.sum())) / tot; pick = (rng.random(sel.sum()) * tot > rate[0]) if len(m["Z"]) > 1 else np.zeros(sel.sum(), bool); a = np.where(pick, al[-1], al[0])
            r = rng.random(sel.sum()); ct = 1 - 2 * a * r / (1 + a - r); st = np.sqrt(np.clip(1 - ct ** 2, 0, 1)); phi = 2 * np.pi * rng.random(sel.sum()); c0 = cz[i][sel]
            step[sel] = s; newcz[sel] = c0 * ct + np.sqrt(np.clip(1 - c0 ** 2, 0, 1)) * st * np.cos(phi); dE[sel] = stopping(m, e) * s
        z0 = z[i]; z1 = z0 + cz[i] * step                                 # the step is flown with the old direction, then the direction changes
        # x-ray generation along the part of the step inside the film (energy taken at the start of the step)
        lo, hi = np.minimum(z0, z1), np.maximum(z0, z1); inside = np.clip(np.minimum(hi, t) - np.maximum(lo, 0), 0, None); frac = np.where(hi > lo, inside / np.where(hi > lo, hi - lo, 1), (z0 < t) & (z0 >= 0))
        U = E[i] / EC; q = np.where(U > 1, np.log(np.maximum(U, 1.0000001)) / U, 0.0) * nal * step * frac; zm = np.clip(0.5 * (np.maximum(lo, 0) + np.minimum(hi, t)), 0, t)
        gen += q.sum(); emit += (q * np.exp(-MU_ALK_IN_AL2O3 * rho_film * zm / np.sin(TAKEOFF))).sum()
        z[i] = z1; cz[i] = newcz; E[i] = E[i] - dE; alive[i] = (E[i] > EC) & (z1 >= 0)
    return gen / n_el, emit / n_el

rows = []
for rho in (3.0, 3.3):
    for t in (0, 5, 10, 15, 20, 26, 30, 35, 40, 45, 50, 54.5, 60, 70, 80, 90, 99.3, 110, 150, 300, 1000):
        g, e = run(t, rho) if t > 0 else (0.0, 0.0); rows.append(dict(film_density=rho, thickness_nm=t, generated=g, emitted=e)); print(rho, t, f"{g:.4g} {e:.4g}", flush=True)
D = pd.DataFrame(rows); D.to_csv(F / "eds_linearity.csv", index=False); out = []
for rho, g in D.groupby("film_density"):
    g = g[g.thickness_nm <= 150]; p = np.polyfit(g.thickness_nm, g.emitted, 5)               # smooth I(t) through the Monte Carlo noise
    I = lambda x: np.polyval(p, x) - np.polyval(p, 0.0); dI = lambda x: np.polyval(np.polyder(p), x)
    for tp, lab in ((26.0, "250 cycles"), (54.5, "500 cycles (sample 2)"), (99.3, "1000 cycles")):
        th = np.linspace(0.01, 1, 2000); sig = I(th * tp) / I(tp); k = int(np.argmin(abs(sig - 0.5)))
        out.append(dict(film_density=rho, sample=lab, plateau_nm=tp, signal_per_nm_at_plateau_over_initial=round(float(dI(tp) / dI(1.0)), 3), thickness_fraction_at_half_signal=round(float(th[k]), 3),
                        slope_of_signal_over_slope_of_thickness_at_half=round(float(dI(th[k] * tp) * tp / I(tp)), 3), largest_deviation_of_signal_from_thickness=round(float(np.max(np.abs(sig - th))), 3)))
O = pd.DataFrame(out); O.to_csv(F / "eds_linearity_fronts.csv", index=False); pd.set_option("display.width", 250); print(O.to_string(index=False))
