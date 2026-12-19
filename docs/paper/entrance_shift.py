"""How much does a misplaced channel entrance change the results? (post hoc)

The entrances of the six EDS line scans of Yim et al. (2020) were taken at the steps of the signal, and those of the two scans
of the second reactor 5 um before the thickness step (second_reactor_entrance.py). A shift d of the entrance moves every depth
by d and leaves the slope of the front unchanged.
  v      the ratio of each of the 21 fronts of figures/front_over_limit.csv to the steepest front scales as (z50 + d) / z50
         -> figures/entrance_shift_v.csv
  fits   the eight profiles with an assigned entrance are fitted again as in joint_fit.py (narrowing gap, both transport
         models, both spots, both windows) with every depth moved by -5 and +5 um, all eight in the same direction, and the
         random-effects reading of random_effects.py is repeated with them in place of the unshifted profiles
         -> figures/entrance_shift_fits.csv (per profile), figures/entrance_shift_summary.csv (median of the 29)
  PYTHONPATH=src .venv/bin/python docs/paper/entrance_shift.py v|fits
"""
import sys, json
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as jf, random_effects as re
ROOT = jf.ROOT; F = jf.F; SHIFTS_UM = (-5.0, 5.0)


def v_table():
    fol = pd.read_csv(F / "front_over_limit.csv"); yim = pd.read_csv(ROOT / "data/lhar_profiles/yim2020_table1.csv").set_index("sample")
    eds = json.loads((ROOT / "docs/blindtest/v2/posthoc/eds_cycle_series_curves.json").read_text())
    sr = pd.read_csv(F / "second_reactor_entrance.csv"); sr = sr[sr.origin.str.startswith("step - 5 um") & (sr.reading == "as read")].set_index("cycles")
    def depth_um(r):
        if "Table 1" in r.source: return float(yim.loc[int(r.front.split()[1]), "x50_um"])
        if "single scans" in r.source: return 107.5
        if "EDS" in r.source:
            cyc = int(r.front.split()[0]); ch = r.front.split(", ")[1].split()[0]; return [c for c in eds if c["cycles"] == cyc and c["channel"] == ch][0]["z50"] * 0.5
        if "second reactor" in r.source: return float(sr.loc[int(r.front.split()[0]), "x50_um"])
    out = []
    for r in fol.itertuples():
        z = depth_um(r); v = float(r.R_measured_inputs); row = dict(source=r.source, front=r.front, z50_um=round(z, 1), v=round(v, 3))
        for d in (5, 10):
            lo, hi = v * (z - d) / z, v * (z + d) / z; row[f"v_minus_{d}um"] = round(lo, 3); row[f"v_plus_{d}um"] = round(hi, 3); row[f"change_{d}um_pct"] = round(100 * d / z, 1)
            row[f"crosses_{d}um"] = " ".join(str(c) for c in (0.5, 0.8, 1.0) if (lo - c) * (hi - c) < 0)
        out.append(row)
    D = pd.DataFrame(out); D.to_csv(F / "entrance_shift_v.csv", index=False); pd.set_option("display.width", 250); print(D.to_string(index=False))
    print("change at 5 um: %.1f to %.1f %%; at 10 um: %.1f to %.1f %%" % (D.change_5um_pct.min(), D.change_5um_pct.max(), D.change_10um_pct.min(), D.change_10um_pct.max()))


def shifted(p, d_um):
    dz = d_um * 1000.0 / p["gap"]; z = p["z"] + dz; keep = z > 0; q = dict(p); q["z"] = z[keep]; q["y"] = p["y"][keep]; q["z50"] = p["z50"] + dz; return q


def reading(V):
    """Random-effects median of the main set for every variant of a table of -2 ln L curves (as random_effects.curves, run)."""
    e = V[V.inst != "optical"].copy(); e["smear"] = "15um"; V = pd.concat([V, e], ignore_index=True); rows = []
    for key, g in V.groupby(["family", "narrowing", "smear", "window"]):
        bad = set(g[g.kernel_short].id) | {i for i, h in g.groupby("id") if h.s.max() < 0.2}; P = {}
        for pid, h in g.groupby("id"):
            if pid in bad: continue
            L, neff, h = jf.curve(h); P[pid] = dict(L=L, group=h.group.iloc[0], fill=float(h.fill_meas.iloc[0]))
        ids = [i for i in P if P[i]["group"] in re.MAIN]; r = re.fit([re.weights(P[i]["L"]) for i in ids], [P[i]["fill"] for i in ids])
        rows.append(dict(family=key[0], smear=key[2], window=key[3], profiles=len(ids), left_out=" ".join(sorted(b for b in bad if not b.startswith(("arts", "haimi2021_A_epma")) and "gpc" not in b)),
                         s_median=float(f"{r['s_median']:.3g}"), s_lo95=float(f"{r['s_lo95']:.3g}"), s_hi95=float(f"{r['s_hi95']:.3g}"), tau=float(f"{r['tau']:.3g}"), beta=r["beta"], beta_lo95=r["beta_lo95"], beta_hi95=r["beta_hi95"]))
    return rows


def fits():
    P = [p for p in jf.profiles() if p["id"].startswith("yim_eds_") or p["id"] in ("second_reactor_250", "second_reactor_500")]
    tasks = [(d, shifted(p, d), fam, True, smear, w) for d in SHIFTS_UM for p in P for fam in ("hydraulic", "gas") for smear in (("stated", "15um") if p["inst"] == "optical" else ("stated",)) for w in jf.WINDOWS]
    print(len(P), "profiles,", len(tasks), "tasks", flush=True)
    with Pool(8) as pool: res = pool.map(jf.one, [t[1:] for t in tasks], chunksize=1)
    S = pd.concat([pd.DataFrame(r).assign(shift_um=t[0]) for t, r in zip(tasks, res) if r], ignore_index=True)
    base = pd.read_csv(F / "joint_fit_curves.csv"); base = base[base.narrowing]; ids = {p["id"] for p in P}; prof, summ = [], []
    for d in (0.0,) + SHIFTS_UM:
        V = base if d == 0 else pd.concat([base[~base.id.isin(ids)], S[S.shift_um == d].drop(columns="shift_um")], ignore_index=True)
        for r in reading(V): summ.append(dict(shift_um=d, **r))
        for (fam, smear, w, pid), g in V[V.id.isin(ids)].groupby(["family", "smear", "window", "id"]):
            if g.kernel_short.any(): prof.append(dict(shift_um=d, family=fam, smear=smear, window=w, id=pid, kernel_too_short=True)); continue
            L, neff, g = jf.curve(g); s, lo, hi, nolow, noup = jf.interval(L)
            prof.append(dict(shift_um=d, family=fam, smear=smear, window=w, id=pid, kernel_too_short=False, z50=g.z50.iloc[0], s_best=float(f"{s:.3g}"), s_lo95=float(f"{lo:.3g}"), s_hi95=float(f"{hi:.3g}"), no_upper_limit=noup, rms_best=round(float(np.sqrt(g.mse.min())), 4)))
    pd.DataFrame(prof).to_csv(F / "entrance_shift_fits.csv", index=False); R = pd.DataFrame(summ).sort_values(["family", "smear", "window", "shift_um"]); R.to_csv(F / "entrance_shift_summary.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200); print(R.to_string(index=False))


if __name__ == "__main__":
    {"v": v_table, "fits": fits}[sys.argv[1]]()
