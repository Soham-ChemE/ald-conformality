"""One sticking coefficient for every public TMA/water profile at 300 C? (post hoc, on published data; not blind)

Every digitised lateral-channel profile is compared with the forward model of this work at each simulated sticking
coefficient s, with the exposure free (it sets the front position) and with a free plateau scale and a free constant floor
(the reflectometry curves keep a residual behind the front that the EDS scans of the same samples do not show,
docs/paper/paired_broadening.py). Variants: transport (hydraulic, n = 1; Monte Carlo with gas collisions, n = 0.92),
channel narrowing on or off, and the smear of the optical instruments (stated spot, or the 15 um top-hat that brings the
reflectometry fronts of samples 2 and 11 onto their EDS fronts).
Filled fraction of the narrowing rows (revised 2026-12-10): from measured inputs, f = 2 (t - 1.9 nm) / gap, with t the
published film thickness, 1.9 nm the native-oxide intercept in the channel (Yim 2020 ESI Fig. S9; Ylilammi's thickness has it
removed already, and a thickness from growth per cycle has none) and the gap of the 500 nm Yim 2020 chips the measured 519 nm
(Yim 2020 ESI Table S5). The column `fill` keeps the published 2 t / gap; `fill_meas` is the value used.

  stage 1 (tables)   mean squared residual of every profile against s -> figures/joint_fit_curves.csv
  stage 2 (analyse)  per-profile best s and interval; one s for all profiles of a set; whether the set accepts one value;
                     the value from one set applied to the others -> figures/joint_fit_profiles.csv, joint_fit_summary.csv,
                     joint_fit_transfer.csv
Likelihood: Gaussian residuals with an unknown variance per profile, -2 ln L = sum_p n_eff ln MSE_p(s), n_eff = points /
autocorrelation length of the residuals at the best fit. A 95 % interval is where -2 ln L rises by 3.84.
  PYTHONPATH=src .venv/bin/python docs/paper/joint_fit.py tables|analyse
"""
import sys, io, json, contextlib, warnings
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(Path(__file__).parent)); F = ROOT / "figures"
with contextlib.redirect_stdout(io.StringIO()):
    import profile_fits as pf, mechanism_test as mt
SMEAR_UM = 15.0; NEX = 90; SG = np.geomspace(0.002, 0.2, 81); WINDOWS = (1.8, 1.2)      # fit window ends at this multiple of the half-thickness depth


def profiles():
    H = mt.heldout().set_index("sample"); TB = pd.read_csv(ROOT / "data/lhar_profiles/yim2020_table1.csv").set_index("sample"); P = []
    def add(id, group, reactor, inst, z, y, fill, gap, z50, layout="v1b", temp=300, spot=5.5, cycles=0, oxide=True):
        o = np.argsort(z); P.append(dict(id=id, group=group, reactor=reactor, inst=inst, z=np.asarray(z, float)[o], y=np.asarray(y, float)[o], fill=float(fill), gap=float(gap), z50=float(z50), layout=layout, temp=temp, spot=spot, cycles=cycles,
                                         fill_meas=fill_measured(fill, gap, group, oxide)))
    for f in sorted((ROOT / "data/blind_revealed_v2").glob("yim2020_s*.csv")):
        k = int(f.stem.split("_s")[1]); d = pd.read_csv(f); r = H.loc[f"Yim{k}"]
        add(f"yim{k:02d}_refl", "Yim 2020 reflectometry", "Picosun R-150 (Yim)", "optical", d.x_over_H, d.thickness_over_plateau, 2 * r.film_nm / r.H_nm, r.H_nm, r.z50, r.layout, spot=mt.SPOT_UM[int(r.magnification)], cycles=int(r.cycles))
    for c in json.loads((ROOT / "docs/blindtest/v2/posthoc/eds_cycle_series_curves.json").read_text()):
        r = H.loc[{250: "Yim10", 500: "Yim2", 1000: "Yim11"}[c["cycles"]]]
        add(f"yim_eds_{c['cycles']}_{c['channel']}", "Yim 2020 EDS", "Picosun R-150 (Yim)", "EDS", c["z"], c["y"], 2 * r.film_nm / r.H_nm, r.H_nm, r.z50, r.layout, spot=1.0, cycles=c["cycles"])
    X = pd.ExcelFile(ROOT / "data/zenodo_3974438/V0001_LHAR3_Al2O3_300C_500cyc.xlsx")          # sample 8: individual line scans (as in single_scans.py)
    for sh in X.sheet_names:
        if not sh.startswith("W") or "L0.1mm" in sh: continue
        d = pd.read_excel(X, sh, header=None); hdr = d.index[d[0].astype(str).str.strip() == "X"][0]; body = d.iloc[hdr + 2:]
        xs = pd.to_numeric(body[5], errors="coerce").values * 1000.0; th = pd.to_numeric(body[6], errors="coerce").values; m = np.isfinite(xs) & np.isfinite(th) & (xs > 0); xs, th = xs[m], th[m]
        if len(xs) < 60: continue
        pl = np.median(th[(xs > 10) & (xs < 60)]); add("yim08_scan_" + sh.strip().replace(" ", "_"), "Yim 2020 sample 8 single scans", "Picosun R-150 (Yim)", "optical", xs / 0.5, th / pl, 2 * float(TB.loc[8, "S_IIb_nm"]) / 500, 500, float(TB.loc[8, "x50_tilde"]), cycles=500)
    d = pd.read_csv(ROOT / "data/lhar_profiles/ylilammi2018_fig6_al2o3.csv"); pl = float(np.median(d.thickness_nm[(d.x_um > 20) & (d.x_um < 80)]))
    add("ylilammi2018_fig6", "Ylilammi 2018", "Picosun R-150 (Ylilammi)", "optical", d.x_um / 0.5, d.thickness_nm / pl, 2 * pl / 500, 500, 268.6, spot=5.0, cycles=500, oxide=False)          # film of this source already excludes the oxide (fixed 2026-12-10: was pl - 1.9)
    d = pd.read_csv(ROOT / "data/lhar_profiles/gao2015_fig5a_al2o3.csv"); pl = float(np.median(d.thickness_nm[(d.x_um > 5) & (d.x_um < 25)])); y = d.thickness_nm.values / pl; k = int(np.argmax(y < 0.5))
    add("gao2015_fig5a", "Gao 2015", "Picosun R-150 (Gao)", "optical", d.x_um / 0.5, y, 2 * pl / 500, 500, d.x_um[k] / 0.5, layout="gao", cycles=1109)
    for cyc in (250, 500):                                                                        # second reactor: entrance 5 um before the step (second_reactor_entrance.py)
        d = pd.read_csv(ROOT / f"data/lhar_profiles/chipmetrics_guide_fig20_{cyc}cycles.csv").sort_values("x_um"); x, t = d.x_um.values, d.t_nm.values
        c = np.arange(10, 50, 0.25); m = (x > 5) & (x < 60); sse = [((t[m & (x < u)] - t[m & (x < u)].mean()) ** 2).sum() + ((t[m & (x >= u)] - t[m & (x >= u)].mean()) ** 2).sum() for u in c]; e = float(c[int(np.argmin(sse))])
        pl = float(np.median(t[(x > e + 10) & (x < e + 110)])); xx = x - (e - 5); y = t / pl; k = np.where((y[:-1] >= 0.5) & (y[1:] < 0.5) & (x[:-1] > 100))[0][0]; z50 = xx[k] / 0.5; ok = xx > 6
        for lab, film in (("", pl), ("_gpc0104", 0.104 * cyc)):
            add(f"second_reactor_{cyc}{lab}", "Second reactor" + (" (film from 0.104 nm per cycle)" if lab else ""), "Beneq TFS-200", "optical", xx[ok] / 0.5, y[ok], 2 * film / 500, 500, z50, cycles=cyc, oxide=not lab)
    d = pd.read_csv(ROOT / "data/blind_revealed_v2/haimi2021_A_opt.csv"); add("haimi2021_A_opt", "Haimi 2021", "Picosun R-150 (Haimi)", "optical", d.x_over_H, d.thickness_over_plateau, 2 * 103.0 / 500, 500, 195.2, cycles=1080)
    d = pd.read_csv(ROOT / "data/lhar_profiles/haimi2021_fig8_A_xray.csv")                          # the same specimen by ED-EPMA (Fig. 8 of Haimi 2021); not in the joint set, a same-sample check
    add("haimi2021_A_epma", "Haimi 2021 EPMA (same specimen)", "Picosun R-150 (Haimi)", "EDS", d.x_over_H, d.thickness_over_plateau, 2 * 100.0 / 500, 500, 195.2, spot=1.0, cycles=1080, oxide=False)   # 100 nm by ED-EPMA (Haimi 2021 Table 1), no oxide offset
    d = pd.read_csv(ROOT / "data/lhar_profiles/arts2019_fig2_tma_limited.csv"); add("arts2019_tma_220C", "Arts 2019 (220 C)", "Oxford Instruments OpAL", "optical", d.x_over_H, d.normalized_thickness, 2 * 46.0 / 500, 500, 486.1, layout="arts", temp=220, spot=10.0, cycles=400)
    return P


def fill_measured(fill, gap, group, oxide=True):
    """Filled fraction from measured inputs: film less the 1.9 nm native-oxide intercept, gap of the 500 nm Yim 2020 chips 519 nm."""
    t = fill * gap / 2 - (1.9 if oxide else 0.0); g = 519.0 if (group.startswith("Yim") and gap == 500) else gap; return 2 * t / g


def kernel_name(fam, p):
    deep = p["z50"] / (1 - min(p["fill"], 0.95) / 2) > 250
    if fam == "hydraulic": return "hyd_deep"
    if p["layout"] == "arts": return "arts_gas27"
    if p["layout"] == "gao": return "gao_gas150"
    if p["gap"] == 2000: return "h2000_gas300"
    if p["layout"] in ("v1a", "v2a") and not deep: return p["layout"] + "_gas300"
    return "gas300_long" if deep else "gas300"          # gas300_long: cavity 800 gaps, exposure to 24 (run_pillar_mc.py); the 400-gap kernels do not hold the deep fronts once the gap narrows


def half_depth(run, e, fill, n, xg):
    y = mt.cumulative(run, e, fill, xg, 0.0, n); y0 = y[:3].mean()
    if y0 <= 0: return 0.0
    y = y / y0; i = int(np.argmax(y < 0.5)); return np.nan if (i == 0 and y[0] >= 0.5) else (xg[i - 1] + (y[i - 1] - 0.5) / max(y[i - 1] - y[i], 1e-12) * (xg[i] - xg[i - 1]) if i > 0 else 0.0)


def fit_run(p, run, fill, n, spot, zw, yw):
    """Best exposure, plateau scale and floor of one kernel (one s) against one profile window. Returns None when the
    exposure ladder does not reach the front, else (mse, exposure, scale, floor, residuals, kernel_short)."""
    xg = np.arange(2.0, 2.2 * p["z50"], max(2.0, p["z50"] / 120)); E = run[0]; zmax = run[2][-1]; Ec = E[1::3]; d = np.array([half_depth(run, e, fill, n, xg) for e in Ec]); ok = np.isfinite(d) & (d > 0)
    if ok.sum() < 3 or np.nanmax(d[ok]) < 0.75 * p["z50"]: return None                       # the exposure ladder does not reach this front
    lo = Ec[ok][np.searchsorted(d[ok], 0.7 * p["z50"]).clip(0, ok.sum() - 1)]; hi = Ec[ok][np.searchsorted(d[ok], 1.4 * p["z50"]).clip(0, ok.sum() - 1)]
    G = np.geomspace(max(min(lo, hi) * 0.85, E[1]), min(max(lo, hi) * 1.2, E[-1]), NEX); best = None; emax_ok = 0.0; skipped = 0.0
    def left(e):
        th = mt.at(E, run[1], e, run[2]); return th[-1] > 0.02 * max(th[:5].mean(), 1e-12) and zw.max() / max(1 - fill, 0.02) ** n > 0.98 * zmax   # the front has left the simulated length
    def trial(e):
        m = mt.cumulative(run, e, fill, zw, spot, n); A = np.c_[m, np.ones_like(m)]
        if p.get("floor_fixed") is not None: c = np.array([float(m @ (yw - p["floor_fixed"]) / (m @ m)), p["floor_fixed"]])   # floor held at the level measured behind the front (robustness_checks.py)
        else:
            c = np.linalg.lstsq(A, yw, rcond=None)[0]
            if c[1] < 0: c = np.array([float(m @ yw / (m @ m)), 0.0])
        if c[0] <= 0: return None
        r = A @ c - yw; return float(np.mean(r ** 2)), e, c[0], c[1], r
    for e in G:
        if left(e): skipped = max(skipped, e); continue
        t = trial(e)
        if t is None: continue
        emax_ok = max(emax_ok, e)
        if best is None or t[0] < best[0]: best = t
    if best is None: return None
    # the scan moves the front by about 1 % of its depth per step: the exposure is refined between the neighbours of the best one
    q = (G[-1] / G[0]) ** (1.0 / (NEX - 1)); lo_e, hi_e = max(best[1] / q, G[0]), min(best[1] * q, G[-1])
    if hi_e > lo_e:
        def cost(le):
            e = float(np.exp(le)); t = None if left(e) else trial(e); return 1e30 if t is None else t[0]
        res = minimize_scalar(cost, bounds=(np.log(lo_e), np.log(hi_e)), method="bounded", options={"xatol": 2e-5}); e = float(np.exp(res.x)); t = None if left(e) else trial(e)
        if t is not None and t[0] < best[0]: best = t
    return best + (bool(skipped > 0 and best[1] >= emax_ok),)


def setup(p, fam, narrow, smear, wend):
    K = pf.kern(kernel_name(fam, p)); n = mt.GAP_EXPONENT[fam]; fill = p["fill_meas"] if narrow else 0.0
    spot_um = p["spot"] if (smear == "stated" or p["inst"] != "optical") else SMEAR_UM; spot = spot_um * 1000.0 / p["gap"]
    z, y = p["z"], p["y"]; w = (z >= 0.1 * p["z50"]) & (z <= wend * p["z50"]); return K, n, fill, spot_um, spot, z[w], y[w]


def curve_at(p, fam, narrow, smear, wend, s):
    """The fitted model curve of one profile at the simulated s nearest to `s` (for figures): grid, model on the grid, rms, s used."""
    K, n, fill, spot_um, spot, zw, yw = setup(p, fam, narrow, smear, wend); sk = min(K, key=lambda q: abs(np.log(q / s))); b = fit_run(p, K[sk], fill, n, spot, zw, yw)
    if b is None: return None
    g = np.linspace(zw.min(), zw.max(), 300); return g, b[2] * mt.cumulative(K[sk], b[1], fill, g, spot, n) + b[3], float(np.sqrt(b[0])), sk


def one(task):
    p, fam, narrow, smear, wend = task; K, n, fill, spot_um, spot, zw, yw = setup(p, fam, narrow, smear, wend); rows = []
    for s, run in K.items():
        best = fit_run(p, run, fill, n, spot, zw, yw)
        if best is None: continue
        r = best[4] - best[4].mean(); nz = len(r); ac = np.array([np.corrcoef(r[:-k], r[k:])[0, 1] if nz - k > 3 else 0.0 for k in range(1, max(2, min(41, nz // 3)))]); below = np.where(ac < np.exp(-1))[0]
        blk = int(np.clip((below[0] + 1) if len(below) else 40, 1, max(1, nz // 3)))
        rows.append(dict(id=p["id"], group=p["group"], reactor=p["reactor"], inst=p["inst"], temp=p["temp"], cycles=p["cycles"], gap=p["gap"], fill=round(p["fill"], 3), fill_meas=round(p["fill_meas"], 3), z50=round(p["z50"], 1), family=fam, narrowing=narrow, smear=smear, window=wend, kernel_short=best[5], spot_um=spot_um, kernel=kernel_name(fam, p),
                         s=s, mse=best[0], exposure=best[1], scale=round(best[2], 4), floor=round(best[3], 4), n_points=nz, block=blk))
    return rows


def tables():
    P = profiles(); tasks = [(p, fam, narrow, smear, w) for p in P for fam in ("hydraulic", "gas") for narrow in (True, False) for smear in (("stated", "15um") if p["inst"] == "optical" else ("stated",)) for w in WINDOWS]
    print(len(P), "profiles,", len(tasks), "tasks", flush=True); out = []
    with Pool(8) as pool:
        for i, r in enumerate(pool.imap_unordered(one, tasks, chunksize=1)):
            out += r
            if i % 20 == 0: print(i, "tasks done", flush=True)
    pd.DataFrame(out).to_csv(F / "joint_fit_curves.csv", index=False); print("written", len(out), "rows")


def curve(g):
    """-2 ln L of one profile on the common grid of s (NaN outside the simulated range), with its effective number of points."""
    g = g.sort_values("s"); j = int(g.mse.values.argmin()); neff = max(g.n_points.iloc[0] / g.block.iloc[j], 3.0)
    L = neff * np.interp(np.log(SG), np.log(g.s.values), np.log(g.mse.values), left=np.nan, right=np.nan); return L, neff, g


def interval(L):
    ok = np.isfinite(L); j = int(np.nanargmin(L)); inside = ok & (L <= L[j] + 3.84); lo = SG[inside].min(); hi = SG[inside].max()
    return float(SG[j]), float(lo), float(hi), bool(lo <= SG[ok].min() * 1.001), bool(hi >= SG[ok].max() * 0.999)


def analyse():
    D = pd.read_csv(F / "joint_fit_curves.csv"); e = D[D.inst != "optical"].copy(); e["smear"] = "15um"; D = pd.concat([D, e], ignore_index=True)   # EDS curves have one smear; they enter both variants
    prof, summ, trans = [], [], []; Y = ["Yim 2020 EDS", "Yim 2020 reflectometry", "Yim 2020 sample 8 single scans"]
    SETS = {"Yim 2020 EDS": Y[:1], "Yim 2020 reflectometry": Y[1:2], "Yim 2020 sample 8 single scans": Y[2:], "All Yim 2020": Y,
            "All 300 C, two reactors": Y + ["Ylilammi 2018", "Gao 2015", "Second reactor", "Haimi 2021"], "Low filling (f <= 0.11)": None}
    for (fam, narrow, smear, wend), V in D.groupby(["family", "narrowing", "smear", "window"]):
        C = {}; short = sorted(V[V.kernel_short].id.unique()); partial = sorted(i for i, g in V.groupby("id") if g.s.max() < 0.2 and i not in short)
        for pid, g in V.groupby("id"):
            if pid in short: prof.append(dict(family=fam, narrowing=narrow, smear=smear, window=wend, id=pid, group=g.group.iloc[0], fill=g.fill.iloc[0], kernel=g.kernel.iloc[0], kernel_too_short=True)); continue
            L, neff, g = curve(g); C[pid] = (L, neff, g.iloc[0]); s, lo, hi, nolow, noup = interval(L); j = int(g.mse.values.argmin())
            prof.append(dict(family=fam, narrowing=narrow, smear=smear, window=wend, id=pid, kernel_too_short=False, group=g.group.iloc[0], reactor=g.reactor.iloc[0], cycles=int(g.cycles.iloc[0]), gap=g.gap.iloc[0], fill=g.fill.iloc[0], fill_meas=g.fill_meas.iloc[0], kernel=g.kernel.iloc[0], n_eff=round(neff, 1),
                             s_best=float(f"{s:.3g}"), s_lo95=float(f"{lo:.3g}"), s_hi95=float(f"{hi:.3g}"), no_lower_limit=nolow, no_upper_limit=noup, rms_best=round(float(np.sqrt(g.mse.min())), 4), floor=g.floor.iloc[j], scale=g.scale.iloc[j], s_sim_min=g.s.min(), s_sim_max=g.s.max()))
        for name, groups in SETS.items():
            ids = [i for i, c in C.items() if i not in partial and (c[2].group in groups if groups else (c[2].fill <= 0.11 and c[2].temp == 300 and "0.104" not in c[2].group))]
            if not ids: continue
            T = np.sum([C[i][0] for i in ids], 0)
            if not np.isfinite(T).any(): continue
            s, lo, hi, nolow, noup = interval(T); j = int(np.nanargmin(T)); dev = {i: float(C[i][0][j] - np.nanmin(C[i][0])) for i in ids}
            summ.append(dict(family=fam, narrowing=narrow, smear=smear, window=wend, set=name, left_out=" ".join(x for x in short + partial if (groups is None or any(x.startswith(q) for q in ("gao", "second", "ylil", "haimi", "yim")))) if name.startswith("All 300") else "", profiles=len(ids), s_joint=float(f"{s:.3g}"), s_lo95=float(f"{lo:.3g}"), s_hi95=float(f"{hi:.3g}"), no_lower_limit=nolow, no_upper_limit=noup, grid_lo=float(SG[np.isfinite(T)].min()), grid_hi=float(SG[np.isfinite(T)].max()),
                             misfit_chi2=round(sum(dev.values()), 1), dof=len(ids) - 1, chi2_over_dof=round(sum(dev.values()) / max(len(ids) - 1, 1), 2), profiles_rejecting_95=sum(v > 3.84 for v in dev.values()), worst=max(dev, key=dev.get), worst_dev=round(max(dev.values()), 1)))
            if name in ("Yim 2020 EDS", "All Yim 2020", "Low filling (f <= 0.11)"):            # the value of this set applied to every other profile, with no refit of s
                for i, c in C.items():
                    if i in ids or not np.isfinite(c[0][j]): continue
                    d = float(c[0][j] - np.nanmin(c[0])); rb = float(np.sqrt(np.exp(np.nanmin(c[0]) / c[1])))
                    trans.append(dict(family=fam, narrowing=narrow, smear=smear, window=wend, s_from=name, s=float(f"{s:.3g}"), applied_to=i, group=c[2].group, fill=c[2].fill, rms_best=round(rb, 4), rms_at_s=round(float(np.sqrt(np.exp(c[0][j] / c[1]))), 4), dev=round(d, 1), accepted_95=bool(d <= 3.84)))
    pd.DataFrame(prof).to_csv(F / "joint_fit_profiles.csv", index=False); S = pd.DataFrame(summ); S.to_csv(F / "joint_fit_summary.csv", index=False); pd.DataFrame(trans).to_csv(F / "joint_fit_transfer.csv", index=False)
    pd.set_option("display.width", 260); pd.set_option("display.max_rows", 400); from scipy.stats import chi2 as _c
    S["p_one_value"] = [float(f"{_c.sf(a, b):.2g}") if b > 0 else np.nan for a, b in zip(S.misfit_chi2, S.dof)]; S.to_csv(F / "joint_fit_summary.csv", index=False)
    print(S[S.set.isin(["All Yim 2020", "All 300 C, two reactors", "Low filling (f <= 0.11)"])].drop(columns=["no_lower_limit", "grid_lo", "grid_hi", "worst", "worst_dev", "chi2_over_dof"]).to_string(index=False))


if __name__ == "__main__":
    {"tables": tables, "analyse": analyse}[sys.argv[1]]()
