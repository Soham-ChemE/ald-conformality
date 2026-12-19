"""Five checks of the joint reading of the 29 profiles (joint_fit.py, narrowing_strength.py, random_effects.py).

  kscan    The strength of narrowing k (stretch width k f, one k for all profiles) under three models of the sticking
           coefficient: one value for all profiles (narrowing_strength.py), a free value for each profile, and the
           random-effects reading (values of the profiles log-normal around a median). Each profile keeps one effective
           number of points for every k. Also the random-effects median, interval and trend at each k, and the reading
           without the two scans of the second reactor.
           -> figures/k_scan_models.csv, k_scan_models_summary.csv, random_effects_by_k.csv, random_effects_no_second_reactor.csv
  kfree    The random-effects reading with k fitted together with the median and the spread.
           -> figures/random_effects_k_free.csv
  floor    The fits repeated with the floor held at the level measured behind the front (median between 1.3 and 1.8
           half-thickness depths, where the profile has at least 7 points there; free otherwise), and with the pillar
           peaks masked as well (points above a running median of 9 points by more than 3 robust standard deviations).
           -> figures/joint_fit_curves_floor.csv, random_effects_floor.csv, floor_mask_points.csv
  kfloor   The strength of narrowing with the floor held: the fits of "floor" repeated at k = 0.5 to 1.1 (stated spot),
           then k under the three models, the random-effects median with k fitted, the reading with a trend at each k,
           and one value for the three least-filled profiles at each k (floor free: the k of narrowing_strength.py).
           -> figures/joint_fit_curves_floor_k.csv, k_scan_floor.csv, random_effects_floor_by_k.csv, low_filling_three.csv
  inject   Model profiles put through the same fits. For each of the 29 profiles a model curve is placed on its own
           depth grid at its own front position, plateau scale and floor, for three cases: narrowing gap with s = 0.025,
           narrowing gap with s = 0.0063, fixed gap with s = 0.0063 (hydraulic model, stated spot). Noise: the residuals of
           the profile's own best fit with random Fourier phases (same spectrum and variance), three draws per case.
           Each set is fitted with k = 0, 0.5 and 0.8 to 1.1 in steps of 0.05, in both windows.
           -> figures/injection_curves.csv.gz, injection_recovery.csv
  PYTHONPATH=src .venv/bin/python docs/paper/robustness_checks.py kscan|kfree|floor|kfloor|inject [analyse]
"""
import sys, zlib
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as jf, random_effects as rf
F = jf.F; MAIN = rf.MAIN; NW = 6
KSYN = (0.0, 0.5, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1); KFL = (0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.05, 1.1); CASES = (("narrowing", 0.025), ("narrowing", 0.0063), ("fixed", 0.0063)); SEEDS = (1, 2, 3)


def weights_off(L, off):
    """exp(-(L - off)/2) on the extended support of random_effects.py, with a given offset (the same for every k)."""
    L = np.asarray(L, float); ok = np.isfinite(L); Lf = np.interp(rf.U0, rf.U0[ok], L[ok]); w0 = np.exp(-(Lf - off) / 2)
    return np.r_[np.full(40, w0[0]), w0, np.full(28, w0[-1])]


def re_min(Ws):
    """Smallest -2 ln L of the random-effects model (no trend) over the median and the spread."""
    mu = rf.C[(rf.C >= np.log(1e-3)) & (rf.C <= np.log(0.6))]; A = np.zeros((len(mu), len(rf.TAU)))
    for w in Ws:
        T = rf.table(w); A += -2 * np.log(np.array([np.interp(mu, rf.C, T[:, j]) for j in range(len(rf.TAU))]).T)
    return float(A.min())


def stack(A, J):
    """k curves and the fixed-gap curves (k = 0) of one result set, with the EDS curves entered in both smear variants."""
    J = J[J.group.isin(MAIN) & ~J.narrowing].copy(); J["k"] = 0.0; D = pd.concat([A[A.group.isin(MAIN)], J], ignore_index=True)
    e = D[(D.inst != "optical") & (D.smear == "stated")].copy(); e["smear"] = "15um"; return pd.concat([D, e], ignore_index=True)


def k_table(V):
    """Per k: -2 ln L of the three models for one variant (one profile set and one n_eff per profile for every k)."""
    bad = set(V[V.kernel_short].id) | {i for (i, k), g in V.groupby(["id", "k"]) if g.s.max() < 0.2}; ids = sorted(set(V.id) - bad)
    NE = {pid: max(g.n_points.iloc[0] / g.block.loc[g.mse.idxmin()], 3.0) for pid, g in V[V.id.isin(ids)].groupby("id")}; Cs = {}
    for (k, pid), g in V[V.id.isin(ids)].groupby(["k", "id"]):
        g = g.sort_values("s"); Cs.setdefault(k, {})[pid] = NE[pid] * np.interp(np.log(jf.SG), np.log(g.s.values), np.log(g.mse.values), left=np.nan, right=np.nan)
    ks = sorted(k for k in Cs if len(Cs[k]) == len(ids)); off = {i: min(float(np.nanmin(Cs[k][i])) for k in ks) for i in ids}; rows = []
    for k in ks:
        T = np.sum([Cs[k][i] for i in ids], 0)
        rows.append(dict(k=k, profiles=len(ids), one_value=float(np.nanmin(T)), free_per_profile=float(sum(np.nanmin(Cs[k][i]) for i in ids)), random_effects=re_min([weights_off(Cs[k][i], off[i]) for i in ids]) + sum(off.values()),
                         s_one=float(jf.SG[int(np.nanargmin(T))])))
    return pd.DataFrame(rows), ids


def k_summary(R, cols=("one_value", "free_per_profile", "random_effects")):
    out = {}
    for c in cols:
        g = R.sort_values("k"); d = g[c] - g[c].min(); kk = np.linspace(g.k[g.k > 0].min(), g.k.max(), 401); L = np.interp(kk, g.k, d); ok = kk[L <= 3.84]; kb = float(g.k[d.idxmin()]); ok = ok if len(ok) else np.array([kb])      # best k = 0: no grid value between 0 and the next k
        out[c] = dict(k_best=kb, k_lo95=round(float(ok.min()), 3), k_hi95=round(float(ok.max()), 3), dev_k0=round(float(d[g.k == 0.0].iloc[0]), 1), dev_k1=round(float(d[np.isclose(g.k, 1.0)].iloc[0]), 1))
    return out


def kscan():
    A = pd.read_csv(F / "narrowing_strength_curves_measured.csv"); J = pd.read_csv(F / "joint_fit_curves.csv"); D = stack(A, J); rows, summ = [], []
    for (fam, smear, w), V in D.groupby(["family", "smear", "window"]):
        R, ids = k_table(V)
        for r in R.to_dict("records"): rows.append(dict(family=fam, smear=smear, window=w, **r))
        for model, d in k_summary(R).items(): summ.append(dict(family=fam, smear=smear, window=w, model=model, profiles=len(ids), **d))
    R = pd.DataFrame(rows)
    for c in ("one_value", "free_per_profile", "random_effects"): R["dev_" + c] = (R[c] - R.groupby(["family", "smear", "window"])[c].transform("min")).round(1); R[c] = R[c].round(1)
    R.to_csv(F / "k_scan_models.csv", index=False); S = pd.DataFrame(summ); S.to_csv(F / "k_scan_models_summary.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400); print(S.to_string(index=False))
    rows = []                                                                                     # the random-effects reading at each k (n_eff of each k, as in random_effects.py)
    for k in sorted(A.k.unique()):
        for key, (P, bad) in rf.curves("narrowing_strength_curves_measured.csv", k).items():
            ids = [i for i in P if P[i]["group"] in MAIN]; r = rf.fit([rf.weights(P[i]["L"]) for i in ids], [P[i]["fill"] for i in ids]); nu = sum(jf.interval(P[i]["L"])[4] for i in ids)
            rows.append(dict(family=key[0], smear=key[2], window=key[3], k=k, units=len(ids), no_upper_limit=nu, **{c: float(f"{r[c]:.3g}") for c in ("s_median", "s_lo95", "s_hi95", "tau", "beta", "beta_lo95", "beta_hi95")}))
    B = pd.DataFrame(rows); B.to_csv(F / "random_effects_by_k.csv", index=False); print(B[(B.smear == "stated")].to_string(index=False))
    rows = []                                                                                     # without the two scans of the second reactor
    for key, (P, bad) in rf.curves("joint_fit_curves.csv").items():
        for tag, ids in (("all", [i for i in P if P[i]["group"] in MAIN]), ("without the second reactor", [i for i in P if P[i]["group"] in MAIN and P[i]["group"] != "Second reactor"])):
            r = rf.fit([rf.weights(P[i]["L"]) for i in ids], [P[i]["fill"] for i in ids])
            rows.append(dict(family=key[0], narrowing=key[1], smear=key[2], window=key[3], subset=tag, units=len(ids), **{c: float(f"{r[c]:.3g}") for c in ("s_median", "s_lo95", "s_hi95", "tau", "beta", "beta_lo95", "beta_hi95")}))
    B = pd.DataFrame(rows); B.to_csv(F / "random_effects_no_second_reactor.csv", index=False); print(B.to_string(index=False))


def kfree_rows(V, SUB, **tags):
    """Median, spread and k fitted together for the fit curves V of one variant (k > 0), for each subset of SUB."""
    mu = rf.C[(rf.C >= np.log(1e-3)) & (rf.C <= np.log(0.6))]; rows = []
    bad = set(V[V.kernel_short].id) | {i for (i, k), g in V.groupby(["id", "k"]) if g.s.max() < 0.2}; ids = sorted(set(V.id) - bad); grp = V.drop_duplicates("id").set_index("id").group
    NE = {pid: max(g.n_points.iloc[0] / g.block.loc[g.mse.idxmin()], 3.0) for pid, g in V[V.id.isin(ids)].groupby("id")}; Cs = {}
    for (k, pid), g in V[V.id.isin(ids)].groupby(["k", "id"]):
        g = g.sort_values("s"); Cs.setdefault(k, {})[pid] = NE[pid] * np.interp(np.log(jf.SG), np.log(g.s.values), np.log(g.mse.values), left=np.nan, right=np.nan)
    ks = sorted(k for k in Cs if len(Cs[k]) == len(ids)); off = {i: min(float(np.nanmin(Cs[k][i])) for k in ks) for i in ids}
    T = {(k, i): -2 * np.log(np.array([np.interp(mu, rf.C, t[:, j]) for j in range(len(rf.TAU))]).T) for k in ks for i in ids for t in [rf.table(weights_off(Cs[k][i], off[i]))]}
    for name, groups in SUB.items():
        q = [i for i in ids if grp[i] in groups]
        if len(q) < 2: continue
        Ak = {k: np.sum([T[(k, i)] for i in q], 0) for k in ks}; m = min(a.min() for a in Ak.values()); pk = np.array([Ak[k].min() - m for k in ks]); kb = ks[int(np.argmin(pk))]
        kk = np.linspace(ks[0], ks[-1], 501); okk = kk[np.interp(kk, ks, pk) <= 3.84]; pm = np.min([a.min(1) for a in Ak.values()], 0) - m; okm = mu[pm <= 3.84]; i, j = np.unravel_index(np.argmin(Ak[kb]), Ak[kb].shape)
        a1 = Ak[1.0]; p1 = a1.min(1) - a1.min(); ok1 = mu[p1 <= 3.84]
        rows.append(dict(**tags, subset=name, units=len(q), k_best=kb, k_lo95=round(float(okk.min()), 3), k_hi95=round(float(okk.max()), 3), s_median=float(f"{np.exp(mu[i]):.3g}"), s_lo95=float(f"{np.exp(okm.min()):.3g}"), s_hi95=float(f"{np.exp(okm.max()):.3g}"),
                         tau=float(f"{rf.TAU[j]:.3g}"), dev_k1=round(float(a1.min() - m), 1), s_median_k1=float(f"{np.exp(mu[int(np.argmin(p1))]):.3g}"), s_lo95_k1=float(f"{np.exp(ok1.min()):.3g}"), s_hi95_k1=float(f"{np.exp(ok1.max()):.3g}")))
    return rows


def kfree():
    """The random-effects reading with the narrowing strength k free: median, spread and k fitted together (one n_eff per
    profile for every k), for all profiles and for the instrument subsets. -> figures/random_effects_k_free.csv"""
    A = pd.read_csv(F / "narrowing_strength_curves_measured.csv"); J = pd.read_csv(F / "joint_fit_curves.csv"); D = stack(A, J); D = D[D.k > 0]; rows = []
    SUB = {"all": MAIN, "without the second reactor": [g for g in MAIN if g != "Second reactor"], "EDS": ["Yim 2020 EDS"], "Yim reflectometry": ["Yim 2020 reflectometry"], "sample 8 scans": ["Yim 2020 sample 8 single scans"]}
    for (fam, smear, w), V in D.groupby(["family", "smear", "window"]): rows += kfree_rows(V, SUB, family=fam, smear=smear, window=w)
    R = pd.DataFrame(rows); R.to_csv(F / "random_effects_k_free.csv", index=False); pd.set_option("display.width", 260); pd.set_option("display.max_rows", 400); print(R.to_string(index=False))


# ---------------------------------------------------------------------------------------------- floor held, peaks masked
def floor_level(p):
    z, y = p["z"], p["y"]; a = (z >= 1.3 * p["z50"]) & (z <= 1.8 * p["z50"]); return (max(float(np.median(y[a])), 0.0), int(a.sum())) if a.sum() >= 7 else (None, int(a.sum()))


def peak_mask(p):
    """True for points kept: optical profiles lose the points that stand above a running median of 9 points by more than
    3 robust standard deviations (1.4826 x the median absolute deviation of the differences)."""
    y = p["y"]; n = len(y)
    if p["inst"] != "optical" or n < 15: return np.ones(n, bool)
    med = np.array([np.median(y[max(0, i - 4):min(n, i + 5)]) for i in range(n)]); d = y - med; sd = 1.4826 * np.median(np.abs(d - np.median(d))); return d <= 3 * max(sd, 1e-4)


def floor_task(t):
    p, fam, narrow, smear, w, tag = t; rows = jf.one((p, fam, narrow, smear, w))
    for r in rows: r["treatment"] = tag
    return rows


def floor():
    P = [p for p in jf.profiles() if p["group"] in MAIN]; T = []; info = []
    for p in P:
        fl, npts = floor_level(p); keep = peak_mask(p); a = dict(p); a["floor_fixed"] = fl; b = dict(a); b["z"] = p["z"][keep]; b["y"] = p["y"][keep]
        w18 = (p["z"] >= 0.1 * p["z50"]) & (p["z"] <= 1.8 * p["z50"]); info.append(dict(id=p["id"], inst=p["inst"], points_behind_front=npts, floor_level=fl, points_in_window=int(w18.sum()), points_masked=int((~keep & w18).sum())))
        for fam in ("hydraulic", "gas"):
            for narrow in (True, False):
                for smear in (("stated", "15um") if p["inst"] == "optical" else ("stated",)):
                    for w in jf.WINDOWS: T += [(a, fam, narrow, smear, w, "floor measured"), (b, fam, narrow, smear, w, "floor measured, peaks masked")]
    pd.DataFrame(info).to_csv(F / "floor_mask_points.csv", index=False); print(pd.DataFrame(info).to_string(index=False)); print(len(T), "tasks", flush=True); out = []
    with Pool(NW) as pool:
        for i, r in enumerate(pool.imap_unordered(floor_task, T, chunksize=2)):
            out += r
            if i % 100 == 0: print(i, "of", len(T), flush=True)
    pd.DataFrame(out).to_csv(F / "joint_fit_curves_floor.csv", index=False); print("written", len(out)); floor_analyse()


def as_profiles(V):
    """The profile dictionaries of random_effects.curves from a table of fit curves of one variant."""
    bad = set(V[V.kernel_short].id) | {i for i, h in V.groupby("id") if h.s.max() < 0.2}; P = {}
    for pid, h in V.groupby("id"):
        if pid in bad: continue
        L, neff, h = jf.curve(h); P[pid] = dict(L=L, neff=neff, group=h.group.iloc[0], inst=h.inst.iloc[0], fill=float(h.fill_meas.iloc[0]))
    return P, sorted(bad)


def re_rows(P, ids, **tags):
    r = rf.fit([rf.weights(P[i]["L"]) for i in ids], [P[i]["fill"] for i in ids]); iv = [jf.interval(P[i]["L"]) for i in ids]
    return dict(**tags, units=len(ids), no_upper_limit=sum(v[4] for v in iv), no_lower_limit=sum(v[3] for v in iv), **{c: float(f"{r[c]:.3g}") for c in ("s_median", "s_lo95", "s_hi95", "tau", "beta", "beta_lo95", "beta_hi95", "s_single")})


def floor_analyse():
    V = pd.read_csv(F / "joint_fit_curves_floor.csv"); e = V[V.inst != "optical"].copy(); e["smear"] = "15um"; V = pd.concat([V, e], ignore_index=True); rows = []
    for (tr, fam, narrow, smear, w), g in V.groupby(["treatment", "family", "narrowing", "smear", "window"]):
        P, bad = as_profiles(g); ids = [i for i in P if P[i]["group"] in MAIN]; rows.append(re_rows(P, ids, treatment=tr, family=fam, narrowing=narrow, smear=smear, window=w, subset="all", left_out=" ".join(bad)))
        for sub, grp in (("EDS", "Yim 2020 EDS"), ("Yim reflectometry", "Yim 2020 reflectometry"), ("sample 8 scans", "Yim 2020 sample 8 single scans")):
            q = [i for i in ids if P[i]["group"] == grp]
            if len(q) > 1: rows.append(re_rows(P, q, treatment=tr, family=fam, narrowing=narrow, smear=smear, window=w, subset=sub, left_out=""))
    R = pd.DataFrame(rows); R.to_csv(F / "random_effects_floor.csv", index=False); pd.set_option("display.width", 260); pd.set_option("display.max_rows", 500)
    print(R[R.subset == "all"].drop(columns=["left_out"]).to_string(index=False))


def kfloor_task(t):
    p, fam, k, w, tag = t; a = dict(p); a["fill_meas"] = k * p["fill_meas"]; rows = jf.one((a, fam, True, "stated", w))
    for r in rows: r.update(k=k, treatment=tag, fill_true=round(p["fill_meas"], 4))
    return rows


def kfloor():
    """The strength of narrowing with the floor held (and the peaks masked): the fits of floor() at k = 0.5 to 1.1 with
    the stated spot; k = 0 and k = 1 are the fits of floor(). -> figures/joint_fit_curves_floor_k.csv, k_scan_floor.csv"""
    P = [p for p in jf.profiles() if p["group"] in MAIN]; T = []; old = pd.read_csv(F / "joint_fit_curves_floor_k.csv") if (F / "joint_fit_curves_floor_k.csv").exists() else None
    todo = [k for k in KFL if old is None or not np.isclose(old.k.unique(), k).any()]                # values of k already in the file are kept
    for p in P:
        fl, npts = floor_level(p); keep = peak_mask(p); a = dict(p); a["floor_fixed"] = fl; b = dict(a); b["z"] = p["z"][keep]; b["y"] = p["y"][keep]
        T += [(q, fam, k, w, tag) for q, tag in ((a, "floor measured"), (b, "floor measured, peaks masked")) for fam in ("hydraulic", "gas") for k in todo for w in jf.WINDOWS]
    print(len(T), "tasks, k =", todo, flush=True); out = []
    with Pool(NW) as pool:
        for i, r in enumerate(pool.imap_unordered(kfloor_task, T, chunksize=2)):
            out += r
            if i % 100 == 0: print(i, "of", len(T), flush=True)
    new = pd.DataFrame(out); (new if old is None else pd.concat([old, new], ignore_index=True)).to_csv(F / "joint_fit_curves_floor_k.csv", index=False); print("written", len(out)); kfloor_analyse()


def kfloor_analyse():
    A = pd.read_csv(F / "joint_fit_curves_floor_k.csv"); J = pd.read_csv(F / "joint_fit_curves_floor.csv"); J = J[J.smear == "stated"].copy(); J["k"] = np.where(J.narrowing, 1.0, 0.0)
    D = pd.concat([A, J], ignore_index=True); D = D[D.group.isin(MAIN)]; rows = []
    for (tr, fam, w), V in D.groupby(["treatment", "family", "window"]):
        R, ids = k_table(V); ks = k_summary(R); q = kfree_rows(V[V.k > 0], {"all": MAIN})[0]
        rows.append(dict(treatment=tr, family=fam, smear="stated", window=w, profiles=len(ids), **{f"{c}_{m}": ks[m][c] for m in ks for c in ("k_best", "k_lo95", "k_hi95", "dev_k0", "dev_k1")},
                         **{c: q[c] for c in ("s_median", "s_lo95", "s_hi95", "tau", "s_median_k1", "s_lo95_k1", "s_hi95_k1")}))
    R = pd.DataFrame(rows); R.to_csv(F / "k_scan_floor.csv", index=False); pd.set_option("display.width", 320); pd.set_option("display.max_rows", 400); pd.set_option("display.max_columns", 60); print(R.to_string(index=False))
    by = []                                                                                      # the random-effects reading, with a trend, at each k with the floor held
    for (tr, fam, w), V in D.groupby(["treatment", "family", "window"]):
        for k in sorted(V.k.unique()):
            P, bad = as_profiles(V[np.isclose(V.k, k)]); by.append(re_rows(P, list(P), treatment=tr, family=fam, smear="stated", window=w, k=k))
    B = pd.DataFrame(by); B.to_csv(F / "random_effects_floor_by_k.csv", index=False); print(B.to_string(index=False))
    C = pd.read_csv(F / "joint_fit_curves.csv"); C = C[(C.smear == "stated") & C.group.isin(MAIN)].copy(); C["k"] = np.where(C.narrowing, 1.0, 0.0); C["treatment"] = "floor free"; low = []
    N = pd.read_csv(F / "narrowing_strength_curves_measured.csv"); N = N[(N.smear == "stated") & N.group.isin(MAIN) & ~np.isclose(N.k, 1.0)].copy(); N["treatment"] = "floor free"      # floor free at the other k of narrowing_strength.py
    for (tr, fam, w, k), V in pd.concat([C, N, D], ignore_index=True).groupby(["treatment", "family", "window", "k"]):    # the three least-filled profiles (f = 0.05 and 0.09) with one value
        low.append(dict(treatment=tr, family=fam, smear="stated", window=w, k=k, **low_three(V)))
    Lw = pd.DataFrame(low); Lw.to_csv(F / "low_filling_three.csv", index=False); print(Lw.to_string(index=False))


LOW = ("yim09_refl", "yim_eds_250_left", "yim_eds_250_right")


def low_three(V):
    """One value of s for the three least-filled profiles: best value, 95 % interval and the test that they share it."""
    from scipy.stats import chi2
    P, bad = as_profiles(V); ids = [i for i in LOW if i in P]; T = np.sum([P[i]["L"] for i in ids], 0); s, lo, hi, nl, nu = jf.interval(T); dev = float(np.nanmin(T) - sum(np.nanmin(P[i]["L"]) for i in ids))
    return dict(profiles=len(ids), s=float(f"{s:.3g}"), s_lo95=float(f"{lo:.3g}"), s_hi95=float(f"{hi:.3g}"), no_upper_limit=nu, dev_one_value=round(dev, 2), p_one_value=round(float(chi2.sf(dev, len(ids) - 1)), 3))


# ---------------------------------------------------------------------------------------------- model profiles through the fits
def surrogate(r, rng):
    n = len(r); A = np.abs(np.fft.rfft(r - r.mean())); ph = rng.uniform(0, 2 * np.pi, len(A)); ph[0] = 0.0
    if n % 2 == 0: ph[-1] = 0.0
    return np.fft.irfft(A * np.exp(1j * ph), n)


def synth(p, case, s_true, seed):
    """The profile p replaced by a model curve at s_true (hydraulic model, stated spot) on its own grid, with noise."""
    narrow = case == "narrowing"; K, n, fill, spot_um, spot, zw, yw = jf.setup(p, "hydraulic", narrow, "stated", 1.8); sk = min(K, key=lambda q: abs(np.log(q / s_true)))
    t = jf.fit_run(p, K[sk], fill, n, spot, zw, yw)
    if t is None: return None
    best = min((b for b in (jf.fit_run(p, run, fill, n, spot, zw, yw) for run in K.values()) if b is not None), key=lambda b: b[0])       # residuals of the profile's own best fit in this model
    m = t[2] * jf.mt.cumulative(K[sk], t[1], fill, zw, spot, n) + t[3]; rng = np.random.default_rng(100000 * seed + zlib.crc32(p["id"].encode()) % 99991)
    q = dict(p); q["z"] = zw.copy(); q["y"] = m + surrogate(best[4], rng); q["s_true"] = sk; return q


def inject_task(t):
    q, k, w, case, seed = t; a = dict(q); a["fill_meas"] = k * q["fill_meas"]; rows = jf.one((a, "hydraulic", k > 0, "stated", w))
    for r in rows: r.update(k=k, case=case, seed=seed, s_true=q["s_true"], fill_true=round(q["fill_meas"], 3))
    return rows


def synth_task(t):
    p, case, s, seed = t; return (case, s, seed, synth(p, case, s, seed))


def inject():
    P = [p for p in jf.profiles() if p["group"] in MAIN]; G = [(p, c, s, sd) for (c, s) in CASES for sd in SEEDS for p in P]; T = []
    with Pool(NW) as pool: S = pool.map(synth_task, G, chunksize=4)
    for case, s, seed, q in S:
        if q is None: continue
        T += [(q, k, w, f"{case} {s:g}", seed) for k in KSYN for w in jf.WINDOWS]
    print(len(S), "model profiles,", sum(q is None for *_, q in S), "not placed,", len(T), "tasks", flush=True); out = []
    with Pool(NW) as pool:
        for i, r in enumerate(pool.imap_unordered(inject_task, T, chunksize=2)):
            out += r
            if i % 200 == 0: print(i, "of", len(T), flush=True)
    pd.DataFrame(out).to_csv(F / "injection_curves.csv.gz", index=False); print("written", len(out)); inject_analyse()


def inject_analyse():
    V = pd.read_csv(F / "injection_curves.csv.gz"); rows = []
    for (case, seed, w), g in V.groupby(["case", "seed", "window"]):
        g = g.copy(); g["fill_meas"] = g.fill_true; R, ids = k_table(g); ks = k_summary(R, cols=("one_value", "random_effects"))
        for k, tag in ((1.0, "narrowing gap"), (0.0, "fixed gap")):
            P, bad = as_profiles(g[np.isclose(g.k, k)]); q = list(P)
            rows.append(re_rows(P, q, case=case, s_true=float(g.s_true.iloc[0]), seed=seed, window=w, fitted_with=tag, k_best_one_value=ks["one_value"]["k_best"], k_best_random_effects=ks["random_effects"]["k_best"],
                                dev_k0_one_value=ks["one_value"]["dev_k0"], dev_k1_one_value=ks["one_value"]["dev_k1"], dev_k0_random_effects=ks["random_effects"]["dev_k0"], dev_k1_random_effects=ks["random_effects"]["dev_k1"]))
    R = pd.DataFrame(rows); R.to_csv(F / "injection_recovery.csv", index=False); pd.set_option("display.width", 300); pd.set_option("display.max_rows", 500); print(R.to_string(index=False))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[1:2] == ["analyse"]: {"floor": floor_analyse, "inject": inject_analyse, "kscan": kscan, "kfloor": kfloor_analyse}[a[0]]()
    else: {"kscan": kscan, "kfree": kfree, "floor": floor, "kfloor": kfloor, "inject": inject}[a[0]]()
