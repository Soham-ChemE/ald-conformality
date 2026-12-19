"""Figures 1 to 5 and the table-of-contents graphic of the manuscript. Model curves are recomputed from the
kernels; every plotted number of the fits comes from the result files of joint_fit.py, front_over_limit.py, bias_rule.py,
published_values.py and paired_broadening.py.
  PYTHONPATH=src .venv/bin/python docs/paper/jpcc_figures.py   -> docs/paper/figures/jpcc_fig1..5.png, jpcc_toc.png
"""
import sys, io, json, contextlib, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(Path(__file__).parent)); FIG = ROOT / "figures"; OUT = ROOT / "docs/paper/figures"
with contextlib.redirect_stdout(io.StringIO()):
    import profile_fits as pf, mechanism_test as mt, joint_fit as jf
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "legend.fontsize": 6.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "font.family": "Arial", "figure.dpi": 150, "savefig.dpi": 600, "lines.linewidth": 1.2, "axes.linewidth": 0.6})
BLUE, RED, GREY = "#1f5fa8", "#c0392b", "0.45"
REF = dict(smear="stated", window=1.8)                          # the reference variant of the figures: stated spot, window to 1.8 half depths
def pfmt(p):
    """p-value with a typeset power of ten"""
    t = f"{p:.2g}"
    if "e-" not in t: return t
    m, e = t.split("e-"); return m + r" × 10$^{-" + str(int(e)) + "}$"

def lab(a, t): a.text(0.03, 0.96, t, transform=a.transAxes, va="top", ha="left", fontsize=9, fontweight="bold")


def exposure_for(run, fill, n, z50):
    xg = np.arange(2.0, 2.4 * z50, 2.0); E = run[0]; lo, hi = E[1], E[-1]
    for _ in range(40):
        m = np.sqrt(lo * hi); d = jf.half_depth(run, m, fill, n, xg); lo, hi = (m, hi) if (np.isfinite(d) and d < z50) else (lo, m)
    return np.sqrt(lo * hi)


def fig1():
    fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.55)); K = pf.kern("hyd_deep"); x = np.arange(2.0, 330, 1.0); f = 0.2; fig.set_size_inches(7.0, 2.7)
    for s, ls in ((0.005, ":"), (0.02, "--"), (0.06, "-")):
        sk = min(K, key=lambda q: abs(np.log(q / s))); run = K[sk]
        for fill, col in ((0.0, BLUE), (f, RED)):
            e = exposure_for(run, fill, 1.0, 215.0); y = mt.cumulative(run, e, fill, x, 0.0, 1.0); ax[0].plot(x, y / y[:3].mean(), ls, color=col, lw=1.1)
    zl = np.array([215 - 0.5 * 215 * f / (1 - f / 2), 215 + 0.5 * 215 * f / (1 - f / 2)]); ax[0].plot(zl, [1, 0], "-", color="k", lw=0.6)
    ax[0].plot([], [], "-", color=BLUE, label="fixed gap"); ax[0].plot([], [], "-", color=RED, label="narrowing gap, f = 0.2"); ax[0].plot([], [], "-", color="k", lw=0.6, label="step-front limit, eq 3")
    for s, ls in ((0.005, ":"), (0.02, "--"), (0.06, "-")): ax[0].plot([], [], ls, color=GREY, label=f"s = {s:g}")
    ax[0].set_xlim(40, 320); ax[0].set_ylim(-0.03, 1.62); ax[0].set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); ax[0].set_xlabel("depth x/H"); ax[0].set_ylabel("thickness / plateau"); ax[0].legend(loc="upper right", ncol=2, frameon=False, handlelength=1.6, columnspacing=0.8, borderaxespad=0.2, fontsize=5.4); ax[0].text(0.03, 0.96, "a", transform=ax[0].transAxes, va="top", fontsize=9, fontweight="bold")
    D = pd.read_csv(FIG / "front_over_limit.csv"); a = ax[1]; a.axhline(1.0, color="k", lw=0.8); a.axhspan(0.8, 1.0, color="0.9", lw=0)
    G = [("Table 1", "reflectometry, tabulated slopes", "o", "none", BLUE), ("single scans", "reflectometry, single scans (sample 8)", "D", BLUE, BLUE), ("SEM-EDS", "EDS line scans", "s", RED, RED)]
    for key, name, mk, fc, ec in G:
        d = D[D.source.str.contains(key)]; a.errorbar(d.fill_measured_inputs, d.R_measured_inputs, yerr=d.R_sd, fmt=mk, ms=3.5, mfc=fc, mec=ec, ecolor=ec, elinewidth=0.5, capsize=1.2, lw=0, label=name)
    d = D[D.source.str.startswith("second reactor, guide") & D.front.str.contains("nominal")]; a.errorbar(d.fill_measured_inputs, d.R_measured_inputs, yerr=d.R_sd, fmt="^", ms=4, mfc="k", mec="k", ecolor="k", elinewidth=0.5, capsize=1.2, lw=0, label="second reactor, film as read")
    d = D[D.source.str.contains("growth per cycle")]; a.errorbar(d.fill_measured_inputs, d.R_measured_inputs, yerr=d.R_sd, fmt="^", ms=4, mfc="none", mec="k", ecolor="k", elinewidth=0.5, capsize=1.2, lw=0, label="second reactor, 0.095 nm per cycle")
    P = pd.read_csv(FIG / "published_values.csv"); P = P[P.source.str.startswith(("Perez", "Haimi 2021", "Gao 2015", "Yim 2022"))]
    a.errorbar(P.fill, (P.v_low + P.v_high) / 2, yerr=(P.v_high - P.v_low) / 2, fmt="x", ms=4, color="0.35", elinewidth=0.5, capsize=1.2, lw=0, label="other published fronts (Table S7.1)")
    a.set_xlim(0, 0.46); a.set_ylim(0, 2.15); a.set_xlabel("filled fraction f"); a.set_ylabel("v = slope × depth / steepest front"); a.legend(loc="upper right", frameon=False, handletextpad=0.2, borderaxespad=0.2, fontsize=6); a.text(0.04, 0.04, "b", transform=a.transAxes, fontsize=9, fontweight="bold")
    T = pd.read_csv(ROOT / "data/lhar_profiles/yim2020_table1.csv"); T = T[(T.cycles == 500) & (T.H_nm == 500) & (T.magnification == 50) & T.pillar_layout.isin(["v1a", "v1b"])]; a = ax[2]
    a.loglog(T.x50_tilde, T.slope_dtheta_dxtilde, "o", ms=4, mfc="none", mec=BLUE, label="eight samples, 500 cycles"); c, cv = np.polyfit(np.log(T.x50_tilde), np.log(T.slope_dtheta_dxtilde), 1, cov="unscaled"); se = float(np.sqrt(cv[0, 0] * np.sum((np.log(T.slope_dtheta_dxtilde) - np.polyval(c, np.log(T.x50_tilde))) ** 2) / (len(T) - 2))); g = np.array([180, 300.0])
    a.loglog(g, np.exp(c[1]) * g ** c[0], "-", color=BLUE, lw=0.9, label=f"power law, exponent {c[0]:.2f} ± {se:.2f}"); fm = float((2 * T.S_IIb_nm / 500).mean()); a.loglog(g, (1 - fm / 2) / fm / g, "-", color="k", lw=0.8, label=f"steepest front, eq 3 (n = 1, f = {fm:.2f})")
    a.loglog(g, T.slope_dtheta_dxtilde.mean() * np.ones(2), ":", color=GREY, label="fixed gap, fixed s (exponent near 0)")
    a.set_xlabel("half-thickness depth z$_{50}$ (gap heights)"); a.set_ylabel("front slope (per gap height)"); a.set_xticks([200, 250, 300]); a.set_xticklabels(["200", "250", "300"]); a.set_ylim(0.0066, 0.027); a.set_yticks([0.01, 0.015, 0.02, 0.025]); a.set_yticklabels(["0.010", "0.015", "0.020", "0.025"]); a.minorticks_off()
    a.legend(loc="lower left", frameon=False, fontsize=5.4, borderaxespad=0.2); a.text(0.90, 0.96, "c", transform=a.transAxes, va="top", fontsize=9, fontweight="bold"); fig.tight_layout(pad=0.4, w_pad=0.8); fig.savefig(OUT / "jpcc_fig1.png"); plt.close(fig)
    return dict(fixed_cycle_exponent=float(c[0]), se=se, n=len(T), fill_mean=fm)


def fig2():
    """(a, b) per-profile sticking coefficient against the measured filled fraction, fixed and narrowing gap, with the
    random-effects median and scatter (narrowing) and the fitted trend (fixed gap); (c) -2 ln L against the narrowing strength."""
    P = pd.read_csv(FIG / "joint_fit_profiles.csv"); R = pd.read_csv(FIG / "random_effects_summary.csv"); R = R[(R.analysis == "main") & (R.smear == REF["smear"]) & (R.window == REF["window"])]
    fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.85), gridspec_kw=dict(width_ratios=[1, 1, 0.82])); out = {}
    for a, fam, name, t in zip(ax[:2], ("hydraulic", "gas"), ("hydraulic model, n = 1", "carrier-gas model, n = 0.92"), "ab"):
        for narrow, col, mk, dx in ((False, BLUE, "o", -0.004), (True, RED, "s", 0.004)):
            d = P[(P.family == fam) & (P.narrowing == narrow) & (P.smear == REF["smear"]) & (P.window == REF["window"]) & (P.kernel_too_short != True) & ~P.id.str.contains("gpc0104|arts|epma")]
            for r in d.itertuples():
                eds = "eds" in r.id; other = not r.id.startswith("yim"); up = bool(r.no_upper_limit)
                a.plot([r.fill_meas + dx] * 2, [r.s_lo95, r.s_hi95], "-", color=col, lw=0.5, alpha=0.8)
                a.plot(r.fill_meas + dx, r.s_best, "^" if other else mk, ms=3.6 if not other else 4.2, mfc=col if eds or other else "none", mec=col, mew=0.7)
                if up: a.plot(r.fill_meas + dx, 0.2, marker=7, ms=4, color=col, clip_on=False)
            q = R[(R.family == fam) & (R.narrowing == narrow)].iloc[0]; g = np.linspace(0.03, 0.44, 50)
            if narrow:
                a.axhline(q.s_median, color=col, lw=1.0); a.fill_between(g, q.s_median / q.factor_1sd, q.s_median * q.factor_1sd, color=col, alpha=0.10, lw=0)
                lbl = f"narrowing gap: median {q.s_median:.2g}, scatter ×/÷ {q.factor_1sd:.1f};\ntrend {q.beta:+.1f} ({q.beta_lo95:+.1f} to {q.beta_hi95:+.1f}) per unit f"
            else:
                a.plot(g, q.s_trend_at_mean_f * np.exp(q.beta * (g - q.f_mean)), "--", color=col, lw=1.0)
                lbl = f"fixed gap: trend {q.beta:+.1f} ({q.beta_lo95:+.1f} to {q.beta_hi95:+.1f}) per unit f"
            a.text(0.97, 0.985 if narrow else 0.035, lbl, color=col, fontsize=5.6, ha="right", va="top" if narrow else "bottom", transform=a.transAxes, bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.85))
            out[f"{fam}_{'narrowing' if narrow else 'fixed'}"] = dict(median=q.s_median, factor=q.factor_1sd, beta=q.beta)
        a.axhspan(0.004, 0.00572, color="0.85", lw=0, zorder=0); a.text(0.006, 0.0048, "benchmark\nvalues", fontsize=5.8, va="center", color="0.3")
        a.set_yscale("log"); a.set_ylim(0.0009, 1.6); a.set_xlim(0, 0.44); a.set_xlabel("filled fraction f (measured inputs)"); a.set_title(name); lab(a, t)
    ax[0].set_ylabel("fitted sticking coefficient s"); ax[1].set_yticklabels([])
    N = pd.read_csv(FIG / "narrowing_strength_measured.csv"); K3 = pd.read_csv(FIG / "k_scan_models.csv"); a = ax[2]      # k_scan_models.csv: docs/paper/robustness_checks.py kscan
    for fam, col, name in (("hydraulic", "k", "hydraulic"), ("gas", RED, "carrier gas")):
        d = N[(N.set == "all") & (N.family == fam) & (N.smear == REF["smear"]) & (N.window == REF["window"])].sort_values("k"); out[f"dev_k0_{fam}"] = float(d[d.k == 0].dev_k.iloc[0])
        d = K3[(K3.family == fam) & (K3.smear == REF["smear"]) & (K3.window == REF["window"])].sort_values("k"); e = d[d.k > 0]
        for c, ls, mname in (("one_value", "-", "one s"), ("random_effects", "--", "scatter in s"), ("free_per_profile", ":", "s per profile")):
            k0 = float(d[d.k == 0]["dev_" + c].iloc[0]); out[f"dev_k0_{fam}_{c}"] = k0; out[f"k_best_{fam}_{c}"] = float(d.k[d["dev_" + c].idxmin()])
            a.plot(e.k, e["dev_" + c], ls, color=col, lw=0.9, marker="o" if c == "one_value" else None, ms=2.2)
    for sub in ("EDS", "Yim reflectometry"):                                                                             # each instrument alone, hydraulic model: numbers for the text
        d = N[(N.set == sub) & (N.family == "hydraulic") & (N.smear == REF["smear"]) & (N.window == REF["window"])]; out[f"dev_k0_hydraulic_{sub.split()[-1]}"] = float(d[d.k == 0].dev_k.iloc[0])
    a.axvline(1.0, ymax=0.60, color="0.5", lw=0.6, ls="-"); a.set_xlabel("narrowing strength k (stretch k f)"); a.set_ylabel("Δ(−2 ln L), summed over profiles"); a.set_ylim(-5, 300); a.set_xlim(0.67, 1.23); lab(a, "c")
    hc = [plt.Line2D([], [], color="k", lw=0.9, label="hydraulic"), plt.Line2D([], [], color=RED, lw=0.9, label="carrier gas"), plt.Line2D([], [], color="0.4", lw=0.9, marker="o", ms=2.2, label="one s for all"),
          plt.Line2D([], [], color="0.4", lw=0.9, ls="--", label="scatter in s"), plt.Line2D([], [], color="0.4", lw=0.9, ls=":", label="s per profile")]
    a.legend(handles=hc, loc="upper left", frameon=False, bbox_to_anchor=(0.13, 1.0), fontsize=5.4, handlelength=2.0, labelspacing=0.3, borderaxespad=0.3)
    h = [plt.Line2D([], [], marker="o", mfc="none", mec=BLUE, color=BLUE, lw=0.5, ms=3.6, label="fixed gap"), plt.Line2D([], [], marker="s", mfc="none", mec=RED, color=RED, lw=0.5, ms=3.6, label="narrowing gap"),
         plt.Line2D([], [], marker="s", mfc="0.3", mec="0.3", lw=0, ms=3.6, label="EDS (filled)"), plt.Line2D([], [], marker="^", mfc="0.3", mec="0.3", lw=0, ms=4.2, label="other sources"), plt.Line2D([], [], marker=7, color="0.3", lw=0, ms=4, label="no upper limit below 0.2")]
    fig.legend(handles=h, loc="lower center", frameon=False, ncol=5, columnspacing=1.2, fontsize=6.6); fig.tight_layout(pad=0.4, w_pad=0.6, rect=(0, 0.07, 1, 1)); fig.savefig(OUT / "jpcc_fig2.png"); plt.close(fig); return out


def fig3():
    PR = {p["id"]: p for p in jf.profiles()}; S = pd.read_csv(FIG / "joint_fit_summary.csv"); out = {}
    q = S[(S.family == "hydraulic") & (S.smear == REF["smear"]) & (S.window == REF["window"]) & (S.set == "Low filling (f <= 0.11)")].set_index("narrowing").s_joint
    ids = [("yim03_refl", "Yim 2020, sample 3"), ("ylilammi2018_fig6", "Ylilammi 2018, Fig. 6"), ("second_reactor_500", "second reactor, 500 cycles"), ("yim_eds_1000_left", "Yim 2020, EDS, 1000 cycles"), ("gao2015_fig5a", "Gao 2015, 1109 cycles"), ("haimi2021_A_opt", "Haimi 2021, 1080 cycles")]
    fig, ax = plt.subplots(2, 3, figsize=(7.0, 4.1), sharey=True)
    for a, (pid, name), t in zip(ax.ravel(), ids, "abcdef"):
        p = PR[pid]; w = (p["z"] >= 0.1 * p["z50"]) & (p["z"] <= REF["window"] * p["z50"]); a.plot(p["z"][w], p["y"][w], ".", color="0.3", ms=2.4, label="measured")
        for narrow, col, ls in ((False, BLUE, "--"), (True, RED, "-")):
            g, m, rms, sk = jf.curve_at(p, "hydraulic", narrow, REF["smear"], REF["window"], float(q[narrow])); a.plot(g, m, ls, color=col, lw=1.1, label=f"{'narrowing' if narrow else 'fixed'} gap, s = {sk:g}: rms {rms:.3f}"); out[f"{pid}_{'with' if narrow else 'without'}"] = (sk, round(rms, 4))
        a.set_title(f"{name}, f = {p['fill_meas']:.2f}", fontsize=7.5); a.legend(loc="upper right", frameon=False, fontsize=6, handlelength=1.6, borderaxespad=0.1); a.set_ylim(-0.05, 1.45); lab(a, t)
    for a in ax[1]: a.set_xlabel("depth x/H")
    for a in ax[:, 0]: a.set_ylabel("thickness / plateau")
    fig.tight_layout(pad=0.4, w_pad=0.6, h_pad=0.8); fig.savefig(OUT / "jpcc_fig3.png"); plt.close(fig); return out


def fig4():
    E = {(c["cycles"], c["channel"]): c for c in json.loads((ROOT / "docs/blindtest/v2/posthoc/eds_cycle_series_curves.json").read_text())}; fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.6), sharey=True, gridspec_kw=dict(width_ratios=[1, 1, 0.9])); out = {}
    def smooth(x, y, w): return np.array([y[np.abs(x - xi) <= w / 2].mean() for xi in x])
    for a, (sample, cyc), t in zip(ax[:2], ((2, 500), (11, 1000)), "ab"):
        r = pd.read_csv(ROOT / f"data/blind_revealed_v2/yim2020_s{sample:02d}.csv"); r = r[r.x_um > 2].sort_values("x_um"); xr, yr = r.x_um.values, r.thickness_over_plateau.values
        c = E[(cyc, "left")]; o = np.argsort(c["z"]); xe = np.array(c["z"])[o] * 0.5; ye = np.array(c["y"])[o]; g = np.arange(xe.min(), xe.max(), 0.5); ye = np.interp(g, xe, ye); xe = g
        k = int(np.argmax(pd.Series(yr).rolling(3, center=True, min_periods=1).median().values < 0.5)); x50 = xr[k]; win = (xr > 0.5 * x50) & (xr < 1.5 * x50); ys = smooth(xe, ye, 15.0); best = None
        for d in np.arange(-15, 15.01, 0.5):
            m = np.interp(xr[win] - d, xe, ys); cc = np.linalg.lstsq(np.c_[m, np.ones_like(m)], yr[win], rcond=None)[0]; q = float(np.sqrt(np.mean((cc[0] * m + cc[1] - yr[win]) ** 2)))
            if best is None or q < best[0]: best = (q, d, cc)
        m0 = np.interp(xr[win], xe, ye); raw = float(np.sqrt(np.mean((m0 - yr[win]) ** 2)))
        a.plot(xr, yr, "o", ms=2.6, mfc="none", mec=BLUE, mew=0.6, label="reflectometry"); a.plot(xe, ye, "-", color="0.55", lw=0.7, label=f"EDS as measured\n(rms {raw:.3f})")
        a.plot(xe + best[1], best[2][0] * ys + best[2][1], "-", color=RED, lw=1.2, label=f"EDS, 15 µm smear\n+ floor {best[2][1]:.3f} (rms {best[0]:.3f})")
        a.set_xlim(0.35 * x50, 1.75 * x50); a.set_ylim(-0.05, 1.3); a.set_xlabel("depth (µm)"); a.set_title(f"sample {sample}, {cyc} cycles"); a.legend(loc="center right", frameon=False, fontsize=5.6, handlelength=1.4); lab(a, t); out[sample] = dict(rms_raw=round(raw, 4), rms_smear_floor=round(best[0], 4), floor=round(float(best[2][1]), 3), shift_um=float(best[1]))
    a = ax[2]; o = pd.read_csv(ROOT / "data/blind_revealed_v2/haimi2021_A_opt.csv").sort_values("x_over_H"); e = pd.read_csv(ROOT / "data/lhar_profiles/haimi2021_fig8_A_xray.csv").sort_values("x_over_H")
    a.plot(o.x_over_H, o.thickness_over_plateau, "o", ms=2.2, mfc="none", mec=BLUE, mew=0.5, label="optical reflectometry"); a.plot(e.x_over_H, e.thickness_over_plateau, "-", color="0.25", lw=1.0, label="ED-EPMA")
    a.set_xlim(100, 300); a.set_xlabel("depth (gap heights)"); a.set_title("Haimi 2021, specimen A"); a.legend(loc="center right", frameon=False, fontsize=5.6, handlelength=1.4); lab(a, "c")
    out["haimi_points"] = dict(optical=len(o), epma=len(e))
    ax[0].set_ylabel("signal / plateau"); fig.tight_layout(pad=0.4, w_pad=0.6); fig.savefig(OUT / "jpcc_fig4.png"); plt.close(fig); return out


def fig5():
    B = pd.read_csv(FIG / "bias_rule_points.csv"); R = pd.read_csv(FIG / "bias_rule.csv"); P = pd.read_csv(FIG / "published_values.csv"); fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.1), gridspec_kw=dict(width_ratios=[1, 1.25]))
    a = ax[0]; b = B[~B.reading_above_table & np.isfinite(B.bias)]; a.semilogy(b.v, b.bias, ".", color="0.6", ms=1.8, alpha=0.6, rasterized=True)
    mid = [0.1, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.975]; a.semilogy(mid, R.bias_median, "o-", color=RED, ms=3, lw=1.0, label="median"); a.semilogy(mid, R.bias_max, "v--", color="k", ms=3, lw=0.7, label="largest in the tables")
    for lo, hi, c in ((0, 0.5, "#dcebd5"), (0.5, 0.8, "#f6e7bd"), (0.8, 1.06, "#f2cfc9")): a.axvspan(lo, hi, color=c, lw=0, zorder=0)
    a.axhline(1, color="k", lw=0.5); a.set_xlim(0, 1.06); a.set_ylim(0.6, 30); a.set_xlabel("v"); a.set_ylabel("true s / s read with a fixed gap"); a.legend(loc="upper left", frameon=False, bbox_to_anchor=(0.08, 0.9)); lab(a, "a")
    a = ax[1]; T = P[P.reported_value.notna() & P.true_over_reported_low.notna()].reset_index(drop=True)
    for lo, hi, c in ((0, 0.5, "#dcebd5"), (0.5, 0.8, "#f6e7bd"), (0.8, 1.2, "#f2cfc9")): a.axvspan(lo, hi, color=c, lw=0, zorder=0)
    for i, r in T.iterrows():
        y = len(T) - 1 - i; a.plot([r.v_low, r.v_high], [y, y], "-", color="k", lw=1.6, solid_capstyle="butt"); a.plot((r.v_low + r.v_high) / 2, y, "o", ms=3.4, mec="k", mfc="white" if r.source.startswith("Rose") else "k")
    def nice(t):
        import re
        t = re.sub(r"e-(\d)", lambda m: " × 10$^{-" + m.group(1) + "}$", t); t = t.replace("H2O", "H$_2$O").replace(" C:", " °C:").replace("13.9 slope^2 = ", "slope relation gives ").replace("(2-7)", "(2–7)").replace("(0.5-2)", "(0.5–2)").replace("(0.8-2)", "(0.8–2)").replace("(1.5-2.3)", "(1.5–2.3)"); return t
    lbl = [nice(f"{r.source.split(' (')[0].replace(' Table 2,', ',')}: {r.reported_value}") for r in T.itertuples()]
    a.set_yticks(range(len(T))); a.set_yticklabels(lbl[::-1], fontsize=5.8); a.set_xlim(0, 1.2); a.set_ylim(-0.7, len(T) + 1.5); a.set_xlabel("v of the front the value was read from"); a.yaxis.tick_right(); lab(a, "b")
    a.text(0.28, len(T) + 0.15, "stands\nwithin 1.5×", ha="center", fontsize=6.3); a.text(0.65, len(T) + 0.15, f"up to {R[R.v_bin.isin(['(0.5, 0.6]', '(0.6, 0.7]', '(0.7, 0.8]'])].bias_max.max():.1f}×\nlarger", ha="center", fontsize=6.3); a.text(1.0, len(T) + 0.15, "lower\nbound only", ha="center", fontsize=6.3)
    fig.tight_layout(pad=0.4, w_pad=0.6); fig.savefig(OUT / "jpcc_fig5.png"); plt.close(fig); return dict(rows=len(T), labels=lbl)


def toc():
    """ACS table-of-contents graphic: 3.25 in x 1.75 in. The value fitted to each of the 29 profiles against its filled fraction (hydraulic model,
    reference variant): with a fixed gap it falls with filling (trend of the random-effects reading); with the narrowing gap it scatters about the median."""
    P = pd.read_csv(FIG / "joint_fit_profiles.csv"); R = pd.read_csv(FIG / "random_effects_summary.csv"); R = R[(R.analysis == "main") & (R.family == "hydraulic") & (R.smear == REF["smear"]) & (R.window == REF["window"])]
    fig = plt.figure(figsize=(3.25, 1.75)); a = fig.add_axes([0.135, 0.215, 0.845, 0.755]); g = np.linspace(0.03, 0.44, 50); info = {}
    for narrow, col, mk in ((False, BLUE, "o"), (True, RED, "s")):
        d = P[(P.family == "hydraulic") & (P.narrowing == narrow) & (P.smear == REF["smear"]) & (P.window == REF["window"]) & (P.kernel_too_short != True) & ~P.id.str.contains("gpc0104|arts|epma")]; q = R[R.narrowing == narrow].iloc[0]
        op = d.no_upper_limit.fillna(False).astype(bool) if narrow else pd.Series(False, index=d.index)
        a.plot(d.fill_meas, d.s_best, mk, ms=2.6, mfc=col, mec=col, mew=0.5, alpha=0.85)
        if narrow: a.axhline(q.s_median, color=col, lw=1.1); a.fill_between(g, q.s_lo95, q.s_hi95, color=col, alpha=0.13, lw=0); info["median"] = float(q.s_median)
        else: a.plot(g, q.s_trend_at_mean_f * np.exp(q.beta * (g - q.f_mean)), "--", color=col, lw=1.1); info["fold"] = float(np.exp(-q.beta * (d.fill_meas.max() - d.fill_meas.min())))
    a.axhspan(0.004, 0.00572, color="0.82", lw=0, zorder=0); a.text(0.012, 0.0048, "benchmark values", fontsize=5.6, va="center", color="0.25")
    a.text(0.025, 0.045, f"fixed gap: fitted value falls\n{info['fold']:.0f}-fold as the channel fills", color=BLUE, fontsize=6.0, transform=a.transAxes, va="bottom", ha="left")
    a.text(0.985, 0.965, "narrowing gap: about 0.02, at least 0.007", color=RED, fontsize=6.0, transform=a.transAxes, va="top", ha="right")
    a.set_yscale("log"); a.set_ylim(0.0009, 0.6); a.set_xlim(0, 0.44); a.set_xticks([0, 0.1, 0.2, 0.3, 0.4]); a.set_xlabel("fraction of the channel gap filled by the film", fontsize=7, labelpad=1); a.set_ylabel("sticking coefficient", fontsize=7, labelpad=1); a.tick_params(labelsize=6, length=2)
    fig.savefig(OUT / "jpcc_toc.png"); plt.close(fig); return info

LABEL = {"ylilammi2018_fig6": "Ylilammi 2018", "gao2015_fig5a": "Gao 2015", "haimi2021_A_opt": "Haimi 2021", "second_reactor_250": "second reactor, 250 cycles", "second_reactor_500": "second reactor, 500 cycles"}
SCANS = ["yim08_scan_W100L5mm_20161216", "yim08_scan_W100L5mm_20170121", "yim08_scan_W80L0.5mm_20170121_1st", "yim08_scan_W80L0.5mm_20170121_2nd", "yim08_scan_W80L0.5mm_20170121_3rd", "yim08_scan_W90L1mm_20161221", "yim08_scan_W90L1mm_20170121_1st", "yim08_scan_W90L1mm_20170121_2nd"]
def plabel(pid):
    """short name of a profile of the joint fit"""
    if pid in LABEL: return LABEL[pid]
    if pid.startswith("yim_eds"): _, _, c, ch = pid.split("_"); return f"EDS, {c} cycles, {ch}"
    if pid.startswith("yim08_scan"): return f"sample 8, scan {SCANS.index(pid) + 1}"
    return f"sample {int(pid[3:5])}, reflectometry"


def figS1():
    """every profile of the joint fit with the model at the fixed-gap joint value and the narrowing-gap median of the random-effects reading (hydraulic model)"""
    S = pd.read_csv(FIG / "joint_fit_summary.csv"); q = S[(S.family == "hydraulic") & (S.smear == REF["smear"]) & (S.window == REF["window"]) & (S.set == "All 300 C, two reactors")].set_index("narrowing").s_joint
    R = pd.read_csv(FIG / "random_effects_summary.csv"); q = q.copy(); q[True] = float(R[(R.analysis == "main") & (R.family == "hydraulic") & R.narrowing & (R.smear == REF["smear"]) & (R.window == REF["window"])].s_median.iloc[0])   # narrowing: the median of the random-effects reading
    PR = sorted([p for p in jf.profiles() if p["temp"] == 300 and "gpc" not in p["id"] and "epma" not in p["id"]], key=lambda p: p["fill_meas"]); out = {}
    fig, ax = plt.subplots(6, 5, figsize=(7.0, 8.6)); ax = ax.ravel()
    for a, p in zip(ax, PR):
        w = (p["z"] >= 0.1 * p["z50"]) & (p["z"] <= REF["window"] * p["z50"]); a.plot(p["z"][w], p["y"][w], ".", color="0.3", ms=1.6); r = {}
        for narrow, col, ls in ((False, BLUE, "--"), (True, RED, "-")):
            g, m, rms, sk = jf.curve_at(p, "hydraulic", narrow, REF["smear"], REF["window"], float(q[narrow])); a.plot(g, m, ls, color=col, lw=0.9); r[narrow] = rms
        a.set_title(f"{plabel(p['id'])}, f = {p['fill_meas']:.2f}", fontsize=5.6, pad=2); a.tick_params(labelsize=5, length=2); a.set_ylim(-0.05, 1.3); out[p["id"]] = (round(r[False], 4), round(r[True], 4))
        a.text(0.97, 0.95, f"rms {r[False]:.3f}", color=BLUE, fontsize=5, ha="right", va="top", transform=a.transAxes); a.text(0.97, 0.84, f"rms {r[True]:.3f}", color=RED, fontsize=5, ha="right", va="top", transform=a.transAxes)
    for a in ax[len(PR):]: a.axis("off")
    ax[len(PR)].plot([], [], ".", color="0.3", label="measured"); ax[len(PR)].plot([], [], "--", color=BLUE, label=f"fixed gap, s = {float(q[False]):.2g}"); ax[len(PR)].plot([], [], "-", color=RED, label=f"narrowing gap, s = {float(q[True]):.2g}"); ax[len(PR)].legend(loc="center", frameon=False, fontsize=6.5)
    fig.tight_layout(pad=0.4, w_pad=0.3, h_pad=0.5, rect=(0.025, 0.02, 1, 1)); fig.supxlabel("depth x/H", fontsize=8, y=0.004); fig.supylabel("thickness / plateau", fontsize=8, x=0.004); fig.savefig(OUT / "jpcc_figS1.png", dpi=300); plt.close(fig); return out


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    if "S1" in sys.argv: print(figS1()); sys.exit()
    info = dict(fig1=fig1()); info["fig2"] = fig2(); info["fig3"] = fig3(); info["fig4"] = fig4(); info["fig5"] = fig5(); info["toc"] = toc(); info["figS1"] = figS1()
    (OUT / "jpcc_figures_audit.json").write_text(json.dumps(info, indent=1)); print(json.dumps(info, indent=1))
