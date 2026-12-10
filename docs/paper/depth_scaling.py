"""Does the front slope follow the number of cycles or the smear of a narrowing channel? A test at ONE number of cycles.

Table 1 of Yim et al. (2020) lists, from the authors' own line fits, the half-thickness depth and the front slope of samples
grown with the same 500 cycles in the same 500 nm gap and scanned with the same 50x objective. Their filled fraction is the
same (0.19 to 0.22); their depth differs (192 to 386 gap heights) through the pulse time and from run to run.
  - kinetics whose parameters do not change give a slope that does not depend on the depth (exponent 0);
  - a smear proportional to the depth, as channel narrowing gives, makes slope x depth constant (exponent -1 in its limit);
  - a sticking coefficient that depends on the number of cycles gives no dependence either: the number of cycles is fixed.
The script fits d ln(slope) / d ln(depth) for the measured samples, computes the same exponent for the complete forward model
with and without narrowing (src/aldconf/lhar_slope_table.csv), and compares one-parameter descriptions of all twelve 500 nm
samples scanned at 50x (250, 500, 1000 cycles): constant slope, slope set by the number of cycles, slope x depth at a fixed
fraction of the steepest front (1 - f/2)/(n f).
  .venv/bin/python docs/paper/depth_scaling.py   -> figures/depth_scaling.csv, figures/depth_scaling_merged.csv, figures/depth_scaling_model.csv, figures/depth_scaling_descriptions.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; F = ROOT / "figures"; rng = np.random.default_rng(1)
H = pd.read_csv(ROOT / "data/lhar_profiles/yim2020_table1.csv"); H["fill"] = 2 * H.S_IIb_nm / H.H_nm
H["slope_x_depth"] = H.slope_dtheta_dxtilde * H.x50_tilde; H["steepest"] = (1 - H.fill / 2) / H.fill; H["s_slope_relation"] = 13.9 * H.slope_dtheta_dxtilde ** 2

def exponent(q):
    x, y = np.log(q.x50_tilde.values), np.log(q.slope_dtheta_dxtilde.values); c, cov = np.polyfit(x, y, 1, cov=True)
    boot = [np.polyfit(x[i], y[i], 1)[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(4000)) if np.ptp(x[i]) > 0]
    loo = [np.polyfit(np.delete(x, k), np.delete(y, k), 1)[0] for k in range(len(x))]
    return dict(count=len(q), exponent=round(float(c[0]), 2), se=round(float(np.sqrt(cov[0, 0])), 2), boot_p2_5=round(float(np.percentile(boot, 2.5)), 2), boot_p97_5=round(float(np.percentile(boot, 97.5)), 2),
                leave_one_out_min=round(float(min(loo)), 2), leave_one_out_max=round(float(max(loo)), 2), r=round(float(np.corrcoef(x, y)[0, 1]), 2), depth_min=float(q.x50_tilde.min()), depth_max=float(q.x50_tilde.max()),
                cv_slope=round(float(q.slope_dtheta_dxtilde.std(ddof=1) / q.slope_dtheta_dxtilde.mean()), 3), cv_slope_x_depth=round(float(q.slope_x_depth.std(ddof=1) / q.slope_x_depth.mean()), 3),
                s_slope_relation_min=float(f"{q.s_slope_relation.min():.2g}"), s_slope_relation_max=float(f"{q.s_slope_relation.max():.2g}"))

A = H[(H.cycles == 500) & (H.H_nm == 500) & (H.magnification == 50)]; rows = []
for name, q in (("500 cycles, 500 nm, 50x: standard layouts v1a and v1b", A[A.pillar_layout != "v2a"]), ("same, layout v1b only", A[A.pillar_layout == "v1b"]), ("same, all layouts (v2a: roof reported to hang lower)", A),
                ("same, v1a and v1b, standard pulse 0.1 s only (run-to-run variation alone)", A[(A.pillar_layout != "v2a") & A.pulse_purge_s.str.startswith("0.1-")])):
    rows.append(dict(samples=name, **exponent(q)))
E = pd.DataFrame(rows); E.to_csv(F / "depth_scaling.csv", index=False); pd.set_option("display.width", 250); print(E.to_string(index=False))

# the same exponent in the complete forward model, at fixed s, between depths of 200 and 300 gap heights
T = pd.read_csv(ROOT / "src/aldconf/lhar_slope_table.csv"); T = T[T.slope.notna() & (T.z50 >= 200) & (T.z50 <= 300)]; rows = []
for (tr, spot, fill, s), g in T.groupby(["transport", "spot_gaps", "fill", "s"]):
    if tr in ("hydraulic", "gas300", "free") and spot in (0.0, 11.0) and fill in (0.0, 0.2) and g.z50.nunique() >= 3:
        rows.append(dict(transport=tr, spot_gaps=spot, fill=fill, s=s, depths=g.z50.nunique(), exponent=round(float(np.polyfit(np.log(g.z50), np.log(g.slope), 1)[0]), 2)))
M = pd.DataFrame(rows); M.to_csv(F / "depth_scaling_model.csv", index=False)
print(M.groupby(["transport", "spot_gaps", "fill"]).exponent.agg(["min", "median", "max", "count"]).to_string())

# one-parameter descriptions of the twelve 500 nm samples scanned at 50x
B = H[(H.H_nm == 500) & (H.magnification == 50)]; y = np.log(B.slope_dtheta_dxtilde.values); out = []
def rms(pred, k): r = y - pred; return float(np.sqrt(np.sum(r ** 2) / (len(y) - k)))
for name, q in (("all twelve", B), ("without layout v2a", B[B.pillar_layout != "v2a"])):
    y = np.log(q.slope_dtheta_dxtilde.values); lz, lst, ln = np.log(q.x50_tilde.values), np.log(q.steepest.values), np.log(q.cycles.values)
    out.append(dict(samples=name, count=len(q), description="constant slope", parameters=1, rms_ln_slope=round(rms(y.mean(), 1), 3)))
    c = np.polyfit(ln, y, 1); out.append(dict(samples=name, count=len(q), description="slope a power of the number of cycles", parameters=2, rms_ln_slope=round(rms(np.polyval(c, ln), 2), 3), fitted=round(float(c[0]), 2)))
    a = (y - (lst - lz)).mean(); out.append(dict(samples=name, count=len(q), description="slope x depth a fixed fraction of the steepest front (1 - f/2)/f", parameters=1, rms_ln_slope=round(rms(a + lst - lz, 1), 3), fitted=round(float(np.exp(a)), 3)))
    X = np.column_stack([np.ones(len(y)), lz, ln]); c = np.linalg.lstsq(X, y, rcond=None)[0]; out.append(dict(samples=name, count=len(q), description="slope a power of depth and of the number of cycles", parameters=3, rms_ln_slope=round(rms(X @ c, 3), 3), fitted=f"depth {c[1]:.2f}, cycles {c[2]:.2f}"))
D = pd.DataFrame(out); D.to_csv(F / "depth_scaling_descriptions.csv", index=False); print(D.to_string(index=False))

# robustness: the same exponent from slopes read off the digitised profiles of this work (least squares between 25 and 75 % of the
# plateau, docs/blindtest/v2/posthoc/slope_definition.csv) in place of the authors' tabulated slopes; depths as tabulated
S = pd.read_csv(ROOT / "docs/blindtest/v2/posthoc/slope_definition.csv").merge(H[["sample", "x50_tilde", "pillar_layout", "fill"]], on="sample"); S = S[(S.cycles == 500) & (S.gap_nm == 500)]; rows = []
for name, q in (("digitised, v1a and v1b", S[S.pillar_layout != "v2a"]), ("digitised, all layouts", S)):
    for col in ("slope_ls_25_75", "slope_secant_40_60", "slope_table1"):
        x, y = np.log(q.x50_tilde.values), np.log(q[col].values); c, cov = np.polyfit(x, y, 1, cov=True); loo = [np.polyfit(np.delete(x, k), np.delete(y, k), 1)[0] for k in range(len(x))]
        import itertools; r0 = np.corrcoef(x, y)[0, 1]; perm = [np.corrcoef(x, np.array(pp))[0, 1] for pp in itertools.permutations(y)]   # exact one-sided permutation test of a falling slope
        rows.append(dict(samples=name, slope_measure=col, count=len(q), exponent=round(float(c[0]), 2), se=round(float(np.sqrt(cov[0, 0])), 2), leave_one_out_min=round(float(min(loo)), 2), leave_one_out_max=round(float(max(loo)), 2), r=round(float(r0), 2),
                         t95_lo=round(float(c[0] - __import__("scipy.stats").stats.t.ppf(0.975, len(x) - 2) * np.sqrt(cov[0, 0])), 2), t95_hi=round(float(c[0] + __import__("scipy.stats").stats.t.ppf(0.975, len(x) - 2) * np.sqrt(cov[0, 0])), 2),
                         permutation_p_one_sided=round(float(np.mean(np.array(perm) <= r0 + 1e-12)), 4)))
R = pd.DataFrame(rows); R.to_csv(F / "depth_scaling_digitised.csv", index=False); print(R.to_string(index=False))

# samples 1 and 2 are two chips of one run on one wafer: the same regression with the two merged (geometric mean of depth and slope),
# and an exact permutation test (all orderings of the seven slopes) of an exponent at least as negative as the observed one
import itertools
q = A[A.pillar_layout != "v2a"]; m = q["sample"].isin([1, 2]); lx = np.append(np.log(q.x50_tilde.values[~m]), np.log(q.x50_tilde.values[m]).mean()); ly = np.append(np.log(q.slope_dtheta_dxtilde.values[~m]), np.log(q.slope_dtheta_dxtilde.values[m]).mean())
c, cov = np.polyfit(lx, ly, 1, cov=True); r = float(np.corrcoef(lx, ly)[0, 1]); loo = [np.polyfit(np.delete(lx, k), np.delete(ly, k), 1)[0] for k in range(len(lx))]
perm = np.array([np.corrcoef(lx, np.array(p))[0, 1] for p in itertools.permutations(ly)])
G = pd.DataFrame([dict(samples="500 cycles, 500 nm, 50x, v1a and v1b, samples 1 and 2 merged", count=len(lx), exponent=round(float(c[0]), 2), se=round(float(np.sqrt(cov[0, 0])), 2), leave_one_out_min=round(float(min(loo)), 2), leave_one_out_max=round(float(max(loo)), 2), r=round(r, 2), permutations=len(perm), permutation_p=round(float(np.mean(perm <= r + 1e-12)), 3))])
G.to_csv(F / "depth_scaling_merged.csv", index=False); print(G.to_string(index=False))
