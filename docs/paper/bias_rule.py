"""How wrong is a sticking coefficient read from a front without channel narrowing, as a function of one measurable number?

The number is v = slope x depth x n f/(1 - f/2): the measured front as a fraction of the steepest front a narrowing channel allows
(f = 2 t/H the filled fraction, n the gap exponent of the penetration depth). It needs only the slope, the half-thickness depth, the
film thickness and the gap. For every entry of the complete forward model (src/aldconf/lhar_slope_table.csv: three transport models,
depths of 100 to 400 gap heights, fillings up to 0.4, s from 1e-3 to 0.3, no instrument broadening) the script computes v and the
bias = true s / s read from the same slope with the model without narrowing, and tabulates the bias against v. It then applies the
table to the published fronts of figures/front_over_limit.csv.
  .venv/bin/python docs/paper/bias_rule.py   -> figures/bias_rule_points.csv, figures/bias_rule.csv, figures/bias_rule_applied.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; F = ROOT / "figures"
T = pd.read_csv(ROOT / "src/aldconf/lhar_slope_table.csv"); T = T[(T.spot_gaps == 0) & T.slope.notna()]; rows = []
for (tr, z), g in T.groupby(["transport", "z50"]):
    g0 = g[g.fill == 0].sort_values("s")
    if len(g0) < 4: continue
    ls0, lsl0 = np.log(g0.s.values), np.log(g0.slope.values); mono = np.maximum.accumulate(lsl0)
    for r in g[g.fill > 0].itertuples():
        x = np.log(r.slope); inside = mono[0] < x < mono[-1]; s_read = float(np.exp(np.interp(x, mono, ls0))) if inside else np.nan
        v = r.gap_exponent * r.fill * z / (1 - r.fill / 2) * r.slope
        rows.append(dict(transport=tr, z50=z, fill=r.fill, s_true=r.s, slope=r.slope, v=v, s_read=s_read, bias=r.s / s_read if inside else np.nan, reading_above_table=bool(x >= mono[-1])))
D = pd.DataFrame(rows); D.to_csv(F / "bias_rule_points.csv", index=False)
edges = [0, .2, .3, .4, .5, .6, .7, .8, .9, 1.05]; D["v_bin"] = pd.cut(D.v, edges)
B = D.groupby("v_bin", observed=True).agg(points=("v", "size"), readable=("bias", "count"), bias_min=("bias", "min"), bias_median=("bias", "median"), bias_p90=("bias", lambda s: s.quantile(0.9)), bias_max=("bias", "max"), s_true_max=("s_true", "max")).round(2).reset_index()
B.to_csv(F / "bias_rule.csv", index=False); pd.set_option("display.width", 220); print(B.to_string(index=False)); print("largest v in the table:", round(D.v.max(), 3), "| s range", T.s.min(), T.s.max())
# applied to the measured fronts: bracket of the correction from the bin of v (v from the measured inputs, and one sd either way)
Fr = pd.read_csv(F / "front_over_limit.csv"); out = []
def bracket(v):
    # the rule as stated in the article and used for its Table 1 (published_values.bracket): the smallest ratio of the bin of v,
    # and the largest ratio of that bin only up to v = 0.8; above 0.8 the tabulated largest ratio is not a bound (fixed 2026-12-10:
    # the median of the last bin was taken as the lower end above 0.9, and the largest ratio of the 0.8-0.9 bin as an upper end)
    k = min(max(int(np.searchsorted(edges, min(v, 1.04), side="left")) - 1, 0), len(B) - 1)
    return float(B.bias_min.iloc[k]), (float(B.bias_max.iloc[k]) if v <= 0.8 else np.inf)
for r in Fr.itertuples():
    lo, hi = bracket(max(r.R_measured_inputs - r.R_sd, 0.01))[0], bracket(r.R_measured_inputs + r.R_sd)[1]
    out.append(dict(source=r.source, front=r.front, cycles=r.cycles, fill=r.fill_measured_inputs, v=r.R_measured_inputs, v_sd=r.R_sd, correction_low=lo, correction_high=hi))
A = pd.DataFrame(out); A.to_csv(F / "bias_rule_applied.csv", index=False); print(A.drop(columns=["source"]).to_string(index=False))
