"""Tables of the J. Phys. Chem. C manuscript, built from the joint-fit result files (no new computation).
  .venv/bin/python docs/paper/jpcc_tables.py  -> figures/jpcc_table_single_value.csv, jpcc_table_prediction.csv, jpcc_table_other_sources.csv"""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; F = ROOT / "figures"
S = pd.read_csv(F / "joint_fit_summary.csv"); T = pd.read_csv(F / "joint_fit_transfer.csv"); P = pd.read_csv(F / "joint_fit_profiles.csv")
T = T[~T.applied_to.str.contains("gpc0104") & ~T.group.str.contains("EPMA")].copy(); T["ratio"] = T.rms_at_s / T.rms_best     # the second reactor enters once, with the film as read; the EPMA scan of Haimi 2021 is a same-specimen check, not a prediction target
K = ["family", "smear", "window"]
def wide(d, cols, names=("fixed", "narrowing")):
    a = d[~d.narrowing].set_index(K)[cols].add_suffix("_" + names[0]); b = d[d.narrowing].set_index(K)[cols].add_suffix("_" + names[1]); return a.join(b).reset_index()
A = S[S.set == "All 300 C, two reactors"]; t2 = wide(A, ["profiles", "s_joint", "s_lo95", "s_hi95", "no_upper_limit", "misfit_chi2", "dof", "p_one_value", "profiles_rejecting_95", "left_out"]); t2.to_csv(F / "jpcc_table_single_value.csv", index=False)
L = T[(T.s_from == "Low filling (f <= 0.11)") & (T.group != "Arts 2019 (220 C)")]
g = L.groupby(K + ["narrowing"]).agg(s=("s", "first"), tested=("accepted_95", "size"), accepted=("accepted_95", "sum"), median_rms_ratio=("ratio", "median"), max_rms_ratio=("ratio", "max")).reset_index(); t3 = wide(g, ["s", "tested", "accepted", "median_rms_ratio", "max_rms_ratio"]); t3.to_csv(F / "jpcc_table_prediction.csv", index=False)
O = T[(T.s_from == "All Yim 2020") & ~T.group.str.contains("Yim|Arts")]
g = O.groupby(K + ["narrowing"]).agg(s=("s", "first"), tested=("accepted_95", "size"), accepted=("accepted_95", "sum"), rejected=("applied_to", lambda x: " ".join(x[~O.loc[x.index, "accepted_95"]])), median_rms_ratio=("ratio", "median")).reset_index(); t4 = wide(g, ["s", "tested", "accepted", "rejected", "median_rms_ratio"]); t4.to_csv(F / "jpcc_table_other_sources.csv", index=False)
if __name__ == "__main__":
    pd.set_option("display.width", 320); pd.set_option("display.max_columns", 40); pd.set_option("display.max_colwidth", 60)
    for name, t in (("single value, 29 profiles", t2), ("low-filling value applied to the others", t3), ("Yim 2020 value applied to the other sources", t4)): print("\n==", name); print(t.round(3).to_string(index=False))
    print("\nrejected with narrowing in the prediction test:"); print(L[L.narrowing & ~L.accepted_95].groupby(K).applied_to.apply(lambda x: " ".join(i.replace("yim08_scan_", "s8:").replace("_2017", "/17").replace("_2016", "/16") for i in x)).to_string())
    q = P[(P.smear == "stated") & (P.window == 1.8) & P.id.isin(["yim_eds_500_left", "yim_eds_500_right", "second_reactor_250", "second_reactor_500", "haimi2021_A_opt", "gao2015_fig5a", "ylilammi2018_fig6", "yim11_refl"])]
    print(q[["id", "family", "narrowing", "fill", "s_best", "s_lo95", "s_hi95", "no_upper_limit", "rms_best"]].sort_values(["id", "family", "narrowing"]).to_string(index=False))
    Y = S[S.set == "All Yim 2020"]; print(wide(Y, ["profiles", "s_joint", "misfit_chi2", "dof", "p_one_value"]).to_string(index=False))
    print("min lower limit, narrowing, full set:", A[A.narrowing].s_lo95.min(), "| low-filling:", S[(S.set == "Low filling (f <= 0.11)") & S.narrowing].s_lo95.min())
    nf = P[(~P.narrowing) & (P.smear == "stated") & (P.window == 1.8) & ~P.id.str.contains("gpc|arts")]
    for fam, d in nf.groupby("family"):
        for lo, hi in ((0, 0.11), (0.11, 0.30), (0.30, 0.5)): e = d[(d.fill > lo) & (d.fill <= hi)]; print(fam, f"fixed gap, f {lo}-{hi}: n {len(e)}, s {e.s_best.min():.4f} to {e.s_best.max():.4f}, median {e.s_best.median():.4f}")

# Table 2 of draft_v7: the random-effects reading (random_effects.py) next to the single-value test (joint_fit.py)
RE = pd.read_csv(F / "random_effects_summary.csv"); RE = RE[RE.analysis == "main"]
t5 = wide(RE, ["units", "s_median", "s_lo95", "s_hi95", "tau", "factor_1sd", "beta", "beta_lo95", "beta_hi95", "dev_beta0", "s_at_high_open"])
t5 = t5.merge(t2[K + ["p_one_value_fixed", "p_one_value_narrowing", "s_joint_fixed", "s_joint_narrowing"]], on=K); t5.to_csv(F / "jpcc_table_random_effects.csv", index=False)
if __name__ == "__main__":
    print("\n== random effects (Table 2 of draft_v7)"); print(t5.to_string(index=False))
