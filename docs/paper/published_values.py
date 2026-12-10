"""Published fronts and kinetic values placed against the steepest front of a narrowing feature.

For each published thickness profile: the filled fraction f = 2 t / H (film thickness over the nominal gap or pore diameter), and
v = slope x depth x f / (1 - f/2), the front as a fraction of the steepest one a narrowing feature allows for n = 1. Where the source
reports a kinetic value read from that profile, the bracket of figures/bias_rule.csv says what the value means: for v up to 0.5 the
value stands within a factor of 1.5; between 0.5 and 0.8 the true value may be up to 2.5 times larger; above 0.8 the profile gives a
lower bound only. Depth-based recombination probabilities are listed with f and v but carry no bracket (the slope is not used).
Origin of slope and depth: T = tabulated or stated by the authors; F = read from a figure by this work (reads/*.md, section b).
  .venv/bin/python docs/paper/published_values.py   -> figures/published_values.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; B = pd.read_csv(ROOT / "figures/bias_rule.csv")
EDGES = [0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.05]
def bracket(v):
    k = min(int(np.searchsorted(EDGES, min(v, 1.04), side="left")) - 1, len(B) - 1); k = max(k, 0); return float(B.bias_min[k]), (float(B.bias_max[k]) if v <= 0.8 else np.inf)
R = [  # source, system, feature, cycles, fill, v_low, v_high, origin, value, how the value was obtained
 ("Ylilammi 2018", "Al2O3 TMA/H2O 300 C", "500 nm channel", 500, 0.212, 1.05, 1.10, "F", "c(TMA) 5.72e-3", "model fit with narrowing"),
 ("Arts 2019 (JVST A), Ylilammi profile", "Al2O3 TMA/H2O 300 C", "500 nm channel", 500, 0.212, 1.05, 1.10, "F", "s(TMA) (2-7)e-3", "slope relation"),
 ("Yim 2020 Table 2, samples 2, 4, 8, 12", "Al2O3 TMA/H2O 300 C", "500 nm channel", 500, 0.19, 0.64, 0.78, "T", "c(TMA) 4e-3", "slope relation"),
 ("same, sample 8 single scans", "Al2O3 TMA/H2O 300 C", "500 nm channel", 500, 0.191, 0.84, 0.84, "raw data", "", ""),
 ("same, sample 2 by SEM-EDS", "Al2O3 TMA/H2O 300 C", "500 nm channel", 500, 0.203, 1.10, 1.17, "F", "", ""),
 ("Yim 2020 Table 2, sample 14", "Al2O3, water-limited 300 C", "500 nm channel", 500, 0.189, 0.33, 0.33, "T", "c(H2O) 3e-4", "slope relation"),
 ("Arts 2019 (JVST A), TMA-limited", "Al2O3 TMA/H2O 220 C", "500 nm channel", 400, 0.184, 0.80, 0.80, "F", "s(TMA) (0.5-2)e-3", "slope relation"),
 ("Arts 2019 (JVST A), water-limited 220 C", "Al2O3 TMA/H2O", "500 nm channel", 400, 0.184, 0.68, 0.68, "F", "s(H2O) (0.8-2)e-4", "slope relation"),
 ("Arts 2019 (JVST A), water-limited 310 C", "Al2O3 TMA/H2O", "500 nm channel", 400, 0.184, 0.81, 0.81, "F", "s(H2O) 1.5e-4", "slope relation"),
 ("Arts 2019 (JVST A), water-limited 150 C", "Al2O3 TMA/H2O", "500 nm channel", 400, 0.184, 0.25, 0.25, "F", "s(H2O) (1.5-2.3)e-5", "slope relation"),
 ("Gao 2015 (profile in Yim 2020 ESI)", "Al2O3 TMA/H2O 300 C", "500 nm channel", 1000, 0.43, 0.97, 0.97, "F", "", ""),
 ("Haimi 2021", "Al2O3 TMA/H2O 300 C", "500 nm channel", 1080, 0.40, 0.91, 1.09, "T", "", ""),
 ("Yim 2022 (simulation, c set 0.01)", "model", "500 nm channel", 500, 0.19, 0.95, 0.95, "T", "13.9 slope^2 = 5.0e-3", "slope relation on the tabulated profile"),
 ("Haimi 2026, sample B", "ZnO DEZ/H2O 200 C", "500 nm channel", 125, 0.090, 0.66, 0.83, "T/F", "c(DEZ) 2e-3", "model fit, fixed gap"),
 ("Gonsalves 2026 (arXiv 2609.12460), 200 C", "ZnO DEZ/H2O", "500 nm channel", 180, 0.102, 0.93, 1.01, "F (vector data)", "", ""),
 ("same, 175 C", "ZnO DEZ/H2O", "500 nm channel", 180, 0.114, 0.68, 0.73, "F (vector data)", "", ""),
 ("same, 150 C", "ZnO DEZ/H2O", "500 nm channel", 180, 0.119, 0.22, 0.29, "F (vector data)", "", ""),
 ("Perez 2008", "HfO2 TEMAH/H2O 200 C", "60 nm pore", 100, 0.33, 0.9, 1.1, "T", "slope read as process quality", ""),
 ("Rose 2010, 270 C", "HfO2 TEMAHf/O3", "130 nm hole", np.nan, 0.28, 0.84, 1.0, "F (four points)", "s 0.56", "Monte Carlo fit, fixed diameter"),
 ("Rose 2010, 230 C", "HfO2 TEMAHf/O3", "130 nm hole", np.nan, 0.28, 0.66, 0.66, "F (four points)", "s 0.15", "Monte Carlo fit, fixed diameter"),
 ("Rose 2010, 180 C", "HfO2 TEMAHf/O3", "130 nm hole", np.nan, 0.29, 0.39, 0.39, "F (four points)", "s 0.032", "Monte Carlo fit, fixed diameter"),
 ("Schwille 2017", "Al2O3 TMA/H2O 200 C", "4.5 um cavity", np.nan, 0.022, 0.1, 0.1, "F", "s(TMA) 0.02", "Monte Carlo fit, fixed geometry"),
 ("Kim 2026", "HfO2 plasma 210 C", "100 nm channel", np.nan, 0.20, 0.18, 0.21, "F", "r 2.27e-3, 7.62e-2", "depth against ln(time)"),
 ("Arts 2019 (JPCC), SiO2", "SiO2 plasma", "500 nm channel", 400, 0.24, 0.5, 0.75, "F (low confidence)", "r (6 +- 2)e-5", "depth against ln(time)"),
 ("Arts 2021 (JPCC), SiO2", "SiO2 plasma 100-240 C", "500 nm channel", 400, 0.232, 0.20, 0.72, "F", "r (2-24)e-5", "depth against ln(time)"),
 ("Arts 2021 (JPCC), TiO2", "TiO2 plasma 100-240 C", "500 nm channel", 400, 0.10, 0.06, 0.19, "F", "r (1-4)e-5", "depth against ln(time)"),
 ("van de Poll 2023 (APL), SiO2", "SiO2 plasma, spatial, 1 atm, 100 C", "500 nm channel", 200, 0.116, 0.13, 0.17, "F (vector data; fronts at the 25 um spot resolution)", "r (4 +- 2)e-4", "depth against ln(time)"),
 ("van de Poll 2023 (APL), TiO2", "TiO2 plasma, spatial, 1 atm, 100 C", "500 nm channel", 420, 0.09, 0.13, 0.21, "F (vector data)", "r (6 +- 1)e-5", "depth against ln(time)"),
 ("van de Poll 2025 (TiO2), radical front", "TiO2 plasma, spatial, 1 atm, 200 C", "500 nm channel", 420, 0.073, 0.10, 0.13, "F (vector data)", "r 3e-5", "depth against ln(time)"),
 ("van de Poll 2025 (IrOx)", "IrOx plasma, spatial, 1 atm", "500 nm channel", np.nan, 0.135, 0.09, 0.20, "F (vector data)", "r 3e-3", "depth against ln(time)"),
 ("Philip 2026", "Li terephthalate 200 C", "500 nm channel", 50, 0.084, 0.24, 0.29, "F", "", ""),
 ("Madadi 2024", "LiPON 290 C", "420 nm channel", np.nan, 0.31, 0.20, 0.22, "F", "", ""),
]
rows = []
for src, sys_, feat, N, f, vl, vh, org, val, how in R:
    d = dict(source=src, system=system if (system := sys_) else "", feature=feat, cycles=N, fill=f, v_low=vl, v_high=vh, steepest_slope_x_depth=round((1 - f / 2) / f, 2), origin=org, reported_value=val, obtained_by=how)
    if how and "depth" not in how:
        lo, _ = bracket(vl); _, hi = bracket(vh); d["true_over_reported_low"] = lo; d["true_over_reported_high"] = hi
        if src.startswith("Rose"): d["note"] = "sticking coefficient above the range of the rule (table to 0.06); the bracket is indicative only"
        d["reading"] = "stands within a factor of 1.5" if vh <= 0.5 else ("may be up to %.1f times larger" % hi if np.isfinite(hi) else "lower bound only")
    rows.append(d)
D = pd.DataFrame(rows); D.to_csv(ROOT / "figures/published_values.csv", index=False); pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 44)
print(D[["source", "system", "fill", "v_low", "v_high", "reported_value", "obtained_by", "reading"]].fillna("").to_string(index=False))
