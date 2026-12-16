"""Every measured TMA/water front against the steepest front of a narrowing channel, slope x depth = (1 - f/2)/(n f).

For each front: the ratio R = slope x depth x n f / (1 - f/2) as submitted (n = 1, film thickness as tabulated, gap 500 nm) and
with the measured inputs: n = 0.92 (carrier gas at 300 Pa), native oxide 1.9 nm taken off the optical thickness, the measured
sacrificial-oxide thickness 519 nm for PillarHall-3 chips (Yim 2020 ESI Table S5), and for EDS fronts the non-linearity of the
Al K-alpha signal (figures/eds_linearity_fronts.csv). R = 1: the slope carries no kinetic information; R > 1 is not possible for
identical cycles. Uncertainty of R: slope reading (bootstrap of the points between 25 and 75 %), entrance position (2 um; 3 um for
the second reactor), film thickness (2 nm) and gap (20 nm), in quadrature.
Sources: Yim 2020 Table 1 (authors' slopes), the eight single scans of sample 8 (figures/single_scans.csv), the six EDS fronts
(docs/blindtest/v2/posthoc/eds_cycle_series_curves.json), the two scans of the second reactor (figures/second_reactor_entrance.csv).
  .venv/bin/python docs/paper/front_over_limit.py   -> figures/front_over_limit.csv
"""
from pathlib import Path
import json, numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; F = ROOT / "figures"; rng = np.random.default_rng(5); OX = 1.9; rows = []
def ratio(sxd, film, gap, n): f = 2 * film / gap; return sxd * n * f / (1 - f / 2), f
def add(source, label, cycles, film, sxd, rel_slope, x50_um, e_um, gap_meas, signal=1.0, note="", plateau=None, sxd_meas=None):
    # measured inputs: the native oxide is taken off the optical film and, consistently, off the optical profile (its slope on the
    # renormalised scale rises by film/(film - OX)); the EDS signal carries no oxide and is corrected for its nonlinearity instead
    # sxd_meas: slope x depth re-read on the profile with the offset removed (25-75 % of the renormalised profile), where the scan is digitised
    p = plateau or film; oxide = p / (p - OX) if (signal == 1.0 and sxd_meas is None) else 1.0      # plateau of the profile as read (differs from film only when the film is assumed)
    r0, f0 = ratio(sxd, film, 500.0, 1.0); r1, f1 = ratio((sxd_meas or sxd * oxide) / signal, film - OX, gap_meas, 0.92)
    rel = np.sqrt(rel_slope ** 2 + (e_um / x50_um) ** 2 + ((2.0 / (film - OX)) ** 2 + (20.0 / gap_meas) ** 2) / (1 - f1 / 2) ** 2)
    rows.append(dict(source=source, front=label, cycles=cycles, film_nm=film, fill_submitted=round(f0, 3), fill_measured_inputs=round(f1, 3), slope_x_depth=round(sxd, 2), slope_x_depth_used=round((sxd_meas or sxd * oxide) / signal, 2), R_submitted=round(r0, 2), R_measured_inputs=round(r1, 2), R_sd=round(r1 * rel, 2), signal_factor=signal, oxide_factor=round(oxide, 3), note=note))
H = pd.read_csv(ROOT / "data/lhar_profiles/yim2020_table1.csv"); H = H[(H.H_nm == 500) & (H.magnification == 50)]
for r in H.itertuples():      # authors' slopes: sd of the slope over repeated samples 0.0003 nm on about 0.0019 nm
    add("Yim 2020 Table 1 (reflectometry, authors' line fit)", f"sample {r.sample} ({r.pillar_layout}, {r.pulse_purge_s})", r.cycles, r.S_IIb_nm, r.slope_dtheta_dxtilde * r.x50_tilde, 0.0003 / 0.0019, r.x50_um, 2.0, 519.0)
S = pd.read_csv(F / "single_scans.csv"); S = S[(S.reading == "as read")]
add("Yim 2020 sample 8, eight single scans (this work, LS 25-75 %)", "sample 8 mean of scans", 500, float(S.plateau_nm.mean()), float(S.slope_x_depth.mean()), float(S.slope_x_depth.std(ddof=1) / S.slope_x_depth.mean() / np.sqrt(len(S))), 107.5, 1.0, 519.0)
L = pd.read_csv(F / "eds_linearity_fronts.csv"); L = L[L.film_density == 3.0].set_index("plateau_nm").slope_of_signal_over_slope_of_thickness_at_half
for c in json.loads((ROOT / "docs/blindtest/v2/posthoc/eds_cycle_series_curves.json").read_text()):
    z, y = np.array(c["z"]), np.array(c["y"]); o = np.argsort(z); z, y = z[o], y[o]; film = {250: 26.0, 500: 54.5, 1000: 99.3}[c["cycles"]]
    b = np.where((y <= 0.75) & (y >= 0.25) & (abs(z - c["z50"]) < 80))[0]; fit = lambda i: -np.polyfit(z[i], y[i], 1)[0]; sl = fit(b); boot = np.array([fit(rng.choice(b, len(b))) for _ in range(3000)])
    add("Yim 2020 ESI Fig. S8 (SEM-EDS, digitised)", f"{c['cycles']} cycles, {c['channel']} channel", c["cycles"], film, sl * c["z50"], float(boot.std() / sl), c["z50"] * 0.5, 2.0, 519.0, signal=float(L[film]), note=f"{len(b)} points between 25 and 75 %")
B = pd.read_csv(F / "second_reactor_entrance.csv"); B = B[B.origin.str.startswith("step - 5 um")]; BO = B[B.reading.str.startswith("native oxide")].set_index("cycles"); BX = BO.slope_x_depth; B = B[B.reading == "as read"]
# slope error of the profile actually used (offset removed): the larger of its bootstrap error and the gap between the secant (40-60 %) and the line (25-75 %)
RS = {c: max(float(o.rel_sd_from_slope), abs(o.slope_secant_40_60 / o.slope_ls - 1)) for c, o in BO.iterrows()}
for r in B.itertuples():
    for gap, lab in ((500.0, "nominal gap"), (460.0, "gap 460 nm (Ikonen 2026)")):
        add("second reactor, guide Fig. 20 (reflectometry, digitised), entrance 5 um before the step", f"{r.cycles} cycles, {lab}", r.cycles, r.plateau_nm, r.slope_x_depth, RS[r.cycles], r.x50_um, 3.0, gap, sxd_meas=float(BX[r.cycles]))
    film = 0.095 * r.cycles + OX; rows_before = len(rows)
    add("second reactor, film from a growth per cycle of 0.095 nm", f"{r.cycles} cycles, nominal gap", r.cycles, film, r.slope_x_depth, RS[r.cycles], r.x50_um, 3.0, 500.0, note="thickness assumed, not measured", plateau=r.plateau_nm, sxd_meas=float(BX[r.cycles]))
D = pd.DataFrame(rows); D.to_csv(F / "front_over_limit.csv", index=False); pd.set_option("display.width", 250, "display.max_colwidth", 60); print(D.drop(columns=["source", "note"]).to_string(index=False))
q = D[D.source.str.startswith("Yim 2020 Table 1") & (D.cycles == 500)]; print("\n500-cycle Table 1 samples: R(measured inputs) median", q.R_measured_inputs.median(), "range", q.R_measured_inputs.min(), q.R_measured_inputs.max(), "| submitted", q.R_submitted.min(), q.R_submitted.max())
