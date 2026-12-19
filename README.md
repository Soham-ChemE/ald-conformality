# ald-conformality

<p align="center"><a href="https://soham-cheme.github.io/ald-conformality/"><img src="docs/assets/hero.svg" alt="ald-conformality: the TMA pulse that saturates a blanket wafer against the pulse the patterned wafer needs" width="100%"></a></p>

<p align="center"><b><a href="https://soham-cheme.github.io/ald-conformality/">Open the live page</a></b> · scrub a 16-second pulse through the chamber, watch one hole fill from the mouth down, follow TMA into a PillarHall channel where the film narrows the gap over hundreds of cycles, and run the rule and the surrogate on your own wafer</p>

**An open chamber-to-feature model of atomic layer deposition: supply-limited pulse times on patterned wafers, and an analysis of what sets the front slope of saturation profiles in lateral test structures, tested out of sample.**

ALD recipes are tuned on blank wafers. A 3D-NAND wafer carries 56x the surface area of the wafer under it. This
repository models a 300 mm showerhead ALD chamber in which every point on the wafer runs its own feature-scale model
of a high-aspect-ratio hole, two-way coupled to the chamber gas, and asks how long the pulse must be.

> **Result.** The pulse that saturates every hole bottom on the wafer is
> `t_pulse ≈ 1.2 × (1 + A_wall/A_wafer) × N0 / (U·c0)`:
> 1.2 times the time the showerhead needs to deliver one monolayer of precursor to the patterned area.
> It held within 25 % across aspect ratios 20-100 and a 20x range of precursor feed. Blank wafer: 0.35 s. Product
> wafer: 14 s. Pressure, gap and carrier flow do not move it; precursor delivery rate does.

The rule is consistent with Argonne's measured fluidized-bed ALD saturation (1.12x the supply limit by their own numbers) and
the trend of their rotary-drum utilization data; the 1D feature model sits 2 to 11 % below the converged ballistic reference (Argonne's Machball and this repository's own 3D voxel Monte Carlo solver, which agree within 2 %) and fits
published PillarHall thickness profiles.

## Key results

- **An open, tested chamber-to-feature model for a 300 mm showerhead chamber.** The supply limit itself is a mass balance and coupled reactor-feature ALD models exist in the literature (Gobbert and Cale 1997 for CVD; Miyano et al. 2018; Yanguas-Gil et al. 2014, 2021; Christofides and co-workers; Chen et al. 2023; Lee et al. 2026). What this repository adds is an open, tested implementation for a 300 mm showerhead chamber and the computed prefactor (1.05 to 1.27, 1.03 to 1.96 over a 25-run design) with the list of what does not move it.
- **A slit-transport correction.** One-dimensional slit models of lateral high-aspect-ratio (LHAR) test structures use the hydraulic-diameter Knudsen diffusivity, 2 H vbar/3, which is exact for a tube and low for parallel plates. The closed-form factor (3/8) ln(L/H), from Clausing's slit transmission and calibrated on Machball, brings the 1D slit model within 5 % of the ballistic solvers from aspect ratio 20 to 100.

### Lateral test structures (PillarHall): what a saturation profile tells about the sticking coefficient

Shown for Al2O3 from TMA and water on published PillarHall profiles. The scripts behind every number are in `docs/paper/`; the live page carries the same results with interactive figures.

- **Channel narrowing as one integral, with no parameter fitted to the data.** The film grown in earlier cycles narrows the gap, later cycles penetrate less, and the cumulative front is smeared. The mechanism is known (Elam 2003, Perez 2008, Knoops 2010, Yazdani 2014, Ylilammi 2018, Cremers 2019, Yim 2020 and 2022), and Szmyt et al. 2022 derived the multicycle profile in closed form for fibrous media with a step front; what is added is the expression for a channel and any single-exposure profile, one integral, and a quantitative test. The N-cycle profile is the single-exposure profile averaged over a stretch factor xi^n, xi uniform between 1 - f and 1, with f = 2t/H the filled fraction (t film thickness, H gap). It reproduces a multi-cycle hydraulic model within 0.013 of the plateau and 2.5 % in slope, a multi-cycle Monte Carlo of the real cavity within 0.7 % in depth and 3.2 % in slope with N2 at 300 Pa and within 0.3 % and 4.0 % without gas, up to 40 % filled (5.4 % in slope at s = 0.004), and the independent simulation table of Yim 2022 within 0.4 % in depth and 3.5 % in slope. Its corollary is the steepest front the model allows, slope x depth = (1 - f/2)/(n f): 18 of 21 published TMA/water fronts lie at or below it with measured inputs, 16 of them between 0.6 and 0.95 of it (`docs/paper/front_over_limit.py`).
- **With a fixed gap the fitted sticking coefficient falls eightfold as the channel fills; with the narrowing gap the profiles support about 0.02.** The 29 published TMA/water profiles grown at 300 °C (17 samples, five sources, filled fraction 0.05 to 0.42 from the measured film thickness and gap) were fitted in eight variants (two transport models, two spot sizes, two fit windows), each profile keeping its own exposure, plateau scale and floor. With a fixed gap the fitted value falls eightfold as the channel fills (trend of ln s -5.5 to -8.5 per unit of f; zero excluded by 33 to 49 in -2 ln L). A fixed gap is rejected against a narrowing one by 98 to 504 in -2 ln L, whether the profiles share one value, scatter about a median or keep a value each. The three least-filled profiles (5 and 9 % filled) give **0.020 to 0.030** with the hydraulic model for every strength of narrowing from none to 1.1 times that of the measured film, with the floor of the fits free or held at its measured level, and a 95 % lower limit of 0.015. For all 29 profiles a random-effects reading that carries the scatter between profiles gives a median of 0.023 (95 % interval 0.017 to 0.036) with the narrowing of the measured film (0.016 to 0.024 over the floor treatments and subsets), and 0.010 to 0.016 with the strength of the narrowing fitted: 1.7 to 6 times the benchmark values of 0.004 to 0.006. The Monte Carlo of the cavity with N2 at 300 Pa gives 0.027 to 0.053. The smallest 95 % lower limit in any subset or treatment examined is 0.0069. Model profiles carrying the noise of the measured ones, put through the same fits, return the gap and the value they were made with; those made with 0.025 in a narrowing channel and read with a fixed gap give a median of 0.0065 to 0.0069 and a trend of -5.5 to -6.5, the fixed-gap reading of the measured profiles, while those made with 0.0063 give 0.0040 to 0.0042 and -2.5 to -3.5 (`figures/injection_recovery.csv`). The two values obtained where narrowing is small or is followed explicitly, 0.02 (Schwille et al. 2017) and 0.026 (Kim et al. 2007), agree with this range. The value fixed on the three least-filled profiles is accepted by 14 to 22 of the other 25 or 26 without refitting when the gap narrows, against 0 to 7 with a fixed gap. Scripts: `docs/paper/joint_fit.py`, `random_effects.py`, `robustness_checks.py`, `jpcc_tables.py`, `jpcc_figures.py`; results: `figures/joint_fit_*.csv`, `random_effects_summary.csv`, `random_effects_k_free.csv`, `random_effects_floor.csv`, `k_scan_floor.csv`, `low_filling_three.csv`, `jpcc_table_*.csv`, `prediction_power.csv`.

  ![sticking coefficient of each profile against the filled fraction, fixed and narrowing gap](docs/paper/figures/jpcc_fig2.png)

- **The profiles choose a narrowing close to the one the filling predicts.** With the stretch of the integral set to k f and one k for all 29 profiles, the best k lies between 0.80 and 1.03 in every variant, under three models of the sticking coefficient (one value for all profiles, scatter about a median, a free value for each profile). With scatter about a median it is 0.925 to 0.975 in the carrier-gas model and 0.85 to 0.90 in the hydraulic model, a product of k and the gap exponent of 0.85 to 0.90 in both (0.90 to 0.95 and 0.80 to 0.85 with the floor held). No narrowing at all costs 242 to 504 in -2 ln L with one value, 128 to 351 with scatter and 98 to 293 with a free value per profile (`docs/paper/narrowing_strength.py`, `robustness_checks.py`; `figures/k_scan_models_summary.csv`). Where one specimen was measured by two methods, EDS and reflectometry differ by a top-hat smear of 12 to 24 um and a floor of up to 0.12 of the plateau behind the front; the electron-probe profile of Haimi et al. 2021, outside the 29, is fitted best with the narrowing of its measured filling in all four variants (`paired_broadening.py`, `haimi_epma_check.py`).
- **A rule for published values.** The ratio v of a measured front to the steepest front tells whether a value read with a fixed gap stands within a factor of 1.5 (v up to 0.5), may be up to 1.9 times too low (0.5 to 0.8) or is a lower bound (above 0.8), from the 774 of 1079 points of the model with narrowing that a fixed gap can read back (`docs/paper/bias_rule.py`); fourteen published values are placed on it in `figures/published_values.csv`.
- **What a profile retains, as one number.** At 20 % filling the modelled front slope responds to s with an exponent of 0.06 to 0.29 at s = 0.01, depending on the transport model, instead of the 0.5 of the slope relation. The loss follows u = f z50 S0/(1 - f/2), with S0 the slope without narrowing, as 1/(1 + (u/1.00)^2.9): keeping 80 % of the sensitivity needs u below 0.62, a filled fraction below 0.06 to 0.14 for s of 0.01 to 0.04 and a front 200 gap heights deep, so a planned sample can be checked before it is grown (`aldconf.lhar.max_fill_for`, `figures/identifiability_*.csv`).
- **It predicts the front slopes of held-out samples.** One sticking coefficient per transport model is calibrated on two full profiles (filled fractions as published) and frozen; the slopes of 15 other published samples are then predicted (out of sample, `figures/mechanism_comparison.csv`):

  | rms error of ln(slope), 11 samples common to all models | hydraulic | gas-free (real cavity) | with N2 collisions at 300 Pa |
  |---|---|---|---|
  | transport model alone | 0.38 | 0.45 | 0.41 |
  | + measurement spot | 0.30 | 0.36 | 0.32 |
  | + channel narrowing | 0.26 | 0.28 | 0.28 |
  | + both | 0.12 | 0.13 | 0.14 |

  A formula with no kinetics, slope = k (1 - f/2)/(f z50) with one constant, gives 0.27 on the same 11 and 0.19 on the 11 measured in 500 nm gaps with the 50x objective or by EDS: at 20 % filling these slopes follow the filling and the depth, and the complete models halve that error.
- **The gap exponent n follows from the slit diffusivity.** The penetration goes as (D H)^1/2 and in a slit D = H vbar g(pH), so n = 1 + (1/2) d ln D / d ln p: 0.93 at 30 Pa, 0.90 at 300 Pa, 0.88 at 1400 Pa, 0.84 at 3000 Pa, 0.78 at 10000 Pa (TMA in N2, 300 C, 500 nm), against 0.91, 0.87 and 0.86 measured directly from pairs of front simulations at 300, 1400 and 3000 Pa.
- **A Monte Carlo of the real cavity with carrier-gas collisions, checked against kinetic theory.** `lib/pillarmc` follows molecules through the exact plates and pillars with hard-sphere collisions of TMA with the N2 carrier; it reproduces Machball on the ideal slit within 1.6 % in front position and 2.6 % in slope. At 300 Pa the gas removes most of the free-molecular tail ahead of the front (coverage 60 gap heights ahead: 0.067 without gas, 0.018 at 300 Pa), which the pillar layout and the reciprocal wall-scattering laws tried do not. Against kinetic theory for a binary mixture between plates (Siewert and Valougeorgis 2004, Ne-Ar) the Monte Carlo is within 4 % for slit widths of 0.1 to 100 mean free paths, while the hydraulic Knudsen diffusivity in series with gas diffusion, the transport behind the published slope method, is 21 % and 48 % low at widths of 0.1 and 0.01. For TMA in N2 in a 500 nm gap the Monte Carlo diffusivity is 2.3, 1.6, 1.4 and 1.1 times the hydraulic value at 30, 300, 1000 and 3000 Pa. The published ratio of the reduced depths in 2000 nm and 500 nm gaps, 0.90, agrees with the carrier-gas model (0.92) and not with the gas-free one (0.99 to 1.00) (`figures/benchmark_slit_diffusion.csv`, `figures/slit_diffusion_tma_n2.csv`).
- **The value depends on the transport model.** In the joint fit the Monte Carlo of the cavity with N2 at 300 Pa gives a median 1.6 to 2.3 times the hydraulic one with the stated spot (1.6 to 2.5 with a 15 um spot); up to 20 % filling each model fits profiles generated with the other within 0.006 of the plateau at values 1.7 to 2.0 times apart, so the factor is a property of the models. Both lie well above the two values that do not involve channel transport, 3.9e-3 from sum-frequency generation (Vandalon and Kessels 2019) and 3.4e-3 from a reactor-scale fit (Gakis et al. 2019). Without narrowing, the same data under three slit-transport descriptions:

  | Data (Al2O3 from TMA/water), without narrowing | hydraulic | corrected | ideal-slit ballistic |
  |---|---|---|---|
  | Zenodo 3974438, 300 C, single-exposure full-profile fit | 5.3e-3 | 1.5e-2 | 2.1e-2 |
  | Ylilammi et al. 2018 Fig. 6, 300 C, single-exposure full-profile fit | 3.8e-3 | 1.1e-2 | 1.4e-2 |
  | Yim et al. 2020, eight samples at the same conditions, tabulated slopes, 300 C | 3.8e-3 | 7.7e-3 to 9.9e-3 | 1.2e-2 |
  | Arts et al. 2019 Fig. 2, TMA-limited, about 220 C, digitised | 8.2e-4 | 1.9e-3 | 2.7e-3 |

- **A function for the slope method with narrowing, spot and pressure.** `aldconf.lhar.sticking_from_slope_at(slope, z50, fill, pressure_Pa, gap_nm, spot_um)` returns the sticking coefficient with an interval, the sensitivity of the slope to s, and a flag when the slope no longer limits s. The tables are Monte Carlo runs of the 500 nm cavity with N2 at 30 to 10000 Pa and serve other gaps from 15 to 5000 Pa um; direct simulations of 100 nm and 2000 nm cavities agree with them to 0.047 rms in ln(slope). Valid for TMA in N2 at 300 C, depths of 150 to 300 gaps, up to 40 % filled.
- **Related recent work.** A TU/e MSc thesis (Klabbers, 2026; supplement Zenodo 10.5281/zenodo.20558613) estimates sticking coefficients from PillarHall profiles by Bayesian inference with a hydraulic single-exposure model; without narrowing the hydraulic values here reproduce theirs (3.8e-3 against 3.6e-3; 5.3e-3 against 5.4e-3), so the difference between the two analyses is narrowing. Filipovic, Reiter and Haslhofer (arXiv 2611.03707) simulate multi-cycle growth in a lateral cavity by ray tracing with a moving boundary, without carrier gas, at about 1 % filling. A particle (DSMC) study of lateral channels was presented at ALD 2026 (abstract AF2-WeA-11).

Sources, per-curve provenance and reading errors: `data/lhar_profiles/PROVENANCE.md`, `data/lhar_eds/PROVENANCE.md`. Every number: `CLAIMS.md`.

| | |
|---|---|
| ![pulse-time map](figures/pulse_time_map.png) | ![validation](figures/validation_supply_rule.png) |
| Saturating pulse vs feed fraction, blank and patterned wafers, with the supply limit dotted | Simulations, theory and two measured systems on one axis |
| ![loading](figures/coupling_patterned_long.png) | ![doe](figures/doe_results.png) |
| Loading: the patterned wafer starves the gas phase; hole bottoms saturate at 14 s (1 %) or 4.75 s (3 %) | 25-run DOE: pulse time follows supply; pressure up and carrier flow down raise utilization from 55 to 95 % |
| ![water](figures/h2o_desorption.png) | ![peald](figures/peald_ceiling.png) |
| Water half-cycle with reversible adsorption: desorbing water sets the purge | Plasma ALD: radical recombination caps the reachable aspect ratio |

## Night three: the reviewer's questions

Seven follow-ups, each answered with runs rather than argument (details in `paper/wp/`, run logs in `paper/assumptions.md`, every number in `CLAIMS.md`):

- **Sticking coefficient.** Eleven chamber runs from s = 5 × 10⁻⁴ to 2 × 10⁻² (the published TMA range and both PillarHall fits; the fit gives 8.5 × 10⁻³ with hydraulic slit transport and 2.0 × 10⁻² with the ideal-plate correction the 3D solver showed slits need, same residual, so the profile alone does not pin s): the AR-100 wafer saturates in 14.00 to 14.20 s in every case, 1.17 to 1.18× the supply limit; the blanket wafer moves from 1.01 to 0.28 s. The rule and the map do not depend on s (`figures/sticking_sensitivity.png`).
- **Fab units.** The rule's pulse gives 99 % step coverage, not just 90 % (the front is 0.3 s wide). A 10 µm hole purges in 14 µs; the chamber reaches 1 % in 1.9 s; desorbing water can hold the exhaust up for 8 s. An Al₂O₃ cycle is 12 s on a blanket wafer and 38 s on the product wafer: 5.5 against 1.9 wafers per hour for 5 nm. This is the gap production closes with batch vertical furnaces and multi-station chambers, which pay the long pulse once for many wafers (`figures/cycle_time_wph.png`).
- **Chamber-scale checks.** The blanket surface exposure (1,090 L) sits within a factor 1.8 of the three published 300 °C kinetic values; an axisymmetric approximation of the Fiji F200 of Gakis et al. reproduces their CFD's delivered exposure to 12 to 22 % and the measured saturation state (`figures/validation_gakis.png`).
- **A full 3D chamber with a one-sided pump** (106,000 cells): azimuthal spread of the saturation time 0.96 % at r = 140 mm, worst point 14.17 s against 14.05 s in the wedge. A one-sided pump costs about 1 % of pulse time (`figures/chamber3d_t90_map.png`).
- **Device geometry and other chemistries.** Tapered holes cost 1 to 4 % of pulse time on the supply-limited wafer; word-line recesses fed through a slit behave as an area-equivalent slit within 4 % (the last recess lags the slit bottom by 0.5 to 9 %); HfO₂ from TDMAH saturates the AR-100 wafer in 11.6 s against a rule of 9.96 s, and the rule gives 4.4 s for TiN and 57 s for W from literature kinetics (`figures/tapered_hole.png`, `figures/wordline_recess.png`, `figures/chemistry_rule_table.csv`).
- **Device geometries in the voxel solver.** A stacked-nanosheet gate (IBM's 3 x 5 nm sheets at 10 nm, a four-sheet   7 nm variant, and the 4 nm slots left for TiN after the high-k) and 3D-NAND word-line cells with the channel-hole   pillars in the recesses (the 5 um cell of night three and a 2XX-layer cell: 12.7 um slit, 48 nm pitch, 1 um   recesses) run with TMA, TDMAH and TiCl4 at 0.3 Pa and under the chamber's centre-face history. The nanosheet stack   is a flat surface with a 2:1 slot (last point 18 % behind a blanket at 90 %, saturated well inside the rule's 1.7 s   pulse for a 5.7x wafer); the 2XX NAND cell needs 9.9 Pa s of TMA and a 448x wafer, 113 s by the rule; the last point   of a word-line stack sits five slit widths above the floor, not at it, which the 1D nested model cannot show   (`figures/device_geometries.png`, `figures/gaa_coverage.png`, `figures/nand_cell_coverage.png`,   `paper/wp/wp10_device_geometries.md`).
- **Live page:** a layout-to-recipe tool (zones in, per-zone local rule and recipe pulse out, lateral-feed margin calibrated on the two non-uniform runs) and eleven new interactive 3D scenes for these results, from the sticking sweep to the 3D chamber's wafer map, the tapered holes and the word-line stack.
- **Continuous integration and Docker**: the test suite, the boundary conditions rebuilt and a regression pulse rerun in an OpenFOAM container on every push.

## What is in the box

| Piece | Where | What it does |
|---|---|---|
| Chamber model | `reactor/showerhead_*`, `reactor/edgering_*` | OpenFOAM v2606, axisymmetric showerhead chamber, laminar N2, pulsed precursor with a total-flux (Danckwerts) inlet |
| Multiscale wall | `reactor/lib/aldWallKinetics` | Two OpenFOAM boundary conditions compiled with wmake: `langmuirSticking` (self-limiting flat surface, optional radical loss and desorption) and `patternedSurface` (a Knudsen/Langmuir hole model on every wafer face, two-way coupled) |
| Feature solver | `src/aldconf` | Python: Knudsen diffusion + Langmuir uptake in slits, holes, tapered holes and recessed slits, constant or time-driven mouth density, fitting, scaling tests; a two-species variant (`multispecies.py`) with byproduct re-adsorption and etching, which shows that methane cannot block TMA in the molecular-flow regime and that HCl re-adsorption can cost 10 to 50 % of pulse time in chloride chemistries |
| 3D feature solver | `lib/aldmc`, `src/aldconf/voxel.py` | C++ test-particle Monte Carlo on a voxel grid (molecular flow, Langmuir sticking, diffuse re-emission; holes, tapered holes, slits, recessed slits, any occupancy array); agrees with Machball within 2 % at AR 20 to 100; threaded and bitwise reproducible |
| Cross-checks | `tests/` | Scaling laws, embedded-BC vs standalone solver, 1D solver vs the 3D voxel solver vs Machball (Argonne), the cavity Monte Carlo and the slope tables; 149 tests |
| Lateral-channel analysis | `lib/pillarmc`, `src/aldconf/lhar.py`, `docs/paper/`, `docs/blindtest/` | C++ Monte Carlo of the real PillarHall cavity with carrier-gas collisions and a film on the plates; the narrowing law, slope tables over pressure and gap, and the scripts behind every lateral-channel number; protocols, predictions, scores and post hoc analysis of the two blind tests |
| Validation data | `data/zenodo_3974438` | PillarHall LHAR Al2O3 profiles (CC BY 4.0); fit in `coupling/fit_pillarhall.py` |
| Studies | `coupling/`, `reactor/sweep_*.py`, `reactor/doe_patterned.py` | One-way and two-way coupling, pulse-time map, operating sweep, DOE, PEALD ceiling, temporal-vs-spatial chart |
| Analysis | `analysis/` | JMP (JSL) response surface, MATLAB and scikit-learn Gaussian-process surrogates with Monte Carlo bands, cost-of-ownership front |
| Live page | `docs/` | The interactive 3D page (three.js) with the rule-and-surrogate calculator; `docs/build_assets.py` rebuilds its data from the cases, `docs/DESIGN.md` explains it |
| Paper | `paper/main.tex`, `paper/main.pdf`, `paper/draft.md`, `paper/assumptions.md` | The write-up (LaTeX and Markdown) and the complete run log with every assumption |
| Audit | `CLAIMS.md` | Every number in this README traced to a file and a script |

## Reproduce

Apple Silicon Mac; everything open source except MATLAB and JMP, which are used only for the surrogate and DOE tables.

```bash
# Python side (feature solver, tests, figures)
~/.local/bin/python3.12 -m venv .venv && .venv/bin/pip install -e . viennaps machball pytest
sh scripts/fix_viennaps_libomp.sh .venv          # macOS: ViennaPS and ViennaLS each bundle an OpenMP runtime
cmake -S lib/aldkin -B lib/aldkin/build && cmake --build lib/aldkin/build   # the kinetics library (also built by reproduce.sh)
cmake -S lib/aldmc -B lib/aldmc/build && cmake --build lib/aldmc/build     # the 3D voxel Monte Carlo solver
PYTHONPATH=src .venv/bin/python -m pytest -q      # 144 tests

# OpenFOAM side (chamber + multiscale wall): native build from github.com/gerlero/openfoam-app
OF=~/Applications/OpenFOAM-v2606.app/Contents/Resources/etc/openfoam
$OF -c 'cd reactor/lib/aldWallKinetics && wmake libso .'
$OF -c 'sh reactor/Allrun'                        # blanket-wafer chain, ~1 min
$OF -c '.venv/bin/python reactor/sweep_pattern_map.py'   # the headline map, 16 runs, ~25 min
```

Every figure in `figures/` is produced by a script named in `CLAIMS.md`.

### Try the surrogate in Python

The DOE surrogate is also fitted with scikit-learn (`analysis/doe_gp.py`, needs `pip install scikit-learn`) and
exported to `figures/doe_gp_python.json`, which `aldconf` evaluates with numpy alone:

```bash
PYTHONPATH=src .venv/bin/python -m aldconf rule --x 0.01 --Q 300 --p 300 --T 573 --AR 100 --d 100e-9 --density 1.78e13
PYTHONPATH=src .venv/bin/python -m aldconf surrogate --x 0.012 --Q 300 --p 316 --g 17.5
PYTHONPATH=src .venv/bin/python -m aldconf pareto --max-lag 5
```

The scikit-learn GP reproduces the MATLAB fitrgp leave-one-out R^2: 0.999 / 0.986 / 0.746 (Python) against 0.999 /
0.988 / 0.780 (MATLAB) for log10 pulse time / utilization / edge lag (`figures/doe_gp_python_report.txt`). The Pareto
front of pulse time against precursor use (`figures/doe_pareto.png`) cuts the TMA per wafer pass by 12 % at the
centre point's pulse time.

### Use the kinetics in your own solver

The wall model (flat Langmuir surface plus a Knudsen/Langmuir hole per face, coverages integrated per time step,
`K_eff` returned for a Robin wall condition) is a standalone C-ABI library, `lib/aldkin` (`cmake -S lib/aldkin -B
lib/aldkin/build && cmake --build lib/aldkin/build`; `ctest` runs 11 checks). Three hooks exist:
- OpenFOAM: `reactor/lib/aldWallKinetics` are thin adapters around it (`patternedSurface`, `langmuirSticking`;
  bit-identical to the earlier boundary conditions on the regression case).
- Fluent: `adapters/fluent/ald_wall_udf.c` (DEFINE_INIT / DEFINE_ADJUST / DEFINE_SR_RATE); compiled against a stub,
  not yet run in Fluent.
- Any other code: `lib/aldkin/examples/plain_c_example.c` steps one face through a recorded chamber density history;
  Python through `aldconf.aldkin` (ctypes). API, units and the per-step call sequence: `lib/aldkin/README.md`.

### Continuous integration and Docker

![CI](https://github.com/Soham-ChemE/ald-conformality/actions/workflows/ci.yml/badge.svg)

Every push runs three jobs: the Python feature solver and its 144 tests on Python 3.12; the OpenFOAM chain in
OpenCFD's `opencfd/openfoam-default:2512` container (the two boundary conditions compiled with wmake, the steady
chamber flow, a 2 s TMA pulse over a patterned wafer, and a regression test of the wafer coverage against a stored
reference to 1e-6); and a check that the live page ships every asset it references.

The same chain runs anywhere Docker runs, no OpenFOAM or Python install needed:

```bash
docker build -t ald-conformality . && docker run --rm ald-conformality        # the test suite, ~1 min after the build
docker run --rm ald-conformality --quick                                      # + steady flow, regression pulse and
                                                                              #   the Python analyses, 10-20 min
```

`docker run --rm ald-conformality --full` reruns every chamber study (hours). `reproduce.sh` in the repository root is
the entry point the image uses; it also runs natively inside the OpenFOAM launcher.
```


## Method in one paragraph

Chamber: steady laminar N2 (300 Pa, 573 K, 300 sccm, Re 0.045), frozen for the species step; precursor as a passive
scalar with D from Chapman-Enskog scaling; gap Peclet number 0.09, so the inlet must fix total flux, not
concentration (a fixed-concentration inlet over-injects 11x). Wall: irreversible Langmuir on the flat surface; inside
each hole, quasi-steady Knudsen diffusion with a Langmuir sink (Ylilammi 2018), coverage advanced per cell per time
step; net uptake blends flat and hole-mouth fluxes by open-area fraction and enters OpenFOAM as a mixed condition.
Parameters: s = 5e-3 (TMA), 1e-4 (H2O), N0 = 4e18 /m2, 100 nm holes at 180 nm pitch, half the wafer patterned.

The pattern can also vary across the wafer: `patternedSurface` takes optional `ARProfile` and `holeDensityProfile`
tables of (radius, value) pairs, interpolated at each wafer face, so hole depth and hole density become functions of
radius (`reactor/make_layout_cases.py`, `coupling/postprocess_layout.py`). A dense AR-100 array confined to r < 75 mm
with bare wafer beyond 100 mm saturates its hole bottoms in 11.85 s at the centre instead of the uniform wafer's
14.05 s, while the bare edge takes 0.40-0.50 s instead of the blanket wafer's 0.35-0.38 s: the array draws down the gas
over the edge and the edge feeds the array back. A depth ramp from AR 100 at the centre to AR 60 at the edge gives
12.5 s at the centre and 7.6 s at the edge, tracking the local aspect ratio. In both cases the supply rule holds only
with the local wall-area ratio of the most demanding region (conservative by 15-21 %), not the wafer average
(`figures/pattern_layout.png`).

## Status

The earlier long write-up (`paper/main.tex`, `paper/main.pdf`, draft 0.9.5) is kept as the project record; its framing has been superseded by the prior-art review summarised above, and a manuscript on the lateral-channel analysis is in preparation. Live page at https://soham-cheme.github.io/ald-conformality/ with the rule-and-surrogate calculator.

## Limits

The lateral-channel results are for one process (Al2O3 from TMA and water) on profiles digitised from published figures, and the coupled chamber prediction is a model result that has not been compared with a measurement.

## Citation

See `CITATION.cff`. Validation data: Zenodo 3974438 (Puurunen and Ylivaara, Aalto, CC BY 4.0). Cross-check code:
Machball (Yanguas-Gil and Elam, Argonne). Measured anchors: Lu et al., JVST A 40 (2022); Coile et al., JVST A 38,
052403 (2020).

MIT License. Soham Kavathekar, University of Pennsylvania.
