"""simulate_exposures: the cumulative march through a ladder of exposures (the hydraulic kernels of docs/paper/mechanism_test.py)."""
import numpy as np
import pytest
from aldconf import Slit, Precursor, Process, simulate, simulate_exposures


def _proc(s, n_substeps=60, p=1.0, n_cells=400, length=200e-6):
    pr = Precursor(sticking=s, site_density=4e18, mass_amu=72.09, gpc=1e-10)
    return Process(Slit(500e-9, length, knudsen_correction="none"), pr, T=573.15, p_partial=p, t_dose=0.1, cycles=1, n_cells=n_cells,
                   n_substeps=n_substeps, knudsen_factor=1.0, narrowing=False)


def _half_depth(x, th):
    i = int(np.argmax(th < 0.5)); return x[i - 1] + (th[i - 1] - 0.5) / (th[i - 1] - th[i]) * (x[i] - x[i - 1])


E = 16.0 * (np.arange(1, 241) / 240.0) ** 2


def test_matches_simulate_in_the_fine_step_limit():
    """One exposure by `simulate` with very many uniform steps and the ladder march agree."""
    e = float(E[119]); x, th = simulate_exposures(_proc(0.01), E[:120], 100); r = simulate(_proc(0.01, n_substeps=20000, p=e / 0.1))
    z = x / 500e-9; assert abs(_half_depth(z, th[-1]) / _half_depth(z, r.thickness / 1e-10) - 1) < 0.003


def test_step_converged():
    """Halving the step moves the half-coverage depth by less than 0.5 %, also for a steep front."""
    for s in (0.01, 0.2):
        x, a = simulate_exposures(_proc(s), E, 100); x, b = simulate_exposures(_proc(s), E, 200); z = x / 500e-9
        for i in (60, 150, 239): assert abs(_half_depth(z, a[i]) / _half_depth(z, b[i]) - 1) < 0.005


def test_diffusion_limit():
    """For a large sticking coefficient the front lies at sqrt(8 tau / 3) gaps, tau the collisions per site at the mouth."""
    tau_per_pas = (np.sqrt(8 * 1.380649e-23 * 573.15 / (np.pi * 72.09 * 1.66053907e-27)) / 4) / (1.380649e-23 * 573.15 * 4e18)
    x, th = simulate_exposures(_proc(0.2), E, 100); z = x / 500e-9
    for i in (100, 239): assert abs(_half_depth(z, th[i]) / np.sqrt(8 * tau_per_pas * E[i] / 3) - 1) < 0.02


def test_one_call_per_exposure_lags():
    """The reason for the march: 60 uniform steps per exposure leave the front of a large exposure behind."""
    e = float(E[-1]); x, th = simulate_exposures(_proc(0.06), E, 100); r = simulate(_proc(0.06, n_substeps=60, p=e / 0.1)); z = x / 500e-9
    assert _half_depth(z, r.thickness / 1e-10) < 0.95 * _half_depth(z, th[-1])


def test_rejects_a_ladder_that_does_not_rise():
    with pytest.raises(ValueError): simulate_exposures(_proc(0.01), [1.0, 0.5], 10)
