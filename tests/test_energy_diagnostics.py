"""Diagnostics added in the December 2026 version: energy_terms / energy_balance,
check_neutral_fractions, converge_Ys_rmin and calc_F_XUV.

None of these run the solver except where stated, so the module is fast.  The negative
controls (a dropped term, a negative Ys) check that each diagnostic can actually fire:
a check that never warns is indistinguishable from one that is switched off.
"""
import copy
import warnings

import numpy as np
import pytest

from wind_ae.wrapper.wrapper_utils import constants as const
from wind_ae.wrapper.wrapper_utils.windsoln import EnergyBalanceWarning

pytestmark = pytest.mark.physics


# ------------------------------------------------------------------ energy balance
def test_energy_terms_are_finite_and_include_the_terms_switched_on_by_the_flags(windsoln):
    terms = windsoln.energy_terms()
    assert {'heat_ion', 'cool_PdV', 'heat_advect', 'boloheat', 'bolocool'} <= set(terms)
    assert ('cool_lyman' in terms) == bool(windsoln.linecool)
    n = len(windsoln.soln)
    for name, values in terms.items():
        assert values.shape == (n,), name
        assert np.all(np.isfinite(values)), name


def test_converged_reference_balances_energy_without_warning(windsoln):
    """Observed worst residual 3.9e-4 outside the excluded regions (tolerance 1e-2)."""
    with warnings.catch_warnings():
        warnings.simplefilter('error', EnergyBalanceWarning)
        residual, mask, worst = windsoln.energy_balance()
    assert worst < 2e-3
    assert residual.shape == mask.shape == (len(windsoln.soln),)
    assert np.all((residual >= 0) & (residual <= 1))


def test_energy_balance_excludes_only_a_small_part_of_the_grid(windsoln):
    """Guards the previous test against passing by masking almost everything.  Observed: 94% checked."""
    _, mask, _ = windsoln.energy_balance(warn=False)
    assert mask.mean() > 0.85
    assert not mask[:3].any() and not mask[-1]


@pytest.mark.parametrize('dropped', ['heat_ion', 'cool_PdV', 'cool_lyman'])
def test_energy_balance_warns_when_a_term_is_missing(windsoln, dropped):
    """Negative control: the scenario the docstring of energy_terms warns about (a heating or
    cooling term added to the C code but not to the post-facto calculation).

    Limitation (measured): dropping 'bolocool' does NOT trigger the warning, because bolometric
    heating/cooling matter mainly inside the molecular-to-atomic transition, which energy_balance
    excludes by design.  A missing term that acts only there would go unnoticed."""
    c = copy.copy(windsoln)
    full = windsoln.energy_terms()
    c.energy_terms = lambda: {k: v for k, v in full.items() if k != dropped}
    with pytest.warns(EnergyBalanceWarning, match='do not sum to zero'):
        _, _, worst = c.energy_balance()
    assert worst > 1e-2


def test_energy_balance_tolerance_and_warn_switch(windsoln):
    worst = windsoln.energy_balance(warn=False)[2]
    with pytest.warns(EnergyBalanceWarning):
        windsoln.energy_balance(tol=worst / 2)
    with warnings.catch_warnings():
        warnings.simplefilter('error', EnergyBalanceWarning)
        windsoln.energy_balance(tol=worst / 2, warn=False)


# ------------------------------------------------------------------ neutral fractions
def test_reference_has_no_negative_neutral_fractions(windsoln):
    with warnings.catch_warnings():
        warnings.simplefilter('error', EnergyBalanceWarning)
        assert windsoln.check_neutral_fractions() == []


def test_check_neutral_fractions_reports_a_negative_value(windsoln):
    c = copy.copy(windsoln)
    c.soln = windsoln.soln.copy()
    ys = c.soln['Ys_HeI'].to_numpy(copy=True)
    ys[2] = -1e-3
    c.soln['Ys_HeI'] = ys
    with pytest.warns(EnergyBalanceWarning, match='HeI'):
        assert c.check_neutral_fractions() == ['HeI']
    assert windsoln.check_neutral_fractions(warn=False) == []    # shared fixture untouched


# ------------------------------------------------------------------ converge_Ys_rmin
def test_converge_Ys_rmin_is_free_when_nothing_is_ionized_at_the_base(fresh_sim, monkeypatch):
    """Documented: species neutral at the base are untouched and no relaxation run is made."""
    def no_solver(*args, **kwargs):
        raise AssertionError('converge_Ys_rmin ran the solver although nothing needed changing')
    monkeypatch.setattr(fresh_sim, 'run_wind', no_solver)
    ys_before = np.array(fresh_sim.windsoln.Ys_rmin, copy=True)
    assert fresh_sim.converge_Ys_rmin(quiet=True) == 0
    np.testing.assert_array_equal(fresh_sim.windsoln.Ys_rmin, ys_before)


def test_converge_Ys_rmin_restores_the_boundary_conditions_if_the_solver_fails(fresh_sim, monkeypatch):
    """Force the 'ionized at the base' branch by demanding Ys_rmin = 0.5, and make the solver fail:
    the full step is tried, then 1/4 and 1/16 of it; then return code 1 and the original
    boundary conditions written back."""
    bcs = list(fresh_sim.windsoln.bcs_tuple)
    bcs[4] = np.array([0.5, 0.5])
    fresh_sim.windsoln.bcs_tuple = bcs
    fresh_sim.windsoln.Ys_rmin = bcs[4]
    written = []
    real_write = fresh_sim.inputs.write_bcs
    monkeypatch.setattr(fresh_sim.inputs, 'write_bcs', lambda *a: (written.append(a), real_write(*a)))
    runs = []
    monkeypatch.setattr(fresh_sim, 'run_wind', lambda *a, **k: (runs.append(1), 1)[1])
    assert fresh_sim.converge_Ys_rmin(quiet=True) == 1
    assert len(runs) == 3                                          # full step, 1/4, 1/16; no more
    assert len(written) == 4                                       # 3 attempts + restore
    original = np.array([0.5, 0.5])
    full_step = np.asarray(written[0][4]) - original
    assert not np.allclose(full_step, 0)                           # the attempted update differed
    for w, frac in zip(written[:3], [1, 1/4, 1/16]):
        np.testing.assert_allclose(w[4], original + frac*full_step)
    np.testing.assert_array_equal(written[-1][4], original)       # originals restored

# ------------------------------------------------------------------ calc_F_XUV
def test_calc_F_XUV_rejects_unknown_units(windsoln):
    with pytest.raises(ValueError, match='Invalid units'):
        windsoln.calc_F_XUV([13.6, 100], units='furlongs')


@pytest.mark.parametrize('units', ['nm', 'cm', 'ergs'])
def test_calc_F_XUV_is_unit_invariant_for_array_ranges(windsoln, units):
    """Same band expressed in each unit.  (A plain list fails for these units:
    see test_known_defects.py.)"""
    e_ev = np.array([13.6, 100.0])
    band = {'nm': const.hc / (e_ev * const.eV) * 1e7,
            'cm': const.hc / (e_ev * const.eV),
            'ergs': e_ev * const.eV}[units]
    assert windsoln.calc_F_XUV(band, units) == pytest.approx(windsoln.calc_F_XUV([13.6, 100.0]), rel=1e-12)


def test_calc_F_XUV_is_additive_and_bounded_by_the_total(windsoln):
    """Observed: 979 erg/s/cm^2 in 13.6-100 eV of Ftot = 1096."""
    low, high = windsoln.calc_F_XUV([13.6, 100]), windsoln.calc_F_XUV([100, 2000])
    whole = windsoln.calc_F_XUV([13.6, 2000])
    assert 0 < low < whole <= windsoln.F_wl.sum() * (1 + 1e-12)
    assert low + high == pytest.approx(whole, rel=1e-3)     # bins exactly at 100 eV, if any, excluded
