"""Replacement for the original test_ramp_to.py.

What changed and why
  * The original ramped to the CURRENT parameters (planet_tuple, windsoln.Ftot).  ramp_var returns
    immediately in that case, so those tests passed without exercising any ramping code.  The
    no-op behaviour is still tested (cheaply, and with an assertion that nothing changed), and a
    ramp to a genuinely different system is added.
  * The ramp_var error path is checked to leave the simulation untouched.
"""
import pytest

from .helpers import assert_valid_solution


@pytest.mark.slow
def test_ramp_to_new_system_reaches_target_and_raises_mass_loss(fresh_sim):
    """Observed: Mdot ratio 1.179 for x1.2 ionizing flux (energy-limited scaling is ~linear)."""
    assert fresh_sim.run_wind() == 0
    m0 = fresh_sim.windsoln.Mdot
    target = fresh_sim.system.deepcopy()
    target.assign('Ftot', 1.2 * target.Ftot)

    assert fresh_sim.ramp_to(target, integrate_out=False) == 0

    w = fresh_sim.windsoln
    assert w.Ftot == pytest.approx(target.Ftot, rel=1e-9)
    assert 1.10 < w.Mdot / m0 < 1.30
    assert_valid_solution(w)


@pytest.mark.slow
def test_ramp_to_current_system_is_a_direct_solve_and_idempotent(fresh_sim):
    """ramp_to(current system) prints "No ramping needed" but still re-solves, so it lands on the
    solver's own fixed point, which the reference file already is."""
    mdot = fresh_sim.windsoln.Mdot
    assert fresh_sim.ramp_to(fresh_sim.system.deepcopy(), integrate_out=False) == 0
    first = fresh_sim.windsoln.Mdot
    assert first == pytest.approx(mdot, rel=1e-6)
    assert fresh_sim.ramp_to(fresh_sim.system.deepcopy(), integrate_out=False) == 0
    assert fresh_sim.windsoln.Mdot == pytest.approx(first, rel=1e-9)
    assert_valid_solution(fresh_sim.windsoln)


def test_ramp_Ftot_to_current_value_changes_nothing(fresh_sim):
    mdot, soln = fresh_sim.windsoln.Mdot, fresh_sim.windsoln.soln.copy()
    assert fresh_sim.ramp_Ftot(fresh_sim.windsoln.Ftot, integrate_out=False, make_plot=False) == 0
    assert fresh_sim.windsoln.Mdot == mdot
    assert fresh_sim.windsoln.soln.equals(soln)


def test_ramp_grav_to_current_system_changes_nothing(fresh_sim):
    mdot = fresh_sim.windsoln.Mdot
    assert fresh_sim.ramp_grav(fresh_sim.system.deepcopy(), integrate_out=False, make_plot=False) == 0
    assert fresh_sim.windsoln.Mdot == mdot


def test_ramp_var_rejects_an_unknown_variable_class(fresh_sim):
    f0, mdot = fresh_sim.windsoln.Ftot, fresh_sim.windsoln.Mdot
    assert fresh_sim.ramp_var('Ftot', var_class='nonsense', var_end=100, make_plot=False) == -100
    assert fresh_sim.windsoln.Ftot == f0
    assert fresh_sim.windsoln.Mdot == mdot
