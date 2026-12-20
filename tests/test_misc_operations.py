"""Replacement for the original test_misc.py (tidal gravity, Ncol_sp, integrate_out, erf velocity).

What changed and why
  * test_raise_Ncol_sp asserted (start - new) / start < 1e-4.  After raising Ncol_sp by a factor of
    2 that quantity is -1, so the assertion passed for ANY change, including no change at all
    (it would even pass if Ncol_sp had been lowered by up to 0.01%).  It now checks the new value is
    exactly twice the old one.
  * test_turn_off_tidal_grav only looked at the flag.  It now also checks the physics: without the
    tidal term the sonic point moves far outward and the mass-loss rate drops (the tidal
    potential is what lets gas escape through the L1 point).
  * test_integrate_out asserted flags_tuple[-1] == 1.  The last element of flags_tuple is
    molec_layer; the integrate_outward flag is flags_tuple[0].  The molecular-layer flag is already 1
    in the reference planet, so the original test could not fail if integrate_out() did nothing.
  * Each test uses its own simulation (the original shared one module-level object and so
    test_integrate_out ran on whatever test_raise_Ncol_sp had left behind).
"""
import pytest

from .helpers import assert_valid_solution


@pytest.mark.slow
def test_turn_off_tidal_gravity_moves_sonic_point_out_and_lowers_mass_loss(fresh_sim):
    """Observed: flag -> 0, R_sp 3.66 -> 10.5 Rp, Mdot ratio 0.660."""
    assert fresh_sim.run_wind() == 0
    w0 = fresh_sim.windsoln
    r_sp0, m0 = w0.R_sp, w0.Mdot
    assert w0.flags_tuple[1] == 1

    fresh_sim.turn_off_tidal_grav()

    w = fresh_sim.windsoln
    assert w.flags_tuple[1] == 0
    assert w.R_sp > 2 * r_sp0
    assert 0.5 < w.Mdot / m0 < 0.75
    assert_valid_solution(w)


@pytest.mark.slow
def test_raise_Ncol_sp_scales_the_boundary_value_exactly(fresh_sim):
    start = fresh_sim.windsoln.Ncol_sp.copy()
    fresh_sim.raise_Ncol_sp(by_factor=2)
    assert fresh_sim.windsoln.Ncol_sp == pytest.approx(2.0 * start, rel=1e-9)


@pytest.mark.slow
def test_integrate_out_switches_on_outward_integration(fresh_sim):
    assert fresh_sim.run_wind(expedite=True) == 0
    assert fresh_sim.windsoln.flags_tuple[0] == 0      # [0] is integrate_outward
    n_before = len(fresh_sim.windsoln.soln)

    fresh_sim.integrate_out()

    assert fresh_sim.windsoln.flags_tuple[0] == 1
    assert len(fresh_sim.windsoln.soln) >= n_before
    assert_valid_solution(fresh_sim.windsoln)


def test_erf_velocity_index_is_inside_the_grid_and_below_the_sonic_point(fresh_sim):
    idx = fresh_sim._erf_velocity(return_idx=True)[-1]
    assert 10 < idx < fresh_sim.windsoln.crit_index
