"""Replacement for the original test_polish_bcs.py.

What changed and why
  * The original shared ONE simulation across all tests, in file order, and its last two tests
    (turn_off then turn_on the molecular layer) only passed because the earlier tests happened to
    polish the state first.  Every test here starts from a fresh simulation.
  * Return code 0 was the only assertion for polish_bcs, converge_mol_atomic_transition and
    converge_Rmax.  The tests now check what these functions are for: a physically valid
    solution, a modest change in the answer, and (for converge_Rmax) that Rmax lands on the
    Coriolis radius it is meant to converge to.
  * test_Ncol_convergence asserted only that two numbers differ (Ncol_no_out != Ncol_int_out),
    which is true for any floating point noise.  It now asserts the physically meaningful
    relationships.
"""
import numpy as np
import pytest

from .helpers import assert_valid_solution


@pytest.mark.slow
def test_polish_bcs_converges_and_barely_changes_the_answer(fresh_sim):
    assert fresh_sim.run_wind() == 0
    m0 = fresh_sim.windsoln.Mdot
    assert fresh_sim.polish_bcs() == 0
    assert_valid_solution(fresh_sim.windsoln)
    # Observed 0.9946: the reference is already polished, but polish_bcs is not exactly idempotent
    # (converge_Ncol_sp stops at an 8% tolerance).
    assert fresh_sim.windsoln.Mdot == pytest.approx(m0, rel=0.02)


@pytest.mark.slow
@pytest.mark.parametrize('polish', [False, True])
def test_converge_mol_atomic_transition(fresh_sim, polish):
    assert fresh_sim.run_wind() == 0
    m0 = fresh_sim.windsoln.Mdot
    assert fresh_sim.converge_mol_atomic_transition(polish=polish) == 0
    assert_valid_solution(fresh_sim.windsoln)
    assert fresh_sim.windsoln.Mdot == pytest.approx(m0, rel=0.10)


@pytest.mark.slow
def test_converge_Rmax_sets_outer_boundary_to_the_coriolis_radius(fresh_sim):
    assert fresh_sim.run_wind(expedite=True) == 0
    assert fresh_sim.converge_Rmax() == 0
    w = fresh_sim.windsoln
    w.add_user_vars()
    assert np.isfinite(w.R_cori)
    assert w.Rmax == pytest.approx(w.R_cori, rel=2e-2)
    assert_valid_solution(w)


@pytest.mark.slow
def test_self_consistent_Ncol_depends_on_outward_integration(fresh_sim):
    """find_self_consistent_Ncol returns (current, goal) column densities at the sonic point."""
    assert fresh_sim.run_wind(expedite=True) == 0
    current0, goal0 = fresh_sim.find_self_consistent_Ncol()
    fresh_sim.integrate_out()
    current1, goal1 = fresh_sim.find_self_consistent_Ncol()

    for arr in (current0, goal0, current1, goal1):
        assert np.all(np.isfinite(arr)) and np.all(np.asarray(arr) >= 0)
    # the goal is computed from the solution past the sonic point, so it must change when
    # that part of the solution is added
    assert not np.allclose(goal0, goal1, rtol=1e-6)
    # and the reference's Ncol_sp is self-consistent once integrated out.  Observed 1.000; the stale
    # saves/test.csv gave 2.05 (that is how this test failed on your Mac).
    assert 0.9 < goal1[0] / current1[0] < 1.1


@pytest.mark.slow
def test_turn_off_molecular_layer_clears_both_flags_and_keeps_a_valid_solution(fresh_sim):
    """Observed: Mdot ratio 0.952."""
    assert fresh_sim.run_wind() == 0
    m0 = fresh_sim.windsoln.Mdot
    assert fresh_sim.turn_off_molecular_layer() == 0
    flags = fresh_sim.windsoln.flags_tuple
    assert flags[3] == 0 and flags[7] == 0         # bolo_heat_cool and molec_layer
    assert 0.85 < fresh_sim.windsoln.Mdot / m0 < 1.05
    assert_valid_solution(fresh_sim.windsoln)


@pytest.mark.slow
def test_molecular_layer_round_trip_from_the_reference_planet(fresh_sim):
    """Off then on again restores the molecular layer and the mass-loss rate.  In the previous
    version this failed from the unpolished reference (rc 1 after ~230 s, flags stuck at 0.5998);
    it passes with the December 2026 version on both Linux and macOS."""
    m0 = fresh_sim.windsoln.Mdot
    assert fresh_sim.turn_off_molecular_layer() == 0
    assert fresh_sim.turn_on_molecular_layer() == 0
    flags = fresh_sim.windsoln.flags_tuple
    assert flags[3] == 1 and flags[7] == 1
    assert fresh_sim.windsoln.Mdot == pytest.approx(m0, rel=0.05)
    assert_valid_solution(fresh_sim.windsoln)
