"""Replacement for the original test_bcs.py.

What changed and why
  * The original ramp tests ramped Rmin, rho_rmin and T_rmin to the values they ALREADY had,
    so ramp_var returned "already done" immediately and no ramping code ran.  The ramps now go
    to genuinely different targets (expressed relative to the loaded values, not as magic numbers).
  * Each ramp checks that the boundary condition reached its goal, that the solution is still
    physically valid, and how strongly mass loss responds - which the papers make claims about:
      - Murray-Clay et al. 2009 and Broome et al. 2025 find Mdot is insensitive to T(Rmin);
      - both stress that the radius where UV is absorbed (set by Rmin) matters a lot.
  * Failure contract (None) is kept, but also checks the simulation is left untouched.
"""
import numpy as np
import pytest

from .helpers import assert_valid_solution


# ---------------------------------------------------------------- analytic base conditions (fast)
def test_find_base_bcs_returns_physical_boundary_values(fresh_sim):
    r_min, r_max, rho_min, t_min = fresh_sim.find_base_bcs()
    assert 1.0 <= r_min < 2.0                 # in Rp
    assert r_max > r_min
    assert 0.0 < rho_min <= 1e5               # in 1e-15 g/cm^3
    assert 0.1 < t_min <= 1.0                 # in 1e4 K


def test_find_base_bcs_regression(fresh_sim):
    """Pure function of the loaded planet (no solver): pinned tightly."""
    got = fresh_sim.find_base_bcs()
    assert got == pytest.approx((1.057257675811529, 6.775951214639, 18161.755455469785, 0.15348209185160616), rel=1e-8)


# ---------------------------------------------------------------- ramps to NEW targets (slow)
@pytest.mark.slow
def test_ramp_base_bcs_succeeds_and_leaves_a_valid_solution(fresh_sim):
    assert fresh_sim.ramp_base_bcs() == 0
    assert_valid_solution(fresh_sim.windsoln)


@pytest.mark.slow
@pytest.mark.parametrize('method, attr, factor, mdot_ratio_bounds', [
    # Observed Mdot ratios (each ramp run in isolation, relative to the solver's own fixed point),
    # December 2026 version: Rmin x1.03 -> 1.170;  T_rmin x1.2 -> 1.008;  rho_rmin x0.8 -> 0.993.
    ('ramp_Rmin', 'Rmin', 1.03, (1.10, 1.30)),        # launch radius matters: +3% in Rmin gives ~+20% in Mdot
    ('ramp_T_rmin', 'T_rmin', 1.2, (0.94, 1.06)),     # weak dependence on base temperature (MC09, Broome+25)
    ('ramp_rho_rmin', 'rho_rmin', 0.8, (0.94, 1.06)),  # and on base density
])
def test_boundary_condition_ramp_reaches_its_goal(fresh_sim, method, attr, factor, mdot_ratio_bounds):
    # Start from the solver's own fixed point so the ratio isolates the effect of the new boundary
    # condition (the reference file already is one; the extra run guards against a stale reference).
    assert fresh_sim.run_wind() == 0
    start = getattr(fresh_sim.windsoln, attr)
    mdot0 = fresh_sim.windsoln.Mdot
    goal = factor * start

    assert getattr(fresh_sim, method)(goal) == 0
    assert getattr(fresh_sim.windsoln, attr) == pytest.approx(goal, rel=1e-9)
    assert_valid_solution(fresh_sim.windsoln)
    lo, hi = mdot_ratio_bounds
    assert lo < fresh_sim.windsoln.Mdot / mdot0 < hi


@pytest.mark.slow
@pytest.mark.parametrize('method, impossible_goal', [
    ('ramp_Rmin', 40.0), ('ramp_rho_rmin', 1.0), ('ramp_T_rmin', 2.0),
])
def test_impossible_boundary_condition_ramp_returns_none_and_changes_nothing(fresh_sim, method, impossible_goal):
    before = (fresh_sim.windsoln.Rmin, fresh_sim.windsoln.rho_rmin, fresh_sim.windsoln.T_rmin, fresh_sim.windsoln.Mdot)
    assert getattr(fresh_sim, method)(impossible_goal) is None
    after = (fresh_sim.windsoln.Rmin, fresh_sim.windsoln.rho_rmin, fresh_sim.windsoln.T_rmin, fresh_sim.windsoln.Mdot)
    assert after == pytest.approx(before, rel=1e-12)
