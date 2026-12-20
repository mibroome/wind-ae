"""Property-based tests (hypothesis): statements that must hold for ALL inputs in a range.

Hypothesis searches the range for counter-examples and shrinks any it finds to a minimal
case, which example-based tests with hand-picked numbers cannot do.
"""
import numpy as np
import pytest
from hypothesis import HealthCheck, given, settings, strategies as st

from wind_ae.wrapper.wrapper_utils import constants as const
from wind_ae.wrapper.wrapper_utils.system import system

from .helpers import solver_l1_fraction

slow_ok = settings(deadline=None, max_examples=40,
                   suppress_health_check=[HealthCheck.function_scoped_fixture])
positive = st.floats(min_value=1e-3, max_value=1e40, allow_nan=False, allow_infinity=False)


@given(values=st.tuples(*[positive] * 6), var=st.sampled_from(['Mp', 'Rp', 'Mstar', 'semimajor', 'Ftot', 'Lstar']),
       new=positive)
def test_system_assign_value_round_trip(values, var, new):
    s = system(*values)
    before = dict(zip(['Mp', 'Rp', 'Mstar', 'semimajor', 'Ftot', 'Lstar'], values))
    s.assign(var, new)
    assert s.value(var) == new
    assert all(s.value(k) == v for k, v in before.items() if k != var)


@slow_ok
@given(q=st.floats(min_value=1e-9, max_value=0.99))
def test_roche_lobe_is_a_root_of_the_L1_equation(windsoln, q):
    x = solver_l1_fraction(windsoln, q)
    assert 0.0 < x < 1.0
    residual = q / x ** 2 - 1.0 / (1.0 - x) ** 2 + 1.0 - (1.0 + q) * x
    assert abs(residual) < 1e-7 * max(q / x ** 2, 1.0 / (1.0 - x) ** 2)


@slow_ok
@given(q=st.floats(min_value=1e-9, max_value=0.99), scale=st.floats(min_value=1e-3, max_value=1e3))
def test_roche_lobe_depends_only_on_the_mass_ratio(windsoln, q, scale):
    import copy
    c = copy.copy(windsoln)
    c.Mstar, c.Mp, c.semimajor, c.Rp = scale, scale * q, 1.0, 1.0
    c.calc_roche_lobe()
    assert c.R_roche == pytest.approx(solver_l1_fraction(windsoln, q), rel=1e-9)


@slow_ok
@given(energy=st.floats(min_value=14.0, max_value=1500.0))
def test_tau_is_unit_invariant_nonnegative_and_nonincreasing_outward(windsoln, energy):
    cm = const.hc / (energy * const.eV)
    tau = windsoln.tau_array(energy, 'eV')
    # The polished reference has slightly negative Ncol over its last 9 points (see
    # test_known_defects.py), which gives tau ~ -1e-8 * tau_max there.  Allow that, no more.
    assert np.all(tau >= -1e-6 * tau.max())
    assert np.all(np.diff(tau) <= 1e-12 * max(tau.max(), 1e-300))
    np.testing.assert_allclose(windsoln.tau_array(cm, 'cm'), tau, rtol=1e-10, atol=0.0)
