"""System and physics containers (replaces test_system.py and test_physics.py).

Same intent as the originals, but every test gets its own object (no shared mutable
state, so tests can run in any order or in parallel) and floats are compared with
tolerances instead of np.round / ==.
"""
import numpy as np
import pytest

from wind_ae.wrapper.wrapper_utils import constants as const
from wind_ae.wrapper.wrapper_utils.system import system

SYSTEM_VARS = ['Mp', 'Rp', 'Mstar', 'semimajor', 'Ftot', 'Lstar']


# ------------------------------------------------------------------ system
def test_system_tuple_matches_the_reference_planet(fresh_sim):
    expected = (1.33e30, 1.0e10, 1.988416e33, 7.48e11, 1095.712977126, 6.80742e33)
    assert fresh_sim.system.system_tuple() == pytest.approx(expected, rel=1e-9)


def test_system_value_without_argument_is_the_tuple_without_lstar(fresh_sim):
    """Documents the current contract: value() returns 5 numbers, system_tuple() returns 6."""
    s = fresh_sim.system
    assert s.value() == s.system_tuple()[:5]


@pytest.mark.parametrize('var', SYSTEM_VARS)
def test_system_assign_then_value_round_trips_and_touches_nothing_else(fresh_sim, var):
    s = fresh_sim.system
    before = dict(zip(SYSTEM_VARS, s.system_tuple()))
    s.assign(var, 3.21e20)
    assert s.value(var) == 3.21e20
    for other in SYSTEM_VARS:
        if other != var:
            assert s.value(other) == before[other]


def test_system_deepcopy_is_independent(fresh_sim):
    original = fresh_sim.system
    clone = original.deepcopy()
    clone.assign('Mp', 1.0)
    assert original.Mp == pytest.approx(1.33e30)
    assert clone.system_tuple()[1:] == original.system_tuple()[1:]


@pytest.mark.parametrize('norm, mass_tag, radius_tag, mass_in_units', [
    ('Jupiter', 'MJ', 'RJ', 1.33e30 / const.Mjupiter),
    ('Earth', 'ME', 'RE', 1.33e30 / const.Mearth),
])
def test_print_system_reports_normalised_quantities(fresh_sim, capsys, norm, mass_tag, radius_tag, mass_in_units):
    fresh_sim.system.print_system(norm=norm)
    out = capsys.readouterr().out
    assert mass_tag in out and radius_tag in out
    assert f'{mass_in_units:8.2f}'.strip() in out


# ------------------------------------------------------------------ physics
def test_mass_fractions_of_the_reference_atmosphere(fresh_sim):
    hx = np.asarray(fresh_sim.physics.physics_tuple()[0])
    assert hx == pytest.approx([0.796995270, 0.203004730], rel=1e-7)
    assert hx.sum() == pytest.approx(1.0, abs=1e-12)


def test_physics_value_for_mass_fraction_agrees_with_tuple(fresh_sim):
    p = fresh_sim.physics
    np.testing.assert_array_equal(p.value('HX'), p.physics_tuple()[0])


def test_physics_assign_mass_fractions(fresh_sim):
    p = fresh_sim.physics
    p.assign('HX', [0.9, 0.1])
    assert p.HX[0] == 0.9 and p.value('HX')[1] == 0.1


def test_atomic_masses_have_the_helium_to_hydrogen_ratio(fresh_sim):
    m = np.asarray(fresh_sim.physics.atomic_masses)
    assert m[0] == pytest.approx(const.mH, rel=1e-3)
    assert m[1] / m[0] == pytest.approx(4.0026 / 1.0079, rel=5e-3)


def test_atomic_number_and_electron_count_of_neutral_species(fresh_sim):
    p = fresh_sim.physics
    np.testing.assert_array_equal(p.Z, [1, 2])
    np.testing.assert_array_equal(p.Ne, [1, 2])


# ------------------------------------------------------------------ physics container
# These were xfail(strict=True) in test_known_defects.py until the December 2026 version fixed
# physics.py (`var == "HX" or "mass_fraction"` was always true).
def _equal(a, b):
    return np.array_equal(np.asarray(a, dtype=object), np.asarray(b, dtype=object))


@pytest.mark.parametrize('name', ['species_list', 'atomic_masses', 'molec_adjust',
                                  'kappa_opt', 'kappa_IR', 'gamma', 'Z', 'Ne'])
def test_physics_value_returns_the_requested_attribute(fresh_sim, name):
    p = fresh_sim.physics
    got = p.value(name)
    assert _equal(got, getattr(p, name)), f'value({name!r}) returned {got!r}'


def test_physics_assign_changes_only_the_requested_attribute(fresh_sim):
    p = fresh_sim.physics
    hx_before = np.array(p.HX, copy=True)
    p.assign('gamma', 1.4)
    assert p.gamma == 1.4
    np.testing.assert_array_equal(p.HX, hx_before)


def test_physics_deepcopy_returns_an_independent_equal_object(fresh_sim):
    p = fresh_sim.physics
    clone = p.deepcopy()
    clone.assign('HX', np.array([0.5, 0.5]))
    np.testing.assert_allclose(p.HX, [0.796995270, 0.203004730], rtol=1e-7)
    assert clone.gamma == p.gamma


def test_print_physics_runs(fresh_sim, capsys):
    fresh_sim.physics.print_physics()
    out = capsys.readouterr().out
    assert 'Physics parameters' in out
    assert 'H I' in out and 'He I' in out
