"""End-to-end behaviour of the real C solver.  Slow: select with -m slow, skip with -m "not slow".

Each test ends with assert_valid_solution(), because a return code of 0 only means the C
program did not crash.  Quantities asserted here were measured on the reference planet
(gcc, x86-64 Linux); the observed values are quoted so you can judge how much margin each
tolerance leaves on your machine.
"""
import pytest

from wind_ae.wrapper.relax_wrapper import wind_simulation as wind_sim

from .helpers import assert_valid_solution

pytestmark = pytest.mark.slow


def test_run_wind_returns_success_and_a_valid_solution(fresh_sim):
    assert fresh_sim.run_wind() == 0
    assert_valid_solution(fresh_sim.windsoln)


def test_expedited_run_switches_off_outward_integration(fresh_sim):
    assert fresh_sim.run_wind(expedite=True) == 0
    assert fresh_sim.windsoln.flags_tuple[0] == 0
    assert_valid_solution(fresh_sim.windsoln)


def test_solver_output_is_a_fixed_point_of_the_solver(fresh_sim):
    """Re-running the solver on its own output changes nothing.  Observed: 1e-12."""
    assert fresh_sim.run_wind() == 0
    first = fresh_sim.windsoln.Mdot
    assert fresh_sim.run_wind() == 0
    assert fresh_sim.windsoln.Mdot == pytest.approx(first, rel=1e-9)


def test_solver_is_deterministic(planet_file, tmp_path):
    """Two independent simulations give identical answers (what makes tight regression tolerances possible)."""
    mdots = []
    for k in range(2):
        sim = wind_sim(workdir=tmp_path / f'run{k}')
        sim.load_planet(planet_file, print_atmo=False, print_warnings=False)
        assert sim.run_wind() == 0
        mdots.append(sim.windsoln.Mdot)
    assert mdots[0] == pytest.approx(mdots[1], rel=1e-12)


def test_reference_file_agrees_with_what_the_current_solver_produces(fresh_sim):
    """Detects drift between the reference file and the solver that is supposed to have produced it.

    tests/data/reference_planet.csv is a fixed point of the December 2026 solver: observed 1.8e-13
    (Linux/gcc; the Mac and Linux builds agree to 2e-13).  If this fails after you change the C code,
    the physics changed: regenerate the reference (TESTING_NOTES.md).  The package's own
    saves/test.csv fails this badly (+58%), see test_known_defects.py.
    """
    from_file = fresh_sim.windsoln.Mdot
    assert fresh_sim.run_wind() == 0
    assert fresh_sim.windsoln.Mdot == pytest.approx(from_file, rel=1e-9)


def test_mass_loss_responds_to_ionizing_flux_and_the_ramp_is_reversible(fresh_sim):
    """Metamorphic test: raising Ftot raises Mdot (near-linearly, energy-limited), and ramping back
    returns exactly to the starting point (no hysteresis).  Observed: Mdot ratio 1.434 for x1.5 flux,
    0.508 for x0.5; round-trip difference 7e-13."""
    assert fresh_sim.run_wind() == 0
    f0, m0 = fresh_sim.windsoln.Ftot, fresh_sim.windsoln.Mdot

    assert fresh_sim.ramp_Ftot(1.5 * f0, make_plot=False) == 0
    assert_valid_solution(fresh_sim.windsoln)
    assert 1.2 < fresh_sim.windsoln.Mdot / m0 < 1.6

    assert fresh_sim.ramp_Ftot(f0, make_plot=False) == 0
    assert_valid_solution(fresh_sim.windsoln)
    assert fresh_sim.windsoln.Mdot == pytest.approx(m0, rel=1e-6)

    assert fresh_sim.ramp_Ftot(0.5 * f0, make_plot=False) == 0
    assert 0.3 < fresh_sim.windsoln.Mdot / m0 < 0.8


def test_stronger_gravity_lowers_mass_loss(fresh_sim):
    """Ramping to a heavier planet must reduce Mdot.  Observed ratio for Mp x1.15: 0.577.

    The original ramp tests ramped to the CURRENT parameters, which ramp_var short-circuits
    ("already done"), so they never exercised the ramping code.
    """
    assert fresh_sim.run_wind() == 0
    m0 = fresh_sim.windsoln.Mdot
    target = fresh_sim.system.deepcopy()
    target.assign('Mp', 1.15 * target.Mp)
    assert fresh_sim.ramp_grav(target, make_plot=False) == 0
    assert_valid_solution(fresh_sim.windsoln)
    assert fresh_sim.windsoln.Mdot < m0
    assert fresh_sim.windsoln.Mp == pytest.approx(target.Mp, rel=1e-9)
    assert fresh_sim.windsoln.Rp == pytest.approx(target.Rp, rel=1e-9)


def test_adding_then_removing_a_metal(fresh_sim):
    """add_metals(['CI'], Z=2) gives a valid solution at the requested metallicity; removing it
    returns to a pure H/He atmosphere.  Observed: Mdot ratio 1.025 after adding.

    That Mdot also returns to its starting value is tested separately in test_known_defects.py:
    with the December 2026 version it does not (He atomic mass becomes 3.016 amu)."""
    assert fresh_sim.run_wind() == 0
    m0 = fresh_sim.windsoln.Mdot

    assert fresh_sim.add_metals(['CI'], Z=2) == 0
    w = fresh_sim.windsoln
    assert_valid_solution(w)
    assert w.species_list_spaced == ['H I', 'He I', 'C I']
    assert w.current_metallicity() == 2
    assert w.Mdot == pytest.approx(m0, rel=0.1)

    fresh_sim.remove_metals(['CI'])
    w = fresh_sim.windsoln
    assert_valid_solution(w)
    assert w.species_list_spaced == ['H I', 'He I']
    assert w.current_metallicity() is None
    assert w.Mdot == pytest.approx(m0, rel=0.1)
