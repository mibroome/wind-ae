"""Shared fixtures for the Wind-AE test suite.

Design rules used throughout the suite
--------------------------------------
1. No module-level simulation objects. Importing a test module must not run the
   solver, read files or mutate state (pytest collects every module before running any).
2. Two kinds of fixture:
     windsoln  - READ-ONLY, shared per module, no solver involved (fast).
     fresh_sim - a brand-new wind_simulation in its own tmp workdir, loaded with the
                 reference planet. Use it for anything that mutates state or runs the solver.
3. Nothing is ever written inside the installed package; all I/O goes to tmp_path.
"""
import pytest

from wind_ae.wrapper.relax_wrapper import wind_simulation as wind_sim
from wind_ae.wrapper.wrapper_utils.windsoln import wind_solution

from .helpers import REFERENCE_PLANET


@pytest.fixture(scope='session')
def planet_file():
    """Path (str) of the reference solution owned by the test suite (tests/data/)."""
    if not REFERENCE_PLANET.exists():
        pytest.fail(f'reference planet file missing: {REFERENCE_PLANET}')
    return str(REFERENCE_PLANET)


@pytest.fixture(scope='module')
def windsoln(planet_file):
    """READ-ONLY wind_solution of the reference planet, post-facto quantities included.

    Shared by every test in a module, so tests must not mutate it. Tests that need to
    change attributes should work on copy.copy(windsoln) / copy.deepcopy(windsoln).
    """
    return wind_solution(file=planet_file, calc_postfacto=True, print_warnings=False)


@pytest.fixture
def fresh_sim(planet_file, tmp_path):
    """A new wind_simulation with an isolated workdir, loaded with the reference planet."""
    sim = wind_sim(workdir=tmp_path)
    sim.load_planet(planet_file, print_atmo=False, print_warnings=False)
    return sim
