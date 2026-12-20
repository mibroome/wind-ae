"""Defects found while writing this suite.  Each test states the CORRECT behaviour and is
marked xfail(strict=True): it fails today, and as soon as the bug is fixed it XPASSes,
which (being strict) fails the run and tells you to delete the marker.

The physics.value/assign/deepcopy/print_physics defects listed here before were fixed in
the December 2026 version; their tests now live (unmarked) in test_physics_system.py.
"""
import numpy as np
import pytest

from wind_ae.wrapper.wrapper_utils import constants as const  # noqa: F401  (project convention)

defect = pytest.mark.xfail(strict=True)


@defect
def test_print_system_rejects_an_unknown_normalisation(fresh_sim):
    """Today raises UnboundLocalError (mass_norm never assigned); a ValueError naming the options is expected."""
    with pytest.raises(ValueError):
        fresh_sim.system.print_system(norm='Saturn')


@defect
def test_assigning_an_unknown_system_variable_raises(fresh_sim):
    """Design issue: a misspelt name (e.g. 'Ftott') only prints a message, so the run continues silently."""
    with pytest.raises((KeyError, ValueError, AttributeError)):
        fresh_sim.system.assign('Ftott', 1.0)


@defect
def test_tau_array_rejects_unknown_units(windsoln):
    """Today prints "Valid units are ..." and silently treats the number as eV."""
    with pytest.raises(ValueError):
        windsoln.tau_array(30.0, units='furlongs')


@defect
def test_ramp_var_error_message_names_the_offending_class(fresh_sim, capsys):
    """Today the message contains a literal '%s': the string mixes %-formatting with str.format()."""
    assert fresh_sim.ramp_var('Ftot', 1.0, var_class='nonsense') == -100
    assert 'nonsense' in capsys.readouterr().out


@defect
def test_secondary_ionization_rate_coefficients_are_non_negative(fresh_sim, planet_file):
    """generate_rate_coeffs() evaluates a CubicSpline of the Dere (2007) table at E - IP_m without
    limiting it to the tabulated range, so it extrapolates.  For the reference planet 68 of 236
    entries are negative (He-photoelectron -> H row: down to -3.7e-2 cm^3/s, larger in magnitude than the
    largest positive entry, 2.9e-2), including photon energies just above the He I threshold where
    the photoelectron is too slow to ionize anything and the rate should be exactly 0.  I did not trace
    the effect on Mdot; src/glq_rates.c contains no clipping of these values."""
    fresh_sim.load_uservars(planet_file)
    fresh_sim.generate_rate_coeffs()
    lines = open(fresh_sim.workdir + '/inputs/rate_coeffs.inp').read().splitlines()
    table = np.array([[float(x) for x in ln.split(',')] for ln in lines if ln and not ln.startswith('#')])
    assert table.min() >= 0.0, f'{int((table < 0).sum())} of {table.size} rate coefficients are negative'


@defect
def test_polished_solution_has_non_negative_column_densities(windsoln):
    """Found with the December 2026 version.  tests/data/reference_planet.csv is saves/test.csv after
    run_wind() + polish_bcs().  polish_bcs() moves Rmax out to the Coriolis radius and sets Ncol_sp
    "self-consistently" to within the 8% tolerance of converge_Ncol_sp(); Ncol then reaches zero
    ~0.025 Rp before Rmax and is negative over the last 9 grid points (H I min -7.7e12 cm^-2, i.e.
    -0.2% of its sonic-point value; He I over 4 points).  A column density cannot be negative; it makes
    tau slightly negative (exp(-tau) > 1) at the outer edge.  Either clip Ncol at 0 in the C code or
    make converge_Ncol_sp() err on the high side."""
    for sp in windsoln.species_list_unspaced:
        ncol = windsoln.soln['Ncol_' + sp].to_numpy()
        assert ncol.min() >= 0.0, f'{sp}: min Ncol {ncol.min():.3e} over {int((ncol < 0).sum())} points'


@defect
def test_shipped_reference_file_was_produced_by_the_current_solver():
    """saves/test.csv in the December 2026 package was not regenerated after the physics changed:
    its post-facto energy terms do not balance (max residual 0.33, tolerance 1e-2), it fails the
    Bernoulli test (drift 1.9e-2), and re-running the solver on it gives Mdot 2.895e10 g/s instead
    of its stored 1.828e10 (+58%, identical on Linux and macOS to 2e-13).  Regenerate it with
    run_wind() (+ polish_bcs()) and save_planet(); this test then XPASSes."""
    import warnings
    from wind_ae.wrapper.wrapper_utils.windsoln import wind_solution
    from .helpers import PACKAGE_TEST_CSV
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        w = wind_solution(file=str(PACKAGE_TEST_CSV), calc_postfacto=True, print_warnings=False)
    assert w.energy_balance(warn=False)[2] < 1e-2


# Standard atomic weights (IUPAC, abridged), amu
_STANDARD_WEIGHT = {'He': 4.0026, 'C': 12.011, 'O': 15.999, 'Mg': 24.305, 'Si': 28.085,
                    'Ar': 39.948, 'Fe': 55.845}
_DA = 1.66053906660e-24   # g


@defect
@pytest.mark.parametrize('name', ['HeI', 'ArI', 'FeI'])
def test_atomic_table_masses_are_standard_atomic_weights(name):
    """McAstro/atoms/atomic_table.txt (used by write_physics_params whenever atomic_masses is not
    passed, e.g. inside add_metals) lists the LIGHTEST isotope: He 3.016 amu (He-3, -25%),
    Ar 35.97 (-10%), Fe 53.94 (-3%); also Li -13%, B -7%.  Gas-phase abundances need the
    standard atomic weight (He-4 is 99.9998% of helium)."""
    import pandas as pd
    import importlib.resources as pkg_resources
    table = pd.read_csv(pkg_resources.files('wind_ae.McAstro.atoms').joinpath('atomic_table.txt'), comment='#')
    mass_amu = table.loc[table['Name'] == name, 'Atomic Mass'].iloc[0] / _DA
    assert mass_amu == pytest.approx(_STANDARD_WEIGHT[name[:-1]], rel=1e-2)


@defect
@pytest.mark.parametrize('species', ['Ar I', 'Fe I'])
def test_mcastro_species_mass_is_the_standard_atomic_weight(species):
    """McAtom.atomic_species picks the isotope with mass number A = 2Z (or the nearest one), which
    is wrong for Ar (gives Ar-36) and Fe (Fe-54).  This mass is what add_metals gives a new species."""
    import wind_ae.McAstro.atoms.atomic_species as McAtom
    mass_amu = McAtom.atomic_species(species).mass / _DA
    assert mass_amu == pytest.approx(_STANDARD_WEIGHT[species.split()[0]], rel=1e-2)


@pytest.mark.slow
@defect
def test_adding_then_removing_a_metal_restores_the_original_atmosphere(fresh_sim):
    """After add_metals(['CI']) the He atomic mass is 5.008e-24 g (3.016 amu, from atomic_table.txt)
    instead of 6.646e-24 g, and remove_metals keeps it.  Mdot is then 2.5% higher than before, even
    with the original boundary conditions written back.  (Also observed, not asserted: the spectrum
    has 58 bins instead of 59 afterwards.)"""
    assert fresh_sim.run_wind() == 0
    m0 = fresh_sim.windsoln.Mdot
    masses0 = np.array(fresh_sim.windsoln.atomic_masses, copy=True)
    assert fresh_sim.add_metals(['CI'], Z=2) == 0
    np.testing.assert_allclose(fresh_sim.windsoln.atomic_masses[:2], masses0, rtol=1e-9)
    fresh_sim.remove_metals(['CI'])
    np.testing.assert_allclose(fresh_sim.windsoln.atomic_masses, masses0, rtol=1e-9)
    assert fresh_sim.windsoln.Mdot == pytest.approx(m0, rel=5e-3)
