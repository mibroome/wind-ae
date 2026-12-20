"""Tests against closed-form results and independent implementations."""
import numpy as np
import pytest
from scipy.optimize import brentq

import wind_ae.McAstro.atoms.atomic_species as McAtom
from wind_ae.wrapper.wrapper_utils import constants as const

from .helpers import solver_l1_fraction

pytestmark = pytest.mark.physics


# ---------------------------------------------------------------- Roche lobe (L1)
def _l1_fraction(q):
    """L1 distance from the planet in units of the separation, via an independent root finder."""
    f = lambda x: q / x ** 2 - 1.0 / (1.0 - x) ** 2 + 1.0 - (1.0 + q) * x
    return brentq(f, 1e-12, 1.0 - 1e-12, xtol=1e-15, rtol=1e-14)


@pytest.fixture
def roche(windsoln):
    """Function q -> L1 fraction using the production Newton solver."""
    return lambda q: solver_l1_fraction(windsoln, q)


def test_roche_lobe_of_equal_masses_is_half_the_separation(roche):
    assert roche(1.0) == pytest.approx(0.5, rel=1e-10)


@pytest.mark.parametrize('q', [1e-6, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 0.9])
def test_roche_lobe_matches_independent_root_finder(roche, q):
    assert roche(q) == pytest.approx(_l1_fraction(q), rel=1e-9)


def test_roche_lobe_tends_to_the_hill_radius_for_small_mass_ratio(roche):
    q = 1e-9
    assert roche(q) == pytest.approx((q / 3.0) ** (1.0 / 3.0), rel=2e-3)


def test_roche_lobe_grows_monotonically_with_mass_ratio(roche):
    x = np.array([roche(q) for q in np.logspace(-8, np.log10(0.95), 25)])
    assert np.all((x > 0) & (x < 1))
    assert np.all(np.diff(x) > 0)


# ---------------------------------------------------------------- cross sections
@pytest.fixture(scope='module')
def HI():
    return McAtom.atomic_species('H I')


def test_hydrogen_threshold_cross_section_is_the_textbook_value(HI):
    """6.3e-18 cm^2 at the Lyman limit.  Observed: 6.35e-18."""
    sigma = HI.cross_section(np.array([13.6]))[0]
    assert sigma == pytest.approx(6.3e-18, rel=0.02)


def test_cross_section_vanishes_below_threshold(HI):
    assert np.all(HI.cross_section(np.array([1.0, 5.0, 10.0, 13.5])) == 0.0)


def test_cross_section_decreases_above_threshold(HI):
    sigma = HI.cross_section(np.logspace(np.log10(13.7), 3.0, 80))
    assert np.all(np.diff(sigma) <= 0.0)


def test_high_energy_cross_section_follows_a_steep_power_law(HI):
    """Between 100 eV and 1 keV sigma falls by ~E^-3.2 (hydrogenic scaling is -3 to -3.5)."""
    s100, s1000 = HI.cross_section(np.array([100.0, 1000.0]))
    assert 2.8 < np.log10(s100 / s1000) < 3.6


# ---------------------------------------------------------------- optical depth
def test_tau_is_invariant_to_the_photon_unit(windsoln):
    cm = const.hc / (30.0 * const.eV)
    reference = windsoln.tau_array(30.0, 'eV')
    np.testing.assert_allclose(windsoln.tau_array(cm, 'cm'), reference, rtol=1e-12)
    np.testing.assert_allclose(windsoln.tau_array(cm * 1e7, 'nm'), reference, rtol=1e-12)


def test_tau_is_zero_below_every_ionization_threshold(windsoln):
    assert np.all(windsoln.tau_array(5.0) == 0.0)


def test_tau_never_increases_outward(windsoln):
    tau = windsoln.tau_array(30.0)
    assert np.all(np.diff(tau) <= 1e-12 * tau.max())


def test_tau_equals_column_density_times_cross_section_summed_over_species(windsoln):
    """Independent re-computation of the sum in tau_array."""
    energy = 25.0
    expected = np.zeros(len(windsoln.soln))
    for sp in windsoln.species_list_spaced:
        sigma = McAtom.atomic_species(sp).cross_section(np.array([energy]))[0]
        expected += windsoln.soln['Ncol_' + sp.replace(' ', '')].to_numpy() * sigma
    np.testing.assert_allclose(windsoln.tau_array(energy), expected, rtol=1e-10)


def test_vectorized_tau_matches_scalar_calls(windsoln):
    energies = np.array([20.0, 30.0, 60.0, 120.0])
    tau = windsoln.tau_array(energies)
    assert tau.shape == (len(windsoln.soln), len(energies))
    for j, e in enumerate(energies):
        np.testing.assert_allclose(tau[:, j], windsoln.tau_array(e), rtol=1e-12)


@pytest.mark.parametrize('bad', [0.0, -1.0, -20.0])
def test_nonpositive_photon_energy_is_rejected(windsoln, bad):
    with pytest.raises(ValueError, match='positive'):
        windsoln.tau_array(bad)
    with pytest.raises(ValueError, match='positive'):
        windsoln.calc_tau1_radius(bad)


def test_tau1_index_brackets_unit_optical_depth(windsoln):
    tau = windsoln.tau_array(30.0)
    r, idx = windsoln.calc_tau1_radius(30.0)
    assert tau[idx - 1] >= 1.0 > tau[idx]
    assert r == windsoln.soln_norm['r'].iloc[idx]


def test_tau1_surface_moves_inward_as_photon_energy_rises(windsoln):
    radii = [windsoln.calc_tau1_radius(e)[0] for e in (20, 30, 50, 100, 300)]
    assert np.all(np.diff(radii) <= 0.0)


# ---------------------------------------------------------------- mean molecular weight
def test_mean_molecular_weight_stays_within_physical_bounds(windsoln):
    mu = windsoln.soln['mu']
    assert mu.min() > 0.5 * const.mH     # lighter than fully ionized hydrogen is impossible
    assert mu.max() <= windsoln.molec_adjust * const.mH * (1.0 + 1e-9)


def test_mean_molecular_weight_at_the_base_is_the_molecular_value(windsoln):
    assert windsoln.soln['mu'].iloc[0] == pytest.approx(windsoln.molec_adjust * const.mH, rel=1e-6)


def test_metallicity_is_undefined_for_a_pure_h_he_atmosphere(windsoln):
    assert windsoln.current_metallicity() is None
