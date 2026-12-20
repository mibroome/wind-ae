"""Verification: does the stored solution satisfy the equations Wind-AE claims to solve?

These tests check the OUTPUT of the solver against the governing equations (mass,
momentum and energy conservation; Murray-Clay et al. 2009, Eqs. 1-3) by finite
differences on the solution grid. The solver is not run, so they are fast and
deterministic. Because the input is a fixed file, the post-processing is deterministic
too, so thresholds sit only ~1.5-3x above the values observed on the reference planet
(tests/data/reference_planet.csv; quoted in each test).  If you regenerate it, re-check them.
The stale saves/test.csv shipped with the December 2026 version fails the Bernoulli test
(drift 1.9e-2), which is the kind of error this module exists to catch.

Measured sensitivity (each perturbation applied to a copy of the reference solution):
  mass flux      detects a 0.1% velocity or density error
  momentum       median residual detects a 0.5% error in Mp (17x the threshold), 2% in M*, 1% in P
  Bernoulli      coarse: detects only gross (~5%) errors in the gravitational term
"""
import numpy as np
import pytest

from wind_ae.wrapper.wrapper_utils import constants as const

from .helpers import MDOT_GEOMETRY_FACTOR

pytestmark = pytest.mark.physics


def test_mass_flux_is_constant_across_the_grid(windsoln):
    """Eq. 1: d(r^2 rho v)/dr = 0.  Observed relative spread: 3.0e-4 (a 1% velocity error gives 1e-2)."""
    s = windsoln.soln
    flux = s['r'] ** 2 * s['rho'] * s['v']
    spread = (flux.max() - flux.min()) / flux.mean()
    assert spread < 6e-4, f'r^2 rho v varies by {spread:.2e} across the grid'


def test_mdot_is_the_sonic_point_mass_flux_times_geometry_factor(windsoln):
    s = windsoln.soln
    i = windsoln.crit_index
    expected = MDOT_GEOMETRY_FACTOR * 4.0 * np.pi * s['r'][i] ** 2 * s['rho'][i] * s['v'][i]
    assert windsoln.Mdot == pytest.approx(expected, rel=1e-12)


def test_mdot_does_not_depend_on_where_the_flux_is_sampled(windsoln):
    """Consequence of mass conservation: any grid point gives the same Mdot."""
    s = windsoln.soln
    mdot_everywhere = MDOT_GEOMETRY_FACTOR * 4.0 * np.pi * s['r'] ** 2 * s['rho'] * s['v']
    assert windsoln.Mdot == pytest.approx(mdot_everywhere.mean(), rel=5e-4)


def test_heating_corrected_bernoulli_constant_is_conserved(windsoln):
    """Energy equation integrated along the flow.  Observed drift: 9.0e-4 of the energy
    scale, versus 2.6e-2 without the heating correction (bern_isen).  (1.9e-2 for the stale
    saves/test.csv of the December 2026 version, which was not produced by the current physics.)  A coarse check:
    it only reacts to gross errors, the momentum test below is far more sensitive."""
    s = windsoln.soln
    scale = s['sp_kinetic'].abs().max() + s['sp_enthalpy'].abs().max() + s['sp_grav'].abs().max()
    drift = (s['bern'].max() - s['bern'].min()) / scale
    drift_uncorrected = (s['bern_isen'].max() - s['bern_isen'].min()) / scale
    assert drift < 1.3e-3
    # The check must be able to tell a right answer from a wrong one:
    assert drift_uncorrected > 10 * drift, 'heating no longer matters; test lost its power'


def _momentum_residual_fraction(w):
    """|inertia + pressure + gravity + tidal| / (sum of |terms|), point by point.

    Eq. 2 with the tidal potential exactly as implemented in windsoln.add_user_vars.
    """
    s = w.soln
    r, v, rho, P = (s[c].to_numpy() for c in ('r', 'v', 'rho', 'P'))
    a = w.semimajor
    inertia = v * np.gradient(v, r)
    pressure = np.gradient(P, r) / rho
    gravity = const.G * w.Mp / r ** 2
    if w.tidalforce:
        phi_tidal = -const.G * w.Mstar * (1.0 / (a - r) + 0.5 * (a - r) ** 2 / a ** 3)
        tidal = np.gradient(phi_tidal, r)
    else:
        tidal = np.zeros_like(r)
    residual = inertia + pressure + gravity + tidal
    return np.abs(residual) / (np.abs(inertia) + np.abs(pressure) + np.abs(gravity) + np.abs(tidal))


def _molecular_layer_mask(w):
    mix = np.asarray(w.smoothing_erf_mu)   # 1 = molecular, 0 = atomic
    return (mix > 1e-3) & (mix < 1.0 - 1e-3)


def test_momentum_equation_balances_outside_the_molecular_layer(windsoln):
    """Eq. 2 residual.  Observed outside the layer: median 4.2e-5, 95th pct 1.4e-4, max 9.1e-3
    (the previous version of Wind-AE gave 1.7e-3, 6.7e-3, 1.7e-2).
    The median carries the sensitivity (see module docstring); p95 and max are dominated by
    grid noise and only guard against gross failure.

    The thin molecular-to-atomic transition layer (r ~ 1.08-1.09 Rp) is excluded: there
    the residual reaches ~1 because mu is prescribed by an erfc profile (Broome et al. 2025,
    Sec. 5.3: the molecular layer is treated holistically) rather than solved for.
    The first and last three points are excluded because np.gradient is one-sided there.
    """
    frac = _momentum_residual_fraction(windsoln)
    keep = ~_molecular_layer_mask(windsoln)
    keep[:3] = False
    keep[-3:] = False
    frac = frac[keep]
    assert np.median(frac) < 1e-4
    assert np.percentile(frac, 95) < 5e-4
    assert frac.max() < 2e-2


def test_momentum_check_masks_only_a_small_part_of_the_grid(windsoln):
    """Guards the previous test against passing by masking almost everything. Observed: 6.3%
    (2.1% in the previous version, whose base sat lower in the transition)."""
    assert _molecular_layer_mask(windsoln).mean() < 0.10


def test_sonic_point_agrees_with_the_mach_one_crossing(windsoln):
    """The post-processed Mach number (constant gamma) crosses 1 within 3% of the
    solver's critical radius R_sp.  Observed: 1.5%."""
    r = windsoln.soln['r'].to_numpy() / windsoln.Rp
    mach = windsoln.soln['Mach'].to_numpy()
    j = int(np.argmax(mach >= 1.0))
    assert mach[j] >= 1.0 and j > 0, 'flow never becomes supersonic'
    r_cross = np.interp(1.0, mach[j - 1:j + 1], r[j - 1:j + 1])
    assert abs(r_cross - windsoln.R_sp) / windsoln.R_sp < 0.03
    assert np.all(mach[j:] >= 1.0), 'flow falls back below Mach 1 after the sonic point'
    assert mach[0] < 0.1, 'flow should be nearly hydrostatic at the base'


def test_implemented_tidal_term_reduces_to_the_published_expression(windsoln):
    """Murray-Clay et al. 2009 Eq. 2 gives the tidal acceleration 3 G M* r / a^3.
    The implemented potential is exact in r/a; expanding it gives 3 G M* r / a^3 (1 + r/a + ...)."""
    if not windsoln.tidalforce:
        pytest.skip('tidal gravity is switched off in this solution')
    r = windsoln.soln['r'].to_numpy()
    a = windsoln.semimajor
    phi_tidal = windsoln.soln['sp_grav'].to_numpy() + const.G * windsoln.Mp / r
    accel = -np.gradient(phi_tidal, r)
    x = r / a
    idx = np.where(x < 0.02)[0][2:]            # small expansion parameter, skip one-sided edge
    assert len(idx) > 50
    leading = 3.0 * const.G * windsoln.Mstar * r / a ** 3
    np.testing.assert_allclose(accel[idx], (leading * (1.0 + x))[idx], rtol=5e-3)
