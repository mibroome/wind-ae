"""Reusable physical-validity checks.

A return code of 0 from run_wind()/ramp_*() only says that the C code did not crash.
Call assert_valid_solution(sim.windsoln) after any operation that is supposed to leave
the simulation converged, so every solver test also verifies that the answer is sensible.
"""
import copy
import importlib.resources as pkg_resources
from pathlib import Path

import numpy as np

PKG_PATH = Path(str(pkg_resources.files('wind_ae')))
# The suite owns its reference solution, so a regenerated package file cannot silently change
# what the tests compare against.  It is saves/test.csv after run_wind() + polish_bcs() with the
# Wind-AE version of December 2026 (it balances energy to 4e-4).  See TESTING_NOTES.md to regenerate.
REFERENCE_PLANET = Path(__file__).parent / 'data' / 'reference_planet.csv'
PACKAGE_TEST_CSV = PKG_PATH / 'saves' / 'test.csv'

# windsoln.calc_massloss multiplies the substellar mass flux by this geometry factor.
# It was 0.33 before the December 2026 version (whose docstring still says 0.33).
MDOT_GEOMETRY_FACTOR = 0.3


def assert_valid_solution(w, mass_flux_rtol=5e-3):
    s = w.soln

    prim = s[['r', 'rho', 'v', 'T']].to_numpy(dtype=float)
    assert np.all(np.isfinite(prim)), 'non-finite values in r, rho, v or T'
    r, rho, v, T = prim.T
    assert np.all(np.diff(r) > 0), 'radial grid must be strictly increasing'
    assert np.all(rho > 0), 'density must be positive'
    assert np.all(T > 0), 'temperature must be positive'
    assert np.all(v >= 0), 'outflow velocity must be non-negative'

    for sp in w.species_list_unspaced:
        Ys = s['Ys_' + sp].to_numpy()
        Ncol = s['Ncol_' + sp].to_numpy()
        assert np.all((Ys >= 0) & (Ys <= 1)), f'{sp}: neutral fraction outside [0, 1]'
        slack = 1e-9 * Ncol.max()
        assert np.all(np.diff(Ncol) <= slack), f'{sp}: column density increases outward'

    flux = r ** 2 * rho * v
    spread = (flux.max() - flux.min()) / flux.mean()
    assert spread < mass_flux_rtol, f'r^2 rho v varies by {spread:.2e}: mass is not conserved'

    # Compare with the grid actually returned by the solver, not with the Rmax boundary
    # condition: after turn_off_tidal_grav() the grid extends well beyond the stored Rmax, and
    # without outward integration (expedite) the grid ends AT the sonic point (equal to ~1e-15).
    assert r[0] / w.Rp < w.R_sp <= (r[-1] / w.Rp) * (1 + 1e-9), 'sonic point must lie inside the computed grid'
    assert np.isfinite(w.Mdot) and w.Mdot > 0, 'mass-loss rate must be finite and positive'

    first_of_element = [w.element_list.index(el) for el in dict.fromkeys(w.element_list)]
    total = float(np.sum(np.asarray(w.HX)[first_of_element]))
    assert abs(total - 1.0) < 1e-5, f'element mass fractions sum to {total}, not 1'


def solver_l1_fraction(w, q):
    """L1 distance from the planet / orbital separation, from the production solver.

    Works on a shallow copy with unit-valued system parameters, so a shared read-only
    wind_solution fixture is never modified.
    """
    c = copy.copy(w)
    c.Mstar, c.Mp, c.semimajor, c.Rp = 1.0, q, 1.0, 1.0
    c.calc_roche_lobe()
    return c.R_roche      # = semimajor * x / Rp = x for unit inputs
