"""Replacement for the original test_spectrum.py.

What changed and why
  * The original tests asserted only "no exception" / "return code 0".  A spectrum ramp can
    return 0 and still leave the wrong window or the wrong flux in the solution, so every test now
    checks what the ramp is documented to do: the requested energy window, the requested
    normalisation flux, a physically valid solution, and an unchanged flux when asked to keep it.
  * The original reused one module-level simulation, so test_ramp_spectrum started from whatever
    test_load_spectrum left behind.  Every test now gets its own simulation (fresh_sim fixture).
"""
import numpy as np
import pytest

from wind_ae.wrapper.wrapper_utils import constants as const

from .helpers import assert_valid_solution


def _window_in_eV(w):
    """spec_window is stored as wavelengths in cm; return the matching photon energies in eV."""
    wl_cm = np.asarray(w.spec_window, dtype=float)
    return const.hc / wl_cm / const.eV


def test_load_spectrum_builds_a_usable_spectrum_object(fresh_sim):
    fresh_sim.load_spectrum()
    assert fresh_sim.spectrum is not None


@pytest.mark.slow
def test_ramp_spectrum_reaches_requested_window_and_flux(fresh_sim):
    """Narrow the XUV window to 13.6-100 eV, keeping the flux that was already in that band."""
    w0 = fresh_sim.windsoln
    E0 = w0.E_wl / const.eV
    band = (E0 >= 13.6) & (E0 <= 100.0)
    flux_in_band_before = w0.F_wl[band].sum()
    assert flux_in_band_before < w0.Ftot          # the original window is wider than the band

    rc = fresh_sim.ramp_spectrum(Fnorm=0, norm_spec_range=[13.6, 100], goal_spec_range=[13.6, 100])
    assert rc == 0

    w = fresh_sim.windsoln
    # window: both edges within 1% of the request (bin edges are discretised)
    assert np.sort(_window_in_eV(w)) == pytest.approx([13.6, 100.0], rel=1e-2)
    # Fnorm=0 means "keep the flux currently in the normalisation band".  Observed: exact to 1e-5
    # with the December 2026 version (1.2% in the previous one).
    assert w.Ftot == pytest.approx(flux_in_band_before, rel=1e-3)
    assert w.Ftot < w0.Ftot
    assert_valid_solution(w)


@pytest.mark.slow
def test_ramp_spectrum_to_explicit_flux_sets_that_flux(fresh_sim):
    target = 0.5 * fresh_sim.windsoln.Ftot
    rc = fresh_sim.ramp_spectrum(Fnorm=target, norm_spec_range=[13.6, 2000], goal_spec_range=[13.6, 2000])
    assert rc == 0
    assert fresh_sim.windsoln.Ftot == pytest.approx(target, rel=2e-2)
    assert_valid_solution(fresh_sim.windsoln)


@pytest.mark.slow
def test_ramp_to_user_spectrum_keeps_requested_total_flux(fresh_sim):
    F0 = fresh_sim.windsoln.Ftot
    fresh_sim.ramp_to_user_spectrum('hd189733', updated_Ftot=F0, plot=False)
    w = fresh_sim.windsoln
    assert 'hd189733' in str(w.spec_src_file)
    assert w.Ftot == pytest.approx(F0, rel=2e-2)
    assert_valid_solution(w)
