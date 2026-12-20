"""Characterization (regression) tests: pinned numbers for the reference solution.

These fail when the post-processing code changes behaviour.  They are deterministic
functions of tests/data/reference_planet.csv (no solver is run), hence the tight tolerance.
If you regenerate that file, run the snippet at the bottom and update REFERENCE.
"""
import pytest

pytestmark = pytest.mark.regression

REFERENCE = {     # tests/data/reference_planet.csv, Wind-AE December 2026
    'Mdot': 28958497838.6663,        # g/s
    'R_sp': 3.659921770736435,       # Rp
    'crit_index': 1499,
    'n_grid': 2501,
    'R_tau1_20eV': 1.4429629726781008,   # Rp
    'R_tau1_100eV': 1.0908320426365252,  # Rp
    'R_roche': 4.44190252180137,         # Rp
    'R_cori': 6.747178176261472,         # Rp
    'T_max': 8946.980092152042,          # K
    'v_max': 2006279.7082920894,         # cm/s
    'energy_balance': 3.9230351846680355e-4,
}


def test_scalar_diagnostics_match_the_pinned_values(windsoln):
    got = {
        'Mdot': windsoln.Mdot,
        'R_sp': windsoln.R_sp,
        'R_tau1_20eV': windsoln.calc_tau1_radius(20)[0],
        'R_tau1_100eV': windsoln.calc_tau1_radius(100)[0],
        'R_roche': windsoln.R_roche,
        'R_cori': windsoln.R_cori,
        'T_max': windsoln.soln['T'].max(),
        'v_max': windsoln.soln['v'].max(),
        'energy_balance': windsoln.energy_balance(warn=False)[2],
    }
    for key, value in got.items():
        assert value == pytest.approx(REFERENCE[key], rel=1e-9), key


def test_grid_layout_matches_the_pinned_values(windsoln):
    assert len(windsoln.soln) == REFERENCE['n_grid']
    assert windsoln.crit_index == REFERENCE['crit_index']


# To regenerate REFERENCE after replacing tests/data/reference_planet.csv, run in a notebook cell:
#
#   from wind_ae.wrapper.wrapper_utils.windsoln import wind_solution
#   w = wind_solution(file='tests/data/reference_planet.csv', calc_postfacto=True, print_warnings=False)
#   print(w.Mdot, w.R_sp, w.crit_index, len(w.soln), w.calc_tau1_radius(20)[0],
#         w.calc_tau1_radius(100)[0], w.R_roche, w.R_cori, w.soln['T'].max(), w.soln['v'].max(),
#         w.energy_balance(warn=False)[2])
