"""File I/O, workdir isolation and the context manager.

Covers wind_simulation.__enter__/__exit__/cleanup/where, which no previous test executed.
"""
from pathlib import Path

import numpy as np
import pytest

from wind_ae.wrapper.relax_wrapper import wind_simulation as wind_sim

from .helpers import PKG_PATH


def _snapshot(root):
    """{relative path: mtime_ns} for every file in the installed package except caches and the binary."""
    root = Path(root)
    return {str(p.relative_to(root)): p.stat().st_mtime_ns
            for p in root.rglob('*')
            if p.is_file() and '__pycache__' not in p.parts and p.suffix != '.pyc' and 'bin' not in p.relative_to(root).parts}


# ------------------------------------------------------------------ workdir lifecycle
def test_default_workdir_is_private_and_removed_by_cleanup():
    sim = wind_sim()
    wd = Path(sim.workdir)
    try:
        assert all((wd / d).is_dir() for d in ('inputs', 'saves', 'outputs'))
    finally:
        sim.cleanup()
    assert not wd.exists()
    sim.cleanup()                     # must be safe to call twice


def test_context_manager_removes_the_automatic_workdir():
    with wind_sim() as sim:
        wd = Path(sim.workdir)
        assert wd.is_dir()
    assert not wd.exists()


def test_context_manager_leaves_a_user_supplied_workdir_alone(tmp_path):
    with wind_sim(workdir=tmp_path):
        pass
    assert tmp_path.is_dir()


def test_context_manager_does_not_swallow_exceptions():
    with pytest.raises(RuntimeError, match='boom'):
        with wind_sim():
            raise RuntimeError('boom')


def test_simulations_never_share_a_workdir():
    a, b = wind_sim(), wind_sim()
    try:
        assert a.workdir != b.workdir
    finally:
        a.cleanup()
        b.cleanup()


def test_where_lists_the_workdir_and_its_inputs(fresh_sim, capsys):
    fresh_sim.where()
    out = capsys.readouterr().out
    assert fresh_sim.workdir in out and 'guess.inp' in out


# ------------------------------------------------------------------ no writes into the package
def test_loading_and_saving_never_write_into_the_installed_package(planet_file, tmp_path):
    before = _snapshot(PKG_PATH)
    sim = wind_sim(workdir=tmp_path / 'work')
    sim.load_planet(planet_file, print_atmo=False, print_warnings=False)
    sim.save_planet(str(tmp_path / 'saved.csv'))
    sim.easy_output_file(output_file=str(tmp_path / 'easy.csv'))
    assert _snapshot(PKG_PATH) == before


def test_loading_a_planet_writes_every_solver_input_file(fresh_sim):
    names = {p.name for p in (Path(fresh_sim.workdir) / 'inputs').iterdir()}
    expected = {'planet_params.inp', 'phys_params.inp', 'bcs.inp', 'tech_params.inp', 'guess.inp',
                'add_params.inp', 'rate_coeffs.inp'}
    assert expected <= names, f'missing: {sorted(expected - names)}'


# ------------------------------------------------------------------ save / load / export
def test_save_then_load_reproduces_the_solution(fresh_sim, tmp_path):
    out = tmp_path / 'roundtrip.csv'
    fresh_sim.save_planet(str(out))
    assert out.is_file()

    other = wind_sim(workdir=tmp_path / 'other')
    other.load_planet(str(out), print_atmo=False, print_warnings=False)
    a, b = fresh_sim.windsoln, other.windsoln
    np.testing.assert_allclose(b.soln_norm.to_numpy(), a.soln_norm.to_numpy(), rtol=1e-12)
    assert b.planet_tuple == pytest.approx(a.planet_tuple, rel=1e-12)
    assert b.Mdot == pytest.approx(a.Mdot, rel=1e-12)
    assert list(b.species_list) == list(a.species_list)


def test_save_planet_refuses_to_overwrite_unless_asked(fresh_sim, tmp_path, capsys):
    out = tmp_path / 'existing.csv'
    out.write_text('sentinel')
    fresh_sim.save_planet(str(out))
    assert out.read_text() == 'sentinel'
    assert 'already exists' in capsys.readouterr().out
    fresh_sim.save_planet(str(out), overwrite=True)
    assert out.read_text() != 'sentinel'


def test_easy_output_file_layout_and_values(fresh_sim, tmp_path):
    out = tmp_path / 'easy.csv'
    fresh_sim.easy_output_file(outputs=['v', 'T', 'rho'], output_file=str(out))
    lines = out.read_text().splitlines()
    n_comment = sum(line.startswith('#') for line in lines)
    assert lines[n_comment] == 'r,r/Rp,v,T,rho'

    data = np.genfromtxt(out, delimiter=',', skip_header=n_comment + 1)
    soln, norm = fresh_sim.windsoln.soln, fresh_sim.windsoln.soln_norm
    assert data.shape == (len(soln), 5)
    np.testing.assert_allclose(data[:, 1], norm['r'], atol=5e-4)       # written with %.3f
    for col, name in ((2, 'v'), (3, 'T'), (4, 'rho')):
        np.testing.assert_allclose(data[:, col], soln[name], rtol=1e-5)  # written with %.5e


def test_easy_output_file_refuses_to_overwrite_unless_asked(fresh_sim, tmp_path):
    out = tmp_path / 'easy.csv'
    out.write_text('sentinel')
    fresh_sim.easy_output_file(output_file=str(out))
    assert out.read_text() == 'sentinel'


def test_loading_a_missing_file_raises(tmp_path):
    sim = wind_sim(workdir=tmp_path)
    with pytest.raises(FileNotFoundError):
        sim.load_planet(str(tmp_path / 'does_not_exist.csv'))


# ------------------------------------------------------------------ derived inputs
def test_load_uservars_computes_the_coriolis_radius(fresh_sim, planet_file):
    """The original asserted R_cori is not None, which is true even for NaN (the 'not computed' value)."""
    fresh_sim.load_uservars(planet_file)
    assert np.isfinite(fresh_sim.windsoln.R_cori)
    assert fresh_sim.windsoln.Rmin < fresh_sim.windsoln.R_cori


def test_generate_rate_coeffs_writes_a_consistent_table(fresh_sim, planet_file):
    """Header: '# NSPECIES: n, NPTS: p, NROWS: n*n'; then n*n rows (photoelectron from species j
    ionizing species m) of p finite rate coefficients.  The original checked only the literal string 'NROWS: 4'.
    (Non-negativity is a separate, currently failing, property: see test_known_defects.py.)"""
    fresh_sim.load_uservars(planet_file)
    fresh_sim.generate_rate_coeffs()
    lines = Path(fresh_sim.workdir, 'inputs', 'rate_coeffs.inp').read_text().splitlines()

    header = [ln for ln in lines if ln.startswith('# NSPECIES')]
    assert len(header) == 1
    fields = dict(item.strip().split(': ') for item in header[0].lstrip('# ').split(','))
    nspecies, npts, nrows = int(fields['NSPECIES']), int(fields['NPTS']), int(fields['NROWS'])
    assert nspecies == len(fresh_sim.windsoln.species_list)
    assert nrows == nspecies ** 2

    data = [ln for ln in lines if ln and not ln.startswith('#')]
    assert len(data) == nrows
    table = np.array([[float(x) for x in row.split(',')] for row in data])
    assert table.shape == (nrows, npts)
    assert np.all(np.isfinite(table))
