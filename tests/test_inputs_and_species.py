"""Input-file writers and species-name parsing."""
import pytest

import wind_ae.McAstro.atoms.atomic_species as McAtom
from wind_ae.wrapper.wrapper_utils.inputs import input_handler


def test_planet_params_file_round_trips_through_text(tmp_path):
    (tmp_path / 'inputs').mkdir()
    values = {'Mp': 1.33e30, 'Ruv': 1.0e10, 'Mstar': 1.988416e33,
              'semimajor': 7.48e11, 'Ftot': 1095.7129771, 'Lstar': 6.80742e33}
    input_handler(workdir=tmp_path).write_planet_params(*values.values())

    parsed = {}
    for line in (tmp_path / 'inputs' / 'planet_params.inp').read_text().splitlines():
        if line.startswith('#') or ':' not in line:
            continue
        key, rest = line.split(':', 1)
        parsed[key.strip()] = float(rest.split('#')[0])

    assert parsed == pytest.approx(values, rel=1e-11)


@pytest.mark.parametrize('raw, expected', [
    ('h1', 'H I'), ('HI', 'H I'), ('He II', 'He II'), ('heIV', 'He IV'),
    ('fe6', 'Fe VI'), ('Fe 6', 'Fe VI'), ('c3', 'C III'), ('O VIII', 'O VIII'),
])
def test_species_names_are_normalised(raw, expected):
    assert McAtom.formatting_species_list([raw]) == [expected]


@pytest.mark.parametrize('name', ['H I', 'Fe VI', 'O VIII'])
def test_species_name_normalisation_is_idempotent(name):
    once = McAtom.formatting_species_list([name])
    assert McAtom.formatting_species_list(once) == once


def test_species_name_without_ionisation_stage_raises_index_error():
    """inputs.write_physics_params relies on this exception to print its friendly message."""
    with pytest.raises(IndexError):
        McAtom.formatting_species_list(['H'])
