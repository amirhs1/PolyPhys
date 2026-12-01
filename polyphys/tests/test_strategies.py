"""Tests for :mod:`polyphys.tests.strategies`."""
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from polyphys.tests import synthetic
from polyphys.tests.strategies import lineage_names, stored_values


@pytest.mark.parametrize('lineage', [
    pytest.param('segment', id='segment'),
    pytest.param('whole', id='whole'),
    pytest.param('ensemble_long', id='ensemble_long'),
    pytest.param('ensemble', id='ensemble'),
    pytest.param('space', id='space'),
])
@pytest.mark.parametrize('parser_class', [
    pytest.param(synthetic.ChainCyl, id='ChainCyl'),
    pytest.param(synthetic.RingCyl, id='RingCyl'),
    pytest.param(synthetic.RingCylBinders, id='RingCylBinders'),
])
@settings(max_examples=50, deadline=None)
@given(data=st.data())
def test_lineage_names_cylinder_exceeds_every_species_size(parser_class,
                                                           lineage, data):
    """A drawn cylinder name stores a cylinder size above every species'
    size, drawn or default: a property, with no reference value."""
    _, values = data.draw(lineage_names(parser_class, lineage))

    stored = {**parser_class._defaults,
              **stored_values(parser_class, values)}

    assert max(stored.get(species.size, 0.0)
               for species in parser_class._species) < stored['dcyl']
