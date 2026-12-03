"""Tests for :mod:`polyphys.manage.types`.

The expected names of the planes are enumerated by hand: the ordered pairs
of two distinct axes among x, y, and z, of which there are 3 x 2 = 6.
"""
from typing import get_args

from polyphys.manage.types import PlaneT


def test_plane_type_names_every_ordered_pair_of_distinct_axes():
    """PlaneT names the six ordered pairs of distinct Cartesian axes, each
    once, and nothing else."""
    planes = get_args(PlaneT)

    assert sorted(planes) == ['xy', 'xz', 'yx', 'yz', 'zx', 'zy']
