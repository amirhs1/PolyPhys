"""Tests for :mod:`polyphys.analyze.sumrule`.

Every expected value is hand arithmetic on the written ``-mean`` columns and
the sizes encoded in the filenames: crowder diameter ``ac1.5``
(``ChainCyl``) or ``ac1.5`` (``RingCub``), cylinder radius
``r10.5``, so ``D = 2 * 10.5 - 1 = 20`` and ``D mod a_c = 0.5``. The sum-rule
tests build a small ``analysis`` phase on disk with one ensAvg CSV per state
point. The spec-taking tests take ``phi_bulk_c`` and ``phi_bulk_m`` from the
analytic volume fraction ``2 n a**3 / (3 Z (D - a)**2)`` of ``n`` spheres of
diameter ``a`` in a cylinder of length ``Z = 2 * lz`` and diameter ``D``, or
check a result against ``space_profiles`` called with the spec's fields. Two
tests state properties instead: the ``Phi`` and ``Rho`` forms of
the rule normalize to one curve, and the normalized sum is one wherever the
rule holds. The saved space's provenance record is compared with
``polyphys.__version__``, the version it is defined to hold.

The ``<prop>Sum-norm-err`` tests write one ``ens`` CSV per species, one
column per whole, and take their expected values from hand arithmetic on the
ratio row of the NIST/SEMATECH e-Handbook, section 2.5.5.2, from that row in
its own form computed in the test, from an explicit leave-one-out loop
(Young, arXiv:1210.3781v3, eqs. 39, 40, 42, 47, and 52), or from a property:
zero in the reference bin, and invariance under one constant factor.
"""
import json
import logging
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

import polyphys
from polyphys.analyze.sumrule import (
    PROFILE_NORMALIZERS,
    SUM_NORMALIZERS,
    normalize_r,
    normalize_z,
    space_profiles,
    space_profiles_from_spec,
    sum_rule_profiles,
)
from polyphys.tests.synthetic import ChainCyl, RingCub, RingCubTwoCrowders
from polyphys.manage import organizer
from polyphys.manage.utils import round_to_multiple
from polyphys.spec import ProjectSpec

# A Pandas4Warning marks a deprecated pandas call; fail on it.
pytestmark = pytest.mark.filterwarnings("error::pandas.errors.Pandas4Warning")


@pytest.fixture
def radial_profile():
    """A scaled radial profile of three bins; its first value is 2."""
    return pd.DataFrame({"bin_center": [0.5, 1.5, 2.5],
                         "rPhiCrd-scale": [2.0, 4.0, 1.0]})


@pytest.fixture
def make_profile_space(tmp_path):
    """Factory: write one '<state>-all-<prop>-ensAvg.csv' per state point.

    Takes the property, the bin centers, one '-mean' column per state
    point, the ensemble_long names (default: two ChainCyl points), and
    optionally one '-norm-sem' and one '-norm-err' column per state point.
    Returns the ensAvg directory, ending with '/'.
    """
    cyl_states = [
        "N200r10.5lz25.0ac1.5nc1000dt0.005bdump2000adump5000",
        "N200r10.5lz25.0ac1.5nc2000dt0.005bdump2000adump5000",
    ]

    def _make(prop, bin_center, means, states=cyl_states, group="all",
              norm_sems=None, norm_errs=None):
        ens_avg_dir = tmp_path / "analysis" / f"N200-{group}-ensAvg"
        ens_avg_dir.mkdir(parents=True, exist_ok=True)
        if norm_sems is None:
            norm_sems = [None] * len(means)
        if norm_errs is None:
            norm_errs = [None] * len(means)
        for state, mean, norm_sem, norm_err in zip(states, means, norm_sems,
                                                   norm_errs):
            frame = pd.DataFrame({
                "bin_center": bin_center,
                f"{prop}-mean": mean,
                f"{prop}-var": np.full(len(mean), 0.1),
                f"{prop}-sem": np.full(len(mean), 0.05),
            })
            if norm_sem is not None:
                frame[f"{prop}-norm-sem"] = norm_sem
            if norm_err is not None:
                frame[f"{prop}-norm-err"] = norm_err
            frame.to_csv(ens_avg_dir / f"{state}-{group}-{prop}-ensAvg.csv",
                         index=False)
        return str(ens_avg_dir) + "/"

    return _make


@pytest.fixture
def cyl_sizes():
    """The species-to-size map of a ChainCyl study."""
    return {"Mon": "dmon", "Crd": "dcrowd"}


@pytest.mark.parametrize(
    "normalizer, expected",
    [
        pytest.param("first", [1.0, 2.0, 0.5], id="first"),
        pytest.param("max", [0.5, 1.0, 0.25], id="max"),
        pytest.param("last", [2.0, 4.0, 1.0], id="last"),
        pytest.param(8.0, [0.25, 0.5, 0.125], id="number"),
    ],
)
def test_normalize_r_divides_by_the_chosen_reference(radial_profile,
                                                     normalizer, expected):
    """'first', 'max', 'last', or a number is the divisor of '-scale'."""
    out = normalize_r("rPhiCrd", radial_profile, normalizer)
    # Exact: ratios of small floats
    np.testing.assert_allclose(out["rPhiCrd-norm"], expected, rtol=1e-15)


def test_normalize_r_calls_a_function_with_the_frame(radial_profile):
    """A callable normalizer receives the whole frame and sets the value."""
    out = normalize_r("rPhiCrd", radial_profile,
                      lambda df: df["rPhiCrd-scale"].iloc[:2].mean())
    assert out["rPhiCrd-normalizer"].tolist() == [3.0, 3.0, 3.0]
    np.testing.assert_allclose(out["rPhiCrd-norm"], [2 / 3, 4 / 3, 1 / 3],
                               rtol=1e-15)


@pytest.mark.parametrize(
    "normalizer, message",
    [
        pytest.param("mean", "'mean' is an invalid option", id="string"),
        pytest.param([1.0], "must be 'first', 'last', 'max'", id="list"),
    ],
)
def test_normalize_r_rejects_an_unknown_normalizer(radial_profile,
                                                   normalizer, message):
    """A normalizer that is no literal, number, or callable raises."""
    with pytest.raises(ValueError, match=message):
        normalize_r("rPhiCrd", radial_profile, normalizer)


def test_normalize_r_zero_reference_warns_and_zeroes():
    """A zero reference value warns and sets every '-norm' to zero."""
    profile = pd.DataFrame({"rPhiCrd-scale": [0.0, 1.0, 2.0]})
    with pytest.warns(UserWarning, match="normalizer of 'rPhiCrd' is zero"):
        out = normalize_r("rPhiCrd", profile, "first")
    assert out["rPhiCrd-norm"].tolist() == [0.0, 0.0, 0.0]


def test_normalize_leaves_the_input_unchanged(radial_profile):
    """normalize_r and normalize_z return new frames and add no column."""
    before = radial_profile.copy()
    normalize_r("rPhiCrd", radial_profile)
    normalize_z("rPhiCrd", radial_profile, fold=False)
    pd.testing.assert_frame_equal(radial_profile, before)


def test_normalize_z_folds_an_even_count_onto_abs_z():
    """Mirror bins of an even count average into ceil(n/2) rows at |z|."""
    profile = pd.DataFrame({"bin_center": [-1.5, -0.5, 0.5, 1.5],
                            "zRhoMon-scale": [1.0, 3.0, 3.0, 1.0]})
    out = normalize_z("zRhoMon", profile)
    assert out["bin_center"].tolist() == [0.5, 1.5]
    np.testing.assert_allclose(out["zRhoMon-norm"], [1.0, 1 / 3], rtol=1e-15)


def test_normalize_z_keeps_the_center_bin_of_an_odd_count():
    """The center bin of an odd count is kept as it is, first in |z| order."""
    profile = pd.DataFrame({"bin_center": [-1.0, 0.0, 1.0],
                            "zRhoMon-scale": [2.0, 4.0, 2.0]})
    out = normalize_z("zRhoMon", profile)
    assert out["bin_center"].tolist() == [0.0, 1.0]
    np.testing.assert_allclose(out["zRhoMon-norm"], [1.0, 0.5], rtol=1e-15)


def test_normalize_z_averages_mirror_bins_of_an_asymmetric_profile():
    """Folding averages bin i with bin n-1-i: [1, 2, 3, 4] gives [2.5, 2.5]."""
    profile = pd.DataFrame({"bin_center": [-1.5, -0.5, 0.5, 1.5],
                            "zRhoMon-scale": [1.0, 2.0, 3.0, 4.0]})
    out = normalize_z("zRhoMon", profile)
    # (2 + 3) / 2 and (1 + 4) / 2, each over the maximum 4
    np.testing.assert_allclose(out["zRhoMon-norm"], [2.5 / 4, 2.5 / 4],
                               rtol=1e-15)


def test_normalize_z_without_fold_keeps_every_row():
    """fold=False normalizes by the maximum and keeps all n rows."""
    profile = pd.DataFrame({"bin_center": [-1.5, -0.5, 0.5, 1.5],
                            "zRhoMon-scale": [1.0, 2.0, 3.0, 4.0]})
    out = normalize_z("zRhoMon", profile, fold=False)
    assert len(out) == 4
    np.testing.assert_allclose(out["zRhoMon-norm"], [0.25, 0.5, 0.75, 1.0],
                               rtol=1e-15)


def test_normalize_z_folds_var_and_sem_like_any_column():
    """Folding averages '-var' and '-sem' linearly, as documented."""
    profile = pd.DataFrame({"bin_center": [-1.5, -0.5, 0.5, 1.5],
                            "zRhoMon-scale": [1.0, 1.0, 1.0, 1.0],
                            "zRhoMon-var": [1.0, 1.0, 1.0, 1.0],
                            "zRhoMon-sem": [0.2, 0.4, 0.6, 0.8]})
    out = normalize_z("zRhoMon", profile)
    assert out["zRhoMon-var"].tolist() == [1.0, 1.0]
    np.testing.assert_allclose(out["zRhoMon-sem"], [0.5, 0.5], rtol=1e-15)


@pytest.mark.parametrize(
    "centers",
    [
        pytest.param([-2.0, -1.0, 0.5, 1.5], id="shifted-half"),
        pytest.param([-1.0, 0.1, 1.0], id="off-center-middle"),
        pytest.param([1.5, 0.5, -0.5, -1.5], id="decreasing"),
    ],
)
def test_normalize_z_fold_rejects_bins_not_symmetric_about_zero(centers):
    """Folding pairs bin i with bin n-1-i, which is its mirror only when
    the centers increase and are symmetric about z = 0."""
    profile = pd.DataFrame({"bin_center": centers,
                            "zRhoMon-scale": np.ones(len(centers))})
    with pytest.raises(ValueError, match="symmetric about z = 0"):
        normalize_z("zRhoMon", profile)


def test_normalize_z_fold_accepts_round_off_asymmetry():
    """Centers that miss their mirror by float64 round-off still fold."""
    profile = pd.DataFrame({"bin_center": [-1.5, -0.5, 0.5 + 1e-15, 1.5],
                            "zRhoMon-scale": [1.0, 3.0, 3.0, 1.0]})
    out = normalize_z("zRhoMon", profile)
    assert len(out) == 2


@pytest.mark.parametrize(
    "centers,curve,expected",
    [
        pytest.param([-1.5, -0.5, 0.5, 1.5], [0.1, 0.2, 0.3, 0.4],
                     [0.5, 0.5], id="even"),
        pytest.param([-1.0, 0.0, 1.0], [0.25, 0.5, 0.25], [0.5, 0.5],
                     id="odd"),
    ],
)
def test_normalize_z_folds_the_normalized_curve_onto_abs_z(
    centers, curve, expected
):
    """Folding sums mirror bins of ``-scale-normalized_curve``, so the
    folded curve is the distribution of |z| and still sums to 1:
    P(|z|) = P(z) + P(-z) for z != 0 (analytic)."""
    profile = pd.DataFrame({"bin_center": centers,
                            "zRhoMon-scale": np.ones(len(centers)),
                            "zRhoMon-scale-normalized_curve": curve})
    out = normalize_z("zRhoMon", profile)
    # float64 round-off of one addition:
    np.testing.assert_allclose(out["zRhoMon-scale-normalized_curve"],
                               expected, rtol=1e-15)


def test_normalize_z_fold_needs_bin_center():
    """Folding a frame without 'bin_center' raises ValueError."""
    with pytest.raises(ValueError, match="needs a 'bin_center' column"):
        normalize_z("zRhoMon", pd.DataFrame({"zRhoMon-scale": [1.0, 2.0]}))


def test_default_normalizer_tables_follow_the_research_rule():
    """Profiles use 'first' for cylinder r and 'max' otherwise; sums 'last'."""
    assert PROFILE_NORMALIZERS == {("cylindrical", "r"): "first",
                                   ("cylindrical", "z"): "max",
                                   ("cubic", "r"): "max"}
    assert SUM_NORMALIZERS == {("cylindrical", "r"): "first",
                               ("cylindrical", "z"): "last",
                               ("cubic", "r"): "last"}


def test_space_profiles_scales_phi_by_the_species_size(make_profile_space,
                                                       cyl_sizes):
    """A 'Phi' profile is divided by the species diameter from the name."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    assert space["rPhiCrd-scaler"].tolist() == [1.5, 1.5, 1.5]
    assert space["rPhiCrd-sumrule_constant"].tolist() == [1.5, 1.5, 1.5]
    np.testing.assert_allclose(space["rPhiCrd-scale"],
                               [0.2 / 1.5, 0.3 / 1.5, 0.1 / 1.5], rtol=1e-15)


def test_space_profiles_scales_rho_by_the_size_squared(make_profile_space,
                                                       cyl_sizes):
    """A 'Rho' profile is multiplied by the species diameter squared."""
    database = make_profile_space("rRhoCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(database, "Rho", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    assert space["rRhoCrd-scaler"].tolist() == [2.25, 2.25, 2.25]
    np.testing.assert_allclose(space["rRhoCrd-scale"],
                               [0.2 * 2.25, 0.3 * 2.25, 0.1 * 2.25],
                               rtol=1e-15)


def test_space_profiles_phi_and_rho_normalize_to_the_same_curve(
    make_profile_space, cyl_sizes
):
    """With rho = 6 phi / (pi a^3), 'Phi' and 'Rho' give one '-norm' curve.

    Property: phi / a and rho a^2 differ by the constant pi / 6, which the
    normalization cancels.
    """
    phi = np.array([0.2, 0.3, 0.1])
    rho = 6 * phi / (np.pi * 1.5 ** 3)
    make_profile_space("rPhiCrd", [0.5, 1.5, 2.5], [phi])
    database = make_profile_space("rRhoCrd", [0.5, 1.5, 2.5], [rho])
    by_phi = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                            "all", cyl_sizes)
    by_rho = space_profiles(database, "Rho", "r", "Crd", ChainCyl, "N*", [],
                            "all", cyl_sizes)
    # float64 round-off of a few multiplications
    np.testing.assert_allclose(by_rho["rRhoCrd-norm"], by_phi["rPhiCrd-norm"],
                               rtol=1e-12)


def test_space_profiles_cylinder_r_normalizes_by_the_axis_value(
    make_profile_space, cyl_sizes
):
    """In a cylinder, an r profile is divided by its r = 0 bin by default."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    np.testing.assert_allclose(space["rPhiCrd-normalizer"], [0.2 / 1.5] * 3,
                               rtol=1e-15)
    np.testing.assert_allclose(space["rPhiCrd-norm"], [1.0, 1.5, 0.5],
                               rtol=1e-15)


def test_space_profiles_cube_r_normalizes_by_the_maximum(make_profile_space):
    """In a cube, an r profile is divided by its maximum and not recentered."""
    state = "al5.0nl5ml125.0ns400ac1.5nc100l100.0dt0.005bdump2000adump5000"
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]], states=[state])
    space = space_profiles(database, "Phi", "r", "Crd", RingCub,
                           "al*", [], "all",
                           {"Mon": "dmon_small", "Crd": "dcrowd",
                            "Foci": "dmon_large"})
    np.testing.assert_allclose(space["rPhiCrd-norm"], [2 / 3, 1.0, 1 / 3],
                               rtol=1e-15)
    np.testing.assert_allclose(space["bin_center-dcrowd"],
                               [1 / 1.5, 3 / 1.5, 5 / 1.5], rtol=1e-15)
    assert not [c for c in space.columns if "recentered" in c]


def test_space_profiles_z_folds_and_normalizes_by_the_maximum(
    make_profile_space, cyl_sizes
):
    """A z profile is folded about z = 0, divided by its maximum, and not
    recentered."""
    database = make_profile_space("zPhiCrd", [-1.5, -0.5, 0.5, 1.5],
                                  [[0.1, 0.3, 0.3, 0.1]])
    space = space_profiles(database, "Phi", "z", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    assert space["bin_center"].tolist() == [0.5, 1.5]
    np.testing.assert_allclose(space["zPhiCrd-norm"], [1.0, 1 / 3], rtol=1e-15)
    np.testing.assert_allclose(space["bin_center-dcrowd"], [1 / 1.5, 3 / 1.5],
                               rtol=1e-15)
    assert not [c for c in space.columns if "recentered" in c]


def test_space_profiles_recenters_cylinder_r_on_the_wall(make_profile_space,
                                                         cyl_sizes):
    """For r in a cylinder, 2b/a_c - (D mod a_c)/a_c and the normalized
    b - (D mod a_c) are added, with D = 20 and a_c = 1.5 from the name."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    # D mod a_c = 20 mod 1.5 = 0.5, so the shift is 1/3 crowder radii
    np.testing.assert_allclose(space["bin_center-dcrowd"],
                               [1 / 1.5, 3 / 1.5, 5 / 1.5], rtol=1e-15)
    np.testing.assert_allclose(space["bin_center-dcrowd-recentered"],
                               [1 / 1.5 - 1 / 3, 3 / 1.5 - 1 / 3,
                                5 / 1.5 - 1 / 3], rtol=1e-14)
    np.testing.assert_allclose(space["bin_center-recentered-norm"],
                               [0.0, 0.5, 1.0], rtol=1e-15, atol=1e-15)


def test_space_profiles_adds_one_column_set_per_crowder(make_profile_space):
    """Two crowders give 'bin_center-<size>' for each, in a cube."""
    state = ("al5.0nl5ns400ac1.0ab2.0nc100nb50l100.0dt0.005"
             "bdump2000adump5000")
    database = make_profile_space("rPhiCrdOne", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]], states=[state])
    space = space_profiles(
        database, "Phi", "r", "CrdOne", RingCubTwoCrowders,
        "al*", [], "all",
        {"Dna": "dmon_small", "CrdOne": "dcrowd_one", "CrdTwo": "dcrowd_two",
         "Foci": "dmon_large"},
        crowders=("CrdOne", "CrdTwo"),
    )
    np.testing.assert_allclose(space["bin_center-dcrowd_one"],
                               [1.0, 3.0, 5.0], rtol=1e-15)
    np.testing.assert_allclose(space["bin_center-dcrowd_two"],
                               [0.5, 1.5, 2.5], rtol=1e-15)


def test_space_profiles_two_crowders_in_a_cylinder_recenter_each(
    make_profile_space
):
    """Two crowder labels of one size in a cylinder give equal recentered
    columns, each suffixed by its size attribute.

    Property: the research code's bidisperse copy raised KeyError here.
    """
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(
        database, "Phi", "r", "Crd", ChainCyl, "N*", [], "all",
        {"Mon": "dmon", "Crd": "dcrowd", "Big": "dmon"},
        crowders=("Crd", "Big"),
    )
    assert "bin_center-recentered-norm-dcrowd" in space.columns
    assert "bin_center-recentered-norm-dmon" in space.columns
    # a_c = 1: 2b - (20 mod 1) = 2b
    np.testing.assert_allclose(space["bin_center-dmon-recentered"],
                               [1.0, 3.0, 5.0], rtol=1e-15)


def test_space_profiles_concatenates_files_in_name_order(make_profile_space,
                                                         cyl_sizes):
    """Every matching file contributes its rows, sorted by name, with its
    ensemble_long name as a column."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1], [0.4, 0.2, 0.2]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    assert len(space) == 6
    assert space["ensemble_long"].str.extract(r"nc(\d+)")[0].tolist() == (
        ["1000"] * 3 + ["2000"] * 3)
    np.testing.assert_allclose(space["rPhiCrd-norm"],
                               [1.0, 1.5, 0.5, 1.0, 0.5, 0.5], rtol=1e-15)


def test_space_profiles_adds_attributes_and_rounded_phi_c(make_profile_space,
                                                          cyl_sizes):
    """physical_attrs, phi_bulk_c, and phi_bulk_c_round come from the name."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*",
                           ["nmon", "dcyl"], "all", cyl_sizes, divisor=0.05,
                           round_to=2)
    info = ChainCyl(
        "N200r10.5lz25.0ac1.5nc1000dt0.005bdump2000adump5000",
        "ensemble_long", "all")
    assert space["nmon"].tolist() == [200] * 3
    assert space["dcyl"].tolist() == [20.0] * 3
    assert space["phi_bulk_c"].tolist() == [info.phi_bulk_c] * 3
    assert space["phi_bulk_c_round"].tolist() == [
        round_to_multiple(info.phi_bulk_c, 0.05, 2)] * 3


def test_space_profiles_two_argument_normalizer_sees_the_parser(
    make_profile_space, cyl_sizes
):
    """A callable normalizer receives the frame and the file's parser."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes,
                           normalizer=lambda df, info: info.dcrowd)
    assert space["rPhiCrd-normalizer"].tolist() == [1.5, 1.5, 1.5]


def test_space_profiles_records_and_logs_an_override(make_profile_space,
                                                     cyl_sizes, caplog):
    """An explicit normalizer is used, recorded, and logged with the
    default it replaces."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    caplog.set_level(logging.INFO, logger="polyphys.analyze.sumrule")
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes, normalizer="max")
    np.testing.assert_allclose(space["rPhiCrd-normalizer"], [0.3 / 1.5] * 3,
                               rtol=1e-15)
    assert [r.getMessage() for r in caplog.records] == [
        "Normalizing rPhiCrd profiles with 'max' instead of the cylindrical"
        " r default 'first'."]


def test_space_profiles_saves_with_the_direction_in_the_name(
    make_profile_space, cyl_sizes, tmp_path
):
    """is_save writes '<space>-<group>-<dir><quantity><species>-normalized\
Rescaled-space.csv' in the analysis phase's space directory."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes, is_save=True)
    saved = pd.read_csv(tmp_path / "analysis" / "N200-all-space" /
                        "N200-all-rPhiCrd-normalizedRescaled-space.csv")
    pd.testing.assert_frame_equal(saved, space)


def test_space_profiles_saves_the_space_provenance_record(
    make_profile_space, cyl_sizes, tmp_path
):
    """is_save also records the running version in the space directory."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])

    space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [], "all",
                   cyl_sizes, is_save=True)

    record = (tmp_path / "analysis" / "N200-all-space"
              / "N200-all-space-provenance.json")
    assert json.loads(record.read_text(encoding="utf-8")) == {
        "polyphys_version": polyphys.__version__}


@pytest.mark.parametrize(
    "kwargs, error, message",
    [
        pytest.param({"quantity": "Psi"}, ValueError,
                     "'Psi' is an invalid option", id="quantity"),
        pytest.param({"species": "Hns"}, KeyError,
                     "Species 'Hns' is not in 'species_sizes'", id="species"),
        pytest.param({"crowders": ("Crd", "Hns")}, KeyError,
                     r"Crowders \['Hns'\] are not in", id="crowder"),
        pytest.param({"parser": RingCub, "direction": "z"},
                     ValueError, "No density profile along 'z' in a cubic",
                     id="cubic-z"),
        pytest.param({"hierarchy": "M*"}, ValueError,
                     "No 'M\\*-all-rPhiCrd-ensAvg.csv' file", id="no-file"),
    ],
)
def test_space_profiles_rejects_bad_arguments(make_profile_space, cyl_sizes,
                                              kwargs, error, message):
    """An unknown quantity, species, crowder, (geometry, direction) pair, or
    an empty match raises before any frame is built."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    args = dict(input_database=database, quantity="Phi", direction="r",
                species="Crd", parser=ChainCyl, hierarchy="N*",
                physical_attrs=[], group="all", species_sizes=cyl_sizes)
    args.update(kwargs)
    with pytest.raises(error, match=message):
        space_profiles(**args)


@pytest.mark.parametrize(
    "means",
    [
        pytest.param([0.2, 0.3, 0.5], id="sums-to-one"),
        pytest.param([0.2, 0.3, 0.5 + 1e-7], id="within-tolerance"),
    ],
)
def test_space_profiles_warns_on_a_profile_that_sums_to_one(
    make_profile_space, cyl_sizes, means
):
    """A '-mean' column summing to one within 1e-6 warns, naming the file,
    and the file is processed regardless."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5], [means])
    with pytest.warns(UserWarning, match="rPhiCrd-ensAvg.csv' sums to one"):
        space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*",
                               [], "all", cyl_sizes)
    assert len(space) == 3


@pytest.mark.parametrize(
    "means",
    [
        pytest.param([0.2, 0.3, 0.1], id="raw"),
        pytest.param([0.2, 0.3, 0.5 + 1e-5], id="outside-tolerance"),
    ],
)
def test_space_profiles_does_not_warn_on_a_raw_profile(make_profile_space,
                                                       cyl_sizes, means):
    """A '-mean' column that does not sum to one within 1e-6 raises no
    warning."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5], [means])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                       "all", cyl_sizes)


def test_space_profiles_carries_norm_sem_through(make_profile_space,
                                                 cyl_sizes):
    """A file's '-norm-sem' column passes through unchanged under the
    default normalizer."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]],
                                  norm_sems=[[0.0, 0.1, 0.2]])
    space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    assert space["rPhiCrd-norm-sem"].tolist() == [0.0, 0.1, 0.2]


def test_space_profiles_folds_norm_sem_along_z(make_profile_space, cyl_sizes):
    """Along z, '-norm-sem' is averaged with its mirror bin like every
    other numeric column."""
    database = make_profile_space("zPhiCrd", [-1.5, -0.5, 0.5, 1.5],
                                  [[0.1, 0.3, 0.3, 0.1]],
                                  norm_sems=[[0.2, 0.4, 0.6, 0.8]])
    space = space_profiles(database, "Phi", "z", "Crd", ChainCyl, "N*", [],
                           "all", cyl_sizes)
    # Exact: (0.4 + 0.6) / 2 and (0.2 + 0.8) / 2 in float64
    np.testing.assert_allclose(space["zPhiCrd-norm-sem"], [0.5, 0.5],
                               rtol=1e-15)


def test_space_profiles_drops_norm_sem_under_an_explicit_normalizer(
    make_profile_space, cyl_sizes
):
    """An explicit normalizer drops a file's '-norm-sem', with a warning
    that names the file and both normalizers."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]],
                                  norm_sems=[[0.0, 0.1, 0.2]])
    with pytest.warns(UserWarning,
                      match=r"Dropping 'rPhiCrd-norm-sem' of '.*rPhiCrd-"
                            r"ensAvg.csv'.*'first', not under 'max'"):
        space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*",
                               [], "all", cyl_sizes, normalizer="max")
    assert "rPhiCrd-norm-sem" not in space.columns


@pytest.mark.parametrize("direction, bin_center, mean, norm_err, expected", [
    pytest.param("r", [0.5, 1.5, 2.5], [0.2, 0.3, 0.1], [0.0, 0.1, 0.2],
                 [0.0, 0.1, 0.2], id="r"),
    # The pipeline writes a folded error into both mirror rows, so the
    # fold's average of the two returns it unchanged.
    pytest.param("z", [-1.5, -0.5, 0.5, 1.5], [0.1, 0.3, 0.3, 0.1],
                 [0.4, 0.2, 0.2, 0.4], [0.2, 0.4], id="z"),
])
def test_space_profiles_carries_norm_err_through(make_profile_space,
                                                 cyl_sizes, direction,
                                                 bin_center, mean, norm_err,
                                                 expected):
    """A file's '-norm-err' column passes through unchanged under the
    default normalizer, along z as well."""
    database = make_profile_space(f"{direction}PhiCrd", bin_center, [mean],
                                  norm_errs=[norm_err])

    space = space_profiles(database, "Phi", direction, "Crd", ChainCyl,
                           "N*", [], "all", cyl_sizes)

    # Exact: the mean of two equal float64 values is that value
    np.testing.assert_allclose(space[f"{direction}PhiCrd-norm-err"],
                               expected, rtol=0, atol=0)


def test_space_profiles_drops_norm_err_under_an_explicit_normalizer(
    make_profile_space, cyl_sizes
):
    """An explicit normalizer drops a file's '-norm-err', with a warning
    that names the file and both normalizers."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]],
                                  norm_errs=[[0.0, 0.1, 0.2]])

    with pytest.warns(UserWarning,
                      match=r"Dropping 'rPhiCrd-norm-err' of '.*rPhiCrd-"
                            r"ensAvg.csv'.*'first', not under 'max'"):
        space = space_profiles(database, "Phi", "r", "Crd", ChainCyl, "N*",
                               [], "all", cyl_sizes, normalizer="max")

    assert "rPhiCrd-norm-err" not in space.columns


@pytest.fixture
def make_cyl_spec():
    """Factory: a ChainCyl ProjectSpec; keyword arguments override fields."""
    def _make(**overrides):
        fields = {
            "parser": ChainCyl, "group": "bug", "divisor": 0.025,
            "crowder_attr": "phi_bulk_c", "physical_attrs": ("nmon", "dcyl"),
            "species_sizes": {"Mon": "dmon", "Crd": "dcrowd"},
            "tseries_properties": ("gyrTMon",),
        }
        return ProjectSpec(**{**fields, **overrides})

    return _make


@pytest.mark.parametrize(
    "kwargs",
    [
        pytest.param({}, id="defaults"),
        pytest.param({"normalizer": "last", "round_to": 2}, id="overrides"),
    ],
)
def test_space_profiles_from_spec_matches_space_profiles_with_spec_fields(
        make_profile_space, make_cyl_spec, kwargs):
    """The spec-taking table equals space_profiles called with the spec's
    fields one by one."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1], [0.4, 0.2, 0.2]])
    spec = make_cyl_spec(divisor=0.05)
    expected = space_profiles(
        database, "Phi", "r", "Crd", spec.parser, spec.hierarchy,
        list(spec.physical_attrs), "all", spec.species_sizes,
        divisor=spec.divisor, crowder_attr=spec.crowder_attr, **kwargs)
    space = space_profiles_from_spec(database, spec, "Phi", "r", "Crd",
                                     **kwargs)
    pd.testing.assert_frame_equal(space, expected)


@pytest.mark.parametrize(
    "divisor, rounded",
    [
        pytest.param(0.001, 0.329, id="step-0.001"),
        pytest.param(0.025, 0.325, id="step-0.025"),
    ],
)
def test_space_profiles_from_spec_rounds_with_the_spec_divisor(
        make_profile_space, make_cyl_spec, divisor, rounded):
    """phi_bulk_c_round rounds phi_bulk_c to a multiple of the spec's
    divisor."""
    # n = 1000 crowders of a = 2 in D = 20, Z = 50: phi_c = 16000 / 48600
    # = 0.32922, which rounds to 0.329 on a grid of 0.001 and to 0.325 on a
    # grid of 0.025.
    database = make_profile_space(
        "rPhiCrd", [0.5, 1.5, 2.5], [[0.2, 0.3, 0.1]],
        states=["N200r10.5lz25.0ac2.0nc1000dt0.005bdump2000"
                "adump5000"])
    space = space_profiles_from_spec(database, make_cyl_spec(divisor=divisor),
                                     "Phi", "r", "Crd")
    assert space["phi_bulk_c_round"].tolist() == [rounded] * 3


def test_space_profiles_from_spec_rounds_the_spec_crowder_attr(
        make_profile_space, make_cyl_spec):
    """The spec's crowder_attr names the attribute that is added and
    rounded."""
    # N = 200 monomers of a = 1 in D = 20, Z = 50: phi_m = 400 / 54150
    # = 0.0073869, which rounds to 0.007 on a grid of 0.001.
    database = make_profile_space(
        "rPhiCrd", [0.5, 1.5, 2.5], [[0.2, 0.3, 0.1]],
        states=["N200r10.5lz25.0ac2.0nc1000dt0.005bdump2000"
                "adump5000"])
    spec = make_cyl_spec(divisor=0.001, crowder_attr="phi_bulk_m")
    space = space_profiles_from_spec(database, spec, "Phi", "r", "Crd")
    # rel: float64 round-off of the parser's arithmetic is far below the
    # five significant figures of the analytic value.
    assert space["phi_bulk_m"].tolist() == pytest.approx([400 / 54150] * 3,
                                                         rel=1e-12)
    assert space["phi_bulk_c_round"].tolist() == [0.007] * 3


@pytest.mark.parametrize(
    "written, kwargs",
    [
        pytest.param("all", {}, id="default-all"),
        pytest.param("bug", {"group": "bug"}, id="override-bug"),
    ],
)
def test_space_profiles_from_spec_reads_the_group_profiles(
        make_profile_space, make_cyl_spec, written, kwargs):
    """The profiles come from the 'all' group, not spec.group, unless group
    names another."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]], group=written)
    space = space_profiles_from_spec(database, make_cyl_spec(), "Phi", "r",
                                     "Crd", **kwargs)
    # Phi / a_c with a_c = 1.5; rtol: float64 round-off of one division.
    np.testing.assert_allclose(space["rPhiCrd-scale"],
                               np.array([0.2, 0.3, 0.1]) / 1.5, rtol=1e-15)


def test_space_profiles_from_spec_saves_from_a_path(make_profile_space,
                                                    make_cyl_spec, tmp_path):
    """A path-like database with save=True writes the table that
    space_profiles names."""
    database = make_profile_space("rPhiCrd", [0.5, 1.5, 2.5],
                                  [[0.2, 0.3, 0.1]])
    space = space_profiles_from_spec(Path(database), make_cyl_spec(), "Phi",
                                     "r", "Crd", save=True)
    saved = pd.read_csv(tmp_path / "analysis" / "N200-all-space" /
                        "N200-all-rPhiCrd-normalizedRescaled-space.csv")
    pd.testing.assert_frame_equal(saved, space)


@pytest.fixture
def species_profiles():
    """Factory: the scaled profiles of two species over two state points.

    Takes the monomer and crowder '-scale' values of each state point
    (three bins each), optionally their '-norm-sem' values, and returns
    the mapping sum_rule_profiles takes.
    """

    def _make(mon, crd, bin_center=(0.5, 1.5, 2.5), mon_sem=None,
              crd_sem=None):
        keys = {"ensemble_long": ["s1"] * 3 + ["s2"] * 3,
                "bin_center": list(bin_center) * 2}
        profiles = {
            "Mon": pd.DataFrame({**keys, "rPhiMon-scale": np.ravel(mon)}),
            "Crd": pd.DataFrame({**keys, "rPhiCrd-scale": np.ravel(crd)}),
        }
        if mon_sem is not None:
            profiles["Mon"]["rPhiMon-norm-sem"] = np.ravel(mon_sem)
        if crd_sem is not None:
            profiles["Crd"]["rPhiCrd-norm-sem"] = np.ravel(crd_sem)
        return profiles

    return _make


@pytest.mark.filterwarnings(
    "ignore:The 'rPhiSum-norm-sem' column:DeprecationWarning")
def test_sum_rule_profiles_adds_norm_sem_in_quadrature(species_profiles):
    """'<prop>Sum-norm-sem' is the square root of the sum of the species'
    squared '-norm-sem', bin by bin."""
    profiles = species_profiles(
        mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
        crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]],
        mon_sem=[[0.3, 0.0, 0.06], [0.0, 0.3, 0.0]],
        crd_sem=[[0.4, 0.0, 0.08], [0.0, 0.4, 0.0]],
    )
    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r")
    # 3-4-5 triangles: sqrt(0.09 + 0.16) and sqrt(0.0036 + 0.0064);
    # float64 round-off of the squares
    np.testing.assert_allclose(total["rPhiSum-norm-sem"],
                               [0.5, 0.0, 0.1, 0.0, 0.5, 0.0], rtol=1e-12,
                               atol=1e-15)


def test_sum_rule_profiles_leaves_the_error_out_when_a_species_lacks_it(
    species_profiles
):
    """Without '-norm-sem' on every species, the sum has no error column."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]],
                                mon_sem=[[0.3, 0.0, 0.0], [0.0, 0.3, 0.0]])
    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r")
    assert "rPhiSum-norm-sem" not in total.columns


def test_sum_rule_profiles_sums_species_per_bin(species_profiles):
    """'<prop>Sum-scale' is the per-bin sum of every species' '-scale'."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])
    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r")
    np.testing.assert_allclose(total["rPhiSum-scale"],
                               [1.0, 1.0, 1.0, 1.0, 1.0, 2.0], rtol=1e-15)
    assert total["ensemble_long"].tolist() == ["s1"] * 3 + ["s2"] * 3


def test_sum_rule_profiles_far_field_is_the_crowder_term(species_profiles):
    """With 'last', the normalizer is the crowder far-field term where the
    monomer term vanishes: Jeon et al. (2016), eqn (7)."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])
    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r")
    assert total["rPhiSum-normalizer"].tolist() == [1.0] * 3 + [2.0] * 3
    np.testing.assert_allclose(total["rPhiSum-norm"],
                               [1.0, 1.0, 1.0, 0.5, 0.5, 1.0], rtol=1e-15)


def test_sum_rule_profiles_norm_is_one_where_the_rule_holds(species_profiles):
    """Property: when phi_m/a + phi_c/a_c is constant in every state point,
    '<prop>Sum-norm' is identically one whatever the constant."""
    profiles = species_profiles(mon=[[0.7, 0.2, 0.1], [1.5, 0.5, 0.0]],
                                crd=[[0.3, 0.8, 0.9], [0.5, 1.5, 2.0]])
    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r")
    assert total["rPhiSum-normalizer"].tolist() == [1.0] * 3 + [2.0] * 3
    np.testing.assert_allclose(total["rPhiSum-norm"], np.ones(6), rtol=1e-15)


def test_sum_rule_profiles_without_by_treats_the_input_as_one(
    species_profiles
):
    """An empty 'by' normalizes the whole input by one reference value."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])
    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r", by=())
    assert total["rPhiSum-normalizer"].tolist() == [2.0] * 6


def test_sum_rule_profiles_records_and_logs_an_override(species_profiles,
                                                        caplog):
    """An explicit normalizer is used and logged with the default."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])
    caplog.set_level(logging.INFO, logger="polyphys.analyze.sumrule")
    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                              normalizer=4.0)
    assert total["rPhiSum-normalizer"].tolist() == [4.0] * 6
    assert [r.getMessage() for r in caplog.records] == [
        "Normalizing the rPhi sum with 4.0 instead of the cubic r default "
        "'last'."]


def test_sum_rule_profiles_rejects_a_missing_state_point_key(
        species_profiles):
    """A row with no 'ensemble_long' raises instead of being dropped from
    the normalized sum."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])
    for frame in profiles.values():
        frame.loc[1, "ensemble_long"] = np.nan

    with pytest.raises(ValueError, match=re.escape(
            "1 row has no value in the 'by' columns ['ensemble_long']")):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r")


def test_sum_rule_profiles_keeps_the_input_row_order(species_profiles):
    """State points whose rows are not contiguous come back in the input
    order, each normalized by its own reference: the result is invariant
    to how the rows are grouped."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])
    order = [0, 3, 1, 4, 2, 5]
    shuffled = {label: frame.iloc[order].reset_index(drop=True)
                for label, frame in profiles.items()}
    expected = sum_rule_profiles(profiles, "rPhi", "cubic", "r")

    total = sum_rule_profiles(shuffled, "rPhi", "cubic", "r")

    pd.testing.assert_frame_equal(
        total, expected.iloc[order].reset_index(drop=True))


def test_sum_rule_profiles_rejects_mismatched_bins(species_profiles):
    """Species whose 'bin_center' differ in any row raise ValueError."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])
    profiles["Crd"]["bin_center"] += 0.5
    with pytest.raises(ValueError, match="'Crd' profiles do not match"):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r")


@pytest.mark.parametrize(
    "profiles, geometry, direction, message",
    [
        pytest.param({}, "cubic", "r", "'profiles' is empty", id="empty"),
        pytest.param({"Mon": pd.DataFrame()}, "cubic", "z",
                     "No density profile along 'z' in a cubic", id="cubic-z"),
    ],
)
def test_sum_rule_profiles_rejects_bad_arguments(profiles, geometry,
                                                 direction, message):
    """No profiles, or a (geometry, direction) pair without a default,
    raises ValueError."""
    with pytest.raises(ValueError, match=message):
        sum_rule_profiles(profiles, "rPhi", geometry, direction)


# Generated profiles


def _profiles_of_a_constant_sum(
    prop: str, total: float, weights: np.ndarray
) -> dict[str, pd.DataFrame]:
    """Split `total` over the species in every bin, in the proportions of
    the columns of `weights`, shape ``(n_species, n_bins)``: scaled profiles
    whose sum over species is `total` everywhere, where the sum rule holds
    (Jeon et al., 2016, eqns 5 and 7)."""
    shares = total * weights / weights.sum(axis=0)
    keys = {"ensemble_long": ["s1"] * weights.shape[1],
            "bin_center": np.arange(weights.shape[1]) + 0.5}
    return {f"Sp{i}": pd.DataFrame({**keys, f"{prop}Sp{i}-scale": share})
            for i, share in enumerate(shares)}


@pytest.mark.parametrize("geometry, direction, prop", [
    pytest.param("cylindrical", "r", "rPhi", id="cylinder-r"),
    pytest.param("cylindrical", "z", "zPhi", id="cylinder-z"),
    pytest.param("cubic", "r", "rRho", id="cube-r"),
])
@settings(max_examples=50, deadline=None)
@given(
    total=st.floats(min_value=0.01, max_value=10.0),
    weights=arrays(np.float64,
                   st.tuples(st.integers(min_value=1, max_value=4),
                             st.integers(min_value=2, max_value=30)),
                   elements=st.floats(min_value=0.01, max_value=1.0)),
)
def test_sum_rule_profiles_are_one_where_a_generated_rule_holds(
        geometry, direction, prop, total, weights):
    """Species profiles that add up to one constant in every bin give a
    normalized sum of one in every bin: the sum rule's own statement, with
    no reference value."""
    profiles = _profiles_of_a_constant_sum(prop, total, weights)

    summed = sum_rule_profiles(profiles, prop, geometry, direction)

    # float64 round-off of a sum of at most four shares and one division.
    np.testing.assert_allclose(summed[f"{prop}Sum-norm"], 1.0, rtol=1e-12)


# The error of the normalized sum, from the wholes


@pytest.fixture
def make_sum_inputs(tmp_path):
    """Factory: the species' profiles and the ``ens`` files behind them.

    Takes the property (such as 'rPhi'), the bin centers, and the raw
    wholes as ``{state: {species: [whole 1, whole 2, ...]}}``, each whole
    one value per bin; optionally the ``-scaler`` of a species, or of a
    (state, species) pair, which wins (default 1.0), and ``fold=True`` to
    fold the profiles about z = 0 as space_profiles does. Writes
    '<state>-all-<prop><species>.csv' with the columns 'w1', 'w2', ... and
    'bin_center', and returns the mapping
    sum_rule_profiles takes, whose '-scale' is the mean over the wholes
    divided by the scaler for 'Phi' and times it for 'Rho', and the
    ``ens`` directory.
    """

    def _make(prop, centers, wholes, scalers=None, fold=False):
        ens_dir = tmp_path / "ens"
        ens_dir.mkdir(exist_ok=True)
        scalers = scalers or {}
        frames = {}
        for state, species in wholes.items():
            for label, values in species.items():
                full = f"{prop}{label}"
                columns = {f"w{k + 1}": whole
                           for k, whole in enumerate(values)}
                pd.DataFrame({**columns, "bin_center": centers}).to_csv(
                    ens_dir / f"{state}-all-{full}.csv", index=False)
                scaler = scalers.get((state, label),
                                     scalers.get(label, 1.0))
                mean = np.mean(values, axis=0)
                frame = pd.DataFrame({
                    "ensemble_long": state,
                    "bin_center": centers,
                    f"{full}-scale": (mean / scaler if prop.endswith("Phi")
                                      else mean * scaler),
                    f"{full}-scaler": scaler,
                })
                if fold:
                    frame = normalize_z(full, frame)
                frames.setdefault(label, []).append(frame)
        profiles = {label: pd.concat(parts, ignore_index=True)
                    for label, parts in frames.items()}
        return profiles, ens_dir

    return _make


@pytest.fixture
def two_wholes():
    """Two wholes of two species over two bins, whose species sums are
    [1, 1] and [3, 1] when the crowders are divided by 2."""
    return {"s1": {"Mon": [[0.5, 0.5], [2.0, 0.5]],
                   "Crd": [[1.0, 1.0], [2.0, 1.0]]}}


@pytest.fixture
def three_wholes():
    """Three wholes of two species over three bins; the species sums are
    [5, 5, 6], [5.5, 5, 7], and [5, 5.5, 4.5], largest on average in the
    last bin."""
    return {"s1": {"Mon": [[4.0, 2.0, 1.0], [5.0, 3.0, 1.0],
                           [3.0, 2.5, 0.5]],
                   "Crd": [[1.0, 3.0, 5.0], [0.5, 2.0, 6.0],
                           [2.0, 3.0, 4.0]]}}


@pytest.mark.parametrize("prop, crowders, scaler", [
    pytest.param("rPhi", [[1.0, 1.0], [2.0, 1.0]], 2.0, id="phi-over-a"),
    pytest.param("rRho", [[0.125, 0.125], [0.25, 0.125]], 4.0,
                 id="rho-times-a2"),
])
def test_sum_norm_err_of_two_wholes_matches_hand_arithmetic(
        make_sum_inputs, prop, crowders, scaler):
    """The delta error of the normalized sum is that of the wholes' scaled
    species sums: [1, 1] and [3, 1] over their first bin give [0, 0.25]."""
    wholes = {"s1": {"Mon": [[0.5, 0.5], [2.0, 0.5]], "Crd": crowders}}
    profiles, ens_dir = make_sum_inputs(prop, [0.5, 1.5], wholes,
                                        scalers={"Crd": scaler})

    total = sum_rule_profiles(profiles, prop, "cylindrical", "r",
                              ens_database=ens_dir)

    # NIST 2.5.5.2: R = 0.5, residuals 1 - 0.5 * 1 and 1 - 0.5 * 3, so
    # sqrt(0.5 / 2) / 2 = 0.25; float64 round-off of exact binary values.
    np.testing.assert_allclose(total[f"{prop}Sum-norm-err"], [0.0, 0.25],
                               rtol=1e-12, atol=1e-15)


def test_sum_norm_err_jackknife_of_two_wholes_matches_hand_arithmetic(
        make_sum_inputs, two_wholes):
    """The jackknife error of sums [1, 1] and [3, 1] over their first bin
    is [0, 1/3]: the ratios without each whole are 1/3 and 1."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes,
                                        scalers={"Crd": 2.0})

    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r",
                              ens_database=ens_dir, norm_error="jackknife")

    # sqrt((1 / 2) * 2 * (1 / 3)**2) = 1 / 3; float64 round-off.
    np.testing.assert_allclose(total["rPhiSum-norm-err"], [0.0, 1.0 / 3.0],
                               rtol=1e-12, atol=1e-15)


def test_sum_norm_err_keeps_the_covariance_of_the_species(make_sum_inputs):
    """Where a monomer excess is a crowder deficit, each whole's sum is the
    same and the error of the normalized sum is zero, although each species
    varies between the wholes."""
    wholes = {"s1": {"Mon": [[0.25, 0.25], [0.75, 0.25]],
                     "Crd": [[0.75, 0.25], [0.25, 0.25]]}}
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], wholes)

    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                              ens_database=ens_dir)

    # Both wholes sum to [1, 0.5] exactly, so every residual is zero.
    np.testing.assert_array_equal(total["rPhiSum-norm-err"], [0.0, 0.0])


def test_sum_norm_err_follows_each_state_point(make_sum_inputs, two_wholes):
    """Each state point takes its error from its own ensemble files and
    its own scaler, in the row order of the profiles."""
    wholes = {**two_wholes,
              "s2": {"Mon": [[0.25, 0.25], [0.75, 0.25]],
                     "Crd": [[3.0, 1.0], [1.0, 1.0]]}}
    profiles, ens_dir = make_sum_inputs(
        "rPhi", [0.5, 1.5], wholes,
        scalers={("s1", "Crd"): 2.0, ("s2", "Crd"): 4.0})

    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r",
                              ens_database=ens_dir)

    # s1 as in the two-whole case; with its crowders over 4, the sums of
    # s2 are [1, 0.5] in both wholes. float64 round-off of exact binary values.
    np.testing.assert_allclose(total["rPhiSum-norm-err"],
                               [0.0, 0.25, 0.0, 0.0], rtol=1e-12, atol=1e-15)


def test_sum_norm_err_delta_matches_the_nist_ratio_row(make_sum_inputs,
                                                       three_wholes):
    """The delta error equals the NIST/SEMATECH 2.5.5.2 ratio row in its
    own form, (1/sqrt N)(X/Z) sqrt(s_x^2/X^2 + s_z^2/Z^2 - 2 s_xz/(X Z)),
    on the wholes' species sums."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5, 2.5],
                                        three_wholes)
    sums = np.array([[5.0, 5.0, 6.0], [5.5, 5.0, 7.0], [5.0, 5.5, 4.5]])
    x_mean, z_mean = sums.mean(axis=0), sums[:, 2].mean()
    x_var, z_var = sums.var(axis=0, ddof=1), sums[:, 2].var(ddof=1)
    covariance = np.array([np.cov(sums[:, b], sums[:, 2])[0, 1]
                           for b in range(3)])
    expected = (x_mean / z_mean) / np.sqrt(3) * np.sqrt(np.clip(
        x_var / x_mean ** 2 + z_var / z_mean ** 2
        - 2 * covariance / (x_mean * z_mean), 0.0, None))

    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                              ens_database=ens_dir)

    # Two orders of the same sums; the atol covers the reference bin,
    # where the NIST form cancels to round-off under its square root.
    np.testing.assert_allclose(total["rPhiSum-norm-err"], expected,
                               rtol=1e-10, atol=1e-7)


def test_sum_norm_err_jackknife_matches_a_leave_one_out_loop(
        make_sum_inputs, three_wholes):
    """The jackknife error equals an explicit loop that leaves each whole
    out, takes the ratio of the remaining means, and scales the spread by
    (n - 1) / n."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5, 2.5],
                                        three_wholes)
    sums = np.array([[5.0, 5.0, 6.0], [5.5, 5.0, 7.0], [5.0, 5.5, 4.5]])
    ratios = []
    for k in range(3):
        rest = np.delete(sums, k, axis=0).mean(axis=0)
        ratios.append(rest / rest[2])
    ratios = np.array(ratios)
    expected = np.sqrt(2 / 3 * np.sum((ratios - ratios.mean(axis=0)) ** 2,
                                      axis=0))

    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                              ens_database=ens_dir, norm_error="jackknife")

    # Two orders of the same sums: float64 round-off.
    np.testing.assert_allclose(total["rPhiSum-norm-err"], expected,
                               rtol=1e-10, atol=1e-15)


@pytest.mark.parametrize("norm_error", ["delta", "jackknife"])
@pytest.mark.parametrize("normalizer, index", [
    pytest.param("first", 0, id="first"),
    pytest.param("last", 2, id="last"),
    pytest.param("max", 2, id="max"),
])
def test_sum_norm_err_is_zero_in_the_reference_bin(
        make_sum_inputs, three_wholes, normalizer, index, norm_error):
    """The normalized sum is one in its reference bin in every whole, so
    its error there is exactly zero and positive elsewhere."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5, 2.5],
                                        three_wholes)

    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                              normalizer=normalizer, ens_database=ens_dir,
                              norm_error=norm_error)

    errors = total["rPhiSum-norm-err"].to_numpy()
    assert errors[index] == 0.0
    assert np.all(np.delete(errors, index) > 0.0)


@pytest.mark.parametrize("norm_error", ["delta", "jackknife"])
def test_sum_norm_err_is_unchanged_by_a_constant_factor(
        make_sum_inputs, three_wholes, norm_error):
    """Multiplying every whole of every species by one constant leaves the
    error of the normalized sum unchanged."""
    scaled = {"s1": {label: (3.0 * np.array(values)).tolist()
                     for label, values in three_wholes["s1"].items()}}
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5, 2.5],
                                        three_wholes)
    expected = sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                                 ens_database=ens_dir,
                                 norm_error=norm_error)["rPhiSum-norm-err"]
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5, 2.5], scaled)

    total = sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                              ens_database=ens_dir, norm_error=norm_error)

    # The factor cancels in every ratio up to float64 round-off.
    np.testing.assert_allclose(total["rPhiSum-norm-err"], expected,
                               rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize("centers, mon, expected", [
    pytest.param([-1.5, -0.5, 0.5, 1.5],
                 [[2.0, 1.0, 1.0, 4.0], [4.0, 1.0, 1.0, 2.0]], [0.0, 0.0],
                 id="opposite-ends"),
    pytest.param([-1.5, -0.5, 0.5, 1.5],
                 [[1.0, 1.0, 1.0, 1.0], [3.0, 1.0, 1.0, 5.0]], [0.24, 0.0],
                 id="even"),
    pytest.param([-1.0, 0.0, 1.0],
                 [[1.0, 2.0, 1.0], [3.0, 2.0, 5.0]], [0.48, 0.0],
                 id="odd-center"),
])
def test_sum_norm_err_folds_each_whole_and_its_reference(
        make_sum_inputs, centers, mon, expected):
    """Along z each whole's sum is folded before the error and the
    reference is the folded far-field bin: wholes whose ends rise and fall
    oppositely fold to one curve with no error, and an odd center bin stays
    on its own."""
    profiles, ens_dir = make_sum_inputs("zPhi", centers, {"s1": {"Mon": mon}},
                                        fold=True)

    total = sum_rule_profiles(profiles, "zPhi", "cylindrical", "z",
                              ens_database=ens_dir)

    # NIST 2.5.5.2 on the folded wholes. 'even': [1, 1] and [1, 4] over
    # their last bin, R = 0.4, residuals 0.6 and -0.6, so
    # sqrt(0.72 / 2) / 2.5 = 0.24. 'odd-center': [2, 1] and [2, 4],
    # R = 0.8, residuals 1.2 and -1.2, so 0.48. float64 round-off.
    np.testing.assert_allclose(total["zPhiSum-norm-err"], expected,
                               rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize("norm_error", ["delta", "jackknife"])
def test_sum_norm_err_under_a_number_is_the_scaled_standard_error(
        make_sum_inputs, two_wholes, norm_error):
    """A number normalizer has no error, so both estimators give the
    standard error of the mean of the wholes' sums divided by it."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes,
                                        scalers={"Crd": 2.0})

    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r",
                              normalizer=2.0, ens_database=ens_dir,
                              norm_error=norm_error)

    # The sums [1, 3] have the standard error 1 and [1, 1] have 0, over
    # 2; float64 round-off.
    np.testing.assert_allclose(total["rPhiSum-norm-err"], [0.5, 0.0],
                               rtol=1e-12, atol=1e-15)


def test_sum_norm_err_under_a_function_matches_a_leave_one_out_loop(
        make_sum_inputs, three_wholes):
    """Under a function normalizer the jackknife calls the function on the
    sum's mean without each whole: here the mean of the last two bins."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5, 2.5],
                                        three_wholes)
    sums = np.array([[5.0, 5.0, 6.0], [5.5, 5.0, 7.0], [5.0, 5.5, 4.5]])
    ratios = []
    for k in range(3):
        rest = np.delete(sums, k, axis=0).mean(axis=0)
        ratios.append(rest / rest[1:].mean())
    ratios = np.array(ratios)
    expected = np.sqrt(2 / 3 * np.sum((ratios - ratios.mean(axis=0)) ** 2,
                                      axis=0))

    total = sum_rule_profiles(
        profiles, "rPhi", "cubic", "r", ens_database=ens_dir,
        normalizer=lambda frame: frame["rPhiSum-scale"].iloc[1:].mean(),
        norm_error="jackknife")

    # Two orders of the same sums: float64 round-off.
    np.testing.assert_allclose(total["rPhiSum-norm-err"], expected,
                               rtol=1e-10, atol=1e-15)


def test_sum_norm_err_is_unchanged_by_a_function_that_edits_its_frame(
        make_sum_inputs, three_wholes):
    """A function normalizer that converts ``bin_center`` in place gives the
    error of the same function working on a copy."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5, 2.5],
                                        three_wholes)

    def in_place(frame):
        # Converted once, the last two bins pass the cut; converted twice,
        # all three do.
        frame["bin_center"] *= 2.0
        return frame.loc[frame["bin_center"] > 1.5, "rPhiSum-scale"].mean()

    def norm_err(normalizer):
        return sum_rule_profiles(
            profiles, "rPhi", "cubic", "r", ens_database=ens_dir,
            normalizer=normalizer, norm_error="jackknife",
        )["rPhiSum-norm-err"]

    edited = norm_err(in_place)
    expected = norm_err(lambda frame: in_place(frame.copy()))

    # The same operations on the same values: float64 round-off.
    np.testing.assert_allclose(edited, expected, rtol=1e-12)


def test_sum_norm_err_under_a_function_rejects_the_delta_method(
        make_sum_inputs, two_wholes):
    """The delta method has no gradient of a function normalizer, so it
    raises ValueError naming the jackknife."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes)

    with pytest.raises(ValueError, match="norm_error='jackknife'"):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                          normalizer=lambda frame: 1.0,
                          ens_database=ens_dir)


@pytest.mark.parametrize("normalizer, norm_error", [
    pytest.param("first", "delta", id="delta"),
    pytest.param("first", "jackknife", id="jackknife"),
    pytest.param(lambda frame: 1.0, "jackknife", id="function"),
])
def test_sum_norm_err_of_one_whole_is_nan(make_sum_inputs, normalizer,
                                          norm_error):
    """One whole has no spread, so the error is NaN in every bin."""
    wholes = {"s1": {"Mon": [[0.5, 0.5]], "Crd": [[1.0, 1.0]]}}
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], wholes)

    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r",
                              normalizer=normalizer, ens_database=ens_dir,
                              norm_error=norm_error)

    assert total["rPhiSum-norm-err"].isna().all()


@pytest.mark.filterwarnings("ignore:The normalizer of 'rPhiSum' is zero")
@pytest.mark.parametrize("mon, normalizer, norm_error, message", [
    pytest.param([[0.0, 1.0], [0.0, 3.0]], "first", "delta",
                 "the reference value of ensemble 's1' is zero",
                 id="zero-mean"),
    pytest.param([[0.0, 1.0], [2.0, 3.0]], "first", "jackknife",
                 "a leave-one-out reference value of ensemble 's1' is zero",
                 id="zero-without-one-whole"),
    pytest.param([[0.0, 1.0], [2.0, 3.0]],
                 lambda frame: frame["rPhiSum-scale"].iloc[0], "jackknife",
                 "a leave-one-out reference value of ensemble 's1' is zero",
                 id="zero-function-value"),
    # The function is 1.0 - 1.0 = 0 on the mean, but 0.5 and -0.5 without
    # each whole, so only a check of the mean finds the zero.
    pytest.param([[0.5, 0.25], [1.5, 0.25]],
                 lambda frame: frame["rPhiSum-scale"].iloc[0] - 1.0,
                 "jackknife",
                 "the reference value of ensemble 's1' is zero",
                 id="zero-function-of-the-mean"),
])
def test_sum_norm_err_is_nan_and_warns_on_a_zero_reference(
        make_sum_inputs, mon, normalizer, norm_error, message):
    """A zero reference mean, or for the jackknife a zero reference without
    one whole, gives NaN in every bin and a UserWarning naming the
    ensemble."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5],
                                        {"s1": {"Mon": mon}})

    with pytest.warns(UserWarning, match=message):
        total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r",
                                  normalizer=normalizer,
                                  ens_database=ens_dir,
                                  norm_error=norm_error)

    assert total["rPhiSum-norm-err"].isna().all()


def test_sum_norm_err_needs_the_ens_database(make_sum_inputs, two_wholes):
    """Without 'ens_database' nothing is read and the result has no
    '<prop>Sum-norm-err' column."""
    profiles, _ = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes)

    total = sum_rule_profiles(profiles, "rPhi", "cylindrical", "r")

    assert "rPhiSum-norm-err" not in total.columns


def test_sum_rule_profiles_rejects_an_unknown_norm_error(species_profiles):
    """An estimator other than 'delta' and 'jackknife' raises ValueError."""
    profiles = species_profiles(mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
                                crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]])

    with pytest.raises(ValueError, match="'bootstrap' is an invalid option"):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                          norm_error="bootstrap")


def test_sum_norm_err_rejects_a_prop_without_a_quantity(make_sum_inputs,
                                                        two_wholes):
    """A 'prop' that names neither 'Phi' nor 'Rho' cannot scale the
    wholes and raises ValueError."""
    profiles, ens_dir = make_sum_inputs("rHist", [0.5, 1.5], two_wholes)

    with pytest.raises(ValueError, match="ends in 'Phi' or 'Rho'"):
        sum_rule_profiles(profiles, "rHist", "cubic", "r",
                          ens_database=ens_dir)


@pytest.mark.parametrize("column", ["ensemble_long", "rPhiCrd-scaler"])
def test_sum_norm_err_needs_the_columns_of_space_profiles(
        make_sum_inputs, two_wholes, column):
    """Profiles without the ensemble's name or a species' scaler raise
    ValueError naming the column."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes)
    profiles["Crd"] = profiles["Crd"].drop(columns=column)

    with pytest.raises(ValueError, match=column):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r", by=(),
                          ens_database=ens_dir)


def test_sum_norm_err_needs_one_ensemble_per_state_point(make_sum_inputs,
                                                         two_wholes):
    """A state point of 'by' that spans two ensembles raises ValueError
    naming them."""
    wholes = {**two_wholes, "s2": two_wholes["s1"]}
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], wholes)

    with pytest.raises(ValueError, match=r"group \['s1', 's2'\]"):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r", by=(),
                          ens_database=ens_dir)


def test_sum_norm_err_names_a_missing_ensemble_file(make_sum_inputs,
                                                    two_wholes):
    """A species without its ensemble file raises FileNotFoundError naming
    the file."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes)
    (ens_dir / "s1-all-rPhiCrd.csv").unlink()

    with pytest.raises(FileNotFoundError, match="s1-all-rPhiCrd.csv"):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                          ens_database=ens_dir)


@pytest.mark.parametrize("columns, message", [
    pytest.param({"w1": [1.0, 1.0], "w2": [2.0, 1.0]},
                 "has no 'bin_center' column", id="no-bin-center"),
    pytest.param({"w1": [1.0, 1.0], "w3": [2.0, 1.0],
                  "bin_center": [0.5, 1.5]},
                 "does not hold the wholes", id="other-wholes"),
    pytest.param({"w1": [1.0, 1.0], "w2": [2.0, 1.0],
                  "bin_center": [0.5, 2.5]},
                 "does not hold the bin centers", id="other-bins"),
])
def test_sum_norm_err_rejects_species_files_that_disagree(
        make_sum_inputs, two_wholes, columns, message):
    """A species' ensemble file without bin centers, or with other wholes
    or other bin centers than the first species', raises ValueError."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes)
    pd.DataFrame(columns).to_csv(ens_dir / "s1-all-rPhiCrd.csv", index=False)

    with pytest.raises(ValueError, match=message):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                          ens_database=ens_dir)


@pytest.mark.parametrize("centers, message", [
    pytest.param([0.5, 2.5], "as they are or folded", id="other-bins"),
    pytest.param([-1.5, -0.5, 0.5, 2.5], "symmetric about z = 0",
                 id="asymmetric"),
    pytest.param([-2.5, -0.5, 0.5, 2.5], "as they are or folded",
                 id="other-folded-bins"),
])
def test_sum_norm_err_rejects_files_on_other_bins(make_sum_inputs, centers,
                                                  message):
    """Ensemble files whose bin centers match the profiles' neither as
    they are nor folded about z = 0 raise ValueError."""
    profiles, ens_dir = make_sum_inputs(
        "zPhi", [0.5, 1.5], {"s1": {"Mon": [[1.0, 1.0], [3.0, 1.0]]}})
    wholes = np.ones((len(centers), 2))
    pd.DataFrame({"w1": wholes[:, 0], "w2": wholes[:, 1],
                  "bin_center": centers}).to_csv(
        ens_dir / "s1-all-zPhiMon.csv", index=False)

    with pytest.raises(ValueError, match=message):
        sum_rule_profiles(profiles, "zPhi", "cylindrical", "z",
                          ens_database=ens_dir)


def test_sum_norm_err_rejects_files_of_another_reduction(make_sum_inputs,
                                                         two_wholes):
    """Wholes whose mean sum is not the profiles' '<prop>Sum-scale' raise
    ValueError: the files and the profiles do not belong together."""
    profiles, ens_dir = make_sum_inputs("rPhi", [0.5, 1.5], two_wholes)
    profiles["Mon"]["rPhiMon-scale"] += 0.001

    with pytest.raises(ValueError, match="different reductions"):
        sum_rule_profiles(profiles, "rPhi", "cubic", "r",
                          ens_database=ens_dir)


def test_sum_rule_profiles_warns_that_norm_sem_is_deprecated(
        species_profiles):
    """Writing '<prop>Sum-norm-sem' warns once per call with
    DeprecationWarning, naming '<prop>Sum-norm-err' and 2.0.0."""
    profiles = species_profiles(
        mon=[[0.8, 0.4, 0.0], [0.6, 0.2, 0.0]],
        crd=[[0.2, 0.6, 1.0], [0.4, 0.8, 2.0]],
        mon_sem=[[0.3, 0.0, 0.06], [0.0, 0.3, 0.0]],
        crd_sem=[[0.4, 0.0, 0.08], [0.0, 0.4, 0.0]],
    )

    with pytest.warns(DeprecationWarning,
                      match="removed in 2.0.0; use 'rPhiSum-norm-err'"
                      ) as caught:
        sum_rule_profiles(profiles, "rPhi", "cylindrical", "r")

    assert len(caught) == 1


@pytest.mark.parametrize("direction, centers, index", [
    pytest.param("r", [0.0, 1.0, 2.0, 3.0, 4.0], 0, id="r"),
    pytest.param("z", [-2.0, -1.0, 0.0, 1.0, 2.0], 2, id="z-folded"),
])
def test_sum_norm_err_reads_the_ensembles_the_organizer_writes(
        tmp_path, cyl_sizes, direction, centers, index):
    """The files of organizer.ensemble and the table of space_profiles
    line up by name, whole, bin, and scale, so the error of the sum is
    zero in its reference bin and positive elsewhere, with no reference
    value."""
    state = "N200r10.5lz25.0ac1.5nc1000dt0.005bdump2000adump5000"
    rng = np.random.default_rng(296)
    ens_dir = tmp_path / "analysis" / "N200-all-ens"
    ens_avg_dir = tmp_path / "analysis" / "N200-all-ensAvg"
    ens_dir.mkdir(parents=True)
    ens_avg_dir.mkdir()
    edges = np.array(centers + [centers[-1] + 1.0]) - 0.5
    for label in ("Mon", "Crd"):
        prop = f"{direction}Phi{label}"
        wholes = {f"{state}ens{k}": rng.uniform(0.1, 0.4, size=5)
                  for k in (1, 2, 3)}
        ensembles = organizer.ensemble(
            prop, wholes, ChainCyl, "all", "vector",
            whole_edges={name: edges for name in wholes}, save_to=ens_dir)
        organizer.ensemble_avg(prop, ensembles, "all", "dataframe",
                               save_to=ens_avg_dir)
    profiles = {
        label: space_profiles(str(ens_avg_dir) + "/", "Phi", direction,
                              label, ChainCyl, "N*", [], "all", cyl_sizes)
        for label in ("Mon", "Crd")}

    total = sum_rule_profiles(profiles, f"{direction}Phi", "cylindrical",
                              direction, ens_database=ens_dir)

    errors = total[f"{direction}PhiSum-norm-err"].to_numpy()
    assert errors[index] == 0.0
    assert np.all(np.delete(errors, index) > 0.0)
