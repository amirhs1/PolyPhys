"""
==========================================================
:mod:`polyphys.analyze.sumrule`
==========================================================


The :mod:`polyphys.analyze.sumrule` module tests the density sum rule of
Jeon et al. (2016) on the ensemble-averaged density profiles of a space: it
scales each species' profile by its particle size, normalizes it by a
reference value, folds a longitudinal profile about the polymer's center,
and sums the species' scaled profiles state point by state point. The
profiles come from the ``ensAvg`` stage of the artifact lineage that
:mod:`polyphys.manage.organizer` builds; the per-frame densities behind them
are the caller's work.

The profiles must be the raw ensemble averages, in their physical units: a
volume fraction or a number density, not a profile already divided by its
sum, its integral, or its maximum. The sum rule relates the species to each
other through their physical scales, so a species normalized on its own
enters the sum :math:`\\sum_i \\phi_i / a_i` with an arbitrary weight and
``<prop>-scale`` loses its unit and its comparability with the nominal bulk
value. Only the ``<prop>-norm`` columns of such a profile survive, because
dividing by the profile's own ``'first'`` or ``'max'`` value is
scale-invariant. :func:`space_profiles` warns when a profile sums to one,
the signature of a profile normalized by its sum, but cannot detect the
other normalizations from one profile.

The error of ``<prop>-norm`` is ``<prop>-norm-err``, which
:mod:`polyphys.analyze.pipeline` writes into the ``ensAvg`` file from the
wholes, by the delta method or the jackknife over the wholes, under the
default normalizer of :data:`PROFILE_NORMALIZERS`; along :math:`z` it is
the error of the folded curve. :func:`space_profiles` carries it through
under that normalizer and drops it under another. The older
``<prop>-norm-sem``, the SEM across profiles normalized separately for
each whole, is carried and dropped the same way.

The error of the normalized species sum ``<prop>Sum-norm`` is
``<prop>Sum-norm-err``, which :func:`sum_rule_profiles` computes from the
species sum of each whole, read from the ``ens`` files of
:mod:`polyphys.analyze.pipeline`, so that it holds the covariance of the
species within a whole. The older ``<prop>Sum-norm-sem`` adds the species'
``<prop>-norm-sem`` in quadrature, as if the species were independent.

.. deprecated:: 1.1.0
   ``<prop>-norm-sem`` and ``<prop>Sum-norm-sem`` will be removed in
   2.0.0; use ``<prop>-norm-err`` and ``<prop>Sum-norm-err``.

Notation
========

:math:`a_i`
    The particle diameter of species :math:`i`, in the monomer diameter: the
    parser attribute that the study's ``species_sizes`` names for it.
:math:`\\phi_i(x)`, :math:`\\rho_i(x)`
    The local volume fraction (dimensionless) and local number density (per
    cubic monomer diameter) of species :math:`i`, related by
    :math:`\\phi_i = \\pi a_i^3 \\rho_i / 6`.
:math:`r`
    The radial coordinate: the distance from the cylinder axis in a
    cylinder and from the polymer's center of mass in a periodic cube. The
    bins of an ``r`` profile run outward from :math:`r = 0`.
:math:`z`
    The longitudinal coordinate: the axial distance from the polymer's
    center of mass in a cylinder, with bins symmetric about :math:`z = 0`.
*scaled profile*
    One term of the sum rule, the column ``<prop>-scale``:
    :math:`\\phi_i / a_i` for a volume fraction and :math:`a_i^2 \\rho_i` for
    a number density.
*normalizer*
    The reference value a scaled profile, or the species sum, is divided by:
    see :py:obj:`~.NormalizerT`.
:math:`D`, :math:`a_c`
    The cylinder diameter and a crowder diameter; the ratio
    :math:`\\kappa = (D - a_c) / a_c` sets how far the crowder layering on
    the wall reaches inward.

Contents
========

- :func:`normalize_r` and :func:`normalize_z`: normalize one scaled profile,
  folding a longitudinal one about :math:`z = 0`.
- :func:`space_profiles`: scale, normalize, and annotate every
  ensemble-averaged profile of one species across a space.
- :func:`space_profiles_from_spec`: the same, with the study's choices read
  from its :class:`~polyphys.spec.ProjectSpec`.
- :func:`sum_rule_profiles`: sum the species' scaled profiles, normalize
  the sum, and estimate its error from the wholes.
- :data:`PROFILE_NORMALIZERS` and :data:`SUM_NORMALIZERS`: the default
  normalizers by geometry and direction.

Dependencies
============
- `numpy` and `pandas`.
- :mod:`polyphys.manage.organizer`:
  :func:`~polyphys.manage.organizer.make_database`,
  :func:`~polyphys.manage.organizer.create_fullname`, and
  :func:`~polyphys.manage.organizer.write_provenance`.
- :mod:`polyphys.analyze.stats`: the error of a ratio of means.
- :mod:`polyphys.manage.utils` and :mod:`polyphys.manage.types`.
- :class:`polyphys.spec.ProjectSpec`.

References
==========
- C. Jeon, C. Hyeon, Y. Jung, and B.-Y. Ha, "How are molecular crowding and
  the spatial organization of a biopolymer interrelated", Soft Matter 12,
  9786-9796 (2016). https://doi.org/10.1039/c6sm01924b
- J. Kim, C. Jeon, H. Jeong, Y. Jung, and B.-Y. Ha, "A polymer in a crowded
  and confined space: effects of crowder size and poly-dispersity", Soft
  Matter 11, 1877-1888 (2015). https://doi.org/10.1039/c4sm02198c
- A. H. Sadeghi Isfahani, PhD thesis, University of Waterloo (2024),
  Chapter 3.
- NIST/SEMATECH e-Handbook of Statistical Methods, section 2.5.5.2,
  "Formulas for functions of two variables".
  https://www.itl.nist.gov/div898/handbook/mpc/section5/mpc552.htm
- P. Young, "Everything you wanted to know about Data Analysis and
  Fitting but were afraid to ask", arXiv:1210.3781v3 (2014), section
  II B. https://arxiv.org/abs/1210.3781

.. versionadded:: 0.6.0
"""

import logging
import os
import warnings
from glob import glob
from typing import Any, Callable, Literal, Mapping, Sequence, TYPE_CHECKING

import numpy as np
import pandas as pd

from ..manage.organizer import (
    create_fullname, make_database, write_provenance,
)
from ..manage.types import (
    DirectionT,
    EntityT,
    GeometryT,
    GroupT,
    NormalizerT,
    ParserClassT,
    Pathish,
)
from ..manage.utils import invalid_keyword, round_to_multiple, sort_filenames
from ..spec import ProjectSpec
from .stats import _jackknife_error, _ratio_of_means_error

if TYPE_CHECKING:
    # Unused here, but sphinx_autodoc_typehints runs this block to resolve
    # the "ParserBase" forward reference inside ParserClassT.
    from ..manage.parser import ParserBase  # noqa: F401

__all__ = [
    'PROFILE_NORMALIZERS',
    'SUM_NORMALIZERS',
    'normalize_r',
    'normalize_z',
    'space_profiles',
    'space_profiles_from_spec',
    'sum_rule_profiles',
]

logger = logging.getLogger(__name__)

# Relative tolerance, in the largest |z|, for matching a bin center with its
# mirror when :func:`normalize_z` folds: bin centers built from a symmetric
# range carry float64 round-off of a few 1e-16 relative, and the smallest
# intended asymmetry is a fraction of a bin, far above 1e-9 of the range,
# as for ``_BIN_COUNT_RTOL`` in :mod:`polyphys.analyze.measurer`.
_FOLD_RTOL = 1e-9

# Relative tolerance, in the largest |<prop>Sum-scale| of a state point, for
# matching the mean of its wholes' sums with the sum of the ensemble means:
# the two differ by float64 round-off of the order of the additions, some
# 1e-16 relative, while wholes of another reduction differ in their leading
# digits.
_MEAN_RTOL = 1e-9


# The normalizer each density profile takes by default, keyed by (geometry,
# direction). In a cylinder, r runs from the axis to the wall, whose crowder
# layering makes the maximum the wrong reference, so the axis value is used;
# along z and in a periodic cube the maximum is the far-field value of a
# crowder profile and the center value of a monomer profile.
PROFILE_NORMALIZERS: dict[tuple[GeometryT, DirectionT], NormalizerT] = {
    ('cylindrical', 'r'): 'first',
    ('cylindrical', 'z'): 'max',
    ('cubic', 'r'): 'max',
}
"""The default normalizer of a density profile, by (geometry, direction):
``'first'`` for ``r`` in a cylinder, ``'max'`` otherwise.

.. versionadded:: 0.6.0
"""

# The normalizer the species sum takes by default: its own value at the
# axis in a cylinder, and its far-field value along z and in a cube, where
# only crowders remain.
SUM_NORMALIZERS: dict[tuple[GeometryT, DirectionT], NormalizerT] = {
    ('cylindrical', 'r'): 'first',
    ('cylindrical', 'z'): 'last',
    ('cubic', 'r'): 'last',
}
"""The default normalizer of the species sum, by (geometry, direction):
``'first'`` for ``r`` in a cylinder, ``'last'`` otherwise.

.. versionadded:: 0.6.0
"""


def _normalizer_value(
    prop: str, profile: pd.DataFrame, normalizer: NormalizerT
) -> float:
    """
    Return the value that `normalizer` picks from the ``<prop>-scale``
    column of `profile`: its first or last value, its maximum, the given
    number, or the result of the given function of `profile`.

    Raises
    ------
    ValueError
        If `normalizer` is a string other than ``'first'``, ``'last'``, or
        ``'max'``, or neither a string, a number, nor callable.
    """
    scale = profile[f"{prop}-scale"]
    if isinstance(normalizer, str):
        invalid_keyword(normalizer, ["first", "last", "max"])
        if normalizer == "first":
            return float(scale.iloc[0])
        if normalizer == "last":
            return float(scale.iloc[-1])
        return float(scale.max())
    if isinstance(normalizer, (int, float)) and not isinstance(
        normalizer, bool
    ):
        return float(normalizer)
    if callable(normalizer):
        return float(normalizer(profile))
    raise ValueError(
        f"'normalizer' must be 'first', 'last', 'max', a number, or a "
        f"function of the profile, not {normalizer!r}."
    )


def _with_parser(
    func: Callable[[pd.DataFrame, Any], float], info: Any
) -> Callable[[pd.DataFrame], float]:
    """
    Bind the parser instance `info` as the second argument of `func`, a
    two-argument normalizer of :func:`space_profiles`.
    """
    def normalizer(profile: pd.DataFrame) -> float:
        return func(profile, info)
    return normalizer


def _normalize(
    prop: str, profile: pd.DataFrame, normalizer: NormalizerT
) -> pd.DataFrame:
    """
    Return a copy of `profile` with the ``<prop>-normalizer`` column set to
    the value `normalizer` picks and ``<prop>-norm`` to ``<prop>-scale``
    divided by it; a zero value warns and sets ``<prop>-norm`` to zero.
    """
    out = profile.copy()
    value = _normalizer_value(prop, out, normalizer)
    out[f"{prop}-normalizer"] = value
    if value != 0:
        out[f"{prop}-norm"] = out[f"{prop}-scale"] / value
    else:
        warnings.warn(
            f"The normalizer of '{prop}' is zero; its normalized values are"
            " set to zero.",
            UserWarning,
        )
        out[f"{prop}-norm"] = 0.0
    return out


def normalize_r(
    prop: str,
    ens_avg: pd.DataFrame,
    normalizer: NormalizerT = "first",
) -> pd.DataFrame:
    """
    Normalize the scaled radial profile ``<prop>-scale`` of an
    ensemble-averaged distribution by a reference value.

    The radial coordinate :math:`r` is the distance from the cylinder axis
    in a cylinder and from the polymer's center of mass in a periodic cube,
    in the monomer diameter; the profile's bins run outward from
    :math:`r = 0`.

    Parameters
    ----------
    prop : str
        The full property name, such as ``'rPhiCrd'``; the input has the
        column ``<prop>-scale``.
    ens_avg : pd.DataFrame
        The ensemble-averaged distribution, one row per bin. It is not
        modified.
    normalizer : :py:obj:`~.NormalizerT`, \
default 'first'
        The reference value: ``'first'`` is the value at :math:`r = 0`,
        ``'last'`` the value of the outermost bin, ``'max'`` the maximum;
        a number is used as given; a function is called with `ens_avg` and
        returns the value.

    Returns
    -------
    pd.DataFrame
        A copy of `ens_avg` with two more columns: ``<prop>-normalizer``,
        the reference value, and ``<prop>-norm``, ``<prop>-scale`` divided
        by it.

    Raises
    ------
    ValueError
        If `normalizer` is none of the accepted forms.

    Warns
    -----
    UserWarning
        If the reference value is zero; ``<prop>-norm`` is then zero.

    Examples
    --------
    >>> profile = pd.DataFrame({'bin_center': [0.5, 1.5, 2.5],
    ...                         'rPhiCrd-scale': [2.0, 4.0, 1.0]})
    >>> normalize_r('rPhiCrd', profile)['rPhiCrd-norm'].tolist()
    [1.0, 2.0, 0.5]
    >>> normalize_r('rPhiCrd', profile, 'max')['rPhiCrd-norm'].tolist()
    [0.5, 1.0, 0.25]
    >>> normalize_r('rPhiCrd', profile, 8.0)['rPhiCrd-norm'].tolist()
    [0.25, 0.5, 0.125]

    A function sees the whole frame, so it can average the inner bins:

    >>> normalize_r('rPhiCrd', profile,
    ...             lambda df: df['rPhiCrd-scale'].iloc[:2].mean()
    ...             )['rPhiCrd-normalizer'].iloc[0]
    np.float64(3.0)

    Notes
    -----
    Time and space are :math:`O(n_\\text{bins} \\, n_\\text{cols})` for the
    copy. The references of the sum rule are in :func:`space_profiles`.

    .. versionadded:: 0.6.0
    """
    return _normalize(prop, ens_avg, normalizer)


def normalize_z(
    prop: str,
    ens_avg: pd.DataFrame,
    normalizer: NormalizerT = "max",
    fold: bool = True,
) -> pd.DataFrame:
    """
    Normalize the scaled longitudinal profile ``<prop>-scale`` of an
    ensemble-averaged distribution by a reference value and, by default,
    fold it about :math:`z = 0`.

    The longitudinal coordinate :math:`z` is the axial distance from the
    polymer's center of mass, in the monomer diameter. Folding needs bins
    symmetric about :math:`z = 0`; it averages bin :math:`i` with its
    mirror bin :math:`n - 1 - i` and keeps the center bin of an odd count
    as it is; the folded ``bin_center`` is :math:`|z|`. The one exception
    is ``<prop>-scale-normalized_curve``, a distribution over the bins,
    whose mirror bins are summed, so the folded curve is the distribution
    of :math:`|z|` and still sums to one.

    Parameters
    ----------
    prop : str
        The full property name, such as ``'zRhoMon'``; the input has the
        column ``<prop>-scale``.
    ens_avg : pd.DataFrame
        The ensemble-averaged distribution, one row per bin, with a
        ``bin_center`` column when `fold` is True. It is not modified.
    normalizer : :py:obj:`~.NormalizerT`, default 'max'
        The reference value, as in :func:`normalize_r`; ``'max'`` is the
        far-field value of a crowder profile and the center value of a
        monomer profile when each is monotone in :math:`|z|`.
    fold : bool, default True
        Whether to fold the profile about :math:`z = 0`.

    Returns
    -------
    pd.DataFrame
        A copy of `ens_avg` with ``<prop>-normalizer`` and ``<prop>-norm``
        added, as in :func:`normalize_r`. With `fold`, every numeric column
        is averaged with its mirror bin, the other columns are those of the
        :math:`z \\geq 0` half, and the result has ``ceil(n / 2)`` rows
        ordered by :math:`|z|`.

    Raises
    ------
    ValueError
        If `normalizer` is none of the accepted forms, or `fold` is True
        and `ens_avg` has no ``bin_center`` column or its bin centers do
        not increase symmetrically about :math:`z = 0`, to a tolerance of
        ``1e-9`` times the largest :math:`|z|`.

    Warns
    -----
    UserWarning
        If the reference value is zero; ``<prop>-norm`` is then zero.

    Examples
    --------
    An even number of bins folds to half as many:

    >>> profile = pd.DataFrame({'bin_center': [-1.5, -0.5, 0.5, 1.5],
    ...                         'zRhoMon-scale': [1.0, 3.0, 3.0, 1.0]})
    >>> normalize_z('zRhoMon', profile)
       bin_center  zRhoMon-scale  zRhoMon-normalizer  zRhoMon-norm
    0         0.5            3.0                 3.0      1.000000
    1         1.5            1.0                 3.0      0.333333

    An odd number keeps its center bin:

    >>> profile = pd.DataFrame({'bin_center': [-1.0, 0.0, 1.0],
    ...                         'zRhoMon-scale': [2.0, 4.0, 2.0]})
    >>> normalize_z('zRhoMon', profile)['zRhoMon-norm'].tolist()
    [1.0, 0.5]

    Notes
    -----
    The ``-var`` and ``-sem`` columns of the input are averaged like every
    other numeric column, which is what the research code did; the result
    is not the uncertainty of the folded mean, which would need the
    per-replicate folded profiles. ``<prop>-norm-err`` from
    :mod:`polyphys.analyze.pipeline` is computed from those folded
    profiles and written into both mirror rows, so the average returns it
    unchanged. Time and space are
    :math:`O(n_\\text{bins} \\, n_\\text{cols})`.

    .. versionadded:: 0.6.0
    .. versionchanged:: 0.9.0
       Reject bins that are not symmetric about :math:`z = 0`, and fold
       ``<prop>-scale-normalized_curve`` by summing mirror bins.
    """
    out = _normalize(prop, ens_avg, normalizer)
    if not fold:
        return out
    if "bin_center" not in out.columns:
        raise ValueError("Folding needs a 'bin_center' column.")
    centers = out["bin_center"].to_numpy(dtype=np.float64)
    # Mirror bins match to a tolerance relative to the largest |z|, far
    # above float64 round-off in the bin centers and far below a bin width.
    atol = _FOLD_RTOL * float(np.max(np.abs(centers), initial=0.0))
    if np.any(np.diff(centers) <= 0) or not np.allclose(
        centers, -centers[::-1], rtol=0.0, atol=atol
    ):
        raise ValueError(
            "Folding needs bin centers that increase and are symmetric"
            f" about z = 0; got {centers.tolist()}."
        )
    n_bins = len(out)
    half = n_bins // 2
    # The z > 0 half in increasing |z|, and the z < 0 half reversed to match
    # it bin for bin; the center bin of an odd count stays on its own.
    pos = out.iloc[n_bins - half:].reset_index(drop=True)
    neg = out.iloc[:half].iloc[::-1].reset_index(drop=True).copy()
    neg["bin_center"] = -neg["bin_center"]
    numeric = out.select_dtypes(include="number").columns
    folded = pos.copy()
    folded[numeric] = 0.5 * (pos[numeric] + neg[numeric])
    # The normalized curve is a distribution over the bins: folding it onto
    # |z| adds the two mirror probabilities, P(|z|) = P(z) + P(-z), so it
    # still sums to one.
    curve = f"{prop}-scale-normalized_curve"
    if curve in folded.columns:
        folded[curve] = pos[curve] + neg[curve]
    if n_bins % 2:
        center = out.iloc[[half]].copy()
        center["bin_center"] = center["bin_center"].abs()
        folded = pd.concat([center, folded], axis=0)
    return folded.reset_index(drop=True)


def space_profiles(
    input_database: str,
    quantity: Literal["Rho", "Phi"],
    direction: DirectionT,
    species: EntityT,
    parser: ParserClassT,
    hierarchy: str,
    physical_attrs: list[str],
    group: GroupT,
    species_sizes: Mapping[EntityT, str],
    *,
    crowders: Sequence[EntityT] = ("Crd",),
    normalizer: (
        Literal["first", "last", "max"] | float
        | Callable[[pd.DataFrame, Any], float] | None
    ) = None,
    divisor: float = 0.025,
    round_to: int = 3,
    is_save: bool = False,
    crowder_attr: str = "phi_bulk_c",
) -> pd.DataFrame:
    """
    Scale and normalize the ensemble-averaged density profiles of one
    species across a space for the density sum rule, add the physical
    attributes of each state point, and concatenate them into one
    DataFrame.

    The density sum rule of Jeon et al. (2016), eqns (5) to (7), states that
    in a crowded polymer solution the volume fractions :math:`\\phi_i(x)`
    of the species :math:`i`, each rescaled by its particle diameter
    :math:`a_i`, sum to the far-field value of the crowder term:

    .. math::

        \\sum_i \\frac{\\phi_i(x)}{a_i} \\approx \\frac{\\phi_c(\\infty)}{a_c},
        \\qquad
        \\sum_i a_i^2 \\rho_i(x) \\approx a_c^2 \\rho_c(\\infty),

    where the number density :math:`\\rho_i = 6 \\phi_i / (\\pi a_i^3)`
    makes the two forms the same statement, and :math:`x` is the radial
    coordinate :math:`r` (the distance from the cylinder axis in a cylinder
    and from the polymer's center of mass in a periodic cube) or the
    longitudinal coordinate :math:`z` (the axial distance from the
    polymer's center of mass). This function builds one term of the sum:
    for ``quantity='Phi'`` the scaled profile ``<prop>-scale`` is the
    volume fraction divided by the species' diameter, and for
    ``quantity='Rho'`` the number density times the diameter squared.
    :func:`sum_rule_profiles` builds the sum.

    The input profiles must be the raw ensemble averages, in their physical
    units. A profile normalized beforehand, by its sum, its integral, or its
    maximum, enters the species sum with an arbitrary weight, and its
    ``<prop>-scale`` loses its unit; only its ``<prop>-norm`` survives,
    since dividing by the profile's own reference value is scale-invariant.
    A profile whose ``<prop>-mean`` sums to one, as one normalized by its
    sum does, raises a :class:`UserWarning` naming the file; the other
    normalizations cannot be told from one profile.

    Parameters
    ----------
    input_database : str
        Path to the directory of the ensemble-averaged profiles, named
        ``<ensemble_long>-<group>-<direction><quantity><species>-ensAvg.csv``,
        ending with a path separator. Each file has a ``bin_center`` column
        and a ``<direction><quantity><species>-mean`` column holding the
        raw ensemble-averaged volume fraction or number density.
    quantity : {'Rho', 'Phi'}
        The number density or the volume fraction.
    direction : {'r', 'z'}
        The coordinate of the profile; ``'z'`` exists in a cylinder only.
    species : EntityT
        The species label of the profile, such as ``'Mon'`` or ``'Crd'``; a
        key of `species_sizes`.
    parser : ParserClassT
        The study's parser class; its geometry chooses the default
        normalizer and the recentered columns.
    hierarchy : str
        Pattern prefix of the filenames, such as ``'N*'``.
    physical_attrs : list of str
        The parser attributes added as columns to the result.
    group : GroupT
        The particle group of the profiles, usually ``'all'``.
    species_sizes : mapping of EntityT to str
        Each species label mapped to the parser attribute holding its
        particle diameter, in the monomer diameter: the ``species_sizes`` of
        the study's :class:`~polyphys.spec.ProjectSpec`.
    crowders : sequence of EntityT, default ('Crd',)
        The crowder species, each a key of `species_sizes`; one set of
        ``bin_center`` columns in crowder units is added per crowder.
    normalizer : NormalizerT or callable or None, default None
        The reference value of the normalization. None takes the default of
        :data:`PROFILE_NORMALIZERS` for the parser's geometry and
        `direction`. Otherwise ``'first'``, ``'last'``, ``'max'``, or a
        number, as in :func:`normalize_r`; or a function of two arguments,
        the scaled profile and the parser instance of the file, returning
        the value, so that ``lambda df, info: info.phi_bulk_c / info.dcrowd``
        normalizes a ``'Phi'`` profile by the nominal bulk volume fraction
        of crowders in scale units. An explicit value is logged at INFO
        with the default it replaces.
    divisor : float, default 0.025
        Rounding step of the bulk volume fraction of crowders named by
        `crowder_attr`.
    round_to : int, default 3
        Number of decimal places of that rounding.
    is_save : bool, default False
        If True, save the result as
        ``<space>-<group>-<direction><quantity><species>-normalizedRescaled-space.csv``
        in the ``analysis`` phase's ``space`` directory, which
        :func:`~polyphys.manage.organizer.make_database` creates next to
        `input_database`, and log the path at INFO. The directory's
        provenance record is written first, by
        :func:`~polyphys.manage.organizer.write_provenance`.
    crowder_attr : str, default 'phi_bulk_c'
        The parser attribute holding the bulk volume fraction of crowders,
        added as a column of that name and rounded into
        ``phi_bulk_c_round``.

    Returns
    -------
    pd.DataFrame
        The profiles of every file, concatenated in filename order, with
        ``<prop> = <direction><quantity><species>`` and these columns added
        to each file's own:

        - ``<prop>-scaler``: the diameter :math:`a` for ``'Phi'`` and
          :math:`a^2` for ``'Rho'``; ``<prop>-sumrule_constant`` repeats
          it.
        - ``<prop>-scale``: ``<prop>-mean`` divided by :math:`a` for
          ``'Phi'`` and times :math:`a^2` for ``'Rho'``.
        - ``<prop>-scale-normalized_curve``: ``<prop>-scale`` divided by
          its sum over the bins; for ``'z'``, folded by summing mirror
          bins, so it is the distribution of :math:`|z|` and still sums
          to one.
        - ``<prop>-normalizer`` and ``<prop>-norm``: from
          :func:`normalize_r` or, for ``'z'``, :func:`normalize_z` with
          folding, so that a ``'z'`` profile has ``ceil(n / 2)`` rows.
        - ``<prop>-norm-err``, when the file has it and `normalizer` is
          None: carried through from the file. It is the error of
          ``<prop>-norm``, which :mod:`polyphys.analyze.pipeline` writes
          from the wholes by the delta method or the jackknife over the
          wholes (see :class:`~polyphys.analyze.pipeline.Derived`); for
          ``'z'`` it is the error of the folded curve, equal in both mirror
          rows, so the fold returns it unchanged.
        - ``<prop>-norm-sem``, when the file has it and `normalizer` is
          None: carried through from the file and, for ``'z'``, folded
          like every other numeric column.
          :mod:`polyphys.analyze.pipeline` writes it as the standard error
          over the wholes of each whole's profile divided by its own value
          in the bin the default normalizer names: the SEM across profiles
          normalized separately for each whole, the error of the mean of
          the per-whole ratios. It is not the error of ``<prop>-norm``,
          the normalized ensemble mean.

          .. deprecated:: 1.1.0
             ``<prop>-norm-sem`` will be removed in 2.0.0; use
             ``<prop>-norm-err``.

          With an explicit `normalizer` neither error column matches
          ``<prop>-norm``'s reference value, so each is dropped with a
          warning.
        - ``bin_center-norm``: ``bin_center`` divided by its maximum.
        - ``ensemble_long``, the file's state-point name; one column per
          entry of `physical_attrs`; `crowder_attr`; and
          ``phi_bulk_c_round``.
        - For each crowder of `crowders` with size attribute ``c``:
          ``bin_center-<c>``, which is :math:`2 b / a_c` for the bin center
          :math:`b`, the bin center in crowder radii. For ``'r'`` in a
          cylinder of diameter :math:`D` also
          ``bin_center-<c>-recentered``, which is
          :math:`2 b / a_c - (D \\bmod a_c) / a_c`, so that the wall sits at
          an integer number of crowder diameters and the layers of
          different state points overlay, and ``bin_center-recentered-norm``
          (``bin_center-recentered-norm-<c>`` with several crowders), which
          is :math:`b - (D \\bmod a_c)` divided by its maximum.

    Raises
    ------
    ValueError
        If `quantity` is not ``'Rho'`` or ``'Phi'``; if the parser's
        geometry and `direction` have no entry in
        :data:`PROFILE_NORMALIZERS`, such as ``'z'`` in a cube; if no file
        matches; or if `normalizer` is none of the accepted forms.
    KeyError
        If `species` or a crowder is not a key of `species_sizes`.

    Warns
    -----
    UserWarning
        If a file's ``<prop>-mean`` sums to one within ``1e-6``, which marks
        a profile normalized by its sum; the file is processed regardless,
        since a raw profile can sum to one by coincidence. If a file has a
        ``<prop>-norm-err`` or ``<prop>-norm-sem`` column and `normalizer`
        is not None; the column is dropped. Also if a file's reference
        value is zero; its
        ``<prop>-norm`` is then zero.

    Examples
    --------
    One ensemble-averaged radial volume fraction of crowders of diameter
    ``ac2.0`` in a cylinder, normalized by its axis value:

    >>> import tempfile
    >>> from pathlib import Path
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> tmp = tempfile.TemporaryDirectory()
    >>> database = Path(tmp.name) / 'analysis' / 'N20-all-ensAvg'
    >>> database.mkdir(parents=True)
    >>> state = 'N20r5.5lz25.0ac2.0nc100dt0.005bdump1000adump5000'
    >>> pd.DataFrame({'bin_center': [0.5, 1.5, 2.5],
    ...               'rPhiCrd-mean': [0.2, 0.3, 0.1]}).to_csv(
    ...     database / f'{state}-all-rPhiCrd-ensAvg.csv', index=False)
    >>> space = space_profiles(str(database) + '/', 'Phi', 'r', 'Crd',
    ...                        ChainCyl, 'N*', ['dcyl'], 'all',
    ...                        {'Mon': 'dmon', 'Crd': 'dcrowd'})
    >>> space[['bin_center', 'rPhiCrd-scale', 'rPhiCrd-norm',
    ...        'bin_center-dcrowd-recentered']]
       bin_center  rPhiCrd-scale  rPhiCrd-norm  bin_center-dcrowd-recentered
    0         0.5           0.10           1.0                           0.5
    1         1.5           0.15           1.5                           1.5
    2         2.5           0.05           0.5                           2.5
    >>> space['dcyl'].tolist()
    [10.0, 10.0, 10.0]
    >>> tmp.cleanup()

    Notes
    -----
    - Files are selected by globbing ``input_database + hierarchy +
      '-<group>-<prop>-ensAvg.csv'`` and sorted alphanumerically by name.
    - Let n_files be the number of matched files, n_bins the number of rows
      of each, and n_cols the number of columns of the result. Time is
      :math:`O(n_\\text{files} \\, n_\\text{bins} \\, n_\\text{cols} +
      n_\\text{files} \\log n_\\text{files})`; one file is in memory at a
      time while the finished frames accumulate, so peak memory is about
      twice the result, :math:`O(n_\\text{files} \\, n_\\text{bins} \\,
      n_\\text{cols})`.
    - The default normalizers follow the research code: the value at
      :math:`r = 0` in a cylinder, where the outermost bins are the crowder
      layers on the wall and no far field exists, and the maximum
      otherwise. The sum rule is a local relation and holds in the
      moderate-compaction regime to about 15 percent (Jeon et al., 2016,
      Section 3.1); under cylindrical confinement its radial form holds
      only where the wall layering is weak, which the ratio
      :math:`\\kappa = (D - a_c) / a_c` controls (Sadeghi Isfahani, 2024,
      Chapter 3).
    - ``<prop>-norm`` is the normalized ensemble average, the published
      estimator (Jeon et al., 2016, p. 9788: a time average within each
      run, then over runs, then normalized by the far-field value), not the
      average of per-whole normalized profiles. Its error is the file's
      ``<prop>-norm-err``. The file's deprecated ``<prop>-norm-sem`` is the
      SEM across profiles normalized separately for each whole at the same
      bin, the error of the mean of the per-whole ratios, not of the
      normalized ensemble mean.

    References
    ----------
    - C. Jeon, C. Hyeon, Y. Jung, and B.-Y. Ha, "How are molecular crowding
      and the spatial organization of a biopolymer interrelated", Soft
      Matter 12, 9786-9796 (2016). https://doi.org/10.1039/c6sm01924b
    - J. Kim, C. Jeon, H. Jeong, Y. Jung, and B.-Y. Ha, "A polymer in a
      crowded and confined space: effects of crowder size and
      poly-dispersity", Soft Matter 11, 1877-1888 (2015).
      https://doi.org/10.1039/c4sm02198c
    - A. H. Sadeghi Isfahani, PhD thesis, University of Waterloo (2024),
      Chapter 3.

    .. versionadded:: 0.6.0
    .. versionchanged:: 0.7.0
       Carry ``<prop>-norm-sem`` through, and warn on a profile that sums
       to one.
    .. versionchanged:: 1.1.0
       With `is_save`, the ``space`` directory also gets its provenance
       record. Carry ``<prop>-norm-err`` through, or drop it under an
       explicit normalizer.
    """
    invalid_keyword(quantity, ["Rho", "Phi"])
    if species not in species_sizes:
        raise KeyError(
            f"Species {species!r} is not in 'species_sizes' "
            f"{sorted(species_sizes)}."
        )
    missing = [label for label in crowders if label not in species_sizes]
    if missing:
        raise KeyError(
            f"Crowders {missing} are not in 'species_sizes' "
            f"{sorted(species_sizes)}."
        )
    geometry = parser._geometry
    try:
        default = PROFILE_NORMALIZERS[(geometry, direction)]
    except KeyError:
        raise ValueError(
            f"No density profile along {direction!r} in a {geometry} "
            f"geometry; the (geometry, direction) pairs are "
            f"{sorted(PROFILE_NORMALIZERS)}."
        ) from None
    if normalizer is not None:
        logger.info(
            "Normalizing %s%s%s profiles with %r instead of the %s %s "
            "default %r.", direction, quantity, species, normalizer, geometry,
            direction, default,
        )

    prop = f"{direction}{quantity}{species}"
    prop_ext = f"-{group}-{prop}-ensAvg.csv"
    ens_avg_csvs = sort_filenames(
        glob(input_database + hierarchy + prop_ext), ["csv"]
    )
    if not ens_avg_csvs:
        raise ValueError(
            f"No '{hierarchy}{prop_ext}' file in '{input_database}'."
        )
    size_attr = species_sizes[species]
    prop_csvs = []

    for ens_avg_csv in ens_avg_csvs:
        ens_avg = pd.read_csv(ens_avg_csv[0], header=0)
        prop_info = parser(ens_avg_csv[0], "ensemble_long", group, ispath=True)

        # A profile normalized by its sum adds up to one; the sum rule needs
        # the raw profile, so warn, but go on: a raw one can sum to one too.
        if abs(ens_avg[f"{prop}-mean"].sum() - 1.0) <= 1e-6:
            warnings.warn(
                f"The '{prop}-mean' column of '{ens_avg_csv[0]}' sums to one"
                " within 1e-6, as a profile normalized by its sum does; the"
                " sum rule needs the raw ensemble-averaged profile.",
                UserWarning,
            )

        # The pipeline's errors belong to the default normalizer; with
        # another, they would not describe <prop>-norm.
        for norm_column in (f"{prop}-norm-sem", f"{prop}-norm-err"):
            if norm_column in ens_avg.columns and normalizer is not None:
                warnings.warn(
                    f"Dropping '{norm_column}' of '{ens_avg_csv[0]}': it is"
                    f" the error under the default normalizer {default!r},"
                    f" not under {normalizer!r}.",
                    UserWarning,
                )
                ens_avg = ens_avg.drop(columns=norm_column)

        # One term of the sum rule: phi / a, or rho * a**2
        size = getattr(prop_info, size_attr)
        if quantity == "Phi":
            scaler = size
            ens_avg[f"{prop}-scale"] = ens_avg[f"{prop}-mean"] / scaler
        else:
            scaler = size ** 2
            ens_avg[f"{prop}-scale"] = ens_avg[f"{prop}-mean"] * scaler
        ens_avg[f"{prop}-scaler"] = scaler
        ens_avg[f"{prop}-scale-normalized_curve"] = (
            ens_avg[f"{prop}-scale"] / ens_avg[f"{prop}-scale"].sum()
        )

        # Normalize by the reference value; fold a z profile about z = 0
        file_normalizer: NormalizerT
        if normalizer is None:
            file_normalizer = default
        elif callable(normalizer):
            file_normalizer = _with_parser(normalizer, prop_info)
        else:
            file_normalizer = normalizer
        if direction == "z":
            ens_avg = normalize_z(prop, ens_avg, file_normalizer)
        else:
            ens_avg = normalize_r(prop, ens_avg, file_normalizer)
        ens_avg[f"{prop}-sumrule_constant"] = scaler
        ens_avg["bin_center-norm"] = (
            ens_avg["bin_center"] / ens_avg["bin_center"].max()
        )

        # Add the state point's name and physical attributes
        ens_avg["ensemble_long"] = getattr(prop_info, "ensemble_long")
        for attr_name in physical_attrs:
            ens_avg[attr_name] = getattr(prop_info, attr_name)
        ens_avg[crowder_attr] = getattr(prop_info, crowder_attr)
        ens_avg["phi_bulk_c_round"] = ens_avg[crowder_attr].apply(
            lambda x: round_to_multiple(x, divisor, round_to)
        )

        # Bin centers in crowder units, recentered on the wall in a cylinder
        for label in crowders:
            crowder_size_attr = species_sizes[label]
            crowder_size = getattr(prop_info, crowder_size_attr)
            ens_avg[f"bin_center-{crowder_size_attr}"] = (
                2 * ens_avg["bin_center"] / crowder_size
            )
            if geometry == "cylindrical" and direction == "r":
                leftover = getattr(prop_info, "dcyl") % crowder_size
                ens_avg[f"bin_center-{crowder_size_attr}-recentered"] = (
                    ens_avg[f"bin_center-{crowder_size_attr}"]
                    - leftover / crowder_size
                )
                recentered = ens_avg["bin_center"] - leftover
                suffix = f"-{crowder_size_attr}" if len(crowders) > 1 else ""
                ens_avg[f"bin_center-recentered-norm{suffix}"] = (
                    recentered / recentered.max()
                )

        prop_csvs.append(ens_avg)

    prop_db = pd.concat(prop_csvs, axis=0)
    prop_db = prop_db.reset_index(drop=True)

    if is_save:
        save_to_space = make_database(
            input_database, "analysis", stage="space", group=group
        )
        write_provenance(save_to_space)
        space = save_to_space.split("/")[-2].split("-")[0]
        filepath = (
            save_to_space
            + f"{create_fullname(space, group, prop)}"
            + "-normalizedRescaled-space.csv"
        )
        prop_db.to_csv(filepath, index=False)
        logger.info("Saved %s.", filepath)

    return prop_db


def space_profiles_from_spec(
    input_database: Pathish,
    spec: ProjectSpec,
    quantity: Literal["Rho", "Phi"],
    direction: DirectionT,
    species: EntityT,
    *,
    group: GroupT = "all",
    crowders: Sequence[EntityT] = ("Crd",),
    normalizer: (
        Literal["first", "last", "max"] | float
        | Callable[[pd.DataFrame, Any], float] | None
    ) = None,
    round_to: int = 3,
    save: bool = False,
) -> pd.DataFrame:
    """
    Scale and normalize the ensemble-averaged density profiles of one
    species across a space for the density sum rule, with the columns, the
    species sizes, and the rounding step the study's spec declares.

    The spec supplies every study choice of :func:`space_profiles`: the
    parser, the ``ensemble_long`` glob prefix (`spec.hierarchy`), the
    attributes that become columns (`spec.physical_attrs`), the parser
    attribute holding the particle diameter :math:`a_i` of each species
    (`spec.species_sizes`), the rounding step :math:`\\Delta` of the bulk
    volume fraction of crowders :math:`\\phi_c` (`spec.divisor`), and the
    parser attribute that holds :math:`\\phi_c` (`spec.crowder_attr`). No
    study default is taken from the library.

    Parameters
    ----------
    input_database : path-like
        The ``ensAvg`` directory of the space, which holds the files
        ``<ensemble_long>-<group>-<direction><quantity><species>-ensAvg.csv``
        of the raw ensemble-averaged profiles, as :func:`space_profiles`
        requires.
    spec : ~polyphys.spec.ProjectSpec
        The study's spec.
    quantity : {'Rho', 'Phi'}
        The number density or the volume fraction.
    direction : {'r', 'z'}
        The coordinate of the profile; ``'z'`` exists in a cylinder only.
    species : EntityT
        The species label of the profile, such as ``'Mon'`` or ``'Crd'``; a
        key of `spec.species_sizes`.
    group : GroupT, default 'all'
        The particle group of the profiles. A density profile covers every
        particle of its species, so it is in the ``'all'`` group, not the
        polymer group `spec.group`.
    crowders : sequence of EntityT, default ('Crd',)
        The crowder species, each a key of `spec.species_sizes`, as in
        :func:`space_profiles`.
    normalizer : NormalizerT or callable or None, default None
        The reference value of the normalization, as in
        :func:`space_profiles`; None takes the default of
        :data:`PROFILE_NORMALIZERS` for the spec's geometry and `direction`.
    round_to : int, default 3
        The number of decimal places of the rounded :math:`\\phi_c`.
    save : bool, default False
        Also write the table to
        ``<space>-<group>-<direction><quantity><species>-normalizedRescaled-space.csv``
        in the ``analysis`` phase's ``space`` directory next to
        `input_database`, after the directory's provenance record, as
        :func:`space_profiles` does.

    Returns
    -------
    pd.DataFrame
        The table of :func:`space_profiles`, with a `spec.crowder_attr`
        column and ``phi_bulk_c_round``, that attribute rounded to a
        multiple of `spec.divisor`.

    Raises
    ------
    ValueError, KeyError
        As :func:`space_profiles` raises them.

    Warns
    -----
    UserWarning
        As :func:`space_profiles` warns.

    Notes
    -----
    The cost is that of :func:`space_profiles`:
    :math:`O(n_\\text{files} \\, n_\\text{bins} \\, n_\\text{cols} +
    n_\\text{files} \\log n_\\text{files})` time and
    :math:`O(n_\\text{files} \\, n_\\text{bins} \\, n_\\text{cols})` memory
    for n_files matched files of n_bins rows and n_cols columns of the
    result.

    Examples
    --------
    In a cylinder of diameter :math:`D = 10` and length :math:`Z = 50`
    with :math:`n_c = 100` crowders of diameter :math:`a_c = 2`,
    :math:`\\phi_c = 2 n_c a_c^3 / (3 Z (D - a_c)^2) = 1/6`, which the
    spec's step of 0.1 rounds to 0.2:

    >>> import tempfile
    >>> from pathlib import Path
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> from polyphys.spec import ProjectSpec
    >>> spec = ProjectSpec(
    ...     parser=ChainCyl, group='bug', divisor=0.1,
    ...     crowder_attr='phi_bulk_c', physical_attrs=('dcyl',),
    ...     species_sizes={'Mon': 'dmon', 'Crd': 'dcrowd'},
    ...     tseries_properties=('gyrTMon',))
    >>> tmp = tempfile.TemporaryDirectory()
    >>> database = Path(tmp.name) / 'analysis' / 'N20-all-ensAvg'
    >>> database.mkdir(parents=True)
    >>> state = 'N20r5.5lz25.0ac2.0nc100dt0.005bdump1000adump5000'
    >>> pd.DataFrame({'bin_center': [0.5, 1.5, 2.5],
    ...               'rPhiCrd-mean': [0.2, 0.3, 0.1]}).to_csv(
    ...     database / f'{state}-all-rPhiCrd-ensAvg.csv', index=False)
    >>> space = space_profiles_from_spec(database, spec, 'Phi', 'r', 'Crd')
    >>> space[['bin_center', 'rPhiCrd-norm', 'dcyl', 'phi_bulk_c_round']]
       bin_center  rPhiCrd-norm  dcyl  phi_bulk_c_round
    0         0.5           1.0  10.0               0.2
    1         1.5           1.5  10.0               0.2
    2         2.5           0.5  10.0               0.2
    >>> tmp.cleanup()

    .. versionadded:: 0.9.0
    .. versionchanged:: 1.1.0
       With `save`, the ``space`` directory also gets its provenance
       record.
    """
    return space_profiles(
        os.path.join(os.fspath(input_database), ""), quantity, direction,
        species, spec.parser, spec.hierarchy, list(spec.physical_attrs),
        group, spec.species_sizes, crowders=crowders, normalizer=normalizer,
        divisor=spec.divisor, round_to=round_to, is_save=save,
        crowder_attr=spec.crowder_attr)


def _fold_wholes(values: np.ndarray, centers: np.ndarray) -> np.ndarray:
    """
    Fold the wholes `values`, shape ``(n_bins, n_wholes)``, about
    :math:`z = 0` by the mirror-bin rule of :func:`normalize_z`: bin
    :math:`b` is averaged with bin :math:`n_\\mathrm{bins} - 1 - b`, an odd
    center bin stays as it is, and the ``ceil(n_bins / 2)`` rows are
    ordered by :math:`|z|`. `centers` are the bin centers.

    Raises
    ------
    ValueError
        If `centers` do not increase symmetrically about :math:`z = 0`, to
        the tolerance of :func:`normalize_z`.
    """
    atol = _FOLD_RTOL * float(np.max(np.abs(centers), initial=0.0))
    if np.any(np.diff(centers) <= 0) or not np.allclose(
        centers, -centers[::-1], rtol=0.0, atol=atol
    ):
        raise ValueError(
            "Folding needs bin centers that increase and are symmetric"
            f" about z = 0; got {centers.tolist()}."
        )
    n_bins = len(values)
    half = n_bins // 2
    folded: np.ndarray = 0.5 * (values[n_bins - half:]
                                + values[:half][::-1])
    if n_bins % 2:
        folded = np.concatenate([values[[half]], folded], axis=0)
    return folded


def _whole_sums(
    profiles: Mapping[EntityT, pd.DataFrame],
    prop: str,
    point: pd.DataFrame,
    rows: np.ndarray,
    ens_database: str,
    group: GroupT,
) -> tuple[str, np.ndarray]:
    """
    The scaled species sum of every whole of one state point, on the bins
    of `point`: the ensemble's name and an array of shape
    ``(n_bins, n_wholes)``.

    `point` holds the state point's rows of the summed frame, and `rows`
    their positions in every species' frame. Each species' wholes are read
    from ``<ensemble_long>-<group>-<prop><species>.csv`` in `ens_database`,
    scaled by the species' ``-scaler``, and added whole by whole; the sum
    is folded like :func:`normalize_z` when the bins of `point` are the
    folded ones.

    Raises
    ------
    ValueError
        If the rows span several ensembles or the species disagree on the
        ensemble; if the species' files disagree on the wholes or the bin
        centers; if the bins match those of `point` neither as they are
        nor folded; or if the mean of the wholes' sums is not the
        ``<prop>Sum-scale`` of `point`.
    FileNotFoundError
        If a species' file is missing.
    """
    sum_prop = f"{prop}Sum"
    names: set[str] = set()
    for frame in profiles.values():
        names.update(frame["ensemble_long"].iloc[rows].astype(str))
    if len(names) != 1:
        raise ValueError(
            f"'{sum_prop}-norm-err' needs one ensemble per state point; "
            f"the 'by' columns group {sorted(names)}."
        )
    ens_name = names.pop()
    whole_names: list[str] = []
    centers = np.empty(0)
    sums = np.empty((0, 0))
    for label, frame in profiles.items():
        species_prop = f"{prop}{label}"
        path = os.path.join(
            ens_database,
            f"{create_fullname(ens_name, group, species_prop)}.csv")
        if not os.path.isfile(path):
            raise FileNotFoundError(
                f"No ensemble file '{path}' for '{sum_prop}-norm-err'.")
        ensemble = pd.read_csv(path, header=0)
        if "bin_center" not in ensemble.columns:
            raise ValueError(f"'{path}' has no 'bin_center' column.")
        wholes = ensemble.drop(columns="bin_center")
        species_centers = ensemble["bin_center"].to_numpy(dtype=np.float64)
        if not whole_names:
            whole_names = list(wholes.columns)
            centers = species_centers
            sums = np.zeros(wholes.shape)
        elif sorted(wholes.columns) != sorted(whole_names):
            raise ValueError(
                f"'{path}' does not hold the wholes of the other species "
                f"of '{ens_name}'."
            )
        elif len(species_centers) != len(centers) or not np.allclose(
            species_centers, centers
        ):
            raise ValueError(
                f"'{path}' does not hold the bin centers of the other "
                f"species of '{ens_name}'."
            )
        values = wholes[whole_names].to_numpy(dtype=np.float64)
        # One term of the sum rule per whole: phi / a, or rho * a**2
        scaler = float(frame[f"{species_prop}-scaler"].iloc[rows[0]])
        sums += values / scaler if prop.endswith("Phi") else values * scaler
    point_centers = point["bin_center"].to_numpy(dtype=np.float64)
    if len(point_centers) != len(centers) or not np.allclose(
        point_centers, centers
    ):
        # The profiles of space_profiles along z are folded; fold the
        # wholes' sums the same way, so that the mirror bins' covariance
        # is kept.
        folded = len(point_centers) == (len(centers) + 1) // 2
        if folded:
            sums = _fold_wholes(sums, centers)
            half = len(centers) // 2
            folded = np.allclose(
                point_centers, np.abs(centers[len(centers) - half
                                              - len(centers) % 2:]))
        if not folded:
            raise ValueError(
                f"The ensemble files of '{ens_name}' do not hold the bin "
                "centers of its profiles, as they are or folded about "
                "z = 0."
            )
    scale = point[f"{sum_prop}-scale"].to_numpy(dtype=np.float64)
    atol = _MEAN_RTOL * float(np.max(np.abs(scale), initial=0.0))
    if not np.allclose(sums.mean(axis=1), scale, rtol=0.0, atol=atol):
        raise ValueError(
            f"The mean over the wholes in the ensemble files of "
            f"'{ens_name}' is not its '{sum_prop}-scale'; the files and "
            "the profiles come from different reductions."
        )
    return ens_name, sums


def _sum_norm_error(
    profiles: Mapping[EntityT, pd.DataFrame],
    prop: str,
    point: pd.DataFrame,
    rows: np.ndarray,
    normalizer: NormalizerT,
    reference: float,
    ens_database: str,
    group: GroupT,
    method: Literal["delta", "jackknife"],
) -> np.ndarray:
    """
    The error of ``<prop>Sum-norm`` of one state point, from the scaled
    species sum of each of its wholes (:func:`_whole_sums`), as
    :func:`sum_rule_profiles` defines it: the ratio-of-means error over the
    wholes for a bin or a number normalizer, and the jackknife of the
    function for a function normalizer. `reference` is the value
    :func:`_normalize` divided the state point's sum by. A zero reference
    warns, naming the ensemble, and gives NaN in every bin.
    """
    sum_prop = f"{prop}Sum"
    ens_name, sums = _whole_sums(
        profiles, prop, point, rows, ens_database, group)
    n_bins, n_wholes = sums.shape
    zero: str | None
    if callable(normalizer):
        # The function of the ensemble mean is checked first, as
        # _ratio_of_means_error checks the mean of the references first.
        # It is not called again on `point`, which it could change.
        if reference == 0:
            errors, zero = np.full(n_bins, np.nan), "mean"
        elif n_wholes < 2:
            return np.full(n_bins, np.nan)
        else:
            # Young, arXiv:1210.3781v3, eqs. (39) and (40): the function
            # of the means without each whole in turn.
            left_out = ((sums.sum(axis=1)[:, np.newaxis] - sums)
                        / (n_wholes - 1))
            values = np.empty(n_wholes)
            for k in range(n_wholes):
                frame = point.copy()
                frame[f"{sum_prop}-scale"] = left_out[:, k]
                values[k] = float(normalizer(frame))
            if np.any(values == 0):
                errors, zero = np.full(n_bins, np.nan), "left_out"
            else:
                errors, zero = _jackknife_error(left_out / values), None
    else:
        if isinstance(normalizer, str):
            # The bin the normalized sum is divided at, picked once from
            # the ensemble mean, as _normalizer_value picks it.
            scale = point[f"{sum_prop}-scale"].to_numpy()
            index = {"first": 0, "last": n_bins - 1,
                     "max": int(np.argmax(scale))}[normalizer]
            references = sums[index]
        else:
            # A number has no error: the same value for every whole.
            references = np.full(n_wholes, float(normalizer))
        errors, zero = _ratio_of_means_error(sums, references, method)
    if zero is not None:
        what = ("the reference value" if zero == "mean"
                else "a leave-one-out reference value")
        warnings.warn(
            f"'{sum_prop}': {what} of ensemble '{ens_name}' is zero; its "
            f"'{sum_prop}-norm-err' is NaN.",
            UserWarning,
        )
    return errors


def sum_rule_profiles(
    profiles: Mapping[EntityT, pd.DataFrame],
    prop: str,
    geometry: GeometryT,
    direction: DirectionT,
    *,
    by: Sequence[str] = ("ensemble_long",),
    normalizer: NormalizerT | None = None,
    ens_database: Pathish | None = None,
    group: GroupT = "all",
    norm_error: Literal["delta", "jackknife"] = "delta",
) -> pd.DataFrame:
    """
    Sum the scaled density profiles of several species, state point by
    state point, and normalize the sum by its own reference value: the
    left side of the density sum rule.

    With the species' scaled profiles :math:`\\phi_i(x) / a_i` from
    :func:`space_profiles`, the sum :math:`\\sum_i \\phi_i(x) / a_i` is
    constant in :math:`x` where the sum rule holds (Jeon et al., 2016,
    eqn (5); eqn (7) for several crowders). Normalized by its own value at
    the reference, the sum is one there and its departure from one
    elsewhere measures the rule's failure.

    The species' profiles must descend from the raw ensemble averages, as
    :func:`space_profiles` requires: the sum weights each species by its
    physical scale, and a species normalized on its own, by its sum, its
    integral, or its maximum, enters with an arbitrary weight. Nothing here
    can detect that, so it is the caller's contract.

    Parameters
    ----------
    profiles : mapping of EntityT to pd.DataFrame
        Each species label mapped to its :func:`space_profiles` result for
        the same `prop`; each has the columns of `by`, ``bin_center``, and
        ``<prop><species>-scale``, in the same row order, with ``-scale``
        built from the raw ensemble-averaged profile.
    prop : str
        The direction and quantity, such as ``'rPhi'`` or ``'zRho'``.
    geometry : {'cubic', 'cylindrical'}
        The geometry of the study, which with `direction` chooses the
        default normalizer.
    direction : {'r', 'z'}
        The coordinate of the profiles.
    by : sequence of str, default ('ensemble_long',)
        The columns that identify a state point; the sum is normalized
        within each. An empty sequence treats the whole input as one.
    normalizer : :py:obj:`~.NormalizerT` or None, \
default None
        The reference value of each state point's sum. None takes the
        default of :data:`SUM_NORMALIZERS`: the value at :math:`r = 0` for
        ``'r'`` in a cylinder, the far-field (last-bin) value otherwise,
        where the monomer term vanishes and the sum is the crowder term
        :math:`\\phi_c(\\infty) / a_c`. A function is called with the state
        point's frame of the columns below and must not modify it. An
        explicit value is logged at INFO with the default it replaces.
    ens_database : path-like or None, default None
        The ``ens`` directory of the space, which holds the files
        ``<ensemble_long>-<group>-<prop><species>.csv`` that
        :func:`~polyphys.analyze.pipeline.reduce_space` writes: a
        ``bin_center`` column and one column per whole, the raw profile of
        that whole. Given, the result carries ``<prop>Sum-norm-err``; the
        profiles then need the ``ensemble_long`` and
        ``<prop><species>-scaler`` columns of :func:`space_profiles`, and
        each state point of `by` must be one ensemble. None leaves the
        column out and reads nothing.
    group : GroupT, default 'all'
        The particle group in the names of the ``ens`` files. Used only
        with `ens_database`.
    norm_error : {'delta', 'jackknife'}, default 'delta'
        The estimator of ``<prop>Sum-norm-err``: the first-order delta
        method or the jackknife over the wholes; see the Notes. Used only
        with `ens_database`.

    Returns
    -------
    pd.DataFrame
        One row per bin and state point, in the input order: the `by`
        columns, ``bin_center``, ``<prop>Sum-scale`` (the sum over species),
        ``<prop>Sum-normalizer`` (the reference value of the state point),
        and ``<prop>Sum-norm``. With `ens_database`, also
        ``<prop>Sum-norm-err``, the error of ``<prop>Sum-norm`` from the
        species sum of each whole, as the Notes define it; it is NaN for
        an ensemble of one whole. When every species carries
        ``<prop><species>-norm-sem``, also ``<prop>Sum-norm-sem``, the
        species' ``-norm-sem`` values :math:`s_i` added in quadrature,
        :math:`\\sqrt{\\sum_i s_i^2}`, which assumes that the species'
        errors are independent. Each :math:`s_i` is the SEM across profiles
        normalized separately for each whole, not generally an uncertainty
        estimate for a normalized ensemble mean, so neither is the sum. It
        refers to the sum of the separately normalized species,
        :math:`\\sum_i \\phi_i / (a_i N_i)` for each species' own normalizer
        :math:`N_i`, and to ``<prop>Sum-norm``, :math:`\\sum_i \\phi_i /
        a_i` over the sum's normalizer, only when every species shares one
        normalizer value.

        .. deprecated:: 1.1.0
           ``<prop>Sum-norm-sem`` will be removed in 2.0.0; use
           ``<prop>Sum-norm-err``.

    Raises
    ------
    ValueError
        If `profiles` is empty; if the species disagree on the `by` columns
        or on ``bin_center`` in any row; if a row has NaN in a `by` column;
        if (`geometry`, `direction`) has no entry in
        :data:`SUM_NORMALIZERS`; if `normalizer` is none of the accepted
        forms; or if `norm_error` is not ``'delta'`` or ``'jackknife'``.
        With `ens_database`: if `normalizer` is a function and `norm_error`
        is ``'delta'``; if `prop` does not end in ``'Phi'`` or ``'Rho'``;
        if a species' profiles lack ``ensemble_long`` or
        ``<prop><species>-scaler``; if a state point of `by` spans several
        ensembles; if the species' files of an ensemble disagree on the
        wholes or the bin centers; if those bin centers match the
        profiles' neither as they are nor folded about :math:`z = 0`; or
        if the mean over the wholes' sums is not ``<prop>Sum-scale``, to
        ``1e-9`` of its largest magnitude, which marks files and profiles
        from different reductions.
    FileNotFoundError
        If `ens_database` holds no file of a species for an ensemble.

    Warns
    -----
    DeprecationWarning
        Once per call that writes ``<prop>Sum-norm-sem``, which will be
        removed in 2.0.0 in favor of ``<prop>Sum-norm-err``.
    UserWarning
        If a state point's reference value is zero; its ``<prop>Sum-norm``
        is then zero. With `ens_database`, also if the reference value of
        an ensemble, or for the jackknife a reference value without one
        whole, is zero; its ``<prop>Sum-norm-err`` is then NaN.

    Examples
    --------
    Two species over three radial bins of one state point in a cube: the
    monomer term falls to zero where the crowder term reaches its far-field
    value, and the sum is one where the rule holds:

    >>> keys = {'ensemble_long': ['s1'] * 3, 'bin_center': [0.5, 1.5, 2.5]}
    >>> monomers = pd.DataFrame({**keys, 'rPhiMon-scale': [0.8, 0.4, 0.0]})
    >>> crowders = pd.DataFrame({**keys, 'rPhiCrd-scale': [0.2, 0.6, 1.0]})
    >>> total = sum_rule_profiles({'Mon': monomers, 'Crd': crowders},
    ...                           'rPhi', 'cubic', 'r')
    >>> total[['bin_center', 'rPhiSum-scale', 'rPhiSum-norm']]
       bin_center  rPhiSum-scale  rPhiSum-norm
    0         0.5            1.0           1.0
    1         1.5            1.0           1.0
    2         2.5            1.0           1.0
    >>> total['rPhiSum-normalizer'].tolist()
    [1.0, 1.0, 1.0]

    The error of the normalized sum, from two wholes of one ensemble in a
    cylinder. In the first bin a monomer excess is a crowder deficit, so
    each whole's sum is 1.0 in the first bin and 0.5 in the second: the
    normalized sum is the same in both wholes and its error is zero,
    although each species varies from whole to whole:

    >>> import tempfile
    >>> from pathlib import Path
    >>> tmp = tempfile.TemporaryDirectory()
    >>> centers = [0.5, 1.5]
    >>> pd.DataFrame({'w1': [0.25, 0.25], 'w2': [0.75, 0.25],
    ...               'bin_center': centers}).to_csv(
    ...     Path(tmp.name) / 's1-all-rPhiMon.csv', index=False)
    >>> pd.DataFrame({'w1': [0.75, 0.25], 'w2': [0.25, 0.25],
    ...               'bin_center': centers}).to_csv(
    ...     Path(tmp.name) / 's1-all-rPhiCrd.csv', index=False)
    >>> keys = {'ensemble_long': ['s1'] * 2, 'bin_center': centers}
    >>> monomers = pd.DataFrame({**keys, 'rPhiMon-scale': [0.5, 0.25],
    ...                          'rPhiMon-scaler': 1.0})
    >>> crowders = pd.DataFrame({**keys, 'rPhiCrd-scale': [0.5, 0.25],
    ...                          'rPhiCrd-scaler': 1.0})
    >>> total = sum_rule_profiles({'Mon': monomers, 'Crd': crowders},
    ...                           'rPhi', 'cylindrical', 'r',
    ...                           ens_database=tmp.name)
    >>> total[['rPhiSum-norm', 'rPhiSum-norm-err']]
       rPhiSum-norm  rPhiSum-norm-err
    0           1.0               0.0
    1           0.5               0.0
    >>> tmp.cleanup()

    Notes
    -----
    Let :math:`k = 1, \\dots, n` number the wholes of one ensemble, the
    independent runs of one state point, and let
    :math:`S_{kb} = \\sum_i \\phi_{i,kb} / a_i` (or
    :math:`\\sum_i a_i^2 \\rho_{i,kb}`) be the species sum of whole
    :math:`k` in bin :math:`b`, with :math:`\\phi_{i,kb}` the profile of
    species :math:`i` in that whole and bin, read from the ``ens`` file,
    and :math:`a_i` its diameter, read from ``<prop><species>-scaler``. The
    mean over the wholes, :math:`m_b = \\frac{1}{n} \\sum_k S_{kb}`, is
    ``<prop>Sum-scale``, and ``<prop>Sum-norm`` is :math:`R_b = m_b / N`
    for the reference value :math:`N`. The species of one whole are
    correlated by excluded volume: where the monomers are, the crowders are
    not. Summing the species whole by whole before the spread over the
    wholes is taken keeps that covariance, which adding the species' own
    errors in quadrature drops. ``<prop>Sum-norm-err`` is, by the form of
    `normalizer`:

    - ``'first'``, ``'last'``, or ``'max'``: :math:`N = m_r` is the mean
      in the reference bin :math:`r`, the first bin, the last bin, or the
      bin where :math:`m_b` is largest, so :math:`R_b` is a ratio of two
      means over the same wholes. Its error is that of
      :class:`~polyphys.analyze.pipeline.Derived` with :math:`S_{kb}` for
      the wholes: for ``'delta'``, the ratio row of the NIST/SEMATECH
      e-Handbook, section 2.5.5.2,

      .. math::

          \\sigma_{R_b} = \\frac{1}{|m_r|} \\sqrt{\\frac{\\sum_k
          (S_{kb} - R_b S_{kr})^2}{n (n - 1)}},

      and for ``'jackknife'`` (Young, eqs. (39), (40), (42), (47), and
      (52)), with :math:`R_{(k)b}` the ratio of the means without whole
      :math:`k` and :math:`\\bar R_b` their mean over :math:`k`,

      .. math::

          \\sigma_{R_b} = \\sqrt{\\frac{n - 1}{n} \\sum_k
          (R_{(k)b} - \\bar R_b)^2}.

      Both are exactly zero in the reference bin. The bin :math:`r` is
      picked once from the ensemble mean, and both estimators condition on
      it.
    - a number: :math:`N` has no error, :math:`R_b` is linear in the mean,
      and both estimators reduce to the standard error of the mean of
      :math:`S_{kb}` over the wholes, divided by :math:`|N|`.
    - a function :math:`f`: the jackknife with
      :math:`R_{(k)b} = m_{(k)b} / f_{(k)}`, where :math:`m_{(k)b}` is the
      mean without whole :math:`k` and :math:`f_{(k)}` the function of the
      state point's frame with :math:`m_{(k)b}` in ``<prop>Sum-scale``
      (Young, eq. (40), a function of the means without one sample). Only
      that column changes between the calls, and the jackknife assumes
      that :math:`f` is smooth in the means. The delta method would need
      the gradient of :math:`f`, so ``'delta'`` raises.

    Along :math:`z`, the profiles of :func:`space_profiles` are folded
    about :math:`z = 0`. Each whole's sum is then folded first, by the
    mirror-bin rule of :func:`normalize_z`, and the reference is taken
    from the folded sum, as this function normalizes the folded sum; so
    the error keeps the covariance of the mirror bins and is zero in the
    reference bin. A single species' ``<prop>-norm-err`` takes its
    reference from the unfolded profile instead, as :func:`normalize_z`
    normalizes before it folds: each error follows the curve it belongs
    to. Scaling and summing are linear, so they commute with the fold.

    The delta method is first order: it holds when :math:`m_r` is well
    determined relative to its error. The two estimators agree to first
    order in the spread of the wholes (Young, eqs. (37) and (51)).

    Time and space are :math:`O(n_\\text{species} \\, n_\\text{rows})` for
    the sum and the checks, plus :math:`O(n_\\text{rows})` per state point
    for the normalization. With `ens_database`, each state point also
    reads :math:`n_\\text{species}` files and takes
    :math:`O(n_\\text{species} \\, n_\\text{bins} \\, n_\\text{wholes})`
    time and :math:`O(n_\\text{bins} \\, n_\\text{wholes})` space, with
    :math:`n_\\text{wholes}` calls of a function normalizer. See
    :func:`space_profiles` for the references of the sum rule.

    References
    ----------
    - NIST/SEMATECH e-Handbook of Statistical Methods, section 2.5.5.2,
      "Formulas for functions of two variables".
      https://www.itl.nist.gov/div898/handbook/mpc/section5/mpc552.htm
    - P. Young, "Everything you wanted to know about Data Analysis and
      Fitting but were afraid to ask", arXiv:1210.3781v3 (2014), section
      II B. https://arxiv.org/abs/1210.3781

    .. versionadded:: 0.6.0
    .. versionchanged:: 0.7.0
       Added ``<prop>Sum-norm-sem``.
    .. versionchanged:: 1.1.0
       Added `ens_database`, `group`, and `norm_error`, and the
       ``<prop>Sum-norm-err`` column; writing ``<prop>Sum-norm-sem`` warns
       with :exc:`DeprecationWarning`.
    """
    if not profiles:
        raise ValueError("'profiles' is empty.")
    invalid_keyword(norm_error, ["delta", "jackknife"])
    try:
        default = SUM_NORMALIZERS[(geometry, direction)]
    except KeyError:
        raise ValueError(
            f"No density profile along {direction!r} in a {geometry} "
            f"geometry; the (geometry, direction) pairs are "
            f"{sorted(SUM_NORMALIZERS)}."
        ) from None
    if normalizer is None:
        normalizer = default
    else:
        logger.info(
            "Normalizing the %s sum with %r instead of the %s %s default "
            "%r.", prop, normalizer, geometry, direction, default,
        )
    keys = [*by, "bin_center"]
    sum_prop = f"{prop}Sum"
    labels = list(profiles)
    first = profiles[labels[0]]
    if ens_database is not None:
        if callable(normalizer) and norm_error == "delta":
            raise ValueError(
                "The delta method needs the gradient of a function "
                "normalizer, which is not known; pass "
                "norm_error='jackknife' for the error of the sum under "
                "one."
            )
        if prop[-3:] not in ("Phi", "Rho"):
            raise ValueError(
                f"'{sum_prop}-norm-err' needs a 'prop' that ends in 'Phi' "
                f"or 'Rho' to scale the wholes, not {prop!r}."
            )
        for label in labels:
            needed = ["ensemble_long", f"{prop}{label}-scaler"]
            absent = [column for column in needed
                      if column not in profiles[label].columns]
            if absent:
                raise ValueError(
                    f"'{sum_prop}-norm-err' needs the columns {absent} of "
                    f"the {label!r} profiles, as space_profiles writes "
                    "them."
                )

    # The key columns of the first species fix the row order; every other
    # species must match them row for row.
    total = first[keys].reset_index(drop=True)
    total[f"{sum_prop}-scale"] = 0.0
    # The species' normalized errors add in quadrature when every species
    # has one; the column is left out otherwise.
    with_error = all(
        f"{prop}{label}-norm-sem" in profiles[label].columns
        for label in labels
    )
    if with_error:
        warnings.warn(
            f"The '{sum_prop}-norm-sem' column is deprecated since 1.1.0 "
            f"and will be removed in 2.0.0; use '{sum_prop}-norm-err', the "
            f"error of '{sum_prop}-norm', which 'ens_database' adds.",
            DeprecationWarning, stacklevel=2,
        )
        total[f"{sum_prop}-norm-sem"] = 0.0
    for label in labels:
        frame = profiles[label]
        if len(frame) != len(first) or not (
            frame[list(by)].to_numpy().tolist()
            == first[list(by)].to_numpy().tolist()
            and np.allclose(frame["bin_center"], first["bin_center"])
        ):
            raise ValueError(
                f"The {label!r} profiles do not match the {labels[0]!r} "
                f"profiles on {keys}."
            )
        total[f"{sum_prop}-scale"] += frame[f"{prop}{label}-scale"].to_numpy()
        if with_error:
            total[f"{sum_prop}-norm-sem"] += (
                frame[f"{prop}{label}-norm-sem"].to_numpy() ** 2
            )
    if with_error:
        total[f"{sum_prop}-norm-sem"] = np.sqrt(total[f"{sum_prop}-norm-sem"])

    # Normalize each state point's sum by its own reference value; a row
    # with no state point would be dropped by the group-by, and the groups
    # are put back in the input row order.
    if by:
        missing = int(total[list(by)].isna().any(axis=1).sum())
        if missing:
            rows = "row has" if missing == 1 else "rows have"
            raise ValueError(
                f"{missing} {rows} no value in the 'by' columns "
                f"{list(by)}; the group-by would drop them.")
        points = [point for _, point in total.groupby(list(by), sort=False)]
    else:
        points = [total]
    normalized = []
    for point in points:
        frame = _normalize(sum_prop, point, normalizer)
        if ens_database is not None:
            # The total's index is the row position in every species.
            frame[f"{sum_prop}-norm-err"] = _sum_norm_error(
                profiles, prop, point, point.index.to_numpy(), normalizer,
                float(frame[f"{sum_prop}-normalizer"].iloc[0]),
                os.fspath(ens_database), group, norm_error)
        normalized.append(frame)
    return pd.concat(normalized, axis=0).sort_index().reset_index(drop=True)
