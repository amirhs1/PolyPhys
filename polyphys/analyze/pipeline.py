"""
==========================================================
:mod:`polyphys.analyze.pipeline`
==========================================================

The :mod:`polyphys.analyze.pipeline` module reduces the probe artifacts of one
space down the lineage, ``segment`` to ``whole`` to ``ensemble`` to
``ensemble average``, for every property that a study's analysis table
declares. It holds no physics of its own: it selects the files of each
property, calls :mod:`polyphys.manage.organizer` to build the wholes, the
ensembles, and the ensemble averages, and lets a *post-hook* derive further
artifacts from the wholes, such as a time average, an autocorrelation
function, a density profile, or the pair-separation histograms of the foci.

A study describes its analysis as data: one
:class:`~polyphys.spec.AnalysisTable` per particle group, listing a
:class:`~polyphys.spec.PropertySpec` per probe artifact; both records are in
:mod:`polyphys.spec`. The tables of the maintainer's studies live beside each
study's :class:`~polyphys.spec.ProjectSpec` in the companion repository
polyphys-lab, so a data correction or a special case is code in the
study's folder, never an option of this module.

Notation
========

*property*
    The name of one probe artifact without its lineage name and group, such
    as ``gyrTMon`` or ``rHistCrd``: a *name* (``gyrT``, ``rHist``) followed
    by a *species* (``Mon``, ``Crd``). Its files end in ``-<property>.npy``
    (a whole) or ``.<property>.npy`` (a segment).
*relation*
    How the segments of a whole combine, as
    :func:`~polyphys.manage.organizer.whole_from_segments` defines it:
    ``'tseries'`` concatenates along the frames, ``'histogram'`` sums, and
    ``'bin_edge'`` keeps one copy of identical edges.
*whole type*
    The shape of one whole, as :func:`~polyphys.manage.organizer.ensemble`
    defines it: ``'vector'`` (a 1-D array), ``'matrix'`` (an N-D array,
    stacked along a new first axis), ``'bin_edge'`` (edges shared by the
    wholes), or ``'dataframe'`` (a table whose columns are elements, such as
    the pairs of foci). The ensemble average of a vector is a DataFrame of
    ``-mean``, ``-var``, and ``-sem`` columns; of a matrix, one array per
    statistic; of edges, the edges; of a DataFrame, a DataFrame with those
    three statistics per column.
*post-hook*
    A callable ``(wholes, context) -> tuple[Derived, ...]`` applied to a
    property's wholes before the ensembles are built. It returns every
    artifact to reduce, so a hook can pass the wholes through under the
    property's own name, add derived artifacts, or replace the wholes with a
    reduction of them.
*lineage of a table*
    ``'segment'`` when the probe phase wrote the group's artifacts in
    segments, ``'whole'`` when it wrote one file per whole. A property of
    the study and the group, not of this module.
:math:`r_k`
    The autocorrelation at lag :math:`k` frames, from
    :func:`~polyphys.analyze.correlations.acf`.
:math:`\\bar P(R)`
    The probability density of the separation vector of a pair of foci, in
    one over the length unit cubed, from
    :func:`~polyphys.analyze.clusters.pair_separation_density`.

Contents
========

Records:
:class:`Derived` is one artifact a hook returns, and :class:`HookContext`
what a hook may read. The table records, :class:`~polyphys.spec.PropertySpec`
and :class:`~polyphys.spec.AnalysisTable`, and their builders are in
:mod:`polyphys.spec`.

Hooks:
:class:`TimeAverage` averages a time series over its frames;
:class:`Autocorrelation` adds the autocorrelation function of a series;
:class:`LocalDensities` adds the number density and volume fraction profiles
of a histogram through an injected :class:`DensityKernel`;
:class:`FociPairDistances` turns the distance-matrix time series of the foci
into their pair histograms, separation densities, and separation time series.
:func:`half_contour` is the separation bound of a ring at full bond extension.

Drivers:
:func:`reduce_space` runs every property of a table over one space;
:func:`space_tseries_from_spec` and :func:`space_hists_from_spec` stack the
ensemble averages of one property into the ``space`` table with the spec's
columns and rounding step;
:func:`reduce_stamps` combines the stamps of a space;
:func:`equilibrium_wholes` reduces each whole's time series to its
equilibrium value with a blocked error, beside the whole's stamps;
:func:`all_in_one_wholes` does so over the spaces of a study, adds the
rounded volume fraction of crowders, and saves the ``allInOne`` table when
asked.

Conventions
===========

- A property whose files are not found raises ``FileNotFoundError`` before
  any directory is made or any property reduced; nothing is skipped in
  silence.
- No output overwrites another: :class:`~polyphys.spec.AnalysisTable`
  rejects a repeated name among the outputs its hooks declare, and
  :func:`reduce_space` raises ``ValueError`` when a hook that declares none
  returns a name already produced.
- The wholes of one ensemble must hold identical bin edges, or ``ValueError``
  names the ensemble and the two wholes; the organizer takes the first
  whole's edges without comparing them.
- Outputs go to ``<root>/analysis/<prefix>-<group>-<stage>`` for the stages
  ``wholeSim`` (the ``segment`` lineage only), ``ens``, and ``ensAvg``, as
  :func:`~polyphys.manage.organizer.make_database` builds them, with the
  names :func:`~polyphys.manage.organizer.save_artifact` gives. Each stage
  directory also holds its provenance record,
  ``<prefix>-<group>-<stage>-provenance.json``, which names the version of
  PolyPhys that wrote into it
  (:func:`~polyphys.manage.organizer.write_provenance`).
- The ensemble of ``'dataframe'`` wholes is their long form, every whole's
  rows with a ``whole`` and a ``row`` column, so no whole is lost before the
  ensemble average; the average is taken row by row across the wholes.
- The error of a whole's time average is the blocked standard error of
  :func:`~polyphys.analyze.stats.sem_blocked`, since the frames of one
  run are correlated; across the wholes of an ensemble, independent
  runs, the organizer's plain standard error stays.
- A density profile's ensemble average also carries ``<property>-norm-err``,
  the error of the normalized ensemble mean ``<property>-norm`` that
  :func:`~polyphys.analyze.sumrule.space_profiles` computes: the ensemble
  mean divided by its own value in the bin that the sum rule's default
  normalizer names (:data:`~polyphys.analyze.sumrule.PROFILE_NORMALIZERS`).
  That curve is a ratio of two correlated means over the same wholes, so its
  error comes from the delta method by default or the jackknife over the
  wholes; along ``z`` it is the error of the folded curve. See
  :class:`Derived`.
- Such a profile also carries ``<property>-norm-sem``, the SEM across
  profiles normalized separately for each whole, which is the error of the
  mean of the per-whole ratios, a curve PolyPhys does not report.
  :func:`reduce_space` warns once per call with
  :exc:`DeprecationWarning` when it writes the column.

  .. deprecated:: 1.1.0
     ``<property>-norm-sem`` will be removed in 2.0.0; use
     ``<property>-norm-err``.
- Progress is logged at INFO level; no warning is raised for a renamed
  artifact, because every output name is declared.
- Complexities are stated in ``n_files`` (the files of one property),
  ``n_frames``, ``n_bins``, ``n_wholes``, and ``n_pairs``.

Dependencies
============

- Python standard library: `dataclasses`, `glob`, `logging`, `os`, `re`.
- `numpy`, `pandas`.
- :mod:`polyphys.analyze.clusters`: the foci pair kernels.
- :mod:`polyphys.analyze.correlations`:
  :func:`~polyphys.analyze.correlations.acf`.
- :mod:`polyphys.analyze.measurer`: the bin edges of a histogram.
- :mod:`polyphys.analyze.stats`:
  :func:`~polyphys.analyze.stats.sem_blocked`, and the errors of a ratio of
  means.
- :mod:`polyphys.analyze.sumrule`:
  :data:`~polyphys.analyze.sumrule.PROFILE_NORMALIZERS`.
- :mod:`polyphys.manage.organizer`: the lineage reducers.
- :mod:`polyphys.manage.utils`:
  :func:`~polyphys.manage.utils.round_to_multiple`.
- :mod:`polyphys.spec`: :class:`~polyphys.spec.ProjectSpec`, the table
  records, and :data:`~polyphys.spec.PerWhole`.

References
==========

- K. Kremer and G. S. Grest, "Dynamics of entangled linear polymer melts: A
  molecular-dynamics simulation", J. Chem. Phys. 92, 5057 (1990), for the
  FENE bond and its maximum extension :math:`R_0 = 1.5\\,\\sigma`.
  https://doi.org/10.1063/1.458541
- NIST/SEMATECH e-Handbook of Statistical Methods, section 2.5.5.2,
  "Formulas for functions of two variables", the row :math:`Y = \\bar X /
  \\bar Z`, for the delta-method error of a ratio of means.
  https://www.itl.nist.gov/div898/handbook/mpc/section5/mpc552.htm
- P. Young, "Everything you wanted to know about Data Analysis and Fitting
  but were afraid to ask", arXiv:1210.3781v3 (2014), section II B 2,
  eqs. (39), (42), (47), and (52), for the jackknife error of a function of
  means. https://arxiv.org/abs/1210.3781

Examples
========
A table that reads as data: the gyration radius time series with its
autocorrelation, the radial histogram of the crowders with their density
profiles, and the planar histograms with their edges:

>>> from polyphys.analyze.pipeline import Autocorrelation, LocalDensities
>>> from polyphys.spec import (
...     AnalysisTable, edge, histogram, histogram_2d, tseries)
>>> table = AnalysisTable(
...     group='all', lineage='segment', stamps=False, properties=(
...         tseries('gyrT', 'Mon', post_hook=Autocorrelation(nlags=100)),
...         histogram('r', 'Crd', post_hook=LocalDensities()),
...         histogram_2d('xy', 'Crd'),
...         edge('x'),
...     ))
>>> [prop.prop for prop in table.properties]
['gyrTMon', 'rHistCrd', 'xyHistCrd', 'xEdge']

.. versionadded:: 0.6.0

.. versionchanged:: 0.9.0
   :class:`~polyphys.spec.AnalysisTable`,
   :class:`~polyphys.spec.PropertySpec`, :data:`~polyphys.spec.PostHook`,
   and the builders :func:`~polyphys.spec.tseries`,
   :func:`~polyphys.spec.histogram`, :func:`~polyphys.spec.histogram_2d`,
   :func:`~polyphys.spec.edge`, and :func:`~polyphys.spec.matrix_tseries`
   moved to :mod:`polyphys.spec`; importing them from here warned with
   :exc:`DeprecationWarning`.

.. versionchanged:: 1.0.0
   Those names are no longer served from here; import them from
   :mod:`polyphys.spec`.
"""
import glob
import logging
import numbers
import os
import re
import warnings
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Literal, Protocol, TypeGuard, cast

import numpy as np
import numpy.typing as npt
import pandas as pd

from polyphys.analyze import clusters, measurer, stats
from polyphys.analyze.correlations import acf
from polyphys.analyze.stats import PlateauMethod
from polyphys.analyze.sumrule import PROFILE_NORMALIZERS
from polyphys import spec as _spec
from polyphys.manage import organizer
from polyphys.manage.parser import ParserBase
from polyphys.manage.types import (
    DirectionT,
    GroupT,
    Pathish,
    PrimitiveLineageT,
    PropertyT,
    WholeRelationT,
)
from polyphys.manage.utils import round_to_multiple
from polyphys.spec import PerWhole, ProjectSpec, _check_resolved

__all__ = [
    'Autocorrelation',
    'DensityKernel',
    'Derived',
    'FociPairDistances',
    'HookContext',
    'LocalDensities',
    'TimeAverage',
    'all_in_one_wholes',
    'equilibrium_wholes',
    'half_contour',
    'reduce_space',
    'reduce_stamps',
    'space_hists_from_spec',
    'space_tseries_from_spec',
]

logger = logging.getLogger(__name__)


#: The shape of one whole; see "whole type" in the module notation.
WholeTypeT = Literal['vector', 'matrix', 'bin_edge', 'dataframe']

#: The organizer's ensemble-average type for each array whole type.
_ENS_TYPES: Mapping[str, Literal['dataframe', 'ndarray', 'bin_edge']] = {
    'vector': 'dataframe',
    'matrix': 'ndarray',
    'bin_edge': 'bin_edge',
}

#: The reference bin of a per-whole normalization; see :class:`Derived`.
ProfileNormalizerT = Literal['first', 'last', 'max']

#: The estimator of the error of a normalized ensemble mean; see
#: :class:`Derived`.
NormErrorT = Literal['delta', 'jackknife']

#: The wholes of one property as loaded from its files, by whole name.
ArrayWholes = dict[str, np.ndarray]
#: The wholes a hook may return, by whole name.
Wholes = dict[str, np.ndarray] | dict[str, pd.DataFrame]
#: Bin edges by whole name.
Edges = Mapping[str, np.ndarray]

FloatArray = npt.NDArray[np.float64]


class DensityKernel(Protocol):
    """
    The volume-fraction kernel that :class:`LocalDensities` calls.

    A kernel turns the histogram of one species in one whole into its local
    number density and local volume fraction, bin by bin, from the
    geometry the whole's parser instance describes. The study's driver
    supplies one, so this module imports no density model.

    .. versionadded:: 0.6.0
    """

    def __call__(
        self,
        counts: np.ndarray,
        edges: np.ndarray,
        info: ParserBase,
        direction: str,
        diameter: float,
    ) -> tuple[npt.ArrayLike, npt.ArrayLike]:
        """
        Parameters
        ----------
        counts : numpy.ndarray
            The histogram of one whole, shape ``(n_bins,)``: the number of
            particle centers in each bin, summed over the frames.
        edges : numpy.ndarray
            Its bin edges, shape ``(n_bins + 1,)``, in the length unit.
        info : ParserBase
            The whole's parser instance, which holds the box sizes. It holds
            no number of frames, so a kernel that divides `counts` by the
            frames gets them from the study's driver.
        direction : str
            The direction of the histogram, such as ``'r'`` or ``'z'``.
        diameter : float
            The diameter of the species, in the length unit.

        Returns
        -------
        tuple of array_like
            The number density and the volume fraction, each of shape
            ``(n_bins,)``.
        """
        ...


# ---------------------------------------------------------------------------
# Records
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Derived:
    """
    One artifact a post-hook returns, ready for the ensemble stages.

    Attributes
    ----------
    name : str
        The output property, which names the files; for example
        ``'rRhoCrd'`` or ``'gyrTMon-acf'``.
    wholes : dict of str to numpy.ndarray or pandas.DataFrame
        The artifact of each whole, by whole name.
    whole_type : {'vector', 'matrix', 'bin_edge', 'dataframe'}
        The shape of each whole; see the module notation.
    edges : mapping of str to numpy.ndarray, optional
        The bin edges of each whole, for a ``'vector'`` histogram, so its
        ensembles carry a ``bin_center`` column.
    normalizer : {'first', 'last', 'max'}, optional
        For a ``'vector'`` profile, the reference bin :math:`r` of the
        normalized ensemble mean: the first bin, the last bin, or the bin
        where the ensemble average is largest. Two columns are written
        beside the ensemble average: ``<name>-norm-err``, the error of the
        ensemble mean divided by its own value in bin :math:`r`, by the
        `norm_error` estimator; and ``<name>-norm-sem``, the standard error
        over the wholes of each whole divided by its own value in bin
        :math:`r`. The ensemble average itself is not normalized;
        :func:`polyphys.analyze.sumrule.space_profiles` does that and
        carries the columns through.

        .. deprecated:: 1.1.0
           ``<name>-norm-sem`` will be removed in 2.0.0; use
           ``<name>-norm-err``.
    norm_error : {'delta', 'jackknife'}, default 'delta'
        The estimator of ``<name>-norm-err``; see the Notes. Used only with
        a `normalizer`.
    fold : bool, default False
        Fold each whole about the middle of its bins before the error is
        taken, for a longitudinal ``z`` profile that
        :func:`~polyphys.analyze.sumrule.normalize_z` folds; needs a
        `normalizer`.

    Raises
    ------
    ValueError
        If `whole_type` is unknown, if `edges` or `normalizer` is given for
        a whole type other than ``'vector'``, if `normalizer` is not one
        of its three values, if `norm_error` is not ``'delta'`` or
        ``'jackknife'``, or if `fold` is True without a `normalizer`.

    Notes
    -----
    Let :math:`x_{kb}` be whole :math:`k` in bin :math:`b`,
    :math:`k = 1, \\dots, n`, with :math:`n` the number of wholes of the
    ensemble; :math:`m_b = \\frac{1}{n} \\sum_k x_{kb}` the ensemble mean;
    and :math:`R_b = m_b / m_r` the normalized ensemble mean, the
    ``<name>-norm`` that :func:`~polyphys.analyze.sumrule.space_profiles`
    writes. :math:`R_b` is a ratio of two means over the same wholes,
    which are correlated, so its error is not ``-sem`` divided by a
    constant. The two estimators of ``<name>-norm-err`` are:

    - ``'delta'``, the first-order delta method, the ratio row of the
      NIST/SEMATECH e-Handbook, section 2.5.5.2:

      .. math::

          \\sigma_{R_b} = \\frac{1}{|m_r|} \\sqrt{\\frac{\\sum_k
          (x_{kb} - R_b x_{kr})^2}{n (n - 1)}};

    - ``'jackknife'``, over the wholes (Young, eqs. (39), (42), (47), and
      (52)): with :math:`R_{(k)b}` the ratio of the means without whole
      :math:`k`, each mean built from the total as
      :math:`(n m_b - x_{kb}) / (n - 1)`, and :math:`\\bar R_b` their mean
      over :math:`k`,

      .. math::

          \\sigma_{R_b} = \\sqrt{\\frac{n - 1}{n} \\sum_k
          (R_{(k)b} - \\bar R_b)^2}.

    The two agree to first order in the spread of the wholes (Young,
    eqs. (37) and (51)); at :math:`n = 2` the jackknife of an unfolded
    profile equals ``<name>-norm-sem``. Both are exactly zero in the
    reference bin of an unfolded profile, and both are unchanged when every
    whole is multiplied by one constant, so the column holds for the scaled
    profile of the sum rule, such as its :math:`1 / a` or :math:`a^2`. The
    delta method is first order: it holds when :math:`m_r` is well
    determined relative to its error, and the bias of :math:`R_b` itself is
    of order :math:`1 / n` (Young, eq. (34)). With one whole the error is
    NaN, as
    the organizer's ``-sem`` is. A zero :math:`m_r`, or for the jackknife
    a zero mean without one whole in bin :math:`r`, gives NaN in every bin
    with a :class:`UserWarning` naming the ensemble; so does a whole that is
    zero in bin :math:`r` for ``<name>-norm-sem``.

    With `fold`, each whole is folded first by the mirror-bin rule of
    :func:`~polyphys.analyze.sumrule.normalize_z`, bin :math:`b` averaged
    with bin :math:`n_\\mathrm{bins} - 1 - b` and an odd center bin kept as
    it is; the estimator takes the folded wholes over the unfolded
    reference values :math:`x_{kr}`, as ``normalize_z`` normalizes before
    it folds, and the result is written into both mirror rows, so the fold
    in :func:`~polyphys.analyze.sumrule.space_profiles` returns it
    unchanged. A folded ``<name>-norm-err`` is the error of the folded
    curve; it is not generally zero in the reference bin.

    The wholes of an ensemble are independent runs, so the spread over the
    wholes of a function of each whole, such as each whole over its own
    reference value, is a valid error of the mean of that function, which
    is what ``<name>-norm-sem`` is. It is not the error of the function of
    the means, :math:`R_b`; the two agree to first order only when
    :math:`x_{kr}` varies little between the wholes. The ensemble picks
    the bin :math:`r` once from the ensemble mean, so every whole is
    divided at the same place, and both estimators condition on that
    choice. Time and space are
    :math:`O(n_\\mathrm{bins}\\, n_\\mathrm{wholes})` per ensemble for
    each estimator.

    References
    ----------
    - NIST/SEMATECH e-Handbook of Statistical Methods, section 2.5.5.2,
      "Formulas for functions of two variables".
      https://www.itl.nist.gov/div898/handbook/mpc/section5/mpc552.htm
    - P. Young, "Everything you wanted to know about Data Analysis and
      Fitting but were afraid to ask", arXiv:1210.3781v3 (2014), section
      II B. https://arxiv.org/abs/1210.3781

    Examples
    --------
    >>> import numpy as np
    >>> out = Derived('gyrMon', {'w1': np.array([1.0])}, 'vector')
    >>> out.name, out.whole_type
    ('gyrMon', 'vector')

    A density profile normalized by its first bin, with the jackknife
    error:

    >>> out = Derived('rRhoCrd', {'w1': np.array([1.0, 1.0])}, 'vector',
    ...               normalizer='first', norm_error='jackknife')
    >>> out.normalizer, out.norm_error, out.fold
    ('first', 'jackknife', False)

    .. versionadded:: 0.6.0
    .. versionchanged:: 0.7.0
       Added `normalizer`.
    .. versionchanged:: 1.1.0
       Added `norm_error` and `fold`, and the ``<name>-norm-err`` column.
    """

    name: str
    wholes: Wholes
    whole_type: WholeTypeT
    edges: Edges | None = None
    normalizer: ProfileNormalizerT | None = None
    norm_error: NormErrorT = 'delta'
    fold: bool = False

    def __post_init__(self) -> None:
        _check_whole_type(self.whole_type)
        if self.edges is not None and self.whole_type != 'vector':
            raise ValueError(
                f"'{self.name}': edges are only valid with whole_type "
                f"'vector', not '{self.whole_type}'."
            )
        if self.normalizer is not None:
            if self.whole_type != 'vector':
                raise ValueError(
                    f"'{self.name}': a normalizer is only valid with "
                    f"whole_type 'vector', not '{self.whole_type}'."
                )
            if self.normalizer not in ('first', 'last', 'max'):
                raise ValueError(
                    f"'{self.name}': normalizer must be 'first', 'last', or "
                    f"'max', not {self.normalizer!r}."
                )
        _check_norm_error(self.norm_error)
        if self.fold and self.normalizer is None:
            raise ValueError(
                f"'{self.name}': fold is only valid with a normalizer."
            )


@dataclass(frozen=True)
class HookContext:
    """
    What a post-hook may read besides the wholes.

    .. versionadded:: 0.6.0

    Attributes
    ----------
    prop : ~polyphys.spec.PropertySpec
        The property the wholes belong to.
    spec : ~polyphys.spec.ProjectSpec, optional
        The study's spec: its parser, topology, and species sizes.
    group : str
        The particle group.
    infos : mapping of str to ~polyphys.manage.parser.ParserBase
        The parser instance of each whole, by whole name, which holds the
        whole's attributes such as sizes and counts.
    edges : mapping of str to numpy.ndarray, optional
        The bin edges of each whole, for a property with an edge file.
    density : DensityKernel, optional
        The injected volume-fraction kernel.
    """

    prop: _spec.PropertySpec
    spec: ProjectSpec | None = None
    group: GroupT = 'bug'
    infos: Mapping[str, ParserBase] = field(default_factory=dict)
    edges: Edges | None = None
    density: DensityKernel | None = None


# ---------------------------------------------------------------------------
# Hooks
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TimeAverage:
    """
    Average a time series over its frames; a post-hook.

    Attributes
    ----------
    output : str
        The name of the average, without the species, which is appended:
        ``TimeAverage('clustersHist')`` on ``'clustersHistTFoci'`` writes
        ``'clustersHistFoci'``.
    drop_first_column : bool, default False
        Drop column 0 of each frame before averaging. The size histograms of
        :func:`~polyphys.analyze.clusters.count_clusters` carry the count of
        empty clusters, always 0, in column 0.

    Notes
    -----
    The frames are axis 0; the average has the shape of one frame, so a
    ``(n_frames, n_sizes)`` histogram time series becomes an ``n_sizes``
    vector, reduced as a ``'vector'`` whole. Time and space are
    :math:`O(n_\\mathrm{frames} n_\\mathrm{sizes})` per whole.

    Examples
    --------
    >>> import numpy as np
    >>> from polyphys.spec import matrix_tseries
    >>> hook = TimeAverage('clustersHist', drop_first_column=True)
    >>> context = HookContext(matrix_tseries('clustersHistT', 'Foci'))
    >>> wholes = {'w1': np.array([[0, 1, 2], [0, 3, 4], [0, 5, 6]])}
    >>> (out,) = hook(wholes, context)
    >>> out.name, out.wholes['w1']
    ('clustersHistFoci', array([3., 4.]))

    .. versionadded:: 0.6.0
    """

    output: str
    drop_first_column: bool = False

    def outputs(self, prop: _spec.PropertySpec) -> tuple[PropertyT, ...]:
        """
        The name of the average: `output` then the species of `prop`.

        Examples
        --------
        >>> from polyphys.spec import matrix_tseries
        >>> TimeAverage('clustersHist').outputs(
        ...     matrix_tseries('clustersHistT', 'Foci'))
        ('clustersHistFoci',)

        .. versionadded:: 0.9.0
        """
        return (self.output + prop.species,)

    def __call__(
        self, wholes: ArrayWholes, context: HookContext
    ) -> tuple[Derived, ...]:
        averaged: dict[str, np.ndarray] = {}
        for whole_name, whole in wholes.items():
            frames = np.asarray(whole, dtype=np.float64)
            if self.drop_first_column:
                frames = frames[:, 1:]
            averaged[whole_name] = frames.mean(axis=0)
        return (Derived(self.output + context.prop.species, averaged,
                        'vector'),)


@dataclass(frozen=True)
class Autocorrelation:
    """
    Pass a time series through and add its autocorrelation; a post-hook.

    Attributes
    ----------
    nlags : int
        The largest lag, in frames; see
        :func:`~polyphys.analyze.correlations.acf`.

    Notes
    -----
    Returns the series under its own name and :math:`r_k` for
    :math:`k = 0, \\dots,` `nlags` under ``<property>-acf``, both
    ``'vector'`` wholes. No confidence band is stored: Bartlett's band is a
    function of the stored :math:`r_k`, the number of frames, and the
    level, so :func:`~polyphys.analyze.correlations.bartlett_half_width`
    rebuilds it at any level when it is drawn. Time is
    :math:`O(n_\\mathrm{frames} \\log n_\\mathrm{frames})` per whole.

    Examples
    --------
    The alternating series has :math:`r_1 = -7/8` and :math:`r_2 = 6/8`:

    >>> import numpy as np
    >>> from polyphys.spec import tseries
    >>> hook = Autocorrelation(nlags=2)
    >>> context = HookContext(tseries('gyrT', 'Mon'))
    >>> series, acf_out = hook({'w1': np.tile([1.0, -1.0], 4)}, context)
    >>> series.name, acf_out.name
    ('gyrTMon', 'gyrTMon-acf')
    >>> np.round(acf_out.wholes['w1'], 6)
    array([ 1.   , -0.875,  0.75 ])

    .. versionadded:: 0.6.0
    """

    nlags: int

    def outputs(self, prop: _spec.PropertySpec) -> tuple[PropertyT, ...]:
        """
        The series, passed through, and ``<property>-acf``.

        Examples
        --------
        >>> from polyphys.spec import tseries
        >>> Autocorrelation(nlags=2).outputs(tseries('gyrT', 'Mon'))
        ('gyrTMon', 'gyrTMon-acf')

        .. versionadded:: 0.9.0
        """
        return (prop.prop, f'{prop.prop}-acf')

    def __call__(
        self, wholes: ArrayWholes, context: HookContext
    ) -> tuple[Derived, ...]:
        prop = context.prop.prop
        acfs: dict[str, np.ndarray] = {
            whole_name: acf(whole, self.nlags, alpha=None).values
            for whole_name, whole in wholes.items()
        }
        return (Derived(prop, wholes, 'vector'),
                Derived(f'{prop}-acf', acfs, 'vector'))


@dataclass(frozen=True)
class LocalDensities:
    """
    Pass a histogram through and add its density profiles; a post-hook.

    On ``<direction>Hist<species>`` it adds ``<direction>Rho<species>``, the
    local number density, and ``<direction>Phi<species>``, the local volume
    fraction, from the :class:`DensityKernel` given to :func:`reduce_space`,
    with the species' diameter read from the attribute the study's
    :attr:`~polyphys.spec.ProjectSpec.species_sizes` names.

    Attributes
    ----------
    norm_error : {'delta', 'jackknife'}, default 'delta'
        The estimator of the profiles' ``<property>-norm-err``: the delta
        method or the jackknife over the wholes; see :class:`Derived`.

    Raises
    ------
    ValueError
        If `norm_error` is not ``'delta'`` or ``'jackknife'``. When called:
        if the property is not a :func:`~polyphys.spec.histogram`, if the
        context has no kernel, no spec, or no edges, or if the species is
        not in the spec's `species_sizes`.

    Notes
    -----
    The three outputs share the histogram's edges, so their ensembles carry
    the same ``bin_center`` column. The two profiles get the normalizer of
    :data:`~polyphys.analyze.sumrule.PROFILE_NORMALIZERS` for the parser's
    geometry and the histogram's direction, when the pair has one, so their
    ensemble averages carry ``<property>-norm-err``, the error of the
    normalized ensemble mean by the `norm_error` estimator, and the
    deprecated ``<property>-norm-sem``, the SEM across profiles normalized
    separately for each whole (see :class:`Derived`). A ``z`` profile is
    folded whole by whole before its error is taken, so its
    ``-norm-err`` is the error of the folded curve. Time is one kernel call
    per whole.

    Examples
    --------
    With a stub kernel that returns the counts and a constant, on one whole
    of the ``ChainCyl`` study:

    >>> import numpy as np
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> from polyphys.spec import ProjectSpec, histogram
    >>> spec = ProjectSpec(
    ...     parser=ChainCyl, group='bug', divisor=0.025,
    ...     crowder_attr='phi_bulk_c',
    ...     physical_attrs=('space',), species_sizes={'Crd': 'dcrowd'},
    ...     tseries_properties=())
    >>> whole = ('N20r5.5lz25.0ac1.0nc100'
    ...          'dt0.005bdump1000adump5000ens1')
    >>> def kernel(counts, edges, info, direction, size):
    ...     return counts, np.full(counts.shape, size)
    >>> context = HookContext(
    ...     histogram('r', 'Crd'), spec=spec, group='all',
    ...     infos={whole: ChainCyl(whole, 'whole', 'all')},
    ...     edges={whole: np.array([0.0, 1.0, 2.0])}, density=kernel)
    >>> outputs = LocalDensities()({whole: np.array([3.0, 5.0])}, context)
    >>> [out.name for out in outputs]
    ['rHistCrd', 'rRhoCrd', 'rPhiCrd']
    >>> outputs[2].wholes[whole]
    array([1., 1.])
    >>> outputs[2].normalizer, outputs[2].norm_error
    ('first', 'delta')
    >>> LocalDensities(norm_error='jackknife').norm_error
    'jackknife'

    .. versionadded:: 0.6.0
    .. versionchanged:: 0.7.0
       The profiles carry the sum rule's default normalizer.
    .. versionchanged:: 1.1.0
       Added `norm_error`; a ``z`` profile is folded for its error.
    """

    norm_error: NormErrorT = 'delta'

    def __post_init__(self) -> None:
        _check_norm_error(self.norm_error)

    @staticmethod
    def _direction(prop: _spec.PropertySpec) -> str:
        """The direction of a histogram property, which must be one."""
        if not prop.name.endswith('Hist') or not prop.has_edges:
            raise ValueError(
                f"LocalDensities needs a histogram(...) property, not "
                f"'{prop.prop}'."
            )
        return prop.name[: -len('Hist')]

    def outputs(self, prop: _spec.PropertySpec) -> tuple[PropertyT, ...]:
        """
        The histogram, passed through, and its ``<direction>Rho`` and
        ``<direction>Phi`` profiles.

        Raises
        ------
        ValueError
            If `prop` is not a :func:`~polyphys.spec.histogram` property.

        Examples
        --------
        >>> from polyphys.spec import histogram
        >>> LocalDensities().outputs(histogram('z', 'Crd'))
        ('zHistCrd', 'zRhoCrd', 'zPhiCrd')

        .. versionadded:: 0.9.0
        """
        direction = self._direction(prop)
        return (prop.prop, f'{direction}Rho{prop.species}',
                f'{direction}Phi{prop.species}')

    def __call__(
        self, wholes: ArrayWholes, context: HookContext
    ) -> tuple[Derived, ...]:
        prop = context.prop
        direction = self._direction(prop)
        if context.density is None:
            raise ValueError(
                f"'{prop.prop}': LocalDensities needs the density kernel "
                "passed to reduce_space(..., density=...)."
            )
        if context.spec is None or context.edges is None:
            raise ValueError(
                f"'{prop.prop}': LocalDensities needs the study's spec and "
                "the histogram's edges in its context."
            )
        size_attr = context.spec.species_sizes.get(prop.species)
        if size_attr is None:
            raise ValueError(
                f"'{prop.prop}': species '{prop.species}' has no size in "
                f"{context.spec.name}.species_sizes "
                f"{dict(context.spec.species_sizes)}."
            )
        # The per-whole spread is defined for a bin reference only, which is
        # what every default is; a numeric or callable one would be skipped.
        default = PROFILE_NORMALIZERS.get(
            (context.spec.parser._geometry, cast(DirectionT, direction)))
        normalizer = default if isinstance(default, str) else None
        fold = direction == 'z' and normalizer is not None
        rhos: dict[str, np.ndarray] = {}
        phis: dict[str, np.ndarray] = {}
        for whole_name, counts in wholes.items():
            info = context.infos[whole_name]
            rho, phi = context.density(
                np.asarray(counts), np.asarray(context.edges[whole_name]),
                info, direction, float(getattr(info, size_attr)),
            )
            rhos[whole_name] = np.asarray(rho, dtype=np.float64)
            phis[whole_name] = np.asarray(phi, dtype=np.float64)
        return (
            Derived(prop.prop, wholes, 'vector', context.edges),
            Derived(f'{direction}Rho{prop.species}', rhos, 'vector',
                    context.edges, normalizer, self.norm_error, fold),
            Derived(f'{direction}Phi{prop.species}', phis, 'vector',
                    context.edges, normalizer, self.norm_error, fold),
        )


def _value_for(
    value: PerWhole, info: ParserBase | None, what: str, whole: str
) -> object:
    """
    Return `value`, or what it gives on `info` when it is a function.

    `what` names the quantity and `whole` the whole in an error.
    """
    if not callable(value):
        return value
    if info is None:
        raise ValueError(
            f"{what} is a function of the whole, but the context has no "
            f"parser instance for whole '{whole}'."
        )
    return value(info)


def _resolve(
    value: PerWhole, info: ParserBase | None, what: str, whole: str
) -> float:
    """
    Return `value`, calling it on `info` when it is a function.

    `what` names the quantity and `whole` the whole in an error. The
    constant or what the callable gives must be a finite positive number,
    the check of :meth:`~polyphys.spec.ProbeSpec.resolve`.
    """
    return _check_resolved(_value_for(value, info, what, whole),
                           f"{what} of whole '{whole}'")


def _is_positive_integer(value: object) -> TypeGuard[numbers.Integral]:
    """Whether `value` is a positive Python or NumPy integer, never a bool
    and never a float, even one equal to a whole number."""
    return (isinstance(value, numbers.Integral)
            and not isinstance(value, bool) and int(value) > 0)


def _resolve_count(
    value: PerWhole, info: ParserBase | None, what: str, whole: str
) -> int:
    """
    Return `value`, calling it on `info` when it is a function, as an int.

    `what` names the quantity and `whole` the whole in an error. The
    constant or what the callable gives must be a positive integer
    (``_is_positive_integer``); it is never truncated.
    """
    result = _value_for(value, info, what, whole)
    if _is_positive_integer(result):
        return int(result)
    raise ValueError(
        f"{what} of whole '{whole}' must resolve to a positive integer, not "
        f"{result!r}.")


def half_contour(n_monomers: int, bond_max: float) -> float:
    """
    The largest separation two monomers of a ring can have.

    Parameters
    ----------
    n_monomers : int
        The number of monomers on the ring, at least 2.
    bond_max : float
        The largest length a bond can have, in the length unit; for the FENE
        bond, :math:`R_0 = 1.5\\,\\sigma_{ij}` with :math:`\\sigma_{ij}` the
        collision diameter of the bonded pair (Kremer and Grest, 1990).

    Returns
    -------
    float
        ``(n_monomers // 2) * bond_max``: the two monomers are at most
        ``n_monomers // 2`` bonds apart along the ring, and a path of bonds
        is longest when straight and fully extended.

    Raises
    ------
    ValueError
        If `n_monomers` is below 2 or `bond_max` is not positive.

    Notes
    -----
    A bound, not a typical value: it lets a pair-distance histogram cover
    every separation the chain allows, so that its counts conserve the
    number of frames and a separation above it marks a broken bond or an
    unwrapping error. Pass the largest bond's :math:`R_0` when the bonds
    differ; the bound is then loose by the ratio of the largest to the
    typical bond, which costs bins, not correctness.

    Examples
    --------
    A ring of 10 beads with bonds that stretch to 1.5:

    >>> half_contour(10, 1.5)
    7.5

    .. versionadded:: 0.6.0
    """
    if n_monomers < 2:
        raise ValueError(f'n_monomers must be at least 2; got {n_monomers}.')
    if not bond_max > 0:
        raise ValueError(f'bond_max must be positive; got {bond_max}.')
    return (n_monomers // 2) * bond_max


@dataclass(frozen=True)
class FociPairDistances:
    """
    Reduce the distance-matrix time series of the foci; a post-hook.

    On ``distMatT<species>``, whose whole is the ``(n_frames, n_foci,
    n_foci)`` matrix of center-to-center distances between the foci with the
    foci's backbone indices on the diagonal of frame 0, it writes three
    ``'dataframe'`` wholes with one column per pair, tagged
    ``loc<i>loc<j>genDist<d>`` with ``i < j`` the backbone indices and ``d``
    their genomic distance in bonds:

    - ``pairDistHist<species>``: the histogram of each pair's separation on
      one grid shared by every pair and whole, with a ``bin_center`` column;
    - ``pairDistRdf<species>``: :math:`\\bar P(R)`, the probability density
      of each pair's separation vector on that grid, with ``bin_center``;
    - ``pairDistT<species>``: each pair's separation over the frames.

    Attributes
    ----------
    bin_size : float or callable
        The bin width :math:`\\Delta r`, in the length unit, or a function of
        the whole's parser instance that gives it.
    r_max : float or callable
        The upper end of the grid, or a function of the parser instance that
        gives it, such as :func:`half_contour` of the ring; the grid runs to
        the first multiple of `bin_size` at or above it.
    n_monomers : int or callable
        The number of monomers on the backbone, or a function of the parser
        instance that gives it.

    Raises
    ------
    ValueError
        When built: if a constant `bin_size` or `r_max` is not a finite
        positive number, or a constant `n_monomers` is not a positive
        integer; a Python or NumPy number, never a bool, and for
        `n_monomers` never a float, even ``10.0``. When called: if the
        context has no spec (the topology comes from it); if a whole is not
        a ``(n_frames, n_foci, n_foci)`` array; if a callable quantity gives
        a value that breaks the same rule, which names the quantity and the
        whole; or if a separation lies above the grid, which names the whole
        and the separation, since a dropped frame would break the
        normalization.

    Notes
    -----
    Every pair has one separation per frame, so each histogram column sums
    to ``n_frames`` and :math:`\\sum_k \\bar P_k \\Delta V_k = 1` exactly.
    The research code set the grid from each whole's own largest separation,
    so wholes of one ensemble had different edges; a bound from the system
    gives one grid. Time is :math:`O(n_\\mathrm{pairs} n_\\mathrm{frames}
    \\log n_\\mathrm{bins})` and space :math:`O(n_\\mathrm{pairs}
    (n_\\mathrm{frames} + n_\\mathrm{bins}))` per whole.

    Examples
    --------
    Three foci at backbone indices 0, 4, and 8 of a ring of 10 monomers,
    over two frames, on a grid of unit bins to 3:

    >>> import numpy as np
    >>> from polyphys.tests.synthetic import RingCub
    >>> from polyphys.spec import ProjectSpec, matrix_tseries
    >>> spec = ProjectSpec(
    ...     parser=RingCub, group='bug', divisor=0.025,
    ...     crowder_attr='phi_bulk_c',
    ...     physical_attrs=('space',), species_sizes={},
    ...     tseries_properties=())
    >>> frame0 = np.array([[0.0, 1.5, 2.5], [1.5, 4.0, 0.5], [2.5, 0.5, 8.0]])
    >>> frame1 = np.array([[0.0, 1.5, 2.9], [1.5, 0.0, 2.5], [2.9, 2.5, 0.0]])
    >>> hook = FociPairDistances(bin_size=1.0, r_max=3.0, n_monomers=10)
    >>> context = HookContext(matrix_tseries('distMatT', 'Foci'), spec=spec)
    >>> hist, density, series = hook({'w1': np.stack([frame0, frame1])},
    ...                              context)
    >>> list(hist.wholes['w1'].columns)
    ['loc0loc4genDist4', 'loc0loc8genDist2', 'loc4loc8genDist4', 'bin_center']
    >>> hist.wholes['w1']['loc0loc8genDist2'].to_list()
    [0, 0, 2]
    >>> series.wholes['w1']['loc4loc8genDist4'].to_list()
    [0.5, 2.5]

    A constant that breaks the rule raises when the hook is built:

    >>> FociPairDistances(bin_size=1.0, r_max=3.0, n_monomers=10.5)
    Traceback (most recent call last):
    ...
    ValueError: FociPairDistances: 'n_monomers' must be a positive integer ...

    .. versionadded:: 0.6.0

    .. versionchanged:: 1.0.0
       The constants are checked when the hook is built, and `n_monomers`,
       a constant or what a callable gives, must be a positive integer,
       where a float such as 10.5 was truncated to 10.
    """

    bin_size: PerWhole
    r_max: PerWhole
    n_monomers: int | Callable[[ParserBase], int]

    def __post_init__(self) -> None:
        for name in ('bin_size', 'r_max'):
            value = getattr(self, name)
            if not _spec._is_per_whole(value):
                raise ValueError(
                    f"FociPairDistances: '{name}' must be a finite positive "
                    f"number or a callable, not {value!r}.")
        if not (callable(self.n_monomers)
                or _is_positive_integer(self.n_monomers)):
            raise ValueError(
                "FociPairDistances: 'n_monomers' must be a positive integer "
                f"or a callable, not {self.n_monomers!r}.")

    def outputs(self, prop: _spec.PropertySpec) -> tuple[PropertyT, ...]:
        """
        The pair histograms, separation densities, and separation time
        series of the species of `prop`.

        Examples
        --------
        >>> from polyphys.spec import matrix_tseries
        >>> hook = FociPairDistances(bin_size=1.0, r_max=3.0, n_monomers=10)
        >>> hook.outputs(matrix_tseries('distMatT', 'Foci'))
        ('pairDistHistFoci', 'pairDistRdfFoci', 'pairDistTFoci')

        .. versionadded:: 0.9.0
        """
        species = prop.species
        return (f'pairDistHist{species}', f'pairDistRdf{species}',
                f'pairDistT{species}')

    def __call__(
        self, wholes: ArrayWholes, context: HookContext
    ) -> tuple[Derived, ...]:
        prop = context.prop
        if context.spec is None:
            raise ValueError(
                f"'{prop.prop}': FociPairDistances needs the study's spec in "
                "its context, for the topology."
            )
        # foci_pair_info checks the topology itself.
        topology = cast(clusters.Topology, context.spec.topology)
        hists: dict[str, pd.DataFrame] = {}
        densities: dict[str, pd.DataFrame] = {}
        series: dict[str, pd.DataFrame] = {}
        for whole_name, whole in wholes.items():
            matrix = np.asarray(whole, dtype=np.float64)
            if matrix.ndim != 3 or matrix.shape[1] != matrix.shape[2]:
                raise ValueError(
                    f"'{prop.prop}', whole '{whole_name}': expected a "
                    "(n_frames, n_foci, n_foci) distance matrix time series,"
                    f" got shape {matrix.shape}."
                )
            info = context.infos.get(whole_name)
            n_foci = matrix.shape[1]
            genomic_pos = np.rint(np.diagonal(matrix[0])).astype(np.int64)
            n_monomers = _resolve_count(self.n_monomers, info, 'n_monomers',
                                        whole_name)
            pairs = clusters.foci_pair_info(genomic_pos, n_monomers, topology)
            tags = [f'loc{i}loc{j}genDist{d}' for i, j, d in pairs]
            first, second = np.triu_indices(n_foci, 1)
            distances = matrix[:, first, second].T
            bin_size = _resolve(self.bin_size, info, 'bin_size', whole_name)
            r_max = _resolve(self.r_max, info, 'r_max', whole_name)
            # The grid pair_distance_histograms builds, so the check below
            # tolerates the same round-off.
            upper = measurer.create_bin_edge_and_hist(
                bin_size, 0.0, r_max)[0][-1]
            largest = float(distances.max())
            if largest > upper:
                raise ValueError(
                    f"'{prop.prop}', whole '{whole_name}': a pair separation "
                    f"of {largest:.6g} lies above r_max {upper:.6g}; the "
                    "chain cannot reach it, so check the whole."
                )
            counts, edges = clusters.pair_distance_histograms(
                distances, bin_size, r_max)
            counts = counts.reshape(len(tags), -1)
            density = clusters.pair_separation_density(counts, edges)
            centers = 0.5 * (edges[:-1] + edges[1:])
            hists[whole_name] = pd.DataFrame(
                dict(zip(tags, counts)) | {'bin_center': centers})
            densities[whole_name] = pd.DataFrame(
                dict(zip(tags, density)) | {'bin_center': centers})
            series[whole_name] = pd.DataFrame(dict(zip(tags, distances)))
        species = prop.species
        return (
            Derived(f'pairDistHist{species}', hists, 'dataframe'),
            Derived(f'pairDistRdf{species}', densities, 'dataframe'),
            Derived(f'pairDistT{species}', series, 'dataframe'),
        )


# ---------------------------------------------------------------------------
# Drivers
# ---------------------------------------------------------------------------


SaveDirs = tuple[Pathish | None, Pathish | None, Pathish | None]


def reduce_stamps(
    stamp_files: Sequence[tuple[str]],
    lineage: PrimitiveLineageT,
    save_to: SaveDirs = (None, None, None),
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Combine the stamps of one space into whole and ensemble stamps.

    Parameters
    ----------
    stamp_files : sequence of tuple of str
        The stamp CSV files, each path in a 1-tuple, as
        :func:`~polyphys.manage.utils.sort_filenames` returns them.
    lineage : {'segment', 'whole'}
        The lineage of the files.
    save_to : tuple of three paths or None, default (None, None, None)
        The ``wholeSim``, ``ens``, and ``ensAvg`` directories; ``None`` skips
        a stage's file. For ``'segment'`` stamps the combined segment
        stamps go to the first, the whole stamps to the second, and the
        ensemble stamps to the third; for ``'whole'`` stamps the whole
        stamps go to the second and the ensemble stamps to the third.

    Returns
    -------
    whole_stamps : pandas.DataFrame
        One row per whole.
    ensemble_stamps : pandas.DataFrame
        One row per ensemble.

    Raises
    ------
    ValueError
        As :func:`~polyphys.manage.organizer.children_stamps` and
        :func:`~polyphys.manage.organizer.parents_stamps`.

    Notes
    -----
    Segment stamps combine with
    :func:`~polyphys.manage.organizer.children_stamps`, then roll up once
    with :func:`~polyphys.manage.organizer.parents_stamps` into whole
    stamps; whole stamps combine directly. Either way the whole stamps roll
    up once more into ensemble stamps. A ``polyphys_version`` column, the
    version of PolyPhys that probed each artifact, is kept, and each parent
    row lists the distinct versions of its children, as
    :func:`~polyphys.manage.organizer.parents_stamps` describes. Time and
    space are :math:`O(n_\\mathrm{files}\\, n_\\mathrm{columns})`.

    Examples
    --------
    .. code-block:: python

        whole_stamps, ensemble_stamps = reduce_stamps(
            [(path,) for path in sorted(stamp_paths)], 'whole')

    .. versionadded:: 0.6.0
    """
    whole_dir, ens_dir, ens_avg_dir = save_to
    if lineage == 'segment':
        segment_stamps = organizer.children_stamps(
            list(stamp_files), 'segment', save_to=whole_dir)
        whole_stamps = organizer.parents_stamps(
            segment_stamps, 'segment', save_to=ens_dir)
    else:
        whole_stamps = organizer.children_stamps(
            list(stamp_files), 'whole', save_to=ens_dir)
    ensemble_stamps = organizer.parents_stamps(
        whole_stamps, 'whole', save_to=ens_avg_dir)
    return whole_stamps, ensemble_stamps


def reduce_space(
    input_database: Pathish,
    spec: ProjectSpec,
    table: _spec.AnalysisTable,
    *,
    hierarchy: str | None = None,
    density: DensityKernel | None = None,
    save: bool = True,
) -> dict[str, dict[str, np.ndarray | pd.DataFrame]]:
    """
    Reduce every property of a table over one space of probe artifacts.

    Parameters
    ----------
    input_database : path-like
        The probe directory of the space,
        ``<root>/probes/<prefix>-<group>-probe``; it may hold a glob, as the
        research code's drivers pass it.
    spec : ProjectSpec
        The study's spec: its parser, topology, and species sizes.
    table : ~polyphys.spec.AnalysisTable
        The group's analysis table.
    hierarchy : str, optional
        The glob, relative to `input_database`, that lists the artifact
        files; the default is ``<spec.hierarchy>/<spec.hierarchy>``, the
        research code's ``dir/file`` layout.
    density : DensityKernel, optional
        The volume-fraction kernel for :class:`LocalDensities`.
    save : bool, default True
        Write the stages' files under ``<root>/analysis/``, with each
        stage's provenance record; ``False`` returns the ensemble averages
        without writing anything.

    Returns
    -------
    dict of str to dict
        The ensemble averages by output property, then by ensemble name:
        a DataFrame for a ``'vector'`` or ``'dataframe'`` output, a dict of
        arrays for a ``'matrix'``, and the edges for a ``'bin_edge'``.

    Raises
    ------
    FileNotFoundError
        If the glob matches no file, or a property or its edge property
        matches no file, which for a plane map means no file of its name
        and none of the name with its plane's axes swapped; checked for
        every property before any directory is made.
    ValueError
        If the wholes of one ensemble hold different bin edges; if a
        histogram's edge files do not cover its wholes; if a hook returns
        an output name the table already produced; as the organizer and the
        hooks raise.

    Warns
    -----
    DeprecationWarning
        Once per call, when an output carries a normalizer, so that its
        ensemble average carries ``<property>-norm-sem``, which will be
        removed in 2.0.0 in favor of ``<property>-norm-err``.
    UserWarning
        When an ensemble's reference value is zero, or, for
        ``<property>-norm-sem``, when one whole is zero in the reference
        bin; see :class:`Derived`.

    Notes
    -----
    For each property in turn: its files are selected by their last name
    token, wholes are built (for the ``'segment'`` lineage with
    :func:`~polyphys.manage.organizer.whole_from_segments`, written to
    ``wholeSim``; else with
    :func:`~polyphys.manage.organizer.whole_from_file`), the edges are
    loaded and checked, the post-hook is applied, and every returned
    artifact goes through :func:`~polyphys.manage.organizer.ensemble` and
    :func:`~polyphys.manage.organizer.ensemble_avg`, or their long-form
    counterparts for ``'dataframe'`` wholes. With `save`, each stage
    directory gets its provenance record from
    :func:`~polyphys.manage.organizer.write_provenance` as soon as it is
    made or reused, before any artifact is written: the version of
    PolyPhys that reduced the space.

    A ``'matrix'`` property named ``<ab>Hist<species>``, as
    :func:`~polyphys.spec.histogram_2d` builds it, is the map of the plane
    ``ab`` of two distinct Cartesian axes, with rows along ``a`` and
    columns along ``b``. It is read from the files of that name. A whole
    without such a file is read from its ``<ba>Hist<species>`` files, the
    same map with rows along ``b``, and its last two axes are swapped,
    without a warning; each whole is resolved on its own, so a space may
    hold both names. The wholes, the ensembles, and the ensemble averages
    carry the name the table asks for, and with `save` a ``'segment'``
    table's ``wholeSim`` files do too.

    With `table.stamps`, the stamps are
    combined first by :func:`reduce_stamps`; their ``polyphys_version``
    column, when the probe wrote one, is the version that probed each
    row. One property's wholes are in memory at a time, so peak memory is
    the largest property's ``n_wholes`` wholes plus its ensembles; time is
    :math:`O(n_\\mathrm{files}\\, n_\\mathrm{frames})` per property plus the
    hook's.

    Examples
    --------
    Two replicates of one state point of the ``ChainCyl`` study, written
    as wholes and reduced without saving:

    >>> import tempfile
    >>> import numpy as np
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> from polyphys.spec import AnalysisTable, ProjectSpec, tseries
    >>> spec = ProjectSpec(
    ...     parser=ChainCyl, group='bug', divisor=0.025,
    ...     crowder_attr='phi_bulk_c',
    ...     physical_attrs=('space',), species_sizes={'Mon': 'dmon'},
    ...     tseries_properties=('gyrTMon',))
    >>> stem = 'N20r5.5lz25.0ac1.0nc100dt0.005bdump1000adump5000'
    >>> root = tempfile.mkdtemp()
    >>> np.save(f'{root}/{stem}ens1-bug-gyrTMon.npy', np.array([1.0, 2.0]))
    >>> np.save(f'{root}/{stem}ens2-bug-gyrTMon.npy', np.array([3.0, 6.0]))
    >>> table = AnalysisTable('bug', 'whole', False, (tseries('gyrT', 'Mon'),))
    >>> averages = reduce_space(root, spec, table, hierarchy='*', save=False)
    >>> averages['gyrTMon'][stem]
       gyrTMon-mean  gyrTMon-var  gyrTMon-sem
    0           2.0          2.0          1.0
    1           4.0          8.0          2.0

    .. versionadded:: 0.6.0
    .. versionchanged:: 1.1.0
       With `save`, each stage directory gets its provenance record. A
       normalized profile also carries ``<property>-norm-err``; writing
       ``<property>-norm-sem`` warns with :exc:`DeprecationWarning`. A
       plane map is also read, transposed, from the files named with its
       plane's axes swapped.
    """
    parser = spec.parser
    group = table.group
    if hierarchy is None:
        hierarchy = f'{spec.hierarchy}/{spec.hierarchy}'
    pattern = os.path.join(os.fspath(input_database), hierarchy)
    observations = sorted(glob.glob(pattern))
    if not observations:
        raise FileNotFoundError(f"No file matches '{pattern}'.")
    logger.info("Reducing %d files of group '%s' under '%s'.",
                len(observations), group, pattern)

    # Select every property's files first, so that a property without
    # files, such as a typo, raises before any directory is made.
    for prop in table.properties:
        _select_map(observations, prop.prop, _swapped_plane(prop))
        if prop.edge_prop is not None:
            _select(observations, prop.edge_prop)

    whole_dir: str | None = None
    ens_dir: str | None = None
    ens_avg_dir: str | None = None
    if save:
        if table.lineage == 'segment':
            whole_dir = organizer.make_database(
                input_database, 'analysis', 'wholeSim', group)
        ens_dir = organizer.make_database(
            input_database, 'analysis', 'ens', group)
        ens_avg_dir = organizer.make_database(
            input_database, 'analysis', 'ensAvg', group)
        for stage_dir in (whole_dir, ens_dir, ens_avg_dir):
            if stage_dir is not None:
                organizer.write_provenance(stage_dir)

    if table.stamps:
        stamp_files = _select(observations, 'stamps', ext='csv')
        reduce_stamps(stamp_files, table.lineage,
                      save_to=(whole_dir, ens_dir, ens_avg_dir))

    results: dict[str, dict[str, np.ndarray | pd.DataFrame]] = {}
    warned_norm_sem = False
    for prop in table.properties:
        logger.info("Reducing property '%s'.", prop.prop)
        wholes = _load_wholes(prop.prop, prop.relation, observations, parser,
                              group, table.lineage, whole_dir,
                              swapped=_swapped_plane(prop))
        edges: dict[str, np.ndarray] | None = None
        if prop.edge_prop is not None:
            edges = _load_wholes(prop.edge_prop, 'bin_edge', observations,
                                 parser, group, table.lineage, whole_dir)
            _check_edges(prop, wholes, edges, parser, group)
        infos = {name: parser(name, 'whole', group) for name in wholes}
        context = HookContext(prop, spec=spec, group=group, infos=infos,
                              edges=edges, density=density)
        if prop.post_hook is None:
            outputs: tuple[Derived, ...] = (
                Derived(prop.prop, wholes, prop.whole_type, edges),)
        else:
            outputs = prop.post_hook(wholes, context)
        for output in outputs:
            if output.name in results:
                raise ValueError(
                    f"'{prop.prop}': the output '{output.name}' is named "
                    f"more than once in the table; it would overwrite an "
                    f"earlier one.")
            if whole_dir is not None and output.name != prop.prop:
                for whole_name, data in output.wholes.items():
                    organizer.save_artifact(
                        organizer.create_fullname(whole_name, group,
                                                  output.name),
                        data, whole_dir)
            if output.normalizer is not None and not warned_norm_sem:
                warnings.warn(
                    "The '<property>-norm-sem' column of a normalized "
                    "profile is deprecated since 1.1.0 and will be removed "
                    "in 2.0.0; use '<property>-norm-err', the error of "
                    "'<property>-norm'.",
                    DeprecationWarning, stacklevel=2,
                )
                warned_norm_sem = True
            results[output.name] = _reduce_output(
                output, parser, group, ens_dir, ens_avg_dir)
    return results


def space_tseries_from_spec(
    input_database: Pathish,
    spec: ProjectSpec,
    prop: PropertyT,
    *,
    group: GroupT | None = None,
    round_to: int = 3,
    save: bool = False,
) -> pd.DataFrame:
    """
    Stack the ensemble-averaged time series of one property over a space,
    with the columns and the rounding step the study's spec declares.

    The spec supplies every study choice of
    :func:`~polyphys.manage.organizer.space_tseries`: the parser, the
    ``ensemble_long`` glob prefix (`spec.hierarchy`), the attributes that
    become columns (`spec.physical_attrs`), the rounding step
    :math:`\\Delta` of the bulk volume fraction of crowders
    :math:`\\phi_c` (`spec.divisor`), and the parser attribute that holds
    :math:`\\phi_c` (`spec.crowder_attr`). No study default is taken from
    the library.

    Parameters
    ----------
    input_database : path-like
        The ``ensAvg`` directory of the space, which holds the files
        ``<ensemble_long>-<group>-<prop>-ensAvg.csv``.
    spec : ~polyphys.spec.ProjectSpec
        The study's spec.
    prop : str
        The property, such as ``'gyrTMon'``.
    group : str, optional
        The particle group of the files; the default is the polymer group,
        `spec.group`.
    round_to : int, default 3
        The number of decimal places of the rounded :math:`\\phi_c`.
    save : bool, default False
        Also write the table to ``<space>-<group>-<prop>-space.csv`` in the
        ``analysis`` phase's ``space`` directory next to `input_database`,
        after the directory's provenance record, as
        :func:`~polyphys.manage.organizer.write_provenance` writes it.

    Returns
    -------
    pandas.DataFrame
        The table of
        :func:`~polyphys.manage.organizer.space_tseries`: each file's
        columns, ``t_index``, ``time``, one column per physical attribute,
        a `spec.crowder_attr` column, and ``phi_bulk_c_round``.

    Notes
    -----
    The cost is that of
    :func:`~polyphys.manage.organizer.space_tseries`:
    :math:`O(n_\\mathrm{rows}\\, n_\\mathrm{cols})` time and memory for the
    rows and columns of the result.

    Examples
    --------
    The spec's step of 0.1 rounds :math:`\\phi_c \\approx 0.0123` of this
    state point to 0.0:

    >>> import tempfile
    >>> import pandas as pd
    >>> from pathlib import Path
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> from polyphys.spec import ProjectSpec
    >>> spec = ProjectSpec(
    ...     parser=ChainCyl, group='bug', divisor=0.1,
    ...     crowder_attr='phi_bulk_c', physical_attrs=('nmon',),
    ...     species_sizes={'Mon': 'dmon'}, tseries_properties=('gyrTMon',))
    >>> database = Path(tempfile.mkdtemp()) / 'analysis' / 'N20-bug-ensAvg'
    >>> database.mkdir(parents=True)
    >>> state = 'N20r5.5lz25.0ac1.0nc100dt0.005bdump1000adump5000'
    >>> pd.DataFrame({'gyrTMon-mean': [1.0, 2.0]}).to_csv(
    ...     database / f'{state}-bug-gyrTMon-ensAvg.csv', index=False)
    >>> space = space_tseries_from_spec(database, spec, 'gyrTMon')
    >>> space[['time', 'gyrTMon-mean', 'nmon', 'phi_bulk_c_round']]
       time  gyrTMon-mean  nmon  phi_bulk_c_round
    0   0.0           1.0    20               0.0
    1   5.0           2.0    20               0.0

    .. versionadded:: 0.9.0
    .. versionchanged:: 1.1.0
       With `save`, the ``space`` directory also gets its provenance
       record.
    """
    return organizer.space_tseries(
        os.path.join(os.fspath(input_database), ''), prop, spec.parser,
        spec.hierarchy, list(spec.physical_attrs),
        spec.group if group is None else group,
        divisor=spec.divisor, round_to=round_to, is_save=save,
        crowder_attr=spec.crowder_attr)


def space_hists_from_spec(
    input_database: Pathish,
    spec: ProjectSpec,
    prop: PropertyT,
    *,
    group: GroupT | None = None,
    bin_center: np.ndarray | None = None,
    normalize: bool = False,
    round_to: int = 3,
    save: bool = False,
) -> pd.DataFrame:
    """
    Stack the ensemble-averaged histograms of one property over a space,
    with the columns and the rounding step the study's spec declares.

    The spec supplies every study choice of
    :func:`~polyphys.manage.organizer.space_hists`, as
    :func:`space_tseries_from_spec` describes; no study default is taken
    from the library.

    Parameters
    ----------
    input_database : path-like
        The ``ensAvg`` directory of the space, which holds the files
        ``<ensemble_long>-<group>-<prop>-ensAvg.csv``.
    spec : ~polyphys.spec.ProjectSpec
        The study's spec.
    prop : str
        The property, such as ``'rHistCrd'``.
    group : str, optional
        The particle group of the files; the default is the polymer group,
        `spec.group`. A histogram of the crowders is in the ``'all'``
        group.
    bin_center : numpy.ndarray, optional
        The bin centers, shape ``(n_bins,)``; otherwise each file must hold
        a ``bin_center`` column.
    normalize : bool, default False
        Add ``<prop>-norm``, each file's ``<prop>-mean`` divided by its sum.
    round_to : int, default 3
        The number of decimal places of the rounded :math:`\\phi_c`.
    save : bool, default False
        Also write the table to ``<space>-<group>-<prop>-space.csv`` in the
        ``analysis`` phase's ``space`` directory next to `input_database`,
        after the directory's provenance record, as
        :func:`~polyphys.manage.organizer.write_provenance` writes it.

    Returns
    -------
    pandas.DataFrame
        The table of :func:`~polyphys.manage.organizer.space_hists`: each
        file's columns, one column per physical attribute, a
        `spec.crowder_attr` column, and ``phi_bulk_c_round``.

    Warns
    -----
    UserWarning
        If `normalize` is true and a histogram sums to zero, as
        :func:`~polyphys.manage.organizer.space_hists` warns.

    Notes
    -----
    The cost is that of :func:`~polyphys.manage.organizer.space_hists`:
    :math:`O(n_\\mathrm{rows}\\, n_\\mathrm{cols})` time and memory.

    Examples
    --------
    >>> import tempfile
    >>> import numpy as np
    >>> import pandas as pd
    >>> from pathlib import Path
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> from polyphys.spec import ProjectSpec
    >>> spec = ProjectSpec(
    ...     parser=ChainCyl, group='bug', divisor=0.1,
    ...     crowder_attr='phi_bulk_c', physical_attrs=('nmon',),
    ...     species_sizes={'Mon': 'dmon'}, tseries_properties=())
    >>> database = Path(tempfile.mkdtemp()) / 'analysis' / 'N20-all-ensAvg'
    >>> database.mkdir(parents=True)
    >>> state = 'N20r5.5lz25.0ac1.0nc100dt0.005bdump1000adump5000'
    >>> pd.DataFrame({'rHistMon-mean': [1.0, 3.0]}).to_csv(
    ...     database / f'{state}-all-rHistMon-ensAvg.csv', index=False)
    >>> space = space_hists_from_spec(
    ...     database, spec, 'rHistMon', group='all',
    ...     bin_center=np.array([0.5, 1.5]), normalize=True)
    >>> space[['bin_center', 'rHistMon-norm', 'phi_bulk_c_round']]
       bin_center  rHistMon-norm  phi_bulk_c_round
    0         0.5           0.25               0.0
    1         1.5           0.75               0.0

    .. versionadded:: 0.9.0
    .. versionchanged:: 1.1.0
       With `save`, the ``space`` directory also gets its provenance
       record.
    """
    return organizer.space_hists(
        os.path.join(os.fspath(input_database), ''), prop, spec.parser,
        spec.hierarchy, list(spec.physical_attrs),
        spec.group if group is None else group,
        bin_center=bin_center, normalize=normalize, divisor=spec.divisor,
        round_to=round_to, is_save=save, crowder_attr=spec.crowder_attr)


def equilibrium_wholes(
    ens_database: Pathish,
    properties: Mapping[PropertyT, str],
    whole_stamps: pd.DataFrame,
    *,
    method: PlateauMethod = 'lee',
    topology: str | None = None,
) -> pd.DataFrame:
    """
    The equilibrium value of each whole's time series, with its error,
    beside the whole's stamps.

    For each property, every ensemble file of the ``ens`` stage is read
    once, and each of its columns, one whole's time series, is reduced to
    its time average, its variance, and the blocked standard error of the
    average. The results of all the properties are merged with
    `whole_stamps` on ``whole``, one row per whole: the table the
    research code's ``equilibrium_wholes`` built for the ``allInOne``
    phase.

    Parameters
    ----------
    ens_database : path-like
        The ``ens`` directory of one space and group,
        ``<root>/analysis/<prefix>-<group>-ens``, whose
        ``<ensemble_long>-<group>-<property>.csv`` files
        :func:`reduce_space` wrote.
    properties : mapping of str to str
        The time-series property of each ensemble file, mapped to its
        output name: ``{'gyrTMon': 'gyrMon'}`` reads the ``-gyrTMon.csv``
        files and writes ``gyrMon-mean``, ``gyrMon-var``, and
        ``gyrMon-sem``.
    whole_stamps : pandas.DataFrame
        The stamps of the space's wholes, one row per whole, with a
        ``whole`` column: the first result of :func:`reduce_stamps`.
    method : {'lee', 'sem_err'}, default 'lee'
        The plateau rule of :func:`~polyphys.analyze.stats.sem_blocked`;
        ``'lee'`` is the published rule.
    topology : str, optional
        Appended to each whole's name as ``.<topology>`` before the merge,
        for stamps that the probe phase keyed by the whole's file name,
        such as ``...ens1.ring``; the ensemble files name a whole without
        it.

    Returns
    -------
    pandas.DataFrame
        `whole_stamps` followed by, for each property in the order of
        `properties`, the columns ``<output>-mean``, ``<output>-var``, and
        ``<output>-sem``, with the rows in the order of `whole_stamps`.

    Raises
    ------
    FileNotFoundError
        If `ens_database` holds no CSV file, or a property matches none.
    ValueError
        If `whole_stamps` has no ``whole`` column or lists a whole twice;
        if two properties share an output name; if the wholes of a
        property's files differ from those of the stamps, which names the
        wholes on each side; or as
        :func:`~polyphys.analyze.stats.block_average` raises for a series
        that is too short or holds NaN.

    Warns
    -----
    RuntimeWarning
        As :func:`~polyphys.analyze.stats.select_plateau`: when a whole's
        series is too short for its correlation time, its ``-sem`` is NaN
        or unreliable.

    Notes
    -----
    ``-mean`` is the time average over the frames, ``-var`` the sample
    variance of the frames (``ddof = 1``), and ``-sem`` the standard error
    of the time average by block averaging, which accounts for the
    correlation between consecutive frames of one run (Flyvbjerg and
    Petersen, 1989; the plateau rule of Lee et al., 2011; both in
    :mod:`polyphys.analyze.stats`). A constant series has a ``-sem`` of 0.
    Blocking applies within a whole only: the wholes of an ensemble are
    independent runs, so :func:`~polyphys.manage.organizer.ensemble_avg`
    keeps the plain standard error across them. The research code took
    ``-sem`` as the per-frame standard error, which the blocked one
    exceeds by about :math:`\\sqrt{s}` for a statistical inefficiency
    :math:`s`, and its ``-var`` as the population variance.

    With :math:`n_\\mathrm{frames}` the frames of the longest series and
    :math:`n_\\mathrm{wholes}` the wholes of the space, time is
    :math:`O(n_\\mathrm{wholes}\\, n_\\mathrm{frames})` per property, and
    space is one ensemble file at a time plus a ``float64`` copy of it.

    Examples
    --------
    Two wholes of one ensemble whose series alternate between two values,
    so their time averages are exact and the blocked error vanishes at a
    block size of two frames:

    >>> import tempfile
    >>> import numpy as np
    >>> import pandas as pd
    >>> stem = 'N20r5.5lz25.0ac1.0nc100dt0.005bdump1000adump5000'
    >>> wholes = [f'{stem}ens1', f'{stem}ens2']
    >>> root = tempfile.mkdtemp()
    >>> pd.DataFrame({wholes[0]: np.tile([0.0, 2.0], 2048),
    ...               wholes[1]: np.tile([1.0, 3.0], 2048)}
    ...              ).to_csv(f'{root}/{stem}-bug-gyrTMon.csv', index=False)
    >>> stamps = pd.DataFrame({'whole': wholes, 'n_frames': [4096, 4096]})
    >>> table = equilibrium_wholes(root, {'gyrTMon': 'gyrMon'}, stamps)
    >>> table.drop(columns='whole').round(3)
       n_frames  gyrMon-mean  gyrMon-var  gyrMon-sem
    0      4096          1.0         1.0         0.0
    1      4096          2.0         1.0         0.0

    .. versionadded:: 0.6.0
    """
    if 'whole' not in whole_stamps.columns:
        raise ValueError("whole_stamps needs a 'whole' column.")
    expected = whole_stamps['whole'].astype(str).to_list()
    repeated_wholes = sorted({w for w in expected if expected.count(w) > 1})
    if repeated_wholes:
        raise ValueError(
            f"whole_stamps lists wholes more than once: {repeated_wholes}."
        )
    outputs = list(properties.values())
    repeated = sorted({out for out in outputs if outputs.count(out) > 1})
    if repeated:
        raise ValueError(f"Output names given more than once: {repeated}.")
    pattern = os.path.join(os.fspath(ens_database), '*.csv')
    observations = sorted(glob.glob(pattern))
    if not observations:
        raise FileNotFoundError(f"No file matches '{pattern}'.")
    suffix = '' if topology is None else f'.{topology}'

    frames: list[pd.DataFrame] = []
    for prop, output in properties.items():
        logger.info("Reducing the time series of '%s' to '%s'.", prop,
                    output)
        parts: list[pd.DataFrame] = []
        for (path,) in _select(observations, prop, ext='csv'):
            ensemble = pd.read_csv(path)
            values = ensemble.to_numpy(dtype=np.float64)
            parts.append(pd.DataFrame({
                f'{output}-mean': values.mean(axis=0),
                f'{output}-var': values.var(axis=0, ddof=1),
                f'{output}-sem': _blocked_errors(values, method),
            }, index=[f'{name}{suffix}' for name in ensemble.columns]))
        measured = pd.concat(parts)
        _check_wholes(prop, list(measured.index), expected)
        frames.append(measured.loc[expected])
    combined = pd.concat(frames, axis=1)
    combined.index = whole_stamps.index
    return pd.concat([whole_stamps, combined], axis=1)


def all_in_one_wholes(
    ens_databases: Iterable[Pathish],
    spec: ProjectSpec,
    properties: Mapping[PropertyT, str] | None = None,
    *,
    group: GroupT | None = None,
    method: PlateauMethod = 'lee',
    topology: str | None = None,
    round_to: int = 3,
    save_to: Pathish | None = None,
) -> pd.DataFrame:
    """
    Build a study's ``allInOne`` table of one row per whole over several
    spaces, and save it when asked.

    For each space, the whole stamps in its ``ens`` directory are read and
    passed to :func:`equilibrium_wholes`, which reduces every whole's time
    series to its time average, its variance, and the blocked standard
    error of the average. The tables of the spaces are concatenated in the
    order given, and a ``phi_bulk_c_round`` column is added: the bulk
    volume fraction of crowders :math:`\\phi_c` (dimensionless) that the
    stamps hold in the `spec.crowder_attr` column, rounded to the nearest
    multiple of the step :math:`\\Delta` (`spec.divisor`) with
    :func:`~polyphys.manage.utils.round_to_multiple`, as
    :func:`space_tseries_from_spec` does.

    Parameters
    ----------
    ens_databases : iterable of path-like
        The ``ens`` directories, one per space:
        ``<root>/analysis/<space>-<group>-ens``, each with the files of
        :func:`equilibrium_wholes` and exactly one whole stamps file,
        ``<space>-<group>-stamps-whole.csv``, as :func:`reduce_stamps`
        writes it. A single path is rejected, not read as a list of one.
    spec : ~polyphys.spec.ProjectSpec
        The study's spec.
    properties : mapping of str to str, optional
        The time-series property of each ensemble file, mapped to its
        output name, as in :func:`equilibrium_wholes`. By default the
        properties are `spec.tseries_properties`, and each output name is
        the property with its last ``T`` dropped: ``gyrTMon`` gives
        ``gyrMon``.
    group : str, optional
        The particle group of the stamps files; the default is the polymer
        group, `spec.group`.
    method : {'lee', 'sem_err'}, default 'lee'
        The plateau rule of :func:`~polyphys.analyze.stats.sem_blocked`;
        ``'lee'`` is the published rule.
    topology : str, optional
        Appended to each whole's name as ``.<topology>`` before the merge
        with the stamps, as in :func:`equilibrium_wholes`.
    round_to : int, default 3
        The number of decimal places of the rounded :math:`\\phi_c`.
    save_to : path-like, optional
        An existing directory. By default nothing is written. With a
        directory, its provenance record is written first, as
        :func:`~polyphys.manage.organizer.write_provenance` writes it, and
        then the table, as
        ``allInOne-<spec.name>-<group>-equilProps-whole.csv``; a file of
        that name is overwritten.

    Returns
    -------
    pandas.DataFrame
        One row per whole, the spaces in the order of `ens_databases` and
        the wholes of a space in the order of its stamps, with a fresh
        ``0..n-1`` index. The columns are those of the stamps; then, for
        each property in the order of `properties`, ``<output>-mean``,
        ``<output>-var``, and ``<output>-sem``; then ``phi_bulk_c_round``.

    Raises
    ------
    TypeError
        If `ens_databases` is a single path.
    FileNotFoundError
        If a directory holds no whole stamps file of `group`, which names
        the directory; if `save_to` is not an existing directory; or as
        :func:`equilibrium_wholes` raises.
    ValueError
        If `ens_databases` is empty; if there is no property to reduce; if
        `properties` is not given and a name in `spec.tseries_properties`
        holds no ``T``; if a directory holds more than one whole stamps
        file of `group`, which names the directory; if a stamps file has
        no `spec.crowder_attr` column, which names the column; if a whole
        is in the stamps of two spaces; or as :func:`equilibrium_wholes`
        raises.

    Warns
    -----
    RuntimeWarning
        As :func:`equilibrium_wholes`, for a series too short for its
        correlation time.
    UserWarning
        As :func:`~polyphys.manage.organizer.write_provenance`, when
        `save_to` holds a record of another version.

    Notes
    -----
    ``-mean``, ``-var``, and ``-sem`` are those of
    :func:`equilibrium_wholes`: the time average, the sample variance of
    the frames (``ddof = 1``), and the blocked standard error of the time
    average. This function changes no estimator.

    The default output names assume each name in `spec.tseries_properties`
    is ``<name>T<Species>`` with a species label that holds no ``T``; give
    `properties` for any other name.

    The stamps' columns are kept as they are, the ``polyphys_version``
    column among them: the version of PolyPhys that probed each whole. No
    column is added for the version that builds the table; with `save_to`
    the directory's provenance record names it. When the stamps of the
    spaces differ in their columns, a column takes the place of its first
    appearance and is NaN in the rows of a space whose stamps lack it. A
    stamps column named ``phi_bulk_c_round`` is replaced. The stamps are
    read as they are: a crowder attribute under another name, as in stamps
    the research code wrote, is not renamed.

    Every stamps file is read and checked before any time series is
    reduced. With :math:`n_\\mathrm{frames}` the frames of the longest
    series, time is the sum of :func:`equilibrium_wholes` over the spaces,
    :math:`O(n_\\mathrm{wholes}\\, n_\\mathrm{frames})` per property and
    space. Peak memory is one ensemble file with its ``float64`` copy, plus
    the stamps and the table, :math:`O(W (A + 3 P))` for :math:`W` wholes
    in all, :math:`A` stamps columns, and :math:`P` properties.

    Examples
    --------
    Two spaces of one whole each, with 100 crowders of size 1 and of size
    2. Each series alternates between two values, so its time average is
    exact and its blocked error vanishes; :math:`\\phi_c \\approx 0.0165`
    of the first whole rounds to 0.02 on the spec's step of 0.01:

    >>> import tempfile
    >>> import numpy as np
    >>> import pandas as pd
    >>> from pathlib import Path
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> from polyphys.spec import ProjectSpec
    >>> spec = ProjectSpec(
    ...     parser=ChainCyl, group='bug', divisor=0.01,
    ...     crowder_attr='phi_bulk_c', physical_attrs=('nmon',),
    ...     species_sizes={'Mon': 'dmon'}, tseries_properties=('gyrTMon',))
    >>> root = Path(tempfile.mkdtemp()) / 'analysis'
    >>> databases = []
    >>> for dcrowd, low in ((1.0, 0.0), (2.0, 1.0)):
    ...     stem = f'N20r5.5lz25.0ac{dcrowd}nc100dt0.005bdump1000adump5000'
    ...     whole = f'{stem}ens1'
    ...     space = ChainCyl(whole, 'whole', 'bug').space
    ...     database = root / f'{space}-bug-ens'
    ...     database.mkdir(parents=True)
    ...     pd.DataFrame({whole: np.tile([low, low + 2.0], 128)}).to_csv(
    ...         database / f'{stem}-bug-gyrTMon.csv', index=False)
    ...     pd.DataFrame({
    ...         'whole': [whole],
    ...         'phi_bulk_c': [ChainCyl(whole, 'whole', 'bug').phi_bulk_c],
    ...     }).to_csv(database / f'{space}-bug-stamps-whole.csv',
    ...               index=False)
    ...     databases.append(database)
    >>> table = all_in_one_wholes(databases, spec)
    >>> table.drop(columns='whole').round(4)
       phi_bulk_c  gyrMon-mean  gyrMon-var  gyrMon-sem  phi_bulk_c_round
    0      0.0165          1.0      1.0039         0.0              0.02
    1      0.1667          2.0      1.0039         0.0              0.17

    .. versionadded:: 1.1.0
    """
    if isinstance(ens_databases, (str, bytes, os.PathLike)):
        raise TypeError(
            "ens_databases must be an iterable of 'ens' directories, one "
            f"per space, not the single path {ens_databases!r}."
        )
    databases = [os.fspath(database) for database in ens_databases]
    if not databases:
        raise ValueError("ens_databases names no 'ens' directory.")
    if properties is None:
        properties = _outputs_without_last_t(spec.tseries_properties)
    if not properties:
        raise ValueError(
            "There is no property to reduce: give 'properties', or a spec "
            "whose 'tseries_properties' is not empty."
        )
    if save_to is not None and not os.path.isdir(save_to):
        raise FileNotFoundError(
            f"save_to is not an existing directory: '{os.fspath(save_to)}'."
        )
    group = spec.group if group is None else group
    crowder_attr = spec.crowder_attr

    all_stamps: list[pd.DataFrame] = []
    seen: dict[str, str] = {}
    for database in databases:
        stamps_name = f'*-{group}-stamps-whole.csv'
        found = sorted(glob.glob(
            os.path.join(glob.escape(database), stamps_name)))
        if not found:
            raise FileNotFoundError(
                f"No whole stamps file '{stamps_name}' in '{database}'."
            )
        if len(found) > 1:
            raise ValueError(
                f"More than one whole stamps file '{stamps_name}' in "
                f"'{database}': "
                f"{[os.path.basename(path) for path in found]}."
            )
        stamps = pd.read_csv(found[0])
        if crowder_attr not in stamps.columns:
            raise ValueError(
                f"The whole stamps '{found[0]}' have no '{crowder_attr}' "
                "column, the spec's crowder_attr."
            )
        if 'whole' in stamps.columns:
            for whole in stamps['whole'].astype(str):
                if whole in seen and seen[whole] != found[0]:
                    raise ValueError(
                        f"The whole '{whole}' is in the stamps of two "
                        f"spaces: '{seen[whole]}' and '{found[0]}'."
                    )
                seen[whole] = found[0]
        all_stamps.append(stamps)

    table = pd.concat(
        [equilibrium_wholes(database, properties, stamps, method=method,
                            topology=topology)
         for database, stamps in zip(databases, all_stamps)],
        ignore_index=True)
    measured = [f'{output}-{measure}' for output in properties.values()
                for measure in ('mean', 'var', 'sem')]
    kept = [column for column in table.columns
            if column not in measured and column != 'phi_bulk_c_round']
    table = table[kept + measured]
    table['phi_bulk_c_round'] = table[crowder_attr].apply(
        lambda phi: round_to_multiple(phi, spec.divisor, round_to))
    if save_to is not None:
        organizer.write_provenance(save_to)
        organizer.save_artifact(
            f'allInOne-{spec.name}-{group}-equilProps-whole', table,
            os.fspath(save_to))
    return table


# ---------------------------------------------------------------------------
# Private helpers
# ---------------------------------------------------------------------------


def _outputs_without_last_t(
    properties: Sequence[PropertyT],
) -> dict[PropertyT, str]:
    """
    Map each time-series property to its name without its last ``T``, as
    ``gyrTMon`` to ``gyrMon``; a name without a ``T`` raises ``ValueError``.
    """
    outputs: dict[PropertyT, str] = {}
    for prop in properties:
        head, found, tail = prop.rpartition('T')
        if not found:
            raise ValueError(
                f"The property '{prop}' holds no 'T' to drop for its "
                "output name; give 'properties' as a mapping of each "
                "property to its output name."
            )
        outputs[prop] = head + tail
    return outputs


def _check_whole_type(whole_type: str) -> None:
    """Raise ``ValueError`` unless `whole_type` is a known whole type."""
    if whole_type not in ('vector', 'matrix', 'bin_edge', 'dataframe'):
        raise ValueError(
            "whole_type must be 'vector', 'matrix', 'bin_edge', or "
            f"'dataframe', not '{whole_type}'."
        )


def _natural_key(path: str) -> list[str | int]:
    """
    The sort key that orders a file name's digit runs as numbers, so
    ``j2`` comes before ``j10``.
    """
    return [int(token) if token.isdigit() else token
            for token in re.split(r'(\d+)', os.path.basename(path))]


def _select(
    observations: Sequence[str], prop: str, ext: str = 'npy'
) -> list[tuple[str]]:
    """
    The files of property `prop` among `observations`, as 1-tuples in
    natural order of their names.

    A file belongs to `prop` when its name ends in ``-<prop>.<ext>`` (a
    whole) or ``.<prop>.<ext>`` (a segment), so ``gyrTMon`` never matches
    ``xgyrTMon``. Raises ``FileNotFoundError`` when nothing matches.
    :func:`~polyphys.manage.utils.sort_filenames` is not used because it
    reads a name's stem up to its first dot, which a keyword value such as
    ``dt0.005`` holds.
    """
    suffixes = (f'-{prop}.{ext}', f'.{prop}.{ext}')
    matches = [path for path in observations if path.endswith(suffixes)]
    if not matches:
        raise FileNotFoundError(
            f"No file of property '{prop}': none of the {len(observations)}"
            f" files ends in '{suffixes[0]}' or '{suffixes[1]}'."
        )
    return [(path,) for path in sorted(matches, key=_natural_key)]


def _swapped_plane(prop: _spec.PropertySpec) -> str | None:
    """
    The name of the plane map `prop` with its plane's axes swapped, such as
    ``xzHistMon`` for ``zxHistMon``; ``None`` when `prop` is not a
    ``'matrix'`` property named ``<ab>Hist<species>`` for two distinct
    Cartesian axes ``a`` and ``b``.
    """
    if prop.whole_type != 'matrix':
        return None
    match = re.fullmatch(r'([xyz])([xyz])(Hist.*)', prop.prop)
    if match is None or match[1] == match[2]:
        return None
    return f'{match[2]}{match[1]}{match[3]}'


def _select_map(
    observations: Sequence[str], prop: str, swapped: str | None
) -> tuple[list[tuple[str]], list[tuple[str]]]:
    """
    The files of property `prop` and, with `swapped`, the files of the
    same plane map named with its axes swapped, each as :func:`_select`
    returns them.

    Raises ``FileNotFoundError`` when no file has either name; without
    `swapped`, as :func:`_select` does.
    """
    if swapped is None:
        return _select(observations, prop), []
    try:
        exact = _select(observations, prop)
    except FileNotFoundError:
        exact = []
    try:
        other = _select(observations, swapped)
    except FileNotFoundError:
        other = []
    if not exact and not other:
        raise FileNotFoundError(
            f"No file of property '{prop}' or of '{swapped}', the same map "
            f"transposed, among the {len(observations)} files."
        )
    return exact, other


def _load_wholes(
    prop: str,
    relation: WholeRelationT,
    observations: Sequence[str],
    parser: type[ParserBase],
    group: GroupT,
    lineage: PrimitiveLineageT,
    whole_dir: str | None,
    swapped: str | None = None,
) -> dict[str, np.ndarray]:
    """
    Build the wholes of `prop` from its segment or whole files.

    With `swapped`, the name of the same plane map with its axes swapped,
    a whole without a file of `prop` is built from its `swapped` files and
    its last two axes are swapped, so that it has rows along the first axis
    of `prop`'s plane; a whole with files of both names is built from the
    files of `prop`. The wholes are then in natural order of their names.
    """
    paths, other = _select_map(observations, prop, swapped)
    wholes: dict[str, np.ndarray] = {}
    if paths:
        wholes = _build_wholes(prop, relation, paths, parser, group, lineage,
                               whole_dir)
    other = [
        (path,) for (path,) in other
        if getattr(parser(path, lineage, group, ispath=True),
                   'whole') not in wholes]
    if not other or swapped is None:
        return wholes
    logger.info("Property '%s': %d files of '%s' are read transposed.",
                prop, len(other), swapped)
    transposed = _build_wholes(swapped, relation, other, parser, group,
                               lineage, None)
    for whole_name, data in transposed.items():
        wholes[whole_name] = np.swapaxes(data, -1, -2)
        if whole_dir is not None and lineage == 'segment':
            organizer.save_artifact(
                organizer.create_fullname(whole_name, group, prop),
                wholes[whole_name], whole_dir)
    return dict(sorted(wholes.items(),
                       key=lambda item: _natural_key(item[0])))


def _build_wholes(
    prop: str,
    relation: WholeRelationT,
    paths: Sequence[tuple[str]],
    parser: type[ParserBase],
    group: GroupT,
    lineage: PrimitiveLineageT,
    whole_dir: str | None,
) -> dict[str, np.ndarray]:
    """Build the wholes of `prop` from its segment or whole files `paths`."""
    if lineage == 'segment':
        return organizer.whole_from_segments(
            prop, paths, parser, group, relation, save_to=whole_dir)
    return organizer.whole_from_file(paths, parser, group)


def _check_edges(
    prop: _spec.PropertySpec,
    wholes: Mapping[str, np.ndarray],
    edges: Mapping[str, np.ndarray],
    parser: type[ParserBase],
    group: GroupT,
) -> None:
    """
    Raise ``ValueError`` unless every whole has edges and the wholes of each
    ensemble hold identical edges.
    """
    missing = sorted(set(wholes) - set(edges))
    if missing:
        raise ValueError(
            f"'{prop.prop}': no '{prop.edge_prop}' file for the wholes "
            f"{missing}."
        )
    first_of: dict[str, str] = {}
    for whole_name in wholes:
        ens_name = str(getattr(parser(whole_name, 'whole', group),
                               'ensemble_long'))
        reference = first_of.setdefault(ens_name, whole_name)
        if not np.array_equal(edges[reference], edges[whole_name]):
            raise ValueError(
                f"'{prop.prop}': the wholes '{reference}' and '{whole_name}'"
                f" of ensemble '{ens_name}' hold different bin edges."
            )


def _reduce_output(
    output: Derived,
    parser: type[ParserBase],
    group: GroupT,
    ens_dir: str | None,
    ens_avg_dir: str | None,
) -> dict[str, np.ndarray | pd.DataFrame]:
    """Build and save the ensembles and ensemble averages of one output."""
    if output.whole_type == 'dataframe':
        frames = {name: data for name, data in output.wholes.items()
                  if isinstance(data, pd.DataFrame)}
        if len(frames) != len(output.wholes):
            raise ValueError(
                f"'{output.name}': every 'dataframe' whole must be a "
                "pandas.DataFrame."
            )
        long_ensembles = _frame_ensembles(output.name, frames, parser, group,
                                          ens_dir)
        return {
            ens_name: _frame_ensemble_avg(output.name, long_frame,
                                          ens_name, group, ens_avg_dir)
            for ens_name, long_frame in long_ensembles.items()
        }
    ensembles = organizer.ensemble(
        output.name, output.wholes, parser, group, output.whole_type,
        whole_edges=(dict(output.edges) if output.edges is not None
                     else None),
        save_to=ens_dir,
    )
    if output.normalizer is None:
        averages = organizer.ensemble_avg(
            output.name, ensembles, group, _ENS_TYPES[output.whole_type],
            save_to=ens_avg_dir,
        )
        return dict(averages)
    # The normalized errors need the wholes and the average together, so
    # the columns are added before the average is saved.
    averages = organizer.ensemble_avg(
        output.name, ensembles, group, _ENS_TYPES[output.whole_type])
    normalized: dict[str, np.ndarray | pd.DataFrame] = {}
    for ens_name, average in averages.items():
        ensemble = cast(pd.DataFrame, ensembles[ens_name])
        frame = cast(pd.DataFrame, average)
        frame[f'{output.name}-norm-sem'] = _normalized_sem(
            output.name, ensemble, frame, output.normalizer, ens_name)
        frame[f'{output.name}-norm-err'] = _normalized_error(
            output.name, ensemble, frame, output.normalizer,
            output.norm_error, output.fold, ens_name)
        normalized[ens_name] = frame
        if ens_avg_dir is not None:
            organizer.save_artifact(
                organizer.create_fullname(ens_name, group,
                                          f'{output.name}-ensAvg'),
                frame, ens_avg_dir)
    return normalized


def _normalized_sem(
    prop: str,
    ensemble: pd.DataFrame,
    average: pd.DataFrame,
    normalizer: ProfileNormalizerT,
    ens_name: str,
) -> np.ndarray:
    """
    The standard error over the wholes of `ensemble` (one column per whole,
    after ``bin_center``) of each whole divided by its own value in the
    reference bin: bin 0 for ``'first'``, the last bin for ``'last'``, and
    the bin where ``<prop>-mean`` of `average` is largest for ``'max'``.
    A whole whose reference value is zero warns, naming the ensemble, and
    gives NaN in every bin. Time and space are
    :math:`O(n_\\mathrm{bins} n_\\mathrm{wholes})`.
    """
    values = _whole_values(ensemble)
    index = _reference_bin(prop, values, average, normalizer)
    references = values[index]
    if np.any(references == 0):
        warnings.warn(
            f"'{prop}': a whole of ensemble '{ens_name}' is zero in its "
            f"reference bin {index}; its '{prop}-norm-sem' is NaN.",
            UserWarning,
        )
        return np.full(len(values), np.nan)
    normalized = pd.DataFrame(values / references)
    return normalized.sem(axis=1, ddof=1).to_numpy()


def _whole_values(ensemble: pd.DataFrame) -> FloatArray:
    """
    The wholes of a vector ensemble, one column per whole after
    ``bin_center``, as a float array of shape ``(n_bins, n_wholes)``.
    """
    wholes = ensemble.drop(columns='bin_center', errors='ignore')
    return wholes.to_numpy(dtype=np.float64)


def _reference_bin(
    prop: str,
    values: FloatArray,
    average: pd.DataFrame,
    normalizer: ProfileNormalizerT,
) -> int:
    """
    The reference bin of a normalized profile: bin 0 for ``'first'``, the
    last bin of `values`, shape ``(n_bins, n_wholes)``, for ``'last'``, and
    the first bin where ``<prop>-mean`` of `average` is largest for
    ``'max'``, whose mean is the maximum that
    :func:`~polyphys.analyze.sumrule.normalize_r` divides by.
    """
    if normalizer == 'first':
        return 0
    if normalizer == 'last':
        return len(values) - 1
    return int(np.argmax(average[f'{prop}-mean'].to_numpy()))


def _normalized_error(
    prop: str,
    ensemble: pd.DataFrame,
    average: pd.DataFrame,
    normalizer: ProfileNormalizerT,
    method: NormErrorT,
    fold: bool,
    ens_name: str,
) -> FloatArray:
    """
    The error of the normalized ensemble mean :math:`R_b = m_b / m_r` of
    `ensemble` (one column per whole after ``bin_center``), by the delta
    method or the jackknife over the wholes, as :class:`Derived` defines
    them, with :math:`x_{kb}` whole :math:`k` in bin :math:`b`,
    :math:`m_b` the mean over the :math:`n` wholes, and :math:`r` the bin
    of :func:`_reference_bin`.

    With `fold`, each whole is first averaged with its mirror image,
    :math:`(x_{kb} + x_{k, n_\\mathrm{bins} - 1 - b}) / 2`, which keeps an
    odd center bin and gives both mirror rows the same value, so the
    error is written into both; the reference values stay unfolded. NaN
    in every bin for one whole; NaN with a ``UserWarning`` naming the
    ensemble for a zero :math:`m_r` or, for the jackknife, a zero
    leave-one-out mean in bin :math:`r`. Time and space are
    :math:`O(n_\\mathrm{bins} n_\\mathrm{wholes})`.
    """
    values = _whole_values(ensemble)
    index = _reference_bin(prop, values, average, normalizer)
    references = values[index]
    # Folding before the error keeps the covariance of the mirror bins,
    # which averaging their errors afterwards would drop.
    numerators = 0.5 * (values + values[::-1]) if fold else values
    errors, zero = stats._ratio_of_means_error(numerators, references, method)
    if zero == 'mean':
        warnings.warn(
            f"'{prop}': the mean of ensemble '{ens_name}' is zero in its "
            f"reference bin {index}; its '{prop}-norm-err' is NaN.",
            UserWarning,
        )
    elif zero == 'left_out':
        warnings.warn(
            f"'{prop}': a leave-one-out mean of ensemble '{ens_name}' is "
            f"zero in its reference bin {index}; its '{prop}-norm-err' is "
            "NaN.",
            UserWarning,
        )
    return errors


def _check_norm_error(norm_error: str) -> None:
    """Raise ``ValueError`` unless `norm_error` is an estimator name."""
    if norm_error not in ('delta', 'jackknife'):
        raise ValueError(
            f"norm_error must be 'delta' or 'jackknife', not "
            f"{norm_error!r}."
        )


def _frame_ensembles(
    prop: str,
    wholes: Mapping[str, pd.DataFrame],
    parser: type[ParserBase],
    group: GroupT,
    save_to: str | None,
) -> dict[str, pd.DataFrame]:
    """
    The long-form ensembles of ``'dataframe'`` wholes: every whole's rows,
    with a ``whole`` and a ``row`` column, saved as
    ``<ensemble_long>-<group>-<prop>.csv``. Raises ``ValueError`` if the
    wholes of an ensemble have unequal numbers of rows, as
    :func:`~polyphys.manage.organizer.ens_from_df` does, before anything is
    saved; ``_frame_ensemble_avg`` would otherwise take its rows from
    the first whole.
    """
    members: dict[str, dict[str, pd.DataFrame]] = {}
    for whole_name, frame in wholes.items():
        ens_name = str(getattr(parser(whole_name, 'whole', group),
                               'ensemble_long'))
        members.setdefault(ens_name, {})[whole_name] = frame
    ensembles: dict[str, pd.DataFrame] = {}
    for ens_name, frames in members.items():
        organizer._assert_equal_lengths(
            ens_name, {name: len(frame) for name, frame in frames.items()})
        long_frame = pd.concat(
            list(frames.values()), keys=list(frames),
            names=['whole', 'row'],
        ).reset_index()
        ensembles[ens_name] = long_frame
        if save_to is not None:
            organizer.save_artifact(
                organizer.create_fullname(ens_name, group, prop),
                long_frame, save_to)
    return ensembles


def _frame_ensemble_avg(
    prop: str,
    long_frame: pd.DataFrame,
    ens_name: str,
    group: GroupT,
    save_to: str | None,
    exclude: Sequence[str] = ('bin_center',),
) -> pd.DataFrame:
    """
    The row-by-row mean, variance, and standard error across the wholes of
    one long-form ensemble, as ``<column>-mean``, ``<column>-var``, and
    ``<column>-sem`` per column, after the `exclude` columns of the first
    whole; saved as ``<ensemble_long>-<group>-<prop>-ensAvg.csv``.
    """
    kept = [col for col in exclude if col in long_frame.columns]
    first_whole = long_frame['whole'].iloc[0]
    first = long_frame.loc[long_frame['whole'] == first_whole]
    average: pd.DataFrame = first.set_index('row').loc[:, kept]
    grouped = long_frame.drop(columns=['whole', *kept]).groupby('row')
    means = grouped.mean()
    variances = grouped.var(ddof=1)
    errors = grouped.sem(ddof=1)
    for column in means.columns:
        average[f'{column}-mean'] = means[column]
        average[f'{column}-var'] = variances[column]
        average[f'{column}-sem'] = errors[column]
    result: pd.DataFrame = average.reset_index(drop=True)
    if save_to is not None:
        organizer.save_artifact(
            organizer.create_fullname(ens_name, group, f'{prop}-ensAvg'),
            result, save_to)
    return result


def _blocked_errors(values: np.ndarray, method: PlateauMethod) -> np.ndarray:
    """
    The blocked standard error of each column of `values`, shape
    ``(n_frames, n_series)``, by :func:`~polyphys.analyze.stats.sem_blocked`;
    0 for a constant column, which
    :func:`~polyphys.analyze.stats.block_average` rejects. A column
    with NaN is passed on, so that it raises there.
    """
    errors = np.zeros(values.shape[1])
    varying = ~(values.var(axis=0) == 0.0)
    if varying.any():
        errors[varying] = np.asarray(
            stats.sem_blocked(values[:, varying], method=method))
    return errors


def _check_wholes(
    prop: str, found: Sequence[str], expected: Sequence[str]
) -> None:
    """
    Raise ``ValueError`` unless the wholes `found` in a property's ensemble
    files are exactly the `expected` wholes of the stamps.
    """
    missing = sorted(set(expected) - set(found))
    unknown = sorted(set(found) - set(expected))
    if missing or unknown:
        raise ValueError(
            f"'{prop}': the wholes of its ensemble files and of whole_stamps "
            f"differ. In the stamps only: {missing}. In the files only: "
            f"{unknown}. If the names differ by a suffix, pass topology."
        )
