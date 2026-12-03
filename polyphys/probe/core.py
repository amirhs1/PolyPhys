"""
==========================================================
:mod:`polyphys.probe.core`
==========================================================

The :mod:`polyphys.probe.core` module holds what every probe shares: how a
study's LAMMPS data file and dump are opened as one MDAnalysis
:class:`~MDAnalysis.core.universe.Universe`, and the *stamps* file, the
one-row table of a probed artifact's lineage names, parser attributes,
frame count, and the version of PolyPhys that probed it, which the
organizer later combines across a space.

The research code opened every universe with the same four arguments and
wrote the stamps with the same columns in each of its probe functions;
:func:`make_universe` and :func:`write_stamps` are those two pieces, written
once.

Contents
========

- :func:`make_universe`, a universe of a LAMMPS data file and dump in the
  convention of the studies.
- :func:`write_stamps`, the stamps CSV of one probed artifact.
- :data:`UNIVERSE_KWARGS`, the fixed arguments of :func:`make_universe`.

Dependencies
============
- Python standard library: `copy`, `multiprocessing`, `os`, `pathlib`,
  `types`, `typing`.
- `MDAnalysis <https://docs.mdanalysis.org/>`_ 2.8 or later, through the
  ``mda`` extra.
- `NumPy <https://numpy.org/>`_.
- `pandas <https://pandas.pydata.org/>`_.
- :mod:`polyphys.manage.parser`: :class:`~polyphys.manage.parser.ParserBase`.
- :data:`polyphys.__version__`, the version the stamps record.

Every probe analysis computes each part of a split run on its own shallow
copy of itself (``_compute_part``), so that the ``serial`` backend, which
hands every part the same analysis object, keeps each part's ``results``,
``frames``, and ``times`` apart, as the ``multiprocessing`` and ``dask``
backends do by pickling.

Every probe analysis also takes its ``run`` from ``_ProbeAnalysis``, which
closes and joins the pool of the ``multiprocessing`` backend instead of
terminating it, so the workers exit normally and release the semaphores
they made.

Examples
========
>>> import tempfile
>>> from polyphys.tests.synthetic import ChainCyl
>>> parser = ChainCyl('N4r2.5lz10ac1nc0dt0.005bdump1adump1ens1',
...                     'whole', 'bug')
>>> with tempfile.TemporaryDirectory() as tmp:
...     path = write_stamps(parser, n_frames=5, save_to=tmp)
...     path.name
'N4r2.5lz10ac1nc0dt0.005bdump1adump1ens1-bug-stamps.csv'

.. versionadded:: 0.7.0
"""
# Annotations stay strings, so the docs build, which mocks MDAnalysis,
# never evaluates a union such as ``str | BackendBase``.
from __future__ import annotations

import copy
import os
from multiprocessing import Pool
from pathlib import Path
from types import MappingProxyType
from typing import Any, Callable, Mapping

import MDAnalysis as mda
import numpy as np
import pandas as pd
from MDAnalysis.analysis.backends import BackendBase, BackendMultiprocessing
from MDAnalysis.analysis.base import AnalysisBase
from MDAnalysis.analysis.results import Results

from ..__version__ import __version__
from ..manage.parser import ParserBase
from ..manage.types import Pathish

__all__ = [
    'UNIVERSE_KWARGS',
    'make_universe',
    'write_stamps',
]

#: The fixed arguments of :func:`make_universe`: a LAMMPS data file as the
#: topology, a LAMMPS dump as the trajectory with its coordinates read as the
#: wrapped, unscaled ``x y z`` columns, and the ``Atoms`` lines of the data
#: file read as ``id resid type x y z``, the ``bond``, ``angle``, and
#: ``molecular`` atom styles whose molecule ID becomes the residue ID that
#: a selection such as ``'resid 1'`` picks.
#:
#: .. versionadded:: 0.7.0
UNIVERSE_KWARGS: Mapping[str, str] = MappingProxyType({
    'topology_format': 'DATA',
    'format': 'LAMMPSDUMP',
    'lammps_coordinate_convention': 'unscaled',
    'atom_style': 'id resid type x y z',
})


def make_universe(
    topology: Pathish,
    trajectory: Pathish,
    **kwargs: Any,
) -> mda.Universe:
    """
    Open a LAMMPS data file and dump as one MDAnalysis universe, as the
    studies read them.

    .. versionadded:: 0.7.0

    Parameters
    ----------
    topology : str or pathlib.Path
        The LAMMPS data file, whose ``Atoms`` lines are ``atom-ID
        molecule-ID atom-type x y z`` and whose ``Masses`` section gives
        every atom type a mass. The masses weight the radius of gyration
        and the gyration tensor; without them MDAnalysis cannot form the
        tensor.
    trajectory : str or pathlib.Path
        The LAMMPS dump, in the ``atom`` style with unscaled, wrapped
        coordinates (``ITEM: ATOMS id type x y z``). MDAnalysis sorts the
        atoms of each frame by ``id``, so ``positions`` are in atom-ID
        order, the order along the chain.
    **kwargs
        Further arguments of :class:`~MDAnalysis.core.universe.Universe`,
        such as ``dt``, the time between frames, or ``in_memory``. The
        keys of :data:`UNIVERSE_KWARGS` are fixed and may not be given.

    Returns
    -------
    MDAnalysis.core.universe.Universe
        The universe, with the trajectory at its first frame.

    Raises
    ------
    ValueError
        If `kwargs` names a key of :data:`UNIVERSE_KWARGS`.

    Warns
    -----
    UserWarning
        From the dump reader, ``Reader has no dt information``, when `dt` is
        not given: the frame times are then the dump's time steps.

    Notes
    -----
    The dump's box is read per frame; the data file's box is not used after
    the topology is built. Opening a universe reads the whole data file and
    indexes the dump, :math:`O(N + F)` time for :math:`N` atoms and
    :math:`F` frames, and holds the topology, :math:`O(N)` space; frames
    are read one at a time unless `in_memory` is set.

    Examples
    --------
    A two-bead chain in a one-frame dump:

    >>> import tempfile
    >>> import numpy as np
    >>> from polyphys.simulate.core import Box
    >>> from polyphys.simulate.data import DataFile, write_data
    >>> pair = DataFile(
    ...     atom_style='bond', box=Box(lo=np.zeros(3), hi=np.full(3, 5.0)),
    ...     ids=np.array([1, 2]), types=np.array([1, 1]),
    ...     positions=np.array([[2.0, 2.5, 2.5], [3.0, 2.5, 2.5]]),
    ...     n_atom_types=1, masses=np.array([1.0]), mol_ids=np.array([1, 1]),
    ...     bonds=np.array([[1, 1, 2]]), n_bond_types=1)
    >>> dump = '''ITEM: TIMESTEP
    ... 0
    ... ITEM: NUMBER OF ATOMS
    ... 2
    ... ITEM: BOX BOUNDS pp pp pp
    ... 0 5
    ... 0 5
    ... 0 5
    ... ITEM: ATOMS id type x y z
    ... 2 1 3.0 2.5 2.5
    ... 1 1 2.0 2.5 2.5
    ... '''
    >>> with tempfile.TemporaryDirectory() as tmp:
    ...     data = write_data(pair, Path(tmp) / 'pair.data')
    ...     _ = (Path(tmp) / 'pair.lammpstrj').write_text(dump)
    ...     universe = make_universe(data, Path(tmp) / 'pair.lammpstrj',
    ...                              dt=1.0)
    ...     chain = universe.select_atoms('resid 1')
    ...     chain.n_atoms, universe.trajectory.n_frames, chain.ids.tolist()
    (2, 1, [1, 2])
    """
    fixed = sorted(set(kwargs) & set(UNIVERSE_KWARGS))
    if fixed:
        raise ValueError(
            f"{fixed} are fixed by make_universe and cannot be given.")
    return mda.Universe(os.fspath(topology), os.fspath(trajectory),
                        **UNIVERSE_KWARGS, **kwargs)


def write_stamps(
    parser: ParserBase,
    n_frames: int,
    save_to: Pathish,
) -> Path:
    """
    Write the stamps of one probed artifact: a one-row CSV of its lineage
    names, its parser attributes, its number of frames, and the version of
    PolyPhys that probed it.

    .. versionadded:: 0.7.0
    .. versionchanged:: 1.1.0
       The stamps end in a ``polyphys_version`` column.

    Parameters
    ----------
    parser : :class:`~polyphys.manage.parser.ParserBase`
        The artifact's parser, at the ``segment`` or ``whole`` lineage,
        built from the trajectory's name or path.
    n_frames : int
        The number of frames probed, zero or more.
    save_to : str or pathlib.Path
        An existing directory; the file is
        ``<name>-<group>-stamps.csv`` in it, with the parser's `name` and
        `group`.

    Returns
    -------
    pathlib.Path
        The file written.

    Raises
    ------
    ValueError
        If `n_frames` is not a non-negative integer.

    Notes
    -----
    The columns are, in order, the lineage names of
    :attr:`~polyphys.manage.parser.ParserBase.lineage_genealogy`, the
    ``group``, every name in
    :attr:`~polyphys.manage.parser.ParserBase.attributes`, ``n_frames``,
    and ``polyphys_version``; the row holds the parser's values and
    :data:`polyphys.__version__`. The research code's ``stamps_report``
    wrote the same columns without ``group`` and ``polyphys_version``;
    :func:`~polyphys.manage.organizer.children_stamps` takes the group from
    the file name, and leaves the version missing. The stamps are the only
    record of the version for a probed artifact: the observables are bare
    ``.npy`` arrays, and the probe jobs of one space write into one
    directory at once, so a record per directory would keep only the last
    job's version. Time and space are :math:`O(a)` for :math:`a`
    attributes.

    Examples
    --------
    >>> import tempfile
    >>> import polyphys
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> parser = ChainCyl(
    ...     'N4r2.5lz10ac1nc0dt0.005bdump1adump1ens1.j01', 'segment',
    ...     'bug')
    >>> with tempfile.TemporaryDirectory() as tmp:
    ...     stamps = pd.read_csv(write_stamps(parser, 3, tmp))
    >>> stamps.columns[:3].tolist()
    ['segment', 'whole', 'ensemble_long']
    >>> stamps.columns[-3:].tolist()
    ['rho_bulk_c', 'n_frames', 'polyphys_version']
    >>> int(stamps.loc[0, 'nmon']), int(stamps.loc[0, 'n_frames'])
    (4, 3)
    >>> stamps.loc[0, 'polyphys_version'] == polyphys.__version__
    True
    """
    if isinstance(n_frames, bool) or not isinstance(n_frames, int) \
            or n_frames < 0:
        raise ValueError(
            f"'n_frames' must be a non-negative integer, not {n_frames!r}.")
    columns = [*parser.lineage_genealogy, 'group', *parser.attributes,
               'n_frames', 'polyphys_version']
    values = [
        *(getattr(parser, lineage) for lineage in parser.lineage_genealogy),
        parser.group,
        *(getattr(parser, attr) for attr in parser.attributes),
        n_frames,
        __version__,
    ]
    stamps = pd.DataFrame([values], columns=columns)
    path = Path(save_to) / f"{parser.name}-{parser.group}-stamps.csv"
    stamps.to_csv(path, index=False)
    return path


def _compute_part(
    analysis: AnalysisBase,
    indexed_frames: np.ndarray,
    verbose: bool | None = None,
    *,
    progressbar_kwargs: dict[str, Any] | None = None,
) -> AnalysisBase:
    """
    Compute one part of a run on a shallow copy of `analysis` with empty
    results, and return the copy.

    MDAnalysis 2.8 and later split a run's frames into parts and call
    ``_compute`` once per part, then merge the returned objects' ``results``,
    ``frames``, and ``times`` with the analysis's ``_get_aggregator``. The
    ``multiprocessing`` and ``dask`` backends pickle the analysis for each
    part; the ``serial`` backend passes the analysis itself to every part,
    so without a copy each part overwrites the one before it and the merge
    repeats the last part ``n_parts`` times.

    Parameters
    ----------
    analysis : MDAnalysis.analysis.base.AnalysisBase
        The analysis whose ``_compute`` calls this, with its frames set up
        by ``run``.
    indexed_frames : numpy.ndarray
        The part's frames, shape ``(n, 2)``: the run's iteration index and
        the trajectory frame of each.
    verbose : bool or None, default None
        Whether to show a progress bar; ``None`` keeps the analysis's own
        setting.
    progressbar_kwargs : dict or None, default None
        Arguments of :class:`MDAnalysis.lib.log.ProgressBar`.

    Returns
    -------
    MDAnalysis.analysis.base.AnalysisBase
        The copy, holding this part's ``results``, ``frames``, and
        ``times``; `analysis` is unchanged.

    Notes
    -----
    The copy shares the analysis's atom groups, trajectory, and settings;
    only ``results`` is new, and ``_compute`` rebinds the part's frames,
    times, and sliced trajectory on the copy. The copy costs :math:`O(a)`
    time and space for :math:`a` attributes, independent of the frames and
    atoms.

    Examples
    --------
    Two parts of a four-frame run, computed serially, stay apart:

    >>> import MDAnalysis as mda
    >>> from polyphys.probe.chain_size import ChainSize
    >>> frames = np.zeros((4, 2, 3))
    >>> frames[:, 1, 2] = [1.0, 2.0, 3.0, 4.0]
    >>> universe = mda.Universe.empty(2, trajectory=True)
    >>> universe.add_TopologyAttr('masses', np.ones(2))
    >>> universe.load_new(frames, format='MEMORY')
    <Universe with 2 atoms>
    >>> analysis = ChainSize(universe.atoms, ('rfloryT',))
    >>> analysis.run(backend='serial', n_parts=2).results['rfloryT']
    array([1., 2., 3., 4.])
    """
    part = copy.copy(analysis)
    part.results = Results()
    return AnalysisBase._compute(part, indexed_frames, verbose,
                                 progressbar_kwargs=progressbar_kwargs)


class _ClosingMultiprocessing(BackendMultiprocessing):
    """
    The ``multiprocessing`` backend of MDAnalysis, with a pool that is
    closed and joined instead of terminated.

    :class:`MDAnalysis.analysis.backends.BackendMultiprocessing` maps the
    parts in ``with multiprocessing.Pool(...)``, whose exit calls
    :meth:`multiprocessing.pool.Pool.terminate`. That kills the workers
    before their finalizers run, so a semaphore a worker made is never
    released. Each worker makes one: the progress bar of
    :meth:`MDAnalysis.analysis.base.AnalysisBase._compute` builds the lock
    of tqdm, a :func:`multiprocessing.RLock`, even when the bar is hidden.
    At shutdown the resource tracker then reports the semaphores as leaked.
    Closing and joining the pool lets each worker exit normally and release
    its semaphore.

    Notes
    -----
    The parts, their order, and their results are those of the MDAnalysis
    backend: both call :meth:`multiprocessing.pool.Pool.map`. If the map
    raises, the pool is terminated, as the MDAnalysis backend does, and the
    error propagates.
    """

    def apply(self, func: Callable[[Any], Any],
              computations: list[Any]) -> list[Any]:
        """
        Apply `func` to each of `computations` on a pool of
        ``n_workers`` processes, and return the results in order.
        """
        pool = Pool(processes=self.n_workers)
        try:
            results = pool.map(func, computations)
            pool.close()
        except BaseException:
            pool.terminate()
            raise
        finally:
            pool.join()
        return results


class _ProbeAnalysis(AnalysisBase):
    """
    The base of the probe analyses: an MDAnalysis analysis whose
    ``'multiprocessing'`` backend is :class:`_ClosingMultiprocessing`.
    """

    def run(
        self,
        start: int | None = None,
        stop: int | None = None,
        step: int | None = None,
        frames: Any = None,
        verbose: bool | None = None,
        n_workers: int | None = None,
        n_parts: int | None = None,
        backend: str | BackendBase | None = None,
        *,
        unsupported_backend: bool = False,
        progressbar_kwargs: dict[str, Any] | None = None,
    ) -> Any:
        """
        Run the analysis, as :meth:`MDAnalysis.analysis.base.AnalysisBase.run`
        does.

        The arguments and the result are those of
        :meth:`MDAnalysis.analysis.base.AnalysisBase.run`. The one difference
        is the ``'multiprocessing'`` backend: its pool of `n_workers`
        processes, one if `n_workers` is ``None``, is closed and joined at
        the end of the run instead of terminated, so the workers exit
        normally and release the semaphores they made.

        Examples
        --------
        >>> import MDAnalysis as mda
        >>> from polyphys.probe.chain_size import ChainSize
        >>> frames = np.zeros((4, 2, 3))
        >>> frames[:, 1, 2] = [1.0, 2.0, 3.0, 4.0]
        >>> universe = mda.Universe.empty(2, trajectory=True)
        >>> universe.add_TopologyAttr('masses', np.ones(2))
        >>> universe.load_new(frames, format='MEMORY')
        <Universe with 2 atoms>
        >>> analysis = ChainSize(universe.atoms, ('rfloryT',))
        >>> analysis.run(backend='multiprocessing', n_workers=2,
        ...              n_parts=2).results['rfloryT']
        array([1., 2., 3., 4.])
        """
        if isinstance(backend, str) and backend == 'multiprocessing':
            backend = _ClosingMultiprocessing(
                n_workers=1 if n_workers is None else n_workers)
            unsupported_backend = True
        return super().run(
            start, stop, step, frames, verbose, n_workers, n_parts, backend,
            unsupported_backend=unsupported_backend,
            progressbar_kwargs=progressbar_kwargs)
