"""
The `simulate` subpackage works with the files of the simulation engine,
LAMMPS: it reads logs and dumps, reads and writes data files, builds the
start configurations a run begins from, and sizes the period of a cylinder
with periodic ends, sharing the box and the error types of
:mod:`polyphys.simulate.core`.
"""
from polyphys.simulate import core
from polyphys.simulate import log
from polyphys.simulate import dump
from polyphys.simulate import data
from polyphys.simulate import build
from polyphys.simulate.build import (
    ConformationError,
    ConformationReport,
    blob_axial_extent,
    chain_angles,
    chain_bonds,
    chain_data,
    check_conformation,
    helix,
    period_from_spans,
    plectoneme_ring,
    resample_curve,
)
from polyphys.simulate.core import Box, LammpsFormatError
from polyphys.simulate.data import (
    BrokenDataError,
    DataFile,
    read_data,
    with_frame,
    write_data,
)
from polyphys.simulate.dump import (
    BrokenDumpError,
    DumpFrame,
    iter_dump,
    read_dump_frame,
)
from polyphys.simulate.log import BrokenLogError, LogFile, parse_log, read_log

__all__ = [
    "core", "log", "dump", "data", "build",
    "Box", "LammpsFormatError",
    "BrokenLogError", "LogFile", "parse_log", "read_log",
    "BrokenDumpError", "DumpFrame", "iter_dump", "read_dump_frame",
    "BrokenDataError", "DataFile", "read_data", "with_frame", "write_data",
    "ConformationError", "ConformationReport", "chain_angles", "chain_bonds",
    "chain_data", "check_conformation", "helix", "plectoneme_ring",
    "resample_curve", "blob_axial_extent", "period_from_spans",
]
