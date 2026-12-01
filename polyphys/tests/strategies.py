"""\
==========================================================
:mod:`polyphys.tests.strategies`
==========================================================

Hypothesis strategies shared by the package's tests and the study tests in
the polyphys-lab repository.

:func:`lineage_names` draws an artifact name of one lineage of a parser
class from the parser's own declaration: one value per keyword of the
lineage's pattern, written in the text a parser rebuilds a short name with,
so that parsing the name and rebuilding it is the identity.

Examples
========
>>> from hypothesis import find
>>> from polyphys.tests.strategies import lineage_names
>>> from polyphys.tests.synthetic import ChainCyl
>>> name, values = find(lineage_names(ChainCyl, 'space'), lambda _: True)
>>> sorted(values)
['D', 'N', 'ac']
"""
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal

from hypothesis import strategies as st

from polyphys.manage.parser import KeywordSpec, ParserBase
from polyphys.manage.types import LineageT

__all__ = ['keyword_text', 'lineage_names', 'stored_values']

_PLACE = Decimal('0.001')
_LOWEST = Decimal('0.001')


def keyword_text(value: int | Decimal) -> str:
    """
    Return the text of a keyword value as a parser rebuilds it in a short
    name: an `int` unchanged, and a float that is a whole number as an
    integer, any other as its :func:`repr`.

    Examples
    --------
    >>> from decimal import Decimal
    >>> keyword_text(200), keyword_text(Decimal('2.000')), \\
    ...     keyword_text(Decimal('1.250'))
    ('200', '2', '1.25')
    """
    if isinstance(value, int):
        return str(value)
    number = float(value)
    return str(int(number)) if number.is_integer() else repr(number)


def _values(
    spec: KeywordSpec, above: Decimal | None = None,
    below: Decimal | None = None,
) -> st.SearchStrategy[int | Decimal]:
    """The values of one keyword: integers from 0 to 100000, or decimals
    with up to three places from 0.001 to 1000, narrowed to those whose
    stored value (:func:`_stored`) is strictly above `above` and strictly
    below `below`."""
    if spec.kind is int:
        low, high = 0, 100_000
        if above is not None:
            low = max(low, int(above.to_integral_value(ROUND_FLOOR)) + 1)
        if below is not None:
            high = min(high, int(below.to_integral_value(ROUND_CEILING)) - 1)
        return st.integers(min_value=low, max_value=high)
    lowest, highest = _LOWEST, Decimal('1000')
    assert spec.scale > 0
    scale, offset = Decimal(repr(spec.scale)), Decimal(repr(spec.offset))
    if above is not None:
        written = (above - offset) / scale
        lowest = max(lowest, written.quantize(_PLACE, ROUND_FLOOR) + _PLACE)
    if below is not None:
        written = (below - offset) / scale
        highest = min(highest,
                      written.quantize(_PLACE, ROUND_CEILING) - _PLACE)
    return st.decimals(min_value=lowest, max_value=highest, places=3,
                       allow_nan=False, allow_infinity=False)


def _stored(spec: KeywordSpec, value: int | Decimal) -> Decimal:
    """The value a parser stores for `value`, :math:`y = s x + c`, in exact
    decimal arithmetic."""
    if isinstance(value, int):
        return Decimal(value)
    return Decimal(repr(spec.scale)) * value + Decimal(repr(spec.offset))


@st.composite
def lineage_names(
    draw: st.DrawFn, parser_class: type[ParserBase], lineage: LineageT
) -> tuple[str, dict[str, int | Decimal]]:
    """
    Draw a name of `lineage` for `parser_class` and the value of each of
    its keywords.

    The keywords follow the lineage's pattern, each followed by the text of
    its value (:func:`keyword_text`); in a ``segment`` name the segment
    keyword ``j`` follows a dot, as the probes write it. In a cylinder,
    the name is built so that the cylinder size exceeds every species'
    size, so that each species' centers have room and the parser's bulk
    values exist (:func:`~polyphys.manage.utils.number_density_cylinder`):
    the keyword that sets the cylinder size is drawn first, above every
    size a species can have, and then each species-size keyword of the
    pattern below the cylinder size. A species whose size the pattern does
    not set has the parser's default size, or 0 without one. No draw is
    rejected.

    Returns
    -------
    tuple of (str, dict)
        The name, and each keyword of the pattern mapped to its value.

    Examples
    --------
    >>> from hypothesis import find
    >>> from polyphys.tests.synthetic import RingCyl
    >>> name, values = find(lineage_names(RingCyl, 'space'), lambda _: True)
    >>> list(values)
    ['ns', 'nl', 'al', 'D', 'ac']
    >>> values['D'] > max(values['al'], values['ac'], 1)
    True
    """
    keywords = parser_class._keywords
    patterns = parser_class._patterns
    assert keywords is not None and patterns is not None
    pattern = patterns[lineage]
    drawn: dict[str, int | Decimal] = {}
    cylinder = [keyword for keyword in pattern
                if keywords[keyword].attr == 'dcyl']
    if parser_class._geometry == 'cylindrical' and cylinder:
        sizes = {species.size for species in parser_class._species}
        size_keywords = [keyword for keyword in pattern
                         if keywords[keyword].attr in sizes]
        unset = sizes - {keywords[keyword].attr for keyword in size_keywords}
        floor = max(
            [Decimal(repr(parser_class._defaults.get(size, 0)))
             for size in unset]
            + [_stored(keywords[keyword],
                       0 if keywords[keyword].kind is int else _LOWEST)
               for keyword in size_keywords],
            default=Decimal(0))
        cylinder_spec = keywords[cylinder[0]]
        drawn[cylinder[0]] = draw(_values(cylinder_spec, above=floor))
        dcyl = _stored(cylinder_spec, drawn[cylinder[0]])
        for keyword in size_keywords:
            drawn[keyword] = draw(_values(keywords[keyword], below=dcyl))
    values = {keyword: drawn[keyword] if keyword in drawn
              else draw(_values(keywords[keyword]))
              for keyword in pattern}
    parts = [('.' if keyword == 'j' else '') + keyword + keyword_text(value)
             for keyword, value in values.items()]
    return ''.join(parts), values


def stored_values(
    parser_class: type[ParserBase], values: dict[str, int | Decimal]
) -> dict[str, int | float]:
    """
    Map each keyword's attribute to the value a parser stores for it,
    :math:`y = s x + c` (:class:`~polyphys.manage.parser.KeywordSpec`), in
    float arithmetic.

    Examples
    --------
    >>> from decimal import Decimal
    >>> from polyphys.tests.synthetic import ChainCyl
    >>> stored_values(ChainCyl, {'N': 200, 'r': Decimal('10.5')})
    {'nmon': 200, 'dcyl': 20.0}
    """
    keywords = parser_class._keywords
    assert keywords is not None
    stored: dict[str, int | float] = {}
    for keyword, value in values.items():
        spec = keywords[keyword]
        stored[spec.attr] = (value if isinstance(value, int)
                             else spec.scale * float(value) + spec.offset)
    return stored
