"""Convert individual Chalk clues to SymPy objects."""

from functools import lru_cache
from operator import add, mul, neg, pos, pow, sub, truediv
from pathlib import Path
import re

from sympy import (Abs, And, Eq, Float, Ge, Gt, Integer, Integral, Le, Lt,
                   Ne, Symbol, pi, sqrt)
from sympy.external import import_module
from .normalizer import normalize

_lark = import_module('lark')
_RELATIONS = {'=': Eq, '==': Eq, '!=': Ne, '<': Lt, '>': Gt, '<=': Le, '>=': Ge}


if _lark:
    @_lark.v_args(inline=True)
    class _ToSymPy(_lark.Transformer):
        add = staticmethod(add)
        sub = staticmethod(sub)
        mul = staticmethod(mul)
        div = staticmethod(truediv)
        neg = staticmethod(neg)
        positive = staticmethod(pos)
        power = staticmethod(pow)
        root = staticmethod(sqrt)
        absolute = staticmethod(Abs)

        def number(self, token):
            return Integer(token) if token.isdigit() else Float(str(token))

        def name(self, token):
            return pi if token == 'pi' else Symbol(str(token))

        def relation(self, *items):
            pairs = zip(items[::2], items[1::2], items[2::2])
            relations = []
            for left, op, right in pairs:
                relation = _RELATIONS[op](left, right)
                if left.is_number and right.free_symbols and relation.is_Relational:
                    relation = relation.reversed
                relations.append(relation)
            return And(*relations)


@lru_cache(maxsize=1)
def _parser():
    if not _lark:
        raise ImportError("Chalk requires the optional 'lark' package.")
    grammar = Path(__file__).with_name('grammar.lark').read_text(encoding='utf8')
    return _lark.Lark(grammar, parser='lalr')


def parse_chalk(text):
    """Parse one clue without solving equations or evaluating integrals.

    Examples
    ========

    >>> from sympy.parsing.chalk import parse_chalk
    >>> parse_chalk('2x = 4')
    Eq(2*x, 4)
    """
    line = normalize(text)
    if '±' in line:
        return [parse_clause(line.replace('±', sign)) for sign in '+-']
    return parse_clause(line)


def parse_clause(text):
    """Parse a normalized expression, relation or definite integral."""
    parser = _parser()
    match = re.fullmatch(r'integral (\d+) (\d+) (.+?)\s*d([a-z])', text, re.I)
    if match:
        lo, hi, body, variable = match.groups()
        return Integral(parse_clause(body), (Symbol(variable), Integer(lo), Integer(hi)))
    match = re.fullmatch(r'area\s+under\s+(.+?)\s+from\s+(.+?)\s+to\s+(.+)', text, re.I)
    if match:
        body, lo, hi = map(parse_clause, match.groups())
        variable = next(iter(body.free_symbols)) if len(body.free_symbols) == 1 else Symbol('x')
        return Integral(body, (variable, lo, hi))
    try:
        tree = parser.parse(text)
    except _lark.exceptions.UnexpectedInput:
        raise ValueError(f"Please check the numbers and operators in '{text}'.") from None
    return _ToSymPy().transform(tree)
