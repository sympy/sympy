from itertools import permutations

import pytest

from sympy import Abs, And, Eq, Integral, Ne, Rational, sqrt
from sympy.abc import x, y
from sympy.external import import_module
from sympy.parsing.chalk import chalk, parse_chalk

pytestmark = pytest.mark.skipif(not import_module('lark'), reason='requires lark')


@pytest.mark.parametrize('line, expected', [
    ('Please, what is 2 × 3 · 4 ÷ 6,', 4),
    ('calculate 2 times 3 over 4:', Rational(3, 2)),
    ('½ + ¾', Rational(5, 4)),
    ('½x', x/2),
    ('x³ + x**2 + x^2', x**3 + 2*x**2),
    ('-2²', -4),
    ('2^3^2', 512),
    ('√(x + 2', sqrt(x + 2)),
    ('[2(x+1', 2*(x+1)),
    ('(x+1)(x-1)', (x+1)*(x-1)),
    ('|x - 1', Abs(x-1)),
    ('|-3| + |2|', 5),
    ('|x| | x = -4', 4),
    ('0 < x <= 10', And(0 < x, x <= 10)),
    ('10 ≥ x ≥ 0', And(x <= 10, x >= 0)),
    ('x ≠ 2', Ne(x, 2)),
    ('x² - 4 = 0', [-2, 2]),
    ('2x + 5 = 15 ?x', [5]),
    ('?x : 2x + 5 = 15', [5]),
    ('?x; 2x+y=10', [5-y/2]),
    ('2x given x=3', 6),
    ('x=3 if x²', 9),
    ('find x + y where y=3, x=2', 5),
    ('x=1; x=2', []),
    ('x+y=5; x-y=1', [{x: 3, y: 2}]),
    ('x = ±3', [3, -3]),
    ('5 +/- 2', [7, 3]),
    ('∫₀⁵ x² dx', Rational(125, 3)),
    ('area under x^2 from 0 to 5', Rational(125, 3)),
    ('area under y from 1 to 3', 4),
])
def test_chalk(line, expected):
    assert chalk(line) == expected


def test_parse_only():
    assert parse_chalk('2x = 4') == Eq(2*x, 4)
    assert parse_chalk('∫₀⁵ x² dx') == Integral(x**2, (x, 0, 5))


@pytest.mark.parametrize('separator', [' | ', ';', ',', ' where ', ' given ', ' if '])
def test_order(separator):
    for parts in permutations(['x² + y = 10', 'y=6', 'solve?']):
        result, summary = chalk(separator.join(parts), explain=True)
        assert result == [-2, 2]
        assert summary == 'Substituted y = 6, then solved x^2 + y = 10 for x'


@pytest.mark.parametrize('line', ['', 'please?', '2 +', 'x @ y', '?x ?y'])
def test_incomplete(line):
    with pytest.raises(ValueError, match='Please'):
        chalk(line)


@pytest.mark.parametrize('parts', [
    ('?x', '2x+y=10', 'y=6'),
    ('z²', 'z=y+1', 'y=2'),
])
def test_dependent_clues(parts):
    for order in permutations(parts):
        assert chalk(' | '.join(order)) == ([2] if '?x' in parts else 9)
