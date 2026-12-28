from __future__ import annotations
from sympy.core.numbers import (I, Rational, pi, oo)
from sympy.core.singleton import S
from sympy.core.symbol import Symbol, Dummy
from sympy.core.mul import Mul
from sympy.core.power import Pow
from sympy.core.function import Lambda
from sympy.functions.elementary.exponential import (exp, log)
from sympy.functions.elementary.trigonometric import sec, csc, tan, sin, cos
from sympy.functions.elementary.hyperbolic import (coth, sech,
                                                   atanh, asech, acoth, acsch)
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.functions.elementary.piecewise import Piecewise
from sympy.calculus.singularities import (
    singularities,
    is_increasing,
    is_strictly_increasing,
    is_decreasing,
    is_strictly_decreasing,
    is_monotonic
)
from sympy.sets import Interval, FiniteSet, Union, ImageSet
from sympy.testing.pytest import raises, XFAIL
from sympy.abc import x, y


def test_singularities():
    x = Symbol('x')
    assert singularities(x**2, x) == S.EmptySet
    assert singularities(x/(x**2 + 3*x + 2), x) == FiniteSet(-2, -1)
    assert singularities(1/(x**2 + 1), x) == FiniteSet(I, -I)
    assert singularities(x/(x**3 + 1), x) == \
        FiniteSet(-1, (1 - sqrt(3) * I) / 2, (1 + sqrt(3) * I) / 2)
    assert singularities(1/(y**2 + 2*I*y + 1), y) == \
        FiniteSet(-I + sqrt(2)*I, -I - sqrt(2)*I)
    _n = Dummy('n')
    assert singularities(sech(x), x).dummy_eq(Union(
        ImageSet(Lambda(_n, 2*_n*I*pi + I*pi/2), S.Integers),
        ImageSet(Lambda(_n, 2*_n*I*pi + 3*I*pi/2), S.Integers)))
    assert singularities(coth(x), x).dummy_eq(Union(
        ImageSet(Lambda(_n, 2*_n*I*pi + I*pi), S.Integers),
        ImageSet(Lambda(_n, 2*_n*I*pi), S.Integers)))
    assert singularities(atanh(x), x) == FiniteSet(-1, 1)
    assert singularities(acoth(x), x) == FiniteSet(-1, 1)
    assert singularities(asech(x), x) == FiniteSet(0)
    assert singularities(acsch(x), x) == FiniteSet(0)

    x = Symbol('x', real=True)
    assert singularities(1/(x**2 + 1), x) == S.EmptySet
    assert singularities(exp(1/x), x, S.Reals) == FiniteSet(0)
    assert singularities(exp(1/x), x, Interval(1, 2)) == S.EmptySet
    assert singularities(log((x - 2)**2), x, Interval(1, 3)) == FiniteSet(2)
    raises(NotImplementedError, lambda: singularities(x**-oo, x))
    assert singularities(sec(x), x, Interval(0, 3*pi)) == FiniteSet(
        pi/2, 3*pi/2, 5*pi/2)
    assert singularities(csc(x), x, Interval(0, 3*pi)) == FiniteSet(
        0, pi, 2*pi, 3*pi)
    assert singularities(cos(x)*tan(x), x, Interval(0, 2*pi)) == FiniteSet(
        pi/2, 3*pi/2)
    f = Mul(sin(x), Pow(1/x, -1, evaluate=False), evaluate=False)
    assert singularities(f, x) == FiniteSet(0)
    assert singularities(0**x, x) == Interval.open(-oo, 0)
    assert singularities(0**(x-1), x) == Interval.open(-oo, 1)
    assert singularities(0**(x - 1), x, Interval(2, 5)) == S.EmptySet
    assert singularities(0**(x+1)/(x-2), x) == Union({2}, Interval.open(-oo, -1))
    assert singularities(0**(1 - x**2), x) == Union(Interval.open(-oo, -1), Interval.open(1, oo))
    assert singularities(0**((x - 1)**2 + 1), x) == S.EmptySet
    assert singularities((x - 2)**(x - 3), x) == FiniteSet(2)
    assert singularities((x**2 - 4)**(x - 1), x) == FiniteSet(-2)
    assert singularities((x - 2)**(1 - x), x) == FiniteSet(2)
    assert singularities((x - 2)**(x - 2), x) == S.EmptySet
    assert 0 in singularities(sin(x)**(x - 1), x, S.Reals)


def test_singularities_piecewise():
    x = Symbol('x', real=True)
    f = Piecewise((0, x >= 0), (1/x, True))
    assert singularities(f, x) is S.EmptySet
    f = Piecewise((1/x, x >= 0), (0, True))
    assert singularities(f, x) == FiniteSet(0)
    f = Piecewise((1/(x + 1), x < 0), (1/(x - 1), True))
    assert singularities(f, x) == FiniteSet(-1, 1)
    f = Piecewise((1/(x - 1), x < 0), (1/(x + 1), True))
    assert singularities(f, x) is S.EmptySet

    # A condition itself can be singular, unless an earlier case applies.
    f = Piecewise((1, 1/x > 0), (0, True))
    assert singularities(f, x) == FiniteSet(0)
    f = Piecewise((0, x <= 0), (1, 1/x > 0), (0, True))
    assert singularities(f, x) is S.EmptySet

    # Restrict infinitely many poles without enumerating them.
    f = Piecewise((1/sin(x), x > 0), (0, True))
    sings = singularities(f, x)
    assert sings.contains(pi) is S.true
    assert sings.contains(-pi) is S.false
    assert sings.contains(0) is S.false


def test_is_increasing():
    """Test whether is_increasing returns correct value."""
    a = Symbol('a', negative=True)

    assert is_increasing(x**3 - 3*x**2 + 4*x, S.Reals)
    assert is_increasing(-x**2, Interval(-oo, 0))
    assert not is_increasing(-x**2, Interval(0, oo))
    assert not is_increasing(4*x**3 - 6*x**2 - 72*x + 30, Interval(-2, 3))
    assert is_increasing(x**2 + y, Interval(1, oo), x)
    assert is_increasing(-x**2*a, Interval(1, oo), x)
    assert is_increasing(1)

    assert is_increasing(4*x**3 - 6*x**2 - 72*x + 30, Interval(-2, 3)) is False


def test_is_strictly_increasing():
    """Test whether is_strictly_increasing returns correct value."""
    assert is_strictly_increasing(
        4*x**3 - 6*x**2 - 72*x + 30, Interval.Ropen(-oo, -2))
    assert is_strictly_increasing(
        4*x**3 - 6*x**2 - 72*x + 30, Interval.Lopen(3, oo))
    assert not is_strictly_increasing(
        4*x**3 - 6*x**2 - 72*x + 30, Interval.open(-2, 3))
    assert not is_strictly_increasing(-x**2, Interval(0, oo))
    assert not is_strictly_decreasing(1)

    assert is_strictly_increasing(4*x**3 - 6*x**2 - 72*x + 30, Interval.open(-2, 3)) is False


def test_is_decreasing():
    """Test whether is_decreasing returns correct value."""
    b = Symbol('b', positive=True)

    assert is_decreasing(1/(x**2 - 3*x), Interval.open(Rational(3,2), 3))
    assert is_decreasing(1/(x**2 - 3*x), Interval.open(1.5, 3))
    assert is_decreasing(1/(x**2 - 3*x), Interval.Lopen(3, oo))
    assert not is_decreasing(1/(x**2 - 3*x), Interval.Ropen(-oo, Rational(3, 2)))
    assert not is_decreasing(-x**2, Interval(-oo, 0))
    assert not is_decreasing(-x**2*b, Interval(-oo, 0), x)


def test_is_strictly_decreasing():
    """Test whether is_strictly_decreasing returns correct value."""
    assert is_strictly_decreasing(1/(x**2 - 3*x), Interval.Lopen(3, oo))
    assert not is_strictly_decreasing(
        1/(x**2 - 3*x), Interval.Ropen(-oo, Rational(3, 2)))
    assert not is_strictly_decreasing(-x**2, Interval(-oo, 0))
    assert not is_strictly_decreasing(1)
    assert is_strictly_decreasing(1/(x**2 - 3*x), Interval.open(Rational(3,2), 3))
    assert is_strictly_decreasing(1/(x**2 - 3*x), Interval.open(1.5, 3))


def test_is_monotonic():
    """Test whether is_monotonic returns correct value."""
    assert is_monotonic(1/(x**2 - 3*x), Interval.open(Rational(3,2), 3))
    assert is_monotonic(1/(x**2 - 3*x), Interval.open(1.5, 3))
    assert is_monotonic(1/(x**2 - 3*x), Interval.Lopen(3, oo))
    assert is_monotonic(x**3 - 3*x**2 + 4*x, S.Reals)
    assert not is_monotonic(-x**2, S.Reals)
    assert is_monotonic(x**2 + y + 1, Interval(1, 2), x)
    raises(NotImplementedError, lambda: is_monotonic(x**2 + y + 1))


def test_issue_23401():
    x = Symbol('x')
    expr = (x + 1)/(-1.0e-3*x**2 + 0.1*x + 0.1)
    assert is_increasing(expr, Interval(1,2), x)


def test_monotonicity_with_interior_singularities():
    assert is_monotonic(tan(x), Interval(0, 5), x) is False
    assert is_increasing(tan(x), Interval(0, 5), x) is False

    assert is_monotonic(1/x, Interval(-1, 1), x) is False
    assert is_increasing(1/x, Interval(-1, 1), x) is False
    assert is_decreasing(1/x, Interval(-1, 1), x) is False

    assert is_increasing(tan(x), Interval(0, 1), x) is True
    assert is_increasing(tan(x), Interval.open(-pi/2, pi/2), x) is True

    assert is_decreasing(1/x, Interval.open(0, 1), x) is True
    assert is_decreasing(1/x, Interval(-1, Rational(-1, 10)), x) is True
    assert not is_decreasing(1/x, Interval(-1, 1), x)
    assert not is_increasing(1/x, Interval(-1, 1), x)

@XFAIL
def test_singularities_periodic_exponent():
    assert singularities(sin(x)**(sin(x) - S.Half), x, S.Reals).contains(2*pi) is S.true
