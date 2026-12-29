"""Regression tests for sign and branch errors reported in issue #30430."""
from __future__ import annotations
import sympy as s
from sympy.integrals.meijerint import meijerint_indefinite


def test_line_charge_negative():
    x,a=s.symbols('x a',real=True)
    f=(a/s.sqrt(x*x+a*a))**3
    F=s.integrate(f,x,meijerg=True)
    assert s.simplify((s.diff(F,x)-f).subs({x:1,a:-2}))==0

def test_nested_radical_negative_h():
    x,y,h,w=s.symbols('x y h w',real=True)
    f=s.sqrt((y-x)**2+h*h)**(-3)
    got=s.integrate(f,(x,0,w),(y,0,w),meijerg=True)
    expected=2*(s.sqrt(h*h+w*w)-s.Abs(h))/(h*h)
    assert s.simplify(got.subs({h:-1,w:1})-expected.subs({h:-1,w:1}))==0

def test_forced_meijer_abs_sign():
    x=s.symbols('x')
    assert s.simplify(s.integrate(x*s.sqrt(s.Abs(x)),(x,-1,0),meijerg=True)+s.Rational(2,5))==0

def test_shifted_complex_radical_negative_real_x():
    x=s.symbols('x')
    f=1/s.sqrt((x-s.I)**2-1)
    F=s.integrate(f,x,meijerg=True)
    got=s.N(s.diff(F,x).subs({x:-2}),30)
    want=s.N(f.subs({x:-2}),30)
    assert abs(complex(got-want))<1e-23

def test_erf_cubic_complex():
    x=s.symbols('x')
    f=s.erf(x**3)
    F=s.integrate(f,x,meijerg=True)
    assert abs(complex(s.N(s.diff(F,x).subs(x,s.I)-f.subs(x,s.I),25)))<1e-18

def test_negative_shifted_power():
    x,a,b=s.symbols('x a b')
    f=(b+x)**(-a)
    F=s.integrate(f,x,meijerg=True)
    assert s.simplify((s.diff(F,x)-f).subs({x:3,b:-2,a:s.S.Half}))==0

def test_forced_meijer_sin_abs_complete():
    x=s.symbols('x',real=True)
    f=s.sin(x/s.sqrt(s.Abs(x)))
    answer=s.integrate(f,(x,-1,1),meijerg=True)
    assert not answer.has(s.Integral)
    assert s.simplify(answer)==0


def test_abs_reversed_limits():
    x = s.Symbol('x')
    f = x*s.sqrt(s.Abs(x))
    for a, b, expected in [
        (0, -1, s.Rational(2, 5)),
        (-1, -2, (8*s.sqrt(2) - 2)/5),
        (2, -1, (2 - 8*s.sqrt(2))/5),
    ]:
        assert s.integrate(f, (x, a, b), meijerg=True) == expected
        assert s.integrate(f, (x, b, a), meijerg=True) == -expected
    assert s.integrate(f, (x, 0, -1), meijerg=True,
                       conds='separate') == (s.Rational(2, 5), s.true)


def test_shifted_radical_variable_offset():
    x = s.Symbol('x', real=True)
    for c in (x**4 + 1, s.exp(x)):
        f = 1/s.sqrt((x - s.I)**2 - c)
        primitive = meijerint_indefinite(f, x)
        if primitive is not None:
            assert s.simplify(primitive.diff(x) - f) == 0

    f = 1/s.sqrt((x - s.I)**2 - 2)
    primitive = meijerint_indefinite(f, x)
    assert primitive is not None and not primitive.has(s.Integral)
    for point in (-1, 1):
        assert s.expand_complex((primitive.diff(x) - f).subs(x, point)) == 0


def test_shifted_abs_reflection():
    x = s.Symbol('x', real=True)
    f = x*s.Abs(x + s.S.Half)
    for a, b, expected in [(-1, 0, -s.Rational(1, 8)),
                           (-1, 1, s.Rational(11, 24))]:
        assert s.integrate(f, (x, a, b), meijerg=True) == expected
        assert s.integrate(f, (x, b, a), meijerg=True) == -expected


def test_shifted_radical_across_cut():
    x = s.Symbol('x', real=True)
    # Re(asinh(1 + 2*I)) = acosh((sqrt(10) + sqrt(2))/2).
    expected = 2*(s.acosh((s.sqrt(10) + s.sqrt(2))/2) - s.asinh(1))
    for a, b in [(0, 1), (1, -1)]:
        f = 1/s.sqrt((x - a - b*s.I)**2 - 1)
        result = s.integrate(f, (x, a - 2, a + 2), meijerg=True)
        assert abs((result - expected).evalf(40)) < s.Rational(1, 10**30)


def test_reciprocal_across_log_cut():
    x, y = s.symbols('x y')
    f = 1/(s.I*x - 1)
    result = s.integrate(f, (x, -2, 2), meijerg=True)
    assert abs((result + 2*s.atan(2)).evalf(40)) < s.Rational(1, 10**30)
    result = s.integrate(f, (x, -2, 2), (y, 0, 2), meijerg=True)
    assert abs((result + 4*s.atan(2)).evalf(40)) < s.Rational(1, 10**30)
