"""Regression tests for sign and branch errors reported in issue #30430."""
from __future__ import annotations
import sympy as s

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
