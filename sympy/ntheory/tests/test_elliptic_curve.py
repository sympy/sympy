from __future__ import annotations
from sympy.core.numbers import Rational
from sympy.ntheory.elliptic_curve import EllipticCurve, EllipticCurvePoint


def test_elliptic_curve():
    # Point addition and multiplication
    e3 = EllipticCurve(-1, 9)
    p = e3(0, 3)
    q = e3(-1, 3)
    r = p + q
    assert r.x == 1 and r.y == -3
    r = 2*p + q
    assert r.x == 35 and r.y == 207
    r = -p + q
    assert r.x == 37 and r.y == 225
    # Verify result in http://www.lmfdb.org/EllipticCurve/Q
    # Discriminant
    assert EllipticCurve(-1, 9).discriminant == -34928
    assert EllipticCurve(-2731, -55146, 1, 0, 1).discriminant == 25088
    # Torsion points
    assert len(EllipticCurve(0, 1).torsion_points()) == 6
    # Issue 28546: -O should return canonical infinity point
    O = EllipticCurvePoint.point_at_infinity(e3)
    assert (-O).x == O.x and (-O).y == O.y and (-O).z == O.z
    # Issue 28529
    curv = EllipticCurve(0, 0, 0, 1, 1, 0)
    assert (curv(0,0,1) + -curv(0,0,1)).z == 0


def test_torsion_points_general_weierstrass():
    # Issue 31417: candidate generation assumed the short Weierstrass form
    # and missed (or invented) torsion points on general models. The
    # expected torsion subgroups below were checked against PARI/GP.
    def coords(curve):
        to_sympy = curve._domain.to_sympy
        return {(to_sympy(p.x), to_sympy(p.y), to_sympy(p.z))
                for p in curve.torsion_points()}

    # y**2 - 2*x*y + 2*y = x**3 + 4*x, torsion subgroup Z/3
    e = EllipticCurve(4, 0, a1=-2, a2=0, a3=2)
    assert coords(e) == {(0, 0, 1), (0, -2, 1), (0, 1, 0)}
    # [a1, a2, a3, a4, a6] = [-2, -1, 0, -5, -3], trivial torsion subgroup
    e = EllipticCurve(-5, -3, a1=-2, a2=-1, a3=0)
    assert coords(e) == {(0, 1, 0)}
    # [a1, a2, a3, a4, a6] = [2, 0, 2, -1, 0], torsion subgroup Z/2
    e = EllipticCurve(-1, 0, a1=2, a2=0, a3=2)
    assert coords(e) == {(-1, 0, 1), (0, 1, 0)}
    # Rational coefficients: y**2 = x**3 + x/4, torsion subgroup Z/4
    e = EllipticCurve(Rational(1, 4), 0)
    assert coords(e) == {(0, 0, 1), (Rational(1, 2), Rational(-1, 2), 1),
                         (Rational(1, 2), Rational(1, 2), 1), (0, 1, 0)}
    # Rational coefficients with a6 != 0: 11a2 (y**2 + y = x**3 - x**2
    # - 10*x - 20) scaled by 1/2. Scaling the coefficients has to weight a6
    # by u**6, otherwise the integral model is wrong. Torsion subgroup Z/5.
    e = EllipticCurve(Rational(-5, 8), Rational(-5, 16),
                      a2=Rational(-1, 4), a3=Rational(1, 8))
    assert coords(e) == {(Rational(5, 4), Rational(5, 8), 1),
                         (Rational(5, 4), Rational(-3, 4), 1),
                         (4, Rational(15, 2), 1), (4, Rational(-61, 8), 1),
                         (0, 1, 0)}


def test_discriminant():
    e = EllipticCurve(-Rational(1, 16), 0)
    assert e.discriminant == Rational(1, 64)
    assert not e.is_singular

    e = EllipticCurve(Rational(1, 16), 0)
    assert e.discriminant == Rational(-1, 64)
    assert not e.is_singular

    e = EllipticCurve(Rational(1, 3), 0)
    assert e.discriminant == Rational(-64, 27)
    assert not e.is_singular

    e = EllipticCurve(Rational(-5, 8), Rational(-5, 16),
                      a2=Rational(-1, 4), a3=Rational(1, 8))
    assert e.discriminant == Rational(-161051, 4096)
    assert not e.is_singular

    e = EllipticCurve(Rational(1, 4), 0)
    assert e.discriminant == -1
    assert isinstance(e.discriminant, int)
    assert not e.is_singular

    e = EllipticCurve(-Rational(3, 4), Rational(1, 4))
    assert e.discriminant == 0
    assert isinstance(e.discriminant, int)
    assert e.is_singular

    e = EllipticCurve(0, 17)
    assert e.discriminant == -124848
    assert isinstance(e.discriminant, int)
    assert not e.is_singular

    e = EllipticCurve(0, 0)
    assert e.discriminant == 0
    assert isinstance(e.discriminant, int)
    assert e.is_singular

    e = EllipticCurve(1, 0, modulus=5)
    assert e.discriminant == 1
    assert isinstance(e.discriminant, int)
    assert not e.is_singular

    e = EllipticCurve(1, 1, modulus=5)
    assert e.discriminant == 4
    assert isinstance(e.discriminant, int)
    assert not e.is_singular

    e = EllipticCurve(1, 0, modulus=19)
    assert e.discriminant == 12
    assert isinstance(e.discriminant, int)
    assert not e.is_singular

    e = EllipticCurve(2, 2, modulus=5)
    assert e.discriminant == 0
    assert isinstance(e.discriminant, int)
    assert e.is_singular

    e = EllipticCurve(1, 0, a3=1, modulus=2)
    assert e.discriminant == 1
    assert isinstance(e.discriminant, int)
    assert not e.is_singular
