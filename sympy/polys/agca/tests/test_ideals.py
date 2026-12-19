"""Test ideals.py code."""
from __future__ import annotations

from sympy.core.symbol import symbols
from sympy.polys import GF, QQ, ilex
from sympy.abc import x, y, z
from sympy.testing.pytest import raises


def test_ideal_operations():
    R = QQ.old_poly_ring(x, y)
    I = R.ideal(x)
    J = R.ideal(y)
    S = R.ideal(x*y)
    T = R.ideal(x, y)

    assert not (I == J)
    assert I == I

    assert I.union(J) == T
    assert I + J == T
    assert I + T == T

    assert not I.subset(T)
    assert T.subset(I)

    assert I.product(J) == S
    assert I*J == S
    assert x*J == S
    assert I*y == S
    assert R.convert(x)*J == S
    assert I*R.convert(y) == S

    assert not I.is_zero()
    assert not J.is_whole_ring()

    assert R.ideal(x**2 + 1, x).is_whole_ring()
    assert R.ideal() == R.ideal(0)
    assert R.ideal().is_zero()

    assert T.contains(x*y)
    assert T.subset([x, y])

    assert T.in_terms_of_generators(x) == [R(1), R(0)]

    assert T**0 == R.ideal(1)
    assert T**1 == T
    assert T**2 == R.ideal(x**2, y**2, x*y)
    assert I**5 == R.ideal(x**5)


def test_exceptions():
    I = QQ.old_poly_ring(x).ideal(x)
    J = QQ.old_poly_ring(y).ideal(1)
    raises(ValueError, lambda: I.union(x))
    raises(ValueError, lambda: I + J)
    raises(ValueError, lambda: I * J)
    raises(ValueError, lambda: I.union(J))
    raises(ValueError, lambda: I.saturate(x))
    raises(ValueError, lambda: I.saturate(J))
    assert (I == J) is False
    assert I != J


def test_zero_generators_do_not_change_ideal():
    R = QQ.old_poly_ring(x)

    assert R.ideal(0, x) == R.ideal(x)
    assert R.ideal(0, 0) == R.ideal()
    assert R.ideal(0, x, x) == R.ideal(x)


def test_nontriv_global():
    R = QQ.old_poly_ring(x, y, z)

    def contains(I, f):
        return R.ideal(*I).contains(f)

    assert contains([x, y], x)
    assert contains([x, y], x + y)
    assert not contains([x, y], 1)
    assert not contains([x, y], z)
    assert contains([x**2 + y, x**2 + x], x - y)
    assert not contains([x + y + z, x*y + x*z + y*z, x*y*z], x**2)
    assert contains([x + y + z, x*y + x*z + y*z, x*y*z], x**3)
    assert contains([x + y + z, x*y + x*z + y*z, x*y*z], x**4)
    assert not contains([x + y + z, x*y + x*z + y*z, x*y*z], x*y**2)
    assert contains([x + y + z, x*y + x*z + y*z, x*y*z], x**4 + y**3 + 2*z*y*x)
    assert contains([x + y + z, x*y + x*z + y*z, x*y*z], x*y*z)
    assert contains([x, 1 + x + y, 5 - 7*y], 1)
    assert contains(
        [x**3 + y**3, y**3 + z**3, z**3 + x**3, x**2*y + x**2*z + y**2*z],
        x**3)
    assert not contains(
        [x**3 + y**3, y**3 + z**3, z**3 + x**3, x**2*y + x**2*z + y**2*z],
        x**2 + y**2)

    # compare local order
    assert not contains([x*(1 + x + y), y*(1 + z)], x)
    assert not contains([x*(1 + x + y), y*(1 + z)], x + y)


def test_nontriv_local():
    R = QQ.old_poly_ring(x, y, z, order=ilex)

    def contains(I, f):
        return R.ideal(*I).contains(f)

    assert contains([x, y], x)
    assert contains([x, y], x + y)
    assert not contains([x, y], 1)
    assert not contains([x, y], z)
    assert contains([x**2 + y, x**2 + x], x - y)
    assert not contains([x + y + z, x*y + x*z + y*z, x*y*z], x**2)
    assert contains([x*(1 + x + y), y*(1 + z)], x)
    assert contains([x*(1 + x + y), y*(1 + z)], x + y)


def test_intersection():
    R = QQ.old_poly_ring(x, y, z)
    # SCA, example 1.8.11
    assert R.ideal(x, y).intersect(R.ideal(y**2, z)) == R.ideal(y**2, y*z, x*z)

    assert R.ideal(x, y).intersect(R.ideal()).is_zero()

    R = QQ.old_poly_ring(x, y, z, order="ilex")
    assert R.ideal(x, y).intersect(R.ideal(y**2 + y**2*z, z + z*x**3*y)) == \
        R.ideal(y**2, y*z, x*z)


def test_quotient():
    # SCA, example 1.8.13
    R = QQ.old_poly_ring(x, y, z)
    assert R.ideal(x, y).quotient(R.ideal(y**2, z)) == R.ideal(x, y)


def test_saturate():
    R = QQ.old_poly_ring(x, y)

    assert R.ideal(x*y).saturate(R.ideal(x)) == R.ideal(y)
    assert R.ideal(x**3*y).saturate(R.ideal(x)) == R.ideal(y)
    assert R.ideal(x*y, x*(x - 1)).saturate(R.ideal(x)) == R.ideal(y, x - 1)

    assert R.ideal(x*y).saturate(R.ideal(x, y)) == R.ideal(x*y)
    assert R.ideal(x*y).saturate(R.ideal(x*y)) == R.ideal(1)
    assert R.ideal(x**2, x*y).saturate(R.ideal(x, y)) == R.ideal(x)
    assert R.ideal(x**2, x*y).saturate(R.ideal(x, 0)) == R.ideal(1)

    assert R.ideal(x).saturate(R.ideal(0)) == R.ideal(1)
    assert R.ideal(x).saturate(R.ideal()) == R.ideal(1)
    assert R.ideal(x).saturate(R.ideal(1)) == R.ideal(x)
    assert R.ideal(0).saturate(R.ideal(x)) == R.ideal(0)
    assert R.ideal().saturate(R.ideal(x)) == R.ideal()
    assert R.ideal(1).saturate(R.ideal(x)) == R.ideal(1)
    assert R.ideal(0).saturate(R.ideal(0)) == R.ideal(1)
    assert R.ideal(0).saturate(R.ideal()) == R.ideal(1)

    I = R.ideal(x**2*y, x*y**2, x**2*y**2)
    J = R.ideal(x, x + y, y)
    I_gens_before = list(I.gens)
    J_gens_before = list(J.gens)
    S = I.saturate(J)
    assert S == R.ideal(x*y)
    assert S.saturate(J) == S
    assert list(I.gens) == I_gens_before
    assert list(J.gens) == J_gens_before

    R3 = QQ.old_poly_ring(x, y, z)
    I_geom = R3.ideal(x*(y**2 - x**3), x*z)
    assert I_geom.saturate(R3.ideal(x)) == R3.ideal(y**2 - x**3, z)
    assert I_geom.saturate(R3.ideal(x, y)) == I_geom
    I_emb = R3.ideal(x*(y**2 - x**3), y*(y**2 - x**3), x*z, y*z)
    assert I_emb.saturate(R3.ideal(x, y)) == R3.ideal(y**2 - x**3, z)

    assert R.ideal(
        (x**2 + y**2 - 1)*(x - y),
        (x**2 + y**2 - 1)*(x + y - 2),
    ).saturate(R.ideal(x - y, x + y - 2)) == R.ideal(x**2 + y**2 - 1)
    assert (
        R3.ideal(x**8*y + x**5*z**2, x**6*y**2).saturate(R3.ideal(x))
        == R3.ideal(y**2, y*z**2, z**4, x**3*y + z**2)
    )
    assert R3.ideal((x + y)**4*(x - z), (x + y)**3*(y - z**2)).saturate(
        R3.ideal(x + y)) == R3.ideal(x - z, z**2 - y)

    # M2, Saturation/saturate5.m2: saturate(J, x_1)
    x1, x2, x3, x4, x5 = symbols('x1 x2 x3 x4 x5')
    R5 = QQ.old_poly_ring(x1, x2, x3, x4, x5)
    J5 = R5.ideal(-x2**3 + x1**2*x3, x1**3*x4 - x2**4, x1**4*x5 - x2**5)
    assert J5.saturate(R5.ideal(x1)) == R5.ideal(
        x1*x4 - x2*x3,
        x1*x5 - x2*x4,
        x2*x5 - x3**2,
        x3*x5 - x4**2,
        x2**3 - x1**2*x3,
    )

    # M2, Saturation/saturate-test.m2 (Leslie Roberts): saturate(P, a)
    u, v, a, c = symbols('u v a c')
    R_lr = QQ.old_poly_ring(u, v, a, c)
    P_lr = R_lr.ideal(v**3 - u**3*a**3, u*v**2 - c**2*a**4)
    Q_lr = P_lr.saturate(R_lr.ideal(a))
    assert Q_lr == Q_lr.quotient(R_lr.ideal(a))
    assert Q_lr == R_lr.ideal(
        u**4 - v*a*c**2,
        a**4*c**2 - u*v**2,
        u**3*a**3 - v**3,
    )

    # M2, Saturation/saturate-test.m2: (d^2, d*f, f^2) : (d, f)^inf
    d, f, w = symbols('d f w')
    R6 = QQ.old_poly_ring(d, f, x, y, z, w)
    assert R6.ideal(d**2, d*f, f**2).saturate(R6.ideal(d, f)) == R6.ideal(1)

    assert (
        R.ideal(x*y*(1 + x), y**2).saturate(R.ideal(x))
        == R.ideal(y*(1 + x), y**2)
    )
    Rl = QQ.old_poly_ring(x, y, order=ilex)
    assert Rl.ideal(x*y*(1 + x), y**2).saturate(Rl.ideal(x)) == Rl.ideal(y)
    assert Rl.ideal(x**2*(1 + x), x*y).saturate(Rl.ideal(x)) == Rl.ideal(1)


def test_saturate_finite_field():
    R = GF(5).old_poly_ring(x, y)

    assert R.ideal(x**3*y).saturate(R.ideal(x)) == R.ideal(y)
    assert R.ideal(x**2, x*y).saturate(R.ideal(x, y)) == R.ideal(x)
    assert R.ideal(x**5 + y**5).saturate(R.ideal(x + y)) == R.ideal(1)


def test_reduction():
    from sympy.polys.distributedmodules import sdm_nf_buchberger_reduced
    R = QQ.old_poly_ring(x, y)
    I = R.ideal(x**5, y)
    e = R.convert(x**3 + y**2)
    assert I.reduce_element(e) == e
    assert I.reduce_element(e, NF=sdm_nf_buchberger_reduced) == R.convert(x**3)
