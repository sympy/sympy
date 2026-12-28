"""Tests for square-free decomposition algorithms and related tools. """
from __future__ import annotations

from sympy.core.symbol import symbols
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.polys.rings import ring
from sympy.polys.domains import FF, GF, ZZ, QQ, ZZ_I, QQ_I, RR
from sympy.polys.specialpolys import f_polys

from sympy.testing.pytest import raises
from sympy.external.gmpy import MPQ

f_0, f_1, f_2, f_3, f_4, f_5, f_6 = f_polys()

def test_dup_sqf():
    R, x = ring("x", ZZ)

    assert R.dup_sqf_part(0) == 0
    assert R.dup_sqf_p(0) is True

    assert R.dup_sqf_part(7) == 1
    assert R.dup_sqf_p(7) is True

    assert R.dup_sqf_part(2*x + 2) == x + 1
    assert R.dup_sqf_p(2*x + 2) is True

    assert R.dup_sqf_part(x**3 + x + 1) == x**3 + x + 1
    assert R.dup_sqf_p(x**3 + x + 1) is True

    assert R.dup_sqf_part(-x**3 + x + 1) == x**3 - x - 1
    assert R.dup_sqf_p(-x**3 + x + 1) is True

    assert R.dup_sqf_part(2*x**3 + 3*x**2) == 2*x**2 + 3*x
    assert R.dup_sqf_p(2*x**3 + 3*x**2) is False

    assert R.dup_sqf_part(-2*x**3 + 3*x**2) == 2*x**2 - 3*x
    assert R.dup_sqf_p(-2*x**3 + 3*x**2) is False

    assert R.dup_sqf_list(0) == (0, [])
    assert R.dup_sqf_list(1) == (1, [])

    assert R.dup_sqf_list(x) == (1, [(x, 1)])
    assert R.dup_sqf_list(2*x**2) == (2, [(x, 2)])
    assert R.dup_sqf_list(3*x**3) == (3, [(x, 3)])

    assert R.dup_sqf_list(-x**5 + x**4 + x - 1) == \
        (-1, [(x**3 + x**2 + x + 1, 1), (x - 1, 2)])
    assert R.dup_sqf_list(x**8 + 6*x**6 + 12*x**4 + 8*x**2) == \
        ( 1, [(x, 2), (x**2 + 2, 3)])

    assert R.dup_sqf_list(2*x**2 + 4*x + 2) == (2, [(x + 1, 2)])

    R, x = ring("x", QQ)
    assert R.dup_sqf_list(2*x**2 + 4*x + 2) == (2, [(x + 1, 2)])

    R, x = ring("x", FF(2))
    assert R.dup_sqf_list(0) == (0, [])
    assert R.dup_sqf_list(0, all=True) == (0, [])
    assert R.dup_sqf_list(x**2 + 1) == (1, [(x + 1, 2)])

    R, x = ring("x", FF(3))
    assert R.dup_sqf_list(x**10 + 2*x**7 + 2*x**4 + x) == \
        (1, [(x, 1),
             (x + 1, 3),
             (x + 2, 6)])

    R1, x = ring("x", ZZ)
    R2, y = ring("y", FF(3))

    f = x**3 + 1
    g = y**3 + 1

    assert R1.dup_sqf_part(f) == f
    assert R2.dup_sqf_part(g) == y + 1

    assert R1.dup_sqf_p(f) is True
    assert R2.dup_sqf_p(g) is False

    R, x, y = ring("x,y", ZZ)

    A = x**4 - 3*x**2 + 6
    D = x**6 - 5*x**4 + 5*x**2 + 4

    f, g = D, R.dmp_sub(A, R.dmp_mul(R.dmp_diff(D, 1), y))
    res = R.dmp_resultant(f, g)
    h = (4*y**2 + 1).drop(x)

    assert R.drop(x).dup_sqf_list(res) == (45796, [(h, 3)])

    Rt, t = ring("t", ZZ)
    R, x = ring("x", Rt)
    assert R.dup_sqf_list_include(t**3*x**2) == [(t**3, 1), (x, 2)]


def test_dmp_sqf():
    R, x = ring("x", FF(3))
    assert R.dmp_sqf_p(x**3 + 1) is False
    assert R.dmp_sqf_p(x**3 + x + 1) is True

    R, x, y = ring("x,y", FF(3))
    assert R.dmp_sqf_p(x**3 + y**3) is False
    assert R.dmp_sqf_p(x*(x**3 + y**3)) is False
    assert R.dmp_sqf_p(x**3 + y) is True
    assert R.dmp_sqf_p((x**3 + y)*(x + y**3)) is True

    R, x, y = ring("x,y", ZZ)
    assert R.dmp_sqf_part(0) == 0
    assert R.dmp_sqf_p(0) is True

    assert R.dmp_sqf_part(7) == 1
    assert R.dmp_sqf_p(7) is True

    assert R.dmp_sqf_list(3) == (3, [])
    assert R.dmp_sqf_list_include(3) == [(3, 1)]

    R, x, y, z = ring("x,y,z", ZZ)
    assert R.dmp_sqf_p(f_0) is True
    assert R.dmp_sqf_p(f_0**2) is False
    assert R.dmp_sqf_p(f_1) is True
    assert R.dmp_sqf_p(f_1**2) is False
    assert R.dmp_sqf_p(f_2) is True
    assert R.dmp_sqf_p(f_2**2) is False
    assert R.dmp_sqf_p(f_3) is True
    assert R.dmp_sqf_p(f_3**2) is False
    assert R.dmp_sqf_p(f_5) is False
    assert R.dmp_sqf_p(f_5**2) is False

    assert R.dmp_sqf_p(f_4) is True
    assert R.dmp_sqf_part(f_4) == -f_4

    assert R.dmp_sqf_part(f_5) == x + y - z

    R, x, y, z, t = ring("x,y,z,t", ZZ)
    assert R.dmp_sqf_p(f_6) is True
    assert R.dmp_sqf_part(f_6) == f_6

    R, x = ring("x", ZZ)
    f = -x**5 + x**4 + x - 1

    assert R.dmp_sqf_list(f) == (-1, [(x**3 + x**2 + x + 1, 1), (x - 1, 2)])
    assert R.dmp_sqf_list_include(f) == [(-x**3 - x**2 - x - 1, 1), (x - 1, 2)]

    R, x, y = ring("x,y", ZZ)
    f = -x**5 + x**4 + x - 1

    assert R.dmp_sqf_list(f) == (-1, [(x**3 + x**2 + x + 1, 1), (x - 1, 2)])
    assert R.dmp_sqf_list_include(f) == [(-x**3 - x**2 - x - 1, 1), (x - 1, 2)]

    f = -x**2 + 2*x - 1
    assert R.dmp_sqf_list_include(f) == [(-1, 1), (x - 1, 2)]

    f = (y**2 + 1)**2*(x**2 + 2*x + 2)
    assert R.dmp_sqf_p(f) is False
    assert R.dmp_sqf_list(f) == (1, [(x**2 + 2*x + 2, 1), (y**2 + 1, 2)])

    R, x, y = ring("x,y", FF(2))
    raises(NotImplementedError, lambda: R.dmp_sqf_list(y**2 + 1))


def test_dup_gff_list():
    R, x = ring("x", ZZ)

    f = x**5 + 2*x**4 - x**3 - 2*x**2
    assert R.dup_gff_list(f) == [(x, 1), (x + 2, 4)]

    g = x**9 - 20*x**8 + 166*x**7 - 744*x**6 + 1965*x**5 - 3132*x**4 + 2948*x**3 - 1504*x**2 + 320*x
    assert R.dup_gff_list(g) == [(x**2 - 5*x + 4, 1), (x**2 - 5*x + 4, 2), (x, 3)]

    raises(ValueError, lambda: R.dup_gff_list(0))

def test_issue_26178():
    R, x, y, z = ring(['x', 'y', 'z'], QQ)
    assert (x**2 - 2*y**2 + 1).sqf_list() == (MPQ(1,1), [(x**2 - 2*y**2 + 1, 1)])
    assert (x**2 - 2*z**2 + 1).sqf_list() == (MPQ(1,1), [(x**2 - 2*z**2 + 1, 1)])
    assert (y**2 - 2*z**2 + 1).sqf_list() == (MPQ(1,1), [(y**2 - 2*z**2 + 1, 1)])


def test_sqf_list_ring_units():
    # https://github.com/sympy/sympy/issues/32061 (FZ1)
    # https://github.com/sympy/sympy/issues/31289 (T3, E4)
    y, z, w = symbols('y z w')

    def assert_sqf_reconstructs(R, f, exact=True):
        for all_flag in (False, True):
            c, fs = R.dmp_sqf_list(f, all=all_flag)
            prod = R(c)
            for fac, k in fs:
                prod *= fac**k
            if exact:
                assert prod == f
            else:
                assert max((abs(v) for v in (prod - f).values()), default=0) < 1e-10

            fs_inc = R.dmp_sqf_list_include(f, all=all_flag)
            prod_inc = R.one
            for fac, k in fs_inc:
                prod_inc *= fac**k
            if exact:
                assert prod_inc == f
            else:
                assert max((abs(v) for v in (prod_inc - f).values()), default=0) < 1e-10

    # Univariate over QQ[y]
    K = QQ[y]
    Y = K.gens[0]
    R, X = ring('x', K)

    f1 = (X + 1)*(X - Y)**2
    assert R.dup_sqf_list(f1) == (K.one, [(X + 1, 1), (X - Y, 2)])
    assert R.dup_sqf_list_include(f1) == [(X + 1, 1), (X - Y, 2)]

    f2 = (X + 1)*(X - 2)**3*(X - Y)**2
    assert R.dup_sqf_list(f2) == (K.one, [(X + 1, 1), (X - Y, 2), (X - 2, 3)])

    # Non-monic factors over QQ[y] normalize to ground-monic over QQ
    f3 = (2*X + 3*Y)*(X - Y)**2*(5*X - Y**2 + 1)**3
    assert R.dup_sqf_list(f3) == (
        K(250),
        [(X + QQ(3, 2)*Y, 1), (X - Y, 2), (X - QQ(1, 5)*Y**2 + QQ(1, 5), 3)],
    )
    assert_sqf_reconstructs(R, f3)

    # Content carrying a unit factor of QQ[y]
    f4 = (3 - 3*Y)*(X + Y)**2
    assert R.dup_sqf_list(f4) == (3 - 3*Y, [(X + Y, 2)])
    assert R.dup_sqf_list(f4, all=True) == (3 - 3*Y, [(R.one, 1), (X + Y, 2)])
    assert R.dup_sqf_list_include(f4) == [(R(3 - 3*Y), 1), (X + Y, 2)]

    # Non-constant leading coefficients in y
    f5 = (3*Y - 6)*((2*Y + 1)*X + 3)**2*((5*Y**2 + 1)*X - Y)
    assert_sqf_reconstructs(R, f5)

    # Multivariate over QQ[z] (including content/primitive combination and deg_x=0)
    Kz = QQ[z]
    Z = Kz.gens[0]
    Rm, Xm, Ym = ring('x,y', Kz)
    fm1 = QQ(1, 3)*(Xm + Ym)*(Xm - Ym*Z)**2
    assert Rm.dmp_sqf_list(fm1) == (Kz(QQ(1, 3)), [(Xm + Ym, 1), (Xm - Z*Ym, 2)])
    assert Rm.dmp_sqf_list_include(fm1) == [(QQ(1, 3)*Xm + QQ(1, 3)*Ym, 1), (Xm - Z*Ym, 2)]
    assert_sqf_reconstructs(Rm, fm1)
    assert_sqf_reconstructs(Rm, (2*Z - 6)*(3*Ym + Z)**2*(5*Xm + Ym + Z)**3)
    assert_sqf_reconstructs(Rm, (Z**2 - 1)*(2*Ym + Z)**2*(3*Xm + Ym)**2)
    assert_sqf_reconstructs(Rm, (3 - 3*Z)*(Ym + Z)**2)

    # 3 variables over QQ[w]
    Kw = QQ[w]
    W = Kw.gens[0]
    Rm3, X3, Y3, Z3 = ring('x,y,z', Kw)
    assert_sqf_reconstructs(
        Rm3, (2*W - 4)*(3*Z3 + W)**2*(5*Y3 - Z3 + W)**2*(7*X3 + Y3 - 2*Z3 + W)**3
    )

    # Other coefficient polynomial rings K[y] over a field K
    for K_dom, exact in [
        (QQ_I[y], True),
        (QQ.algebraic_field(sqrt(2))[y], True),
        (QQ.frac_field(z)[y], True),
        (GF(7)[y], True),
        (GF(5)[y], True),
        (GF(3, symmetric=False)[y], True),
        (QQ[z][y], True),
        (RR[y], False),
    ]:
        Rd, Xd = ring('x', K_dom)
        Yd = K_dom.gens[0]
        assert_sqf_reconstructs(Rd, (Xd + Yd)**2*(Xd + 1), exact=exact)
        assert_sqf_reconstructs(Rd, Rd(2 - 2*Yd)*(Xd + Yd)**2, exact=exact)
        assert_sqf_reconstructs(Rd, Rd.zero, exact=exact)

    # Old GlobalPolynomialRing domain
    K_old = QQ.old_poly_ring(y)
    Ro, Xo = ring('x', K_old)
    assert_sqf_reconstructs(Ro, (Xo + 1)*(Xo - K_old.from_sympy(y))**2)

    # ZZ[y] preserves integer primitive factors (units are only +-1)
    Kzz = ZZ[y]
    Yzz = Kzz.gens[0]
    Rzz, Xzz = ring('x', Kzz)
    f_zz = (2*Xzz + 3*Yzz)*(Xzz - Yzz)**2
    assert Rzz.dup_sqf_list(f_zz) == (Kzz.one, [(2*Xzz + 3*Yzz, 1), (Xzz - Yzz, 2)])
    assert Rzz.dup_sqf_list(-f_zz) == (-Kzz.one, [(2*Xzz + 3*Yzz, 1), (Xzz - Yzz, 2)])

    # Gaussian integer rings ZZ_I and ZZ_I[y] (units {1, -1, I, -I})
    Rzi, Xzi = ring('x', ZZ_I)
    zi = ZZ_I(0, 1)
    assert Rzi.dup_sqf_list(Rzi(zi)) == (zi, [])
    assert Rzi.dup_sqf_list(Rzi(-2*zi)) == (-2*zi, [])
    assert Rzi.dup_sqf_list(zi*(Xzi + 1)**2) == (zi, [(Xzi + 1, 2)])
    assert Rzi.dup_sqf_list((zi*Xzi + 1)*(Xzi + 2)**2) == (
        zi, [(Xzi - zi, 1), (Xzi + 2, 2)]
    )
    assert_sqf_reconstructs(Rzi, (ZZ_I(2, 3))*(Xzi + zi)**2*(zi*Xzi + 1))
    assert_sqf_reconstructs(Rzi, (ZZ_I(1, 2)*Xzi + 3)**2*(ZZ_I(2, 1)*Xzi + 1))

    Rzim, Xzim, Yzim = ring('x,y', ZZ_I)
    assert Rzim.dmp_sqf_list(Rzim(zi)) == (zi, [])
    assert_sqf_reconstructs(Rzim, zi*(Xzim + 1)**2*(Yzim + zi)**2)

    Kziy = ZZ_I[y]
    Yzi = Kziy.gens[0]
    Rziy, Xziy = ring('x', Kziy)
    zi_y = Kziy.convert(zi, ZZ_I)
    assert_sqf_reconstructs(Rziy, (zi_y*Xziy + Yzi)**2*(Xziy + 1))
