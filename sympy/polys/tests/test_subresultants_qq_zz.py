from __future__ import annotations
from sympy.core.symbol import Symbol
from sympy.polys.polytools import (Poly, pquo, prem, sturm, subresultants)
from sympy.matrices import Matrix
from sympy.polys.subresultants_qq_zz import (sylvester, res, res_q, res_z, bezout,
    subresultants_sylv,   modified_subresultants_sylv,
    subresultants_bezout, modified_subresultants_bezout,
    backward_eye,
    sturm_pg, sturm_q, sturm_amv, euclid_pg, euclid_q,
    euclid_amv, modified_subresultants_pg, subresultants_pg,
    subresultants_amv_q, quo_z, rem_z, subresultants_amv,
    modified_subresultants_amv, subresultants_rem,
    subresultants_vv, subresultants_vv_2)


def _polyseq(seq, x):
    return [Poly(p, x) for p in seq]


def test_sylvester():
    x = Symbol('x')

    assert sylvester(x**3 -7, 0, x) == sylvester(x**3 -7, 0, x, 1) == Matrix([[0]])
    assert sylvester(0, x**3 -7, x) == sylvester(0, x**3 -7, x, 1) == Matrix([[0]])
    assert sylvester(x**3 -7, 0, x, 2) == Matrix([[0]])
    assert sylvester(0, x**3 -7, x, 2) == Matrix([[0]])

    assert sylvester(x**3 -7, 7, x).det() == sylvester(x**3 -7, 7, x, 1).det() == 343
    assert sylvester(7, x**3 -7, x).det() == sylvester(7, x**3 -7, x, 1).det() == 343
    assert sylvester(x**3 -7, 7, x, 2).det() == -343
    assert sylvester(7, x**3 -7, x, 2).det() == 343

    assert sylvester(3, 7, x).det() == sylvester(3, 7, x, 1).det() == sylvester(3, 7, x, 2).det() == 1

    assert sylvester(3, 0, x).det() == sylvester(3, 0, x, 1).det() == sylvester(3, 0, x, 2).det() == 1

    assert sylvester(x - 3, x - 8, x) == sylvester(x - 3, x - 8, x, 1) == sylvester(x - 3, x - 8, x, 2) == Matrix([[1, -3], [1, -8]])

    assert sylvester(x**3 - 7*x + 7, 3*x**2 - 7, x) == sylvester(x**3 - 7*x + 7, 3*x**2 - 7, x, 1) == Matrix([[1, 0, -7,  7,  0], [0, 1,  0, -7,  7], [3, 0, -7,  0,  0], [0, 3,  0, -7,  0], [0, 0,  3,  0, -7]])

    assert sylvester(x**3 - 7*x + 7, 3*x**2 - 7, x, 2) == Matrix([
[1, 0, -7,  7,  0,  0], [0, 3,  0, -7,  0,  0], [0, 1,  0, -7,  7,  0], [0, 0,  3,  0, -7,  0], [0, 0,  1,  0, -7,  7], [0, 0,  0,  3,  0, -7]])

def test_subresultants_sylv():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_sylv(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_sylv(p, q, x)[-1] == res(p, q, x)
    assert _polyseq(subresultants_sylv(p, q, x), x) != _polyseq(euclid_amv(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_sylv(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_sylv(p, q, x), x) == _polyseq(euclid_amv(p, q, x), x)

def test_modified_subresultants_sylv():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(modified_subresultants_sylv(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, subresultants_amv(p, q, x), strict=True)], x)
    assert modified_subresultants_sylv(p, q, x)[-1] != res_q(p + x**8, q, x)
    assert _polyseq(modified_subresultants_sylv(p, q, x), x) != _polyseq(sturm_amv(p, q, x), x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(modified_subresultants_sylv(p, q, x), x) == _polyseq(sturm_amv(p, q, x), x)
    assert _polyseq(modified_subresultants_sylv(-p, q, x), x) != _polyseq(sturm_amv(-p, q, x), x)

def test_res():
    x = Symbol('x')

    assert res(3, 5, x) == 1

def test_res_q():
    x = Symbol('x')

    assert res_q(3, 5, x) == 1
    assert res_q(x**2 + 1, 0, x) == res_q(0, x**2 + 1, x) == res_q(0, 0, x) == 0

def test_res_z():
    x = Symbol('x')

    assert res_z(3, 5, x) == 1
    assert res(3, 5, x) == res_q(3, 5, x) == res_z(3, 5, x)
    assert res_z(x**2 + 1, 0, x) == res_z(0, x**2 + 1, x) == res_z(0, 0, x) == 0

def test_bezout():
    x = Symbol('x')

    p = -2*x**5+7*x**3+9*x**2-3*x+1
    q = -10*x**4+21*x**2+18*x-3
    assert bezout(p, q, x, 'bz').det() == sylvester(p, q, x, 2).det()
    assert bezout(p, q, x, 'bz').det() != sylvester(p, q, x, 1).det()
    assert bezout(p, q, x, 'prs') == backward_eye(5) * bezout(p, q, x, 'bz') * backward_eye(5)

def test_subresultants_bezout():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_bezout(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_bezout(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(subresultants_bezout(p, q, x), x) != _polyseq(euclid_amv(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_bezout(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_bezout(p, q, x), x) == _polyseq(euclid_amv(p, q, x), x)

def test_modified_subresultants_bezout():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(modified_subresultants_bezout(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, subresultants_amv(p, q, x), strict=True)], x)
    assert modified_subresultants_bezout(p, q, x)[-1] != sylvester(p + x**8, q, x).det()
    assert _polyseq(modified_subresultants_bezout(p, q, x), x) != _polyseq(sturm_amv(p, q, x), x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(modified_subresultants_bezout(p, q, x), x) == _polyseq(sturm_amv(p, q, x), x)
    assert _polyseq(modified_subresultants_bezout(-p, q, x), x) != _polyseq(sturm_amv(-p, q, x), x)

def test_sturm_pg():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert sturm_pg(p, q, x)[-1] != sylvester(p, q, x, 2).det()
    sam_factors = [1, 1, -1, -1, 1, 1]
    assert _polyseq(sturm_pg(p, q, x), x) == _polyseq([i*j for i,j in zip(sam_factors, euclid_pg(p, q, x), strict=True)], x)

    p = -9*x**5 - 5*x**3 - 9
    q = -45*x**4 - 15*x**2
    assert sturm_pg(p, q, x, 1)[-1] == sylvester(p, q, x, 1).det()
    assert sturm_pg(p, q, x)[-1] != sylvester(p, q, x, 2).det()
    assert sturm_pg(-p, q, x)[-1] == sylvester(-p, q, x, 2).det()
    assert _polyseq(sturm_pg(-p, q, x), x) == _polyseq(modified_subresultants_pg(-p, q, x), x)

def test_sturm_q():
    x = Symbol('x')

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert sturm_q(p, q, x) == sturm(p)
    assert sturm_q(-p, -q, x) != sturm(-p)


def test_sturm_amv():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert sturm_amv(p, q, x)[-1] != sylvester(p, q, x, 2).det()
    sam_factors = [1, 1, -1, -1, 1, 1]
    assert _polyseq(sturm_amv(p, q, x), x) == _polyseq([i*j for i,j in zip(sam_factors, euclid_amv(p, q, x), strict=True)], x)

    p = -9*x**5 - 5*x**3 - 9
    q = -45*x**4 - 15*x**2
    assert sturm_amv(p, q, x, 1)[-1] == sylvester(p, q, x, 1).det()
    assert sturm_amv(p, q, x)[-1] != sylvester(p, q, x, 2).det()
    assert sturm_amv(-p, q, x)[-1] == sylvester(-p, q, x, 2).det()
    assert _polyseq(sturm_pg(-p, q, x), x) == _polyseq(modified_subresultants_pg(-p, q, x), x)


def test_euclid_pg():
    x = Symbol('x')

    p = x**6+x**5-x**4-x**3+x**2-x+1
    q = 6*x**5+5*x**4-4*x**3-3*x**2+2*x-1
    assert euclid_pg(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(euclid_pg(p, q, x), x) == _polyseq(subresultants_pg(p, q, x), x)

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert euclid_pg(p, q, x)[-1] != sylvester(p, q, x, 2).det()
    sam_factors = [1, 1, -1, -1, 1, 1]
    assert _polyseq(euclid_pg(p, q, x), x) == _polyseq([i*j for i,j in zip(sam_factors, sturm_pg(p, q, x), strict=True)], x)


def test_euclid_q():
    x = Symbol('x')

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert euclid_q(p, q, x)[-1] == -sturm(p)[-1]


def test_euclid_amv():
    x = Symbol('x')

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert euclid_amv(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(euclid_amv(p, q, x), x) == _polyseq(subresultants_amv(p, q, x), x)

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert euclid_amv(p, q, x)[-1] != sylvester(p, q, x, 2).det()
    sam_factors = [1, 1, -1, -1, 1, 1]
    assert _polyseq(euclid_amv(p, q, x), x) == _polyseq([i*j for i,j in zip(sam_factors, sturm_amv(p, q, x), strict=True)], x)


def test_modified_subresultants_pg():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(modified_subresultants_pg(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, subresultants_pg(p, q, x), strict=True)], x)
    assert modified_subresultants_pg(p, q, x)[-1] != sylvester(p + x**8, q, x).det()
    assert _polyseq(modified_subresultants_pg(p, q, x), x) != _polyseq(sturm_pg(p, q, x), x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(modified_subresultants_pg(p, q, x), x) == _polyseq(sturm_pg(p, q, x), x)
    assert _polyseq(modified_subresultants_pg(-p, q, x), x) != _polyseq(sturm_pg(-p, q, x), x)


def test_subresultants_pg():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_pg(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_pg(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(subresultants_pg(p, q, x), x) != _polyseq(euclid_pg(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_pg(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_pg(p, q, x), x) == _polyseq(euclid_pg(p, q, x), x)


def test_subresultants_amv_q():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_amv_q(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_amv_q(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(subresultants_amv_q(p, q, x), x) != _polyseq(euclid_amv(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_amv_q(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_amv(p, q, x), x) == _polyseq(euclid_amv(p, q, x), x)


def test_rem_z():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert rem_z(p, -q, x) != prem(p, -q, x)

def test_quo_z():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert quo_z(p, -q, x) != pquo(p, -q, x)

    y = Symbol('y')
    q = 3*x**6 + 5*y**4 - 4*x**2 - 9*x + 21
    assert quo_z(p, -q, x) == pquo(p, -q, x)

def test_subresultants_amv():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_amv(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_amv(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(subresultants_amv(p, q, x), x) != _polyseq(euclid_amv(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_amv(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_amv(p, q, x), x) == _polyseq(euclid_amv(p, q, x), x)


def test_modified_subresultants_amv():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(modified_subresultants_amv(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, subresultants_amv(p, q, x), strict=True)], x)
    assert modified_subresultants_amv(p, q, x)[-1] != sylvester(p + x**8, q, x).det()
    assert _polyseq(modified_subresultants_amv(p, q, x), x) != _polyseq(sturm_amv(p, q, x), x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(modified_subresultants_amv(p, q, x), x) == _polyseq(sturm_amv(p, q, x), x)
    assert _polyseq(modified_subresultants_amv(-p, q, x), x) != _polyseq(sturm_amv(-p, q, x), x)


def test_subresultants_rem():
    x = Symbol('x')

    assert subresultants_rem(x, x**3 + x + 1, x) == [x**3 + x + 1, x, -1]

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_rem(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_rem(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(subresultants_rem(p, q, x), x) != _polyseq(euclid_amv(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_rem(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_rem(p, q, x), x) == _polyseq(euclid_amv(p, q, x), x)


def test_subresultants_vv():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_vv(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_vv(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(subresultants_vv(p, q, x), x) != _polyseq(euclid_amv(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_vv(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_vv(p, q, x), x) == _polyseq(euclid_amv(p, q, x), x)


def test_subresultants_vv_2():
    x = Symbol('x')

    p = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    q = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    assert _polyseq(subresultants_vv_2(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert subresultants_vv_2(p, q, x)[-1] == sylvester(p, q, x).det()
    assert _polyseq(subresultants_vv_2(p, q, x), x) != _polyseq(euclid_amv(p, q, x), x)
    amv_factors = [1, 1, -1, 1, -1, 1]
    assert _polyseq(subresultants_vv_2(p, q, x), x) == _polyseq(
        [i*j for i, j in zip(amv_factors, modified_subresultants_amv(p, q, x), strict=True)], x)

    p = x**3 - 7*x + 7
    q = 3*x**2 - 7
    assert _polyseq(subresultants_vv_2(p, q, x), x) == _polyseq(euclid_amv(p, q, x), x)


def test_subresultants_pg_common_factor():
    # a zero pseudo-remainder must terminate the sequence instead of
    # producing NaN in the Pell-Gordon variables
    x = Symbol("x")

    p = 4*x**3 + 3*x**2 + x + 2
    q = x + 1

    assert subresultants_pg(p, q, x) == [p, q]
    assert modified_subresultants_pg(p, q, x) == [p, q]

    p = 4*x**3 + 3*x**2 + x + 2
    q = 2*x + 2

    assert _polyseq(subresultants_pg(p, q, x), x) == _polyseq(subresultants(p, q, x), x)
    assert _polyseq(modified_subresultants_pg(p, q, x), x) == _polyseq(subresultants(p, q, x), x)

    p = x**3 - x
    q = x**2 - x

    r = [p, q]

    assert subresultants_pg(p, q, x) == r
    assert modified_subresultants_pg(p, q, x) == r
    assert subresultants_pg(x**4 - 1, x**2 - 1, x) == [x**4 - 1, x**2 - 1]
