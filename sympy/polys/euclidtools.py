"""Euclidean algorithms, GCDs, LCMs and polynomial remainder sequences. """

from __future__ import annotations

from functools import cache
import math
import operator
from typing import overload, Literal, TYPE_CHECKING

from sympy.polys.densearith import (
    dup_sub_mul,
    dup_neg, dmp_neg,
    dmp_add,
    dmp_sub,
    dup_mul, dmp_mul,
    dmp_sqr, dmp_pow,
    dup_div, dmp_div,
    dup_rem,
    dup_quo, dmp_quo,
    dup_prem, dmp_prem,
    dup_mul_ground, dmp_mul_ground,
    dmp_mul_term,
    dup_exquo_ground,
    dmp_quo_ground,
    dmp_exquo_ground,
    dup_max_norm, dmp_max_norm, dmp_l1_norm)
from sympy.polys.densebasic import (
    dup, dmp, _dup, _dmp,
    dup_strip, dmp_raise,
    dmp_zero, dmp_one, dmp_ground,
    dmp_one_p, dmp_zero_p,
    dmp_zeros,
    dup_degree, dmp_degree, dmp_degree_in,
    dup_LC, dmp_LC, dmp_ground_LC,
    dmp_multi_deflate, dmp_inflate,
    dup_convert, dmp_convert,
    dmp_to_dict, dmp_from_dict,
    dmp_apply_pairs)
from sympy.polys.densetools import (
    dup_clear_denoms, dmp_clear_denoms,
    dup_diff, dmp_diff,
    dup_eval, dmp_eval, dmp_eval_in,
    dup_trunc, dmp_ground_trunc,
    dup_monic, dmp_ground_monic,
    dup_primitive, dmp_ground_primitive,
    dup_extract, dmp_ground_extract)
from sympy.polys.galoistools import (
    gf_int, gf_crt)
from sympy.polys.polyconfig import query
from sympy.polys.polyerrors import (
    MultivariatePolynomialError,
    HeuristicGCDFailed,
    HomomorphismFailed,
    NotInvertible,
    DomainError)

if TYPE_CHECKING:
    from sympy.polys.domains.field import Field
    from sympy.polys.domains.domain import Domain, Er, Ef
    from sympy.polys.monomials import monom
    from sympy.polys.sparsetools import smp


def dup_half_gcdex(f: dup[Ef], g: dup[Ef], K: Field[Ef]) -> tuple[dup[Ef], dup[Ef]]:
    """
    Half extended Euclidean algorithm in `F[x]`.

    Returns ``(s, h)`` such that ``h = gcd(f, g)`` and ``s*f = h (mod g)``.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    >>> f = x**4 - 2*x**3 - 6*x**2 + 12*x + 15
    >>> g = x**3 + x**2 - 4*x - 4

    >>> R.dup_half_gcdex(f, g)
    (-1/5*x + 3/5, x + 1)

    """
    if not K.is_Field:
        raise DomainError("Cannot compute half extended GCD over %s" % K)

    if not f and not g:
        return [], []

    a: dup[Ef]
    b: dup[Ef]

    a, b = [K.one], []

    while g:
        q, r = dup_div(f, g, K)
        f, g = g, r
        a, b = b, dup_sub_mul(a, q, b, K)

    a = dup_exquo_ground(a, dup_LC(f, K), K)
    f = dup_monic(f, K)

    return a, f


def dmp_half_gcdex(f, g, u, K):
    """
    Half extended Euclidean algorithm in `F[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    """
    if not u:
        return dup_half_gcdex(f, g, K)
    else:
        raise MultivariatePolynomialError(f, g)


def dup_gcdex(f: dup[Ef], g: dup[Ef], K: Field[Ef]) -> tuple[dup[Ef], dup[Ef], dup[Ef]]:
    """
    Extended Euclidean algorithm in `F[x]`.

    Returns ``(s, t, h)`` such that ``h = gcd(f, g)`` and ``s*f + t*g = h``.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    >>> f = x**4 - 2*x**3 - 6*x**2 + 12*x + 15
    >>> g = x**3 + x**2 - 4*x - 4

    >>> R.dup_gcdex(f, g)
    (-1/5*x + 3/5, 1/5*x**2 - 6/5*x + 2, x + 1)

    """
    s, h = dup_half_gcdex(f, g, K)

    if not g:
        return s, [], h

    F = dup_sub_mul(h, s, f, K)
    t = dup_quo(F, g, K)

    return s, t, h


def dmp_gcdex(
    f: dmp[Ef], g: dmp[Ef], u: int, K: Field[Ef]
) -> tuple[dmp[Ef], dmp[Ef], dmp[Ef]]:
    """
    Extended Euclidean algorithm in `F[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    """
    if not u:
        return dup_gcdex(f, g, K)
    else:
        raise MultivariatePolynomialError(f, g)


def dup_invert(f: dup[Ef], g: dup[Ef], K: Field[Ef]) -> dup[Ef]:
    """
    Compute multiplicative inverse of `f` modulo `g` in `F[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    >>> f = x**2 - 1
    >>> g = 2*x - 1
    >>> h = x - 1

    >>> R.dup_invert(f, g)
    -4/3

    >>> R.dup_invert(f, h)
    Traceback (most recent call last):
    ...
    NotInvertible: zero divisor

    """
    s, h = dup_half_gcdex(f, g, K)

    if h == [K.one]:
        return dup_rem(s, g, K)
    else:
        raise NotInvertible("zero divisor")


def dmp_invert(f: dmp[Ef], g: dmp[Ef], u: int, K: Field[Ef]) -> dmp[Ef]:
    """
    Compute multiplicative inverse of `f` modulo `g` in `F[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    """
    if not u:
        return dup_invert(f, g, K)
    else:
        raise MultivariatePolynomialError(f, g)


def dup_euclidean_prs(f: dup[Ef], g: dup[Ef], K: Domain[Ef]) -> list[dup[Ef]]:
    """
    Euclidean polynomial remainder sequence (PRS) in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    >>> f = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    >>> g = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21

    >>> prs = R.dup_euclidean_prs(f, g)

    >>> prs[0]
    x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    >>> prs[1]
    3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    >>> prs[2]
    -5/9*x**4 + 1/9*x**2 - 1/3
    >>> prs[3]
    -117/25*x**2 - 9*x + 441/25
    >>> prs[4]
    233150/19773*x - 102500/6591
    >>> prs[5]
    -1288744821/543589225

    """
    prs = [f, g]
    h = dup_rem(f, g, K)

    while h:
        prs.append(h)
        f, g = g, h
        h = dup_rem(f, g, K)

    return prs


def dmp_euclidean_prs(f: dmp[Ef], g: dmp[Ef], u: int, K: Domain[Ef]) -> list[dmp[Ef]]:
    """
    Euclidean polynomial remainder sequence (PRS) in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    """
    if not u:
        return dup_euclidean_prs(f, g, K)
    else:
        raise MultivariatePolynomialError(f, g)


def dup_primitive_prs(f, g, K):
    """
    Primitive polynomial remainder sequence (PRS) in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> f = x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    >>> g = 3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21

    >>> prs = R.dup_primitive_prs(f, g)

    >>> prs[0]
    x**8 + x**6 - 3*x**4 - 3*x**3 + 8*x**2 + 2*x - 5
    >>> prs[1]
    3*x**6 + 5*x**4 - 4*x**2 - 9*x + 21
    >>> prs[2]
    -5*x**4 + x**2 - 3
    >>> prs[3]
    13*x**2 + 25*x - 49
    >>> prs[4]
    4663*x - 6150
    >>> prs[5]
    1

    """
    prs = [f, g]
    _, h = dup_primitive(dup_prem(f, g, K), K)

    while h:
        prs.append(h)
        f, g = g, h
        _, h = dup_primitive(dup_prem(f, g, K), K)

    return prs


def dmp_primitive_prs(f: dmp[Ef], g: dmp[Ef], u: int, K: Domain[Ef]) -> list[dmp[Ef]]:
    """
    Primitive polynomial remainder sequence (PRS) in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    """
    if not u:
        return dup_primitive_prs(f, g, K)
    else:
        raise MultivariatePolynomialError(f, g)


def dup_inner_subresultants(f: dup[Er], g: dup[Er], K: Domain[Er]):
    """
    Subresultant PRS algorithm in `K[x]`.

    Computes the subresultant polynomial remainder sequence (PRS)
    and the non-zero scalar subresultants of `f` and `g`.
    By [1] Thm. 3, these are the constants '-c' (- to optimize
    computation of sign).
    The first subdeterminant is set to 1 by convention to match
    the polynomial and the scalar subdeterminants.
    If 'deg(f) < deg(g)', the subresultants of '(g,f)' are computed.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_inner_subresultants(x**2 + 1, x**2 - 1)
    ([x**2 + 1, x**2 - 1, -2], [1, 1, 4])

    References
    ==========

    .. [1] W.S. Brown, The Subresultant PRS Algorithm.
           ACM Transaction of Mathematical Software 4 (1978) 237-249

    """
    n = dup_degree(f)
    m = dup_degree(g)

    if n < m:
        f, g = g, f
        n, m = m, n

    if not f:
        return [], []

    if not g:
        return [f], [K.one]

    R = [f, g]
    d = n - m

    b = (-K.one)**(d + 1)

    h = dup_prem(f, g, K)
    h = dup_mul_ground(h, b, K)

    lc = dup_LC(g, K)
    c = lc**d

    # Conventional first scalar subdeterminant is 1
    S = [K.one, c]
    c = -c

    while h:
        k = dup_degree(h)
        R.append(h)

        f, g, m, d = g, h, k, m - k

        b = -lc * c**d

        h = dup_prem(f, g, K)
        h = dup_exquo_ground(h, b, K)

        lc = dup_LC(g, K)

        if d > 1:        # abnormal case
            q = c**(d - 1)
            c = K.quo((-lc)**d, q)
        else:
            c = -lc

        S.append(-c)

    return R, S


def dup_subresultants(f, g, K):
    """
    Computes subresultant PRS of two polynomials in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_subresultants(x**2 + 1, x**2 - 1)
    [x**2 + 1, x**2 - 1, -2]

    """
    return dup_inner_subresultants(f, g, K)[0]


def dup_prs_resultant(f, g, K):
    """
    Resultant algorithm in `K[x]` using subresultant PRS.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_prs_resultant(x**2 + 1, x**2 - 1)
    (4, [x**2 + 1, x**2 - 1, -2])

    """
    if not f or not g:
        return (K.zero, [])

    R, S = dup_inner_subresultants(f, g, K)

    if dup_degree(R[-1]) > 0:
        return (K.zero, R)

    return S[-1], R


def dup_resultant(f, g, K, includePRS=False):
    """
    Computes resultant of two polynomials in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_resultant(x**2 + 1, x**2 - 1)
    4

    """
    if includePRS:
        return dup_prs_resultant(f, g, K)
    return dup_prs_resultant(f, g, K)[0]


def dmp_inner_subresultants(f, g, u, K):
    """
    Subresultant PRS algorithm in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    >>> f = 3*x**2*y - y**3 - 4
    >>> g = x**2 + x*y**3 - 9

    >>> a = 3*x*y**4 + y**3 - 27*y + 4
    >>> b = -3*y**10 - 12*y**7 + y**6 - 54*y**4 + 8*y**3 + 729*y**2 - 216*y + 16

    >>> prs = [f, g, a, b]
    >>> sres = [[1], [1], [3, 0, 0, 0, 0], [-3, 0, 0, -12, 1, 0, -54, 8, 729, -216, 16]]

    >>> R.dmp_inner_subresultants(f, g) == (prs, sres)
    True

    """
    if not u:
        return dup_inner_subresultants(f, g, K)

    n = dmp_degree(f, u)
    m = dmp_degree(g, u)

    if n < m:
        f, g = g, f
        n, m = m, n

    if dmp_zero_p(f, u):
        return [], []

    v = u - 1
    if dmp_zero_p(g, u):
        return [f], [dmp_ground(K.one, v, K)]

    R = [f, g]
    d = n - m

    b = dmp_pow(dmp_ground(-K.one, v, K), d + 1, v, K)

    h = dmp_prem(f, g, u, K)
    h = dmp_mul_term(h, b, 0, u, K)

    lc = dmp_LC(g, K)
    c = dmp_pow(lc, d, v, K)

    S = [dmp_ground(K.one, v, K), c]
    c = dmp_neg(c, v, K)

    while not dmp_zero_p(h, u):
        k = dmp_degree(h, u)
        R.append(h)

        f, g, m, d = g, h, k, m - k

        b = dmp_mul(dmp_neg(lc, v, K),
                    dmp_pow(c, d, v, K), v, K)

        h = dmp_prem(f, g, u, K)
        h = [ dmp_quo(ch, b, v, K) for ch in h ]

        lc = dmp_LC(g, K)

        if d > 1:
            p = dmp_pow(dmp_neg(lc, v, K), d, v, K)
            q = dmp_pow(c, d - 1, v, K)
            c = dmp_quo(p, q, v, K)
        else:
            c = dmp_neg(lc, v, K)

        S.append(dmp_neg(c, v, K))

    return R, S


def dmp_subresultants(f, g, u, K):
    """
    Computes subresultant PRS of two polynomials in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    >>> f = 3*x**2*y - y**3 - 4
    >>> g = x**2 + x*y**3 - 9

    >>> a = 3*x*y**4 + y**3 - 27*y + 4
    >>> b = -3*y**10 - 12*y**7 + y**6 - 54*y**4 + 8*y**3 + 729*y**2 - 216*y + 16

    >>> R.dmp_subresultants(f, g) == [f, g, a, b]
    True

    """
    return dmp_inner_subresultants(f, g, u, K)[0]


def dmp_prs_resultant(f, g, u, K):
    """
    Resultant algorithm in `K[X]` using subresultant PRS.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    >>> f = 3*x**2*y - y**3 - 4
    >>> g = x**2 + x*y**3 - 9

    >>> a = 3*x*y**4 + y**3 - 27*y + 4
    >>> b = -3*y**10 - 12*y**7 + y**6 - 54*y**4 + 8*y**3 + 729*y**2 - 216*y + 16

    >>> res, prs = R.dmp_prs_resultant(f, g)

    >>> res == b             # resultant has n-1 variables
    False
    >>> res == b.drop(x)
    True
    >>> prs == [f, g, a, b]
    True

    """
    if not u:
        return dup_prs_resultant(f, g, K)

    if dmp_zero_p(f, u) or dmp_zero_p(g, u):
        return (dmp_zero(u - 1, K), [])

    R, S = dmp_inner_subresultants(f, g, u, K)

    if dmp_degree(R[-1], u) > 0:
        return (dmp_zero(u - 1, K), R)

    return S[-1], R


def dmp_zz_modular_resultant(f, g, p, u, K):
    """
    Compute resultant of `f` and `g` modulo a prime `p`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    >>> f = x + y + 2
    >>> g = 2*x*y + x + 3

    >>> R.dmp_zz_modular_resultant(f, g, 5)
    -2*y**2 + 1

    """
    if not u:
        return gf_int(dup_prs_resultant(f, g, K)[0] % p, p)

    v = u - 1

    n = dmp_degree(f, u)
    m = dmp_degree(g, u)

    N = dmp_degree_in(f, 1, u)
    M = dmp_degree_in(g, 1, u)

    B = n*M + m*N

    D, a = [K.one], -K.one
    r = dmp_zero(v, K)

    while dup_degree(D) <= B:
        while True:
            a += K.one

            if a == p:
                raise HomomorphismFailed('no luck')

            F = dmp_eval_in(f, gf_int(a, p), 1, u, K)

            if dmp_degree(F, v) == n:
                G = dmp_eval_in(g, gf_int(a, p), 1, u, K)

                if dmp_degree(G, v) == m:
                    break

        R = dmp_zz_modular_resultant(F, G, p, v, K)
        e = dmp_eval(r, a, v, K)

        if not v:
            R = dup_strip([R], K)
            e = dup_strip([e], K)
        else:
            R = [R]
            e = [e]

        d = K.invert(dup_eval(D, a, K), p)
        d = dup_mul_ground(D, d, K)
        d = dmp_raise(d, v, 0, K)

        c = dmp_mul(d, dmp_sub(R, e, v, K), v, K)
        r = dmp_add(r, c, v, K)

        r = dmp_ground_trunc(r, p, v, K)

        D = dup_mul(D, [K.one, -a], K)
        D = dup_trunc(D, p, K)

    return r


def _collins_crt(r, R, P, p, K):
    """Wrapper of CRT for Collins's resultant algorithm. """
    return gf_int(gf_crt([r, R], [P, p], K), P*p)


def dmp_zz_collins_resultant(f, g, u, K):
    """
    Collins's modular resultant algorithm in `Z[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    >>> f = x + y + 2
    >>> g = 2*x*y + x + 3

    >>> R.dmp_zz_collins_resultant(f, g)
    -2*y**2 - 5*y + 1

    """

    n = dmp_degree(f, u)
    m = dmp_degree(g, u)

    if n < 0 or m < 0:
        return dmp_zero(u - 1, K)

    v = u - 1

    if u:
        # Each Sylvester determinant term multiplies m coefficients of f
        # and n of g. The l1 norm bounds their polynomial products.
        A = max(dmp_l1_norm(c, v, K) for c in f)
        B = max(dmp_l1_norm(c, v, K) for c in g)
    else:
        A = dup_max_norm(_dup(f), K)
        B = dup_max_norm(_dup(g), K)

    a = dmp_ground_LC(f, u, K)
    b = dmp_ground_LC(g, u, K)

    B = K(2)*K.factorial(K(n + m))*A**m*B**n
    r, p, P = dmp_zero(v, K), K.one, K.one

    from sympy.ntheory import nextprime

    while P <= B:
        p = K(nextprime(p))

        while not (a % p) or not (b % p):
            p = K(nextprime(p))

        F = dmp_ground_trunc(f, p, u, K)
        G = dmp_ground_trunc(g, p, u, K)

        try:
            R = dmp_zz_modular_resultant(F, G, p, u, K)
        except HomomorphismFailed:
            continue

        if K.is_one(P):
            r = R
        else:
            r = dmp_apply_pairs(r, R, _collins_crt, (P, p, K), v, K)

        P *= p

    return r


def dmp_qq_collins_resultant(f, g, u, K0):
    """
    Collins's modular resultant algorithm in `Q[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x,y = ring("x,y", QQ)

    >>> f = QQ(1,2)*x + y + QQ(2,3)
    >>> g = 2*x*y + x + 3

    >>> R.dmp_qq_collins_resultant(f, g)
    -2*y**2 - 7/3*y + 5/6

    """
    n = dmp_degree(f, u)
    m = dmp_degree(g, u)

    if n < 0 or m < 0:
        return dmp_zero(u - 1, K0)

    K1 = K0.get_ring()

    cf, f = dmp_clear_denoms(f, u, K0, K1)
    cg, g = dmp_clear_denoms(g, u, K0, K1)

    f = dmp_convert(f, u, K0, K1)
    g = dmp_convert(g, u, K0, K1)

    r = dmp_zz_collins_resultant(f, g, u, K1)
    r = dmp_convert(r, u - 1, K1, K0)

    c = K0.convert(cf**m * cg**n, K1)

    return dmp_exquo_ground(r, c, u - 1, K0)


@overload
def dmp_resultant(
    f: dmp[Er], g: dmp[Er], u: int, K: Domain[Er], includePRS: Literal[False] = ...
) -> dmp[Er] | Er: ...


@overload
def dmp_resultant(
    f: dmp[Er],
    g: dmp[Er],
    u: int,
    K: Domain[Er],
    includePRS: Literal[True],
) -> tuple[dmp[Er] | Er, list[dmp[Er]]]: ...


def dmp_resultant(
    f: dmp[Er], g: dmp[Er], u: int, K: Domain[Er], includePRS: bool = False
) -> dmp[Er] | Er | tuple[dmp[Er] | Er, list[dmp[Er]]]:
    """
    Computes resultant of two polynomials in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    >>> f = 3*x**2*y - y**3 - 4
    >>> g = x**2 + x*y**3 - 9

    >>> R.dmp_resultant(f, g)
    -3*y**10 - 12*y**7 + y**6 - 54*y**4 + 8*y**3 + 729*y**2 - 216*y + 16

    """
    if not u:
        return dup_resultant(f, g, K, includePRS=includePRS)

    if includePRS:
        return dmp_prs_resultant(f, g, u, K)

    if K.is_Field:
        if K.is_QQ and query('USE_COLLINS_RESULTANT'):
            return dmp_qq_collins_resultant(f, g, u, K)
    else:
        if K.is_ZZ and query('USE_COLLINS_RESULTANT'):
            return dmp_zz_collins_resultant(f, g, u, K)

    return dmp_prs_resultant(f, g, u, K)[0]



def _dup_prs_discriminant(f: dup[Er], K: Domain[Er]) -> Er:
    """Compute the discriminant of ``f`` in ``K[x]`` via subresultant PRS."""
    d = dup_degree(f)
    s = -1 if ((d * (d - 1)) // 2) % 2 else 1
    c = dup_LC(f, K)

    fp = dup_diff(f, 1, K)
    if not fp:
        return K.zero

    r = dup_resultant(f, fp, K)
    drop = d - 1 - dup_degree(fp)
    if drop:
        r *= c**drop

    return K.quo(r, c*K(s))


def _int_bezout_bareiss(f: list[int]) -> int:
    """Compute the discriminant of an integer polynomial via Bezout-Bareiss."""
    n = len(f) - 1
    c = f[::-1]
    g = [(i + 1)*c[i + 1] for i in range(n)] + [0]
    B = [[0]*n for _ in range(n)]

    for p in range(1, n + 1):
        cp, gp = c[p], g[p]
        for q in range(p):
            if p == n and q == n - 1:
                B[n - 1][n - 1] = n
                continue
            t = cp*g[q] - c[q]*gp
            for k in range(p - q):
                i, j = p - 1 - k, q + k
                if i == n - 1:
                    B[i][j] = g[j]
                elif j == n - 1:
                    B[i][j] = g[i]
                else:
                    B[i][j] += t

    uf = 1
    for k in range(n - 1):
        akk = B[k][k]
        if not akk:
            for i in range(k + 1, n):
                if B[i][k]:
                    B[k], B[i] = B[i], B[k]
                    uf = -uf
                    akk = B[k][k]
                    break
            else:
                return 0
        akkm1 = B[k - 1][k - 1] if k else 1
        bk = B[k]
        for i in range(k + 1, n):
            bi = B[i]
            bik = bi[k]
            for j in range(k + 1, n):
                bi[j] = (bi[j]*akk - bik*bk[j]) // akkm1

    return uf*B[-1][-1]


def _dup_zz_discriminant_int(f: list[int], zz_dom: Domain) -> int:
    """Compute the discriminant of a non-constant integer polynomial ``f``."""
    acc = 1
    while len(f) > 2 and not f[-1]:
        if not f[-2]:
            return 0
        acc *= f[-2]*f[-2]
        f = f[:-1]

    n = len(f) - 1
    if n == 1:
        return acc
    if not any(f[1:-1]):
        s = -1 if ((n*(n - 1)) // 2) % 2 else 1
        return acc*s*(n**n)*(f[0]**(n - 1))*(f[-1]**(n - 1))
    if n == 2:
        a, b, c = f
        return acc*(b*b - 4*a*c)
    if n == 3:
        a, b, c, d = f
        ad = a*d
        return acc*((b*b - 4*a*c)*(c*c - 4*b*d) + ad*(2*b*c - 27*ad))
    if n == 4:
        a, b, c, d, e = f
        ae4 = 4*a*e
        p = b*d - ae4
        q = ae4*c - a*d*d - b*b*e
        csqr = c*c
        return acc*(p*p*(csqr - 4*p) + q*(c*(4*csqr - 18*p) - 27*q))
    if n <= 7:
        return acc*_int_bezout_bareiss(f)
    return acc*int(_dup_prs_discriminant([zz_dom(v) for v in f], zz_dom))


def _bezout_matrix(f, zero, from_int, add, sub, mul):
    """Build the symmetric ``n x n`` Bezout matrix for ``Res(f, f') / lc(f)``."""
    n = len(f) - 1
    c = f[::-1]
    g = [mul(from_int(i + 1), c[i + 1]) for i in range(n)] + [zero]
    B = [[zero for _ in range(n)] for _ in range(n)]

    for p in range(1, n + 1):
        cp, gp = c[p], g[p]
        for q in range(p):
            if p == n and q == n - 1:
                B[n - 1][n - 1] = from_int(n)
                continue
            t = sub(mul(cp, g[q]), mul(c[q], gp))
            for k in range(p - q):
                i, j = p - 1 - k, q + k
                if i == n - 1:
                    B[i][j] = g[j]
                elif j == n - 1:
                    B[i][j] = g[i]
                else:
                    B[i][j] = add(B[i][j], t)

    return B


def _det_laplace_bitmask(B, zero, add, sub, mul):
    """Evaluate ``det(B)`` division-free via column-sorted bitmask memoization."""
    n = len(B)
    col_order = sorted(range(n), key=lambda col: sum(1 for row in range(n) if B[row][col]))
    inv = sum(
        1
        for i in range(n)
        for j in range(i + 1, n)
        if col_order[i] > col_order[j]
    )
    last_col = col_order[-1]

    @cache
    def det(mask: int, depth: int):
        if depth == n - 1:
            row = (mask & -mask).bit_length() - 1
            return B[row][last_col]
        col = col_order[depth]
        acc = zero
        sign = 0
        m = mask
        while m:
            lsb = m & -m
            row = lsb.bit_length() - 1
            val = B[row][col]
            if val:
                term = mul(val, det(mask ^ lsb, depth + 1))
                acc = sub(acc, term) if (sign & 1) else add(acc, term)
            m ^= lsb
            sign += 1
        return acc

    res = det((1 << n) - 1, 0)
    return sub(zero, res) if (inv & 1) else res


def _supports_bareiss(K: Domain) -> bool:
    """Return True if ``K`` is an exact integral domain suitable for ``ddm_idet``."""
    if K.is_ZZ or K.is_QQ or K.is_FF or K.is_ZZ_I or K.is_QQ_I or K.is_AlgebraicField:
        return True
    if K.is_FractionField:
        return True
    if K.is_Poly:
        return _supports_bareiss(K.dom) # type: ignore[attr-defined]
    return False


def _use_laplace_bezout(B: list[list], n: int) -> bool:
    """Return True when the Bezout matrix size/sparsity avoids exponential Laplace blowup."""
    if n <= 8:
        return True
    if n <= 12:
        nnz = sum(1 for row in B for val in row if val)
        return nnz <= 4*n
    return False


def _dup_bezout_discriminant(f: dup[Er], K: Domain[Er]) -> Er:
    """Compute the discriminant of ``f`` in ``K[x]`` via Bezout determinant or PRS."""
    n = len(f) - 1
    B = _bezout_matrix(f, K.zero, K, operator.add, operator.sub, operator.mul)
    if _use_laplace_bezout(B, n):
        return _det_laplace_bitmask(B, K.zero, operator.add, operator.sub, operator.mul)
    if _supports_bareiss(K):
        from sympy.polys.matrices.dense import ddm_idet
        return ddm_idet(B, K)
    return _dup_prs_discriminant(f, K)


def _sylvester_var_bound(degs: list[int], deg_w: int) -> int:
    """Upper bound on parameter degree of ``disc(f)`` from Sylvester columns."""
    total = 0
    for col in range(2*deg_w - 1):
        mx = -1
        for r in range(deg_w - 1):
            j = col - r
            if 0 <= j <= deg_w and degs[j] > mx:
                mx = degs[j]
        for r in range(deg_w):
            j = col - r
            if 0 <= j < deg_w and degs[j] > mx:
                mx = degs[j]
        if mx < 0:
            return -1
        total += mx
    return total - degs[0]


def _dict_to_dense_int(d: dict[monom, int], degs: list[int]):
    """Convert a sparse integer polynomial dict into ascending nested lists."""
    if not degs:
        return d.get((), 0)
    D = degs[0]
    sub_degs = degs[1:]
    buckets: list[dict[monom, int]] = [{} for _ in range(D + 1)]
    for mon, coeff in d.items():
        buckets[mon[0]][mon[1:]] = coeff
    if not sub_degs:
        return [b.get((), 0) for b in buckets]
    return [_dict_to_dense_int(b, sub_degs) if b else None for b in buckets]


def _dense_copy_int(p, level: int):
    if level == 1:
        return list(p)
    return [_dense_copy_int(sub, level - 1) if sub is not None else None for sub in p]


def _dense_scale_int(p, xv: int, level: int) -> None:
    if level == 1:
        for i in range(len(p)):
            p[i] *= xv
        return
    for sub in p:
        if sub is not None:
            _dense_scale_int(sub, xv, level - 1)


def _dense_scale_add_int(acc, xv: int, add, level: int) -> None:
    if level == 1:
        if add is None:
            for i in range(len(acc)):
                acc[i] *= xv
        else:
            la, lb = len(acc), len(add)
            if lb > la:
                acc.extend([0]*(lb - la))
            for i in range(len(acc)):
                acc[i] = acc[i]*xv + (add[i] if i < lb else 0)
        return
    if add is None:
        for sub in acc:
            if sub is not None:
                _dense_scale_int(sub, xv, level - 1)
        return
    la, lb = len(acc), len(add)
    if lb > la:
        acc.extend([None]*(lb - la))
    for i in range(len(acc)):
        bi = add[i] if i < lb else None
        if acc[i] is None:
            if bi is not None:
                acc[i] = _dense_copy_int(bi, level - 1)
        else:
            _dense_scale_add_int(acc[i], xv, bi, level - 1)


def _dense_eval_int(p, xv: int, level: int):
    """Evaluate ascending dense integer polynomial ``p`` at outermost ``xv``."""
    if p is None:
        return 0 if level == 1 else None
    if level == 1:
        if not xv:
            return p[0]
        res = 0
        for c in reversed(p):
            res = res*xv + c
        return res
    if not xv:
        return _dense_copy_int(p[0], level - 1) if p[0] is not None else None
    acc = None
    for sub in reversed(p):
        if acc is None:
            if sub is not None:
                acc = _dense_copy_int(sub, level - 1)
        else:
            _dense_scale_add_int(acc, xv, sub, level - 1)
    return acc


def _dense_has_nonzero(p, level: int) -> bool:
    if p is None:
        return False
    if level == 1:
        return any(p)
    return any(_dense_has_nonzero(sub, level - 1) for sub in p)


def _sym_int_points():
    yield 0
    k = 1
    while True:
        yield k
        yield -k
        k += 1


def _newton_1d_rows(ys_rows: list[list[int]], pts: list[int], D: int, L: int) -> list[int]:
    """Interpolate ``D + 1`` vector-valued points into flat row-major coefficients."""
    dd = [list(r) for r in ys_rows]
    for j in range(1, D + 1):
        for i in range(D, j - 1, -1):
            step = pts[i] - pts[i - j]
            cur, prev = dd[i], dd[i - 1]
            for col in range(L):
                cur[col] = (cur[col] - prev[col]) // step

    out = [[0]*L for _ in range(D + 1)]
    out[0] = dd[D]
    for i in range(D - 1, -1, -1):
        p = pts[i]
        deg = D - i
        row_dd = dd[i]
        for k in range(deg, 0, -1):
            ck, ck1 = out[k], out[k - 1]
            for col in range(L):
                ck[col] = ck1[col] - p*ck[col]
        c0 = out[0]
        for col in range(L):
            c0[col] = row_dd[col] - p*c0[col]

    flat: list[int] = []
    for r in out:
        flat.extend(r)
    return flat


def _mv_flat_zz_interp(f_dense: list, bounds: list[int], zz_dom: Domain) -> list[int]:
    """Recursively evaluate and interpolate the discriminant over ``ZZ``."""
    m = len(bounds)
    if m == 1:
        D = bounds[0]
        pts: list[int] = []
        ys: list[list[int]] = []
        pg = _sym_int_points()
        while len(pts) <= D:
            xv = next(pg)
            lc = _dense_eval_int(f_dense[0], xv, 1)
            if lc:
                fx = [lc] + [_dense_eval_int(p, xv, 1) for p in f_dense[1:]]
                pts.append(xv)
                ys.append([_dup_zz_discriminant_int(fx, zz_dom)])
        return _newton_1d_rows(ys, pts, D, 1)

    D = bounds[0]
    rem = bounds[1:]
    pts = []
    ys = []
    pg = _sym_int_points()
    while len(pts) <= D:
        xv = next(pg)
        sub_lc = _dense_eval_int(f_dense[0], xv, m)
        if _dense_has_nonzero(sub_lc, m - 1):
            pts.append(xv)
            sub_f = [sub_lc] + [_dense_eval_int(p, xv, m) for p in f_dense[1:]]
            ys.append(_mv_flat_zz_interp(sub_f, rem, zz_dom))
    return _newton_1d_rows(ys, pts, D, len(ys[0]))


def _composite_dicts_discriminant(
    dicts_k: list[dict[monom, Er]], ngens: int, K0: Domain[Er]
) -> dict[monom, Er] | None:
    """Compute multivariate parameter discriminant over ``ZZ`` or ``QQ`` if interpolation is favorable."""
    n = len(dicts_k) - 1
    zz_dom = K0 if K0.is_ZZ else K0.get_ring()

    dicts: list[dict[monom, int]]
    if K0.is_QQ:
        denom_lcm = 1
        for cd_k in dicts_k:
            for coeff in cd_k.values():
                denom_lcm = math.lcm(denom_lcm, int(K0.denom(coeff)))
        dicts = [
            {mon: int(K0.numer(c))*(denom_lcm // int(K0.denom(c))) for mon, c in cd_k.items()}
            for cd_k in dicts_k
        ]
    else:
        denom_lcm = 1
        dicts = [{mon: int(K0.numer(c)) for mon, c in cd_k.items()} for cd_k in dicts_k]

    g_int = math.gcd(*(c for cd in dicts for c in cd.values()))
    if g_int > 1:
        dicts = [{mon: c // g_int for mon, c in cd.items()} for cd in dicts]

    min_exp = [min((mon[vi] for cd in dicts for mon in cd)) for vi in range(ngens)]
    if any(min_exp):
        dicts = [
            {tuple(e - m_e for e, m_e in zip(mon, min_exp)): c for mon, c in cd.items()}
            for cd in dicts
        ]

    deflate_strides = [0]*ngens
    for cd in dicts:
        for mon in cd:
            for vi, exp in enumerate(mon):
                deflate_strides[vi] = math.gcd(deflate_strides[vi], exp)
    for vi, step in enumerate(deflate_strides):
        if not step:
            deflate_strides[vi] = 1
    if any(step > 1 for step in deflate_strides):
        deflated = [
            {tuple(exp // step for exp, step in zip(mon, deflate_strides)): c for mon, c in cd.items()}
            for cd in dicts
        ]
    else:
        deflated = dicts

    active: list[tuple[int, int]] = []
    for vi in range(ngens):
        var_degs = [max((mon[vi] for mon in cd), default=-1) for cd in deflated]
        if max(var_degs) > 0:
            bound = _sylvester_var_bound(var_degs, n)
            if bound < 0:
                return {}
            active.append((bound, vi))

    cg = math.gcd(g_int, denom_lcm)
    num_pow = (g_int // cg)**(2*n - 2)
    den_pow = (denom_lcm // cg)**(2*n - 2)

    def _convert_coeff(val: int) -> Er:
        v = val*num_pow
        if den_pow == 1:
            return K0(v)
        return K0.exquo(K0(v), K0(den_pow))

    if not active:
        zero_mon = (0,)*ngens
        scalar_val = _dup_zz_discriminant_int([cd.get(zero_mon, 0) for cd in deflated], zz_dom)
        if not scalar_val:
            return {}
        out_mon = tuple(m_e*(2*n - 2) for m_e in min_exp)
        return {out_mon: _convert_coeff(scalar_val)}

    active.sort()
    bounds = [b for b, _ in active]
    act_vars = [vi for _, vi in active]

    n_pts = math.prod(b + 1 for b in bounds)
    nnz_c = sum(1 for cd in deflated if cd)
    avg_terms = sum(len(cd) for cd in deflated) / nnz_c

    if n == 4:
        use_interp = len(act_vars) >= 2 and avg_terms >= 16 and n_pts <= 50_000
    else:
        use_interp = n_pts <= 200_000 and (
            len(act_vars) == 1
            or n_pts <= 100*(avg_terms*avg_terms)*(1 << min(n - 3, 6))
        )

    if not use_interp:
        return None

    proj = [
        {tuple(mon[vi] for vi in act_vars): c for mon, c in cd.items()}
        for cd in deflated
    ]
    max_degs = [
        max((mon[ai] for cd in proj for mon in cd), default=0)
        for ai in range(len(act_vars))
    ]
    f_dense = [_dict_to_dense_int(cd, max_degs) if cd else None for cd in proj]

    flat = _mv_flat_zz_interp(f_dense, bounds, zz_dom)
    base_mon = [m_e*(2*n - 2) for m_e in min_exp]
    m_act = len(act_vars)
    exps = [0]*m_act
    res: dict[monom, Er] = {}

    for val in flat:
        if val:
            full = list(base_mon)
            for ai, vi in enumerate(act_vars):
                full[vi] += exps[ai]*deflate_strides[vi]
            res[tuple(full)] = _convert_coeff(val)
        pos = m_act - 1
        while pos >= 0:
            exps[pos] += 1
            if exps[pos] <= bounds[pos]:
                break
            exps[pos] = 0
            pos -= 1

    return res


def _dup_discriminant_explicit(f: dup[Er], K: Domain[Er]) -> Er:
    """Discriminant of ``f`` of degree 2, 3 or 4 in ``K[x]`` by formula. """
    if len(f) == 3:
        a, b, c = f
        return b*b - 4*a*c
    elif len(f) == 4:
        a, b, c, d = f
        ad = a*d
        return (b*b - 4*a*c)*(c*c - 4*b*d) + ad*(2*b*c - 27*ad)
    elif len(f) == 5:
        a, b, c, d, e = f
        ae4 = 4*a*e
        p = b*d - ae4
        q = ae4*c - a*d**2 - b**2*e
        csqr = c**2
        return p**2*(csqr - 4*p) + q*(c*(4*csqr - 18*p) - 27*q)
    else:
        assert False


def dup_discriminant(f: dup[Er], K: Domain[Er]) -> Er:
    """
    Computes discriminant of a polynomial in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_discriminant(x**2 + 2*x + 3)
    -8

    """
    d = dup_degree(f)

    if d <= 0:
        return K.zero
    if d == 1:
        return K.one
    if not K.is_Exact:
        return _dup_prs_discriminant(f, K)

    factor = K.one
    while len(f) > 2 and not f[-1]:
        if not f[-2]:
            return K.zero
        factor *= f[-2]*f[-2]
        f = f[:-1]

    d = dup_degree(f)
    if d == 1:
        return factor
    if not any(f[1:-1]):
        s = -1 if ((d*(d - 1)) // 2) % 2 else 1
        return factor*K(s)*(K(d)**d)*(f[0]**(d - 1))*(f[-1]**(d - 1))

    if K.is_ZZ:
        return factor*K(_dup_zz_discriminant_int([int(c) for c in f], K))
    if K.is_QQ:
        zz_dom = K.get_ring()
        common, fz = dup_clear_denoms(f, K, zz_dom, convert=True)
        val = _dup_zz_discriminant_int([int(c) for c in fz], zz_dom)
        return factor*K.exquo(K(val), K(common)**(2*d - 2))

    if K.is_Poly and (K.dom.is_ZZ or K.dom.is_QQ) and d >= 4: # type: ignore[attr-defined]
        res_dict = _composite_dicts_discriminant(
            [c.to_dict() for c in f], len(K.gens), K.dom # type: ignore[attr-defined]
        )
        if res_dict is not None:
            return factor*K.new(res_dict)

    if d <= 4:
        return factor*_dup_discriminant_explicit(f, K)
    if K.is_Poly or K.is_FractionField:
        return factor*_dup_bezout_discriminant(f, K)
    return factor*_dup_prs_discriminant(f, K)


def _dmp_discriminant_explicit(f: dmp[Er], u: int, K: Domain[Er]) -> dmp[Er]:
    """Discriminant of ``f`` of degree 2, 3 or 4 in ``K[X]`` by formula. """
    assert u
    v = u - 1

    if len(f) == 3:
        a, b, c = f
        ac = dmp_mul(a, c, v, K)
        return dmp_sub(dmp_sqr(b, v, K), dmp_mul_ground(ac, K(4), v, K), v, K)
    elif len(f) == 4:
        a, b, c, d = f
        ad = dmp_mul(a, d, v, K)
        ac4 = dmp_mul_ground(dmp_mul(a, c, v, K), K(4), v, K)
        bd4 = dmp_mul_ground(dmp_mul(b, d, v, K), K(4), v, K)
        bc2 = dmp_mul_ground(dmp_mul(b, c, v, K), K(2), v, K)

        # (b^2 - 4ac)(c^2 - 4bd) + ad(2bc - 27ad)
        left = dmp_sub(dmp_sqr(b, v, K), ac4, v, K)
        right = dmp_sub(dmp_sqr(c, v, K), bd4, v, K)
        cross = dmp_sub(bc2, dmp_mul_ground(ad, K(27), v, K), v, K)
        return dmp_add(dmp_mul(left, right, v, K), dmp_mul(ad, cross, v, K), v, K)
    elif len(f) == 5:
        a, b, c, d, e = f
        ae4 = dmp_mul_ground(dmp_mul(a, e, v, K), K(4), v, K)
        p = dmp_sub(dmp_mul(b, d, v, K), ae4, v, K)
        ad2 = dmp_mul(a, dmp_sqr(d, v, K), v, K)
        b2e = dmp_mul(dmp_sqr(b, v, K), e, v, K)
        q = dmp_sub(dmp_mul(ae4, c, v, K), dmp_add(ad2, b2e, v, K), v, K)

        # p^2(c^2 - 4p) + q(c(4c^2 - 18p) - 27q)
        csqr = dmp_sqr(c, v, K)
        psqr = dmp_sqr(p, v, K)
        csqr4 = dmp_mul_ground(csqr, K(4), v, K)
        p18 = dmp_mul_ground(p, K(18), v, K)
        left = dmp_sub(csqr, dmp_mul_ground(p, K(4), v, K), v, K)
        inner = dmp_sub(csqr4, p18, v, K)
        right = dmp_sub(dmp_mul(c, inner, v, K), dmp_mul_ground(q, K(27), v, K), v, K)
        return dmp_add(dmp_mul(psqr, left, v, K), dmp_mul(q, right, v, K), v, K)
    else:
        assert False


def _dmp_prs_discriminant(f: dmp[Er], u: int, K: Domain[Er]) -> dmp[Er] | Er:
    """Compute the discriminant of ``f`` in ``K[X]`` via multivariate subresultant PRS."""
    d, v = dmp_degree(f, u), u - 1
    s = (-1)**((d*(d - 1)) // 2)
    c = dmp_LC(f, K)

    fp = dmp_diff(f, 1, u, K)
    if dmp_zero_p(fp, u):
        return dmp_zero(v, K)

    r = dmp_resultant(f, fp, u, K)
    drop = d - 1 - dmp_degree(fp, u)
    if drop:
        r = dmp_mul(r, dmp_pow(c, drop, v, K), v, K)
    c = dmp_mul_ground(c, K(s), v, K)

    return dmp_quo(r, c, v, K)


def _dmp_bezout_or_prs_discriminant(
    f: dmp[Er], dicts: list[smp[Er]], u: int, K: Domain[Er]
) -> dmp[Er] | Er:
    """Compute multivariate discriminant via sparse Bezout determinant, or PRS for large dense inputs."""
    from sympy.polys.sparsetools import smp_add, smp_sub, smp_mul

    d = len(f) - 1
    z_mon = (0,)*u
    zero_d: smp[Er] = {}

    def _from_int(k: int) -> smp[Er]:
        c = K(k)
        return {z_mon: c} if c else {}

    def _add(a: smp[Er], b: smp[Er]) -> smp[Er]:
        return smp_add(a, b, K, u)

    def _sub(a: smp[Er], b: smp[Er]) -> smp[Er]:
        return smp_sub(a, b, K, u)

    def _mul(a: smp[Er], b: smp[Er]) -> smp[Er]:
        return smp_mul(a, b, K, u)

    B = _bezout_matrix(dicts, zero_d, _from_int, _add, _sub, _mul)
    if _use_laplace_bezout(B, d):
        return dmp_from_dict(_det_laplace_bitmask(B, zero_d, _add, _sub, _mul), u - 1, K)
    return _dmp_prs_discriminant(f, u, K)


def dmp_discriminant(f: dmp[Er], u: int, K: Domain[Er]) -> dmp[Er] | Er:
    """
    Computes discriminant of a polynomial in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y,z,t = ring("x,y,z,t", ZZ)

    >>> R.dmp_discriminant(x**2*y + x*z + t)
    -4*y*t + z**2

    """
    if not u:
        return dup_discriminant(_dup(f), K)

    d, v = dmp_degree(f, u), u - 1

    if d <= 0:
        return dmp_zero(v, K)
    if d == 1:
        return dmp_one(v, K)
    if not K.is_Exact:
        return _dmp_prs_discriminant(f, u, K)

    factor = dmp_one(v, K)
    while len(f) > 2 and dmp_zero_p(f[-1], v):
        if dmp_zero_p(f[-2], v):
            return dmp_zero(v, K)
        factor = dmp_mul(factor, dmp_sqr(f[-2], v, K), v, K)
        f = f[:-1]

    d = dmp_degree(f, u)
    if d == 1:
        return factor

    if all(dmp_zero_p(c, v) for c in f[1:-1]):
        s = -1 if ((d*(d - 1)) // 2) % 2 else 1
        a_b = dmp_pow(dmp_mul(f[0], f[-1], v, K), d - 1, v, K)
        disc = dmp_mul_ground(a_b, K(s)*(K(d)**d), v, K)
        return dmp_mul(factor, disc, v, K)

    dicts: list[smp[Er]] | None = None
    if d >= 4 and (K.is_ZZ or K.is_QQ):
        dicts = [dmp_to_dict(c, v, K) for c in f]
        res_dict = _composite_dicts_discriminant(dicts, u, K)
        if res_dict is not None:
            return dmp_mul(factor, dmp_from_dict(res_dict, v, K), v, K)

    if d <= 4:
        return dmp_mul(factor, _dmp_discriminant_explicit(f, u, K), v, K)

    if dicts is None:
        dicts = [dmp_to_dict(c, v, K) for c in f]
    return dmp_mul(factor, _dmp_bezout_or_prs_discriminant(f, dicts, u, K), v, K)


def _dup_rr_trivial_gcd(f, g, K):
    """Handle trivial cases in GCD algorithm over a ring. """
    if not (f or g):
        return [], [], []
    elif not f:
        if K.is_nonnegative(dup_LC(g, K)):
            return g, [], [K.one]
        else:
            return dup_neg(g, K), [], [-K.one]
    elif not g:
        if K.is_nonnegative(dup_LC(f, K)):
            return f, [K.one], []
        else:
            return dup_neg(f, K), [-K.one], []

    return None


def _dup_ff_trivial_gcd(f, g, K):
    """Handle trivial cases in GCD algorithm over a field. """
    if not (f or g):
        return [], [], []
    elif not f:
        return dup_monic(g, K), [], [dup_LC(g, K)]
    elif not g:
        return dup_monic(f, K), [dup_LC(f, K)], []
    else:
        return None


def _dmp_rr_trivial_gcd(f, g, u, K):
    """Handle trivial cases in GCD algorithm over a ring. """
    zero_f = dmp_zero_p(f, u)
    zero_g = dmp_zero_p(g, u)
    if_contain_one = dmp_one_p(f, u, K) or dmp_one_p(g, u, K)

    if zero_f and zero_g:
        return tuple(dmp_zeros(3, u, K))
    elif zero_f:
        if K.is_nonnegative(dmp_ground_LC(g, u, K)):
            return g, dmp_zero(u, K), dmp_one(u, K)
        else:
            return dmp_neg(g, u, K), dmp_zero(u, K), dmp_ground(-K.one, u, K)
    elif zero_g:
        if K.is_nonnegative(dmp_ground_LC(f, u, K)):
            return f, dmp_one(u, K), dmp_zero(u, K)
        else:
            return dmp_neg(f, u, K), dmp_ground(-K.one, u, K), dmp_zero(u, K)
    elif if_contain_one:
        return dmp_one(u, K), f, g
    elif query('USE_SIMPLIFY_GCD'):
        return _dmp_simplify_gcd(f, g, u, K)
    else:
        return None


def _dmp_ff_trivial_gcd(f, g, u, K):
    """Handle trivial cases in GCD algorithm over a field. """
    zero_f = dmp_zero_p(f, u)
    zero_g = dmp_zero_p(g, u)

    if zero_f and zero_g:
        return tuple(dmp_zeros(3, u, K))
    elif zero_f:
        return (dmp_ground_monic(g, u, K),
                dmp_zero(u, K),
                dmp_ground(dmp_ground_LC(g, u, K), u, K))
    elif zero_g:
        return (dmp_ground_monic(f, u, K),
                dmp_ground(dmp_ground_LC(f, u, K), u, K),
                dmp_zero(u, K))
    elif query('USE_SIMPLIFY_GCD'):
        return _dmp_simplify_gcd(f, g, u, K)
    else:
        return None


def _dmp_simplify_gcd(f, g, u, K):
    """Try to eliminate `x_0` from GCD computation in `K[X]`. """
    df = dmp_degree(f, u)
    dg = dmp_degree(g, u)

    if df > 0 and dg > 0:
        return None

    if not (df or dg):
        F = dmp_LC(f, K)
        G = dmp_LC(g, K)
    else:
        if not df:
            F = dmp_LC(f, K)
            G = dmp_content(g, u, K)
        else:
            F = dmp_content(f, u, K)
            G = dmp_LC(g, K)

    v = u - 1
    h = dmp_gcd(F, G, v, K)

    cff = [ dmp_quo(cf, h, v, K) for cf in f ]
    cfg = [ dmp_quo(cg, h, v, K) for cg in g ]

    return [h], cff, cfg


def dup_rr_prs_gcd(f, g, K):
    """
    Computes polynomial GCD using subresultants over a ring.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``, ``cff = quo(f, h)``,
    and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_rr_prs_gcd(x**2 - 1, x**2 - 3*x + 2)
    (x - 1, x + 1, x - 2)

    """
    result = _dup_rr_trivial_gcd(f, g, K)

    if result is not None:
        return result

    fc, F = dup_primitive(f, K)
    gc, G = dup_primitive(g, K)

    c = K.gcd(fc, gc)

    h = dup_subresultants(F, G, K)[-1]
    _, h = dup_primitive(h, K)

    c *= K.canonical_unit(dup_LC(h, K))

    h = dup_mul_ground(h, c, K)

    cff = dup_quo(f, h, K)
    cfg = dup_quo(g, h, K)

    return h, cff, cfg


def dup_ff_prs_gcd(f, g, K):
    """
    Computes polynomial GCD using subresultants over a field.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``, ``cff = quo(f, h)``,
    and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    >>> R.dup_ff_prs_gcd(x**2 - 1, x**2 - 3*x + 2)
    (x - 1, x + 1, x - 2)

    """
    result = _dup_ff_trivial_gcd(f, g, K)

    if result is not None:
        return result

    h = dup_subresultants(f, g, K)[-1]
    h = dup_monic(h, K)

    cff = dup_quo(f, h, K)
    cfg = dup_quo(g, h, K)

    return h, cff, cfg


def dmp_rr_prs_gcd(f, g, u, K):
    """
    Computes polynomial GCD using subresultants over a ring.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``, ``cff = quo(f, h)``,
    and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> f = x**2 + 2*x*y + y**2
    >>> g = x**2 + x*y

    >>> R.dmp_rr_prs_gcd(f, g)
    (x + y, x + y, x)

    """
    if not u:
        return dup_rr_prs_gcd(f, g, K)

    result = _dmp_rr_trivial_gcd(f, g, u, K)

    if result is not None:
        return result

    fc, F = dmp_primitive(f, u, K)
    gc, G = dmp_primitive(g, u, K)

    h = dmp_subresultants(F, G, u, K)[-1]
    c, _, _ = dmp_rr_prs_gcd(fc, gc, u - 1, K)

    _, h = dmp_primitive(h, u, K)
    h = dmp_mul_term(h, c, 0, u, K)

    unit = K.canonical_unit(dmp_ground_LC(h, u, K))

    if unit != K.one:
        h = dmp_mul_ground(h, unit, u, K)

    cff = dmp_quo(f, h, u, K)
    cfg = dmp_quo(g, h, u, K)

    return h, cff, cfg


def dmp_ff_prs_gcd(f, g, u, K):
    """
    Computes polynomial GCD using subresultants over a field.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``, ``cff = quo(f, h)``,
    and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x,y, = ring("x,y", QQ)

    >>> f = QQ(1,2)*x**2 + x*y + QQ(1,2)*y**2
    >>> g = x**2 + x*y

    >>> R.dmp_ff_prs_gcd(f, g)
    (x + y, 1/2*x + 1/2*y, x)

    """
    if not u:
        return dup_ff_prs_gcd(f, g, K)

    result = _dmp_ff_trivial_gcd(f, g, u, K)

    if result is not None:
        return result

    fc, F = dmp_primitive(f, u, K)
    gc, G = dmp_primitive(g, u, K)

    h = dmp_subresultants(F, G, u, K)[-1]
    c, _, _ = dmp_ff_prs_gcd(fc, gc, u - 1, K)

    _, h = dmp_primitive(h, u, K)
    h = dmp_mul_term(h, c, 0, u, K)
    h = dmp_ground_monic(h, u, K)

    cff = dmp_quo(f, h, u, K)
    cfg = dmp_quo(g, h, u, K)

    return h, cff, cfg

HEU_GCD_MAX = 6


def _dup_zz_gcd_interpolate(h, x, K):
    """Interpolate polynomial GCD from integer GCD. """
    f = []

    while h:
        g = h % x

        if g > x // 2:
            g -= x

        f.insert(0, g)
        h = (h - g) // x

    return f


def dup_zz_heu_gcd(f, g, K):
    """
    Heuristic polynomial GCD in `Z[x]`.

    Given univariate polynomials `f` and `g` in `Z[x]`, returns
    their GCD and cofactors, i.e. polynomials ``h``, ``cff`` and ``cfg``
    such that::

          h = gcd(f, g), cff = quo(f, h) and cfg = quo(g, h)

    The algorithm is purely heuristic which means it may fail to compute
    the GCD. This will be signaled by raising an exception. In this case
    you will need to switch to another GCD method.

    The algorithm computes the polynomial GCD by evaluating polynomials
    f and g at certain points and computing (fast) integer GCD of those
    evaluations. The polynomial GCD is recovered from the integer image
    by interpolation.  The final step is to verify if the result is the
    correct GCD. This gives cofactors as a side effect.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_zz_heu_gcd(x**2 - 1, x**2 - 3*x + 2)
    (x - 1, x + 1, x - 2)

    References
    ==========

    .. [1] [Liao95]_

    """
    result = _dup_rr_trivial_gcd(f, g, K)

    if result is not None:
        return result

    df = dup_degree(f)
    dg = dup_degree(g)

    gcd, f, g = dup_extract(f, g, K)

    if df == 0 or dg == 0:
        return [gcd], f, g

    f_norm = dup_max_norm(f, K)
    g_norm = dup_max_norm(g, K)

    B = K(2*min(f_norm, g_norm) + 29)

    x = max(min(B, 99*K.sqrt(B)),
            2*min(f_norm // abs(dup_LC(f, K)),
                  g_norm // abs(dup_LC(g, K))) + 4)

    for i in range(0, HEU_GCD_MAX):
        ff = dup_eval(f, x, K)
        gg = dup_eval(g, x, K)

        if ff and gg:
            h = K.gcd(ff, gg)

            cff = ff // h
            cfg = gg // h

            h = _dup_zz_gcd_interpolate(h, x, K)
            h = dup_primitive(h, K)[1]

            cff_, r = dup_div(f, h, K)

            if not r:
                cfg_, r = dup_div(g, h, K)

                if not r:
                    h = dup_mul_ground(h, gcd, K)
                    return h, cff_, cfg_

            cff = _dup_zz_gcd_interpolate(cff, x, K)

            h, r = dup_div(f, cff, K)

            if not r:
                cfg_, r = dup_div(g, h, K)

                if not r:
                    h = dup_mul_ground(h, gcd, K)
                    return h, cff, cfg_

            cfg = _dup_zz_gcd_interpolate(cfg, x, K)

            h, r = dup_div(g, cfg, K)

            if not r:
                cff_, r = dup_div(f, h, K)

                if not r:
                    h = dup_mul_ground(h, gcd, K)
                    return h, cff_, cfg

        x = 73794*x * K.sqrt(K.sqrt(x)) // 27011

    raise HeuristicGCDFailed('no luck')


def _dmp_zz_gcd_interpolate(h, x, v, K):
    """Interpolate polynomial GCD from integer GCD. """
    f = []

    while not dmp_zero_p(h, v):
        g = dmp_ground_trunc(h, x, v, K)
        f.insert(0, g)

        h = dmp_sub(h, g, v, K)
        h = dmp_quo_ground(h, x, v, K)

    if K.is_negative(dmp_ground_LC(f, v + 1, K)):
        return dmp_neg(f, v + 1, K)
    else:
        return f


def dmp_zz_heu_gcd(f, g, u, K):
    """
    Heuristic polynomial GCD in `Z[X]`.

    Given univariate polynomials `f` and `g` in `Z[X]`, returns
    their GCD and cofactors, i.e. polynomials ``h``, ``cff`` and ``cfg``
    such that::

          h = gcd(f, g), cff = quo(f, h) and cfg = quo(g, h)

    The algorithm is purely heuristic which means it may fail to compute
    the GCD. This will be signaled by raising an exception. In this case
    you will need to switch to another GCD method.

    The algorithm computes the polynomial GCD by evaluating polynomials
    f and g at certain points and computing (fast) integer GCD of those
    evaluations. The polynomial GCD is recovered from the integer image
    by interpolation. The evaluation process reduces f and g variable by
    variable into a large integer.  The final step is to verify if the
    interpolated polynomial is the correct GCD. This gives cofactors of
    the input polynomials as a side effect.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> f = x**2 + 2*x*y + y**2
    >>> g = x**2 + x*y

    >>> R.dmp_zz_heu_gcd(f, g)
    (x + y, x + y, x)

    References
    ==========

    .. [1] [Liao95]_

    """
    if not u:
        return dup_zz_heu_gcd(f, g, K)

    result = _dmp_rr_trivial_gcd(f, g, u, K)

    if result is not None:
        return result

    gcd, f, g = dmp_ground_extract(f, g, u, K)

    f_norm = dmp_max_norm(f, u, K)
    g_norm = dmp_max_norm(g, u, K)

    B = K(2*min(f_norm, g_norm) + 29)

    x = max(min(B, 99*K.sqrt(B)),
            2*min(f_norm // abs(dmp_ground_LC(f, u, K)),
                  g_norm // abs(dmp_ground_LC(g, u, K))) + 4)

    for i in range(0, HEU_GCD_MAX):
        ff = dmp_eval(f, x, u, K)
        gg = dmp_eval(g, x, u, K)

        v = u - 1

        if not (dmp_zero_p(ff, v) or dmp_zero_p(gg, v)):
            h, cff, cfg = dmp_zz_heu_gcd(ff, gg, v, K)

            h = _dmp_zz_gcd_interpolate(h, x, v, K)
            h = dmp_ground_primitive(h, u, K)[1]

            cff_, r = dmp_div(f, h, u, K)

            if dmp_zero_p(r, u):
                cfg_, r = dmp_div(g, h, u, K)

                if dmp_zero_p(r, u):
                    h = dmp_mul_ground(h, gcd, u, K)
                    return h, cff_, cfg_

            cff = _dmp_zz_gcd_interpolate(cff, x, v, K)

            h, r = dmp_div(f, cff, u, K)

            if dmp_zero_p(r, u):
                cfg_, r = dmp_div(g, h, u, K)

                if dmp_zero_p(r, u):
                    h = dmp_mul_ground(h, gcd, u, K)
                    return h, cff, cfg_

            cfg = _dmp_zz_gcd_interpolate(cfg, x, v, K)

            h, r = dmp_div(g, cfg, u, K)

            if dmp_zero_p(r, u):
                cff_, r = dmp_div(f, h, u, K)

                if dmp_zero_p(r, u):
                    h = dmp_mul_ground(h, gcd, u, K)
                    return h, cff_, cfg

        x = 73794*x * K.sqrt(K.sqrt(x)) // 27011

    raise HeuristicGCDFailed('no luck')


def dup_qq_heu_gcd(f, g, K0):
    """
    Heuristic polynomial GCD in `Q[x]`.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``,
    ``cff = quo(f, h)``, and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    >>> f = QQ(1,2)*x**2 + QQ(7,4)*x + QQ(3,2)
    >>> g = QQ(1,2)*x**2 + x

    >>> R.dup_qq_heu_gcd(f, g)
    (x + 2, 1/2*x + 3/4, 1/2*x)

    """
    result = _dup_ff_trivial_gcd(f, g, K0)

    if result is not None:
        return result

    K1 = K0.get_ring()

    cf, f = dup_clear_denoms(f, K0, K1)
    cg, g = dup_clear_denoms(g, K0, K1)

    f = dup_convert(f, K0, K1)
    g = dup_convert(g, K0, K1)

    h, cff, cfg = dup_zz_heu_gcd(f, g, K1)

    h = dup_convert(h, K1, K0)

    c = dup_LC(h, K0)
    h = dup_monic(h, K0)

    cff = dup_convert(cff, K1, K0)
    cfg = dup_convert(cfg, K1, K0)

    cff = dup_mul_ground(cff, K0.quo(c, cf), K0)
    cfg = dup_mul_ground(cfg, K0.quo(c, cg), K0)

    return h, cff, cfg


def dmp_qq_heu_gcd(f, g, u, K0):
    """
    Heuristic polynomial GCD in `Q[X]`.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``,
    ``cff = quo(f, h)``, and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x,y, = ring("x,y", QQ)

    >>> f = QQ(1,4)*x**2 + x*y + y**2
    >>> g = QQ(1,2)*x**2 + x*y

    >>> R.dmp_qq_heu_gcd(f, g)
    (x + 2*y, 1/4*x + 1/2*y, 1/2*x)

    """
    result = _dmp_ff_trivial_gcd(f, g, u, K0)

    if result is not None:
        return result

    K1 = K0.get_ring()

    cf, f = dmp_clear_denoms(f, u, K0, K1)
    cg, g = dmp_clear_denoms(g, u, K0, K1)

    f = dmp_convert(f, u, K0, K1)
    g = dmp_convert(g, u, K0, K1)

    h, cff, cfg = dmp_zz_heu_gcd(f, g, u, K1)

    h = dmp_convert(h, u, K1, K0)

    c = dmp_ground_LC(h, u, K0)
    h = dmp_ground_monic(h, u, K0)

    cff = dmp_convert(cff, u, K1, K0)
    cfg = dmp_convert(cfg, u, K1, K0)

    cff = dmp_mul_ground(cff, K0.quo(c, cf), u, K0)
    cfg = dmp_mul_ground(cfg, K0.quo(c, cg), u, K0)

    return h, cff, cfg


def dup_inner_gcd(f, g, K):
    """
    Computes polynomial GCD and cofactors of `f` and `g` in `K[x]`.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``,
    ``cff = quo(f, h)``, and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_inner_gcd(x**2 - 1, x**2 - 3*x + 2)
    (x - 1, x + 1, x - 2)

    """
    # XXX: This used to check for K.is_Exact but leads to awkward results when
    # the domain is something like RR[z] e.g.:
    #
    # >>> g, p, q = Poly(1, x).cancel(Poly(51.05*x*y - 1.0, x))
    # >>> g
    # 1.0
    # >>> p
    # Poly(17592186044421.0, x, domain='RR[y]')
    # >>> q
    # Poly(898081097567692.0*y*x - 17592186044421.0, x, domain='RR[y]'))
    #
    # Maybe it would be better to flatten into multivariate polynomials first.
    if K.is_RR or K.is_CC:
        try:
            exact = K.get_exact()
        except DomainError:
            return [K.one], f, g

        f = dup_convert(f, K, exact)
        g = dup_convert(g, K, exact)

        h, cff, cfg = dup_inner_gcd(f, g, exact)

        h = dup_convert(h, exact, K)
        cff = dup_convert(cff, exact, K)
        cfg = dup_convert(cfg, exact, K)

        return h, cff, cfg
    elif K.is_Field:
        if K.is_QQ and query('USE_HEU_GCD'):
            try:
                return dup_qq_heu_gcd(f, g, K)
            except HeuristicGCDFailed:
                pass

        return dup_ff_prs_gcd(f, g, K)
    else:
        if K.is_ZZ and query('USE_HEU_GCD'):
            try:
                return dup_zz_heu_gcd(f, g, K)
            except HeuristicGCDFailed:
                pass

        return dup_rr_prs_gcd(f, g, K)


def _dmp_inner_gcd(f, g, u, K):
    """Helper function for `dmp_inner_gcd()`. """
    if not K.is_Exact:
        try:
            exact = K.get_exact()
        except DomainError:
            return dmp_one(u, K), f, g

        f = dmp_convert(f, u, K, exact)
        g = dmp_convert(g, u, K, exact)

        h, cff, cfg = _dmp_inner_gcd(f, g, u, exact)

        h = dmp_convert(h, u, exact, K)
        cff = dmp_convert(cff, u, exact, K)
        cfg = dmp_convert(cfg, u, exact, K)

        return h, cff, cfg
    elif K.is_Field:
        if K.is_QQ and query('USE_HEU_GCD'):
            try:
                return dmp_qq_heu_gcd(f, g, u, K)
            except HeuristicGCDFailed:
                pass

        return dmp_ff_prs_gcd(f, g, u, K)
    else:
        if K.is_ZZ and query('USE_HEU_GCD'):
            try:
                return dmp_zz_heu_gcd(f, g, u, K)
            except HeuristicGCDFailed:
                pass

        return dmp_rr_prs_gcd(f, g, u, K)


def dmp_inner_gcd(f, g, u, K):
    """
    Computes polynomial GCD and cofactors of `f` and `g` in `K[X]`.

    Returns ``(h, cff, cfg)`` such that ``a = gcd(f, g)``,
    ``cff = quo(f, h)``, and ``cfg = quo(g, h)``.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> f = x**2 + 2*x*y + y**2
    >>> g = x**2 + x*y

    >>> R.dmp_inner_gcd(f, g)
    (x + y, x + y, x)

    """
    if not u:
        return dup_inner_gcd(f, g, K)

    J, (f, g) = dmp_multi_deflate((f, g), u, K)
    h, cff, cfg = _dmp_inner_gcd(f, g, u, K)

    return (dmp_inflate(h, J, u, K),
            dmp_inflate(cff, J, u, K),
            dmp_inflate(cfg, J, u, K))


def dup_gcd(f, g, K):
    """
    Computes polynomial GCD of `f` and `g` in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_gcd(x**2 - 1, x**2 - 3*x + 2)
    x - 1

    """
    return dup_inner_gcd(f, g, K)[0]


def dmp_gcd(f, g, u, K):
    """
    Computes polynomial GCD of `f` and `g` in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> f = x**2 + 2*x*y + y**2
    >>> g = x**2 + x*y

    >>> R.dmp_gcd(f, g)
    x + y

    """
    return dmp_inner_gcd(f, g, u, K)[0]


def dup_rr_lcm(f, g, K):
    """
    Computes polynomial LCM over a ring in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_rr_lcm(x**2 - 1, x**2 - 3*x + 2)
    x**3 - 2*x**2 - x + 2

    """
    if not f or not g:
        return dmp_zero(0, K)

    fc, f = dup_primitive(f, K)
    gc, g = dup_primitive(g, K)

    c = K.lcm(fc, gc)

    h = dup_quo(dup_mul(f, g, K),
                dup_gcd(f, g, K), K)

    u = K.canonical_unit(dup_LC(h, K))

    return dup_mul_ground(h, c*u, K)


def dup_ff_lcm(f, g, K):
    """
    Computes polynomial LCM over a field in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x = ring("x", QQ)

    >>> f = QQ(1,2)*x**2 + QQ(7,4)*x + QQ(3,2)
    >>> g = QQ(1,2)*x**2 + x

    >>> R.dup_ff_lcm(f, g)
    x**3 + 7/2*x**2 + 3*x

    """
    if not f or not g:
        return dmp_zero(0, K)

    h = dup_quo(dup_mul(f, g, K),
                dup_gcd(f, g, K), K)

    return dup_monic(h, K)


def dup_lcm(f, g, K):
    """
    Computes polynomial LCM of `f` and `g` in `K[x]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_lcm(x**2 - 1, x**2 - 3*x + 2)
    x**3 - 2*x**2 - x + 2

    """
    if K.is_Field:
        return dup_ff_lcm(f, g, K)
    else:
        return dup_rr_lcm(f, g, K)


def dmp_rr_lcm(f, g, u, K):
    """
    Computes polynomial LCM over a ring in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> f = x**2 + 2*x*y + y**2
    >>> g = x**2 + x*y

    >>> R.dmp_rr_lcm(f, g)
    x**3 + 2*x**2*y + x*y**2

    """
    if dmp_zero_p(f, u) or dmp_zero_p(g, u):
        return dmp_zero(u, K)

    fc, f = dmp_ground_primitive(f, u, K)
    gc, g = dmp_ground_primitive(g, u, K)

    c = K.lcm(fc, gc)

    h = dmp_quo(dmp_mul(f, g, u, K),
                dmp_gcd(f, g, u, K), u, K)

    unit = K.canonical_unit(dmp_ground_LC(h, u, K))
    return dmp_mul_ground(h, c*unit, u, K)


def dmp_ff_lcm(f, g, u, K):
    """
    Computes polynomial LCM over a field in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, QQ
    >>> R, x,y, = ring("x,y", QQ)

    >>> f = QQ(1,4)*x**2 + x*y + y**2
    >>> g = QQ(1,2)*x**2 + x*y

    >>> R.dmp_ff_lcm(f, g)
    x**3 + 4*x**2*y + 4*x*y**2

    """
    if dmp_zero_p(f, u) or dmp_zero_p(g, u):
        return dmp_zero(u, K)

    h = dmp_quo(dmp_mul(f, g, u, K),
                dmp_gcd(f, g, u, K), u, K)

    return dmp_ground_monic(h, u, K)


def dmp_lcm(f, g, u, K):
    """
    Computes polynomial LCM of `f` and `g` in `K[X]`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> f = x**2 + 2*x*y + y**2
    >>> g = x**2 + x*y

    >>> R.dmp_lcm(f, g)
    x**3 + 2*x**2*y + x*y**2

    """
    if not u:
        return dup_lcm(f, g, K)

    if K.is_Field:
        return dmp_ff_lcm(f, g, u, K)
    else:
        return dmp_rr_lcm(f, g, u, K)


def dmp_content(f, u, K):
    """
    Returns GCD of multivariate coefficients.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> R.dmp_content(2*x*y + 6*x + 4*y + 12)
    2*y + 6

    """
    cont, v = dmp_LC(f, K), u - 1

    if dmp_zero_p(f, u):
        return cont

    for c in f[1:]:
        cont = dmp_gcd(cont, c, v, K)

        if dmp_one_p(cont, v, K):
            break

    if K.is_negative(dmp_ground_LC(cont, v, K)):
        return dmp_neg(cont, v, K)
    else:
        return cont


def dmp_primitive(f, u, K):
    """
    Returns multivariate content and a primitive polynomial.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y, = ring("x,y", ZZ)

    >>> R.dmp_primitive(2*x*y + 6*x + 4*y + 12)
    (2*y + 6, x + 2)

    """
    cont, v = dmp_content(f, u, K), u - 1

    if dmp_zero_p(f, u) or dmp_one_p(cont, v, K):
        return cont, f
    else:
        return cont, [ dmp_quo(c, cont, v, K) for c in f ]


@overload
def dup_cancel(
    f: dup[Er], g: dup[Er], K: Domain[Er], include: Literal[True] = ...
) -> tuple[dup[Er], dup[Er]]: ...


@overload
def dup_cancel(
    f: dup[Er], g: dup[Er], K: Domain[Er], include: Literal[False]
) -> tuple[Er, Er, dup[Er], dup[Er]]: ...


def dup_cancel(
    f: dup[Er], g: dup[Er], K: Domain[Er], include: bool = True
) -> tuple[dup[Er], dup[Er]] | tuple[Er, Er, dup[Er], dup[Er]]:
    """
    Cancel common factors in a rational function `f/g`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x = ring("x", ZZ)

    >>> R.dup_cancel(2*x**2 - 2, x**2 - 2*x + 1)
    (2*x + 2, x - 1)

    """
    if include:
        F, G = dmp_cancel(_dmp(f), _dmp(g), 0, K, include=True)
        return _dup(F), _dup(G)
    else:
        cf, cg, F, G = dmp_cancel(_dmp(f), _dmp(g), 0, K, include=False)
        return cf, cg, _dup(F), _dup(G)


@overload
def dmp_cancel(
    f: dmp[Er], g: dmp[Er], u: int, K: Domain[Er], include: Literal[True] = ...
) -> tuple[dmp[Er], dmp[Er]]: ...


@overload
def dmp_cancel(
    f: dmp[Er], g: dmp[Er], u: int, K: Domain[Er], include: Literal[False]
) -> tuple[Er, Er, dmp[Er], dmp[Er]]: ...


def dmp_cancel(
    f: dmp[Er], g: dmp[Er], u: int, K: Domain[Er], include: bool = True
) -> tuple[dmp[Er], dmp[Er]] | tuple[Er, Er, dmp[Er], dmp[Er]]:
    """
    Cancel common factors in a rational function `f/g`.

    Examples
    ========

    >>> from sympy.polys import ring, ZZ
    >>> R, x,y = ring("x,y", ZZ)

    >>> R.dmp_cancel(2*x**2 - 2, x**2 - 2*x + 1)
    (2*x + 2, x - 1)

    """
    K0 = None

    if K.is_Field and K.has_assoc_Ring:
        K0, K = K, K.get_ring()

        cq, f = dmp_clear_denoms(f, u, K0, K, convert=True)
        cp, g = dmp_clear_denoms(g, u, K0, K, convert=True)
    else:
        cp, cq = K.one, K.one

    _, p, q = dmp_inner_gcd(f, g, u, K)

    if K0 is not None:
        _, cp, cq = K.cofactors(cp, cq)

        p = dmp_convert(p, u, K, K0)
        q = dmp_convert(q, u, K, K0)

        K = K0

    p_neg = K.is_negative(dmp_ground_LC(p, u, K))
    q_neg = K.is_negative(dmp_ground_LC(q, u, K))

    if p_neg and q_neg:
        p, q = dmp_neg(p, u, K), dmp_neg(q, u, K)
    elif p_neg:
        cp, p = -cp, dmp_neg(p, u, K)
    elif q_neg:
        cp, q = -cp, dmp_neg(q, u, K)

    if not include:
        return cp, cq, p, q

    p = dmp_mul_ground(p, cp, u, K)
    q = dmp_mul_ground(q, cq, u, K)

    return p, q
