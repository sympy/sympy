"""Modular p-curvature for linear homogeneous scalar ODEs over QQ(x)."""
from __future__ import annotations

import struct
from sympy.core.function import AppliedUndef, Derivative
from sympy.core.numbers import Float
from sympy.core.relational import Equality
from sympy.core.symbol import Dummy, Symbol
from sympy.core.sympify import sympify
from sympy.matrices import Matrix
from sympy.ntheory import isprime, nextprime
from sympy.polys import GF, Poly, ZZ
from sympy.polys.densetools import dup_shift
from sympy.polys.polyerrors import CoercionFailed, PolynomialError
from sympy.utilities.misc import as_int


def _parse_ode_companion(eq, func):
    if (not isinstance(func, AppliedUndef) or len(func.args) != 1
            or not isinstance(func.args[0], Symbol)):
        raise ValueError("func must be a univariate applied function y(x)")
    x, raw = func.args[0], sympify(eq)
    if raw.has(Float):
        raise ValueError("ODE coefficients must be exact rational functions")
    expr = (raw.lhs - raw.rhs if isinstance(raw, Equality) else raw).replace(
        lambda e: isinstance(e, Derivative) and e.expr != func,
        lambda e: e.doit(),
    )
    max_order = 0
    for d in expr.atoms(Derivative):
        if d.expr != func or any(
            v != x or not c.is_Integer or int(c) < 1 for v, c in d.variable_count
        ):
            raise ValueError(f"Unsupported derivative {d} in ODE")
        max_order = max(max_order, sum(int(c) for _, c in d.variable_count))
    if max_order < 1:
        raise ValueError("ODE must have differential order >= 1")

    dummies = [Dummy() for _ in range(max_order + 1)]
    sub = expr
    for k in range(max_order, 0, -1):
        sub = sub.subs(Derivative(func, (x, k)), dummies[k])
    sub = sub.subs(func, dummies[0])
    if sub.atoms(AppliedUndef) or sub.has(func.func):
        raise ValueError("Unsupported functional dependence in ODE")

    kx = ZZ.frac_field(x)
    try:
        terms = Poly(sub, *dummies, domain=kx).rep.to_dict()
    except (CoercionFailed, PolynomialError) as exc:
        raise ValueError("ODE is not linear over QQ(x)") from exc
    if not terms or any(sum(m) != 1 for m in terms):
        raise ValueError("ODE must be linear and homogeneous")
    order = max(m.index(1) for m in terms)
    if order < 1:
        raise ValueError("ODE must have differential order >= 1")
    coeffs = [terms.get(tuple(int(i == k) for i in range(max_order + 1)), kx.zero)
              for k in range(order + 1)]
    den = kx.field.ring.one
    for c in coeffs:
        den = den.lcm(c.denom)
    zz_c = [c.numer * (den // c.denom) for c in coeffs]
    g = zz_c[-1]
    for c in zz_c[:-1]:
        g = g.gcd(c)
    sgn = -1 if zz_c[-1].LC < 0 else 1
    zz_c = [sgn * (c // g) for c in zz_c]
    return x, zz_c[-1], [-c for c in zz_c[:-1]]


def _jet_at_point(d_poly, b_polys, p, x0):
    dom = GF(p, symmetric=False)
    x0_el = dom(x0 % p)

    def _shift(poly):
        dense = poly.to_dense()
        if not dense:
            return [0]
        out = [int(c) for c in reversed(
            dup_shift([dom(int(c) % p) for c in dense], x0_el, dom)
        )]
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    d_sh = _shift(d_poly)
    if d_sh[0] == 0:
        raise ValueError(f"x0={x0} is a singular point modulo p={p}")
    inv_d0, n, deg_d = pow(d_sh[0], -1, p), len(b_polys), len(d_sh) - 1
    b_sh = [_shift(b) for b in b_polys]
    deg_b = max(len(b) - 1 for b in b_sh)
    b_nz = [[(k, b[r]) for k, b in enumerate(b_sh) if r < len(b) and b[r]]
            for r in range(deg_b + 1)]

    hist = [[[int(i == j) for j in range(n)] for i in range(n)]]
    for m in range(p):
        rhs, fall = [0] * n, 1
        for r in range(min(m, deg_b) + 1):
            if r:
                fall = (fall * (m - r + 1)) % p
            if fall and b_nz[r]:
                amr = hist[m - r]
                for k, brk in b_nz[r]:
                    coef, row_k = (fall * brk) % p, amr[k]
                    for j in range(n):
                        rhs[j] += coef * row_k[j]
        fall_s = 1
        for s in range(1, min(m, deg_d) + 1):
            fall_s = (fall_s * (m - s + 1)) % p
            if fall_s and d_sh[s]:
                coef, ams = (fall_s * d_sh[s]) % p, hist[m + 1 - s][n - 1]
                for j in range(n):
                    rhs[j] -= coef * ams[j]
        hist.append([hist[m][i + 1] for i in range(n - 1)]
                    + [[(v * inv_d0) % p for v in rhs]])
    return hist[p]


def _poly_numerator_matrix(d_poly, b_polys, p, x, *, only_zero=False):
    n = len(b_polys)

    def _asc(poly):
        a = [int(c) % p for c in reversed(poly.to_dense())]
        while a and not a[-1]:
            a.pop()
        return a

    d_asc = _asc(d_poly)
    b_asc = [_asc(b) for b in b_polys]
    ms = max([len(d_asc), 1] + [len(ba) for ba in b_asc])
    neg_b = ms * (p - 1) * (p - 1)
    bias_v = ((neg_b // p) + 1) * p
    max_s = 3 * neg_b + bias_v
    if max_s >= (1 << 64):
        dom = GF(p, symmetric=False)
        r_dom = dom[x]
        pr = r_dom.ring
        d_m = pr.from_dict({m: dom(int(c) % p) for m, c in d_poly.items()})
        d_d = d_m.diff(0)
        b_m = [pr.from_dict({m: dom(int(c) % p) for m, c in b.items()}) for b in b_polys]
        z = pr.zero
        mk = [[d_m if j == i + 1 else z for j in range(n)] for i in range(n - 1)] + [b_m[:]]
        for k in range(1, p):
            kd = dom(k) * d_d
            nxt = [[d_m * c for c in mk[i + 1]] for i in range(n - 1)]
            last, lead = mk[n - 1], mk[n - 1][n - 1]
            nxt.append([
                ((d_m * c.diff(0) - kd * c) if c else z)
                + (last[j - 1] * d_m if j and last[j - 1] else z)
                + (lead * b_m[j] if lead and b_m[j] else z)
                for j, c in enumerate(last)
            ])
            mk = nxt
        if only_zero:
            return all(not c for row in mk for c in row)
        return Matrix([[r_dom.to_sympy(c) for c in row] for row in mk])

    fmt_ch, nb = ('I', 4) if max_s < (1 << 32) else ('Q', 8)
    bias_b = struct.pack(f'<1{fmt_ch}', bias_v)

    def _pack(cs):
        return int.from_bytes(struct.pack(f'<{len(cs)}{fmt_ch}', *cs), 'little') if cs else 0

    def _diff(cs):
        ds = [(i * cs[i]) % p for i in range(1, len(cs))]
        while ds and not ds[-1]:
            ds.pop()
        return ds

    d_int, dp_asc = _pack(d_asc), _diff(d_asc)
    b_int = [_pack(ba) for ba in b_asc]
    last_c, last_len = b_int[:], [len(ba) for ba in b_asc]
    last_dc = [_pack(_diff(ba)) for ba in b_asc]
    tail = {1: b_asc[:]}
    for k in range(1, p):
        kdp_int = _pack([(k * c) % p for c in dp_asc])
        lead_c = last_c[n - 1]
        nxt_c, nxt_dc, nxt_len, nxt_raw = [], [], [], []
        for j in range(n):
            val = d_int * last_dc[j] if last_dc[j] else 0
            if j and last_c[j - 1]:
                val += last_c[j - 1] * d_int
            if lead_c and b_int[j]:
                val += lead_c * b_int[j]
            if kdp_int and last_c[j]:
                ns_neg = last_len[j] + len(dp_asc) - 1
                val += int.from_bytes(bias_b * ns_neg, 'little') - kdp_int * last_c[j]
            if not val:
                cs = []
            else:
                ns = (val.bit_length() + 8 * nb - 1) // (8 * nb)
                cs = [v % p for v in struct.unpack(f'<{ns}{fmt_ch}', val.to_bytes(ns * nb, 'little'))]
                while cs and not cs[-1]:
                    cs.pop()
            nxt_c.append(_pack(cs))
            nxt_dc.append(_pack(_diff(cs)))
            nxt_len.append(len(cs))
            if k + 1 >= p - n + 1:
                nxt_raw.append(cs)
        last_c, last_dc, last_len = nxt_c, nxt_dc, nxt_len
        if k + 1 >= p - n + 1:
            tail[k + 1] = nxt_raw

    if only_zero:
        return n <= p and all(not c for s in range(n) for c in tail[p - s])

    dom = GF(p, symmetric=False)
    r_dom = dom[x]
    pr = r_dom.ring
    d_m = pr.from_dict({(i,): dom(c) for i, c in enumerate(d_asc) if c})
    d_pow = pr.one
    rows_rev = []
    for s in range(n):
        if p - s >= 1:
            row_p = [
                d_pow * pr.from_dict({(i,): dom(c) for i, c in enumerate(cs) if c})
                if cs else pr.zero
                for cs in tail[p - s]
            ]
        else:
            col = (n - 1 - s) + p
            d_mp = d_m ** p
            row_p = [d_mp if j == col else pr.zero for j in range(n)]
        rows_rev.append([r_dom.to_sympy(el) for el in row_p])
        if s + 1 < n:
            d_pow = d_pow * d_m
    return Matrix(list(reversed(rows_rev)))


def p_curvature(eq, func, p, *, x0=None):
    """
    Compute the modular p-curvature matrix of a linear homogeneous scalar ODE.

    Writing ``eq`` in primitive polynomial form ``c_n(x)*y^(n) + ... + c_0*y = 0``
    over ``ZZ[x]`` with ``lc(c_n) > 0`` gives ``D(x)*Y' = M_1(x)*Y`` (``D = c_n``).
    With ``A_1 = M_1/D`` and ``A_{k+1} = A_k' + A_k*A_1 = M_{k+1}/D**(k+1)``,
    ``(d/dx - A_1)**p = (d/dx)**p - A_p`` modulo ``p``.

    Parameters
    ==========

    eq : Expr or Equality
        Linear homogeneous scalar ODE in ``func`` with coefficients in ``QQ(x)``.
    func : AppliedUndef
        Dependent function ``y(x)`` of a single variable ``x``.
    p : int
        Odd prime not dividing ``lc(D)``.
    x0 : int, optional
        Ordinary point modulo ``p`` (``D(x0) % p != 0``) for ``O(p*n**2)`` evaluation
        of ``A_p(x0) mod p``. If ``None``, returns ``M_p(x) mod p`` in ``M_n(F_p[x])``.

    Returns
    =======

    Matrix
        ``A_p(x0) mod p`` over ``ZZ`` (entries in ``0..p-1``) if ``x0`` is given,
        else ``M_p(x) mod p`` in ``M_n(F_p[x])`` where ``A_p(x) = M_p(x)/D(x)**p``.

    Examples
    ========

    >>> from sympy import Function, Symbol
    >>> from sympy.solvers.ode import p_curvature
    >>> x = Symbol('x')
    >>> y = Function('y')
    >>> p_curvature(2*(1 + x)*y(x).diff(x) - y(x), y(x), 5)
    Matrix([[0]])
    >>> p_curvature(y(x).diff(x, 2) - x*y(x), y(x), 3)
    Matrix([
    [   1, x],
    [x**2, 2]])
    >>> p_curvature(y(x).diff(x, 2) - x*y(x), y(x), 3, x0=1)
    Matrix([
    [1, 1],
    [1, 2]])

    References
    ==========

    .. [1] N. M. Katz, "Algebraic solutions of differential equations (p-curvature
           and the Hodge filtration)", Invent. Math. 18 (1972), 1-118.
    .. [2] A. Bostan, X. Caruso, and E. Schost, "A fast algorithm for computing
           the p-curvature", Proc. ISSAC 2015, ACM, 69-76.

    """
    p = as_int(p)
    if p <= 2 or not isprime(p):
        raise ValueError("p must be an odd prime")
    x, d_poly, b_polys = _parse_ode_companion(eq, func)
    if int(d_poly.LC) % p == 0:
        raise ValueError(f"p={p} divides the leading coefficient of the ODE")
    if x0 is not None:
        return Matrix(_jet_at_point(d_poly, b_polys, p, as_int(x0)))
    return _poly_numerator_matrix(d_poly, b_polys, p, x)


def is_p_curvature_zero(eq, func, *, primes=None, num_primes=4):
    """
    Test whether the p-curvature of a linear homogeneous ODE vanishes mod p.

    By Cartier's lemma (Katz 1970, 1972; Honda 1981; Cluzeau and van Hoeij 2004),
    if a linear homogeneous ODE over ``QQ(x)`` admits a full basis of algebraic
    solutions, its p-curvature vanishes identically over ``F_p(x)`` for all
    sufficiently large primes ``p`` (outside a finite set of exceptional primes
    that can include primes dividing leading coefficients, singular-locus
    discriminants, local indicial exponent denominators, or integer indicial
    differences / Wronskian apparent-singularity factors). This function tests
    whether ``M_p(x) == 0 mod p`` across the specified ``primes`` (or
    ``num_primes`` heuristic good-reduction primes when ``primes=None``).
    Conversely, the Grothendieck-Katz p-curvature conjecture links vanishing
    p-curvature for almost all primes ``p`` to a full basis of algebraic solutions.

    Parameters
    ==========

    eq : Expr or Equality
        Linear homogeneous scalar ODE in ``func`` with coefficients in ``QQ(x)``.
    func : AppliedUndef
        Dependent function ``y(x)`` of a single variable ``x``.
    primes : iterable of int, optional
        Explicit odd primes to test. If ``None``, selects ``num_primes`` heuristic
        good-reduction primes above ``max(order, deg_D, deg_M1, min(max_c, 257)) + 1``
        skipping primes dividing ``lc(D)``, any nonzero differential term's leading
        coefficient, or ``disc(sqf_part(D))``.
    num_primes : int, optional
        Number of primes tested when ``primes is None`` (default ``4``).

    Returns
    =======

    bool
        ``True`` if ``M_p(x) == 0 mod p`` in ``M_n(F_p[x])`` across all tested
        primes, and ``False`` if any tested prime has nonzero p-curvature.

    Examples
    ========

    >>> from sympy import Function, Rational, Symbol
    >>> from sympy.solvers.ode import is_p_curvature_zero
    >>> x = Symbol('x')
    >>> y = Function('y')
    >>> cheb = (1 - x**2)*y(x).diff(x, 2) - x*y(x).diff(x) + Rational(1, 25)*y(x)
    >>> is_p_curvature_zero(cheb, y(x))
    True
    >>> is_p_curvature_zero(y(x).diff(x, 2) - x*y(x), y(x))
    False

    References
    ==========

    .. [1] N. M. Katz, "Nilpotent connections and the monodromy theorem",
           Publ. Math. IHES 39 (1970), 175-232.
    .. [2] N. M. Katz, "Algebraic solutions of differential equations (p-curvature
           and the Hodge filtration)", Invent. Math. 18 (1972), 1-118.
    .. [3] T. Honda, "Algebraic differential equations", Symposia Mathematica,
           Vol. XXIV, Academic Press (1981), 169-204.
    .. [4] T. Cluzeau and M. van Hoeij, "A modular algorithm to compute the
           exponential solutions of a linear differential operator", J. Symb. Comput.
           38(3) (2004), 1043-1076.
    .. [5] A. Bostan, X. Caruso, and E. Schost, "A fast algorithm for computing
           the p-curvature", Proc. ISSAC 2015, ACM, 69-76.

    """
    x, d_poly, b_polys = _parse_ode_companion(eq, func)
    n, lc_d = len(b_polys), int(d_poly.LC)
    if primes is None:
        num_primes = as_int(num_primes)
        if num_primes < 1:
            raise ValueError("num_primes must be >= 1")
        deg_d = d_poly.degree()
        b_deg = max((b.degree() for b in b_polys if b), default=0)
        deg_m1 = max(deg_d, b_deg) if n > 1 else b_deg
        max_c = max(
            (abs(int(c)) for poly in (d_poly, *b_polys) for c in poly.values()),
            default=0,
        )
        b_lcs = [abs(int(b.LC)) for b in b_polys if b]
        sqf_d = d_poly.sqf_part().primitive()[1]
        floor = max(n, deg_d, deg_m1, min(max_c, 257)) + 1
        test_primes, cand = [], int(nextprime(floor))
        while len(test_primes) < num_primes:
            good = lc_d % cand != 0 and all(lc % cand != 0 for lc in b_lcs)
            if good and sqf_d.degree() >= 2:
                dom = GF(cand, symmetric=False)
                s_mod = dom[x].ring.from_dict(
                    {m: dom(int(c) % cand) for m, c in sqf_d.items()}
                )
                good = s_mod.gcd(s_mod.diff(0)).degree() == 0
            if good:
                test_primes.append(cand)
            cand = int(nextprime(cand))
    else:
        raw_list = list(primes)
        if not raw_list:
            raise ValueError("primes must be non-empty")
        test_primes = []
        for raw_p in raw_list:
            p_val = as_int(raw_p)
            if p_val <= 2 or not isprime(p_val) or lc_d % p_val == 0:
                raise ValueError(f"Invalid or bad-reduction prime p={raw_p}")
            if p_val not in test_primes:
                test_primes.append(p_val)

    d_dense = [int(c) for c in d_poly.to_dense()]
    for p in test_primes:
        stride = (p * 37) // 61
        stride = stride if 0 < stride < p else 1
        cur, checked = p // 3, 0
        for _ in range(p):
            acc = 0
            for c in d_dense:
                acc = (acc * cur + c) % p
            if acc:
                if any(v for row in _jet_at_point(d_poly, b_polys, p, cur) for v in row):
                    return False
                checked += 1
                if checked == 3:
                    break
            cur = (cur + stride) % p
        if not _poly_numerator_matrix(d_poly, b_polys, p, x, only_zero=True):
            return False
    return True
