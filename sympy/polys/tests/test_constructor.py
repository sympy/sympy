"""Tests for tools for constructing domains for expressions. """
from __future__ import annotations

from sympy.testing.pytest import tooslow

from sympy.polys.constructor import construct_domain
from sympy.polys.domains import ZZ, QQ, ZZ_I, QQ_I, RR, CC, EX
from sympy.polys.domains.realfield import RealField
from sympy.polys.domains.complexfield import ComplexField

from sympy.core import (Add, Catalan, GoldenRatio, Mul)
from sympy.core.numbers import (AlgebraicNumber, E, Float, I, Rational, oo, pi)
from sympy.core.singleton import S
from sympy.core.symbol import Symbol
from sympy.functions.elementary.complexes import Abs, conjugate
from sympy.functions.elementary.exponential import exp
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.functions.elementary.trigonometric import sin
from sympy import Integral, Poly, rootof

from sympy.abc import x, y


def test_construct_domain():

    assert construct_domain([1, 2, 3]) == (ZZ, [ZZ(1), ZZ(2), ZZ(3)])
    assert construct_domain([1, 2, 3], field=True) == (QQ, [QQ(1), QQ(2), QQ(3)])

    assert construct_domain([S.One, S(2), S(3)]) == (ZZ, [ZZ(1), ZZ(2), ZZ(3)])
    assert construct_domain([S.One, S(2), S(3)], field=True) == (QQ, [QQ(1), QQ(2), QQ(3)])

    assert construct_domain([S.Half, S(2)]) == (QQ, [QQ(1, 2), QQ(2)])
    result = construct_domain([3.14, 1, S.Half])
    assert isinstance(result[0], RealField)
    assert result[1] == [RR(3.14), RR(1.0), RR(0.5)]

    result = construct_domain([3.14, I, S.Half])
    assert isinstance(result[0], ComplexField)
    assert result[1] == [CC(3.14), CC(1.0j), CC(0.5)]

    assert construct_domain([1.0+I]) == (CC, [CC(1.0, 1.0)])
    assert construct_domain([2.0+3.0*I]) == (CC, [CC(2.0, 3.0)])

    assert construct_domain([1, I]) == (ZZ_I, [ZZ_I(1, 0), ZZ_I(0, 1)])
    assert construct_domain([1, I/2]) == (QQ_I, [QQ_I(1, 0), QQ_I(0, S.Half)])

    assert construct_domain([3.14, sqrt(2)], extension=None) == (EX, [EX(3.14), EX(sqrt(2))])
    assert construct_domain([3.14, sqrt(2)], extension=True) == (EX, [EX(3.14), EX(sqrt(2))])

    assert construct_domain([1, sqrt(2)], extension=None) == (EX, [EX(1), EX(sqrt(2))])

    assert construct_domain([x, sqrt(x)]) == (EX, [EX(x), EX(sqrt(x))])
    assert construct_domain([x, sqrt(x), sqrt(y)]) == (EX, [EX(x), EX(sqrt(x)), EX(sqrt(y))])

    alg = QQ.algebraic_field(sqrt(2))

    assert construct_domain([7, S.Half, sqrt(2)], extension=True) == \
        (alg, [alg.convert(7), alg.convert(S.Half), alg.convert(sqrt(2))])

    alg = QQ.algebraic_field(sqrt(2) + sqrt(3))

    assert construct_domain([7, sqrt(2), sqrt(3)], extension=True) == \
        (alg, [alg.convert(7), alg.convert(sqrt(2)), alg.convert(sqrt(3))])

    dom = ZZ[x]

    assert construct_domain([2*x, 3]) == \
        (dom, [dom.convert(2*x), dom.convert(3)])

    dom = ZZ[x, y]

    assert construct_domain([2*x, 3*y]) == \
        (dom, [dom.convert(2*x), dom.convert(3*y)])

    dom = QQ[x]

    assert construct_domain([x/2, 3]) == \
        (dom, [dom.convert(x/2), dom.convert(3)])

    dom = QQ[x, y]

    assert construct_domain([x/2, 3*y]) == \
        (dom, [dom.convert(x/2), dom.convert(3*y)])

    dom = ZZ_I[x]

    assert construct_domain([2*x, I]) == \
        (dom, [dom.convert(2*x), dom.convert(I)])

    dom = ZZ_I[x, y]

    assert construct_domain([2*x, I*y]) == \
        (dom, [dom.convert(2*x), dom.convert(I*y)])

    dom = QQ_I[x]

    assert construct_domain([x/2, I]) == \
        (dom, [dom.convert(x/2), dom.convert(I)])

    dom = QQ_I[x, y]

    assert construct_domain([x/2, I*y]) == \
        (dom, [dom.convert(x/2), dom.convert(I*y)])

    dom = RR[x]

    assert construct_domain([x/2, 3.5]) == \
        (dom, [dom.convert(x/2), dom.convert(3.5)])

    dom = RR[x, y]

    assert construct_domain([x/2, 3.5*y]) == \
        (dom, [dom.convert(x/2), dom.convert(3.5*y)])

    dom = CC[x]

    assert construct_domain([I*x/2, 3.5]) == \
        (dom, [dom.convert(I*x/2), dom.convert(3.5)])

    dom = CC[x, y]

    assert construct_domain([I*x/2, 3.5*y]) == \
        (dom, [dom.convert(I*x/2), dom.convert(3.5*y)])

    dom = CC[x]

    assert construct_domain([x/2, I*3.5]) == \
        (dom, [dom.convert(x/2), dom.convert(I*3.5)])

    dom = CC[x, y]

    assert construct_domain([x/2, I*3.5*y]) == \
        (dom, [dom.convert(x/2), dom.convert(I*3.5*y)])

    dom = ZZ.frac_field(x)

    assert construct_domain([2/x, 3]) == \
        (dom, [dom.convert(2/x), dom.convert(3)])

    dom = ZZ.frac_field(x, y)

    assert construct_domain([2/x, 3*y]) == \
        (dom, [dom.convert(2/x), dom.convert(3*y)])

    dom = RR.frac_field(x)

    assert construct_domain([2/x, 3.5]) == \
        (dom, [dom.convert(2/x), dom.convert(3.5)])

    dom = RR.frac_field(x, y)

    assert construct_domain([2/x, 3.5*y]) == \
        (dom, [dom.convert(2/x), dom.convert(3.5*y)])

    dom = RealField(prec=336)[x]

    assert construct_domain([pi.evalf(100)*x]) == \
        (dom, [dom.convert(pi.evalf(100)*x)])

    assert construct_domain(2) == (ZZ, ZZ(2))
    assert construct_domain(S(2)/3) == (QQ, QQ(2, 3))
    assert construct_domain(Rational(2, 3)) == (QQ, QQ(2, 3))

    assert construct_domain({}) == (ZZ, {})


def test_complex_exponential():
    w = exp(-I*2*pi/3, evaluate=False)
    alg = QQ.algebraic_field(w)
    assert construct_domain([w**2, w, 1], extension=True) == (
        alg,
        [alg.convert(w**2),
         alg.convert(w),
         alg.convert(1)]
    )


def test_rootof():
    r1 = rootof(x**3 + x + 1, 0)
    r2 = rootof(x**3 + x + 1, 1)
    K1 = QQ.algebraic_field(r1)
    K2 = QQ.algebraic_field(r2)
    assert construct_domain([r1]) == (EX, [EX(r1)])
    assert construct_domain([r2]) == (EX, [EX(r2)])
    assert construct_domain([r1, r2]) == (EX, [EX(r1), EX(r2)])

    assert construct_domain([r1], extension=True) == (
            K1, [K1.from_sympy(r1)])
    assert construct_domain([r2], extension=True) == (
            K2, [K2.from_sympy(r2)])


@tooslow
def test_rootof_primitive_element():
    r1 = rootof(x**3 + x + 1, 0)
    r2 = rootof(x**3 + x + 1, 1)
    K12 = QQ.algebraic_field(r1 + r2)
    assert construct_domain([r1, r2], extension=True) == (
            K12, [K12.from_sympy(r1), K12.from_sympy(r2)])


def test_composite_option():
    assert construct_domain({(1,): sin(y)}, composite=False) == \
        (EX, {(1,): EX(sin(y))})

    assert construct_domain({(1,): y}, composite=False) == \
        (EX, {(1,): EX(y)})

    assert construct_domain({(1, 1): 1}, composite=False) == \
        (ZZ, {(1, 1): 1})

    assert construct_domain({(1, 0): y}, composite=False) == \
        (EX, {(1, 0): EX(y)})


def test_precision():
    f1 = Float("1.01")
    f2 = Float("1.0000000000000000000001")
    for u in [1, 1e-2, 1e-6, 1e-13, 1e-14, 1e-16, 1e-20, 1e-100, 1e-300,
            f1, f2]:
        result = construct_domain([u])
        v = float(result[1][0])
        assert abs(u - v) / u < 1e-14  # Test relative accuracy

    result = construct_domain([f1])
    y = result[1][0]
    assert y-1 > 1e-50

    result = construct_domain([f2])
    y = result[1][0]
    assert y-1 > 1e-50


def test_issue_11538():
    for n in [E, pi, Catalan]:
        assert construct_domain(n)[0] == ZZ[n]
        assert construct_domain(x + n)[0] == ZZ[x, n]
    assert construct_domain(GoldenRatio)[0] == EX
    assert construct_domain(x + GoldenRatio)[0] == EX


def test_issue_25337():
    assert construct_domain([S.ComplexInfinity]) == (EX, [EX(S.ComplexInfinity)])
    assert construct_domain([S.Infinity]) == (EX, [EX(S.Infinity)])
    assert construct_domain([S.NegativeInfinity]) == (EX, [EX(S.NegativeInfinity)])
    assert construct_domain([S.NaN]) == (EX, [EX(S.NaN)])

    assert construct_domain([x + S.ComplexInfinity]) == (EX, [EX(x + S.ComplexInfinity)])
    assert construct_domain([x + S.Infinity]) == (EX, [EX(x + S.Infinity)])

    assert construct_domain(S.ComplexInfinity) == (EX, EX(S.ComplexInfinity))
    assert construct_domain(S.NaN) == (EX, EX(S.NaN))

    x_algebraic = Symbol('x', algebraic=True)
    assert construct_domain(x_algebraic)[0] == ZZ[x_algebraic]


def test_issue_25337_composite_true():
    x = Symbol('x')

    invalid = [
        S.ComplexInfinity,
        S.Infinity,
        S.NegativeInfinity,
        S.NaN,
    ]

    for k in invalid:
        assert construct_domain([k], composite=True) == (EX, [EX(k)])
        assert construct_domain([x + k], composite=True) == (EX, [EX(x + k)])
        assert construct_domain([x, k], composite=True) == (EX, [EX(x), EX(k)])

    for k in invalid:
        assert construct_domain(k, composite=True) == (EX, EX(k))
        assert construct_domain(x + k, composite=True) == (EX, EX(x + k))

    for k in [sqrt(2), pi, E]:
        assert construct_domain([k], composite=True)[0] == ZZ[k]
        assert construct_domain(k, composite=True)[0] == ZZ[k]


def test_issue_30061():
    invalid = [oo*I, -oo*I, oo + I, 2 + oo*I]

    for k in invalid:
        assert construct_domain([k]) == (EX, [EX(k)])
        assert construct_domain([k], composite=True) == (EX, [EX(k)])

    for k in invalid:
        assert construct_domain(k) == (EX, EX(k))


def test_issue_22226():
    expr = Integral(1, (y, 0))
    assert construct_domain([expr], extension=True) == (EX, [EX(expr)])
    assert construct_domain([1, expr], extension=True) == (EX, [EX(1), EX(expr)])
    assert construct_domain([sqrt(2), expr], extension=True) == (EX, [EX(sqrt(2)), EX(expr)])
    assert expr.as_poly(x, extension=True).domain == EX
    assert expr.as_poly(x, extension=True).is_zero


def test_construct_domain_conjugate_algebraic():
    a = AlgebraicNumber(sqrt(2) + I*sqrt(2))
    b = conjugate(a, evaluate=False)
    dom, coeffs = construct_domain([b], extension=True)
    assert dom.is_AlgebraicField
    assert len(coeffs) == 1
    p = Poly((x - 1)*(x - b), x, extension=True)
    assert p.domain.is_AlgebraicField
    _, factors = p.factor_list()
    assert len(factors) == 2


def test_construct_domain_abs_algebraic():
    b = Abs((sqrt(2) + sqrt(3))**2, evaluate=False)
    dom, coeffs = construct_domain([b], extension=True)
    assert dom.is_AlgebraicField
    assert len(coeffs) == 1
    p = Poly((x - 1)*(x - b), x, extension=True)
    assert p.domain.is_AlgebraicField
    _, factors = p.factor_list()
    assert len(factors) == 2


def test_construct_domain_abs_fractional_groebner():
    a = AlgebraicNumber(sqrt(2))
    b = Abs(a, evaluate=False)**Rational(2, 3)
    dom, coeffs = construct_domain([b], extension=True)
    assert dom.is_AlgebraicField
    assert dom.ext.minpoly.as_expr(x) == x**3 - 2
    assert len(coeffs) == 1

    # Negative-root even-numerator fractional power also simplifies via base**p.
    an = AlgebraicNumber(-sqrt(2))
    bn = Abs(an, evaluate=False)**Rational(4, 3)
    dom_n, coeffs_n = construct_domain([bn], extension=True)
    assert dom_n.is_AlgebraicField
    assert dom_n.ext.minpoly.as_expr(x) == x**3 - 4
    assert len(coeffs_n) == 1

    # Compound expressions using the preprocessed base remain supported.
    dom_sum, _ = construct_domain([b + 1], extension=True)
    assert dom_sum.is_AlgebraicField
    dom_sqrt, _ = construct_domain([sqrt(b + 1)], extension=True)
    assert dom_sqrt.is_AlgebraicField
    dom_conj, _ = construct_domain([conjugate(b, evaluate=False)], extension=True)
    assert dom_conj.is_AlgebraicField

    # Negative, odd/unit-numerator, complex, and non-groebner cases stay EX.
    for unsupported in (
        Abs(a, evaluate=False)**Rational(-2, 3),
        Abs(a, evaluate=False)**Rational(1, 3),
        Abs(AlgebraicNumber(sqrt(2) + I), evaluate=False)**Rational(2, 3),
        Abs(sqrt(2), evaluate=False)**Rational(2, 3),
    ):
        assert construct_domain([unsupported], extension=True) == (
            EX, [EX(unsupported)]
        )

    # Large Abs fractional power still sorts after cheaper unsupported terms.
    huge_alg_frac = Abs(a + sqrt(2) + sqrt(3), evaluate=False)**Rational(20001, 2)
    bad = Integral((y + 1)**2, (y, 0, 0))
    assert construct_domain([huge_alg_frac, bad], extension=True) == (
        EX, [EX(huge_alg_frac), EX(bad)]
    )


def test_construct_domain_mixed_float_large_algebraic():
    expr = (1 + sqrt(2) + sqrt(3))**10000
    assert construct_domain([1.0, expr], extension=True) == (EX, [EX(1.0), EX(expr)])
    assert construct_domain([expr, 1.0], extension=True) == (EX, [EX(expr), EX(1.0)])
    abs_expr = Abs(expr, evaluate=False)
    assert construct_domain([1.0, abs_expr], extension=True) == (
        EX, [EX(1.0), EX(abs_expr)]
    )


def test_construct_domain_conjugate_without_algebraic_number():
    b = conjugate(sqrt(2) + I, evaluate=False)
    assert construct_domain([b], extension=True) == (EX, [EX(b)])


def test_construct_domain_conjugate_sibling_algebraic_number():
    b = conjugate(1 + I, evaluate=False)
    c = sqrt(AlgebraicNumber(2) + b)
    dom, coeffs = construct_domain([c], extension=True)
    assert dom.is_AlgebraicField
    assert len(coeffs) == 1

    b_sqrt = conjugate(sqrt(2) + I, evaluate=False)
    c_sqrt = sqrt(AlgebraicNumber(2) + b_sqrt)
    dom_sqrt, coeffs_sqrt = construct_domain([c_sqrt], extension=True)
    assert dom_sqrt.is_AlgebraicField
    assert len(coeffs_sqrt) == 1

    # Separate extension atoms still run minimal_polynomial individually.
    sum_expr = AlgebraicNumber(2) + b
    assert construct_domain([sum_expr], extension=True) == (EX, [EX(sum_expr)])
    assert construct_domain([AlgebraicNumber(2), b], extension=True) == (
        EX, [EX(AlgebraicNumber(2)), EX(b)]
    )

    # Nested conjugate without an AlgebraicNumber inside the outer argument
    # falls back to compose=True in _minpoly_groebner and is unsupported.
    nested = sqrt(AlgebraicNumber(2) + conjugate(b, evaluate=False))
    assert construct_domain([nested], extension=True) == (EX, [EX(nested)])

    # When the outer conjugate argument contains an AlgebraicNumber, its
    # recursive minimal_polynomial call also uses _minpoly_groebner.
    nested_ok = sqrt(
        AlgebraicNumber(2) + conjugate(AlgebraicNumber(sqrt(2)) + b, evaluate=False)
    )
    dom_ok, coeffs_ok = construct_domain([nested_ok], extension=True)
    assert dom_ok.is_AlgebraicField
    assert len(coeffs_ok) == 1

    # Unevaluated AlgebraicNumber terms eliminated by _mexpand() must not
    # enable _minpoly_groebner support for conjugate().
    a2 = AlgebraicNumber(2)
    as2 = AlgebraicNumber(sqrt(2))
    dropped = [
        sqrt(Add(Mul(0, a2, evaluate=False), b, evaluate=False)),
        sqrt(Add(Mul(0, as2, evaluate=False), b, evaluate=False)),
        sqrt(Add(Mul(as2, Add(1, -1, evaluate=False), evaluate=False), b, evaluate=False)),
        sqrt(Add(Mul(as2, Add(as2, -as2, evaluate=False), evaluate=False), b, evaluate=False)),
    ]
    for expr in dropped:
        assert construct_domain([expr], extension=True) == (EX, [EX(expr)])

    # Nodes unsupported by _minpoly_groebner fall back to EX instead of raising.
    sin_in_groebner = sqrt(AlgebraicNumber(2) + sin(pi/7))
    assert construct_domain([sin_in_groebner], extension=True) == (
        EX, [EX(sin_in_groebner)]
    )
    phi_in_groebner = sqrt(AlgebraicNumber(2) + GoldenRatio)
    assert construct_domain([phi_in_groebner], extension=True) == (
        EX, [EX(phi_in_groebner)]
    )


def test_construct_domain_unsupported_before_large_abs():
    huge = Abs((1 + sqrt(2) + sqrt(3))**10000, evaluate=False)
    bad = Integral(1, (y, 0))
    assert construct_domain([huge, bad], extension=True) == (EX, [EX(huge), EX(bad)])
    assert construct_domain([huge + bad], extension=True) == (EX, [EX(huge + bad)])
    assert construct_domain([huge * bad], extension=True) == (EX, [EX(huge * bad)])
    assert construct_domain([huge + bad**2], extension=True) == (EX, [EX(huge + bad**2)])

    huge_frac = Abs((1 + sqrt(2) + sqrt(3))**Rational(20001, 2), evaluate=False)
    huge_neg_frac = Abs((1 + sqrt(2) + sqrt(3))**Rational(-20001, 2), evaluate=False)
    bad_pow = Integral((y + 1)**2, (y, 0, 0))
    assert construct_domain([huge_frac, bad_pow], extension=True) == (
        EX, [EX(huge_frac), EX(bad_pow)]
    )
    assert construct_domain([huge_frac + bad_pow], extension=True) == (
        EX, [EX(huge_frac + bad_pow)]
    )
    assert construct_domain([huge_neg_frac, bad_pow], extension=True) == (
        EX, [EX(huge_neg_frac), EX(bad_pow)]
    )

    # Multi-term low-degree and non-expanding Integral powers must not sort
    # after smaller-term high-degree multinomial expansions.
    huge_6_terms = Abs(
        (1 + sqrt(2) + sqrt(3) + sqrt(5) + sqrt(7) + sqrt(11))**8,
        evaluate=False,
    )
    bad_pow_9 = Integral((y + 1)**9, (y, 0, 0))
    assert construct_domain([huge_6_terms, bad_pow_9], extension=True) == (
        EX, [EX(huge_6_terms), EX(bad_pow_9)]
    )
    bad_non_expanding = Integral(y + 1, (y, 0, 0))**10000
    assert construct_domain([huge_frac, bad_non_expanding], extension=True) == (
        EX, [EX(huge_frac), EX(bad_non_expanding)]
    )
    bad_mul_non_expanding = (2 * Integral(y + 1, (y, 0, 0)))**10000
    assert construct_domain([huge_frac, bad_mul_non_expanding], extension=True) == (
        EX, [EX(huge_frac), EX(bad_mul_non_expanding)]
    )


def test_construct_domain_mixed_algebraic_complex_float():
    assert construct_domain([sqrt(2), 1 + 2.0*I], extension=True) == (
        EX, [EX(sqrt(2)), EX(1 + 2.0*I)]
    )
    assert construct_domain([1 + 2.0*I, sqrt(2)], extension=True) == (
        EX, [EX(1 + 2.0*I), EX(sqrt(2))]
    )
