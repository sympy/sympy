from __future__ import annotations

from sympy.core.function import Derivative, Function
from sympy.core.numbers import Rational
from sympy.core.relational import Eq
from sympy.core.symbol import Symbol, symbols
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.functions.elementary.trigonometric import sin
from sympy.matrices import Matrix, zeros
from sympy.solvers.ode import is_p_curvature_zero, p_curvature
from sympy.solvers.ode.p_curvature import _parse_ode_companion
from sympy.testing.pytest import raises


def _mat_mod(mat, p):
    return mat.applyfunc(lambda v: int(v) % p)


def test_algebraic_odes_vanishing_p_curvature():
    x = Symbol('x')
    y = Function('y')(x)

    # 1st-order cyclic radical: y = C*sqrt(1 + x)
    eq_sqrt = 2*(1 + x)*y.diff(x) - y
    assert is_p_curvature_zero(eq_sqrt, y) is True
    for p in (3, 5, 7):
        assert p_curvature(eq_sqrt, y, p) == Matrix([[0]])
        assert p_curvature(eq_sqrt, y, p, x0=1) == Matrix([[0]])

    # 2nd-order Euler cube root and nested biquadratic radical
    eq_cbrt = (1 + x)**2*y.diff(x, 2) + (1 + x)*y.diff(x) - Rational(1, 9)*y
    eq_nested = (1 + x**2)*y.diff(x, 2) + x*y.diff(x) - Rational(1, 4)*y
    assert is_p_curvature_zero(eq_cbrt, y) is True
    assert is_p_curvature_zero(Eq((1 + x**2)*y.diff(x, 2) + x*y.diff(x), Rational(1, 4)*y), y) is True
    assert p_curvature(eq_cbrt, y, 5).is_zero_matrix is True
    assert p_curvature(eq_nested, y, 7).is_zero_matrix is True

    # Chebyshev dihedral D_5 (fractional n = 1/5) and integer n = 5, n = 263
    eq_cheb = (1 - x**2)*y.diff(x, 2) - x*y.diff(x) + Rational(1, 25)*y
    assert is_p_curvature_zero(eq_cheb, y) is True
    for p in (7, 11, 13):
        assert p_curvature(eq_cheb, y, p).is_zero_matrix is True
        assert p_curvature(eq_cheb, y, p, x0=2).is_zero_matrix is True

    # Regression: per-term reduction defect (25*y -> 0 mod 5, 263**2*y -> 0 mod 263)
    eq_cheb5 = (1 - x**2)*y.diff(x, 2) - x*y.diff(x) + 25*y
    assert p_curvature(eq_cheb5, y, 5) != zeros(2, 2)
    assert is_p_curvature_zero(eq_cheb5, y, primes=[5]) is False
    assert is_p_curvature_zero(eq_cheb5, y) is True

    eq_cheb263 = (1 - x**2)*y.diff(x, 2) - x*y.diff(x) + 263**2*y
    assert is_p_curvature_zero(eq_cheb263, y, primes=[263]) is False
    assert is_p_curvature_zero(eq_cheb263, y, num_primes=2) is True

    # Regression: rational Euler ODE y = C1/x**6 + C2*x**4 with resonant indicial
    # difference 4 - (-6) = 10 divisible by p = 5 despite all coeffs coprime to 5
    eq_rat = x**2*y.diff(x, 2) + 3*x*y.diff(x) - 24*y
    ap_rat5 = p_curvature(eq_rat, y, 5, x0=1)
    assert ap_rat5 != zeros(2, 2)
    assert _mat_mod(ap_rat5 * ap_rat5, 5) == zeros(2, 2)
    assert is_p_curvature_zero(eq_rat, y, primes=[5]) is False
    assert is_p_curvature_zero(eq_rat, y) is True

    # Schwarz icosahedral 2F1(-1/60, 19/60; 1/2; x) with non-solvable Galois group A_5
    eq_icosa = (
        x*(1 - x)*y.diff(x, 2)
        + (Rational(1, 2) - Rational(13, 10)*x)*y.diff(x)
        + Rational(19, 3600)*y
    )
    assert is_p_curvature_zero(eq_icosa, y) is True
    for p in (7, 11):
        assert p_curvature(eq_icosa, y, p).is_zero_matrix is True
        assert p_curvature(eq_icosa, y, p, x0=2).is_zero_matrix is True

    # Cockle-Harley 4th-order Bring quintic resolvent (y**5 - y - x = 0, Galois group S_5)
    eq_bring = (
        (3125*x**4 - 256)*y.diff(x, 4)
        + 31250*x**3*y.diff(x, 3)
        + 73125*x**2*y.diff(x, 2)
        + 31875*x*y.diff(x)
        - 1155*y
    )
    assert is_p_curvature_zero(eq_bring, y) is True
    mp_bring = p_curvature(eq_bring, y, 7)
    assert mp_bring.shape == (4, 4)
    assert mp_bring.is_zero_matrix is True
    assert p_curvature(eq_bring, y, 11, x0=1).is_zero_matrix is True

    # Trivial derivative operator y'' = 0
    assert is_p_curvature_zero(y.diff(x, 2), y) is True


def test_cartier_bad_prime_and_point_aliasing():
    x = Symbol('x')
    y = Function('y')(x)

    # Cartier polynomial integration trap: y = C1*(x**11/11 + x) + C2
    # Nonzero p-curvature at bad prime p = 11, identically zero for all primes p >= 13
    eq_cartier = (x**10 + 1)*y.diff(x, 2) - 10*x**9*y.diff(x)
    assert p_curvature(eq_cartier, y, 11) != zeros(2, 2)
    assert is_p_curvature_zero(eq_cartier, y, primes=[11]) is False
    for p in (13, 17):
        assert p_curvature(eq_cartier, y, p).is_zero_matrix is True
    assert is_p_curvature_zero(eq_cartier, y) is True

    # (x**11 - x) Fermat point-aliasing trap at p = 11:
    # A_11(x0) == 0 for every x0 in F_11, yet M_11(x) != 0 in F_11[x]
    eq_alias = y.diff(x) - (x**11 - x)*y
    for x0 in range(11):
        assert p_curvature(eq_alias, y, 11, x0=x0) == Matrix([[0]])
    # By Jacobson's formula A_p = f^(p-1) + f**p, (x**11 - x)**11 = x**121 - x**11 mod 11
    mp_alias = p_curvature(eq_alias, y, 11)
    assert mp_alias == Matrix([[x**121 + 10*x**11]])
    assert is_p_curvature_zero(eq_alias, y, primes=[11]) is False
    assert is_p_curvature_zero(eq_alias, y) is False

    # Zero-ordinary-point Fermat denominators at p = 5 (D(x0) == 0 for all x0 in F_5):
    # 1) (x**5 - x)*y' - y = 0 has algebraic solution y = C*(x**4 - 1)**(1/4)/x
    eq_fermat_alg = (x**5 - x)*y.diff(x) - y
    assert is_p_curvature_zero(eq_fermat_alg, y, primes=[5]) is True
    assert is_p_curvature_zero(eq_fermat_alg, y) is True

    # 2) (x**5 - x)*y' - 5*x**5*y = 0 collapses mod 5 with zero ordinary points in F_5,
    #    but is transcendental over QQ(x) (y = C*exp(5*x)*(x**4 - 1)**(5/4))
    eq_fermat_collapse = (x**5 - x)*y.diff(x) - 5*x**5*y
    assert is_p_curvature_zero(eq_fermat_collapse, y, primes=[5]) is True
    assert is_p_curvature_zero(eq_fermat_collapse, y) is False

    # 3) (x + 1)*(x**5 - x)*y' - y = 0 has zero ordinary points in F_5 and M_5(x) != 0
    eq_fermat_nonalg = (x + 1)*(x**5 - x)*y.diff(x) - y
    assert is_p_curvature_zero(eq_fermat_nonalg, y, primes=[5]) is False
    assert is_p_curvature_zero(eq_fermat_nonalg, y) is False


def test_transcendental_and_nilpotent_odes():
    x = Symbol('x')
    y = Function('y')(x)

    # Logarithmic unipotent (1 + x)*y'' + y' = 0: nonzero nilpotent of index 2
    eq_log = (1 + x)*y.diff(x, 2) + y.diff(x)
    assert is_p_curvature_zero(eq_log, y) is False
    for p in (5, 7, 11):
        ap = p_curvature(eq_log, y, p, x0=0)
        assert ap != zeros(2, 2)
        assert _mat_mod(ap * ap, p) == zeros(2, 2)
    # Also test Sturm-Liouville composite derivative ((1 + x)*y')' = 0
    assert p_curvature(Derivative((1 + x)*Derivative(y, x), x), y, 7) == p_curvature(eq_log, y, 7)

    # Airy y'' - x*y = 0
    eq_airy = y.diff(x, 2) - x*y
    assert is_p_curvature_zero(eq_airy, y) is False
    assert p_curvature(eq_airy, y, 3) == Matrix([[1, x], [x**2, 2]])
    assert p_curvature(eq_airy, y, 5, x0=1).det() % 5 != 0

    # Bessel J_1 at x = 0 (both polynomial and rational-coefficient forms)
    eq_bessel = x**2*y.diff(x, 2) + x*y.diff(x) + (x**2 - 1)*y
    eq_bessel_rat = y.diff(x, 2) + y.diff(x)/x + (1 - 1/x**2)*y
    assert is_p_curvature_zero(eq_bessel, y) is False
    raises(ValueError, lambda: p_curvature(eq_bessel, y, 5, x0=0))
    assert p_curvature(eq_bessel, y, 5) == p_curvature(eq_bessel_rat, y, 5)
    assert p_curvature(eq_bessel, y, 5, x0=1) != zeros(2, 2)

    # Clausen 3F2 Picard-Fuchs of K(sqrt(x))**2: nonzero nilpotent of index 3
    eq_clausen = (
        8*x**2*(x - 1)*y.diff(x, 3)
        + 12*x*(3*x - 2)*y.diff(x, 2)
        + 2*(13*x - 4)*y.diff(x)
        + y
    )
    assert is_p_curvature_zero(eq_clausen, y) is False
    raises(ValueError, lambda: p_curvature(eq_clausen, y, 7, x0=0))
    raises(ValueError, lambda: p_curvature(eq_clausen, y, 7, x0=1))
    ap_clausen = p_curvature(eq_clausen, y, 7, x0=2)
    assert ap_clausen.shape == (3, 3)
    assert ap_clausen != zeros(3, 3)
    assert _mat_mod(ap_clausen**2, 7) != zeros(3, 3)
    assert _mat_mod(ap_clausen**3, 7) == zeros(3, 3)

    # Active term reduction skip (y' - 3*y collapses mod 3, rejected on good primes)
    eq_exp3 = y.diff(x) - 3*y
    assert p_curvature(eq_exp3, y, 3) == Matrix([[0]])
    assert is_p_curvature_zero(eq_exp3, y) is False

    # Discriminant collision skip on D(x) = x**2 - 29 (disc = 116, p = 29 skipped)
    assert is_p_curvature_zero((x**2 - 29)*y.diff(x) - y, y, num_primes=6) is False


def test_polynomial_and_point_jet_agreement():
    x = Symbol('x')
    y = Function('y')(x)

    odes = [
        2*(1 + x)*y.diff(x) - y,
        y.diff(x) - (x**2 + 3*x + 1)*y,
        (1 + x)*y.diff(x, 2) + y.diff(x),
        y.diff(x, 2) - x*y,
        x**2*y.diff(x, 2) + x*y.diff(x) + (x**2 - 1)*y,
        x**2*y.diff(x, 2) + 3*x*y.diff(x) - 24*y,
        # Elliptic K(sqrt(x)): negative raw leading coeff x*(1 - x) and rational 1/4
        x*(1 - x)*y.diff(x, 2) + (1 - 2*x)*y.diff(x) - Rational(1, 4)*y,
        (x**10 + 1)*y.diff(x, 2) - 10*x**9*y.diff(x),
        (
            8*x**2*(x - 1)*y.diff(x, 3)
            + 12*x*(3*x - 2)*y.diff(x, 2)
            + 2*(13*x - 4)*y.diff(x)
            + y
        ),
        (
            (3125*x**4 - 256)*y.diff(x, 4)
            + 31250*x**3*y.diff(x, 3)
            + 73125*x**2*y.diff(x, 2)
            + 31875*x*y.diff(x)
            - 1155*y
        ),
    ]
    for eq in odes:
        _, d_poly, _ = _parse_ode_companion(eq, y)
        d_expr = d_poly.as_expr()
        for p in (7, 11):
            if int(d_poly.LC) % p == 0:
                continue
            mp = p_curvature(eq, y, p)
            ord_checked = 0
            for x0 in range(p):
                rep = {x: x0}
                dx0 = int(d_expr.xreplace(rep)) % p
                if dx0 == 0:
                    raises(ValueError, lambda: p_curvature(eq, y, p, x0=x0))
                elif ord_checked < 3:
                    inv_dx0 = pow(dx0, -1, p)
                    from_poly = mp.applyfunc(
                        lambda e: (int(e.xreplace(rep)) * inv_dx0) % p
                    )
                    from_jet = p_curvature(eq, y, p, x0=x0)
                    assert from_poly == from_jet
                    if ord_checked == 0:
                        assert p_curvature(eq, y, p, x0=x0 - p) == from_jet
                    ord_checked += 1

    # Order n = 5 > p = 3 exercise
    eq_ord5 = (1 + x)*y.diff(x, 5) - x*y
    mp5 = p_curvature(eq_ord5, y, 3)
    for x0 in (0, 1):
        inv_d = pow(1 + x0, -1, 3)
        assert mp5.applyfunc(lambda e: (int(e.xreplace({x: x0})) * inv_d) % 3) == p_curvature(
            eq_ord5, y, 3, x0=x0
        )


def test_p_curvature_value_errors():
    x, t, a = symbols('x t a')
    y = Function('y')(x)
    g = Function('g')

    # Invalid func arguments
    raises(ValueError, lambda: p_curvature(y.diff(x) - y, Function('y'), 5))
    raises(ValueError, lambda: p_curvature(y.diff(x) - y, x, 5))
    raises(ValueError, lambda: p_curvature(g(x, t).diff(x), g(x, t), 5))

    # Order 0, zero, nonlinear, inhomogeneous, float, non-rational, delayed
    raises(ValueError, lambda: p_curvature(y, y, 5))
    raises(ValueError, lambda: p_curvature(0, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x) - y.diff(x) + y, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x)*y - x, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x)**2 - y, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x, 2) + sin(y), y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x)/y - 1, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x, 2) - y + 1, y, 5))
    raises(ValueError, lambda: p_curvature(Eq(y.diff(x), y + x), y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x) - 0.5*y, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x, 2) + sin(x)*y, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x) + sqrt(x)*y, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x) - a*y, y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x) - Function('y')(x + 1), y, 5))
    raises(ValueError, lambda: p_curvature(y.diff(x) + g(x), y, 5))

    # Invalid or bad-reduction primes and singular/non-integer evaluation points
    eq_cheb = (1 - x**2)*y.diff(x, 2) - x*y.diff(x) + Rational(1, 25)*y
    for bad_p in (-3, 0, 1, 2, 4, 9, True, 3.5):
        raises(ValueError, lambda: p_curvature(y.diff(x) - y, y, bad_p))
    raises(ValueError, lambda: p_curvature(eq_cheb, y, 5))
    raises(ValueError, lambda: p_curvature(eq_cheb, y, 7, x0=1))
    raises(ValueError, lambda: p_curvature(eq_cheb, y, 7, x0=6))
    raises(ValueError, lambda: p_curvature(y.diff(x) - y, y, 5, x0=Rational(1, 2)))

    # Invalid is_p_curvature_zero arguments
    raises(ValueError, lambda: is_p_curvature_zero(y.diff(x) - y, y, num_primes=0))
    raises(ValueError, lambda: is_p_curvature_zero(y.diff(x) - y, y, primes=[]))
    raises(ValueError, lambda: is_p_curvature_zero(y.diff(x) - y, y, primes=[2]))
    raises(ValueError, lambda: is_p_curvature_zero(y.diff(x) - y, y, primes=[9]))
    raises(ValueError, lambda: is_p_curvature_zero(eq_cheb, y, primes=[5]))
