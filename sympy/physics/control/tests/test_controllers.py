from __future__ import annotations

from sympy import CRootOf, I, Poly, QQ, Rational, sqrt, symbols
from sympy.physics.control import (
    PIDController,
    Series,
    Parallel,
    Feedback,
    TransferFunction,
    DiscreteTransferFunction,
    TransferFunctionMatrix,
    get_pid_asymptotic_stability_conditions,
)
from sympy.physics.control.controllers import _meets_precision, _q_roots
from sympy.physics.control.lti import PIDController as LegacyPIDController
from sympy.testing.pytest import raises


s = symbols("s")
ki, kd = symbols("ki kd")


def test_PIDController():
    assert PIDController is LegacyPIDController  # test backward compatibility

    kp, ki, kd, tf = symbols("kp ki kd tf")
    p1 = PIDController(kp, ki, kd, tf)
    p2 = PIDController()

    # Type Checking
    assert isinstance(p1, PIDController)
    assert isinstance(p1, TransferFunction)

    # Properties checking
    assert p1 == PIDController(kp, ki, kd, tf, s)
    assert p2 == PIDController(kp, ki, kd, 0, s)
    assert p1.num == kd*s**2 + ki*s*tf + ki + kp*s**2*tf + kp*s
    assert p1.den == s**2*tf + s
    assert p1.var == s
    assert p1.kp == kp
    assert p1.ki == ki
    assert p1.kd == kd
    assert p1.tf == tf
    assert p1.func(*p1.args) == p1
    assert p1.subs(kp, 1) == PIDController(1, ki, kd, tf, s)
    assert p1.xreplace({kd: 2}) == PIDController(kp, ki, 2, tf, s)
    raises(TypeError, lambda: PIDController(kp, ki, kd, tf, 1))

    # Functionality checking
    assert p1.doit() == TransferFunction(
        kd * s**2 + ki * s * tf + ki + kp * s**2 * tf + kp * s, s**2 * tf + s, s
    )
    assert p1.is_proper
    assert p1.is_biproper
    assert not p1.is_strictly_proper
    assert p2.doit() == TransferFunction(kd * s**2 + ki + kp * s, s, s)

    # Using PIDController with TransferFunction
    tf1 = TransferFunction(s, s + 1, s)
    par1 = Parallel(p1, tf1)
    ser1 = Series(p1, tf1)
    fed1 = Feedback(p1, tf1)
    assert p1 + tf1 == par1
    assert p1 - tf1 == Parallel(p1, -tf1)
    assert p1 * tf1 == ser1
    assert p1 / tf1 == Series(p1, TransferFunction(s + 1, s, s))
    assert par1 == Parallel(
        PIDController(kp, ki, kd, tf, s), TransferFunction(s, s + 1, s)
    )
    assert ser1 == Series(
        PIDController(kp, ki, kd, tf, s), TransferFunction(s, s + 1, s)
    )
    assert fed1 == Feedback(
        PIDController(kp, ki, kd, tf, s), TransferFunction(s, s + 1, s)
    )
    assert par1.doit() == TransferFunction(
        s * (s**2 * tf + s)
        + (s + 1) * (kd * s**2 + ki * s * tf + ki + kp * s**2 * tf + kp * s),
        (s + 1) * (s**2 * tf + s),
        s,
    )
    assert ser1.doit() == TransferFunction(
        s * (kd * s**2 + ki * s * tf + ki + kp * s**2 * tf + kp * s),
        (s + 1) * (s**2 * tf + s),
        s,
    )
    assert fed1.doit() == TransferFunction(
        (s + 1)
        * (s**2 * tf + s)
        * (kd * s**2 + ki * s * tf + ki + kp * s**2 * tf + kp * s),
        (
            s * (kd * s**2 + ki * s * tf + ki + kp * s**2 * tf + kp * s)
            + (s + 1) * (s**2 * tf + s)
        )
        * (s**2 * tf + s),
        s,
    )


def _is_stable(N, D, kp, ki_val, kd_val):
    delta = Poly(s*D + (kd_val*s**2 + kp*s + ki_val)*N, s, domain=QQ)
    lc = delta.LC()
    R = 1 + max(abs(c/lc) for c in delta.all_coeffs()[1:])
    return delta.count_roots(-R*I, R + R*I) == 0


def _in_region(conditions, ki_val, kd_val, x=ki, y=kd):
    return any(all(c.subs({x: ki_val, y: kd_val}) for c in region)
               for region in conditions)


def _check_points(conditions, N, D, kp, inside, outside):
    for ki_val, kd_val in inside:
        assert _in_region(conditions, ki_val, kd_val)
        assert _is_stable(N, D, kp, ki_val, kd_val)
    for ki_val, kd_val in outside:
        assert not _in_region(conditions, ki_val, kd_val)
        assert not _is_stable(N, D, kp, ki_val, kd_val)


def _linear_coeffs(expr):
    return expr.subs({ki: 0, kd: 0}), expr.coeff(ki), expr.coeff(kd)


def test_get_pid_asymptotic_stability_conditions_paper_example():
    # Example 4.1 of https://doi.org/10.1109/ACC.1997.609624
    N = s**3 - 4*s**2 + s + 2
    D = s**5 + 8*s**4 + 32*s**3 + 46*s**2 + 46*s + 17
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1)
    assert len(conditions) == 1
    region = conditions[0]
    assert len(region) == 4
    assert region[0] == (4*ki > 0)
    expected = [
        9.79986272995453*kd - 17.7851537206749*ki + 67.8805686439342,
        -957.746417448512*kd + 275.089068541952*ki + 3353.83837931573,
        18499402.4465297*kd - 297010.148386704*ki + 137824179.38889,
    ]
    for condition, e in zip(region[1:], expected):
        assert condition.rhs == 0
        for c, c_e in zip(_linear_coeffs(condition.lhs), _linear_coeffs(e)):
            assert abs(c - c_e) <= 1e-14*abs(c_e)
    _check_points(conditions, N, D, 1,
                  [(Rational(1, 10), 0), (Rational(1, 10), 1), (1, 2)],
                  [(Rational(-1, 10), 0), (10, 0), (Rational(1, 10), -10)])


def test_get_pid_asymptotic_stability_conditions_triple_root_at_zero():
    N = 3*s**3 + 5*s**2 + 2*s + 2
    D = 2*s**4 - s**3 - s**2 - 5*s
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    assert conditions == [[-4*ki > 0, -9*kd - 6 > 0]]
    _check_points(conditions, N, D, 0, [(-10, -10)], [(10, -10)])

    N = -3*s**2 - 3*s - 5
    D = -2*s**3 + 2*s + 1
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), Rational(1, 5))
    assert conditions == [[-25*ki > 0, -9*kd - 6 > 0]]
    _check_points(conditions, N, D, Rational(1, 5), [(-10, -10)],
                  [(10, -10), (-10, 0)])

    N = 2*s**2 + s + 3
    D = 3*s**3 - 5*s**2 - 5*s - 1
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), Rational(1, 3))
    assert len(conditions) == 2
    _check_points(conditions, N, D, Rational(1, 3), [(-10, -3), (1, 10)],
                  [(-10, 0), (1, -10), (-1, 10)])

    N = 2*s**4 - 4*s**3 - 2*s**2 - 3*s - 3
    D = 2*s**5 - 5*s**3 - 2*s**2 + 3*s - 5
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), Rational(-5, 3))
    assert len(conditions) == 1
    _check_points(conditions, N, D, Rational(-5, 3),
                  [(Rational(-1, 2), Rational(-19, 20))],
                  [(Rational(-1, 2), Rational(-9, 10)),
                   (Rational(1, 2), Rational(-19, 20)),
                   (Rational(-1, 2), Rational(-21, 20))])


def test_get_pid_asymptotic_stability_conditions_special_cases():
    assert get_pid_asymptotic_stability_conditions(
        TransferFunction(2*s**2 + 3*s, 3*s**3 + s**2 - 3*s - 3, s), 1) == []

    D = s**5 + 8*s**4 + 32*s**3 + 46*s**2 + 46*s + 17
    N = (s**3 - 4*s**2 + s + 2)/1000
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1000)
    assert conditions != []
    _check_points(conditions, N, D, 1000, [(100, 0), (100, 1000)],
                  [(-100, 0), (10000, 0)])

    N = (s**2 + 4)*(s + 1)
    D = s**4 + 3*s**3 + 5*s**2 + 4*s + 2
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1)
    assert conditions != []
    _check_points(conditions, N, D, 1,
                  [(Rational(1, 10), 0), (Rational(1, 2), 1)],
                  [(Rational(-1, 10), 0), (Rational(1, 10), -10)])

    N = s**2 + s + 3
    D = s**3 + s**2 + 2*s + 8
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), -3)
    assert conditions == [
        [-9*ki > 0, -kd - 1 > 0, -5*kd + 5*ki + 5 > 0],
        [-9*ki > 0, -kd - 1 > 0, 5*kd - 5*ki - 5 > 0]]
    _check_points(conditions, N, D, -3, [(-1, -3), (-10, -10)],
                  [(-3, -2), (-10, 0), (1, -3)])

    N = (s**2 + 1)*(s + 2)
    D = (s**2 + 1)*(s**2 + 3*s + 1)
    assert get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1) == []

    assert get_pid_asymptotic_stability_conditions(
        TransferFunction(1, s**3 + 2*s - 1, s), 1) == []
    assert get_pid_asymptotic_stability_conditions(
        TransferFunction(s*(s + 2), (s + 1)**3, s), 1) == []

    N = s**2 + 4
    D = s**3 + 2*s**2 + 6*s + 8
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1)
    assert conditions == [[4*ki > 0, kd + 1 > 0]]
    _check_points(conditions, N, D, 1, [(1, 0), (2, Rational(3, 2))],
                  [(-1, 0), (1, -2)])

    N = s**4 + 4*s**2 + 2
    D = s**6 + 4*s**5 + 5*s**4 + 6*s**2 + s + 2
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    assert conditions == [[2*ki > 0, kd - ki - 5 > 0]]
    _check_points(conditions, N, D, 0, [(1, 7), (Rational(1, 2), 10)],
                  [(-1, 7), (1, 6), (1, 5)])

    N = 2*s**3 + 4*s**2 + 4*s - 1
    D = -s**4 + 3*s**3 - 4*s**2 + s + 2
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1)
    assert len(conditions) == 2
    _check_points(conditions, N, D, 1, [(Rational(-1, 10), 1)],
                  [(Rational(1, 10), 1), (-1, 1), (Rational(-1, 10), 0)])


def test_get_pid_asymptotic_stability_conditions_rational_frequencies():
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(1, (s + 1)**2, s), 1)
    assert conditions == [[ki > 0, 2*kd - ki + 4 > 0]]
    _check_points(conditions, 1, (s + 1)**2, 1,
                  [(1, 0), (1, Rational(3, 2))],
                  [(Rational(1, 2), Rational(-7, 4)), (-1, 0)])

    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(1, (s + 1)**3, s), 1)
    assert conditions == [[ki > 0, 2*kd/3 - ki + Rational(14, 9) > 0]]
    _check_points(conditions, 1, (s + 1)**3, 1, [(1, 0)],
                  [(Rational(14, 9), 0), (1, -1)])

    N = (s + 1)*(s + 3)
    D = (s + 1)*(s**2 + s - 2)
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1)
    assert conditions == [
        [-9*ki > 0, 144*kd - 48*ki + 96 > 0, -kd - 1 > 0],
        [9*ki > 0, 144*kd - 48*ki + 96 > 0, kd + 1 > 0]]
    _check_points(conditions, N, D, 1, [(-5, -2), (1, 1)],
                  [(-10, -4), (1, -2), (-1, 0)])

    N = s**2 + 2*s - 1
    D = 2*s**3 - s**2 + 2*s + 2
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), Rational(3, 4))
    assert conditions == [
        [-ki > 0,
         -4120*kd/4913 + 824*ki/289 + Rational(9270, 4913) > 0,
         8*kd - 8*ki - 6 > 0,
         kd + 2 > 0],
        [ki > 0,
         -4120*kd/4913 + 824*ki/289 + Rational(9270, 4913) > 0,
         8*kd - 8*ki - 6 > 0,
         -kd - 2 > 0]]
    _check_points(conditions, N, D, Rational(3, 4),
                  [(Rational(-1, 2), Rational(1, 2))],
                  [(Rational(1, 2), Rational(1, 2)), (Rational(-1, 2), 1),
                   (Rational(-1, 2), Rational(-1, 2))])


def test_get_pid_asymptotic_stability_conditions_precision():
    d = Rational(1, 3*10**10)
    u_t = (2*d/(1 + sqrt(1 - 4*d))).evalf(50)
    reference = get_pid_asymptotic_stability_conditions(
        TransferFunction(1, s**4 + s**3 + s**2 + s + d, s), 0, precision=60)
    for precision in (5, 15, 30):
        conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(1, s**4 + s**3 + s**2 + s + d, s), 0, precision=precision)
        assert len(conditions) == 1
        kd_coeff = conditions[0][1].lhs.coeff(kd)
        assert abs(kd_coeff - u_t) <= 10**(1 - precision)*u_t
        for condition, ref in zip(conditions[0], reference[0]):
            for c, c_ref in zip(_linear_coeffs(condition.lhs),
                                _linear_coeffs(ref.lhs)):
                assert abs(c - c_ref) <= 10**(1 - precision)*abs(c_ref)


def test_get_pid_asymptotic_stability_conditions_near_zero_of_p2():
    e = Rational(1, 10**30)
    N = s**2 + 1
    D = s**4 + s**3 + 3*s**2 + (1 - e)*s + 2 + e
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    assert not _in_region(conditions, Rational(5, 2), 1)
    assert not _is_stable(N, D, 0, Rational(5, 2), 1)


def test_meets_precision():
    u = symbols("u")
    P = Poly((1 - u)**2, u, domain=QQ)
    d = Rational(1, 10**6)
    assert not _meets_precision(P, 1 - 3*d, 1 + 3*d, 15)
    assert _meets_precision(P, 1 + d, 1 + d + d/10**25, 15)
    assert not _meets_precision(P, 1 - d, 1 + d, 15)


def test_get_pid_asymptotic_stability_conditions_near_extremum_of_p1():
    c = Rational(4944339578679269, 1888569667134146)
    e = Rational(1, 10**100)
    N, D = 1, s**5 + s**4 + 2*c*s**3 + 3*s**2 + (c**2 + e)*s + 1
    ki_val = Rational(1, 10**50)
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    assert not _in_region(conditions, ki_val, 0)
    assert not _is_stable(N, D, 0, ki_val, 0)


def test_get_pid_asymptotic_stability_conditions_complex_roots_near_root():
    N = (s**2 + s/10 + Rational(11, 2))**2
    D = N*(s + 1)**4
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    _check_points(conditions, N, D, 0, [(Rational(1, 10), 0)],
                  [(Rational(-1, 10), 0), (1, 1), (10, 0)])


def test_get_pid_asymptotic_stability_conditions_close_roots():
    e = Rational(1, 10**9)
    N, D = 1, (s**2 + 2)*(s**2 + 2 - e) + s**5 + 6*s**3 + s
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    u1, u2, u3 = 1, 2 - e/2, 3 + e/2
    kd_val = u1*u2 + u1*u3 + u2*u3 - 1
    _check_points(conditions, N, D, 0, [(u1*u2*u3, kd_val)],
                  [(u1*u2*u3 + 1, kd_val), (-1, 0)])

    N = (s**2 + 2)**2 - 2*e**2
    D = N + s*(s**2 + 2)
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    _check_points(conditions, N, D, 0, [(1, 1), (10, Rational(1, 10))],
                  [(-1, 1), (1, -1)])


def test_get_pid_asymptotic_stability_conditions_triple_root():
    N = s**2 + 7*s + 10
    D = -2*s**4 + 9*s**2 + Rational(757, 35)*s + Rational(42, 5)
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), -1)
    assert conditions == [
        [-100*ki > 0, -324*kd + 162*ki - Rational(20736, 35) > 0]]
    _check_points(conditions, N, D, -1, [(-1, -3), (-10, -10)],
                  [(1, -3), (-1, -2)])


def test_get_pid_asymptotic_stability_conditions_imaginary_zeros():
    N = -s**2 - 3
    D = s**2 - s + 3
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    assert conditions == []
    _check_points(conditions, N, D, 0, [], [(-242, Rational(-6, 5))])

    N = s**4 + 4*s**2 + 2
    D = N - s*(s**2 + Rational(11, 20))*(s**2 + 2)
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    assert conditions == [[2*ki > 0, kd - 1 > 0]]
    _check_points(conditions, N, D, 0, [(1, 2)],
                  [(1, Rational(1, 2)), (-1, 2)])


def test_get_pid_asymptotic_stability_conditions_only_p2_near_zero():
    N = s**2 + Rational(3414213562373095048801688724210, 10**30)
    D = s**4 + 4*s**2 - s + 2
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0)
    _check_points(conditions, N, D, 0, [(1, 10**20)],
                  [(1, 10**32), (1, 0)])


def test_q_roots_p1_vanishes_at_irrational_root():
    u = symbols("u")
    r, p1, p2 = (Poly(e, u, domain=QQ) for e in (
        (u**2 - 2)*(u + 3)*(u - 5), -u*(u**2 - 2), u + 1))
    ineqs, predefined, excluded = _q_roots(r, p1, p2, 15)
    assert ineqs[1][0] == 0
    assert [ineq[3] for ineq in ineqs] == [True, False, True]


def test_get_pid_asymptotic_stability_conditions_cancel_poles_zeros():
    plant = TransferFunction(s - 1, (s - 1)*(s + 2), s)
    assert get_pid_asymptotic_stability_conditions(plant, 1) == []
    conditions = get_pid_asymptotic_stability_conditions(
        plant, 1, cancel_poles_zeros=True)
    assert conditions != []
    _check_points(conditions, 1, s + 2, 1, [(1, 0), (2, 3)],
                  [(-1, 0), (1, -2)])


def test_get_pid_asymptotic_stability_conditions_inexact_input():
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(0.5*s + 1.25, s**3 + 2.5*s**2 + 3*s + 0.75, s), 0.8)
    N = s/2 + Rational(5, 4)
    D = s**3 + Rational(5, 2)*s**2 + 3*s + Rational(3, 4)
    assert conditions == get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), Rational(0.8))
    _check_points(conditions, N, D, Rational(0.8),
                  [(Rational(1, 10), 0), (1, 1)],
                  [(Rational(-1, 10), 0), (10, 0)])

    assert (get_pid_asymptotic_stability_conditions(
                TransferFunction(1, (0.5*s + 1)*(s + Rational(1, 3)), s), 0,
                precision=None)
            == get_pid_asymptotic_stability_conditions(
                TransferFunction(1, (s/2 + 1)*(s + Rational(1, 3)), s), 0))

    kp = -Rational('0.333333331')
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(1, s + 0.33333333, s), kp)
    assert not _in_region(conditions, 1, 0)
    assert not _is_stable(1, s + Rational(0.33333333), kp, 1, 0)

    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(s + sqrt(2), (s + 1)**3, s), sqrt(2))
    assert conditions != []
    r = Rational(14142, 10000)
    _check_points(conditions, s + r, (s + 1)**3, r,
                  [(Rational(1, 10), 0), (1, 1)],
                  [(Rational(-1, 10), 0), (10, 0)])


def test_get_pid_asymptotic_stability_conditions_symbols():
    x, y = symbols("x y")
    N = s**3 - 4*s**2 + s + 2
    D = s**5 + 8*s**4 + 32*s**3 + 46*s**2 + 46*s + 17
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1, ki=x, kd=y)
    free = set().union(*(c.free_symbols for c in conditions[0]))
    assert free == {x, y}
    assert _in_region(conditions, Rational(1, 10), 0, x, y)
    assert not _in_region(conditions, Rational(-1, 10), 0, x, y)
    assert get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 1, ki=symbols("ki", negative=True)) == []


def test_get_pid_asymptotic_stability_conditions_exact():
    N = s**3 - 4*s**2 + s + 2
    D = s**5 + 8*s**4 + 32*s**3 + 46*s**2 + 46*s + 17
    plant = TransferFunction(N, D, s)
    exact = get_pid_asymptotic_stability_conditions(plant, 1, precision=None)
    approx = get_pid_asymptotic_stability_conditions(plant, 1)
    assert len(exact) == len(approx) == 1
    assert [c.has(CRootOf) for c in exact[0]] == [False, True, True, True]
    for condition, reference in zip(exact[0], approx[0]):
        for c, c_ref in zip(_linear_coeffs(condition.lhs),
                            _linear_coeffs(reference.lhs)):
            assert abs(c.evalf(30) - c_ref) <= 10**-14*abs(c_ref)
    for ki_val in range(-3, 6):
        for kd_val in (-2, Rational(-1, 2), 0, Rational(1, 3), 1, 3):
            assert (_in_region(exact, ki_val, kd_val)
                    == _is_stable(N, D, 1, ki_val, kd_val))

    plant = TransferFunction(1, (s + 1)**3, s)
    assert (get_pid_asymptotic_stability_conditions(plant, 1, precision=None)
            == get_pid_asymptotic_stability_conditions(plant, 1))
    plant = TransferFunction(s + 0.5, s**2 + 1.5*s + 2, s)
    assert (get_pid_asymptotic_stability_conditions(plant, 1, precision=None)
            == get_pid_asymptotic_stability_conditions(plant, 1))


def test_get_pid_asymptotic_stability_conditions_exact_scaled_root():
    N, D = 1, (s + 2)**4
    root = CRootOf(s**2 - 24*s + 16, 0)
    assert root == 4*CRootOf(s**2 - 6*s + 1, 0)
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0, precision=None)
    assert len(conditions) == 1
    assert conditions[0][1].lhs.coeff(kd) == root
    _check_points(conditions, N, D, 0,
                  inside=[(1, 0), (18, 0), (30, 20)],
                  outside=[(-1, 0), (19, 0), (30, 10)])


def test_get_pid_asymptotic_stability_conditions_exact_near_zero_of_p2():
    e = Rational(1, 10**30)
    N = s**2 + 1
    D = s**4 + s**3 + 3*s**2 + (1 - e)*s + 2 + e
    conditions = get_pid_asymptotic_stability_conditions(
        TransferFunction(N, D, s), 0, precision=None)
    assert not _in_region(conditions, Rational(5, 2), 1)
    assert not _is_stable(N, D, 0, Rational(5, 2), 1)


def test_get_pid_asymptotic_stability_conditions_errors():
    a = symbols("a")
    plant = TransferFunction(1, s + 1, s)
    raises(TypeError, lambda: get_pid_asymptotic_stability_conditions(
        DiscreteTransferFunction(1, s + 1, s, 1), 1))
    raises(TypeError, lambda: get_pid_asymptotic_stability_conditions(
        TransferFunctionMatrix([[plant]]), 1))
    raises(TypeError, lambda: get_pid_asymptotic_stability_conditions(
        1/(s + 1), 1))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        TransferFunction(1, s + a, s), 1))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        TransferFunction(1, s + I, s), 1))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        plant, a))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        plant, I))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        plant, 1, ki=kd))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        plant, 1, ki=s))
    raises(TypeError, lambda: get_pid_asymptotic_stability_conditions(
        plant, 1, ki=2))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        plant, 1, precision=0))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        plant, 1, precision=1.5))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        TransferFunction(1, s + sqrt(2), s), 1, precision=None))
    raises(ValueError, lambda: get_pid_asymptotic_stability_conditions(
        plant, sqrt(2), precision=None))
