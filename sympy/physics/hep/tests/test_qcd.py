from __future__ import annotations

from sympy.core.numbers import I, Rational, pi
from sympy.core.symbol import Symbol
from sympy.functions.elementary.exponential import log
from sympy.matrices.dense import eye, zeros
from sympy.matrices.expressions.trace import trace
from sympy.simplify.simplify import simplify
from sympy.testing.pytest import raises

from sympy.physics.hep.qcd import (
    gell_mann_matrices,
    qcd_beta0,
    qcd_hadronic_r_ratio,
    qcd_running_coupling,
    su3_casimir_factors,
    su3_generators,
    su3_structure_constants,
)


def test_gell_mann_matrices_properties():
    lam = gell_mann_matrices()
    assert len(lam) == 8

    for a in range(8):
        assert lam[a].shape == (3, 3)
        assert trace(lam[a]) == 0
        assert lam[a].H == lam[a]
        for b in range(8):
            tr_ab = simplify(trace(lam[a] * lam[b]))
            expected = 2 if a == b else 0
            assert tr_ab == expected


def test_su3_generators_and_lie_algebra():
    T = su3_generators()
    f_abc, d_abc = su3_structure_constants()

    # Expand 1-based totally antisymmetric f^{abc} and symmetric d^{abc}
    f_full = {}
    for (a, b, c), val in f_abc.items():
        for perm, sgn in [
            ((a, b, c), 1),
            ((b, c, a), 1),
            ((c, a, b), 1),
            ((b, a, c), -1),
            ((a, c, b), -1),
            ((c, b, a), -1),
        ]:
            f_full[perm] = sgn * val

    d_full = {}
    for (a, b, c), val in d_abc.items():
        for perm in [
            (a, b, c),
            (a, c, b),
            (b, a, c),
            (b, c, a),
            (c, a, b),
            (c, b, a),
        ]:
            d_full[perm] = val

    # Verify [T^a, T^b] = i f^{abc} T^c and {T^a, T^b} = 1/3 delta^{ab} I + d^{abc} T^c
    for a in range(8):
        for b in range(8):
            comm = T[a] * T[b] - T[b] * T[a]
            rhs_comm = zeros(3, 3)
            for c in range(8):
                coeff = f_full.get((a + 1, b + 1, c + 1), 0)
                if coeff != 0:
                    rhs_comm += I * coeff * T[c]
            assert simplify(comm - rhs_comm) == zeros(3, 3)

            acomm = T[a] * T[b] + T[b] * T[a]
            rhs_acomm = Rational(1, 3) * eye(3) if a == b else zeros(3, 3)
            for c in range(8):
                coeff = d_full.get((a + 1, b + 1, c + 1), 0)
                if coeff != 0:
                    rhs_acomm += coeff * T[c]
            assert simplify(acomm - rhs_acomm) == zeros(3, 3)


def test_su3_casimir_invariants():
    T = su3_generators()
    cas = su3_casimir_factors(3)
    assert cas["T_F"] == Rational(1, 2)
    assert cas["C_F"] == Rational(4, 3)
    assert cas["C_A"] == 3
    assert cas["dim_adj"] == 8

    # Verify sum_a T^a T^a = C_F I_3 explicitly
    quadratic_casimir = simplify(sum((t * t for t in T), zeros(3, 3)))
    assert quadratic_casimir == Rational(4, 3) * eye(3)

    # Symbolic N_c check
    N = Symbol("N", positive=True)
    cas_N = su3_casimir_factors(N)
    assert cas_N["C_F"] == (N**2 - 1) / (2 * N)
    assert cas_N["C_A"] == N


def test_qcd_beta_and_running_coupling():
    assert qcd_beta0(6) == 7
    assert qcd_beta0(5) == Rational(23, 3)
    assert qcd_beta0(3) == 9

    Q2 = Symbol("Q2", positive=True)
    L = Symbol("Lambda_QCD", positive=True)
    alpha_s = qcd_running_coupling(Q2, L, n_f=5)
    assert alpha_s == 12 * pi / (23 * log(Q2 / L**2))

    # Default symbols when called without arguments
    default_alpha = qcd_running_coupling()
    assert default_alpha.has(pi)
    assert default_alpha.has(log)


def test_qcd_hadronic_r_ratio():
    assert qcd_hadronic_r_ratio(("u", "d", "s")) == 2
    assert qcd_hadronic_r_ratio(("u", "d", "s", "c")) == Rational(10, 3)
    assert qcd_hadronic_r_ratio(("u", "d", "s", "c", "b")) == Rational(11, 3)

    N_c = Symbol("N_c", positive=True)
    assert qcd_hadronic_r_ratio(("u", "d"), n_c=N_c) == Rational(5, 9) * N_c

    raises(ValueError, lambda: qcd_hadronic_r_ratio(("u", "x")))
