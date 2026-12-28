from __future__ import annotations
from sympy.concrete.summations import Sum
from sympy.core.expr import unchanged
from sympy.core.function import Function
from sympy.core.numbers import pi
from sympy.core.symbol import Symbol, symbols
from sympy.integrals.integrals import Integral
from sympy.matrices.immutable import ImmutableDenseMatrix
from sympy.matrices.expressions.companion import CompanionMatrix
from sympy.matrices.expressions.diagonal import DiagMatrix
from sympy.matrices.expressions.matexpr import MatrixElement, MatrixSymbol
from sympy.matrices.expressions.trace import Trace
from sympy.polys.domains import GF
from sympy.polys.polytools import Poly, PurePoly
from sympy.testing.pytest import raises


def test_creation():
    x = Symbol('x')
    y = Symbol('y')
    raises(ValueError, lambda: CompanionMatrix(1))
    raises(ValueError, lambda: CompanionMatrix(Poly([1], x)))
    raises(ValueError, lambda: CompanionMatrix(Poly([2, 1], x)))
    raises(ValueError, lambda: CompanionMatrix(Poly(x*y, [x, y])))
    assert unchanged(CompanionMatrix, Poly([1, 2, 3], x))


def test_shape():
    c0, c1, c2 = symbols('c0:3')
    x = Symbol('x')
    assert CompanionMatrix(Poly([1, c0], x)).shape == (1, 1)
    assert CompanionMatrix(Poly([1, c1, c0], x)).shape == (2, 2)
    assert CompanionMatrix(Poly([1, c2, c1, c0], x)).shape == (3, 3)


def test_entry():
    c0, c1, c2 = symbols('c0:3')
    x, i, j = symbols('x i j', integer=True)
    A = CompanionMatrix(Poly([1, c2, c1, c0], x))
    assert A[0, 0] == 0
    assert A[1, 0] == 1
    assert A[1, 1] == 0
    assert A[2, 1] == 1
    assert A[0, 2] == -c0
    assert A[1, 2] == -c1
    assert A[2, 2] == -c2

    assert A[i, j] == MatrixElement(A, i, j)
    assert A[i, 2] == MatrixElement(A, i, 2)
    assert A[i, j].subs({i: 0, j: 2}).doit() == -c0
    assert A[i, j].subs({i: 1, j: 0}).doit() == 1
    assert A[i, 2].subs(i, 1).doit() == -c1
    assert Trace(A).rewrite(Sum) == -c2

    M = MatrixSymbol('M', 3, 3)
    assert (A * M)[0, 0] == -c0 * M[2, 0]

    # Python int indices passed directly to _entry (e.g. from DiagMatrix)
    A1 = CompanionMatrix(Poly(x + c0, x))
    assert DiagMatrix(A1)[0, 0] == -c0

    assert A.subs(c0, 5) == CompanionMatrix(Poly([1, c2, c1, 5], x, domain=A.args[0].domain))
    assert A.subs(c0, 5).as_explicit() == ImmutableDenseMatrix([[0, 0, -5], [1, 0, -c1], [0, 1, -c2]])
    assert A.subs(x, 5) == A
    p = Poly(x**2 + 1, x)
    q = Poly(x**2 + 2, x)
    assert CompanionMatrix(p).subs(p, q) == CompanionMatrix(q)

    # Coefficient replacement containing generator preserves shape and entries
    C1 = CompanionMatrix(Poly(x + c0, x))
    C1_sub = C1.subs(c0, x**2)
    assert C1_sub.shape == (1, 1)
    assert C1_sub.as_explicit() == ImmutableDenseMatrix([[-x**2]])

    # Symbol-free targets and expressions with bound variables in coefficients are substituted
    C_pi = CompanionMatrix(Poly(x + pi, x))
    assert C_pi.subs(pi, 2).as_explicit() == ImmutableDenseMatrix([[-2]])
    f = Function('f')
    t = Symbol('t')
    C_int = CompanionMatrix(Poly([1, Integral(f(t), (t, 0, 1))], x, domain='EX'))
    assert C_int.subs(f(t), 1).as_explicit() == ImmutableDenseMatrix([[-Integral(1, (t, 0, 1))]])

    # PurePoly and coefficient domain (including finite field characteristic and fraction fields) are preserved
    p_gf2 = PurePoly(x + c0, x, domain=GF(2)[c0])
    C_gf2_sub = CompanionMatrix(p_gf2).subs(c0, 2)
    assert isinstance(C_gf2_sub.args[0], PurePoly)
    assert C_gf2_sub.args[0].domain == GF(2)[c0]
    assert C_gf2_sub.as_explicit() == ImmutableDenseMatrix([[0]])
    C_gf2_sym = CompanionMatrix(p_gf2).subs(c0, c1)
    assert C_gf2_sym.subs(c1, 2).as_explicit() == ImmutableDenseMatrix([[0]])
    p_gf2_frac = PurePoly(x + 1/c0, x, domain=GF(2).frac_field(c0))
    C_gf2_frac = CompanionMatrix(p_gf2_frac).subs(c0, c1)
    assert C_gf2_frac.args[0].domain == GF(2).frac_field(c1)
    assert C_gf2_frac.subs(c1, c1 + 2).as_explicit() == ImmutableDenseMatrix([[-1/c1]])


def test_as_explicit():
    c0, c1, c2 = symbols('c0:3')
    x = Symbol('x')
    assert CompanionMatrix(Poly([1, c0], x)).as_explicit() == \
        ImmutableDenseMatrix([-c0])
    assert CompanionMatrix(Poly([1, c1, c0], x)).as_explicit() == \
        ImmutableDenseMatrix([[0, -c0], [1, -c1]])
    assert CompanionMatrix(Poly([1, c2, c1, c0], x)).as_explicit() == \
        ImmutableDenseMatrix([[0, 0, -c0], [1, 0, -c1], [0, 1, -c2]])
