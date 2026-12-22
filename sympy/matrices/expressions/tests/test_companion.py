from __future__ import annotations
from sympy.concrete.summations import Sum
from sympy.core.expr import unchanged
from sympy.core.symbol import Symbol, symbols
from sympy.matrices.immutable import ImmutableDenseMatrix
from sympy.matrices.expressions.companion import CompanionMatrix
from sympy.matrices.expressions.diagonal import DiagMatrix
from sympy.matrices.expressions.matexpr import MatrixElement, MatrixSymbol
from sympy.matrices.expressions.trace import Trace
from sympy.polys.polytools import Poly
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

    assert A.subs(c0, 5) == CompanionMatrix(Poly([1, c2, c1, 5], x))
    assert A.subs(x, 5) == A
    p = Poly(x**2 + 1, x)
    q = Poly(x**2 + 2, x)
    assert CompanionMatrix(p).subs(p, q) == CompanionMatrix(q)


def test_as_explicit():
    c0, c1, c2 = symbols('c0:3')
    x = Symbol('x')
    assert CompanionMatrix(Poly([1, c0], x)).as_explicit() == \
        ImmutableDenseMatrix([-c0])
    assert CompanionMatrix(Poly([1, c1, c0], x)).as_explicit() == \
        ImmutableDenseMatrix([[0, -c0], [1, -c1]])
    assert CompanionMatrix(Poly([1, c2, c1, c0], x)).as_explicit() == \
        ImmutableDenseMatrix([[0, 0, -c0], [1, 0, -c1], [0, 1, -c2]])
