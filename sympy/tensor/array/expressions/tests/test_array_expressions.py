from __future__ import annotations
import random

from sympy import tensordiagonal, eye, KroneckerDelta, Array, Sum
from sympy.core.symbol import symbols
from sympy.functions.elementary.trigonometric import (cos, sin)
from sympy.matrices.expressions.diagonal import DiagMatrix
from sympy.matrices.expressions.matexpr import MatrixSymbol
from sympy.matrices.expressions.special import ZeroMatrix
from sympy.tensor.array.arrayop import (permutedims, tensorcontraction, tensorproduct)
from sympy.tensor.array.dense_ndim_array import ImmutableDenseNDimArray
from sympy.combinatorics import Permutation
from sympy.tensor.array.expressions.array_expressions import ZeroArray, OneArray, ArraySymbol, ArrayElement, \
    PermuteDims, ArrayContraction, ArrayTensorProduct, ArrayDiagonal, \
    ArrayAdd, nest_permutation, ArrayElementwiseApplyFunc, _EditArrayContraction, _ArgE, _array_tensor_product, \
    _array_contraction, _array_diagonal, _array_add, _permute_dims, Reshape, ArraySum, _split_scalar_coefficient, \
    get_shape, get_ndim, _ArrayExpr
from sympy.testing.pytest import raises

i, j, k, l, m, n = symbols("i j k l m n")


M = ArraySymbol("M", (k, k))
N = ArraySymbol("N", (k, k))
P = ArraySymbol("P", (k, k))
Q = ArraySymbol("Q", (k, k))

A = ArraySymbol("A", (k, k))
B = ArraySymbol("B", (k, k))
C = ArraySymbol("C", (k, k))
D = ArraySymbol("D", (k, k))

X = ArraySymbol("X", (k, k))
Y = ArraySymbol("Y", (k, k))

a = ArraySymbol("a", (k, 1))
b = ArraySymbol("b", (k, 1))
c = ArraySymbol("c", (k, 1))
d = ArraySymbol("d", (k, 1))


def test_array_symbol_and_element():
    A = ArraySymbol("A", (2,))
    A0 = ArrayElement(A, (0,))
    A1 = ArrayElement(A, (1,))
    assert A[0] == A0
    assert A[1] != A0
    assert A.as_explicit() == ImmutableDenseNDimArray([A0, A1])

    A2 = tensorproduct(A, A)
    assert A2.shape == (2, 2)
    # TODO: not yet supported:
    # assert A2.as_explicit() == Array([[A[0]*A[0], A[1]*A[0]], [A[0]*A[1], A[1]*A[1]]])
    A3 = tensorcontraction(A2, (0, 1))
    assert A3.shape == ()
    # TODO: not yet supported:
    # assert A3.as_explicit() == Array([])

    A = ArraySymbol("A", (2, 3, 4))
    Ae = A.as_explicit()
    assert Ae == ImmutableDenseNDimArray(
        [[[ArrayElement(A, (i, j, k)) for k in range(4)] for j in range(3)] for i in range(2)])

    p = _permute_dims(A, Permutation(0, 2, 1))
    assert isinstance(p, PermuteDims)

    A = ArraySymbol("A", (2,))
    raises(IndexError, lambda: A[()])
    raises(IndexError, lambda: A[0, 1])
    raises(ValueError, lambda: A[-1])
    raises(ValueError, lambda: A[2])

    O = OneArray(3, 4)
    Z = ZeroArray(m, n)

    raises(IndexError, lambda: O[()])
    raises(IndexError, lambda: O[1, 2, 3])
    raises(ValueError, lambda: O[3, 0])
    raises(ValueError, lambda: O[0, 4])

    assert O[1, 2] == 1
    assert Z[1, 2] == 0


def test_zero_array():
    assert ZeroArray() == 0
    assert ZeroArray().is_Integer

    za = ZeroArray(3, 2, 4)
    assert za.shape == (3, 2, 4)
    za_e = za.as_explicit()
    assert za_e.shape == (3, 2, 4)

    m, n, k = symbols("m n k")
    za = ZeroArray(m, n, k, 2)
    assert za.shape == (m, n, k, 2)
    raises(ValueError, lambda: za.as_explicit())


def test_one_array():
    assert OneArray() == 1
    assert OneArray().is_Integer

    oa = OneArray(3, 2, 4)
    assert oa.shape == (3, 2, 4)
    oa_e = oa.as_explicit()
    assert oa_e.shape == (3, 2, 4)

    m, n, k = symbols("m n k")
    oa = OneArray(m, n, k, 2)
    assert oa.shape == (m, n, k, 2)
    raises(ValueError, lambda: oa.as_explicit())


def test_arrayexpr_contraction_construction():

    cg = _array_contraction(A)
    assert cg == A

    cg = _array_contraction(_array_tensor_product(A, B), (1, 0))
    assert cg == _array_contraction(_array_tensor_product(A, B), (0, 1))

    cg = _array_contraction(_array_tensor_product(M, N), (0, 1))
    indtup = cg._get_contraction_tuples()
    assert indtup == [[(0, 0), (0, 1)]]
    assert cg._contraction_tuples_to_contraction_indices(cg.expr, indtup) == [(0, 1)]

    cg = _array_contraction(_array_tensor_product(M, N), (1, 2))
    indtup = cg._get_contraction_tuples()
    assert indtup == [[(0, 1), (1, 0)]]
    assert cg._contraction_tuples_to_contraction_indices(cg.expr, indtup) == [(1, 2)]

    cg = _array_contraction(_array_tensor_product(M, M, N), (1, 4), (2, 5))
    indtup = cg._get_contraction_tuples()
    assert indtup == [[(0, 0), (1, 1)], [(0, 1), (2, 0)]]
    assert cg._contraction_tuples_to_contraction_indices(cg.expr, indtup) == [(0, 3), (1, 4)]

    # Test removal of trivial contraction: a single-index contraction group
    # sums over the axis, hence removing it from the shape (on a size-1 axis
    # this amounts to just dropping the axis, expressed by a reshape):
    assert _array_contraction(a, (1,)) == Reshape(a, (k,))
    assert _array_contraction(a, (1,)).shape == ArrayContraction(a, (1,)).shape == (k,)
    expr = _array_contraction(_array_tensor_product(a, b), (0, 2), (1,), (3,))
    assert expr.shape == ()
    assert get_shape(expr) == ArrayContraction(_array_tensor_product(a, b), (0, 2), (1,), (3,)).shape


def test_arrayexpr_array_flatten():

    # Flatten nested ArrayTensorProduct objects:
    expr1 = _array_tensor_product(M, N)
    expr2 = _array_tensor_product(P, Q)
    expr = _array_tensor_product(expr1, expr2)
    assert expr == _array_tensor_product(M, N, P, Q)
    assert expr.args == (M, N, P, Q)

    # Flatten mixed ArrayTensorProduct and ArrayContraction objects:
    cg1 = _array_contraction(expr1, (1, 2))
    cg2 = _array_contraction(expr2, (0, 3))

    expr = _array_tensor_product(cg1, cg2)
    assert expr == _array_contraction(_array_tensor_product(M, N, P, Q), (1, 2), (4, 7))

    expr = _array_tensor_product(M, cg1)
    assert expr == _array_contraction(_array_tensor_product(M, M, N), (3, 4))

    # Flatten nested ArrayContraction objects:
    cgnested = _array_contraction(cg1, (0, 1))
    assert cgnested == _array_contraction(_array_tensor_product(M, N), (0, 3), (1, 2))

    cgnested = _array_contraction(_array_tensor_product(cg1, cg2), (0, 3))
    assert cgnested == _array_contraction(_array_tensor_product(M, N, P, Q), (0, 6), (1, 2), (4, 7))

    cg3 = _array_contraction(_array_tensor_product(M, N, P, Q), (1, 3), (2, 4))
    cgnested = _array_contraction(cg3, (0, 1))
    assert cgnested == _array_contraction(_array_tensor_product(M, N, P, Q), (0, 5), (1, 3), (2, 4))

    cgnested = _array_contraction(cg3, (0, 3), (1, 2))
    assert cgnested == _array_contraction(_array_tensor_product(M, N, P, Q), (0, 7), (1, 3), (2, 4), (5, 6))

    cg4 = _array_contraction(_array_tensor_product(M, N, P, Q), (1, 5), (3, 7))
    cgnested = _array_contraction(cg4, (0, 1))
    assert cgnested == _array_contraction(_array_tensor_product(M, N, P, Q), (0, 2), (1, 5), (3, 7))

    cgnested = _array_contraction(cg4, (0, 1), (2, 3))
    assert cgnested == _array_contraction(_array_tensor_product(M, N, P, Q), (0, 2), (1, 5), (3, 7), (4, 6))

    cg = _array_diagonal(cg4)
    assert cg == cg4
    assert isinstance(cg, type(cg4))

    # Flatten nested ArrayDiagonal objects:
    cg1 = _array_diagonal(expr1, (1, 2))
    cg2 = _array_diagonal(expr2, (0, 3))
    cg3 = _array_diagonal(_array_tensor_product(M, N, P, Q), (1, 3), (2, 4))
    cg4 = _array_diagonal(_array_tensor_product(M, N, P, Q), (1, 5), (3, 7))

    cgnested = _array_diagonal(cg1, (0, 1))
    assert cgnested == _array_diagonal(_array_tensor_product(M, N), (1, 2), (0, 3))

    cgnested = _array_diagonal(cg3, (1, 2))
    assert cgnested == _array_diagonal(_array_tensor_product(M, N, P, Q), (1, 3), (2, 4), (5, 6))

    cgnested = _array_diagonal(cg4, (1, 2))
    assert cgnested == _array_diagonal(_array_tensor_product(M, N, P, Q), (1, 5), (3, 7), (2, 4))

    cg = _array_add(M, N)
    cg2 = _array_add(cg, P)
    assert isinstance(cg2, ArrayAdd)
    assert cg2.args == (M, N, P)
    assert cg2.shape == (k, k)

    expr = _array_tensor_product(_array_diagonal(X, (0, 1)), _array_diagonal(A, (0, 1)))
    assert expr == _array_diagonal(_array_tensor_product(X, A), (0, 1), (2, 3))

    expr1 = _array_diagonal(_array_tensor_product(X, A), (1, 2))
    expr2 = _array_tensor_product(expr1, a)
    assert expr2 == _permute_dims(_array_diagonal(_array_tensor_product(X, A, a), (1, 2)), [0, 1, 4, 2, 3])

    expr1 = _array_contraction(_array_tensor_product(X, A), (1, 2))
    expr2 = _array_tensor_product(expr1, a)
    assert isinstance(expr2, ArrayContraction)
    assert isinstance(expr2.expr, ArrayTensorProduct)

    cg = _array_tensor_product(_array_diagonal(_array_tensor_product(A, X, Y), (0, 3), (1, 5)), a, b)
    assert cg == _permute_dims(_array_diagonal(_array_tensor_product(A, X, Y, a, b), (0, 3), (1, 5)), [0, 1, 6, 7, 2, 3, 4, 5])

def test_flattening_issue_28823():
    A = ArraySymbol("A", (1, 1, 1, 1, k, 1, 1, 1))
    expr = ArrayDiagonal(A, (2, 6), (3, 7))  # ==> (1, 1, k, 1, 1, 1)
    expr = ArrayDiagonal(expr, (0, 4), (1, 5))  # ==> (k, 1, 1, 1)
    flat = expr.doit()
    assert flat == ArrayDiagonal(A, (0, 2, 6), (1, 3, 7))

    expr = ArrayDiagonal(ArrayDiagonal(ArrayDiagonal(A, (0, 1)), (0, 1)), (1, 2))
    assert expr.doit() == ArrayDiagonal(A, (0, 1), (2, 3), (5, 6))


def test_arrayexpr_tensor_product_scalar_coefficients():
    x, y = symbols("x y")
    Ms = MatrixSymbol("Ms", k, k)
    Ns = MatrixSymbol("Ns", k, k)

    # Scalar (rank-0) arguments are merged into a single leading scalar
    # factor during canonicalization:
    assert ArrayTensorProduct(x, M, y, N).doit() == ArrayTensorProduct(x*y, M, N)
    assert ArrayTensorProduct(x, M, y, N).doit().shape == (k, k, k, k)
    assert ArrayTensorProduct(2, M, 3, N).doit() == ArrayTensorProduct(6, M, N)

    # A zero scalar coefficient gives a ZeroArray of the full shape:
    assert ArrayTensorProduct(0, M, N).doit() == ZeroArray(k, k, k, k)
    assert ArrayTensorProduct(x, M, 0, N).doit() == ZeroArray(k, k, k, k)

    # A product of scalars only collapses to a plain scalar product:
    assert ArrayTensorProduct(x, y).doit() == x*y

    # A Mul argument containing an array factor used to be silently
    # treated as a scalar, computing a wrong shape; it is now split into
    # its scalar coefficient and its array part on construction:
    tp = ArrayTensorProduct(2*M, N)
    assert tp.args == (2, M, N)
    assert tp.shape == (k, k, k, k)
    assert tp.doit() == ArrayTensorProduct(2, M, N)
    assert ArrayTensorProduct(x*y*M, N).doit() == ArrayTensorProduct(x*y, M, N)

    # Scalar coefficients of MatrixExpr arguments are extracted as well:
    assert ArrayTensorProduct(2*Ms, Ns).doit() == ArrayTensorProduct(2, Ms, Ns)
    assert ArrayTensorProduct(2*Ms, 3*Ns).doit() == ArrayTensorProduct(6, Ms, Ns)
    assert ArrayTensorProduct(x*Ms*Ns, y*Ns).doit() == ArrayTensorProduct(x*y, Ms*Ns, Ns)

    # Rank-0 array expressions (e.g. full contractions) are not merged
    # into the scalar coefficient:
    tr = ArrayContraction(Ms, (0, 1))
    assert _array_tensor_product(3, tr) == ArrayContraction(ArrayTensorProduct(3, Ms), (0, 1))

    # _split_scalar_coefficient splits arguments modulo their scalar
    # coefficient:
    from sympy import S
    assert _split_scalar_coefficient(2*Ms) == (2, Ms)
    assert _split_scalar_coefficient(Ms) == (S.One, Ms)
    assert _split_scalar_coefficient(x*y) == (x*y, None)
    assert _split_scalar_coefficient(2*M) == (2, M)


def test_arrayexpr_array_diagonal():
    cg = _array_diagonal(M, (1, 0))
    assert cg == _array_diagonal(M, (0, 1))

    cg = _array_diagonal(_array_tensor_product(M, N, P), (4, 1), (2, 0))
    assert cg == _array_diagonal(_array_tensor_product(M, N, P), (1, 4), (0, 2))

    cg = _array_diagonal(_array_tensor_product(M, N), (1, 2), (3,), allow_trivial_diags=True)
    assert cg == _permute_dims(_array_diagonal(_array_tensor_product(M, N), (1, 2)), [0, 2, 1])

    Ax = ArraySymbol("Ax", shape=(1, 2, 3, 4, 3, 5, 6, 2, 7))
    cg = _array_diagonal(Ax, (1, 7), (3,), (2, 4), (6,), allow_trivial_diags=True)
    assert cg == _permute_dims(_array_diagonal(Ax, (1, 7), (2, 4)), [0, 2, 4, 5, 1, 6, 3])

    cg = _array_diagonal(M, (0,), allow_trivial_diags=True)
    assert cg == _permute_dims(M, [1, 0])

    raises(ValueError, lambda: _array_diagonal(M, (0, 0)))


def test_arrayexpr_array_shape():
    expr = _array_tensor_product(M, N, P, Q)
    assert expr.shape == (k, k, k, k, k, k, k, k)
    Z = MatrixSymbol("Z", m, n)
    expr = _array_tensor_product(M, Z)
    assert expr.shape == (k, k, m, n)
    expr2 = _array_contraction(expr, (0, 1))
    assert expr2.shape == (m, n)
    expr2 = _array_diagonal(expr, (0, 1))
    assert expr2.shape == (m, n, k)
    exprp = _permute_dims(expr, [2, 1, 3, 0])
    assert exprp.shape == (m, k, n, k)
    expr3 = _array_tensor_product(N, Z)
    expr2 = _array_add(expr, expr3)
    assert expr2.shape == (k, k, m, n)

    # Contraction along axes with discordant dimensions:
    raises(ValueError, lambda: _array_contraction(expr, (1, 2)))
    # Also diagonal needs the same dimensions:
    raises(ValueError, lambda: _array_diagonal(expr, (1, 2)))
    # Diagonal requires at least to axes to compute the diagonal:
    raises(ValueError, lambda: _array_diagonal(expr, (1,)))


def test_arrayexpr_permutedims_sink():

    cg = _permute_dims(_array_tensor_product(M, N), [0, 1, 3, 2], nest_permutation=False)
    sunk = nest_permutation(cg)
    assert sunk == _array_tensor_product(M, _permute_dims(N, [1, 0]))

    cg = _permute_dims(_array_tensor_product(M, N), [1, 0, 3, 2], nest_permutation=False)
    sunk = nest_permutation(cg)
    assert sunk == _array_tensor_product(_permute_dims(M, [1, 0]), _permute_dims(N, [1, 0]))

    cg = _permute_dims(_array_tensor_product(M, N), [3, 2, 1, 0], nest_permutation=False)
    sunk = nest_permutation(cg)
    assert sunk == _array_tensor_product(_permute_dims(N, [1, 0]), _permute_dims(M, [1, 0]))

    cg = _permute_dims(_array_contraction(_array_tensor_product(M, N), (1, 2)), [1, 0], nest_permutation=False)
    sunk = nest_permutation(cg)
    assert sunk == _array_contraction(_permute_dims(_array_tensor_product(M, N), [[0, 3]]), (1, 2))

    cg = _permute_dims(_array_tensor_product(M, N), [1, 0, 3, 2], nest_permutation=False)
    sunk = nest_permutation(cg)
    assert sunk == _array_tensor_product(_permute_dims(M, [1, 0]), _permute_dims(N, [1, 0]))

    cg = _permute_dims(_array_contraction(_array_tensor_product(M, N, P), (1, 2), (3, 4)), [1, 0], nest_permutation=False)
    sunk = nest_permutation(cg)
    assert sunk == _array_contraction(_permute_dims(_array_tensor_product(M, N, P), [[0, 5]]), (1, 2), (3, 4))


def test_arrayexpr_push_indices_up_and_down():

    indices = list(range(12))

    contr_diag_indices = [(0, 6), (2, 8)]
    assert ArrayContraction._push_indices_down(contr_diag_indices, indices) == (1, 3, 4, 5, 7, 9, 10, 11, 12, 13, 14, 15)
    assert ArrayContraction._push_indices_up(contr_diag_indices, indices) == (None, 0, None, 1, 2, 3, None, 4, None, 5, 6, 7)

    assert ArrayDiagonal._push_indices_down(contr_diag_indices, indices, 10) == (1, 3, 4, 5, 7, 9, (0, 6), (2, 8), None, None, None, None)
    assert ArrayDiagonal._push_indices_up(contr_diag_indices, indices, 10) == (6, 0, 7, 1, 2, 3, 6, 4, 7, 5, None, None)

    contr_diag_indices = [(1, 2), (7, 8)]
    assert ArrayContraction._push_indices_down(contr_diag_indices, indices) == (0, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15)
    assert ArrayContraction._push_indices_up(contr_diag_indices, indices) == (0, None, None, 1, 2, 3, 4, None, None, 5, 6, 7)

    assert ArrayDiagonal._push_indices_down(contr_diag_indices, indices, 10) == (0, 3, 4, 5, 6, 9, (1, 2), (7, 8), None, None, None, None)
    assert ArrayDiagonal._push_indices_up(contr_diag_indices, indices, 10) == (0, 6, 6, 1, 2, 3, 4, 7, 7, 5, None, None)


def test_arrayexpr_split_multiple_contractions():
    a = MatrixSymbol("a", k, 1)
    b = MatrixSymbol("b", k, 1)
    A = MatrixSymbol("A", k, k)
    B = MatrixSymbol("B", k, k)
    C = MatrixSymbol("C", k, k)
    X = MatrixSymbol("X", k, k)

    cg = _array_contraction(_array_tensor_product(A.T, a, b, b.T, (A*X*b).applyfunc(cos)), (1, 2, 8), (5, 6, 9))
    expected = _array_contraction(_array_tensor_product(A.T, DiagMatrix(a), OneArray(1), b, b.T, (A*X*b).applyfunc(cos)), (1, 3), (2, 9), (6, 7, 10))
    assert cg.split_multiple_contractions().dummy_eq(expected)

    # Check no overlap of lines:

    cg = _array_contraction(_array_tensor_product(A, a, C, a, B), (1, 2, 4), (5, 6, 8), (3, 7))
    assert cg.split_multiple_contractions() == cg

    cg = _array_contraction(_array_tensor_product(a, b, A), (0, 2, 4), (1, 3))
    assert cg.split_multiple_contractions() == cg


def test_arrayexpr_nested_permutations():

    cg = _permute_dims(_permute_dims(M, (1, 0)), (1, 0))
    assert cg == M

    times = 3
    plist1 = [list(range(6)) for i in range(times)]
    plist2 = [list(range(6)) for i in range(times)]

    for i in range(times):
        random.shuffle(plist1[i])
        random.shuffle(plist2[i])

    plist1.append([2, 5, 4, 1, 0, 3])
    plist2.append([3, 5, 0, 4, 1, 2])

    plist1.append([2, 5, 4, 0, 3, 1])
    plist2.append([3, 0, 5, 1, 2, 4])

    plist1.append([5, 4, 2, 0, 3, 1])
    plist2.append([4, 5, 0, 2, 3, 1])

    Me = M.subs(k, 3).as_explicit()
    Ne = N.subs(k, 3).as_explicit()
    Pe = P.subs(k, 3).as_explicit()
    cge = tensorproduct(Me, Ne, Pe)

    for permutation_array1, permutation_array2 in zip(plist1, plist2):
        p1 = Permutation(permutation_array1)
        p2 = Permutation(permutation_array2)

        cg = _permute_dims(
            _permute_dims(
                _array_tensor_product(M, N, P),
                p1),
            p2
        )
        result = _permute_dims(
            _array_tensor_product(M, N, P),
            p2*p1
        )
        assert cg == result

        # Check that `permutedims` behaves the same way with explicit-component arrays:
        result1 = _permute_dims(_permute_dims(cge, p1), p2)
        result2 = _permute_dims(cge, p2*p1)
        assert result1 == result2


def test_arrayexpr_contraction_permutation_mix():

    Me = M.subs(k, 3).as_explicit()
    Ne = N.subs(k, 3).as_explicit()

    cg1 = _array_contraction(PermuteDims(_array_tensor_product(M, N), Permutation([0, 2, 1, 3])), (2, 3))
    cg2 = _array_contraction(_array_tensor_product(M, N), (1, 3))
    assert cg1 == cg2
    cge1 = tensorcontraction(permutedims(tensorproduct(Me, Ne), Permutation([0, 2, 1, 3])), (2, 3))
    cge2 = tensorcontraction(tensorproduct(Me, Ne), (1, 3))
    assert cge1 == cge2

    cg1 = _permute_dims(_array_tensor_product(M, N), Permutation([0, 1, 3, 2]))
    cg2 = _array_tensor_product(M, _permute_dims(N, Permutation([1, 0])))
    assert cg1 == cg2

    cg1 = _array_contraction(
        _permute_dims(
            _array_tensor_product(M, N, P, Q), Permutation([0, 2, 3, 1, 4, 5, 7, 6])),
        (1, 2), (3, 5)
    )
    cg2 = _array_contraction(
        _array_tensor_product(M, N, P, _permute_dims(Q, Permutation([1, 0]))),
        (1, 5), (2, 3)
    )
    assert cg1 == cg2

    cg1 = _array_contraction(
        _permute_dims(
            _array_tensor_product(M, N, P, Q), Permutation([1, 0, 4, 6, 2, 7, 5, 3])),
        (0, 1), (2, 6), (3, 7)
    )
    cg2 = _permute_dims(
        _array_contraction(
            _array_tensor_product(M, P, Q, N),
            (0, 1), (2, 3), (4, 7)),
        [1, 0]
    )
    assert cg1 == cg2

    cg1 = _array_contraction(
        _permute_dims(
            _array_tensor_product(M, N, P, Q), Permutation([1, 0, 4, 6, 7, 2, 5, 3])),
        (0, 1), (2, 6), (3, 7)
    )
    cg2 = _permute_dims(
        _array_contraction(
            _array_tensor_product(_permute_dims(M, [1, 0]), N, P, Q),
            (0, 1), (3, 6), (4, 5)
        ),
        Permutation([1, 0])
    )
    assert cg1 == cg2


def test_arrayexpr_permute_tensor_product():
    cg1 = _permute_dims(_array_tensor_product(M, N, P, Q), Permutation([2, 3, 1, 0, 5, 4, 6, 7]))
    cg2 = _array_tensor_product(N, _permute_dims(M, [1, 0]),
                                    _permute_dims(P, [1, 0]), Q)
    assert cg1 == cg2

    # TODO: reverse operation starting with `PermuteDims` and getting down to `bb`...
    cg1 = _permute_dims(_array_tensor_product(M, N, P, Q), Permutation([2, 3, 4, 5, 0, 1, 6, 7]))
    cg2 = _array_tensor_product(N, P, M, Q)
    assert cg1 == cg2

    cg1 = _permute_dims(_array_tensor_product(M, N, P, Q), Permutation([2, 3, 4, 6, 5, 7, 0, 1]))
    assert cg1.expr == _array_tensor_product(N, P, Q, M)
    assert cg1.permutation == Permutation([0, 1, 2, 4, 3, 5, 6, 7])

    cg1 = _array_contraction(
        _permute_dims(
            _array_tensor_product(N, Q, Q, M),
            [2, 1, 5, 4, 0, 3, 6, 7]),
        [1, 2, 6])
    cg2 = _permute_dims(_array_contraction(_array_tensor_product(Q, Q, N, M), (3, 5, 6)), [0, 2, 3, 1, 4])
    assert cg1 == cg2

    cg1 = _array_contraction(
        _array_contraction(
            _array_contraction(
                _array_contraction(
                    _permute_dims(
                        _array_tensor_product(N, Q, Q, M),
                        [2, 1, 5, 4, 0, 3, 6, 7]),
                    [1, 2, 6]),
                [1, 3, 4]),
            [1]),
        [0])
    cg2 = _array_contraction(_array_tensor_product(M, N, Q, Q), (0, 3, 5), (1, 4, 7), (2,), (6,))
    assert cg1 == cg2


def test_arrayexpr_canonicalize_diagonal__permute_dims():
    tp = _array_tensor_product(M, Q, N, P)
    expr = _array_diagonal(
        _permute_dims(tp, [0, 1, 2, 4, 7, 6, 3, 5]), (2, 4, 5), (6, 7),
        (0, 3))
    result = _array_diagonal(tp, (2, 6, 7), (3, 5), (0, 4))
    assert expr == result

    tp = _array_tensor_product(M, N, P, Q)
    expr = _array_diagonal(_permute_dims(tp, [0, 5, 2, 4, 1, 6, 3, 7]), (1, 2, 6), (3, 4))
    result = _array_diagonal(_array_tensor_product(M, P, N, Q), (3, 4, 5), (1, 2))
    assert expr == result


def test_arrayexpr_canonicalize_diagonal_contraction():
    tp = _array_tensor_product(M, N, P, Q)
    expr = _array_contraction(_array_diagonal(tp, (1, 3, 4)), (0, 3))
    result = _array_diagonal(_array_contraction(_array_tensor_product(M, N, P, Q), (0, 6)), (0, 2, 3))
    assert expr == result

    expr = _array_contraction(_array_diagonal(tp, (0, 1, 2, 3, 7)), (1, 2, 3))
    result = _array_contraction(_array_tensor_product(M, N, P, Q), (0, 1, 2, 3, 5, 6, 7))
    assert expr == result

    expr = _array_contraction(_array_diagonal(tp, (0, 2, 6, 7)), (1, 2, 3))
    result = _array_diagonal(_array_contraction(tp, (3, 4, 5)), (0, 2, 3, 4))
    assert expr == result

    td = _array_diagonal(_array_tensor_product(M, N, P, Q), (0, 3))
    expr = _array_contraction(td, (2, 1), (0, 4, 6, 5, 3))
    result = _array_contraction(_array_tensor_product(M, N, P, Q), (0, 1, 3, 5, 6, 7), (2, 4))
    assert expr == result


def test_arrayexpr_array_wrong_permutation_size():
    cg = _array_tensor_product(M, N)
    raises(ValueError, lambda: _permute_dims(cg, [1, 0]))
    raises(ValueError, lambda: _permute_dims(cg, [1, 0, 2, 3, 5, 4]))


def test_arrayexpr_nested_array_elementwise_add():
    cg = _array_contraction(_array_add(
        _array_tensor_product(M, N),
        _array_tensor_product(N, M)
    ), (1, 2))
    result = _array_add(
        _array_contraction(_array_tensor_product(M, N), (1, 2)),
        _array_contraction(_array_tensor_product(N, M), (1, 2))
    )
    assert cg == result

    cg = _array_diagonal(_array_add(
        _array_tensor_product(M, N),
        _array_tensor_product(N, M)
    ), (1, 2))
    result = _array_add(
        _array_diagonal(_array_tensor_product(M, N), (1, 2)),
        _array_diagonal(_array_tensor_product(N, M), (1, 2))
    )
    assert cg == result


def test_arrayexpr_array_expr_zero_array():
    za1 = ZeroArray(k, l, m, n)
    zm1 = ZeroMatrix(m, n)

    za2 = ZeroArray(k, m, m, n)
    zm2 = ZeroMatrix(m, m)
    zm3 = ZeroMatrix(k, k)

    assert _array_tensor_product(M, N, za1) == ZeroArray(k, k, k, k, k, l, m, n)
    assert _array_tensor_product(M, N, zm1) == ZeroArray(k, k, k, k, m, n)

    assert _array_contraction(za1, (3,)) == ZeroArray(k, l, m)
    assert _array_contraction(zm1, (1,)) == ZeroArray(m)
    assert _array_contraction(za2, (1, 2)) == ZeroArray(k, n)
    assert _array_contraction(zm2, (0, 1)) == 0

    assert _array_diagonal(za2, (1, 2)) == ZeroArray(k, n, m)
    assert _array_diagonal(zm2, (0, 1)) == ZeroArray(m)

    assert _permute_dims(za1, [2, 1, 3, 0]) == ZeroArray(m, l, n, k)
    assert _permute_dims(zm1, [1, 0]) == ZeroArray(n, m)

    assert _array_add(za1) == za1
    assert _array_add(zm1) == ZeroArray(m, n)
    tp1 = _array_tensor_product(MatrixSymbol("A", k, l), MatrixSymbol("B", m, n))
    assert _array_add(tp1, za1) == tp1
    tp2 = _array_tensor_product(MatrixSymbol("C", k, l), MatrixSymbol("D", m, n))
    assert _array_add(tp1, za1, tp2) == _array_add(tp1, tp2)
    assert _array_add(M, zm3) == M
    assert _array_add(M, N, zm3) == _array_add(M, N)


def test_arrayexpr_array_expr_applyfunc():

    A = ArraySymbol("A", (3, k, 2))
    aaf = ArrayElementwiseApplyFunc(sin, A)
    assert aaf.shape == (3, k, 2)


def test_edit_array_contraction():
    cg = _array_contraction(_array_tensor_product(A, B, C, D), (1, 2, 5))
    ecg = _EditArrayContraction(cg)
    assert ecg.to_array_contraction() == cg

    ecg.args_with_ind[1], ecg.args_with_ind[2] = ecg.args_with_ind[2], ecg.args_with_ind[1]
    assert ecg.to_array_contraction() == _array_contraction(_array_tensor_product(A, C, B, D), (1, 3, 4))

    ci = ecg.get_new_contraction_index()
    new_arg = _ArgE(X)
    new_arg.indices = [ci, ci]
    ecg.args_with_ind.insert(2, new_arg)
    assert ecg.to_array_contraction() == _array_contraction(_array_tensor_product(A, C, X, B, D), (1, 3, 6), (4, 5))

    assert ecg.get_contraction_indices() == [[1, 3, 6], [4, 5]]
    assert [[tuple(j) for j in i] for i in ecg.get_contraction_indices_to_ind_rel_pos()] == [[(0, 1), (1, 1), (3, 0)], [(2, 0), (2, 1)]]
    assert [list(i) for i in ecg.get_mapping_for_index(0)] == [[0, 1], [1, 1], [3, 0]]
    assert [list(i) for i in ecg.get_mapping_for_index(1)] == [[2, 0], [2, 1]]
    raises(ValueError, lambda: ecg.get_mapping_for_index(2))

    ecg.args_with_ind.pop(1)
    assert ecg.to_array_contraction() == _array_contraction(_array_tensor_product(A, X, B, D), (1, 4), (2, 3))

    ecg.args_with_ind[0].indices[1] = ecg.args_with_ind[1].indices[0]
    ecg.args_with_ind[1].indices[1] = ecg.args_with_ind[2].indices[0]
    assert ecg.to_array_contraction() == _array_contraction(_array_tensor_product(A, X, B, D), (1, 2), (3, 4))

    ecg.insert_after(ecg.args_with_ind[1], _ArgE(C))
    assert ecg.to_array_contraction() == _array_contraction(_array_tensor_product(A, X, C, B, D), (1, 2), (3, 6))


def test_array_expressions_no_canonicalization():

    tp = _array_tensor_product(M, N, P)

    # ArrayTensorProduct:

    expr = ArrayTensorProduct(tp, N)
    assert str(expr) == "ArrayTensorProduct(ArrayTensorProduct(M, N, P), N)"
    assert expr.doit() == ArrayTensorProduct(M, N, P, N)

    expr = ArrayTensorProduct(ArrayContraction(M, (0, 1)), N)
    assert str(expr) == "ArrayTensorProduct(ArrayContraction(M, (0, 1)), N)"
    assert expr.doit() == ArrayContraction(ArrayTensorProduct(M, N), (0, 1))

    expr = ArrayTensorProduct(ArrayDiagonal(M, (0, 1)), N)
    assert str(expr) == "ArrayTensorProduct(ArrayDiagonal(M, (0, 1)), N)"
    assert expr.doit() == PermuteDims(ArrayDiagonal(ArrayTensorProduct(M, N), (0, 1)), [2, 0, 1])

    expr = ArrayTensorProduct(PermuteDims(M, [1, 0]), N)
    assert str(expr) == "ArrayTensorProduct(PermuteDims(M, (0 1)), N)"
    assert expr.doit() == PermuteDims(ArrayTensorProduct(M, N), [1, 0, 2, 3])

    # ArrayContraction:

    expr = ArrayContraction(_array_contraction(tp, (0, 2)), (0, 1))
    assert isinstance(expr, ArrayContraction)
    assert isinstance(expr.expr, ArrayContraction)
    assert str(expr) == "ArrayContraction(ArrayContraction(ArrayTensorProduct(M, N, P), (0, 2)), (0, 1))"
    assert expr.doit() == ArrayContraction(tp, (0, 2), (1, 3))

    expr = ArrayContraction(ArrayContraction(ArrayContraction(tp, (0, 1)), (0, 1)), (0, 1))
    assert expr.doit() == ArrayContraction(tp, (0, 1), (2, 3), (4, 5))
    # assert expr._canonicalize() == ArrayContraction(ArrayContraction(tp, (0, 1)), (0, 1), (2, 3))

    expr = ArrayContraction(ArrayDiagonal(tp, (0, 1)), (0, 1))
    assert str(expr) == "ArrayContraction(ArrayDiagonal(ArrayTensorProduct(M, N, P), (0, 1)), (0, 1))"
    assert expr.doit() == ArrayDiagonal(ArrayContraction(ArrayTensorProduct(N, M, P), (0, 1)), (0, 1))

    expr = ArrayContraction(PermuteDims(M, [1, 0]), (0, 1))
    assert str(expr) == "ArrayContraction(PermuteDims(M, (0 1)), (0, 1))"
    assert expr.doit() == ArrayContraction(M, (0, 1))

    # ArrayDiagonal:

    expr = ArrayDiagonal(ArrayDiagonal(tp, (0, 2)), (0, 1))
    assert str(expr) == "ArrayDiagonal(ArrayDiagonal(ArrayTensorProduct(M, N, P), (0, 2)), (0, 1))"
    assert expr.doit() == ArrayDiagonal(tp, (0, 2), (1, 3))

    expr = ArrayDiagonal(ArrayDiagonal(ArrayDiagonal(tp, (0, 1)), (0, 1)), (0, 1))
    assert expr.doit() == ArrayDiagonal(tp, (0, 1), (2, 3), (4, 5))
    assert expr._canonicalize() == expr.doit()

    expr = ArrayDiagonal(ArrayContraction(tp, (0, 1)), (0, 1))
    assert str(expr) == "ArrayDiagonal(ArrayContraction(ArrayTensorProduct(M, N, P), (0, 1)), (0, 1))"
    assert expr.doit() == expr

    expr = ArrayDiagonal(PermuteDims(M, [1, 0]), (0, 1))
    assert str(expr) == "ArrayDiagonal(PermuteDims(M, (0 1)), (0, 1))"
    assert expr.doit() == ArrayDiagonal(M, (0, 1))

    # ArrayAdd:

    expr = ArrayAdd(M)
    assert isinstance(expr, ArrayAdd)
    assert expr.doit() == M

    expr = ArrayAdd(ArrayAdd(M, N), P)
    assert str(expr) == "ArrayAdd(ArrayAdd(M, N), P)"
    assert expr.doit() == ArrayAdd(M, N, P)

    expr = ArrayAdd(M, ArrayAdd(N, ArrayAdd(P, M)))
    # The two occurrences of M are collected on canonicalization:
    assert expr.doit() == ArrayAdd(ArrayTensorProduct(2, M), N, P)
    assert expr._canonicalize() == ArrayAdd(M, N, ArrayAdd(P, M))

    expr = ArrayAdd(M, ZeroArray(k, k), N)
    assert str(expr) == "ArrayAdd(M, ZeroArray(k, k), N)"
    assert expr.doit() == ArrayAdd(M, N)

    # Scalars are not allowed in ArrayAdd:

    M3 = MatrixSymbol("M3", 3, 3)
    trace = ArrayContraction(M, (0, 1))
    raises(TypeError, lambda: ArrayAdd(i, j))
    raises(TypeError, lambda: ArrayAdd(2*i, j + 1))
    raises(TypeError, lambda: ArrayAdd(M3[0, 0], M3[1, 1]))
    raises(TypeError, lambda: ArrayAdd(M, i))
    raises(TypeError, lambda: ArrayAdd(trace, i))

    assert _array_add(i, j) == i + j
    assert _array_add(M3[0, 0], M3[1, 1]) == M3[0, 0] + M3[1, 1]
    assert _array_add(trace, i) == trace + i
    raises(TypeError, lambda: _array_add(M, i))

    expr = ArrayAdd(trace, ArrayContraction(N, (0, 1)))
    assert expr.doit() == expr
    expr = ArrayAdd(ArrayTensorProduct(i, j), trace)
    assert expr.doit() == i*j + trace
    assert expr.doit(deep=False) == i*j + trace

    # PermuteDims:

    expr = PermuteDims(PermuteDims(M, [1, 0]), [1, 0])
    assert str(expr) == "PermuteDims(PermuteDims(M, (0 1)), (0 1))"
    assert expr.doit() == M

    expr = PermuteDims(PermuteDims(PermuteDims(M, [1, 0]), [1, 0]), [1, 0])
    assert expr.doit() == PermuteDims(M, [1, 0])
    assert expr._canonicalize() == expr.doit()

    # Reshape

    expr = Reshape(A, (k**2,))
    assert expr.shape == (k**2,)
    assert isinstance(expr, Reshape)


def test_array_expr_construction_with_functions():

    tp = tensorproduct(M, N)
    assert tp == ArrayTensorProduct(M, N)

    expr = tensorproduct(A, eye(2))
    assert expr == ArrayTensorProduct(A, eye(2))

    # Contraction:

    expr = tensorcontraction(M, (0, 1))
    assert expr == ArrayContraction(M, (0, 1))

    expr = tensorcontraction(tp, (1, 2))
    assert expr == ArrayContraction(tp, (1, 2))

    expr = tensorcontraction(tensorcontraction(tp, (1, 2)), (0, 1))
    assert expr == ArrayContraction(tp, (0, 3), (1, 2))

    # Diagonalization:

    expr = tensordiagonal(M, (0, 1))
    assert expr == ArrayDiagonal(M, (0, 1))

    expr = tensordiagonal(tensordiagonal(tp, (0, 1)), (0, 1))
    assert expr == ArrayDiagonal(tp, (0, 1), (2, 3))

    # Permutation of dimensions:

    expr = permutedims(M, [1, 0])
    assert expr == PermuteDims(M, [1, 0])

    expr = permutedims(PermuteDims(tp, [1, 0, 2, 3]), [0, 1, 3, 2])
    assert expr == PermuteDims(tp, [1, 0, 3, 2])

    expr = PermuteDims(tp, index_order_new=["a", "b", "c", "d"], index_order_old=["d", "c", "b", "a"])
    assert expr == PermuteDims(tp, [3, 2, 1, 0])

    arr = Array(range(32)).reshape(2, 2, 2, 2, 2)
    expr = PermuteDims(arr, index_order_new=["a", "b", "c", "d", "e"], index_order_old=['b', 'e', 'a', 'd', 'c'])
    assert expr == PermuteDims(arr, [2, 0, 4, 3, 1])
    assert expr.as_explicit() == permutedims(arr, index_order_new=["a", "b", "c", "d", "e"], index_order_old=['b', 'e', 'a', 'd', 'c'])


def test_array_element_expressions():
    # Check commutative property:
    assert M[0, 0]*N[0, 0] == N[0, 0]*M[0, 0]

    # Check derivatives:
    assert M[0, 0].diff(M[0, 0]) == 1
    assert M[0, 0].diff(M[1, 0]) == 0
    assert M[0, 0].diff(N[0, 0]) == 0
    assert M[0, 1].diff(M[i, j]) == KroneckerDelta(i, 0)*KroneckerDelta(j, 1)
    assert M[0, 1].diff(N[i, j]) == 0

    K4 = ArraySymbol("K4", shape=(k, k, k, k))

    assert K4[i, j, k, l].diff(K4[1, 2, 3, 4]) == (
        KroneckerDelta(i, 1)*KroneckerDelta(j, 2)*KroneckerDelta(k, 3)*KroneckerDelta(l, 4)
    )


def test_array_expr_reshape():

    A = MatrixSymbol("A", 2, 2)
    B = ArraySymbol("B", (2, 2, 2))
    C = Array([1, 2, 3, 4])

    expr = Reshape(A, (4,))
    assert expr.expr == A
    assert expr.shape == (4,)
    assert expr.as_explicit() == Array([A[0, 0], A[0, 1], A[1, 0], A[1, 1]])

    expr = Reshape(B, (2, 4))
    assert expr.expr == B
    assert expr.shape == (2, 4)
    ee = expr.as_explicit()
    assert isinstance(ee, ImmutableDenseNDimArray)
    assert ee.shape == (2, 4)
    assert ee == Array([[B[0, 0, 0], B[0, 0, 1], B[0, 1, 0], B[0, 1, 1]], [B[1, 0, 0], B[1, 0, 1], B[1, 1, 0], B[1, 1, 1]]])

    expr = Reshape(A, (k, 2))
    assert expr.shape == (k, 2)

    raises(ValueError, lambda: Reshape(A, (2, 3)))
    raises(ValueError, lambda: Reshape(A, (3,)))

    expr = Reshape(C, (2, 2))
    assert expr.expr == C
    assert expr.shape == (2, 2)
    assert expr.doit() == Array([[1, 2], [3, 4]])


def test_array_expr_as_explicit_with_explicit_component_arrays():
    # Test if .as_explicit() works with explicit-component arrays
    # nested in array expressions:
    from sympy.abc import x, y, z, t
    A = Array([[x, y], [z, t]])
    assert ArrayTensorProduct(A, A).as_explicit() == tensorproduct(A, A)
    assert ArrayDiagonal(A, (0, 1)).as_explicit() == tensordiagonal(A, (0, 1))
    assert ArrayContraction(A, (0, 1)).as_explicit() == tensorcontraction(A, (0, 1))
    assert ArrayAdd(A, A).as_explicit() == A + A
    assert ArrayElementwiseApplyFunc(sin, A).as_explicit() == A.applyfunc(sin)
    assert PermuteDims(A, [1, 0]).as_explicit() == permutedims(A, [1, 0])
    assert Reshape(A, [4]).as_explicit() == A.reshape(4)


def test_array_sum():
    X = MatrixSymbol("X", k, k)
    Y = MatrixSymbol("Y", k, k)

    expr = ArraySum(X, (i, 1, j))
    assert isinstance(expr, Sum)
    assert expr.doit() == j*X

    expr = ArraySum(X, (i, 1, 5))
    assert expr.doit() == 5*X

    expr = ArrayTensorProduct(ArraySum(X, (i, 1, 5)), Y)
    assert expr.doit() == ArrayTensorProduct(5, X, Y)

    expr = ArrayTensorProduct(A, ArraySum(X, (i, 1, j)), B, ArraySum(Y, (i, 1, m)), C)
    assert expr.doit() == ArrayTensorProduct(j*m, A, X, B, Y, C)

    expr = ArrayTensorProduct(A, ArraySum(X*sin(i), (i, 1, j)), B, ArraySum(Y*sin(i), (i, 1, m)), C)
    assert expr.doit().dummy_eq(ArraySum(ArrayTensorProduct(sin(i)*sin(n), A, X, B, Y, C), (i, 1, j), (n, 1, m)))

    expr = ArrayTensorProduct(ArraySum(X**sin(i), (i, 1, j)), Y)
    assert expr.doit().dummy_eq(ArraySum(ArrayTensorProduct(X**sin(i), Y), (i, 1, j)))

    expr = ArrayTensorProduct(ArraySum(X**sin(i), (i, 1, j)), i*Y)
    assert expr.doit().dummy_eq(ArraySum(ArrayTensorProduct(i, X**sin(m), Y), (m, 1, j)))

    expr = ArrayContraction(ArraySum(X, (i, 0, j)), (0, 1))
    assert expr.doit() == ArrayContraction((j + 1)*X, (0, 1))

    T = MatrixSymbol("T", 3, 3)
    expr = ArrayContraction(ArraySum(T, (i, 1, j)), (0, 1))
    assert expr.doit() == ArrayContraction(j*T, (0, 1))

    expr = ArrayContraction(ArraySum(T*sin(i), (i, 1, j)), (0, 1))
    assert expr.doit() == ArraySum(ArrayContraction(T*sin(i), (0, 1)), (i, 1, j))


def test_array_diagonal_push_indices_up_nonstatic():
    # _push_indices_up_nonstatic must agree with the static _push_indices_up.
    # The diagonal groups stored in ``_positions`` are sympy ``Tuple``s, which
    # are not Python ``tuple``s, so the isinstance check must accept both --
    # otherwise indices landing in a diagonal group came back as ``None``.
    from sympy.tensor.array.expressions.array_expressions import ArrayDiagonal
    d = symbols("d")
    M = ArraySymbol("M", (d, d, d))
    diag = ArrayDiagonal(M, (0, 2))
    indices = [0, 1]
    assert diag._push_indices_up_nonstatic(indices) == \
        ArrayDiagonal._push_indices_up([(0, 2)], indices, 3)
    assert diag._push_indices_up_nonstatic([0, 1]) == (1, 0)


def test_apply_recursively_over_nested_lists_preserves_tuple():
    # A nested sympy ``Tuple`` must stay a ``Tuple`` (the branch handling it was
    # unreachable, so it used to be rebuilt as a plain ``tuple``).
    from sympy import Tuple
    from sympy.tensor.array.expressions.utils import \
        _apply_recursively_over_nested_lists as apply_nested
    ident = lambda x: x
    assert isinstance(apply_nested(ident, Tuple(1, Tuple(2, 3))), Tuple)
    # plain lists/tuples are still returned as tuples
    assert isinstance(apply_nested(ident, [1, 2]), tuple)
    assert isinstance(apply_nested(ident, (1, 2)), tuple)


def test_arrayexpr_contraction_free_indices():
    # ArrayContraction.free_indices used to raise AttributeError because
    # ``_free_indices`` was never assigned in ``__new__``:
    cg = _array_contraction(_array_tensor_product(M, N), (1, 2))
    assert cg.free_indices == [0, 3]
    assert cg.free_indices_to_position == {0: 0, 3: 3}


def test_arrayexpr_contraction_of_array_sum_with_multiple_limits():
    # The limits of the ArraySum were not unpacked when the contraction was
    # moved inside the summation (raising a ValueError for >= 2 limits):
    X = MatrixSymbol("X", 3, 3)
    s = ArraySum(i*j*X, (i, 0, 2), (j, 1, 4))
    expr = _array_contraction(s, (0, 1))
    assert isinstance(expr, ArraySum)
    assert expr.limits == s.limits


def test_arrayexpr_flatten_contraction_of_diagonal():
    # Both ``_push_indices_down/up`` calls missed the mandatory ``ndim``
    # argument, so this method always raised a TypeError:
    A3 = ArraySymbol("A", (2, 2, 2))
    B2 = ArraySymbol("B", (2, 2))
    d = ArrayDiagonal(_array_tensor_product(A3, B2), (0, 3))
    cg = ArrayContraction(d, (0, 1))
    flattened = cg.flatten_contraction_of_diagonal()
    assert flattened.as_explicit() == cg.as_explicit()
    # Contraction group touching the diagonalized output axis:
    cg2 = ArrayContraction(d, (0, 3))
    flattened2 = cg2.flatten_contraction_of_diagonal()
    assert flattened2.as_explicit() == cg2.as_explicit()


def test_arrayexpr_split_multiple_contractions_boundary_vectors():
    # Vectors at the boundary of the multiplication line must not be
    # diagonalized, otherwise the second axis of the resulting diagonal
    # matrix is left dangling as a free index of the wrong dimension:
    A = MatrixSymbol("A", 2, 2)
    bv = MatrixSymbol("b", 2, 1)
    cv = MatrixSymbol("c", 2, 1)

    # one non-vector, chain ends with a vector:
    cg = ArrayContraction(ArrayTensorProduct(A, bv, cv), (1, 2, 4))
    split = cg.split_multiple_contractions()
    assert split.shape == cg.shape == (2, 1, 1)
    assert split.as_explicit() == cg.as_explicit()

    # one non-vector in the middle of the chain:
    c3 = MatrixSymbol("c", 3, 1)
    s3 = MatrixSymbol("s", 1, 3)
    D3 = MatrixSymbol("D", 3, 2)
    cg = ArrayContraction(ArrayTensorProduct(c3, s3, D3), (0, 3, 4))
    split = cg.split_multiple_contractions()
    assert split.shape == cg.shape == (1, 1, 2)
    assert split.as_explicit() == cg.as_explicit()

    # zero non-vectors:
    r2 = MatrixSymbol("r", 1, 2)
    cg = ArrayContraction(ArrayTensorProduct(bv, bv, r2), (0, 2, 5))
    split = cg.split_multiple_contractions()
    assert split.shape == cg.shape == (1, 1, 1)
    assert split.as_explicit() == cg.as_explicit()

    # the classic case A_ij b_j C_jk must still be split:
    B = MatrixSymbol("B", 2, 2)
    cg = ArrayContraction(ArrayTensorProduct(A, bv, B), (1, 2, 4))
    split = cg.split_multiple_contractions()
    assert split == _array_contraction(_array_tensor_product(A, DiagMatrix(bv), OneArray(1), B), (1, 2), (3, 5))
    assert split.as_explicit() == cg.as_explicit()


def test_arrayexpr_split_multiple_contractions_repeated_argument():
    # An argument appearing with both its axes in the same contraction group
    # used to be classified as a vector twice, raising a ValueError:
    av = MatrixSymbol("a", 2, 1)
    x11 = MatrixSymbol("x", 1, 1)
    cg = ArrayContraction(ArrayTensorProduct(av, x11), (1, 2, 3))
    split = cg.split_multiple_contractions()
    # the contraction group is not split (only args are re-sorted):
    assert split == _array_contraction(_array_tensor_product(x11, av), (0, 1, 3))
    assert split.shape == cg.shape
    assert split.as_explicit() == cg.as_explicit()


def test_arrayexpr_contraction_single_index_size_one_axis():
    # A single-index contraction group sums over (i.e. removes) the axis;
    # ``doit`` used to just drop the group, silently changing the shape:
    Aa = ArraySymbol("A", (3, 1))
    e = ArrayContraction(Aa, (1,))
    assert e.shape == (3,)
    d = e.doit()
    assert d == Reshape(Aa, (3,))
    assert d.shape == (3,)
    assert d.as_explicit() == e.as_explicit()
    # nested inside a larger expression:
    B2 = ArraySymbol("B", (2, 2))
    big = ArrayTensorProduct(ArrayContraction(Aa, (1,)), B2)
    bigd = big.doit()
    assert bigd.shape == (3, 2, 2)
    assert bigd.as_explicit() == big.as_explicit()
    # a single-index contraction on an axis of size > 1 sums over the axis:
    Dd = ArraySymbol("D", (3, 2))
    e2 = ArrayContraction(Dd, (1,))
    assert e2.doit().shape == (3,)
    assert e2.doit().as_explicit() == ImmutableDenseNDimArray(
        [Dd[i0, 0] + Dd[i0, 1] for i0 in range(3)])


def test_arrayexpr_diagonal_trivial_diags_doit_as_explicit():
    # ``doit`` used to fail re-validation because ``allow_trivial_diags`` was
    # not re-passed; ``as_explicit`` used to forward length-1 groups to
    # ``tensordiagonal`` which rejects them:
    X = ArraySymbol("X", (2, 3, 2))
    dd = ArrayDiagonal(X, (1,), (0, 2), allow_trivial_diags=True)
    assert dd.shape == (3, 2)
    ground_truth = ImmutableDenseNDimArray(
        [[X[i0, i1, i0] for i0 in range(2)] for i1 in range(3)])
    assert dd.as_explicit() == ground_truth
    ddd = dd.doit()
    assert ddd.shape == (3, 2)
    assert ddd.as_explicit() == ground_truth


def test_arrayexpr_rank_zero_array_symbol_as_explicit():
    S0 = ArraySymbol("S", ())
    expl = S0.as_explicit()
    assert expl == ImmutableDenseNDimArray([S0[()]], ())
    assert expl.shape == ()


def test_arrayexpr_array_add_as_explicit_mixed_types():
    # Matrix and NDimArray explicit terms could not be added together:
    M2 = MatrixSymbol("M", 2, 2)
    N2 = MatrixSymbol("N", 2, 2)
    expr = ArrayAdd(M2, PermuteDims(N2, [1, 0]))
    expl = expr.as_explicit()
    assert expl == ImmutableDenseNDimArray(M2.as_explicit() + N2.as_explicit().T)
    # matrix-only additions keep returning a matrix:
    assert ArrayAdd(M2, N2).as_explicit() == M2.as_explicit() + N2.as_explicit()


def test_array_sum_doit_and_as_explicit():
    # ``doit`` used to collapse to a scalar ``Add`` of array expressions
    # (thus losing the shape) and ``as_explicit`` did not exist:
    X = MatrixSymbol("X", 2, 2)
    s = ArraySum(ArrayTensorProduct(i, X), (i, 1, 3))
    ground_truth = ImmutableDenseNDimArray(6*X.as_explicit())
    d = s.doit()
    assert d.shape == (2, 2)
    assert ImmutableDenseNDimArray(d.as_explicit()) == ground_truth
    assert ImmutableDenseNDimArray(s.as_explicit()) == ground_truth
    # multiple limits:
    s2 = ArraySum(ArrayTensorProduct(i*j, X), (i, 0, 2), (j, 1, 2))
    ground_truth2 = ImmutableDenseNDimArray(9*X.as_explicit())
    assert ImmutableDenseNDimArray(s2.doit().as_explicit()) == ground_truth2
    assert ImmutableDenseNDimArray(s2.as_explicit()) == ground_truth2
    # symbolic limits are left unevaluated as an ArraySum:
    s3 = ArraySum(ArrayTensorProduct(i, X), (i, 1, n))
    assert isinstance(s3.doit(), ArraySum)
    raises(ValueError, lambda: s3.as_explicit())


def test_array_elementwise_apply_func_rank_zero_as_explicit():
    # applyfunc does not exist on the scalar that a rank-0 operand
    # explicitizes to:
    from sympy import Lambda
    d = symbols("d")
    X = MatrixSymbol("X", 2, 2)
    tr = _array_contraction(X, (0, 1))
    assert tr.shape == ()
    expr = ArrayElementwiseApplyFunc(Lambda(d, 1/d), tr)
    assert expr.as_explicit() == 1/(X[0, 0] + X[1, 1])


def test_get_contraction_links_rejects_multi_slot_groups():
    # Contraction groups with more than two axes cannot be represented as
    # pairwise links: _get_contraction_links used to silently drop them,
    # misrepresenting the contraction structure of the expression:
    X = MatrixSymbol("X", k, k)
    Y = MatrixSymbol("Y", k, k)
    Z = MatrixSymbol("Z", k, k)
    cg = _array_contraction(_array_tensor_product(X, Y, Z), (1, 2), (3, 4))
    # Pairwise groups are still supported:
    dlinks = cg._get_contraction_links()
    assert dlinks == {0: {0: (1, 1), 1: (2, 0)}, 1: {1: (0, 0)}, 2: {0: (0, 1)}}
    cg = _array_contraction(_array_tensor_product(X, Y, Z), (0, 2, 4))
    raises(ValueError, lambda: cg._get_contraction_links())


def test_edit_array_contraction_merge_scalars_rank_zero_applyfunc():
    # merge_scalars must not put a rank-0 ArrayElementwiseApplyFunc (a
    # noncommutative object) into a Mul with matrix elements; it is a plain
    # scalar and has to be converted (e.g. the X-derivative of 1/Trace(X)
    # used to crash with "noncommutative scalars in MatMul"):
    from sympy import Lambda, Trace
    d = symbols("d")
    X = MatrixSymbol("X", k, k)
    aeaf = ArrayElementwiseApplyFunc(Lambda(d, 1/d), _array_contraction(X, (0, 1)))
    assert get_shape(aeaf) == ()
    cg = _array_contraction(_array_tensor_product(aeaf, X, X), (1, 2))
    editor = _EditArrayContraction(cg)
    ret = editor.to_array_contraction()
    assert ret == _array_contraction(_array_tensor_product(1/Trace(X)*X, X), (1, 2))


def test_get_ndim_matrix_element():
    A = MatrixSymbol("A", k, k)
    # a matrix element is a scalar, consistently with get_shape:
    assert get_shape(A[0, 1]) == ()
    assert get_ndim(A[0, 1]) == 0
    # so it can be a scalar factor of a tensor product containing a
    # contraction (this used to raise an IndexError):
    expr = _array_tensor_product(A[0, 1], _array_contraction(A, (0, 1)))
    assert expr == _array_contraction(_array_tensor_product(A[0, 1], A), (0, 1))
    assert get_shape(expr) == ()


def test_array_expressions_base_class():
    A3 = ArraySymbol("A3", (3, 3))
    B3 = ArraySymbol("B3", (3, 3))
    for expr in [A3, ZeroArray(3, 3), OneArray(3, 3)]:
        assert isinstance(expr, _ArrayExpr)
        assert expr.doit() == expr

    exprs = [
        ArrayTensorProduct(A3, B3),
        ArrayAdd(A3, B3),
        PermuteDims(A3, [1, 0]),
        ArrayDiagonal(A3, (0, 1)),
        ArrayContraction(ArrayTensorProduct(A3, B3), (1, 2)),
        ArrayElementwiseApplyFunc(sin, A3),
        Reshape(A3, (9,)),
    ]
    for expr in exprs:
        assert isinstance(expr, _ArrayExpr)
        assert expr.doit() == expr
        indices = (0,)*len(expr.shape)
        assert expr[indices] == ArrayElement(expr, indices)

    expr = ArrayAdd(A3, B3)
    assert expr[i, j] == ArrayElement(expr, (i, j))
    raises(IndexError, lambda: expr[i])


def test_array_contraction_and_diagonal_bounds_validation():
    A = Array(range(4), (2, 2))
    raises(ValueError, lambda: ArrayDiagonal(A, (-1, 0)))
    raises(ValueError, lambda: ArrayDiagonal(A, (0, 2)))
    raises(ValueError, lambda: ArrayContraction(A, (-1, 0)))
    raises(ValueError, lambda: ArrayContraction(A, (0, 2)))
