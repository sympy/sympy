"""Implementation of the Kronecker product"""
from __future__ import annotations
from math import prod

from sympy.core import Mul, S, sympify
from sympy.core.traversal import preorder_traversal
from sympy.functions import adjoint
from sympy.matrices.exceptions import ShapeError
from sympy.matrices.expressions.matexpr import MatrixExpr
from sympy.matrices.expressions.transpose import transpose
from sympy.matrices.expressions.special import Identity
from sympy.matrices.matrixbase import MatrixBase
from sympy.strategies import (
    canon, condition, distribute, do_one, exhaust, flatten, typed, unpack)
from sympy.strategies.traverse import bottom_up
from sympy.utilities import sift

from .matadd import MatAdd
from .matmul import MatMul
from .matpow import MatPow


def kronecker_product(*matrices):
    """
    The Kronecker product of two or more arguments.

    This computes the explicit Kronecker product for subclasses of
    ``MatrixBase`` i.e. explicit matrices. Otherwise, a symbolic
    ``KroneckerProduct`` object is returned.


    Examples
    ========

    For ``MatrixSymbol`` arguments a ``KroneckerProduct`` object is returned.
    Elements of this matrix can be obtained by indexing, or for MatrixSymbols
    with known dimension the explicit matrix can be obtained with
    ``.as_explicit()``

    >>> from sympy import kronecker_product, MatrixSymbol
    >>> A = MatrixSymbol('A', 2, 2)
    >>> B = MatrixSymbol('B', 2, 2)
    >>> kronecker_product(A)
    A
    >>> kronecker_product(A, B)
    KroneckerProduct(A, B)
    >>> kronecker_product(A, B)[0, 1]
    A[0, 0]*B[0, 1]
    >>> kronecker_product(A, B).as_explicit()
    Matrix([
        [A[0, 0]*B[0, 0], A[0, 0]*B[0, 1], A[0, 1]*B[0, 0], A[0, 1]*B[0, 1]],
        [A[0, 0]*B[1, 0], A[0, 0]*B[1, 1], A[0, 1]*B[1, 0], A[0, 1]*B[1, 1]],
        [A[1, 0]*B[0, 0], A[1, 0]*B[0, 1], A[1, 1]*B[0, 0], A[1, 1]*B[0, 1]],
        [A[1, 0]*B[1, 0], A[1, 0]*B[1, 1], A[1, 1]*B[1, 0], A[1, 1]*B[1, 1]]])

    For explicit matrices the Kronecker product is returned as a Matrix

    >>> from sympy import Matrix, kronecker_product
    >>> sigma_x = Matrix([
    ... [0, 1],
    ... [1, 0]])
    ...
    >>> Isigma_y = Matrix([
    ... [0, 1],
    ... [-1, 0]])
    ...
    >>> kronecker_product(sigma_x, Isigma_y)
    Matrix([
    [ 0, 0,  0, 1],
    [ 0, 0, -1, 0],
    [ 0, 1,  0, 0],
    [-1, 0,  0, 0]])

    See Also
    ========
        KroneckerProduct

    """
    if not matrices:
        raise TypeError("Empty Kronecker product is undefined")
    if len(matrices) == 1:
        return matrices[0]
    else:
        return KroneckerProduct(*matrices).doit()


class KroneckerProduct(MatrixExpr):
    """
    The Kronecker product of two or more arguments.

    The Kronecker product is a non-commutative product of matrices.
    Given two matrices of dimension (m, n) and (s, t) it produces a matrix
    of dimension (m s, n t).

    This is a symbolic object that simply stores its argument without
    evaluating it. To actually compute the product, use the function
    ``kronecker_product()`` or call the ``.doit()`` or  ``.as_explicit()``
    methods.

    >>> from sympy import KroneckerProduct, MatrixSymbol
    >>> A = MatrixSymbol('A', 5, 5)
    >>> B = MatrixSymbol('B', 5, 5)
    >>> isinstance(KroneckerProduct(A, B), KroneckerProduct)
    True
    """
    is_KroneckerProduct = True

    def __new__(cls, *args, check=True):
        args = list(map(sympify, args))
        if all(a.is_Identity for a in args):
            ret = Identity(prod(a.rows for a in args))
            if all(isinstance(a, MatrixBase) for a in args):
                return ret.as_explicit()
            else:
                return ret

        if check:
            validate(*args)
        return super().__new__(cls, *args)

    @property
    def is_zero_matrix(self):
        """True if any factor is a zero matrix, None if unknown.

        A Kronecker product is zero if and only if at least one factor
        is zero.  For symbolic ``MatrixSymbol`` arguments whose zero
        status is unknown we return ``None`` (SymPy fuzzy-bool
        convention) instead of ``False``.
        """
        found_unknown = False
        for arg in self.args:
            z = _is_zero_mat(arg)
            if z is True:
                return True
            if z is None:
                found_unknown = True
        if found_unknown:
            return None
        return False

    @property
    def shape(self):
        rows, cols = self.args[0].shape
        for mat in self.args[1:]:
            rows *= mat.rows
            cols *= mat.cols
        return (rows, cols)

    def _entry(self, i, j, **kwargs):
        result = 1
        for mat in reversed(self.args):
            i, m = divmod(i, mat.rows)
            j, n = divmod(j, mat.cols)
            result *= mat[m, n]
        return result

    def _eval_adjoint(self):
        return KroneckerProduct(*list(map(adjoint, self.args))).doit()

    def _eval_conjugate(self):
        return KroneckerProduct(*[a.conjugate() for a in self.args]).doit()

    def _eval_transpose(self):
        return KroneckerProduct(*list(map(transpose, self.args))).doit()

    def _eval_trace(self):
        if not all(a.is_square for a in self.args):
            return None
        from .trace import trace
        return Mul(*[trace(a) for a in self.args])

    def _eval_determinant(self):
        from .determinant import det, Determinant
        if not all(a.is_square for a in self.args):
            return Determinant(self)

        return Mul(*(det(a)**Mul(*(b.rows for j, b in enumerate(self.args) if i != j))
                     for i, a in enumerate(self.args)))

    def _eval_inverse(self):
        try:
            return KroneckerProduct(*[a.inverse() for a in self.args])
        except ShapeError:
            from sympy.matrices.expressions.inverse import Inverse
            return Inverse(self)

    def _eval_power(self, exp):
        if exp == S.Zero:
            if self.is_square:
                return Identity(self.rows)
            return MatPow(self, exp)
        if exp == S.One:
            return self

        if not all(arg.is_square for arg in self.args):
            return super()._eval_power(exp)

        if exp.is_integer:
            return KroneckerProduct(*[arg**exp for arg in self.args])

        return super()._eval_power(exp)

    def structurally_equal(self, other):
        '''Determine whether two matrices have the same Kronecker product structure

        Examples
        ========

        >>> from sympy import KroneckerProduct, MatrixSymbol, symbols
        >>> m, n = symbols(r'm, n', integer=True)
        >>> A = MatrixSymbol('A', m, m)
        >>> B = MatrixSymbol('B', n, n)
        >>> C = MatrixSymbol('C', m, m)
        >>> D = MatrixSymbol('D', n, n)
        >>> KroneckerProduct(A, B).structurally_equal(KroneckerProduct(C, D))
        True
        >>> KroneckerProduct(A, B).structurally_equal(KroneckerProduct(D, C))
        False
        >>> KroneckerProduct(A, B).structurally_equal(C)
        False
        '''
        # Inspired by BlockMatrix
        return (isinstance(other, KroneckerProduct)
                and self.shape == other.shape
                and len(self.args) == len(other.args)
                and all(a.shape == b.shape for (a, b) in zip(self.args, other.args)))

    def has_matching_shape(self, other):
        '''Determine whether two matrices have the appropriate structure to bring matrix
        multiplication inside the KroneckerProdut

        Examples
        ========
        >>> from sympy import KroneckerProduct, MatrixSymbol, symbols
        >>> m, n = symbols(r'm, n', integer=True)
        >>> A = MatrixSymbol('A', m, n)
        >>> B = MatrixSymbol('B', n, m)
        >>> KroneckerProduct(A, B).has_matching_shape(KroneckerProduct(B, A))
        True
        >>> KroneckerProduct(A, B).has_matching_shape(KroneckerProduct(A, B))
        False
        >>> KroneckerProduct(A, B).has_matching_shape(A)
        False
        '''
        return (isinstance(other, KroneckerProduct)
                and self.cols == other.rows
                and len(self.args) == len(other.args)
                and all(a.cols == b.rows for (a, b) in zip(self.args, other.args)))

    def _eval_expand_kroneckerproduct(self, **hints):
        return flatten(canon(typed({KroneckerProduct: distribute(KroneckerProduct, MatAdd)}))(self))

    def _kronecker_add(self, other):
        # The sum of two Kronecker products can be written as a single
        # Kronecker product only if the arguments coincide in all factors
        # except at most one: A x B + C x B = (A + C) x B.  Merging more
        # than one factor at a time is invalid, as the product distributes
        # over every factor: (A + C) x (B + D) is the sum of FOUR
        # Kronecker products.
        if self.structurally_equal(other):
            diff = [i for i, (a, b) in enumerate(zip(self.args, other.args))
                    if a != b]
            if len(diff) == 0:
                return 2*self
            if len(diff) == 1:
                i = diff[0]
                newargs = list(self.args)
                newargs[i] = newargs[i] + other.args[i]
                return self.__class__(*newargs)
        return self + other

    def _kronecker_mul(self, other):
        if self.has_matching_shape(other):
            return self.__class__(*[a*b for (a, b) in zip(self.args, other.args)])
        else:
            return self * other

    def doit(self, **hints):
        deep = hints.get('deep', True)
        if deep:
            args = [arg.doit(**hints) for arg in self.args]
        else:
            args = self.args
        return canonicalize(KroneckerProduct(*args))


def validate(*args):
    if not all(arg.is_Matrix for arg in args):
        raise TypeError("Mix of Matrix and Scalar symbols")


# rules

def extract_commutative(kron):
    c_part = []
    nc_part = []
    for arg in kron.args:
        c, nc = arg.args_cnc()
        c_part.extend(c)
        if len(nc) == 1:
            nc_part.append(nc[0])
        elif len(nc) > 1:
            nc_part.append(MatMul(*nc))
        else:
            nc_part.append(Mul._from_args(nc))

    c_part = Mul(*c_part)
    if c_part != 1:
        return c_part*KroneckerProduct(*nc_part)
    return kron


def matrix_kronecker_product(*matrices):
    """Compute the Kronecker product of a sequence of SymPy Matrices.

    This is the standard Kronecker product of matrices [1].

    Parameters
    ==========

    matrices : tuple of MatrixBase instances
        The matrices to take the Kronecker product of.

    Returns
    =======

    matrix : MatrixBase
        The Kronecker product matrix.

    Examples
    ========

    >>> from sympy import Matrix
    >>> from sympy.matrices.expressions.kronecker import (
    ... matrix_kronecker_product)

    >>> m1 = Matrix([[1,2],[3,4]])
    >>> m2 = Matrix([[1,0],[0,1]])
    >>> matrix_kronecker_product(m1, m2)
    Matrix([
    [1, 0, 2, 0],
    [0, 1, 0, 2],
    [3, 0, 4, 0],
    [0, 3, 0, 4]])
    >>> matrix_kronecker_product(m2, m1)
    Matrix([
    [1, 2, 0, 0],
    [3, 4, 0, 0],
    [0, 0, 1, 2],
    [0, 0, 3, 4]])

    References
    ==========

    .. [1] https://en.wikipedia.org/wiki/Kronecker_product
    """
    # Make sure we have a sequence of Matrices
    if not all(isinstance(m, MatrixBase) for m in matrices):
        raise TypeError(
            'Sequence of Matrices expected, got: %s' % repr(matrices)
        )

    # Pull out the first element in the product.
    matrix_expansion = matrices[-1]
    # Do the kronecker product working from right to left.
    for mat in reversed(matrices[:-1]):
        rows = mat.rows
        cols = mat.cols
        # Go through each row appending kronecker product to.
        # running matrix_expansion.
        for i in range(rows):
            start = matrix_expansion*mat[i*cols]
            # Go through each column joining each item
            for j in range(cols - 1):
                start = start.row_join(
                    matrix_expansion*mat[i*cols + j + 1]
                )
            # If this is the first element, make it the start of the
            # new row.
            if i == 0:
                next = start
            else:
                next = next.col_join(start)
        matrix_expansion = next

    MatrixClass = max(matrices, key=lambda M: M._class_priority).__class__
    if isinstance(matrix_expansion, MatrixClass):
        return matrix_expansion
    else:
        return MatrixClass(matrix_expansion)


def explicit_kronecker_product(kron):
    # Make sure we have a sequence of Matrices
    if not all(isinstance(m, MatrixBase) for m in kron.args):
        return kron

    return matrix_kronecker_product(*kron.args)


def _has_commutative_entries(matrix):
    return not any(node.is_commutative is False and not node.is_Matrix
                   for node in preorder_traversal(matrix))


def kronecker_product_extract_singleton_matrices(kron: KroneckerProduct):
    # The Kronecker product by a matrix of shape (1, 1) is the multiplication
    # by its entry, which can be moved if it commutes with the other entries.
    singleton_matrices = []
    args = []
    for arg in kron.args:
        if isinstance(arg, MatrixExpr) and arg.shape == (1, 1) and _has_commutative_entries(arg):
            singleton_matrices.append(arg)
        else:
            args.append(arg)
    if len(singleton_matrices) > 1:
        args.append(MatMul(*singleton_matrices).doit())
        return KroneckerProduct(*args)
    else:
        return kron


def _is_zero_mat(m):
    """Return True / False / None following SymPy fuzzy-bool convention."""
    if isinstance(m, MatrixBase):
        return m.is_zero_matrix
    # For MatrixExpr subclasses: is_ZeroMatrix is a class-level flag
    # (True only for ZeroMatrix); otherwise the zero status is unknown.
    if m.is_ZeroMatrix:
        return True
    return None


def extract_zeromatrix(kron):
    """Replace a KroneckerProduct with ZeroMatrix if any factor is zero.

    Placed after ``flatten`` in the rule pipeline so that all args are
    guaranteed to be non-KroneckerProduct leaves.
    """
    if any(_is_zero_mat(arg) is True for arg in kron.args):
        from sympy.matrices.expressions.special import ZeroMatrix
        ret = ZeroMatrix(*kron.shape)
        if all(isinstance(m, MatrixBase) for m in kron.args):
            return ret.as_explicit()
        return ret
    return kron


rules = (unpack,
         explicit_kronecker_product,
         flatten,
         extract_zeromatrix,
         extract_commutative,
         kronecker_product_extract_singleton_matrices)

canonicalize = exhaust(condition(lambda x: isinstance(x, KroneckerProduct),
                                 do_one(*rules)))


def _coeff_kron(expr):
    """Split *expr* into a scalar coefficient and a KroneckerProduct, or
    return None if *expr* is not a scalar multiple of a KroneckerProduct."""
    if isinstance(expr, KroneckerProduct):
        return S.One, expr
    if isinstance(expr, MatMul):
        coeff, matrices = expr.as_coeff_matrices()
        if len(matrices) == 1 and isinstance(matrices[0], KroneckerProduct):
            return coeff, matrices[0]
    return None


def _kronecker_dims_key(expr):
    ck = _coeff_kron(expr)
    if ck is not None:
        return tuple(a.shape for a in ck[1].args)
    else:
        return (0,)


def _kronecker_merge_add(pair1, pair2):
    """Merge two (coefficient, KroneckerProduct) pairs into a single pair
    representing their sum, or return None if they cannot be merged.

    The sum of two Kronecker products is itself a Kronecker product only
    when the factors coincide in all slots except at most one:
    c1*(A x B) + c2*(C x B) = (c1*A + c2*C) x B.
    """
    (c1, k1), (c2, k2) = pair1, pair2
    if not k1.structurally_equal(k2):
        return None
    diff = [i for i, (a, b) in enumerate(zip(k1.args, k2.args)) if a != b]
    if len(diff) == 0:
        return (c1 + c2, k1)
    if len(diff) == 1:
        i = diff[0]
        newargs = list(k1.args)
        newargs[i] = c1*k1.args[i] + c2*k2.args[i]
        return (S.One, k1.__class__(*newargs))
    return None


def kronecker_mat_add(expr):
    args = sift(expr.args, _kronecker_dims_key)
    nonkrons = args.pop((0,), None)
    if not args:
        return expr

    krons = []
    for group in args.values():
        # Greedily merge each addend into the first mergeable partner:
        merged = []
        for pair in map(_coeff_kron, group):
            for i, other in enumerate(merged):
                combined = _kronecker_merge_add(other, pair)
                if combined is not None:
                    merged[i] = combined
                    break
            else:
                merged.append(pair)
        krons.extend([coeff*kron for coeff, kron in merged])

    if not nonkrons:
        return MatAdd(*krons)
    else:
        return MatAdd(*krons, *nonkrons)


def kronecker_mat_mul(expr):
    # modified from block matrix code
    factor, matrices = expr.as_coeff_matrices()

    i = 0
    while i < len(matrices) - 1:
        A, B = matrices[i:i+2]
        if isinstance(A, KroneckerProduct) and isinstance(B, KroneckerProduct) and A.has_matching_shape(B):
            matrices[i] = A._kronecker_mul(B)
            matrices.pop(i+1)
        else:
            i += 1

    return factor*MatMul(*matrices)


def kronecker_mat_pow(expr):
    if isinstance(expr.base, KroneckerProduct) and all(a.is_square for a in expr.base.args):
        return KroneckerProduct(*[MatPow(a, expr.exp) for a in expr.base.args])
    else:
        return expr


def combine_kronecker(expr):
    """Combine KronekeckerProduct with expression.

    If possible write operations on KroneckerProducts of compatible shapes
    as a single KroneckerProduct.

    Examples
    ========

    >>> from sympy.matrices.expressions import combine_kronecker
    >>> from sympy import MatrixSymbol, KroneckerProduct, symbols
    >>> m, n = symbols(r'm, n', integer=True)
    >>> A = MatrixSymbol('A', m, n)
    >>> B = MatrixSymbol('B', n, m)
    >>> combine_kronecker(KroneckerProduct(A, B)*KroneckerProduct(B, A))
    KroneckerProduct(A*B, B*A)

    A sum of Kronecker products can be written as a single Kronecker
    product only when the factors coincide in all slots except at most
    one:

    >>> combine_kronecker(KroneckerProduct(A, B)+KroneckerProduct(B.T, B))
    KroneckerProduct(A + B.T, B)
    >>> combine_kronecker(KroneckerProduct(A, B)+KroneckerProduct(B.T, A.T))
    KroneckerProduct(A, B) + KroneckerProduct(B.T, A.T)
    >>> C = MatrixSymbol('C', n, n)
    >>> D = MatrixSymbol('D', m, m)
    >>> combine_kronecker(KroneckerProduct(C, D)**m)
    KroneckerProduct(C**m, D**m)
    """
    def haskron(expr):
        return isinstance(expr, MatrixExpr) and expr.has(KroneckerProduct)

    rule = exhaust(
        bottom_up(exhaust(condition(haskron, typed(
            {MatAdd: kronecker_mat_add,
             MatMul: kronecker_mat_mul,
             MatPow: kronecker_mat_pow})))))
    result = rule(expr)
    doit = getattr(result, 'doit', None)
    if doit is not None:
        return doit()
    else:
        return result
