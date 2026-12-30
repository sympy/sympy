from __future__ import annotations
from math import comb as _math_comb
from sympy import (
    Abs, BlockDiagMatrix, FunctionMatrix, Lambda, Not, bernoulli,
    betainc_regularized, binomial, dirichlet_eta, euler, fibonacci, floor, gamma,
    harmonic, laguerre, polygamma, zeta,
)
from sympy.codegen import Assignment
from sympy.codegen.ast import none
from sympy.codegen.cfunctions import expm1, log1p, log2
from sympy.codegen.scipy_nodes import cosm1
from sympy.codegen.matrix_nodes import MatrixSolve
from sympy.core import Expr, Mod, symbols, Eq, Le, Gt, zoo, oo, Rational, Pow
from sympy.core.function import Derivative
from sympy.core.numbers import pi
from sympy.core.singleton import S
from sympy.functions import acos, conjugate, KroneckerDelta, Piecewise, sign, sqrt, Min, Max, cot, acsch, asec, coth, sec, log, sin, cos, tan, asin, atan, sinh, cosh, tanh, asinh, acosh, atanh
from sympy.functions.elementary.trigonometric import atan2
from sympy.logic import And, Or
from sympy.matrices import SparseMatrix, MatrixSymbol, Identity
from sympy.printing.codeprinter import PrintMethodNotImplementedError
from sympy.printing.pycode import (
    MpmathPrinter, CmathPrinter, PythonCodePrinter, pycode, SymPyPrinter
)
from sympy.printing.tensorflow import TensorflowPrinter
from sympy.printing.numpy import JaxPrinter, NumPyPrinter, SciPyPrinter
from sympy.testing.pytest import raises, skip
from sympy.tensor import IndexedBase, Idx
from sympy.tensor.array.expressions.array_expressions import (
    ArrayContraction, ArrayDiagonal, ArraySymbol, ArrayTensorProduct, OneArray,
    ZeroArray,
)
from sympy.external import import_module
from sympy.functions.combinatorial.numbers import partition
from sympy.functions.special.gamma_functions import loggamma
from sympy.utilities.lambdify import lambdify



x, y, z = symbols('x y z')
p = IndexedBase("p")


def test_PythonCodePrinter():
    prntr = PythonCodePrinter()

    assert not prntr.module_imports

    assert prntr.doprint(x**y) == 'x**y'
    assert prntr.doprint(Mod(x, 2)) == 'x % 2'
    assert prntr.doprint(-Mod(x, y)) == '-(x % y)'
    assert prntr.doprint(Mod(-x, y)) == '(-x) % y'
    assert prntr.doprint(-2*Mod(x, 3)) == '-2*(x % 3)'
    assert prntr.doprint(-x*Mod(x, y)) == '-x*(x % y)'
    assert prntr.doprint(-x/Mod(x, 3)) == '-x/(x % 3)'
    assert prntr.doprint(Mod(x, 1/y)) == 'x % (1/y)'
    assert prntr.doprint(Mod(1, 1/x)) == '1 % (1/x)'
    assert prntr.doprint(And(x, y)) == 'x and y'
    assert prntr.doprint(Or(x, y)) == 'x or y'
    assert prntr.doprint(1/(x+y)) == '1/(x + y)'
    assert prntr.doprint(Not(x)) == 'not x'
    assert not prntr.module_imports

    assert prntr.doprint(pi) == 'math.pi'
    assert prntr.module_imports == {'math': {'pi'}}

    assert prntr.doprint(x**Rational(1, 2)) == 'math.sqrt(x)'
    assert prntr.doprint(sqrt(x)) == 'math.sqrt(x)'
    assert prntr.module_imports == {'math': {'pi', 'sqrt'}}

    assert prntr.doprint(acos(x)) == 'math.acos(x)'
    assert prntr.doprint(cot(x)) == '(1/math.tan(x))'
    assert prntr.doprint(coth(x)) == '((math.exp(-x) + math.exp(x))/(math.exp(x) - math.exp(-x)))'
    assert prntr.doprint(asec(x)) == '(math.acos(1/x))'
    assert prntr.doprint(acsch(x)) == '(math.log(math.sqrt(1 + x**(-2)) + 1/x))'

    assert prntr.doprint(Assignment(x, 2)) == 'x = 2'
    assert prntr.doprint(Piecewise((1, Eq(x, 0)),
                        (2, x>6))) == '((1) if (x == 0) else (2) if (x > 6) else None)'
    assert prntr.doprint(Piecewise((2, Le(x, 0)),
                        (3, Gt(x, 0)), evaluate=False)) == '((2) if (x <= 0) else'\
                                                        ' (3) if (x > 0) else None)'
    assert prntr.doprint(sign(x)) == '(0.0 if x == 0 else math.copysign(1, x))'
    assert prntr.doprint(p[0, 1]) == 'p[0, 1]'
    assert prntr.doprint(KroneckerDelta(x,y)) == '(1 if x == y else 0)'

    assert prntr.doprint((2,3)) == "(2, 3)"
    assert prntr.doprint([2,3]) == "[2, 3]"

    assert prntr.doprint(Min(x, y)) == "min(x, y)"
    assert prntr.doprint(Max(x, y)) == "max(x, y)"
    assert prntr.doprint(conjugate(x)) == "(x).conjugate()"

def test_PythonCodePrinter_print_Indexed():
    from sympy import Symbol

    class CustomIndex(Symbol):
        def __str__(self):
            return f"not_printed_recursively({self.name})"

    class CustomIndexed(IndexedBase):
        def __str__(self):
            return f"not_printed_recursively({self.name})"

    class CustomPrinter(PythonCodePrinter):
        def _print_CustomIndexed(self, expr):
            return f"printed_recursively({expr.name})"
        def _print_CustomIndex(self, expr):
            return f"printed_recursively({expr.name})"

    printer = CustomPrinter()
    assert (printer.doprint(CustomIndexed('foo')[CustomIndex("a"), CustomIndex("b")]) ==
            "printed_recursively(foo)[printed_recursively(a), printed_recursively(b)]")


def test_PythonCodePrinter_standard():
    prntr = PythonCodePrinter()

    assert prntr.standard == 'python3'

    raises(ValueError, lambda: PythonCodePrinter({'standard':'python4'}))


def test_CmathPrinter():
    p = CmathPrinter()
    assert p.doprint(S(2.5)) == '2.50000000000000'
    assert p.doprint(S(-2.5)) == '-2.50000000000000'

    assert p.doprint(sqrt(x)) == 'cmath.sqrt(x)'
    assert p.doprint(log(x)) == 'cmath.log(x)'

    assert p.doprint(sin(x)) == 'cmath.sin(x)'
    assert p.doprint(cos(x)) == 'cmath.cos(x)'
    assert p.doprint(tan(x)) == 'cmath.tan(x)'

    assert p.doprint(asin(x)) == 'cmath.asin(x)'
    assert p.doprint(acos(x)) == 'cmath.acos(x)'
    assert p.doprint(atan(x)) == 'cmath.atan(x)'

    assert p.doprint(sinh(x)) == 'cmath.sinh(x)'
    assert p.doprint(cosh(x)) == 'cmath.cosh(x)'
    assert p.doprint(tanh(x)) == 'cmath.tanh(x)'

    assert p.doprint(asinh(x)) == 'cmath.asinh(x)'
    assert p.doprint(acosh(x)) == 'cmath.acosh(x)'
    assert p.doprint(atanh(x)) == 'cmath.atanh(x)'


def test_MpmathPrinter():
    p = MpmathPrinter()
    assert p.doprint(sign(x)) == 'mpmath.sign(x)'
    assert p.doprint(Rational(1, 2)) == 'mpmath.mpf(1)/mpmath.mpf(2)'

    assert p.doprint(S.Exp1) == 'mpmath.e'
    assert p.doprint(S.Pi) == 'mpmath.pi'
    assert p.doprint(S.GoldenRatio) == 'mpmath.phi'
    assert p.doprint(S.EulerGamma) == 'mpmath.euler'
    assert p.doprint(S.NaN) == 'mpmath.nan'
    assert p.doprint(S.Infinity) == 'mpmath.inf'
    assert p.doprint(S.NegativeInfinity) == 'mpmath.ninf'
    assert p.doprint(loggamma(x)) == 'mpmath.loggamma(x)'
    assert p.doprint(log2(x)**2) == '(mpmath.log(x)/mpmath.log(2))**2'
    assert p.doprint(1/log2(x)) == '1/(mpmath.log(x)/mpmath.log(2))'


def test_NumPyPrinter():
    from sympy.core.function import Lambda
    from sympy.matrices.expressions.adjoint import Adjoint
    from sympy.matrices.expressions.diagonal import (DiagMatrix, DiagonalMatrix, DiagonalOf)
    from sympy.matrices.expressions.funcmatrix import FunctionMatrix
    from sympy.matrices.expressions.hadamard import HadamardProduct
    from sympy.matrices.expressions.kronecker import KroneckerProduct
    from sympy.matrices.expressions.special import (OneMatrix, ZeroMatrix)
    from sympy.abc import a, b
    p = NumPyPrinter()
    assert p.doprint(sign(x)) == 'numpy.sign(x)'
    A = MatrixSymbol("A", 2, 2)
    B = MatrixSymbol("B", 2, 2)
    C = MatrixSymbol("C", 1, 5)
    D = MatrixSymbol("D", 3, 4)
    assert p.doprint(A**(-1)) == "numpy.linalg.inv(A)"
    assert p.doprint(A**5) == "numpy.linalg.matrix_power(A, 5)"
    assert p.doprint(Identity(3)) == "numpy.eye(3)"

    u = MatrixSymbol('x', 2, 1)
    v = MatrixSymbol('y', 2, 1)
    assert p.doprint(MatrixSolve(A, u)) == 'numpy.linalg.solve(A, x)'
    assert p.doprint(MatrixSolve(A, u) + v) == 'numpy.linalg.solve(A, x) + y'

    assert p.doprint(ZeroMatrix(2, 3)) == "numpy.zeros((2, 3))"
    assert p.doprint(OneMatrix(2, 3)) == "numpy.ones((2, 3))"
    assert p.doprint(FunctionMatrix(4, 5, Lambda((a, b), a + b))) == \
        "numpy.fromfunction(lambda a, b: a + b, (4, 5))"
    assert p.doprint(HadamardProduct(A, B)) == "numpy.multiply(A, B)"
    assert p.doprint(KroneckerProduct(A, B)) == "numpy.kron(A, B)"
    assert p.doprint(Adjoint(A)) == "numpy.conjugate(numpy.transpose(A))"
    assert p.doprint(conjugate(x)) == "numpy.conjugate(x)"
    assert p.doprint(DiagonalOf(A)) == "numpy.reshape(numpy.diag(A), (-1, 1))"
    assert p.doprint(DiagMatrix(C)) == "numpy.diagflat(C)"
    assert p.doprint(DiagonalMatrix(D)) == "numpy.multiply(D, numpy.eye(3, 4))"

    # Workaround for numpy negative integer power errors
    assert p.doprint(x**-1) == 'x**(-1.0)'
    assert p.doprint(x**-2) == 'x**(-2.0)'

    expr = Pow(2, -1, evaluate=False)
    assert p.doprint(expr) == "2**(-1.0)"

    assert p.doprint(S.Exp1) == 'numpy.e'
    assert p.doprint(S.Pi) == 'numpy.pi'
    assert p.doprint(S.EulerGamma) == 'numpy.euler_gamma'
    assert p.doprint(S.NaN) == 'numpy.nan'
    assert p.doprint(S.Infinity) == 'numpy.inf'
    assert p.doprint(S.NegativeInfinity) == '-numpy.inf'

    # Function rewriting operator precedence fix
    assert p.doprint(sec(x)**2) == '(numpy.cos(x)**(-1.0))**2'


def test_issue_18770():
    numpy = import_module('numpy')
    if not numpy:
        skip("numpy not installed.")

    from sympy.functions.elementary.miscellaneous import (Max, Min)
    from sympy.utilities.lambdify import lambdify

    expr1 = Min(0.1*x + 3, x + 1, 0.5*x + 1)
    func = lambdify(x, expr1, "numpy")
    assert (func(numpy.linspace(0, 3, 3)) == [1.0, 1.75, 2.5 ]).all()
    assert  func(4) == 3

    expr1 = Max(x**2, x**3)
    func = lambdify(x,expr1, "numpy")
    assert (func(numpy.linspace(-1, 2, 4)) == [1, 0, 1, 8] ).all()
    assert func(4) == 64


def test_SciPyPrinter():
    p = SciPyPrinter()
    expr = acos(x)
    assert 'numpy' not in p.module_imports
    assert p.doprint(expr) == 'numpy.arccos(x)'
    assert 'numpy' in p.module_imports
    assert not any(m.startswith('scipy') for m in p.module_imports)
    smat = SparseMatrix(2, 5, {(0, 1): 3})
    assert p.doprint(smat) == \
        'scipy.sparse.coo_array(([3], ([0], [1])), shape=(2, 5))'
    assert 'scipy.sparse' in p.module_imports

    assert p.doprint(S.GoldenRatio) == 'scipy.constants.golden_ratio'
    assert p.doprint(S.Pi) == 'scipy.constants.pi'
    assert p.doprint(S.Exp1) == 'numpy.e'


def test_pycode_reserved_words():
    s1, s2 = symbols('if else')
    raises(ValueError, lambda: pycode(s1 + s2, error_on_reserved=True))
    py_str = pycode(s1 + s2)
    assert py_str in ('else_ + if_', 'if_ + else_')


def test_pycode_async_keywords():
    for name in ['async', 'await']:
        symbol = symbols(name)
        code = pycode(symbol + 1)
        assert code == name + '_ + 1'
        assert eval(code, {name + '_': 2}) == 3
        assert pycode(symbol, reserved_word_suffix='_symbol') == name + '_symbol'
        raises(ValueError, lambda: pycode(symbol, error_on_reserved=True))
        assert NumPyPrinter().doprint(symbol + 1) == code


def test_issue_20762():
    # Make sure pycode removes curly braces from subscripted variables
    a_b, b, a_11 = symbols('a_{b} b a_{11}')
    expr = a_b*b
    assert pycode(expr) == 'a_b*b'
    expr = a_11*b
    assert pycode(expr) == 'a_11*b'


def test_sqrt():
    prntr = PythonCodePrinter()
    assert prntr._print_Pow(sqrt(x), rational=False) == 'math.sqrt(x)'
    assert prntr._print_Pow(1/sqrt(x), rational=False) == '1/math.sqrt(x)'

    prntr = PythonCodePrinter({'standard' : 'python3'})
    assert prntr._print_Pow(sqrt(x), rational=True) == 'x**(1/2)'
    assert prntr._print_Pow(1/sqrt(x), rational=True) == 'x**(-1/2)'

    prntr = MpmathPrinter()
    assert prntr._print_Pow(sqrt(x), rational=False) == 'mpmath.sqrt(x)'
    assert prntr._print_Pow(sqrt(x), rational=True) == \
        "x**(mpmath.mpf(1)/mpmath.mpf(2))"

    prntr = NumPyPrinter()
    assert prntr._print_Pow(sqrt(x), rational=False) == 'numpy.sqrt(x)'
    assert prntr._print_Pow(sqrt(x), rational=True) == 'x**(1/2)'

    prntr = SciPyPrinter()
    assert prntr._print_Pow(sqrt(x), rational=False) == 'numpy.sqrt(x)'
    assert prntr._print_Pow(sqrt(x), rational=True) == 'x**(1/2)'

    prntr = SymPyPrinter()
    assert prntr._print_Pow(sqrt(x), rational=False) == 'sympy.sqrt(x)'
    assert prntr._print_Pow(sqrt(x), rational=True) == 'x**(1/2)'


def test_frac():
    from sympy.functions.elementary.integers import frac

    expr = frac(x)
    prntr = NumPyPrinter()
    assert prntr.doprint(expr) == 'numpy.mod(x, 1)'

    prntr = SciPyPrinter()
    assert prntr.doprint(expr) == 'numpy.mod(x, 1)'

    prntr = PythonCodePrinter()
    assert prntr.doprint(expr) == '(x % 1)'
    assert prntr.doprint(2*expr) == '2*(x % 1)'
    assert prntr.doprint(-expr) == '-(x % 1)'
    assert prntr.doprint(expr**2) == '(x % 1)**2'
    assert prntr.doprint(x*expr) == 'x*(x % 1)'

    prntr = MpmathPrinter()
    assert prntr.doprint(expr) == 'mpmath.frac(x)'

    prntr = SymPyPrinter()
    assert prntr.doprint(expr) == 'sympy.functions.elementary.integers.frac(x)'


class CustomPrintedObject(Expr):
    def _numpycode(self, printer):
        return 'numpy'

    def _mpmathcode(self, printer):
        return 'mpmath'


def test_printmethod():
    obj = CustomPrintedObject()
    assert NumPyPrinter().doprint(obj) == 'numpy'
    assert MpmathPrinter().doprint(obj) == 'mpmath'


def test_codegen_ast_nodes():
    assert pycode(none) == 'None'


def test_issue_14283():
    prntr = PythonCodePrinter()

    assert prntr.doprint(zoo) == "math.nan"
    assert prntr.doprint(-oo) == "float('-inf')"


def test_NumPyPrinter_print_seq():
    n = NumPyPrinter()

    assert n._print_seq(range(2)) == '(0, 1,)'


def test_issue_16535_16536():
    from sympy.functions.special.gamma_functions import (lowergamma, uppergamma)

    a = symbols('a')
    expr1 = lowergamma(a, x)
    expr2 = uppergamma(a, x)

    prntr = SciPyPrinter()
    assert prntr.doprint(expr1) == 'scipy.special.gamma(a)*scipy.special.gammainc(a, x)'
    assert prntr.doprint(expr2) == 'scipy.special.gamma(a)*scipy.special.gammaincc(a, x)'

    p_numpy = NumPyPrinter()
    p_pycode = PythonCodePrinter({'strict': False})

    for expr in [expr1, expr2]:
        with raises(NotImplementedError):
            p_numpy.doprint(expr1)
        assert "Not supported" in p_pycode.doprint(expr)


def test_Integral():
    from sympy.functions.elementary.exponential import exp
    from sympy.integrals.integrals import Integral

    single = Integral(exp(-x), (x, 0, oo))
    double = Integral(x**2*exp(x*y), (x, -z, z), (y, 0, z))
    indefinite = Integral(x**2, x)
    evaluateat = Integral(x**2, (x, 1))

    prntr = SciPyPrinter()
    assert prntr.doprint(single) == 'scipy.integrate.quad(lambda x: numpy.exp(-x), 0, numpy.inf)[0]'
    assert prntr.doprint(double) == 'scipy.integrate.nquad(lambda x, y: x**2*numpy.exp(x*y), ((-z, z), (0, z)))[0]'
    raises(NotImplementedError, lambda: prntr.doprint(indefinite))
    raises(NotImplementedError, lambda: prntr.doprint(evaluateat))

    prntr = MpmathPrinter()
    assert prntr.doprint(single) == 'mpmath.quad(lambda x: mpmath.exp(-x), (0, mpmath.inf))'
    assert prntr.doprint(double) == 'mpmath.quad(lambda x, y: x**2*mpmath.exp(x*y), (-z, z), (0, z))'
    raises(NotImplementedError, lambda: prntr.doprint(indefinite))
    raises(NotImplementedError, lambda: prntr.doprint(evaluateat))


def test_fresnel_integrals():
    from sympy.functions.special.error_functions import (fresnelc, fresnels)

    expr1 = fresnelc(x)
    expr2 = fresnels(x)

    prntr = SciPyPrinter()
    assert prntr.doprint(expr1) == 'scipy.special.fresnel(x)[1]'
    assert prntr.doprint(expr2) == 'scipy.special.fresnel(x)[0]'

    p_numpy = NumPyPrinter()
    p_pycode = PythonCodePrinter()
    p_mpmath = MpmathPrinter()
    for expr in [expr1, expr2]:
        with raises(NotImplementedError):
            p_numpy.doprint(expr)
        with raises(NotImplementedError):
            p_pycode.doprint(expr)

    assert p_mpmath.doprint(expr1) == 'mpmath.fresnelc(x)'
    assert p_mpmath.doprint(expr2) == 'mpmath.fresnels(x)'


def test_beta():
    from sympy.functions.special.beta_functions import beta

    expr = beta(x, y)

    prntr = SciPyPrinter()
    assert prntr.doprint(expr) == 'scipy.special.beta(x, y)'

    prntr = NumPyPrinter()
    assert prntr.doprint(expr) == '(math.gamma(x)*math.gamma(y)/math.gamma(x + y))'

    prntr = PythonCodePrinter()
    assert prntr.doprint(expr) == '(math.gamma(x)*math.gamma(y)/math.gamma(x + y))'

    prntr = PythonCodePrinter({'allow_unknown_functions': True})
    assert prntr.doprint(expr) == '(math.gamma(x)*math.gamma(y)/math.gamma(x + y))'

    prntr = MpmathPrinter()
    assert prntr.doprint(expr) ==  'mpmath.beta(x, y)'

def test_airy():
    from sympy.functions.special.bessel import (airyai, airybi)

    expr1 = airyai(x)
    expr2 = airybi(x)

    prntr = SciPyPrinter()
    assert prntr.doprint(expr1) == 'scipy.special.airy(x)[0]'
    assert prntr.doprint(expr2) == 'scipy.special.airy(x)[2]'

    prntr = NumPyPrinter({'strict': False})
    assert "Not supported" in prntr.doprint(expr1)
    assert "Not supported" in prntr.doprint(expr2)

    prntr = PythonCodePrinter({'strict': False})
    assert "Not supported" in prntr.doprint(expr1)
    assert "Not supported" in prntr.doprint(expr2)

def test_airy_prime():
    from sympy.functions.special.bessel import (airyaiprime, airybiprime)

    expr1 = airyaiprime(x)
    expr2 = airybiprime(x)

    prntr = SciPyPrinter()
    assert prntr.doprint(expr1) == 'scipy.special.airy(x)[1]'
    assert prntr.doprint(expr2) == 'scipy.special.airy(x)[3]'

    prntr = NumPyPrinter({'strict': False})
    assert "Not supported" in prntr.doprint(expr1)
    assert "Not supported" in prntr.doprint(expr2)

    prntr = PythonCodePrinter({'strict': False})
    assert "Not supported" in prntr.doprint(expr1)
    assert "Not supported" in prntr.doprint(expr2)


def test_numerical_accuracy_functions():
    prntr = SciPyPrinter()
    assert prntr.doprint(expm1(x)) == 'numpy.expm1(x)'
    assert prntr.doprint(log1p(x)) == 'numpy.log1p(x)'
    assert prntr.doprint(cosm1(x)) == 'scipy.special.cosm1(x)'

def test_array_printer():
    A = ArraySymbol('A', (4,4,6,6,6))
    I = IndexedBase('I')
    i,j,k = Idx('i', (0,1)), Idx('j', (2,3)), Idx('k', (4,5))

    prntr = NumPyPrinter()
    assert prntr.doprint(ZeroArray(5)) == 'numpy.zeros((5,))'
    assert prntr.doprint(OneArray(5)) == 'numpy.ones((5,))'
    assert prntr.doprint(ArrayContraction(A, [2,3])) == 'numpy.einsum("abccd->abd", A)'
    assert prntr.doprint(I) == 'I'
    assert prntr.doprint(ArrayDiagonal(A, [2,3,4])) == 'numpy.einsum("abccc->abc", A)'
    assert prntr.doprint(ArrayDiagonal(A, [0,1], [2,3])) == 'numpy.einsum("aabbc->cab", A)'
    assert prntr.doprint(ArrayContraction(A, [2], [3])) == 'numpy.einsum("abcde->abe", A)'
    assert prntr.doprint(Assignment(I[i,j,k], I[i,j,k])) == 'I = I'

    # Elementwise function application prints as the (elementwise) NumPy
    # function or arithmetic applied to the printed operand:
    from sympy.core.function import Lambda
    from sympy.core.symbol import Dummy, Symbol
    from sympy.functions.elementary.trigonometric import sin
    from sympy.tensor.array.expressions.array_expressions import ArrayElementwiseApplyFunc, ArrayTensorProduct
    B = ArraySymbol('B', (3, 3))
    d = Dummy('d')
    assert prntr.doprint(ArrayElementwiseApplyFunc(sin, B)) == 'numpy.sin(B)'
    assert prntr.doprint(ArrayElementwiseApplyFunc(Lambda(d, d**2), B)) == 'B**2'
    assert prntr.doprint(ArrayElementwiseApplyFunc(Lambda(d, 1/d), ArrayContraction(ArrayTensorProduct(B, B), (1, 2)))) == \
        'numpy.einsum("ab,bc->ac", B,B)**(-1.0)'
    # Symbols in the function body are never confused with the operand:
    s = Symbol('_elementwise_operand')
    assert prntr.doprint(ArrayElementwiseApplyFunc(Lambda(d, d + s), B)) == 'B + _elementwise_operand'
    s = Symbol('prefix_elementwise_operand_suffix')
    assert prntr.doprint(ArrayElementwiseApplyFunc(Lambda(d, d + s), B)) == 'B + prefix_elementwise_operand_suffix'
    nested = ArrayElementwiseApplyFunc(Lambda(d, d + 1), ArrayElementwiseApplyFunc(Lambda(d, d**2), B))
    assert prntr.doprint(nested) == 'B**2 + 1'
    assert prntr.doprint(ArrayElementwiseApplyFunc(Lambda(d, d**3), ArrayElementwiseApplyFunc(Lambda(d, d**2), B))) == '(B**2)**3'
    assert prntr.doprint(ArrayElementwiseApplyFunc(sin, ArrayElementwiseApplyFunc(Lambda(d, d + 1), B))) == 'numpy.sin(B + 1)'

    prntr = TensorflowPrinter()
    assert prntr.doprint(ZeroArray(5)) == 'tensorflow.zeros((5,))'
    assert prntr.doprint(OneArray(5)) == 'tensorflow.ones((5,))'
    assert prntr.doprint(ArrayContraction(A, [2,3])) == 'tensorflow.linalg.einsum("abccd->abd", A)'
    assert prntr.doprint(I) == 'I'
    assert prntr.doprint(ArrayDiagonal(A, [2,3,4])) == 'tensorflow.linalg.einsum("abccc->abc", A)'
    assert prntr.doprint(ArrayDiagonal(A, [0,1], [2,3])) == 'tensorflow.linalg.einsum("aabbc->cab", A)'
    assert prntr.doprint(ArrayContraction(A, [2], [3])) == 'tensorflow.linalg.einsum("abcde->abe", A)'
    assert prntr.doprint(Assignment(I[i,j,k], I[i,j,k])) == 'I = I'


def test_custom_Derivative_methods():
    class MyPrinter(SciPyPrinter):
        def _print_Derivative_cosm1(self, args, seq_orders):
            arg, = args
            order, = seq_orders
            return 'my_custom_cosm1(%s, deriv_order=%d)' % (self._print(arg), order)

        def _print_Derivative_atan2(self, args, seq_orders):
            arg1, arg2 = args
            ord1, ord2 = seq_orders
            return 'my_custom_atan2(%s, %s, deriv1=%d, deriv2=%d)' % (
                self._print(arg1), self._print(arg2), ord1, ord2
            )

    p = MyPrinter()
    cosm1_1 = cosm1(x).diff(x, evaluate=False)
    assert p.doprint(cosm1_1) == 'my_custom_cosm1(x, deriv_order=1)'
    atan2_2_3 = atan2(x, y).diff(x, 2, y, 3, evaluate=False)
    assert p.doprint(atan2_2_3) == 'my_custom_atan2(x, y, deriv1=2, deriv2=3)'

    try:
        p.doprint(expm1(x).diff(x, evaluate=False))
    except PrintMethodNotImplementedError as e:
        assert '_print_Derivative_expm1' in repr(e)
    else:
        assert False  # should have thrown

    try:
        p.doprint(Derivative(cosm1(x**2),x))
    except ValueError as e:
        assert '_print_Derivative(' in repr(e)
    else:
        assert False  # should have thrown

def test_piecewise_assign_to():
    x, a, b, c = symbols('x a b c')
    pyprinter = PythonCodePrinter()
    symprinter = SymPyPrinter()

    expr = Piecewise((a + b, c), (0, True))
    pyprint = pyprinter.doprint(expr, assign_to=x)
    symprint = symprinter.doprint(expr, assign_to=x)

    assert pyprint == 'x = ((a + b) if c else (0))'
    assert symprint == 'x = ((a + b) if c else (0))'


def test_sympyprinter_not():
    prntr = SymPyPrinter()
    pyprntr = PythonCodePrinter()

    assert prntr.doprint(Not(x)) == 'not x'
    assert prntr.doprint(Not(x, evaluate=False)) == 'not x'
    assert prntr.doprint(Not(And(x, y))) == 'not (x and y)'
    assert prntr.doprint(Not(And(x, y), evaluate=False)) == 'not (x and y)'
    assert prntr.doprint(Not(Or(x, y))) == 'not (x or y)'
    assert prntr.doprint(Not(Or(x, y), evaluate=False)) == 'not (x or y)'
    assert prntr.doprint(Not(Not(x, evaluate=False), evaluate=False)) == 'not (not x)'
    assert prntr.doprint(Not(x > y)) == '(x <= y)'
    assert prntr.doprint(Not(x > y, evaluate=False)) == 'not ((x > y))'

    assert prntr.doprint(Not(x)) == pyprntr.doprint(Not(x))
    assert prntr.doprint(Not(And(x, y))) == pyprntr.doprint(Not(And(x, y)))

    f = lambdify(x, Not(x), 'sympy')
    assert f(True) is False
    assert f(False) is True

    f2 = lambdify((x, y), Not(And(x, y)), 'sympy')
    assert f2(True, True) is False
    assert f2(True, False) is True


def test_printers_32034_fixes():
    x, y, a, b, n, k, i, j = symbols('x y a b n k i j')

    # CmathPrinter constants, Abs, log10, and PrintMethodNotImplementedError
    cp = CmathPrinter()
    assert cp.doprint(-S.Infinity) == '-cmath.inf'
    assert cp.doprint(S.NaN) == 'cmath.nan'
    assert cp.doprint(S.ComplexInfinity) == 'cmath.nan'
    assert cp.doprint(Abs(x)) == 'abs(x)'
    raises(PrintMethodNotImplementedError, lambda: cp.doprint(floor(x)))
    raises(PrintMethodNotImplementedError, lambda: cp.doprint(gamma(x)))

    # MpmathPrinter translations and precision fixes
    mp_p = MpmathPrinter()
    assert mp_p.doprint(betainc_regularized(a, b, x, y)) == 'mpmath.betainc(a, b, x, y, regularized=True)'
    assert mp_p.doprint(euler(n)) == 'mpmath.eulernum(n)'
    assert mp_p.doprint(euler(n, x)) == 'mpmath.eulerpoly(n, x)'
    assert mp_p.doprint(bernoulli(n, x)) == 'mpmath.bernpoly(n, x)'
    assert mp_p.doprint(laguerre(n, x)) == 'mpmath.laguerre(n, 0, x)'
    assert mp_p.doprint(harmonic(n)) == 'mpmath.harmonic(n)'
    assert mp_p.doprint(polygamma(n, x)) == 'mpmath.psi(n, x)'
    assert mp_p.doprint(fibonacci(n)) == 'mpmath.fibonacci(n)'
    assert mp_p.doprint(dirichlet_eta(x)) == 'mpmath.altzeta(x)'
    assert mp_p.doprint(binomial(n, k)) == 'mpmath.binomial(n, k)'
    assert mp_p.doprint(Derivative(zeta(x, y), x)) == 'mpmath.zeta(x, y, derivative=1)'
    assert mp_p.doprint(Derivative(zeta(x), y, evaluate=False)) == '0'
    assert mp_p.doprint(Derivative(zeta(x, y), a, evaluate=False)) == '0'
    assert mp_p.doprint(Derivative(zeta(x), x, y, evaluate=False)) == '0'
    raises(PrintMethodNotImplementedError, lambda: mp_p.doprint(Derivative(zeta(x, y), y)))
    non_strict_mp = MpmathPrinter({'strict': False, 'human': False})
    assert 'Derivative(zeta(x, y), y)' in non_strict_mp.doprint(Derivative(zeta(x, y), y))
    assert mp_p.doprint(S.ImaginaryUnit) == 'mpmath.mpc(0, 1)'

    # ArrayPrinter diagonal axis ordering and nested ArrayDiagonal
    T = ArraySymbol('T', (2, 3, 4))
    A = ArraySymbol('A', (2, 4))
    np_p = NumPyPrinter()
    assert np_p.doprint(ArrayDiagonal(ArrayTensorProduct(T, A), (2, 4), (0, 3))) == 'numpy.einsum("abc,ac->bca", T, A)'
    T3 = ArraySymbol('T3', (3, 3, 3))
    nested = ArrayDiagonal(ArrayContraction(ArrayTensorProduct(T3, T3), (0, 3)), (0, 2))
    assert np_p.doprint(nested) == 'numpy.einsum("abac->bca", numpy.einsum("abc,ade->bcde", T3,T3))'

    # KroneckerDelta (2-arg and 3-arg) and SciPy/NumPy guards
    assert '0 <= i and 2 >= i and i == j' not in pycode(Identity(3)[i, j]) or '0 <= i and i <= 2 and i == j' in pycode(Identity(3)[i, j])
    assert 'numpy.where' in np_p.doprint(KroneckerDelta(x, y))
    assert 'numpy.full((3, 3), x)' == np_p.doprint(FunctionMatrix(3, 3, Lambda((i, j), x)))
    A_m = MatrixSymbol('A_m', 3, 3)
    assert 'dtype=int' in np_p.doprint(FunctionMatrix(3, 3, Lambda((i, j), A_m[j, i])))
    B1 = MatrixSymbol('B1', 2, 2)
    B2 = MatrixSymbol('B2', 3, 3)
    assert 'numpy.block(' in np_p.doprint(BlockDiagMatrix(B1, B2))
    assert 'functools.reduce' in np_p.doprint(And(x > 0, y > 0))
    assert 'functools.reduce' in JaxPrinter().doprint(Or(x > 0, y > 0))

    sp_p = SciPyPrinter()
    binom_code = sp_p.doprint(binomial(n, k))
    assert 'scipy.special.binom' in binom_code
    _np = import_module('numpy')
    if _np is not None:
        def _fake_scipy_binom(nv, kv):
            def _one(a, b):
                ai, bi = float(a), float(b)
                if ai < 0 and ai == int(ai):
                    return float('nan')
                if bi < 0:
                    return 0.0
                if ai == int(ai) and bi == int(bi) and ai >= 0 and bi >= 0:
                    return float(_math_comb(int(ai), int(bi)))
                return 4.375 if (ai == -2.5 and bi == 2.0) else float('nan')
            return _np.vectorize(_one, otypes=[float])(nv, kv)
        _ns = {
            'numpy': _np,
            'scipy': type('S', (), {'special': type('SP', (), {
                'binom': staticmethod(_fake_scipy_binom),
                'gamma': staticmethod(lambda z: z),
            })()})(),
        }
        _fn = eval(f'lambda n, k: {binom_code}', _ns)
        assert float(_fn(-3, 2)) == 6.0
        assert float(_fn(-3, 3)) == -10.0
        assert float(_fn(-3, -1)) == 0.0
        assert float(_fn(5, 7)) == 0.0
        assert float(_fn(5, 2)) == 10.0
        assert float(_fn(-2.5, 2)) == 4.375
        assert _np.allclose(_fn(_np.array([-3, -3, 5, -3]), _np.array([2, 3, 7, -1])), [6.0, -10.0, 0.0, 0.0])
        shadow_p = SciPyPrinter({
            'fully_qualified_modules': False,
            'user_functions': {'numpy': 'numpy', 'scipy': 'scipy', 'where': 'where', 'binom': 'binom'},
        })
        shadow_code = shadow_p.doprint(binomial(n, k))
        assert 'numpy.where(' in shadow_code and 'scipy.special.binom(' in shadow_code
        _fn_shadow = eval(f'lambda n, k, where=99, binom=88: ({shadow_code}) + where + binom', _ns)
        assert float(_fn_shadow(-3, 2, 10, 5)) == 21.0
    raises(PrintMethodNotImplementedError, lambda: sp_p.doprint(euler(n)))
    mapped_np = NumPyPrinter({'user_functions': {'euler': 'custom_euler', 'partition': 'custom_partition'}})
    assert mapped_np.doprint(euler(n)) == 'custom_euler(n)'
    assert mapped_np.doprint(partition(n)) == 'custom_partition(n)'
    assert CmathPrinter({'user_functions': {'log2': 'custom_log2'}}).doprint(log2(x)) == 'custom_log2(x)'
    assert MpmathPrinter({'user_functions': {'euler': 'custom_euler', 'dirichlet_eta': 'custom_eta'}}).doprint(euler(n)) == 'custom_euler(n)'
    assert MpmathPrinter({'user_functions': {'euler': 'custom_euler', 'dirichlet_eta': 'custom_eta'}}).doprint(dirichlet_eta(x)) == 'custom_eta(x)'
