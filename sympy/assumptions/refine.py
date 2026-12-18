from __future__ import annotations

from typing import TYPE_CHECKING, overload

from sympy.core import S, Add, Expr, Basic, Mul, Pow, Rational
from sympy.core.numbers import I, pi
from sympy.core.logic import fuzzy_not

from sympy.assumptions import ask, Q  # type: ignore


if TYPE_CHECKING:
    from sympy.logic.boolalg import Boolean
    from typing import Callable


@overload
def refine(expr: Expr, assumptions: Boolean | bool = True) -> Expr: ...
@overload
def refine(expr: Basic, assumptions: Boolean | bool = True) -> Basic: ...

def refine(expr: Basic, assumptions: Boolean | bool = True) -> Basic:
    """
    Simplify an expression using assumptions.

    Explanation
    ===========

    Unlike :func:`~.simplify` which performs structural simplification
    without any assumption, this function transforms the expression into
    the form which is only valid under certain assumptions. Note that
    ``simplify()`` is generally not done in refining process.

    Refining boolean expression involves reducing it to ``S.true`` or
    ``S.false``. Unlike :func:`~.ask`, the expression will not be reduced
    if the truth value cannot be determined.

    Examples
    ========

    >>> from sympy import refine, sqrt, Q
    >>> from sympy.abc import x
    >>> refine(sqrt(x**2), Q.real(x))
    Abs(x)
    >>> refine(sqrt(x**2), Q.positive(x))
    x

    >>> refine(Q.real(x), Q.positive(x))
    True
    >>> refine(Q.positive(x), Q.real(x))
    Q.positive(x)

    See Also
    ========

    sympy.simplify.simplify.simplify : Structural simplification without assumptions.
    sympy.assumptions.ask.ask : Query for boolean expressions using assumptions.
    """
    if not isinstance(expr, Basic):
        return expr

    if not expr.is_Atom:
        args = [refine(arg, assumptions) for arg in expr.args]
        # TODO: this will probably not work with Integral or Polynomial
        expr = expr.func(*args)
    if hasattr(expr, '_eval_refine'):
        ref_expr = expr._eval_refine(assumptions)
        if ref_expr is not None:
            return ref_expr
    name = expr.__class__.__name__
    handler = handlers_dict.get(name, None)
    if handler is None:
        return expr
    new_expr = handler(expr, assumptions)
    if (new_expr is None) or (expr == new_expr):
        return expr
    if not isinstance(new_expr, Expr):
        return new_expr
    return refine(new_expr, assumptions)


def refine_abs(expr, assumptions):
    """
    Handler for the absolute value.

    Examples
    ========

    >>> from sympy import Q, Abs
    >>> from sympy.assumptions.refine import refine_abs
    >>> from sympy.abc import x
    >>> refine_abs(Abs(x), Q.real(x))
    >>> refine_abs(Abs(x), Q.positive(x))
    x
    >>> refine_abs(Abs(x), Q.negative(x))
    -x

    """
    from sympy.functions.elementary.complexes import Abs
    arg = expr.args[0]
    if ask(Q.real(arg), assumptions) and \
            fuzzy_not(ask(Q.negative(arg), assumptions)):
        # if it's nonnegative
        return arg
    if ask(Q.negative(arg), assumptions):
        return -arg
    # arg is Mul
    if isinstance(arg, Mul):
        r = [refine(abs(a), assumptions) for a in arg.args]
        non_abs = []
        in_abs = []
        for i in r:
            if isinstance(i, Abs):
                in_abs.append(i.args[0])
            else:
                non_abs.append(i)
        return Mul(*non_abs) * Abs(Mul(*in_abs))


def refine_Pow(expr, assumptions):
    """
    Handler for instances of Pow.

    Examples
    ========

    >>> from sympy import Q
    >>> from sympy.assumptions.refine import refine_Pow
    >>> from sympy.abc import x,y,z
    >>> refine_Pow((-1)**x, Q.real(x))
    >>> refine_Pow((-1)**x, Q.even(x))
    1
    >>> refine_Pow((-1)**x, Q.odd(x))
    -1

    For powers of -1, even parts of the exponent can be simplified:

    >>> refine_Pow((-1)**(x+y), Q.even(x))
    (-1)**y
    >>> refine_Pow((-1)**(x+y+z), Q.odd(x) & Q.odd(z))
    (-1)**y
    >>> refine_Pow((-1)**(x+y+2), Q.odd(x))
    (-1)**(y + 1)
    >>> refine_Pow((-1)**(x+3), True)
    (-1)**(x + 1)

    """
    from sympy.functions.elementary.complexes import Abs
    from sympy.functions import sign

    if isinstance(expr.base, Abs):
        arg = expr.base.args[0]
        if ask(Q.even(expr.exp), assumptions):
            if ask(Q.real(arg), assumptions):
                return arg ** expr.exp
            if ask(Q.imaginary(arg), assumptions):
                return (-S.One) ** (expr.exp / S(2)) * (arg ** expr.exp)
    if ask(Q.real(expr.base), assumptions):
        if expr.base.is_number:
            if ask(Q.even(expr.exp), assumptions):
                return abs(expr.base) ** expr.exp
            if ask(Q.odd(expr.exp), assumptions):
                return sign(expr.base) * abs(expr.base) ** expr.exp
        if isinstance(expr.exp, Rational):
            if isinstance(expr.base, Pow):
                return abs(expr.base.base) ** (expr.base.exp * expr.exp)

        if expr.base is S.NegativeOne:
            if expr.exp.is_Add:

                old = expr

                # For powers of (-1) we can remove
                #  - even terms
                #  - pairs of odd terms
                #  - a single odd term + 1
                #  - A numerical constant N can be replaced with mod(N,2)

                coeff, terms = expr.exp.as_coeff_add()
                terms = set(terms)
                even_terms = set()
                odd_terms = set()
                initial_number_of_terms = len(terms)

                for t in terms:
                    if ask(Q.even(t), assumptions):
                        even_terms.add(t)
                    elif ask(Q.odd(t), assumptions):
                        odd_terms.add(t)

                terms -= even_terms
                if len(odd_terms) % 2:
                    terms -= odd_terms
                    new_coeff = (coeff + S.One) % 2
                else:
                    terms -= odd_terms
                    new_coeff = coeff % 2

                if new_coeff != coeff or len(terms) < initial_number_of_terms:
                    terms.add(new_coeff)
                    expr = expr.base**(Add(*terms))
                    if not expr.is_Pow:
                        return expr

                # Handle (-1)**((-1)**n/2 + m/2)
                e2 = 2*expr.exp
                if ask(Q.even(e2), assumptions):
                    if e2.could_extract_minus_sign():
                        e2 *= expr.base
                if e2.is_Add:
                    i, p = e2.as_two_terms()
                    if p.is_Pow and p.base is S.NegativeOne:
                        if ask(Q.integer(p.exp), assumptions):
                            i = (i + 1)/2
                            if ask(Q.even(i), assumptions):
                                return expr.base**p.exp
                            elif ask(Q.odd(i), assumptions):
                                return expr.base**(p.exp + 1)
                            else:
                                return expr.base**(p.exp + i)

                if old != expr:
                    return expr


def refine_exp(expr, assumptions):
    """
    Handler for exponential functions.

    Examples
    ========

    >>> from sympy import Q, S, exp, I, pi, refine
    >>> from sympy.abc import x
    >>> refine(exp(2*pi*I*x), Q.integer(x))
    1
    >>> refine(exp(pi*I*(x + S.Half)), Q.integer(x))
    (-1)**x*I
    """
    coeff = expr.exp.as_coefficient(S.Pi * S.ImaginaryUnit)
    if coeff is None:
        return expr

    integer_terms = []
    remaining_terms = []
    terms = coeff.args if coeff.is_Add else (coeff,)
    for term in terms:
        if ask(Q.integer(term), assumptions):
            integer_terms.append(term)
        else:
            remaining_terms.append(term)

    if not integer_terms:
        return expr

    integer_part = Add(*integer_terms)
    remaining_part = Add(*remaining_terms)
    phase = expr.func(S.Pi * S.ImaginaryUnit * remaining_part)
    return (-1)**integer_part * phase


def refine_atan2(expr, assumptions):
    """
    Handler for the atan2 function.

    Examples
    ========

    >>> from sympy import Q, atan2
    >>> from sympy.assumptions.refine import refine_atan2
    >>> from sympy.abc import x, y
    >>> refine_atan2(atan2(y,x), Q.real(y) & Q.positive(x))
    atan(y/x)
    >>> refine_atan2(atan2(y,x), Q.negative(y) & Q.negative(x))
    atan(y/x) - pi
    >>> refine_atan2(atan2(y,x), Q.positive(y) & Q.negative(x))
    pi + atan(y/x)
    >>> refine_atan2(atan2(y,x), Q.zero(y) & Q.negative(x))
    pi
    >>> refine_atan2(atan2(y,x), Q.positive(y) & Q.zero(x))
    pi/2
    >>> refine_atan2(atan2(y,x), Q.negative(y) & Q.zero(x))
    -pi/2
    >>> refine_atan2(atan2(y,x), Q.zero(y) & Q.zero(x))
    nan
    """
    from sympy.functions.elementary.trigonometric import atan
    y, x = expr.args
    if ask(Q.real(y) & Q.positive(x), assumptions):
        return atan(y / x)
    elif ask(Q.negative(y) & Q.negative(x), assumptions):
        return atan(y / x) - S.Pi
    elif ask(Q.positive(y) & Q.negative(x), assumptions):
        return atan(y / x) + S.Pi
    elif ask(Q.zero(y) & Q.negative(x), assumptions):
        return S.Pi
    elif ask(Q.positive(y) & Q.zero(x), assumptions):
        return S.Pi/2
    elif ask(Q.negative(y) & Q.zero(x), assumptions):
        return -S.Pi/2
    elif ask(Q.zero(y) & Q.zero(x), assumptions):
        return S.NaN
    else:
        return expr


def refine_re(expr, assumptions):
    """
    Handler for real part.

    Examples
    ========

    >>> from sympy.assumptions.refine import refine_re
    >>> from sympy import Q, re
    >>> from sympy.abc import x
    >>> refine_re(re(x), Q.real(x))
    x
    >>> refine_re(re(x), Q.imaginary(x))
    0
    """
    arg = expr.args[0]
    if ask(Q.real(arg), assumptions):
        return arg
    if ask(Q.imaginary(arg), assumptions):
        return S.Zero
    return _refine_reim(expr, assumptions)


def refine_im(expr, assumptions):
    """
    Handler for imaginary part.

    Explanation
    ===========

    >>> from sympy.assumptions.refine import refine_im
    >>> from sympy import Q, im
    >>> from sympy.abc import x
    >>> refine_im(im(x), Q.real(x))
    0
    >>> refine_im(im(x), Q.imaginary(x))
    -I*x
    """
    arg = expr.args[0]
    if ask(Q.real(arg), assumptions):
        return S.Zero
    if ask(Q.imaginary(arg), assumptions):
        return - S.ImaginaryUnit * arg
    return _refine_reim(expr, assumptions)

def refine_arg(expr, assumptions):
    """
    Handler for complex argument

    Explanation
    ===========

    >>> from sympy.assumptions.refine import refine_arg
    >>> from sympy import Q, arg
    >>> from sympy.abc import x
    >>> refine_arg(arg(x), Q.positive(x))
    0
    >>> refine_arg(arg(x), Q.negative(x))
    pi
    """
    rg = expr.args[0]
    if ask(Q.positive(rg), assumptions):
        return S.Zero
    if ask(Q.negative(rg), assumptions):
        return S.Pi
    return None


def _refine_reim(expr, assumptions):
    # Helper function for refine_re & refine_im
    expanded = expr.expand(complex = True)
    if expanded != expr:
        refined = refine(expanded, assumptions)
        if refined != expanded:
            return refined
    # Best to leave the expression as is
    return None


def refine_sign(expr, assumptions):
    """
    Handler for sign.

    Examples
    ========

    >>> from sympy.assumptions.refine import refine_sign
    >>> from sympy import Symbol, Q, sign, im
    >>> x = Symbol('x', real = True)
    >>> expr = sign(x)
    >>> refine_sign(expr, Q.positive(x) & Q.nonzero(x))
    1
    >>> refine_sign(expr, Q.negative(x) & Q.nonzero(x))
    -1
    >>> refine_sign(expr, Q.zero(x))
    0
    >>> y = Symbol('y', imaginary = True)
    >>> expr = sign(y)
    >>> refine_sign(expr, Q.positive(im(y)))
    I
    >>> refine_sign(expr, Q.negative(im(y)))
    -I
    """
    arg = expr.args[0]
    if ask(Q.zero(arg), assumptions):
        return S.Zero
    if ask(Q.real(arg)):
        if ask(Q.positive(arg), assumptions):
            return S.One
        if ask(Q.negative(arg), assumptions):
            return S.NegativeOne
    if ask(Q.imaginary(arg)):
        arg_re, arg_im = arg.as_real_imag()
        if ask(Q.positive(arg_im), assumptions):
            return S.ImaginaryUnit
        if ask(Q.negative(arg_im), assumptions):
            return -S.ImaginaryUnit
    return expr


def refine_matrixelement(expr, assumptions):
    """
    Handler for symmetric part.

    Examples
    ========

    >>> from sympy.assumptions.refine import refine_matrixelement
    >>> from sympy import MatrixSymbol, Q
    >>> X = MatrixSymbol('X', 3, 3)
    >>> refine_matrixelement(X[0, 1], Q.symmetric(X))
    X[0, 1]
    >>> refine_matrixelement(X[1, 0], Q.symmetric(X))
    X[0, 1]
    """
    from sympy.matrices.expressions.matexpr import MatrixElement
    matrix, i, j = expr.args
    if ask(Q.symmetric(matrix), assumptions):
        if (i - j).could_extract_minus_sign():
            return expr
        return MatrixElement(matrix, j, i)


def refine_sin_cos(expr, assumptions):
    """
    Handler for sin and cos functions.

    Examples
    ========

    >>> from sympy.assumptions.refine import refine_sin_cos
    >>> from sympy import Symbol, Q, sin, cos, pi
    >>> from sympy.abc import x, y
    >>> n = Symbol('n')
    >>> refine_sin_cos(cos(n*pi), Q.even(n))
    1
    >>> refine_sin_cos(sin(n*pi/2), Q.odd(n) & Q.odd((n-1)/2))
    -1
    >>> refine_sin_cos(sin(x + n*pi/2), Q.odd(n))
    (-1)**(n/2 + 3/2)*cos(x)
    >>> refine_sin_cos(cos(x + n*pi/2), Q.even(n))
    (-1)**(n/2)*cos(x)
    >>> refine_sin_cos(cos(x + y + 2*n*pi), Q.integer(n))
    cos(x + y)
    """
    from sympy.functions.elementary.trigonometric import sin, cos
    from sympy.calculus.accumulationbounds import AccumBounds

    if not isinstance(expr, (sin, cos)):
        raise TypeError("refine_sin_cos expects a sin or cos function.")

    arg = expr.args[0]
    expr_is_sin = isinstance(expr, sin)

    if (ask(Q.infinite(arg), assumptions) and
         ask(Q.extended_real(arg), assumptions)):
        return AccumBounds(-1, 1)

    if ask(Q.zero(arg), assumptions):
        return 0 if expr_is_sin else 1

    integer_coeffs_of_pi_half = []
    remaining_terms = []

    terms = arg.args if arg.is_Add else (arg,)
    for term in terms:
        coeff_of_pi = term.coeff(S.Pi)
        if coeff_of_pi and ask(Q.integer(2 * coeff_of_pi), assumptions):
            coeff_of_pi_half = 2 * coeff_of_pi
            integer_coeffs_of_pi_half.append(coeff_of_pi_half)
        else:
            remaining_terms.append(term)

    if not integer_coeffs_of_pi_half:
        return expr

    sum_of_parity_known_coeffs = 0
    sum_of_parity_unknown_coeffs = 0
    sum_of_parity_known_coeffs_is_even = True
    for coeff in integer_coeffs_of_pi_half:
        coeff_is_even = ask(Q.even(coeff), assumptions)
        if coeff_is_even is None:
            sum_of_parity_unknown_coeffs += coeff
        else:
            sum_of_parity_known_coeffs += coeff
            sum_of_parity_known_coeffs_is_even = (
                sum_of_parity_known_coeffs_is_even == coeff_is_even
            )

    if sum_of_parity_known_coeffs == 0:
        return expr

    # Treat sin as a phase-shifted cosine so a single logic path can handle both.
    if expr_is_sin:
        k = sum_of_parity_known_coeffs - 1
        k_is_even = not sum_of_parity_known_coeffs_is_even
    else:
        k = sum_of_parity_known_coeffs
        k_is_even = sum_of_parity_known_coeffs_is_even

    # If k is even:
    #    `cos(rem + k*pi/2)` -> `(-1)^(k/2) * cos(rem)`
    #
    # If k is odd:
    #    `cos(rem + k*pi/2)` -> `(-1)^((k+1)/2) * sin(rem)`
    rem = sum(remaining_terms) + sum_of_parity_unknown_coeffs * S.Pi / 2
    if k_is_even:
        pow_expr = (-1)**(k / 2)
        refined_pow = refine_Pow(pow_expr, assumptions)
        return (pow_expr if refined_pow is None else refined_pow) * cos(rem)
    else:
        pow_expr = (-1)**((k + 1) / 2)
        refined_pow = refine_Pow(pow_expr, assumptions)
        return (pow_expr if refined_pow is None else refined_pow) * sin(rem)


def refine_Heaviside(expr, assumptions):
    """
    Handler for the Heaviside step function.

    Examples
    ========

    >>> from sympy.assumptions.refine import refine_Heaviside
    >>> from sympy import Q, Heaviside
    >>> from sympy.abc import x
    >>> refine_Heaviside(Heaviside(x), Q.positive(x))
    1
    >>> refine_Heaviside(Heaviside(x), Q.negative(x))
    0
    >>> refine_Heaviside(Heaviside(x), Q.zero(x))
    1/2

    """
    arg, H0 = expr.args
    if ask(Q.positive(arg), assumptions):
        return S.One
    if ask(Q.negative(arg), assumptions):
        return S.Zero
    if ask(Q.zero(arg), assumptions):
        return H0
    return expr


def refine_floor_ceiling(expr, assumptions):
    """
    Handler for the floor and ceiling functions

    Examples
    ========

    >>> from sympy import Symbol, refine, Q, floor, ceiling
    >>> x = Symbol('x')
    >>> y = Symbol('y')
    >>> refine(floor(x), Q.integer(x))
    x
    >>> refine(ceiling(x), Q.integer(x))
    x
    >>> refine(floor(x + y), Q.integer(x))
    x + floor(y)
    >>> refine(ceiling(x + y), Q.integer(x))
    x + ceiling(y)
    >>> refine(ceiling(x), Q.infinite(x))
    x
    >>> refine(ceiling(ceiling(x) + ceiling(y)))
    ceiling(x) + ceiling(y)
    """
    from sympy.functions.elementary.integers import floor, ceiling
    arg = expr.args[0]
    if ask(Q.integer(arg), assumptions) or ask(Q.infinite(arg), assumptions):
        return arg

    if isinstance(arg, Add):
        gaussian_integer_terms = []
        nongausian_intergers_terms = []
        for term in arg.args:
            if ask(Q.integer(term), assumptions) or isinstance(term, (floor, ceiling)):
                gaussian_integer_terms.append(term)
            else:
                nongausian_intergers_terms.append(term)
        return Add(*gaussian_integer_terms) + expr.func(Add(*nongausian_intergers_terms))
    return expr


def refine_conjugate(expr, assumptions):
    """
    Handler for the conjugate function.

    Examples
    ========

    >>> from sympy.assumptions.ask import Q
    >>> from sympy.core.symbol import Symbol
    >>> from sympy.functions.elementary.exponential import log
    >>> from sympy.core.singleton import S
    >>> from sympy.functions.elementary.complexes import conjugate
    >>> from sympy.assumptions.refine import refine
    >>> from sympy.functions.elementary.trigonometric import asin, atan
    >>> x = Symbol('x')
    >>> refine(conjugate(x), Q.real(x))
    x
    >>> refine(conjugate(x), Q.imaginary(x))
    -x
    >>> refine(conjugate(log(x)), Q.complex(x) & ~Q.nonpositive(x))
    log(conjugate(x))
    >>> n = Symbol('n')
    >>> refine(conjugate(x**n), Q.real(x) & Q.integer(n))
    conjugate(x**n)
    >>> refine(conjugate(x**n), Q.imaginary(x) & Q.integer(n))
    (-x)**n
    >>> refine(conjugate((x**S.Half)), Q.complex(x) & ~Q.negative(x))
    sqrt(conjugate(x))
    >>> refine(conjugate(asin(x)), Q.real(x) & Q.ge(x, - 1) & Q.le(x,  1))
    asin(x)
    >>> refine(conjugate(atan(x)), Q.real(x))
    atan(x)
    """
    from sympy.functions.elementary.complexes import conjugate
    from sympy.functions.elementary.exponential import log
    from sympy.functions.elementary.trigonometric import asin, acos, atan, acot, asec, acsc
    arg = expr.args[0]

    # The logarithm has a branch cut along the negative real axis.
    # We can safely push the conjugate inside only if the argument is not
    # strictly negative or zero. For a negative real x, the equality fails
    # (e.g., conjugate(log(-1)) == -I*pi, but log(conjugate(-1)) == I*pi).
    # Additionally, log(0) evaluates to complex infinity (zoo).
    if isinstance(arg, log):
        log_arg = arg.args[0]
        log_arg_is_not_on_branch_cut = ask(~Q.nonpositive(log_arg), assumptions)
        if log_arg_is_not_on_branch_cut and ask(Q.complex(log_arg), assumptions):
            return log(conjugate(log_arg))
        elif ask(Q.negative(log_arg), assumptions):
            return log(log_arg) - 2 * I * pi

    if isinstance(arg, Pow) and ask(Q.real(arg.args[1]), assumptions):
        base, exp = arg.args[0], arg.args[1]
        if ask(Q.integer(exp)) and ask(Q.complex(base), assumptions):
            return conjugate(base) ** exp
        elif ask(Q.negative(base), assumptions) and ask(Q.real(base), assumptions) and exp == S.Half:
            return - (base ** exp)
        elif ask(~Q.negative(base), assumptions) and ask(Q.complex(base), assumptions):
            return conjugate(base) ** exp
        else:
            return expr


    # The asin and acos functions have a branch cut along the real axis when asin_acos_arg < -1 and asin_acos_arg > 1
    # We can safely push the conjugate inside only if the argument is not in those intervals
    if isinstance(arg, (asin, acos)):
        asin_acos_arg = arg.args[0]
        if ask(Q.real(asin_acos_arg), assumptions):
            if ask(Q.ge(asin_acos_arg, - 1), assumptions) and ask(Q.le(asin_acos_arg,  1), assumptions):
                return arg
            else:
                return expr
        elif ask(~Q.real(asin_acos_arg), assumptions):
            return arg.func(conjugate(asin_acos_arg))
        else:
            return expr

    # The atan and acot functions have branch cuts along the imaginary axis. For atan,
    # the cuts are from i to i oo and from -i to -i oo. For acot, the cut is on the interval (-i, i).
    # We can safely push the conjugate inside only if the argument is not a purely imaginary number
    if isinstance(arg, (acot,atan)):
        atan_acot_arg = arg.args[0]
        if ask(Q.real(atan_acot_arg), assumptions):
            return arg
        elif ask(~Q.imaginary(atan_acot_arg), assumptions):
            return arg.func(conjugate(atan_acot_arg))
        else:
            return expr

    # The asec and acsc functions have a branch cut along the real axis on the interval [-1, 1].
    # We can safely push the conjugate inside only if the argument is strictly outside this interval.
    if isinstance(arg, (asec, acsc)):
        asec_acsc_arg = arg.args[0]
        if ask(Q.real(asec_acsc_arg), assumptions):
            if ask(Q.le(asec_acsc_arg, - 1), assumptions) or ask(Q.ge(asec_acsc_arg, 1), assumptions):
                return arg
            else:
                return expr
        elif ask(~Q.real(asec_acsc_arg), assumptions):
            return arg.func(conjugate(asec_acsc_arg))
        else:
            return expr

    if ask(Q.real(arg), assumptions):
        return arg

    elif ask(Q.imaginary(arg), assumptions):
        return -arg
    return expr


handlers_dict: dict[str, Callable[[Basic, Boolean | bool], Expr]] = {
    'Abs': refine_abs,
    'Pow': refine_Pow,
    'atan2': refine_atan2,
    're': refine_re,
    'im': refine_im,
    'arg': refine_arg,
    'sign': refine_sign,
    'MatrixElement': refine_matrixelement,
    'cos': refine_sin_cos,
    'sin': refine_sin_cos,
    'exp': refine_exp,
    'Heaviside': refine_Heaviside,
    'floor': refine_floor_ceiling,
    'ceiling' : refine_floor_ceiling,
    'conjugate': refine_conjugate,
}
