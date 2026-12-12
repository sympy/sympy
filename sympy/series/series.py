from __future__ import annotations

import operator

from sympy.core.add import Add
from sympy.core.expr import Expr
from sympy.core.function import PoleError
from sympy.core.singleton import S
from sympy.core.symbol import Dummy, Symbol
from sympy.core.sympify import sympify
from sympy.polys.densetools import dup_series_reversion
from sympy.polys.domains import EX
from sympy.polys.polyerrors import DomainError, PolynomialError
from sympy.polys.polytools import Poly
from sympy.series.order import Order


def series(expr, x=None, x0=0, n=6, dir="+"):
    """Series expansion of expr around point `x = x0`.

    Parameters
    ==========

    expr : Expression
           The expression whose series is to be expanded.

    x : Symbol
        It is the variable of the expression to be calculated.

    x0 : Value
         The value around which ``x`` is calculated. Can be any value
         from ``-oo`` to ``oo``.

    n : Value
        The number of terms upto which the series is to be expanded.

    dir : String, optional
          The series-expansion can be bi-directional. If ``dir="+"``,
          then (x->x0+). If ``dir="-"``, then (x->x0-). For infinite
          ``x0`` (``oo`` or ``-oo``), the ``dir`` argument is determined
          from the direction of the infinity (i.e., ``dir="-"`` for
          ``oo``).

    Examples
    ========

    >>> from sympy import series, tan, oo
    >>> from sympy.abc import x
    >>> f = tan(x)
    >>> series(f, x, 2, 6, "+")
    tan(2) + (x - 2)*(tan(2)**2 + 1) + (x - 2)**2*(tan(2)**3 + tan(2)) + (x - 2)**3*(tan(2)**4 + 4*tan(2)**2/3 + 1/3) + (x - 2)**4*(tan(2)**5 + 5*tan(2)**3/3 + 2*tan(2)/3) + (x - 2)**5*(tan(2)**6 + 2*tan(2)**4 + 17*tan(2)**2/15 + 2/15) + O((x - 2)**6, (x, 2))

    >>> series(f, x, 2, 3, "-")
    tan(2) + (2 - x)*(-tan(2)**2 - 1) + (2 - x)**2*(tan(2)**3 + tan(2)) + O((x - 2)**3, (x, 2))

    >>> series(f, x, 2, oo, "+")
    Traceback (most recent call last):
    ...
    TypeError: 'Infinity' object cannot be interpreted as an integer

    Returns
    =======

    Expr
        Series expansion of the expression about x0

    See Also
    ========

    sympy.core.expr.Expr.series: See the docstring of Expr.series() for complete details of this wrapper.
    """
    expr = sympify(expr)
    return expr.series(x, x0, n, dir)


def lagrange_inversion(expr, x=None, x0=0, n=6, y=None):
    r"""Compute the Taylor series of the inverse of an analytic function.

    Given an equation :math:`y = f(x)` where :math:`f` is analytic at
    ``x = x0`` and :math:`f'(x_0) \neq 0`, returns the local inverse series
    :math:`x = f^{-1}(y)` expanded around :math:`y = f(x_0)` up to
    :math:`O((y - f(x_0))^n)`:

    .. math::
        f^{-1}(y) = x_0 + \sum_{k=1}^{n-1} \frac{g_k}{k!} (y - f(x_0))^k + O\left((y - f(x_0))^n\right)

    where

    .. math::
        g_k = \lim_{w \to x_0} \frac{d^{k-1}}{dw^{k-1}}
        \left( \frac{w - x_0}{f(w) - f(x_0)} \right)^k.

    Parameters
    ==========

    expr : Expr
        Expression :math:`f(x)` to invert.
    x : Symbol, optional
        Independent variable of ``expr``. If omitted and ``expr`` has a single
        free symbol, that symbol is used.
    x0 : Expr, optional
        Finite point around which ``expr`` is inverted (default ``0``). The
        returned inverse series is centered at :math:`y = f(x_0)`.
    n : int, optional
        Order of the returned series expansion (default ``6``). Terms of degree
        ``>= n`` in :math:`y - f(x_0)` are absorbed into ``O((y - f(x_0))**n)``.
    y : Symbol, optional
        Variable of the returned inverse series. Defaults to ``x``.

    Returns
    =======

    Expr
        Truncated Taylor series of :math:`f^{-1}(y)` around :math:`y = f(x_0)`
        with an ``Order`` term.

    Raises
    ======

    ValueError
        If ``expr`` does not depend on ``x``, ``x0`` is non-finite or depends
        on ``x``, ``y`` collides with another symbol, ``n < 0``, ``expr`` is
        not analytic at ``x0``, or :math:`f'(x_0) = 0`.
    TypeError
        If ``x`` or ``y`` is not a ``Symbol``, or ``n`` cannot be interpreted
        as an integer.

    Examples
    ========

    >>> from sympy import Function, exp, symbols
    >>> from sympy.series import lagrange_inversion
    >>> x, y, a, b = symbols('x y a b')

    Invert ``exp(x)`` around ``x = 0`` (returns ``log(x)`` around ``x = 1``):

    >>> lagrange_inversion(exp(x))
    -1 - (x - 1)**2/2 + (x - 1)**3/3 - (x - 1)**4/4 + (x - 1)**5/5 + x + O((x - 1)**6, (x, 1))

    Solve ``y = x*exp(x)`` for ``x`` in terms of ``y`` (Lambert W series):

    >>> lagrange_inversion(x*exp(x), x, 0, 5, y=y)
    y - y**2 + 3*y**3/2 - 8*y**4/3 + O(y**5)

    Expand around a non-zero point ``x0 = 1`` and strip the order term:

    >>> lagrange_inversion(x**2*exp(x), x, 1, 4, y=y).removeO()
    1 + (y - E)*exp(-1)/3 - 7*(y - E)**2*exp(-2)/54 + 2*(y - E)**3*exp(-3)/27

    Invert expressions with symbolic parameters or an undefined function:

    >>> lagrange_inversion(a*x + b*x**2, x, 0, 4, y=y)
    2*b**2*y**3/a**5 - b*y**2/a**3 + y/a + O(y**4)

    >>> f = Function('f')
    >>> lagrange_inversion(f(x), x, 0, 3, y=y)
    (y - f(0))/Subs(Derivative(f(xi), xi), xi, 0) - (y - f(0))**2*Subs(Derivative(f(xi), (xi, 2)), xi, 0)/(2*Subs(Derivative(f(xi), xi), xi, 0)**3) + O((y - f(0))**3, (y, f(0)))

    See Also
    ========

    series : Direct series expansion of an expression.
    sympy.series.formal.fps : Formal power series expansion.

    References
    ==========

    .. [1] https://en.wikipedia.org/wiki/Lagrange_inversion_theorem
    .. [2] Johansson, F., "A fast algorithm for reversion of power series",
           Math. Comp. 84 (2015), https://arxiv.org/abs/1403.4676
    """
    expr = sympify(expr)
    if not isinstance(expr, Expr):
        raise TypeError(f"Expected an Expr for expr, got {type(expr).__name__}.")
    x0 = sympify(x0)

    if x is None:
        syms = expr.free_symbols
        if not syms:
            raise ValueError(f"{expr} has no free symbols.")
        if len(syms) > 1:
            raise ValueError("x must be given for multivariate functions.")
        x = syms.pop()
    else:
        x = sympify(x)
        if not isinstance(x, Symbol):
            raise TypeError(f"Expected a Symbol for x, got {type(x).__name__}.")
        if x not in expr.free_symbols:
            raise ValueError(f"Variable {x} not found in {expr}.")

    if x0.is_finite is False or x0.has(S.Infinity, S.NegativeInfinity, S.ComplexInfinity, S.NaN):
        raise ValueError(f"Expansion point x0 must be finite, got {x0}.")
    if x in x0.free_symbols:
        raise ValueError(f"Expansion point x0 cannot depend on {x}.")

    if y is None:
        y = x
    else:
        y = sympify(y)
        if not isinstance(y, Symbol):
            raise TypeError(f"Expected a Symbol for y, got {type(y).__name__}.")
        if y != x and y in (expr.free_symbols - {x}) | x0.free_symbols:
            raise ValueError(f"Output symbol {y} collides with a symbol in the expression or x0.")

    if isinstance(n, bool):
        raise TypeError("n must be an integer, not bool.")
    n = operator.index(n)
    if n < 0:
        raise ValueError(f"Order n must be non-negative, got {n}.")

    # Expand at least up to O(u**2) so analyticity and f'(x0) != 0 are always verified.
    u = Dummy('u')
    try:
        s = expr.subs(x, x0 + u).series(u, 0, max(n, 2)).removeO()
    except (PoleError, NotImplementedError) as exc:
        raise ValueError(
            f"Cannot compute Lagrange inversion of {expr} around {x} = {x0}: "
            f"expression is not analytic at {x0}."
        ) from exc

    try:
        p = Poly(s, u, field=True)
    except PolynomialError as exc:
        raise ValueError(
            f"Cannot compute Lagrange inversion of {expr} around {x} = {x0}: "
            f"expression is not analytic at {x0}."
        ) from exc

    K = p.domain
    if not K.is_Field:
        try:
            K = K.get_field()
            p = p.set_domain(K)
        except DomainError:
            p = Poly(s, u, domain=EX)
            K = EX

    fx0 = p.nth(0)
    if fx0.has(S.Infinity, S.NegativeInfinity, S.ComplexInfinity, S.NaN):
        raise ValueError(f"Expression evaluates to non-finite value {fx0} at {x} = {x0}.")
    if fx0.is_zero:
        fx0 = S.Zero

    c1 = p.rep.nth(1)
    c1_expr = p.nth(1)
    if c1_expr.has(S.Infinity, S.NegativeInfinity, S.ComplexInfinity, S.NaN):
        raise ValueError(f"Derivative evaluates to non-finite value {c1_expr} at {x} = {x0}.")

    is_zero = (c1 == K.zero) or (c1_expr.is_zero is True)
    if not is_zero and c1_expr.is_zero is None and not c1_expr.is_Symbol and not c1_expr.is_Number:
        is_zero = c1_expr.equals(0) is True
    if is_zero:
        raise ValueError(
            f"Lagrange inversion requires a non-zero derivative at {x} = {x0}, but f'({x0}) = 0."
        )

    dy = y - fx0
    order = Order(dy**n, (y, fx0))
    if n == 0:
        return order
    if n == 1:
        return x0 + order

    coeffs = list(p.rep.to_list())
    coeffs[-1] = K.zero
    rev = dup_series_reversion(coeffs, n, K)

    terms = [x0]
    for k, c in enumerate(reversed(rev)):
        if c:
            terms.append(K.to_sympy(c) * dy**k)
    terms.append(order)
    return Add(*terms)
