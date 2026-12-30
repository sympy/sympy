from __future__ import annotations

from itertools import product
from typing import TYPE_CHECKING, Any, TypeAlias

from sympy.core.expr import Expr
from sympy.core.numbers import Float, I, Integer, Rational
from sympy.core.singleton import S
from sympy.core.symbol import Dummy, Symbol
from sympy.core.sympify import _sympify
from sympy.functions.elementary.complexes import sign
from sympy.physics.control.lti import TransferFunction, TransferFunctionBase
from sympy.polys.domains import QQ
from sympy.polys.polytools import Poly
from sympy.polys.rootoftools import CRootOf
from sympy.utilities.misc import as_int

if TYPE_CHECKING:
    from sympy.logic.boolalg import Boolean

# (a, b, c, exact) stands for the inequality a + b*ki + c*kd > 0. ``exact`` is
# False when the coefficients come from an approximated frequency.
_Ineq: TypeAlias = tuple[Expr, Expr, Expr, bool]

__all__ = [
    "PIDController",
    "get_pid_asymptotic_stability_conditions",
]


class PIDController(TransferFunction):
    r"""
    A class for representing PID (Proportional-Integral-Derivative)
    controllers in control systems. The PIDController class is a subclass
    of TransferFunction, representing the controller's transfer function
    in the Laplace domain. The arguments are ``kp``, ``ki``, ``kd``,
    ``tf``, and ``var``, where ``kp``, ``ki``, and ``kd`` are the
    proportional, integral, and derivative gains respectively. ``tf``
    is the derivative filter time constant, which can be used to
    filter out the noise and ``var`` is the complex variable used in
    the transfer function.

    Parameters
    ==========

    kp : Expr, Number
        Proportional gain. Defaults to ``Symbol('kp')`` if not specified.
    ki : Expr, Number
        Integral gain. Defaults to ``Symbol('ki')`` if not specified.
    kd : Expr, Number
        Derivative gain. Defaults to ``Symbol('kd')`` if not specified.
    tf : Expr, Number
        Derivative filter time constant.  Defaults to ``0`` if not specified.
    var : Symbol
        The complex frequency variable.  Defaults to ``s`` if not specified.

    Examples
    ========

    >>> from sympy import symbols
    >>> from sympy.physics.control import PIDController
    >>> kp, ki, kd = symbols('kp ki kd')
    >>> p1 = PIDController(kp, ki, kd)
    >>> print(p1)
    PIDController(kp, ki, kd, 0, s)
    >>> p1.doit()
    TransferFunction(kd*s**2 + ki + kp*s, s, s)
    >>> p1.kp
    kp
    >>> p1.ki
    ki
    >>> p1.kd
    kd
    >>> p1.tf
    0
    >>> p1.var
    s
    >>> p1.to_expr()
    (kd*s**2 + ki + kp*s)/s

    See Also
    ========

    TransferFunction

    References
    ==========

    .. [1] https://en.wikipedia.org/wiki/PID_controller
    .. [2] https://in.mathworks.com/help/control/ug/proportional-integral-derivative-pid-controllers.html

    """
    def __new__(
        cls,
        kp=Symbol("kp"),
        ki=Symbol("ki"),
        kd=Symbol("kd"),
        tf=0,
        var=Symbol("s"),
    ):
        kp, ki, kd, tf = _sympify(kp), _sympify(ki), _sympify(kd), _sympify(tf)
        if not isinstance(var, Symbol):
            raise TypeError("Variable input must be a Symbol.")
        return super(TransferFunctionBase, cls).__new__(cls, kp, ki, kd, tf, var)

    def __repr__(self):
        return f"PIDController({self.kp}, {self.ki}, {self.kd}, {self.tf}, {self.var})"

    __str__ = __repr__

    @property
    def kp(self):
        """Returns the proportional gain of the PID controller."""
        return self.args[0]

    @property
    def ki(self):
        """Returns the integral gain of the PID controller."""
        return self.args[1]

    @property
    def kd(self):
        """Returns the derivative gain of the PID controller."""
        return self.args[2]

    @property
    def tf(self):
        """Returns the derivative filter time constant."""
        return self.args[3]

    @property
    def var(self):
        """Returns the complex frequency variable."""
        return self.args[4]

    @property
    def num(self):
        """Returns the numerator of the PID controller transfer function."""
        kp, ki, kd, tf, var = self.args
        return kp*tf*var**2 + kp*var + ki*tf*var + ki + kd*var**2

    @property
    def den(self):
        """Returns the denominator of the PID controller transfer function."""
        tf, var = self.args[3], self.args[4]
        return tf*var**2 + var

    def _eval_subs(self, old, new):
        if old == self.var:
            return self
        return self.func(*(arg.subs(old, new) for arg in self.args[:4]),
                         self.var)

    def doit(self):
        """Convert the PID controller into a transfer function."""
        return TransferFunction(self.num, self.den, self.var)

    _is_continuous = True
    is_StateSpace_object = False


def _to_rational_number(
    c: Expr, name: str, precision: int | None
) -> Rational:
    if c.free_symbols:
        raise ValueError(f"{name} must be a number, got {c}.")
    if c.is_real is not True:
        raise ValueError(f"{name} must be real, got {c}.")
    if isinstance(c, Rational):
        return c
    if not c.is_Float:
        if precision is None:
            raise ValueError(
                f"{name} must be rational or a Float when precision is None, "
                f"got {c}.")
        c = c.evalf(precision)
    return Rational(c)


def _to_rational_poly(
    expr: Expr, var: Symbol, precision: int | None
) -> Poly:
    coeffs = [_to_rational_number(c, "Each coefficient of plant", precision)
              for c in Poly(expr, var).all_coeffs()]
    return Poly(coeffs, var, domain=QQ)


def _spaced(coeffs: list[Any], zero: Any) -> list[Any]:
    spaced = [zero]*(2*len(coeffs) - 1) if coeffs else []
    spaced[::2] = coeffs
    return spaced


def _even_odd_parts(P: Poly) -> tuple[Poly, Poly]:
    coeffs = P.rep.to_list()
    n = len(coeffs) - 1
    zero = P.domain.zero
    return (Poly.from_list(_spaced(coeffs[n % 2::2], zero), P.gen,
                           domain=P.domain),
            Poly.from_list(_spaced(coeffs[(n + 1) % 2::2], zero), P.gen,
                           domain=P.domain))


def _even_at_jw(P: Poly, u: Symbol) -> Poly:
    coeffs = P.rep.to_list()[::2]
    d = len(coeffs) - 1
    return Poly.from_list([c if (d - i) % 2 == 0 else -c
                           for i, c in enumerate(coeffs)], u, domain=P.domain)


def _count_closed_rhp_roots(P: Poly) -> Integer:
    lc = P.LC()
    R = 1 + max(abs(c/lc) for c in P.all_coeffs()[1:])
    return P.count_roots(-R*I, R + R*I)


def _sign_at_root(P: Poly, sqf: Poly, a: Rational, b: Rational,
                  root: Rational | None) -> int:
    if sqf.gcd(P).count_roots(a, b) > 0:
        raise RuntimeError(
            "p1 and p2 vanish at the same root of q, which should have "
            "been excluded by the common factor check.")
    if root is not None:
        return int(sign(P.eval(root)))
    while P.count_roots(a, b) > 0:
        a, b = sqf.refine_root(a, b, eps=(b - a)/2)
    return int(sign(P.eval((a + b)/2)))


def _meets_precision(P: Poly, a: Rational, b: Rational, precision: int) -> bool:
    # For 0 < a < b each term of P is monotonic on [a, b], so ``variation``
    # bounds the change of P on the whole interval.
    magnitude = Poly([abs(c) for c in P.all_coeffs()], P.gen, domain=QQ)
    variation = magnitude.eval(b) - magnitude.eval(a)
    return bool(variation <= abs(P.eval(a))/10**precision)


def _approximate_ineq(
    sqf: Poly, a: Rational, b: Rational, p1: Poly, p2: Poly,
    p1_vanishes: bool, precision: int
) -> _Ineq:
    while a <= 0:
        a, b = sqf.refine_root(a, b, eps=(b - a)/2)
    a, b = sqf.refine_root(a, b, eps=a/10**precision)
    while not (_meets_precision(p2, a, b, precision)
               and (p1_vanishes or _meets_precision(p1, a, b, precision))):
        a, b = sqf.refine_root(a, b, eps=(b - a)/16)
    u_t = (a + b)/2
    p2_t = p2.eval(u_t)
    return (S.Zero if p1_vanishes else p1.eval(u_t), p2_t, -u_t*p2_t, False)


def _algebraic_ineq(minimal: Poly, a: Rational, p1: Poly, p2: Poly) -> _Ineq:
    u = minimal.gen
    u_t = CRootOf(minimal, minimal.count_roots(None, a))
    p1_t = p1.rem(minimal).as_expr().xreplace({u: u_t})
    p2_t = p2.rem(minimal).as_expr().xreplace({u: u_t})
    slope = (-Poly(u, u, domain=QQ)*p2).rem(minimal).as_expr().xreplace({u: u_t})
    return (p1_t, p2_t, slope, True)


def _q_roots(
    r: Poly, p1: Poly, p2: Poly, precision: int | None
) -> tuple[list[_Ineq | None], list[int | None], list[_Ineq]]:
    _, rs = r.terms_gcd()
    sqf = rs.sqf_part()
    factors = rs.factor_list()[1]
    intervals = []
    for (a, b), _ in sqf.intervals(inf=0):
        while sqf.count_roots(a, b) > 1:
            a, b = sqf.refine_root(a, b, eps=(b - a)/2)
        intervals.append((a, b))
    intervals.sort()

    ineqs: list[_Ineq | None] = [(S.Zero, p2.eval(0), S.Zero, True)]
    predefined: list[int | None] = [None]
    excluded: list[_Ineq] = []
    p1_common = sqf.gcd(p1)
    p2_common = sqf.gcd(p2)
    for a, b in intervals:
        minimal, mult = next(
            (f, m) for f, m in factors if f.count_roots(a, b) > 0)
        odd = mult % 2 == 1
        root = -minimal.TC()/minimal.LC() if minimal.degree() == 1 else None
        if p2_common.count_roots(a, b) > 0:
            if odd:
                ineqs.append(None)
                predefined.append(_sign_at_root(p1, sqf, a, b, root))
            continue
        ineq: _Ineq
        if root is not None:
            p2_t = p2.eval(root)
            ineq = (p1.eval(root), p2_t, -root*p2_t, True)
        elif precision is None:
            ineq = _algebraic_ineq(minimal, a, p1, p2)
        else:
            ineq = _approximate_ineq(
                sqf, a, b, p1, p2, p1_common.count_roots(a, b) > 0, precision)
        if odd:
            ineqs.append(ineq)
            predefined.append(None)
        else:
            excluded.append(ineq)
    return ineqs, predefined, excluded


def _sign_strings(
    l: int, lp: int, deg_sum: int, target: Integer,
    predefined: list[int | None]
) -> list[tuple[int, ...]]:
    coeffs = [lp] + [(-1)**j*2*lp for j in range(1, l)]
    if deg_sum % 2 == 0:
        coeffs.append((-1)**l*lp)
    choices = [(-1, 1) if p is None else (p,)
               for p in predefined[:len(coeffs)]]
    return [combo for combo in product(*choices)
            if sum(c*i for c, i in zip(coeffs, combo)) == target]


def _inf_ineq(p1: Poly, p2: Poly) -> _Ineq:
    d1, d2 = p1.degree(), p2.degree() + 1
    if d1 > d2:
        return (p1.LC(), S.Zero, S.Zero, True)
    if d1 < d2:
        return (S.Zero, S.Zero, -p2.LC(), True)
    return (p1.LC(), S.Zero, -p2.LC(), True)


def _scaled(ineq: _Ineq, i: int) -> _Ineq:
    a, b, c, exact = ineq
    return (i*a, i*b, i*c, exact)


def _condition(ineq: _Ineq, ki: Symbol, kd: Symbol,
               precision: int | None) -> Boolean:
    a, b, c, exact = ineq
    if not exact:
        a, b, c = (Float(x, precision) for x in (a, b, c))
    return a + b*ki + c*kd > 0


def get_pid_asymptotic_stability_conditions(
    plant: TransferFunction,
    kp: Expr | float,
    *,
    ki: Symbol = Symbol("ki"),
    kd: Symbol = Symbol("kd"),
    cancel_poles_zeros: bool = False,
    precision: int | None = 15,
) -> list[list[Boolean]]:
    r"""
    Return the asymptotic stability conditions on the integral and derivative
    gains of an ideal PID controller.

    The proportional gain ``kp`` is fixed, while ``ki`` and ``kd`` are treated
    as symbolic parameters. The controller and ``plant`` are assumed to form a
    negative unity-feedback system.

    Unlike
    :meth:`.TransferFunctionBase.get_asymptotic_stability_conditions`, which
    returns generic Hurwitz stability conditions for an already constructed
    system, this function exploits the PID structure to return strict linear
    inequalities in ``ki`` and ``kd``.

    Parameters
    ==========

    plant : TransferFunction
        Continuous-time plant controlled by the PID controller. Its
        coefficients must be real numbers.
    kp : Number
        Fixed proportional gain. It must be a real number.
    ki : Symbol, optional
        Symbol representing the integral gain. Defaults to ``Symbol('ki')``.
    kd : Symbol, optional
        Symbol representing the derivative gain. Defaults to ``Symbol('kd')``.
    cancel_poles_zeros : Boolean, optional
        If True, cancels common factors between the numerator and the
        denominator of ``plant`` before computing the conditions.
        Defaults to ``False``.
    precision : int or None
        Number of significant decimal digits used wherever the computation
        is not exact. The precision is relative: approximated values are
        given to ``precision`` significant digits, whatever their magnitude.
        If ``None``, the computation is exact: the coefficients that are not
        rational are given in terms of
        :class:`CRootOf <sympy.polys.rootoftools.ComplexRootOf>`, and the
        coefficients of ``plant`` and ``kp`` must be rational or Floats.
        Defaults to ``15``.

    Returns
    =======

    list[list[Boolean]]
        The asymptotic stability region as a union (OR) of convex regions.
        Each inner list is a conjunction (AND) of strict linear inequalities
        in ``ki`` and ``kd``. An empty list means that no PID controller
        with the given ``kp`` stabilizes ``plant``, except possibly for the
        values of ``ki`` and ``kd`` excluded in the Notes. Satisfiability of
        the inner lists is not checked, so some of them may describe empty
        regions.

    Examples
    ========

    >>> from sympy import symbols, reduce_inequalities
    >>> from sympy.abc import s
    >>> from sympy.physics.control import TransferFunction
    >>> from sympy.physics.control import get_pid_asymptotic_stability_conditions
    >>> ki, kd = symbols('ki kd')

    The coefficients of the inequalities can be exact:

    >>> plant = TransferFunction(1, (s + 1)**3, s)
    >>> conditions = get_pid_asymptotic_stability_conditions(plant, 1)
    >>> conditions
    [[ki > 0, 2*kd/3 - ki + 14/9 > 0]]
    >>> reduce_inequalities(conditions[0], ki)
    (0 < ki) & (ki < oo) & (ki < 2*kd/3 + 14/9)

    or approximated to ``precision`` significant digits. This is Example 4.1
    of [1]_:

    >>> plant = TransferFunction(s**3 - 4*s**2 + s + 2,
    ...     s**5 + 8*s**4 + 32*s**3 + 46*s**2 + 46*s + 17, s)
    >>> conditions = get_pid_asymptotic_stability_conditions(plant, 1)
    >>> len(conditions)
    1
    >>> for condition in conditions[0]:
    ...     print(condition)
    4*ki > 0
    9.79986272995454*kd - 17.7851537206749*ki + 67.8805686439342 > 0
    -957.746417448512*kd + 275.089068541952*ki + 3353.83837931574 > 0
    18499402.4465297*kd - 297010.148386704*ki + 137824179.38889 > 0

    :func:`~.reduce_inequalities` can be used to get the bounds on ``ki``
    for a given ``kd``, for example ``kd = 0``:

    >>> reduce_inequalities([c.subs(kd, 0) for c in conditions[0]])
    (ki < 3.81669845029366) & (0 < ki)

    With ``precision=None`` the computation is exact, and the coefficients
    that are not rational are written in terms of
    :class:`CRootOf <sympy.polys.rootoftools.ComplexRootOf>`:

    >>> plant = TransferFunction(s + 1, s**4 + 2*s**3 + 3*s**2 + 2*s + 1, s)
    >>> conditions = get_pid_asymptotic_stability_conditions(
    ...     plant, 0, precision=None)
    >>> for condition in conditions[0]:
    ...     print(condition)
    ki > 0
    kd + ki*(-CRootOf(x**2 + x - 1, 1) - 1) - 2*CRootOf(x**2 + x - 1, 1) + 2 > 0

    They can be evaluated to any number of digits:

    >>> conditions[0][1].evalf(5)
    kd - 1.618*ki + 0.76393 > 0

    Notes
    =====

    The controller has the form ``(kd*s**2 + kp*s + ki)/s``, as in [1]_. When
    ``ki = 0`` its pole at the origin cancels, and the characteristic
    polynomial used by the algorithm no longer describes the closed loop. For
    this reason P and PD controllers are always excluded, even if they
    stabilize ``plant``.

    The degree of the closed-loop characteristic polynomial is assumed to
    be the one obtained for a generic ``kd``. Values of ``kd`` that lower it
    are excluded even if the resulting polynomial is Hurwitz. For example,
    if the degree of the numerator of ``plant`` is not lower than the degree
    of its denominator, the line ``kd = 0`` (PI controllers) is always
    excluded.

    See Also
    ========

    PIDController,
    sympy.physics.control.lti.TransferFunctionBase.get_asymptotic_stability_conditions

    References
    ==========

    .. [1] Ming-Tzu Ho, A. Datta and S. P. Bhattacharyya, "A linear
           programming characterization of all stabilizing PID controllers",
           Proceedings of the 1997 American Control Conference, pp. 3922-3928,
           https://doi.org/10.1109/ACC.1997.609624

    """
    if not isinstance(plant, TransferFunction):
        raise TypeError(
            "plant must be a continuous-time SISO TransferFunction, "
            f"got {type(plant).__name__}.")
    if not isinstance(ki, Symbol) or not isinstance(kd, Symbol):
        raise TypeError("ki and kd must be Symbols.")
    s = plant.var
    if ki == kd or s in (ki, kd):
        raise ValueError(
            "ki, kd and the variable of plant must be distinct Symbols.")
    if precision is not None:
        precision = as_int(precision)
        if precision < 1:
            raise ValueError(f"precision must be positive, got {precision}.")
    kp = _to_rational_number(_sympify(kp), "kp", precision)

    rationals = {c: Rational(c) for c in plant.atoms(Float)}
    plant = plant.func(*(arg.xreplace(rationals) for arg in plant.args))
    standard_form = plant.to_standard_form(cancel_poles_zeros)
    N = _to_rational_poly(standard_form.num, s, precision)
    D = _to_rational_poly(standard_form.den, s, precision)

    if N.eval(0) == 0:
        return []
    common = N.gcd(D)
    if common.degree() > 0 and _count_closed_rhp_roots(common) > 0:
        return []

    De, Do = _even_odd_parts(D)
    Ne, No = _even_odd_parts(N)
    G = Ne.gcd(No)
    Ne_, No_ = Ne.quo(G), No.quo(G)
    N_ = Ne_ + Poly(s, s, domain=QQ)*No_
    m_ = N_.degree()
    n = max(D.degree() + 1, N.degree() + 2)

    u = Dummy("u")
    U = Poly(u, u, domain=QQ)
    NeU, NoU, DeU, DoU, Ne_U, No_U = (
        _even_at_jw(P, u) for P in (Ne, No, De, Do, Ne_, No_))
    p1 = -U*(Ne_U*DoU - DeU*No_U)
    p2 = NeU*Ne_U + U*NoU*No_U
    r = DeU*Ne_U + U*DoU*No_U + kp*p2
    if r.is_zero:
        return []

    ineqs, predefined, excluded = _q_roots(r, p1, p2, precision)
    l = len(ineqs)
    # This could be done better with the RouthHurwitz class
    sigma = m_ - 2*_count_closed_rhp_roots(N_) if m_ > 0 else S.Zero

    deg_sum = m_ + n
    lp = (-1)**((l - 1) % 2)*int(sign(r.LC()))
    if deg_sum % 2 == 0 and p1.degree() > p2.degree() + 1:
        predefined.append(int(sign(p1.LC())))
    else:
        predefined.append(None)
    strings = _sign_strings(l, lp, deg_sum, n - sigma, predefined)

    ineqs.append(_inf_ineq(p1, p2))
    regions = [[_scaled(ineq, i) for i, ineq in zip(string, ineqs)
                if ineq is not None] for string in strings]
    for ineq in excluded:
        regions = [region + [_scaled(ineq, i)]
                   for region in regions for i in (1, -1)]

    result = []
    for region in regions:
        conditions = []
        for ineq in region:
            condition = _condition(ineq, ki, kd, precision)
            if condition is S.true:
                continue
            if condition is S.false:
                break
            conditions.append(condition)
        else:
            result.append(conditions)
    return result
