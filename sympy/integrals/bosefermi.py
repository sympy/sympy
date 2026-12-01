r"""
Definite integrals of Bose-Einstein and Fermi-Dirac type.

This module evaluates integrals of the form

.. math::

    \int_0^\infty \frac{x^p}{e^{a x + b} \pm 1}\,\mathrm{d}x,

which appear throughout statistical physics (Planck's law, the Fermi gas,
white dwarfs, ...).  The result is expressed with the gamma function and the
polylogarithm; for ``b = 0`` the polylogarithm reduces to the Riemann zeta
function (bosons) or to the Dirichlet eta function (fermions).

``meijerint`` does not know the general closed form for symbolic ``p``: the
Mellin transform of ``1/(exp(a*x + b) - 1)`` is ``a**(-s)*gamma(s)*zeta(s)``
(and similarly with the eta function), which is not a Meijer G function.
Therefore ``Integral.doit`` calls :func:`bose_fermi_definite` before trying the
Meijer G machinery.
"""

from __future__ import annotations

from sympy.core import Add, Mul, S, Wild
from sympy.functions.elementary.exponential import exp, log
from sympy.functions.special.gamma_functions import gamma
from sympy.functions.special.zeta_functions import (
    dirichlet_eta, polylog, zeta)
from sympy.logic.boolalg import And, Or


__all__ = ["bose_fermi_definite"]


def _match_denominator(den, x):
    """Split ``A*exp(a*x + b) + C`` into ``(a, b, sign, scale)``.

    ``sign`` is +1 when ``A/C > 0`` and -1 when ``A/C < 0``, while ``scale``
    is the overall constant ``1/C`` (or ``-1/C``).  ``None`` is returned when
    ``den`` has a different shape; ``A`` and ``C`` must be numbers.
    """
    terms = Add.make_args(den)
    if len(terms) != 2:
        return None

    exp_term = const_term = None
    for term in terms:
        if isinstance(term.as_coeff_Mul()[1], exp):
            if exp_term is not None:
                return None
            exp_term = term
        elif term.is_number:
            if const_term is not None:
                return None
            const_term = term
        else:
            return None

    if exp_term is None or const_term is None:
        return None

    coefficient, exp_part = exp_term.as_coeff_Mul()
    if not coefficient.is_number or coefficient.is_zero:
        return None

    alpha = Wild('alpha', exclude=[x])
    beta = Wild('beta', exclude=[x])
    arg = exp_part.args[0].expand()
    match = arg.match(alpha*x + beta)

    if match:
        a = match[alpha]
        b = match.get(beta, S.Zero)
    elif arg == x:
        a, b = S.One, S.Zero
    else:
        return None

    ratio = coefficient/const_term
    if ratio.is_positive:
        return a, b + log(ratio), S.One, S.One/const_term
    if ratio.is_negative:
        return a, b + log(-ratio), S.NegativeOne, -S.One/const_term
    return None


def _split_num_den(f, x):
    """Split ``f`` into a numerator and denominator.

    Unlike ``as_numer_denom``, negative exponentials are kept in the
    denominator (e.g. ``exp(-3*x) - 1`` stays as a denominator instead of
    being moved to the numerator with flipped signs).

    Examples
    ========

    >>> from sympy import exp, symbols
    >>> from sympy.integrals.bosefermi import _split_num_den
    >>> x = symbols('x', positive=True)
    >>> f = x/(exp(-3*x)-1)
    >>> _split_num_den(f, x)
    (x, exp(-3*x) - 1)

    >>> f.as_numer_denom()
    (x*exp(3*x), 1 - exp(3*x))

    """
    num, den = S.One, S.One
    for factor in Mul.make_args(f):
        if isinstance(factor, exp):
            num *= factor
            continue

        base, exponent = factor.as_base_exp()
        if exponent.is_negative:
            den *= base**(-exponent)
        else:
            num *= factor
    return num, den


def _match_numerator(num, den, x):
    """Return ``(coefficient, p, den)`` for ``coefficient*x**p/den``.

    ``None`` is returned when the numerator is not a pure ``x**p``
    (up to a coefficient).  Pure powers of ``x`` in the denominator are
    moved to the numerator by adjusting ``p``.
    """
    coefficient, rest = num.as_coeff_Mul()
    if rest == 1:
        p = S.Zero
    elif rest == x:
        p = S.One
    elif rest.is_Pow and rest.base == x:
        p = rest.exp
    else:
        return None

    rest_den = S.One
    for factor in Mul.make_args(den):
        base, exponent = factor.as_base_exp()
        if base == x:
            p -= exponent
        else:
            rest_den *= factor
    return coefficient, p, rest_den


def bose_fermi_definite(f, x):
    """Evaluate ``Integral(f, (x, 0, oo))`` for a Bose-Fermi integrand.

    Returns ``(result, cond)`` in the same way as
    :func:`sympy.integrals.meijerint.meijerint_definite`, or ``None`` when
    ``f`` is not of the supported form or when the integral diverges.

    Examples
    ========

    >>> from sympy import exp, integrate, oo, symbols
    >>> x = symbols('x', positive=True)
    >>> integrate(x**3/(exp(x) - 1), (x, 0, oo))
    pi**4/15
    """
    num, den = _split_num_den(f, x)
    matched = _match_numerator(num, den, x)
    if matched is None:
        return None

    coefficient, p, den = matched

    den_match = _match_denominator(den, x)
    if den_match is None:
        from sympy.simplify.powsimp import powsimp
        den_match = _match_denominator(powsimp(den), x)

    if den_match is None:
        return None

    a, b, sign, scale = den_match
    if (a.is_extended_real is False or b.is_extended_real is False
            or p.is_extended_real is False):
        # Comparisons such as a > 0 raise for known non-real parameters.
        return None

    cond = And(a > 0, p > -1)
    if sign is S.NegativeOne:
        cond = And(cond, b >= 0, Or(b > 0, p > 0))
    if cond is S.false:
        return None

    prefactor = coefficient*scale*gamma(p + 1)/a**(p + 1)
    if sign is S.One:
        # fermions: 1/(e^(a*x+b) + 1)
        if b == 0:
            special = dirichlet_eta(p + 1)
        elif p == 0:
            special = log(1 + exp(-b))
        else:
            special = -polylog(p + 1, -exp(-b))
    else:
        # bosons: 1/(e^(a*x+b) - 1)
        if b == 0:
            special = zeta(p + 1)
        elif p == 0:
            special = -log(1 - exp(-b))
        else:
            special = polylog(p + 1, exp(-b))

    return prefactor*special, cond
