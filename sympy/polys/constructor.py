"""Tools for constructing domains for expressions. """
from __future__ import annotations
from math import exp as mexp, lgamma, log, prod
from typing import TYPE_CHECKING, overload

from sympy.core import S, sympify
from sympy.core.evalf import pure_complex
from sympy.core.function import _mexpand
from sympy.core.power import Pow
from sympy.core.sorting import ordered
from sympy.core.traversal import preorder_traversal
from sympy.polys.domains import ZZ, QQ, ZZ_I, QQ_I, EX
from sympy.polys.domains.complexfield import ComplexField
from sympy.polys.domains.realfield import RealField
from sympy.polys.polyoptions import build_options
from sympy.polys.polyutils import parallel_dict_from_basic, _not_a_coeff
from sympy.utilities import public

if TYPE_CHECKING:
    from typing import Any, Iterable, TypeVar
    from sympy.core.expr import Expr
    from sympy.external.gmpy import MPZ, MPQ
    from sympy.external.mpmath import mpf, mpc
    from sympy.polys.domains.algebraicfield import AlgebraicField, Alg
    from sympy.polys.domains.expressiondomain import ExpressionDomain
    from sympy.polys.domains.fractionfield import FractionField
    from sympy.polys.domains.gaussiandomains import (
        GaussianInteger, GaussianIntegerRing, GaussianRational, GaussianRationalField)
    from sympy.polys.domains.integerring import IntegerRing
    from sympy.polys.domains.polynomialring import PolynomialRing
    from sympy.polys.domains.rationalfield import RationalField
    from sympy.polys.fields import FracElement
    from sympy.polys.rings import PolyElement

    _K = TypeVar('_K')
    _V = TypeVar('_V', bound='Expr | complex')

    _ConstructedElement = (
          tuple[IntegerRing, MPZ]
        | tuple[RationalField, MPQ]
        | tuple[GaussianIntegerRing, GaussianInteger]
        | tuple[GaussianRationalField, GaussianRational]
        | tuple[RealField, mpf]
        | tuple[ComplexField, mpc]
        | tuple[AlgebraicField, Alg]
        | tuple[PolynomialRing[MPZ], PolyElement[MPZ]]
        | tuple[PolynomialRing[MPQ], PolyElement[MPQ]]
        | tuple[PolynomialRing[GaussianInteger], PolyElement[GaussianInteger]]
        | tuple[PolynomialRing[GaussianRational], PolyElement[GaussianRational]]
        | tuple[PolynomialRing[mpf], PolyElement[mpf]]
        | tuple[PolynomialRing[mpc], PolyElement[mpc]]
        | tuple[FractionField[MPZ], FracElement[MPZ]]
        | tuple[FractionField[MPQ], FracElement[MPQ]]
        | tuple[FractionField[GaussianInteger], FracElement[GaussianInteger]]
        | tuple[FractionField[GaussianRational], FracElement[GaussianRational]]
        | tuple[FractionField[mpf], FracElement[mpf]]
        | tuple[FractionField[mpc], FracElement[mpc]]
        | tuple[ExpressionDomain, ExpressionDomain.Expression]
    )

    _ConstructedList = (
          tuple[IntegerRing, list[MPZ]]
        | tuple[RationalField, list[MPQ]]
        | tuple[GaussianIntegerRing, list[GaussianInteger]]
        | tuple[GaussianRationalField, list[GaussianRational]]
        | tuple[RealField, list[mpf]]
        | tuple[ComplexField, list[mpc]]
        | tuple[AlgebraicField, list[Alg]]
        | tuple[PolynomialRing[MPZ], list[PolyElement[MPZ]]]
        | tuple[PolynomialRing[MPQ], list[PolyElement[MPQ]]]
        | tuple[PolynomialRing[GaussianInteger], list[PolyElement[GaussianInteger]]]
        | tuple[PolynomialRing[GaussianRational], list[PolyElement[GaussianRational]]]
        | tuple[PolynomialRing[mpf], list[PolyElement[mpf]]]
        | tuple[PolynomialRing[mpc], list[PolyElement[mpc]]]
        | tuple[FractionField[MPZ], list[FracElement[MPZ]]]
        | tuple[FractionField[MPQ], list[FracElement[MPQ]]]
        | tuple[FractionField[GaussianInteger], list[FracElement[GaussianInteger]]]
        | tuple[FractionField[GaussianRational], list[FracElement[GaussianRational]]]
        | tuple[FractionField[mpf], list[FracElement[mpf]]]
        | tuple[FractionField[mpc], list[FracElement[mpc]]]
        | tuple[ExpressionDomain, list[ExpressionDomain.Expression]]
    )

    _ConstructedDict = (
          tuple[IntegerRing, dict[_K, MPZ]]
        | tuple[RationalField, dict[_K, MPQ]]
        | tuple[GaussianIntegerRing, dict[_K, GaussianInteger]]
        | tuple[GaussianRationalField, dict[_K, GaussianRational]]
        | tuple[RealField, dict[_K, mpf]]
        | tuple[ComplexField, dict[_K, mpc]]
        | tuple[AlgebraicField, dict[_K, Alg]]
        | tuple[PolynomialRing[MPZ], dict[_K, PolyElement[MPZ]]]
        | tuple[PolynomialRing[MPQ], dict[_K, PolyElement[MPQ]]]
        | tuple[PolynomialRing[GaussianInteger], dict[_K, PolyElement[GaussianInteger]]]
        | tuple[PolynomialRing[GaussianRational], dict[_K, PolyElement[GaussianRational]]]
        | tuple[PolynomialRing[mpf], dict[_K, PolyElement[mpf]]]
        | tuple[PolynomialRing[mpc], dict[_K, PolyElement[mpc]]]
        | tuple[FractionField[MPZ], dict[_K, FracElement[MPZ]]]
        | tuple[FractionField[MPQ], dict[_K, FracElement[MPQ]]]
        | tuple[FractionField[GaussianInteger], dict[_K, FracElement[GaussianInteger]]]
        | tuple[FractionField[GaussianRational], dict[_K, FracElement[GaussianRational]]]
        | tuple[FractionField[mpf], dict[_K, FracElement[mpf]]]
        | tuple[FractionField[mpc], dict[_K, FracElement[mpc]]]
        | tuple[ExpressionDomain, dict[_K, ExpressionDomain.Expression]]
    )


def _collect_algebraic_exts(coeffs):
    """Collect extension atoms using the same Add/Mul split as _construct_algebraic."""
    exts = set()

    def _visit(expr):
        if expr.is_Rational:
            return
        if expr.is_Add or expr.is_Mul:
            for arg in expr.args:
                _visit(arg)
        else:
            exts.add(expr)

    for coeff in coeffs:
        _visit(coeff)
    return exts


def _expand_cost(expr):
    """Estimate log multinomial expansion size for sorting unresolved extensions."""
    from sympy.functions.elementary.complexes import Abs

    def _estimate(node):
        if node.is_Atom:
            return 0.0, 0.0
        if isinstance(node, Abs):
            return _estimate(node.args[0])
        if node.is_Add:
            items = [_estimate(arg) for arg in node.args]
            max_cost = max((c for _, c in items), default=0.0)
            max_t = max((t for t, _ in items), default=0.0)
            if max_t == float('inf'):
                return float('inf'), float('inf')
            log_terms = max_t + log(sum(mexp(t - max_t) for t, _ in items))
            return log_terms, max_cost
        if node.is_Mul:
            items = [_estimate(arg) for arg in node.args]
            max_cost = max((c for _, c in items), default=0.0)
            log_terms = sum(t for t, _ in items)
            return log_terms, max(max_cost, log_terms)
        if isinstance(node, Pow) and node.exp.is_Rational:
            base_terms, base_cost = _estimate(node.base)
            exp = node.exp
            if exp.p > 0 or abs(exp.p) > exp.q:
                n = abs(exp.p) // exp.q
                if n and base_terms > 0.0:
                    if n > 10**15 or base_terms == float('inf'):
                        return float('inf'), float('inf')
                    if base_terms > 40.0:
                        log_terms = n * base_terms - lgamma(n + 1)
                    else:
                        k = mexp(base_terms)
                        log_terms = lgamma(n + k) - lgamma(n + 1) - lgamma(k)
                    return log_terms, max(base_cost, log_terms)
            return base_terms, base_cost
        max_cost = max((_estimate(arg)[1] for arg in node.args), default=0.0)
        return 0.0, max_cost

    return _estimate(expr)[1]


def _is_supported_algebraic(expr, allow_expand=True):
    from sympy.functions.elementary.complexes import conjugate
    from sympy.functions.elementary.exponential import exp
    from sympy.functions.elementary.trigonometric import cos, cot, csc, sec, sin, tan
    from sympy.polys.rootoftools import CRootOf

    def _uses_groebner(node):
        # minimal_polynomial() selects _minpoly_groebner when an
        # AlgebraicNumber occurs anywhere in the extension.
        return any(sub.is_AlgebraicNumber for sub in preorder_traversal(node))

    def _check(node, in_groebner):
        if node.is_Rational or node.is_AlgebraicNumber or node is S.ImaginaryUnit:
            return True
        if node is S.GoldenRatio or node is S.TribonacciConstant:
            return not in_groebner
        if node.is_Add or node.is_Mul:
            return all(_check(arg, in_groebner) for arg in node.args)
        if node.is_Pow:
            base, exponent = node.args
            if _check(base, in_groebner) and _check(exponent, in_groebner):
                return True
            if (in_groebner and allow_expand and exponent.is_Rational
                    and exponent.p > 0 and not exponent.is_Integer):
                # _minpoly_groebner computes (base**exponent.p).expand() before
                # recursively scanning the base of a positive fractional power.
                expanded_base = (base**exponent.p).expand()
                if expanded_base != node and _check(expanded_base, in_groebner):
                    return True
            return False
        if isinstance(node, conjugate):
            # _minpoly_groebner handles conjugate by recursively calling
            # minimal_polynomial() on its argument.
            arg = node.args[0]
            return in_groebner and _check(arg, _uses_groebner(arg))
        if in_groebner:
            return False
        return node.__class__ in (sin, cos, tan, sec, csc, cot, exp, CRootOf)

    in_groebner = _uses_groebner(expr)
    # When _minpoly_groebner is used with conjugate, minimal_polynomial()
    # runs _mexpand() before checking for AlgebraicNumber, which can drop an
    # AlgebraicNumber (e.g. 0*AlgebraicNumber(2)) and switch to compose=True.
    needs_expand_check = expr.is_number and in_groebner and expr.has(conjugate)
    if not needs_expand_check and _check(expr, in_groebner):
        return True
    if allow_expand and expr.is_number:
        expanded = _mexpand(expr, recursive=True)
        return _check(expanded, _uses_groebner(expanded))
    return False


def _construct_simple(coeffs, opt):
    """Handle simple domains, e.g.: ZZ, QQ, RR and algebraic domains. """
    rationals = floats = complexes = algebraics = False
    float_numbers = []
    algebraic_coeffs = []

    if opt.extension is True:
        is_algebraic = lambda coeff: coeff.is_number and coeff.is_algebraic
    else:
        is_algebraic = lambda coeff: False

    for coeff in coeffs:
        if coeff.is_Rational:
            if not coeff.is_Integer:
                rationals = True
        elif coeff.is_Float:
            if algebraics:
                # there are both reals and algebraics -> EX
                return False
            else:
                floats = True
                float_numbers.append(coeff)
        else:
            is_complex = pure_complex(coeff)
            if is_complex:
                complexes = True
                x, y = is_complex
                if _not_a_coeff(x) or _not_a_coeff(y):
                    return False
                if x.is_Rational and y.is_Rational:
                    if not (x.is_Integer and y.is_Integer):
                        rationals = True
                    continue
                else:
                    if algebraics:
                        # there are both algebraics and complex floats -> EX
                        return False
                    floats = True
                    if x.is_Float:
                        float_numbers.append(x)
                    if y.is_Float:
                        float_numbers.append(y)
            elif is_algebraic(coeff):
                if floats:
                    # there are both algebraics and reals -> EX
                    return False
                algebraics = True
                algebraic_coeffs.append(coeff)
            else:
                # this is a composite domain, e.g. ZZ[X], EX
                return None

    # Use the maximum precision of all coefficients for the RR or CC
    # precision
    max_prec = max(c._prec for c in float_numbers) if float_numbers else 53

    if algebraics:
        exts = _collect_algebraic_exts(algebraic_coeffs)
        unresolved = [
            ext for ext in exts
            if not _is_supported_algebraic(ext, allow_expand=False)
        ]
        if unresolved:
            unresolved.sort(key=_expand_cost)
            if not all(_is_supported_algebraic(ext) for ext in unresolved):
                # cannot build algebraic domain; skip composite -> EX
                return False
        domain, result = _construct_algebraic(coeffs, opt)
    else:
        if floats and complexes:
            domain = ComplexField(prec=max_prec)
        elif floats:
            domain = RealField(prec=max_prec)
        elif rationals or opt.field:
            domain = QQ_I if complexes else QQ
        else:
            domain = ZZ_I if complexes else ZZ

        result = [domain.from_sympy(coeff) for coeff in coeffs]

    return domain, result


def _construct_algebraic(coeffs, opt):
    """We know that coefficients are algebraic so construct the extension. """
    from sympy.polys.numberfields import primitive_element

    exts = set()

    def build_trees(args):
        trees = []
        for a in args:
            if a.is_Rational:
                tree = ('Q', QQ.from_sympy(a))
            elif a.is_Add:
                tree = ('+', build_trees(a.args))
            elif a.is_Mul:
                tree = ('*', build_trees(a.args))
            else:
                tree = ('e', a)
                exts.add(a)
            trees.append(tree)
        return trees

    trees = build_trees(coeffs)
    exts = list(ordered(exts))

    g, span, H = primitive_element(exts, ex=True, polys=True)
    root = sum(s*ext for s, ext in zip(span, exts))

    domain, g = QQ.algebraic_field((g, root)), g.rep.to_list()

    exts_dom = [domain.dtype.from_list(h, g, QQ) for h in H]
    exts_map = dict(zip(exts, exts_dom))

    def convert_tree(tree):
        op, args = tree
        if op == 'Q':
            return domain.dtype.from_list([args], g, QQ)
        elif op == '+':
            return sum((convert_tree(a) for a in args), domain.zero)
        elif op == '*':
            return prod(convert_tree(a) for a in args)
        elif op == 'e':
            return exts_map[args]
        else:
            raise RuntimeError

    result = [convert_tree(tree) for tree in trees]

    return domain, result


def _construct_composite(coeffs, opt):
    """Handle composite domains, e.g.: ZZ[X], QQ[X], ZZ(X), QQ(X). """
    numers, denoms = [], []

    for coeff in coeffs:
        numer, denom = coeff.as_numer_denom()

        numers.append(numer)
        denoms.append(denom)

    polys, gens = parallel_dict_from_basic(numers + denoms)  # XXX: sorting
    if not gens:
        return None

    if any(_not_a_coeff(gen) for gen in gens):
        return None

    if opt.composite is None:
        if any(gen.is_number and gen.is_algebraic for gen in gens):
            return None # generators are number-like so lets better use EX

        all_symbols = set()

        for gen in gens:
            symbols = gen.free_symbols

            if all_symbols & symbols:
                return None # there could be algebraic relations between generators
            else:
                all_symbols |= symbols

    n = len(gens)
    k = len(polys)//2

    numers = polys[:k]
    denoms = polys[k:]

    if opt.field:
        fractions = True
    else:
        fractions, zeros = False, (0,)*n

        for denom in denoms:
            if len(denom) > 1 or zeros not in denom:
                fractions = True
                break

    coeffs = set()

    if not fractions:
        for numer, denom in zip(numers, denoms):
            denom = denom[zeros]

            for monom, coeff in numer.items():
                coeff /= denom
                coeffs.add(coeff)
                numer[monom] = coeff
    else:
        for numer, denom in zip(numers, denoms):
            coeffs.update(list(numer.values()))
            coeffs.update(list(denom.values()))

    rationals = floats = complexes = False
    float_numbers = []

    for coeff in coeffs:
        if coeff.is_Rational:
            if not coeff.is_Integer:
                rationals = True
        elif coeff.is_Float:
            floats = True
            float_numbers.append(coeff)
        else:
            is_complex = pure_complex(coeff)
            if is_complex is not None:
                complexes = True
                x, y = is_complex
                if x.is_Rational and y.is_Rational:
                    if not (x.is_Integer and y.is_Integer):
                        rationals = True
                else:
                    floats = True
                    if x.is_Float:
                        float_numbers.append(x)
                    if y.is_Float:
                        float_numbers.append(y)

    max_prec = max(c._prec for c in float_numbers) if float_numbers else 53

    if floats and complexes:
        ground = ComplexField(prec=max_prec)
    elif floats:
        ground = RealField(prec=max_prec)
    elif complexes:
        if rationals:
            ground = QQ_I
        else:
            ground = ZZ_I
    elif rationals:
        ground = QQ
    else:
        ground = ZZ

    result = []

    if not fractions:
        domain = ground.poly_ring(*gens)

        for numer in numers:
            for monom, coeff in numer.items():
                numer[monom] = ground.from_sympy(coeff)

            result.append(domain(numer))
    else:
        domain = ground.frac_field(*gens)

        for numer, denom in zip(numers, denoms):
            for monom, coeff in numer.items():
                numer[monom] = ground.from_sympy(coeff)

            for monom, coeff in denom.items():
                denom[monom] = ground.from_sympy(coeff)

            result.append(domain((numer, denom)))

    return domain, result


def _construct_expression(coeffs, opt):
    """The last resort case, i.e. use the expression domain. """
    domain, result = EX, []

    for coeff in coeffs:
        result.append(domain.from_sympy(coeff))

    return domain, result


@overload
def construct_domain(obj: dict[_K, _V], **args: Any) -> _ConstructedDict[_K]: ...
@overload
def construct_domain(obj: Iterable[Expr | complex], **args: Any) -> _ConstructedList: ...
@overload
def construct_domain(obj: Expr | complex, **args: Any) -> _ConstructedElement: ...

@public
def construct_domain(obj, **args):
    """Construct a minimal domain for a list of expressions.

    Explanation
    ===========

    Given a list of normal SymPy expressions (of type :py:class:`~.Expr`)
    ``construct_domain`` will find a minimal :py:class:`~.Domain` that can
    represent those expressions. The expressions will be converted to elements
    of the domain and both the domain and the domain elements are returned.

    Parameters
    ==========

    obj: list or dict
        The expressions to build a domain for.

    **args: keyword arguments
        Options that affect the choice of domain.

    Returns
    =======

    (K, elements): Domain and list of domain elements
        The domain K that can represent the expressions and the list or dict
        of domain elements representing the same expressions as elements of K.

    Examples
    ========

    Given a list of :py:class:`~.Integer` ``construct_domain`` will return the
    domain :ref:`ZZ` and a list of integers as elements of :ref:`ZZ`.

    >>> from sympy import construct_domain, S
    >>> expressions = [S(2), S(3), S(4)]
    >>> K, elements = construct_domain(expressions)
    >>> K
    ZZ
    >>> elements
    [2, 3, 4]
    >>> type(elements[0])  # doctest: +SKIP
    <class 'int'>
    >>> type(expressions[0])
    <class 'sympy.core.numbers.Integer'>

    If there are any :py:class:`~.Rational` then :ref:`QQ` is returned
    instead.

    >>> construct_domain([S(1)/2, S(3)/4])
    (QQ, [1/2, 3/4])

    If there are symbols then a polynomial ring :ref:`K[x]` is returned.

    >>> from sympy import symbols
    >>> x, y = symbols('x, y')
    >>> construct_domain([2*x + 1, S(3)/4])
    (QQ[x], [2*x + 1, 3/4])
    >>> construct_domain([2*x + 1, y])
    (ZZ[x,y], [2*x + 1, y])

    If any symbols appear with negative powers then a rational function field
    :ref:`K(x)` will be returned.

    >>> construct_domain([y/x, x/(1 - y)])
    (ZZ(x,y), [y/x, -x/(y - 1)])

    Irrational algebraic numbers will result in the :ref:`EX` domain by
    default. The keyword argument ``extension=True`` leads to the construction
    of an algebraic number field :ref:`QQ(a)`.

    >>> from sympy import sqrt
    >>> construct_domain([sqrt(2)])
    (EX, [EX(sqrt(2))])
    >>> construct_domain([sqrt(2)], extension=True)  # doctest: +SKIP
    (QQ<sqrt(2)>, [ANP([1, 0], [1, 0, -2], QQ)])

    See also
    ========

    Domain
    Expr
    """
    opt = build_options(args)

    if hasattr(obj, '__iter__'):
        if isinstance(obj, dict):
            if not obj:
                monoms, coeffs = [], []
            else:
                monoms, coeffs = list(zip(*list(obj.items())))
        else:
            coeffs = obj
    else:
        coeffs = [obj]

    coeffs = list(map(sympify, coeffs))
    result = _construct_simple(coeffs, opt)

    if result is not None:
        if result is not False:
            domain, coeffs = result
        else:
            domain, coeffs = _construct_expression(coeffs, opt)
    else:
        if opt.composite is False:
            result = None
        else:
            result = _construct_composite(coeffs, opt)

        if result is not None:
            domain, coeffs = result
        else:
            domain, coeffs = _construct_expression(coeffs, opt)

    if hasattr(obj, '__iter__'):
        if isinstance(obj, dict):
            return domain, dict(list(zip(monoms, coeffs)))
        else:
            return domain, coeffs
    else:
        return domain, coeffs[0]
