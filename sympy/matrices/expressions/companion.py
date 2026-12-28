from __future__ import annotations
from sympy.core.singleton import S
from sympy.core.sorting import default_sort_key
from sympy.core.symbol import Dummy
from sympy.core.sympify import _sympify
from sympy.polys.polyerrors import CoercionFailed, DomainError, GeneratorsError
from sympy.polys.polytools import Poly

from .matexpr import MatrixElement, MatrixExpr


class CompanionMatrix(MatrixExpr):
    """A symbolic companion matrix of a polynomial.

    Examples
    ========

    >>> from sympy import Poly, Symbol, symbols
    >>> from sympy.matrices.expressions import CompanionMatrix
    >>> x = Symbol('x')
    >>> c0, c1, c2, c3, c4 = symbols('c0:5')
    >>> p = Poly(c0 + c1*x + c2*x**2 + c3*x**3 + c4*x**4 + x**5, x)
    >>> CompanionMatrix(p)
    CompanionMatrix(Poly(x**5 + c4*x**4 + c3*x**3 + c2*x**2 + c1*x + c0,
    x, domain='ZZ[c0,c1,c2,c3,c4]'))
    """
    def __new__(cls, poly):
        poly = _sympify(poly)
        if not isinstance(poly, Poly):
            raise ValueError("{} must be a Poly instance.".format(poly))
        if not poly.is_monic:
            raise ValueError("{} must be a monic polynomial.".format(poly))
        if not poly.is_univariate:
            raise ValueError(
                "{} must be a univariate polynomial.".format(poly))
        if not poly.degree() >= 1:
            raise ValueError(
                "{} must have degree not less than 1.".format(poly))

        return super().__new__(cls, poly)


    @property
    def shape(self):
        poly = self.args[0]
        size = poly.degree()
        return size, size


    def _entry(self, i, j, **kwargs):
        i, j = _sympify(i), _sympify(j)
        if i.is_Integer and j.is_Integer:
            if j == self.cols - 1:
                return -self.args[0].all_coeffs()[-1 - int(i)]
            elif i == j + 1:
                return S.One
            return S.Zero
        return MatrixElement(self, i, j)

    def _eval_subs(self, old, new):
        poly = self.args[0]
        if old == poly:
            return self.func(new)
        if old == poly.gen:
            return self
        if old.is_Symbol and old not in poly.free_symbols:
            return self
        coeffs = poly.all_coeffs()
        new_coeffs = [coeffs[0]] + [c.subs(old, new) for c in coeffs[1:]]
        if new_coeffs == coeffs:
            return self
        gen = Dummy() if any(poly.gen in c.free_symbols for c in new_coeffs[1:]) else poly.gen
        try:
            new_poly = poly.__class__(new_coeffs, gen, domain=poly.domain)
        except (CoercionFailed, DomainError, GeneratorsError):
            new_poly = None
            ground = poly.domain.domain if poly.domain.is_Composite else poly.domain
            if ground.is_FiniteField:
                syms = sorted(
                    {s for c in new_coeffs[1:] for s in getattr(c, 'free_symbols', ())},
                    key=default_sort_key,
                )
                if not syms:
                    candidates = (ground,)
                elif poly.domain.is_Frac:
                    candidates = (ground.frac_field(*syms),)
                else:
                    candidates = (ground.poly_ring(*syms), ground.frac_field(*syms))
                for domain in candidates:
                    try:
                        new_poly = poly.__class__(new_coeffs, gen, domain=domain)
                        break
                    except (CoercionFailed, DomainError, GeneratorsError):
                        pass
            if new_poly is None:
                new_poly = poly.__class__(new_coeffs, gen)
        return self.func(new_poly)


    def as_explicit(self):
        from sympy.matrices.immutable import ImmutableDenseMatrix
        return ImmutableDenseMatrix.companion(self.args[0])
