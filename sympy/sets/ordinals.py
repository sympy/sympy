from __future__ import annotations

from typing import cast

from sympy.core import Basic, Integer, S


class OmegaPower(Basic):
    """
    Represents ordinal exponential and multiplication terms one of the
    building blocks of the :class:`Ordinal` class.
    In ``OmegaPower(a, b)``, ``a`` represents exponent and ``b`` represents multiplicity.
    """
    args: tuple[Ordinal, Integer]

    def __new__(cls, a: Ordinal | Integer | int, b: Integer | int):
        if isinstance(b, int):
            b = Integer(b)
        if not isinstance(b, Integer) or b <= 0:
            raise TypeError("multiplicity must be a positive integer")

        if not isinstance(a, Ordinal):
            a = Ordinal.convert(a)

        return Basic.__new__(cls, a, b)

    @property
    def exp(self) -> Ordinal:
        return self.args[0]

    @property
    def mult(self) -> Integer:
        return self.args[1]

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, OmegaPower):
            if not isinstance(other, (Integer, int)):
                return NotImplemented
            if other == 0:
                return False
            other = OmegaPower(0, other)
        return self.args == other.args

    def __hash__(self) -> int:
        return Basic.__hash__(self)

    def __lt__(self, other: OmegaPower | Integer | int) -> bool:
        if not isinstance(other, OmegaPower):
            if isinstance(other, (Integer, int)) and other == 0:
                return False
            try:
                other = OmegaPower(0, other)
            except TypeError:
                return NotImplemented
        if self.exp == other.exp:
            return bool(self.mult < other.mult)
        else:
            return bool(self.exp < other.exp)

    def __le__(self, other: OmegaPower | Integer | int) -> bool:
        lt = self.__lt__(other)
        if lt is NotImplemented:
            return NotImplemented
        return lt or self == other

    def __gt__(self, other: OmegaPower | Integer | int) -> bool:
        le = self.__le__(other)
        if le is NotImplemented:
            return NotImplemented
        return not le

    def __ge__(self, other: OmegaPower | Integer | int) -> bool:
        lt = self.__lt__(other)
        if lt is NotImplemented:
            return NotImplemented
        return not lt


class Ordinal(Basic):
    """
    Represents ordinals in Cantor normal form.

    Internally, this class is just a list of instances of OmegaPower.

    Examples
    ========
    >>> from sympy import Ordinal, OmegaPower
    >>> from sympy.sets.ordinals import omega
    >>> w = omega
    >>> w.is_limit_ordinal
    True
    >>> Ordinal(OmegaPower(w + 1, 1), OmegaPower(3, 2))
    w**(w + 1) + w**3*2
    >>> 3 + w
    w
    >>> (w + 1) * w
    w**2

    References
    ==========

    .. [1] https://en.wikipedia.org/wiki/Ordinal_arithmetic
    """
    args: tuple[OmegaPower, ...]

    def __new__(cls, *terms: OmegaPower):
        if len(terms) == 0 and cls is Ordinal:
            return ord0

        obj = super().__new__(cls, *terms)
        powers = [i.exp for i in obj.args]
        if not all(powers[i] > powers[i+1] for i in range(len(powers) - 1)):
            raise ValueError("powers must be in decreasing order")
        return obj

    @property
    def terms(self) -> tuple[OmegaPower, ...]:
        return self.args

    @property
    def leading_term(self) -> OmegaPower:
        return self.terms[0]

    @property
    def trailing_term(self) -> OmegaPower:
        return self.terms[-1]

    @property
    def is_successor_ordinal(self) -> bool:
        try:
            return self.trailing_term.exp == ord0
        except ValueError:
            return False

    @property
    def is_limit_ordinal(self) -> bool:
        try:
            return not self.trailing_term.exp == ord0
        except ValueError:
            return False

    @property
    def degree(self) -> Ordinal:
        return self.leading_term.exp

    @classmethod
    def convert(cls, integer_value: Integer | int) -> Ordinal:
        if integer_value == 0:
            return ord0
        return Ordinal(OmegaPower(ord0, integer_value))

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Ordinal):
            if not isinstance(other, (Integer, int)):
                return NotImplemented
            other = Ordinal.convert(other)

        return self.terms == other.terms

    def __hash__(self) -> int:
        return hash(self.args)

    def __lt__(self, other: Ordinal | Integer | int) -> bool:
        if not isinstance(other, Ordinal):
            try:
                other = Ordinal.convert(other)
            except TypeError:
                return NotImplemented
        for term_self, term_other in zip(self.terms, other.terms):
            if term_self != term_other:
                return term_self < term_other
        return len(self.terms) < len(other.terms)

    def __le__(self, other: Ordinal | Integer | int) -> bool:
        return (self == other or self < other)

    def __gt__(self, other: Ordinal | Integer | int) -> bool:
        return not self <= other

    def __ge__(self, other: Ordinal | Integer | int) -> bool:
        return not self < other

    def __add__(self, other: Ordinal | Integer | int) -> Ordinal:
        if not isinstance(other, Ordinal):
            try:
                other = Ordinal.convert(other)
            except TypeError:
                return NotImplemented
        if other == ord0:
            return self
        a_terms = list(self.terms)
        b_terms = list(other.terms)
        r = len(a_terms) - 1
        b_exp = other.degree
        while r >= 0 and a_terms[r].exp < b_exp:
            r -= 1
        if r < 0:
            terms = b_terms
        elif a_terms[r].exp == b_exp:
            sum_term = OmegaPower(b_exp, a_terms[r].mult + other.leading_term.mult)
            terms = a_terms[:r] + [sum_term] + b_terms[1:]
        else:
            terms = a_terms[:r+1] + b_terms
        return Ordinal(*terms)

    def __radd__(self, other: Ordinal | Integer | int) -> Ordinal:
        if not isinstance(other, Ordinal):
            try:
                other = Ordinal.convert(other)
            except TypeError:
                return NotImplemented
        return other + self

    def __mul__(self, other: Ordinal | Integer | int) -> Ordinal:
        if not isinstance(other, Ordinal):
            try:
                other = Ordinal.convert(other)
            except TypeError:
                return NotImplemented
        if ord0 in (self, other):
            return ord0
        a_exp = self.degree
        a_mult = self.leading_term.mult
        summation = []
        if other.is_limit_ordinal:
            for arg in other.terms:
                summation.append(OmegaPower(a_exp + arg.exp, arg.mult))

        else:
            for arg in other.terms[:-1]:
                summation.append(OmegaPower(a_exp + arg.exp, arg.mult))
            b_mult = other.trailing_term.mult
            summation.append(OmegaPower(a_exp, a_mult*b_mult))
            summation += list(self.terms[1:])
        return Ordinal(*summation)

    def __rmul__(self, other: Ordinal | Integer | int) -> Ordinal:
        if not isinstance(other, Ordinal):
            try:
                other = Ordinal.convert(other)
            except TypeError:
                return NotImplemented
        return other * self

    def _pow(self, other: Ordinal) -> Ordinal:
        if other == ord0:
            return Ordinal.convert(1)
        if self == ord0:
            return ord0
        if self == Ordinal.convert(1):
            return self

        if other.is_limit_ordinal:
            infinite_terms = other.terms
            finite_part = Integer(0)
        else:
            infinite_terms = other.terms[:-1]
            finite_part = other.trailing_term.mult

        # finite self to arbitrary other
        if self.degree == ord0:
            exponent_terms = []
            for term in infinite_terms:
                if term.exp >= omega:
                    exponent_terms.append(term)
                else:
                    exponent_terms.append(
                        OmegaPower(
                            term.exp.leading_term.mult - 1,
                            term.mult,
                            )
                        )
            new_degree = Ordinal(*exponent_terms)
            if finite_part == ord0:
                mult: Integer = S.One
            else:
                mult = cast(Integer, self.leading_term.mult ** finite_part)
            return Ordinal(OmegaPower(new_degree, mult))

        # infinite self to limit ordinal other
        if other.is_limit_ordinal:
            return Ordinal(OmegaPower(self.degree*other,1))

        # infinite self to successor ordinal
        # other = beta + m
        m = other.trailing_term.mult
        beta = Ordinal(*other.terms[:-1])
        first_term = Ordinal(OmegaPower(self.degree*(beta + (m-1)),1))
        if self.is_limit_ordinal:
            return first_term * self
        else:
            # self = alpha + k
            k = self.trailing_term.mult
            alpha = Ordinal(*self.terms[:-1])
            out = first_term*alpha
            for i in reversed(range(m-1)):
                out += Ordinal(OmegaPower(self.degree*(beta + i),1))*alpha*k
            out += Ordinal(OmegaPower(self.degree*beta,k))
            return out

    def __pow__(self, other: Ordinal | Integer | int) -> Ordinal:
        if not isinstance(other, Ordinal):
            try:
                other = Ordinal.convert(other)
            except TypeError:
                return NotImplemented
        return self._pow(other)

    def __rpow__(self, other: Ordinal | Integer | int) -> Ordinal:
        if not isinstance(other, Ordinal):
            try:
                other = Ordinal.convert(other)
            except TypeError:
                return NotImplemented
        return other._pow(self)


class OrdinalZero(Ordinal):
    """The ordinal zero.

    OrdinalZero can be imported as ``ord0``.
    """
    def __new__(cls):
        return Ordinal.__new__(cls)

    @property
    def leading_term(self) -> OmegaPower:
        raise ValueError("OrdinalZero has no leading term")

    @property
    def trailing_term(self) -> OmegaPower:
        raise ValueError("OrdinalZero has no trailing term")


def OrdinalOmega():
    """The ordinal omega which forms the base of all ordinals in cantor normal form.

    OrdinalOmega can be imported as ``w``.

    Examples
    ========

    >>> from sympy.sets.ordinals import w
    >>> w + w
    w*2
    """
    return Ordinal(OmegaPower(1, 1))


ord0 = OrdinalZero()
w = OrdinalOmega()
omega = w
