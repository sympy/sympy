from __future__ import annotations

from sympy.core import Integer
from sympy.sets.ordinals import Ordinal, OrdinalOmega, OrdinalZero, OmegaPower, ord0, omega
from sympy.testing.pytest import raises


def test_addition_with_integers():
    assert 3 + Ordinal(OmegaPower(5, 3)) == Ordinal(OmegaPower(5, 3))
    assert Ordinal(OmegaPower(5, 3))+3 == Ordinal(OmegaPower(5, 3), OmegaPower(0, 3))
    assert Ordinal(OmegaPower(5, 3), OmegaPower(0, 2))+3 == \
        Ordinal(OmegaPower(5, 3), OmegaPower(0, 5))


def test_addition_with_ordinals():
    assert Ordinal(OmegaPower(5, 3), OmegaPower(3, 2)) + Ordinal(OmegaPower(3, 3)) == \
        Ordinal(OmegaPower(5, 3), OmegaPower(3, 5))
    assert Ordinal(OmegaPower(5, 3), OmegaPower(3, 2)) + Ordinal(OmegaPower(4, 2)) == \
        Ordinal(OmegaPower(5, 3), OmegaPower(4, 2))
    assert Ordinal(OmegaPower(omega, 2), OmegaPower(3, 2)) + Ordinal(OmegaPower(4, 2)) == \
        Ordinal(OmegaPower(omega, 2), OmegaPower(4, 2))

def test_comparison():
    assert Ordinal(OmegaPower(5, 3)) > Ordinal(OmegaPower(4, 3), OmegaPower(2, 1))
    assert Ordinal(OmegaPower(5, 3), OmegaPower(3, 2)) < Ordinal(OmegaPower(5, 4))
    assert Ordinal(OmegaPower(5, 4)) < Ordinal(OmegaPower(5, 5), OmegaPower(4, 1))

    assert Ordinal(OmegaPower(5, 3), OmegaPower(3, 2)) == \
        Ordinal(OmegaPower(5, 3), OmegaPower(3, 2))
    assert not Ordinal(OmegaPower(5, 3), OmegaPower(3, 2)) == Ordinal(OmegaPower(5, 3))
    assert Ordinal(OmegaPower(omega, 3)) > Ordinal(OmegaPower(5, 3))

def test_multiplication_with_integers():
    w = omega
    assert 3*w == w
    assert w*9 == Ordinal(OmegaPower(1, 9))

def test_multiplication():
    w = omega
    assert w*(w + 1) == w*w + w
    assert (w + 1)*(w + 1) ==  w*w + w + 1
    assert w*1 == w
    assert 1*w == w
    assert w*ord0 == ord0
    assert ord0*w == ord0
    assert w**w == w * w**w
    assert (w**w)*w*w == w**(w + 2)

def test_exponentiation():
    w = omega
    assert ord0**ord0 == Ordinal(OmegaPower(0, 1))
    assert 1**w == Ordinal(OmegaPower(0, 1))
    assert 2**(w**w+w**2+w*3+4) == w**w**w * w**w * w**3 * 16
    assert (w**w*2+1)**w == w**(w**2)
    assert (w**2*3+2)**3==(w**2*3+2)*(w**2*3+2)*(w**2*3+2)
    assert w**2 == w*w
    assert w**3 == w*w*w
    assert w**(w + 1) == Ordinal(OmegaPower(omega + 1, 1))
    assert (w**w)*(w**w) == w**(w*2)

def test_compare_not_instance():
    w = OmegaPower(omega + 1, 1)
    assert(not (w is None))
    assert(not (w < 5))
    raises(TypeError, lambda: w < 6.66)

def test_omega_power_comparisons():
    a = OmegaPower(1, 1)
    b = OmegaPower(0, 5)
    c = OmegaPower(1, 2)

    assert a >= b
    assert a > b
    assert not (a <= b)
    assert not (a < b)

    assert b <= a
    assert b < a
    assert not (b >= a)
    assert not (b > a)

    assert a <= c
    assert a < c
    assert c >= a
    assert c > a

    assert a >= OmegaPower(1, 1)
    assert a <= OmegaPower(1, 1)
    assert not (a > OmegaPower(1, 1))
    assert not (a < OmegaPower(1, 1))

    assert b >= 5
    assert b <= 5
    assert not (b > 5)
    assert not (b < 5)
    assert 5 <= b
    assert 5 >= b
    assert a >= Integer(5)
    assert Integer(5) < a

    for bad in (-1, 6.66, "x"):
        raises(TypeError, lambda: b < bad)
        raises(TypeError, lambda: b <= bad)
        raises(TypeError, lambda: b > bad)
        raises(TypeError, lambda: b >= bad)

def test_omega_power_comparisons_with_zero():
    power = OmegaPower(0, 1)
    for zero in (0, Integer(0)):
        assert (power < zero) is False
        assert (power <= zero) is False
        assert power > zero
        assert power >= zero
        assert power != zero
        assert zero < power
        assert zero <= power

def test_is_successor():
    w = Ordinal(OmegaPower(5, 1))
    assert not w.is_successor_ordinal

def test_atomic_classes():
    raises(TypeError, lambda: OrdinalZero(OmegaPower(0,1)))
    raises(TypeError, lambda: OrdinalOmega(OmegaPower(0,1)))

def test_ordinal():
    assert Ordinal() is ord0

def test_ordinal_canonical():
    assert raises(ValueError, lambda: Ordinal(OmegaPower(0, 3), OmegaPower(0, 2)))
    assert raises(ValueError, lambda: Ordinal(OmegaPower(0, 1), OmegaPower(1, 1)))

def test_31288_f10():
    if omega == 1 + omega:
        assert hash(omega) == hash(1 + omega)
