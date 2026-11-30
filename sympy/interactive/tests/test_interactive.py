from __future__ import annotations
from sympy.interactive.session import int_to_Integer


def test_int_to_Integer():
    assert int_to_Integer("1 + 2.2 + 0x3 + 40") == \
        'Integer(1) + 2.2 + Integer(0x3) + Integer(40)'
    assert int_to_Integer("0b101") == 'Integer(0b101)'
    assert int_to_Integer("ab1 + 1 + '1 + 2'") == "ab1 + Integer(1) + '1 + 2'"
    assert int_to_Integer("(2 + \n3)") == '(Integer(2) + \nInteger(3))'
    assert int_to_Integer("2 + 2.0 + 2j + 2e-10") == 'Integer(2) + 2.0 + 2j + 2e-10'
    assert int_to_Integer("x  =  1\n\n\ny = 2   # 3\n") == \
        'x  =  Integer(1)\n\n\ny = Integer(2)   # 3\n'
    assert int_to_Integer("1_000 + 10") == 'Integer(1_000) + Integer(10)'


def test_guess_forecolor():
    from sympy.interactive.printing import _guess_forecolor
    # Existing behaviour based on the IPython ``colors`` setting is preserved.
    assert _guess_forecolor('lightbg') == 'Black'
    assert _guess_forecolor('linux') == 'White'
    assert _guess_forecolor('neutral') == 'Gray'
    assert _guess_forecolor(None) == 'Gray'

    # A dark background (e.g. a black qtconsole) must yield a light
    # foreground so the LaTeX output stays readable (issue #10655).
    assert _guess_forecolor('neutral', backcolor='Black') == 'White'
    assert _guess_forecolor('lightbg', backcolor='black') == 'White'
    assert _guess_forecolor('linux', backcolor='DarkGray') == 'White'
    # A light/transparent background keeps the color-based guess.
    assert _guess_forecolor('lightbg', backcolor='White') == 'Black'
    assert _guess_forecolor('linux', backcolor='Transparent') == 'White'
