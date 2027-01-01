from __future__ import annotations

import ast
import os
import traceback
from doctest import ELLIPSIS, NORMALIZE_WHITESPACE

from sympy.testing.runtests import PyTestReporter, SymPyOutputChecker, SymPyTests, convert_to_native_paths


def test_convert_to_native_paths():
    expected = os.path.normcase(os.path.join("sympy", "solvers"))
    paths = [
        "sympy/solvers",
        r"sympy\solvers",
        "./sympy/solvers",
        r".\sympy\solvers",
    ]
    assert set(convert_to_native_paths(paths)) == {expected}


def test_sympy_output_checker_ellipsis():
    checker = SymPyOutputChecker()

    # An ellipsis can hide several floating-point coefficients.
    got = 'Force(0.814, 1.06, 0.162, 0.0633, 0.433, -8.149, -0.374, 0.886)'
    want = 'Force(0.814, ..., -8.149, -0.374, 0.886)'
    assert checker.check_output(want, got, ELLIPSIS)

    # Without ELLIPSIS the output must not match, and an incorrect
    # visible number must not be hidden by the wildcard.
    assert not checker.check_output(want, got, 0)
    assert not checker.check_output(
        'Force(0.814, ..., -8.149, -0.374, 0.999)', got, ELLIPSIS)

    # The standard doctest matcher also normalizes whitespace.
    assert checker.check_output(
        'Force(0.814, ...,\n -8.149, -0.374, 0.886)',
        got, ELLIPSIS | NORMALIZE_WHITESPACE)

    # Approximate float matching without an ellipsis is unchanged.
    assert checker.check_output('0.60000', '0.6000001', 0)
    assert checker.check_output('1.0, 2.0', '1.000001, 2.0', ELLIPSIS)

    # Approximate floats can be surrounded by brackets.
    for left, right in ('()', '[]', '{}'):
        want = f'{left}1.0, 2.0{right}'
        assert checker.check_output(
            want, f'{left}1.000001, 2.000001{right}', ELLIPSIS)
        assert not checker.check_output(
            want, f'{left}1.000001, 2.001{right}', ELLIPSIS)

    # Other single-character separators are accepted as well.
    for sep in '=:/':
        assert checker.check_output(
            f'1.0{sep}2.0', f'1.000001{sep}2.000001', ELLIPSIS)

    # With an ellipsis, visible floats must match exactly.
    assert not checker.check_output(
        'f(1.0, ..., 2.0)', 'f(1.000001, x, 2.0)', ELLIPSIS)


def test_enhance_asserts_preserves_line_numbers():
    source = (
        "def f():\n"
        "    x = 1\n"
        "    assert x == 1\n"
        "    assert (\n"
        "        x == 2\n"
        "    )\n"
        "    assert 1 / 0 == 1\n"
    )
    runner = SymPyTests(PyTestReporter())
    tree = runner._enhance_asserts(source)
    assigns = [n for n in ast.walk(tree) if isinstance(n, ast.Assign)]
    asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert [(a.lineno, a.end_lineno) for a in assigns] == [(2, 2), (3, 3), (4, 6), (7, 7)]
    assert [(a.lineno, a.end_lineno) for a in asserts] == [(3, 3), (4, 6), (7, 7)]

    ns = {}
    exec(compile(tree, "fake_test.py", "exec"), ns)
    try:
        ns["f"]()
    except AssertionError as exc:
        tb = traceback.extract_tb(exc.__traceback__)
        assert tb[-1].lineno == 4
        assert "1 ==\n2" in str(exc) or "1 \n==\n2" in str(exc)
    else:
        raise AssertionError("Expected AssertionError")
