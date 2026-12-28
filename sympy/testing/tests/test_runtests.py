from __future__ import annotations

from contextlib import redirect_stdout
from io import StringIO
import os
from doctest import ELLIPSIS, NORMALIZE_WHITESPACE
from unittest.mock import patch

import sympy.utilities.misc as misc
from sympy.testing.runtests import (
    PyTestReporter,
    SymPyOutputChecker,
    convert_to_native_paths,
)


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


class _EncodedStringIO(StringIO):
    encoding = "utf-8"


def _get_hash_randomization_line(hash_randomization, env_seed):
    reporter = PyTestReporter(colors=False)
    buf = _EncodedStringIO()
    env = {} if env_seed is None else {"PYTHONHASHSEED": env_seed}
    with patch.object(misc, "HASH_RANDOMIZATION", hash_randomization):
        with patch.dict(os.environ, env, clear=True):
            with redirect_stdout(buf):
                reporter.start()
    for line in buf.getvalue().splitlines():
        if line.startswith("hash randomization:"):
            return line
    raise AssertionError("hash randomization line not found")


def test_hash_randomization_reporting():
    assert (
        _get_hash_randomization_line(True, None)
        == "hash randomization: on (unknown seed)"
    )
    assert (
        _get_hash_randomization_line(True, "0")
        == "hash randomization: on (unknown seed)"
    )
    assert (
        _get_hash_randomization_line(True, "42")
        == "hash randomization: on (PYTHONHASHSEED=42)"
    )
    assert (
        _get_hash_randomization_line(True, "random")
        == "hash randomization: on (PYTHONHASHSEED=random)"
    )
    assert _get_hash_randomization_line(False, "0") == "hash randomization: off"
    assert _get_hash_randomization_line(False, None) == "hash randomization: off"
