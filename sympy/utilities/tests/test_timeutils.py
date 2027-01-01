"""Tests for simple tools for timing functions' execution. """
from __future__ import annotations

import io
from contextlib import redirect_stdout

from sympy.utilities import timeutils
from sympy.utilities.timeutils import timed, timethis


def test_timed():
    result = timed(lambda: 1 + 1, limit=100000)
    assert result[0] == 100000 and result[3] == "ns", str(result)

    result = timed("1 + 1", limit=100000)
    assert result[0] == 100000 and result[3] == "ns"


def test_timethis():
    name = "test_timethis"
    timeutils._do_timings.add(name)

    try:
        @timethis(name)
        def sample_func(x):
            return x + 1

        output = io.StringIO()

        with redirect_stdout(output):
            result = sample_func(2)

        assert result == 3
        assert "sample_func" in output.getvalue()

    finally:
        timeutils._do_timings.discard(name)
