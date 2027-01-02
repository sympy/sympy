"""Tests for simple tools for timing functions' execution. """
from __future__ import annotations

import io
import timeit
from contextlib import redirect_stdout
from unittest import mock

from sympy.utilities import timeutils
from sympy.utilities.timeutils import timed, timethis


def test_timed():
    result = timed(lambda: 1 + 1, limit=100000)
    assert result[0] == 100000 and result[3] == "ns", str(result)

    result = timed("1 + 1", limit=100000)
    assert result[0] == 100000 and result[3] == "ns"


def test_timed_units():
    cases = [
        (0.0, 0.0, "ns"),
        (2e-10, 0.2, "ns"),
        (1e-6, 1.0, "\N{GREEK SMALL LETTER MU}s"),
        (1e-3, 1.0, "ms"),
        (999.0, 999.0, "s"),
        (1000.0, 1000.0, "s"),
        (2000.0, 2000.0, "s"),
        (1e6, 1e6, "s"),
        (1e12, 1e12, "s"),
    ]
    for duration, expected_scaled, expected_unit in cases:
        class FixedTimer:
            def __init__(self, *args, **kwargs):
                pass

            def timeit(self, number):
                return duration * number

            def repeat(self, repeat, number):
                return [duration * number] * repeat

        with mock.patch.object(timeit, "Timer", FixedTimer):
            result = timed(lambda: None, limit=1)
        assert result[1] == duration
        assert abs(result[2] - expected_scaled) < 1e-12 * max(1.0, expected_scaled)
        assert result[3] == expected_unit, (duration, result)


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
