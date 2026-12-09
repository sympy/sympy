"""Static type checks for pi_hex_digits(). mypy checks them; they never execute."""
from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from typing_extensions import assert_type

    from sympy import Integer
    from sympy.ntheory.bbp_pi import pi_hex_digits

    class Index:
        def __index__(self) -> int: ...

    assert_type(pi_hex_digits(0, Integer(3)), str)
    assert_type(pi_hex_digits(0, Index()), str)
