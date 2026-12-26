"""Static type checks for the mpmath compatibility imports."""
from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mpmath.ctx_mp_python import _mpc, _mpf
    from typing_extensions import assert_type

    from sympy.external.mpmath import mpc, mpf

    def check_mpmath_types(complex_value: mpc, real_value: mpf) -> None:
        assert_type(complex_value, _mpc)
        assert_type(real_value, _mpf)
