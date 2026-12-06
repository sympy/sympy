"""For reading in DIMACS file format

www.cs.ubc.ca/~hoos/SATLIB/Benchmarks/SAT/satformat.ps

"""
from __future__ import annotations

from sympy.core import Symbol
from sympy.logic.boolalg import And, Or
import re
from pathlib import Path


def load(s):
    """Loads a boolean expression from a string.

    Examples
    ========

    >>> from sympy.logic.utilities.dimacs import load
    >>> load('1')
    cnf_1
    >>> load('1 2')
    cnf_1 | cnf_2
    >>> load('1 \\n 2')
    cnf_1 & cnf_2
    >>> load('1 2 \\n 3')
    cnf_3 & (cnf_1 | cnf_2)
    """
    pStats = re.compile(r'p\s*cnf\s*(\d*)\s*(\d*)')

    int_lines = []
    has_terminator = False
    for line in s.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith('c') or pStats.match(stripped):
            continue
        if stripped.startswith('%'):
            break
        nums = []
        stop = False
        for tok in stripped.split():
            if tok.startswith('%'):
                stop = True
                break
            val = int(tok)
            if val == 0:
                has_terminator = True
            nums.append(val)
        if nums:
            int_lines.append(nums)
        if stop:
            break

    def _to_literal(val):
        sym = Symbol(f"cnf_{abs(val)}")
        return sym if val > 0 else ~sym

    clauses = []
    if has_terminator:
        current = []
        for nums in int_lines:
            for val in nums:
                if val == 0:
                    clauses.append(Or(*current))
                    current = []
                else:
                    current.append(_to_literal(val))
        if current:
            clauses.append(Or(*current))
    else:
        for nums in int_lines:
            clauses.append(Or(*(_to_literal(val) for val in nums)))

    return And(*clauses)


def load_file(location):
    """Loads a boolean expression from a file."""
    s = Path(location).read_text()
    return load(s)
