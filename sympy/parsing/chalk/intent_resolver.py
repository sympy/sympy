"""Resolve assignments, questions and mathematical clues together."""

import re

from sympy import Eq, Integral, S, Symbol, solve
from sympy.core.sorting import ordered

from .normalizer import normalize
from .parser import parse_clause


def _resolve(line, target):
    values = {}
    clues = []
    for part in line.split(';'):
        part = ' '.join(part.split())
        if not part:
            continue
        obj = parse_clause(part)
        if isinstance(obj, Eq) and obj.lhs.is_Symbol and not obj.rhs.free_symbols:
            if obj.lhs in values and values[obj.lhs] != obj.rhs:
                return [], f"Found conflicting values for {obj.lhs}"
            values[obj.lhs] = obj.rhs
        else:
            clues.append((part, obj))

    # Resolve chains such as z = y + 1, y = 2 before evaluating z².
    # Leave symbolic cycles and unsolved equations for the solver.
    while values and (target in values or any(not isinstance(o, Eq) for _, o in clues)):
        for i, (_, obj) in enumerate(clues):
            if isinstance(obj, Eq) and obj.lhs.is_Symbol:
                rhs = obj.rhs.subs(values)
                if not rhs.free_symbols:
                    if obj.lhs in values and values[obj.lhs] != rhs:
                        return [], f"Found conflicting values for {obj.lhs}"
                    values[obj.lhs] = rhs
                    clues.pop(i)
                    break
        else:
            break

    if not clues:
        if not values:
            raise ValueError("Please include an expression or equation.")
        if target is None and len(values) == 1:
            target = next(iter(values))
        if target is None:
            return values, "Collected the given values"
        if target not in values:
            raise ValueError(f"Please include a clue about {target}.")
        return [values[target]], f"Found {target} = {values[target]}"

    prefix = ''
    if values:
        prefix = 'Substituted ' + ', '.join(
            f'{s} = {values[s]}' for s in ordered(values)) + ', then '
    objects = [obj.subs(values) for _, obj in clues]
    description = ', '.join(part for part, _ in clues)
    if all(isinstance(obj, Eq) for _, obj in clues):
        if S.false in objects:
            return [], prefix + "found inconsistent equations"
        equations = [obj for obj in objects if obj != S.true]
        if not equations:
            return S.true, prefix + "verified the equations"
        symbols = set().union(*(eq.free_symbols for eq in equations))
        if target is None and len(symbols) == 1:
            target = next(iter(symbols))
        if target is not None and target not in symbols:
            raise ValueError(f"Please include an equation for {target}.")
        if len(equations) > 1:
            solutions = solve(equations, dict=True)
            if target is None:
                return solutions, prefix + f"solved {description}"
            result = [row[target] for row in solutions if target in row]
        elif target is not None:
            result = solve(equations[0], target)
        else:
            return equations[0], prefix + f"read {description} as an equation"
        return result, prefix + f"solved {description} for {target}"
    results = [obj.doit() if isinstance(obj, Integral) else obj for obj in objects]
    return (results[0] if len(results) == 1 else results), prefix + f"evaluated {description}"


def chalk(text, explain=False):
    """Interpret a line of mathematics, substituting known values before solving.

    Parameters
    ==========

    text : str
        Clues in any order. Use ?x to select an unknown.
    explain : bool, optional
        Return a pair containing the result and an English explanation.

    Examples
    ========

    >>> from sympy.parsing.chalk import chalk
    >>> chalk('x² + y = 10, y = 6, solve?')
    [-2, 2]
    >>> chalk('area under x^2 from 0 to 5')
    125/3
    >>> chalk('3 ± 1')
    [4, 2]
    """
    targets = set(re.findall(r'\?([^\W\d_]+)', text))
    if len(targets) > 1:
        raise ValueError("Please ask for one unknown at a time.")
    target = Symbol(targets.pop()) if targets else None
    # Remove a standalone query with its separator so a leading pipe
    # cannot be mistaken for an opening absolute value.
    text = re.sub(r'(^|[|;,:])\s*(?:solve\s*)?\?[^\W\d_]*\s*([|;,:]|$)',
                  lambda m: ';' if m[1] and m[2] else '', text, flags=re.I)
    line = normalize(re.sub(r'\?[^\W\d_]*', ' ', text))
    if '±' in line:
        branches = [_resolve(line.replace('±', sign), target) for sign in '+-']
        result = []
        for answer, _ in branches:
            result.extend(answer if isinstance(answer, list) else [answer])
        summary = 'Considered both signs. ' + '. '.join(s for _, s in branches)
    else:
        result, summary = _resolve(line, target)
    return (result, summary[0].upper() + summary[1:]) if explain else result
