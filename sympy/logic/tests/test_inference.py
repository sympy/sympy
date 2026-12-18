"""For more tests on satisfiability, see test_dimacs"""
from __future__ import annotations

from itertools import product

from sympy.assumptions.ask import Q
from sympy.core.symbol import symbols
from sympy.core.relational import Ne, Eq, Unequality
from sympy.logic.boolalg import And, Or, Implies, Equivalent, true, false, Not
from sympy.logic.inference import literal_symbol, \
     pl_true, satisfiable, valid, entails, KB, PropKB
from sympy.logic.algorithms.dpll import dpll, dpll_satisfiable, \
    find_pure_symbol, find_unit_clause, unit_propagate, \
    find_pure_symbol_int_repr, find_unit_clause_int_repr, \
    unit_propagate_int_repr
from sympy.logic.algorithms.dpll2 import dpll_satisfiable as dpll2_satisfiable
from sympy.logic.algorithms.dpll2 import SATSolver, IpasirStatus

from sympy.logic.algorithms.z3_wrapper import z3_satisfiable
from sympy.assumptions.cnf import CNF, EncodedCNF
from sympy.logic.algorithms.lra_theory import LRASolver
from sympy.logic.tests.test_lra_theory import make_random_problem
from sympy.core.random import randint, choice

from sympy.testing.pytest import raises, skip
from sympy.external import import_module

from sympy.core.function import Function



def test_literal():
    A, B = symbols('A,B')
    assert literal_symbol(True) is True
    assert literal_symbol(False) is False
    assert literal_symbol(A) is A
    assert literal_symbol(~A) is A
    raises(ValueError, lambda: literal_symbol(A & B))
    raises(ValueError, lambda: literal_symbol(A | B))
    raises(ValueError, lambda: literal_symbol(~(A & B)))


def test_find_pure_symbol():
    A, B, C = symbols('A,B,C')
    assert find_pure_symbol([A], [A]) == (A, True)
    assert find_pure_symbol([A, B], [~A | B, ~B | A]) == (None, None)
    assert find_pure_symbol([A, B, C], [ A | ~B, ~B | ~C, C | A]) == (A, True)
    assert find_pure_symbol([A, B, C], [~A | B, B | ~C, C | A]) == (B, True)
    assert find_pure_symbol([A, B, C], [~A | ~B, ~B | ~C, C | A]) == (B, False)
    assert find_pure_symbol(
        [A, B, C], [~A | B, ~B | ~C, C | A]) == (None, None)


def test_find_pure_symbol_int_repr():
    assert find_pure_symbol_int_repr([1], [{1}]) == (1, True)
    assert find_pure_symbol_int_repr([1, 2],
                [{-1, 2}, {-2, 1}]) == (None, None)
    assert find_pure_symbol_int_repr([1, 2, 3],
                [{1, -2}, {-2, -3}, {3, 1}]) == (1, True)
    assert find_pure_symbol_int_repr([1, 2, 3],
                [{-1, 2}, {2, -3}, {3, 1}]) == (2, True)
    assert find_pure_symbol_int_repr([1, 2, 3],
                [{-1, -2}, {-2, -3}, {3, 1}]) == (2, False)
    assert find_pure_symbol_int_repr([1, 2, 3],
                [{-1, 2}, {-2, -3}, {3, 1}]) == (None, None)


def test_unit_clause():
    A, B, C = symbols('A,B,C')
    assert find_unit_clause([A], {}) == (A, True)
    assert find_unit_clause([A, ~A], {}) == (A, True)  # Wrong ??
    assert find_unit_clause([A | B], {A: True}) == (B, True)
    assert find_unit_clause([A | B], {B: True}) == (A, True)
    assert find_unit_clause(
        [A | B | C, B | ~C, A | ~B], {A: True}) == (B, False)
    assert find_unit_clause([A | B | C, B | ~C, A | B], {A: True}) == (B, True)
    assert find_unit_clause([A | B | C, B | ~C, A ], {}) == (A, True)


def test_unit_clause_int_repr():
    assert find_unit_clause_int_repr(map(set, [[1]]), {}) == (1, True)
    assert find_unit_clause_int_repr(map(set, [[1], [-1]]), {}) == (1, True)
    assert find_unit_clause_int_repr([{1, 2}], {1: True}) == (2, True)
    assert find_unit_clause_int_repr([{1, 2}], {2: True}) == (1, True)
    assert find_unit_clause_int_repr(map(set,
        [[1, 2, 3], [2, -3], [1, -2]]), {1: True}) == (2, False)
    assert find_unit_clause_int_repr(map(set,
        [[1, 2, 3], [3, -3], [1, 2]]), {1: True}) == (2, True)

    A, B, C = symbols('A,B,C')
    assert find_unit_clause([A | B | C, B | ~C, A ], {}) == (A, True)


def test_unit_propagate():
    A, B, C = symbols('A,B,C')
    assert unit_propagate([A | B], A) == []
    assert unit_propagate([A | B, ~A | C, ~C | B, A], A) == [C, ~C | B, A]


def test_unit_propagate_int_repr():
    assert unit_propagate_int_repr([{1, 2}], 1) == []
    assert unit_propagate_int_repr(map(set,
        [[1, 2], [-1, 3], [-3, 2], [1]]), 1) == [{3}, {-3, 2}]


def test_dpll():
    """This is also tested in test_dimacs"""
    A, B, C = symbols('A,B,C')
    assert dpll([A | B], [A, B], {A: True, B: True}) == {A: True, B: True}


def test_dpll_satisfiable():
    A, B, C = symbols('A,B,C')
    assert dpll_satisfiable( A & ~A ) is False
    assert dpll_satisfiable( A & ~B ) == {A: True, B: False}
    assert dpll_satisfiable(
        A | B ) in ({A: True}, {B: True}, {A: True, B: True})
    assert dpll_satisfiable(
        (~A | B) & (~B | A) ) in ({A: True, B: True}, {A: False, B: False})
    assert dpll_satisfiable( (A | B) & (~B | C) ) in ({A: True, B: False},
            {A: True, C: True}, {B: True, C: True})
    assert dpll_satisfiable( A & B & C  ) == {A: True, B: True, C: True}
    assert dpll_satisfiable( (A | B) & (A >> B) ) == {B: True}
    assert dpll_satisfiable( Equivalent(A, B) & A ) == {A: True, B: True}
    assert dpll_satisfiable( Equivalent(A, B) & ~A ) == {A: False, B: False}


def test_dpll2_satisfiable():
    A, B, C = symbols('A,B,C')
    assert dpll2_satisfiable( A & ~A ) is False
    assert dpll2_satisfiable( A & ~B ) == {A: True, B: False}
    assert dpll2_satisfiable(
        A | B ) in ({A: True}, {B: True}, {A: True, B: True})
    assert dpll2_satisfiable(
        (~A | B) & (~B | A) ) in ({A: True, B: True}, {A: False, B: False})
    assert dpll2_satisfiable( (A | B) & (~B | C) ) in ({A: True, B: False, C: True},
        {A: True, B: True, C: True})
    assert dpll2_satisfiable( A & B & C  ) == {A: True, B: True, C: True}
    assert dpll2_satisfiable( (A | B) & (A >> B) ) in ({B: True, A: False},
        {B: True, A: True})
    assert dpll2_satisfiable( Equivalent(A, B) & A ) == {A: True, B: True}
    assert dpll2_satisfiable( Equivalent(A, B) & ~A ) == {A: False, B: False}


def test_satsolver_propagate():
    # Propagating {1} through {-1, 2} implies 2, which in turn implies 3.
    s = SATSolver([{1}, {-1, 2}, {-2, 3}, {4, -4}], {1, 2, 3, 4}, set())
    assert s.propagate() == IpasirStatus.UNKNOWN
    assert (s.fixed(1), s.fixed(2), s.fixed(3)) == (1, 1, 1)
    assert (s.fixed(-1), s.fixed(-2), s.fixed(-3)) == (-1, -1, -1)

    # Nothing is implied when there is no unit clause to propagate from.
    s = SATSolver([{1, 2}, {-1, 2}], {1, 2}, set())
    assert s.propagate() == IpasirStatus.UNKNOWN
    assert (s.fixed(1), s.fixed(2)) == (0, 0)

    # Propagation is sound but not complete: 2 is implied by these clauses,
    # yet finding that out needs a case split rather than propagation.
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert s.val(2) == 2

    # A conflict while propagating means the clauses are unsatisfiable.
    s = SATSolver([{1}, {-1}], {1}, set())
    assert s.propagate() == IpasirStatus.UNSATISFIABLE

    # Propagation leaving no variable unassigned is a model, so no decision
    # has to be made and the clauses are satisfiable.
    s = SATSolver([{1}, {-1, 2}], {1, 2}, set())
    assert s.propagate() == IpasirStatus.SATISFIABLE
    assert (s.val(1), s.val(2)) == (1, 2)
    assert s.solve() == IpasirStatus.SATISFIABLE

    # The bounds are asserted into the LRA theory as the literals are
    # propagated, so a conflict the theory finds is a conflict like any other.
    x = symbols('x')
    enc = EncodedCNF()
    enc.from_cnf(CNF.from_prop((x > 1) & (x < 0)))
    lra, conflicts = LRASolver.from_encoded_cnf(enc)
    s = SATSolver(enc.data + conflicts, enc.variables, set(), enc.symbols,
                  lra_theory=lra)
    assert s.propagate() == IpasirStatus.UNSATISFIABLE
    assert s.solve() == IpasirStatus.UNSATISFIABLE

    # An assignment of every variable is only a model if it holds in the LRA
    # theory as well, so propagating on its own cannot report satisfiable.
    enc = EncodedCNF()
    enc.from_cnf(CNF.from_prop((x > 1) & (x < 5)))
    lra, conflicts = LRASolver.from_encoded_cnf(enc)
    s = SATSolver(enc.data + conflicts, enc.variables, set(), enc.symbols,
                  lra_theory=lra)
    assert s.propagate() == IpasirStatus.UNKNOWN
    assert s.solve() == IpasirStatus.SATISFIABLE

    # Propagating is idempotent.
    s = SATSolver([{1}, {-1, 2}, {3, 4}], {1, 2, 3, 4}, set())
    assert s.propagate() == IpasirStatus.UNKNOWN
    assert s.propagate() == IpasirStatus.UNKNOWN
    assert s.fixed(2) == 1


def test_satsolver_solve_after_propagate():
    # The three steps needed by the assumptions system: propagate at the root
    # level, inspect what that implied, then run the full search.
    s = SATSolver([{1}, {-1, 2}, {3, 4}], {1, 2, 3, 4}, set())

    assert s.propagate() == IpasirStatus.UNKNOWN
    assert s.fixed(2) == 1
    assert s.fixed(3) == 0

    assert s.solve() == IpasirStatus.SATISFIABLE
    # The literals fixed at the root level still hold in the model.
    assert s.val(1) == 1
    assert s.val(2) == 2
    assert s.val(3) in (3, -3)

    # Solving without propagating first gives the same answer.
    s = SATSolver([{1}, {-1, 2}, {3, 4}], {1, 2, 3, 4}, set())
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert (s.val(1), s.val(2)) == (1, 2)

    # Unsatisfiable at the root level, both with and without propagating.
    for propagate_first in (True, False):
        s = SATSolver([{1}, {-1, 2}, {-2}], {1, 2}, set())
        if propagate_first:
            assert s.propagate() == IpasirStatus.UNSATISFIABLE
        assert s.solve() == IpasirStatus.UNSATISFIABLE

    # Unsatisfiable, but only the full search can show it.
    s = SATSolver([{1, 2}, {1, -2}, {-1, 2}, {-1, -2}], {1, 2}, set())
    assert s.propagate() == IpasirStatus.UNKNOWN
    assert s.solve() == IpasirStatus.UNSATISFIABLE


def test_satsolver_assume():
    # The same solver answers both questions, one assumption at a time.
    s = SATSolver([{1, 2}, {-1, -2}], {1, 2}, set())
    s.assume(1)
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert (s.val(1), s.val(2)) == (1, -2)
    s.assume(-1)
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert (s.val(1), s.val(2)) == (-1, 2)

    # Assumptions constrain one search only, so dropping them makes the
    # solver answer about the clauses on their own again.
    s = SATSolver([{1, 2}], {1, 2}, set())
    s.assume(-1)
    s.assume(-2)
    assert s.solve() == IpasirStatus.UNSATISFIABLE
    assert s.solve() == IpasirStatus.SATISFIABLE

    # Assuming a literal the clauses contradict fails, and assuming one they
    # imply changes nothing.
    s = SATSolver([{1}, {-1, 2}], {1, 2}, set())
    s.assume(-1)
    assert s.solve() == IpasirStatus.UNSATISFIABLE
    s.assume(2)
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert s.val(2) == 2

    # Assumptions that contradict each other cannot be satisfied either.
    s = SATSolver([{1, 2}], {1, 2}, set())
    s.assume(1)
    s.assume(-1)
    assert s.solve() == IpasirStatus.UNSATISFIABLE

    # Selector variables, which is what assumptions are for: 3 guards the
    # clause {1} and 4 guards {-1}, and assuming one activates it.
    s = SATSolver([{1, -3}, {-1, -4}], {1, 2, 3, 4}, set())
    s.assume(3)
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert s.val(1) == 1
    s.assume(4)
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert s.val(1) == -1
    s.assume(3)
    s.assume(4)
    assert s.solve() == IpasirStatus.UNSATISFIABLE

    # Assumptions are not clauses, so the root level knows nothing of them.
    s = SATSolver([{1, 2}], {1, 2}, set())
    s.assume(1)
    assert s.fixed(1) == 0
    assert s.propagate() == IpasirStatus.UNKNOWN

    # Only a literal of an existing variable can be assumed.
    raises(ValueError, lambda: s.assume(0))
    raises(ValueError, lambda: s.assume(9))


def test_satsolver_interface_errors():
    # val() needs a model to read from.
    s = SATSolver([{1}, {-1, 2}], {1, 2}, set())
    raises(ValueError, lambda: s.val(1))
    assert s.solve() == IpasirStatus.SATISFIABLE
    raises(ValueError, lambda: s.solve())

    s = SATSolver([{1}, {-1}], {1}, set())
    assert s.solve() == IpasirStatus.UNSATISFIABLE
    raises(ValueError, lambda: s.val(1))

    # Away from the root level an assignment is a guess rather than something
    # the clauses imply, so fixed() and propagate() are not meaningful.
    s = SATSolver([{1, 2}], {1, 2}, set())
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert len(s.levels) > 1
    raises(ValueError, lambda: s.fixed(1))
    raises(ValueError, lambda: s.propagate())

    # A variable the solver does not have cannot be introduced.
    s = SATSolver([{1, 2}], {1, 2}, set())
    raises(ValueError, lambda: s.add(3))
    raises(ValueError, lambda: s.clause(-1, 3))


def test_satsolver_add_clause():
    # A clause is built one literal at a time and added by a final 0.
    s = SATSolver([{1}], {1, 2}, set())
    s.add(-1)
    s.add(2)
    s.add(0)
    assert s.propagate() == IpasirStatus.SATISFIABLE
    assert (s.fixed(1), s.fixed(2)) == (1, 1)

    # clause() takes the literals one by one or as a single iterable.
    s = SATSolver([{1}], {1, 2}, set())
    s.clause(-1, 2)
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert (s.val(1), s.val(2)) == (1, 2)

    s = SATSolver([{1}], {1, 2}, set())
    s.clause({-1, 2})
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert (s.val(1), s.val(2)) == (1, 2)

    # A solver that already searched can be given clauses and search again.
    s = SATSolver([{1, 2}], {1, 2}, set())
    assert s.solve() == IpasirStatus.SATISFIABLE
    s.clause(-1)
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert s.val(1) == -1
    assert s.val(2) == 2

    # An unsatisfiable solver stays unsatisfiable.
    s.clause(-2)
    assert s.solve() == IpasirStatus.UNSATISFIABLE
    s.clause(1, 2)
    assert s.solve() == IpasirStatus.UNSATISFIABLE

    # A clause falsified by the literals fixed at the root level conflicts,
    # and one with a single literal left over propagates it.
    s = SATSolver([{1}, {-1, 2}], {1, 2}, set())
    assert s.propagate() == IpasirStatus.SATISFIABLE
    s.clause(-2)
    assert s.propagate() == IpasirStatus.UNSATISFIABLE

    s = SATSolver([{1}], {1, 2, 3}, set())
    assert s.propagate() == IpasirStatus.UNKNOWN
    s.clause(-1, -2, 3)
    s.clause(2)
    assert s.propagate() == IpasirStatus.SATISFIABLE
    assert s.fixed(3) == 1

    # The empty clause is false.
    s = SATSolver([{1, 2}], {1, 2}, set())
    s.clause()
    assert s.solve() == IpasirStatus.UNSATISFIABLE


def test_satsolver_copy():
    # The copy has the state of the original without sharing it.
    s = SATSolver([{1}, {-1, 2}, {3, 4}], {1, 2, 3, 4}, set())
    assert s.propagate() == IpasirStatus.UNKNOWN

    temporary = s.copy()
    assert (temporary.fixed(1), temporary.fixed(2)) == (1, 1)

    # Clauses added to the copy say nothing about the original.
    temporary.clause(-2)
    assert temporary.solve() == IpasirStatus.UNSATISFIABLE
    assert s.fixed(2) == 1
    assert s.solve() == IpasirStatus.SATISFIABLE
    assert s.val(2) == 2

    # The copy of a solved solver searches again, the original keeps its model.
    s = SATSolver([{1, 2}], {1, 2}, set())
    assert s.solve() == IpasirStatus.SATISFIABLE
    model = (s.val(1), s.val(2))

    temporary = s.copy()
    temporary.clause(-1)
    temporary.clause(-2)
    assert temporary.solve() == IpasirStatus.UNSATISFIABLE
    assert (s.val(1), s.val(2)) == model

    # The clauses of the original are left alone too.
    s = SATSolver([{1, 2}], {1, 2}, set())
    temporary = s.copy()
    temporary.clause(-1, -2)
    assert temporary.solve() == IpasirStatus.SATISFIABLE
    assert s.clauses == [[1, 2]]
    assert s.solve() == IpasirStatus.SATISFIABLE


def test_satsolver_add_clause_random():
    # Adding clauses to a solver that has already searched and then searching
    # again has to agree with checking every assignment by hand.
    for _ in range(150):
        num_vars = randint(2, 6)
        variables = set(range(1, num_vars + 1))
        clauses = [{randint(1, num_vars) * choice([-1, 1])
                    for _ in range(randint(1, 3))}
                   for _ in range(randint(1, 3))]

        solver = SATSolver(clauses, variables, set())

        for _ in range(12):
            satisfiable = any(
                all(any((lit > 0) == assignment[abs(lit) - 1] for lit in clause)
                    for clause in clauses)
                for assignment in product([False, True], repeat=num_vars))

            assert (solver.solve() == IpasirStatus.SATISFIABLE) == satisfiable

            if satisfiable:
                # The model has to assign every variable and satisfy every
                # clause the solver has been given so far.
                for var in variables:
                    assert solver.val(var) in (var, -var)
                for clause in clauses:
                    assert any(solver.val(lit) == lit for lit in clause)

            new_clause = {randint(1, num_vars) * choice([-1, 1])
                          for _ in range(randint(1, 3))}
            clauses.append(new_clause)
            solver.clause(new_clause)


def test_minisat22_satisfiable():
    A, B, C = symbols('A,B,C')
    minisat22_satisfiable = lambda expr: satisfiable(expr, algorithm="minisat22")
    assert minisat22_satisfiable( A & ~A ) is False
    assert minisat22_satisfiable( A & ~B ) == {A: True, B: False}
    assert minisat22_satisfiable(
        A | B ) in ({A: True}, {B: False}, {A: False, B: True}, {A: True, B: True}, {A: True, B: False})
    assert minisat22_satisfiable(
        (~A | B) & (~B | A) ) in ({A: True, B: True}, {A: False, B: False})
    assert minisat22_satisfiable( (A | B) & (~B | C) ) in ({A: True, B: False, C: True},
        {A: True, B: True, C: True}, {A: False, B: True, C: True}, {A: True, B: False, C: False})
    assert minisat22_satisfiable( A & B & C  ) == {A: True, B: True, C: True}
    assert minisat22_satisfiable( (A | B) & (A >> B) ) in ({B: True, A: False},
        {B: True, A: True})
    assert minisat22_satisfiable( Equivalent(A, B) & A ) == {A: True, B: True}
    assert minisat22_satisfiable( Equivalent(A, B) & ~A ) == {A: False, B: False}


def test_minisat22_minimal_satisfiable():
    if import_module("pysat") is None:
        skip("PySAT is not installed")
    A, B, C = symbols('A,B,C')
    minisat22_satisfiable = lambda expr, minimal=True: satisfiable(expr, algorithm="minisat22", minimal=True)
    assert minisat22_satisfiable( A & ~A ) is False
    assert minisat22_satisfiable( A & ~B ) == {A: True, B: False}
    assert minisat22_satisfiable(
        A | B ) in ({A: True}, {B: False}, {A: False, B: True}, {A: True, B: True}, {A: True, B: False})
    assert minisat22_satisfiable(
        (~A | B) & (~B | A) ) in ({A: True, B: True}, {A: False, B: False})
    assert minisat22_satisfiable( (A | B) & (~B | C) ) in ({A: True, B: False, C: True},
        {A: True, B: True, C: True}, {A: False, B: True, C: True}, {A: True, B: False, C: False})
    assert minisat22_satisfiable( A & B & C  ) == {A: True, B: True, C: True}
    assert minisat22_satisfiable( (A | B) & (A >> B) ) in ({B: True, A: False},
        {B: True, A: True})
    assert minisat22_satisfiable( Equivalent(A, B) & A ) == {A: True, B: True}
    assert minisat22_satisfiable( Equivalent(A, B) & ~A ) == {A: False, B: False}
    g = satisfiable((A | B | C),algorithm="minisat22",minimal=True,all_models=True)
    sol = next(g)
    first_solution = {key for key, value in sol.items() if value}
    sol=next(g)
    second_solution = {key for key, value in sol.items() if value}
    sol=next(g)
    third_solution = {key for key, value in sol.items() if value}
    assert not first_solution <= second_solution
    assert not second_solution <= third_solution
    assert not first_solution <= third_solution
    raises(StopIteration, lambda: next(g))

def test_satisfiable():
    A, B, C = symbols('A,B,C')
    assert satisfiable(A & (A >> B) & ~B) is False


def test_satisfiable_unknown_algorithm():
    A, B = symbols('A,B')
    raises(NotImplementedError,
           lambda: satisfiable(A & B, algorithm='nonexistent'))


def test_satisfiable_lra_theory_requires_dpll2():
    A, B = symbols('A,B')
    raises(ValueError, lambda: satisfiable(A & B, algorithm='dpll',
                                           use_lra_theory=True))
    raises(ValueError, lambda: satisfiable(A & B, algorithm='minisat22',
                                           use_lra_theory=True))


def test_valid():
    A, B, C = symbols('A,B,C')
    assert valid(A >> (B >> A)) is True
    assert valid((A >> (B >> C)) >> ((A >> B) >> (A >> C))) is True
    assert valid((~B >> ~A) >> (A >> B)) is True
    assert valid(A | B | C) is False
    assert valid(A >> B) is False


def test_pl_true():
    A, B, C = symbols('A,B,C')
    assert pl_true(True) is True
    assert pl_true( A & B, {A: True, B: True}) is True
    assert pl_true( A | B, {A: True}) is True
    assert pl_true( A | B, {B: True}) is True
    assert pl_true( A | B, {A: None, B: True}) is True
    assert pl_true( A >> B, {A: False}) is True
    assert pl_true( A | B | ~C, {A: False, B: True, C: True}) is True
    assert pl_true(Equivalent(A, B), {A: False, B: False}) is True

    # test for false
    assert pl_true(False) is False
    assert pl_true( A & B, {A: False, B: False}) is False
    assert pl_true( A & B, {A: False}) is False
    assert pl_true( A & B, {B: False}) is False
    assert pl_true( A | B, {A: False, B: False}) is False

    #test for None
    assert pl_true(B, {B: None}) is None
    assert pl_true( A & B, {A: True, B: None}) is None
    assert pl_true( A >> B, {A: True, B: None}) is None
    assert pl_true(Equivalent(A, B), {A: None}) is None
    assert pl_true(Equivalent(A, B), {A: True, B: None}) is None

    # Test for deep
    assert pl_true(A | B, {A: False}, deep=True) is None
    assert pl_true(~A & ~B, {A: False}, deep=True) is None
    assert pl_true(A | B, {A: False, B: False}, deep=True) is False
    assert pl_true(A & B & (~A | ~B), {A: True}, deep=True) is False
    assert pl_true((C >> A) >> (B >> A), {C: True}, deep=True) is True


def test_pl_true_wrong_input():
    from sympy.core.numbers import pi
    raises(ValueError, lambda: pl_true('John Cleese'))
    raises(ValueError, lambda: pl_true(42 + pi + pi ** 2))
    raises(ValueError, lambda: pl_true(42))


def test_pl_true_no_model():
    A, B = symbols('A,B')
    assert pl_true(A) is None
    assert pl_true(A & B) is None
    assert pl_true(A, {}) is None


def test_entails():
    A, B, C = symbols('A, B, C')
    assert entails(A, [A >> B, ~B]) is False
    assert entails(B, [Equivalent(A, B), A]) is True
    assert entails((A >> B) >> (~A >> ~B)) is False
    assert entails((A >> B) >> (~B >> ~A)) is True


def test_KB():
    A, B = symbols('A,B')
    kb = KB()
    assert kb.clauses == []
    raises(NotImplementedError, lambda: kb.tell(A & B))
    raises(NotImplementedError, lambda: kb.ask(A))
    raises(NotImplementedError, lambda: kb.retract(A))
    raises(NotImplementedError, lambda: KB(A))


def test_PropKB():
    A, B, C = symbols('A,B,C')
    kb = PropKB()
    assert kb.ask(A >> B) is False
    assert kb.ask(A >> (B >> A)) is True
    kb.tell(A >> B)
    kb.tell(B >> C)
    assert kb.ask(A) is False
    assert kb.ask(B) is False
    assert kb.ask(C) is False
    assert kb.ask(~A) is False
    assert kb.ask(~B) is False
    assert kb.ask(~C) is False
    assert kb.ask(A >> C) is True
    kb.tell(A)
    assert kb.ask(A) is True
    assert kb.ask(B) is True
    assert kb.ask(C) is True
    assert kb.ask(~C) is False
    kb.retract(A)
    assert kb.ask(C) is False


def test_propKB_tolerant():
    """"tolerant to bad input"""
    kb = PropKB()
    A, B, C = symbols('A,B,C')
    assert kb.ask(B) is False


def test_satisfiable_non_symbols():
    x, y = symbols('x y')
    assumptions = Q.zero(x*y)
    facts = Implies(Q.zero(x*y), Q.zero(x) | Q.zero(y))
    query = ~Q.zero(x) & ~Q.zero(y)
    refutations = [
        {Q.zero(x): True, Q.zero(x*y): True},
        {Q.zero(y): True, Q.zero(x*y): True},
        {Q.zero(x): True, Q.zero(y): True, Q.zero(x*y): True},
        {Q.zero(x): True, Q.zero(y): False, Q.zero(x*y): True},
        {Q.zero(x): False, Q.zero(y): True, Q.zero(x*y): True}]
    assert not satisfiable(And(assumptions, facts, query), algorithm='dpll')
    assert satisfiable(And(assumptions, facts, ~query), algorithm='dpll') in refutations
    assert not satisfiable(And(assumptions, facts, query), algorithm='dpll2')
    assert satisfiable(And(assumptions, facts, ~query), algorithm='dpll2') in refutations


def test_satisfiable_bool():
    from sympy.core.singleton import S
    assert satisfiable(true) == {true: true}
    assert satisfiable(S.true) == {true: true}
    assert satisfiable(false) is False
    assert satisfiable(S.false) is False


def test_satisfiable_all_models():
    from sympy.abc import A, B
    assert next(satisfiable(False, all_models=True)) is False
    assert list(satisfiable((A >> ~A) & A, all_models=True)) == [False]
    assert list(satisfiable(True, all_models=True)) == [{true: true}]

    models = [{A: True, B: False}, {A: False, B: True}]
    result = satisfiable(A ^ B, all_models=True)
    models.remove(next(result))
    models.remove(next(result))
    raises(StopIteration, lambda: next(result))
    assert not models

    assert list(satisfiable(Equivalent(A, B), all_models=True)) == \
    [{A: False, B: False}, {A: True, B: True}]

    models = [{A: False, B: False}, {A: False, B: True}, {A: True, B: True}]
    for model in satisfiable(A >> B, all_models=True):
        models.remove(model)
    assert not models

    # This is a santiy test to check that only the required number
    # of solutions are generated. The expr below has 2**100 - 1 models
    # which would time out the test if all are generated at once.
    from sympy.utilities.iterables import numbered_symbols
    from sympy.logic.boolalg import Or
    sym = numbered_symbols()
    X = [next(sym) for i in range(100)]
    result = satisfiable(Or(*X), all_models=True)
    for i in range(10):
        assert next(result)


def test_z3():
    z3 = import_module("z3")

    if not z3:
        skip("z3 not installed.")
    A, B, C = symbols('A,B,C')
    x, y, z = symbols('x,y,z')
    assert z3_satisfiable((x >= 2) & (x < 1)) is False
    assert z3_satisfiable( A & ~A ) is False

    model = z3_satisfiable(A & (~A | B | C))
    assert bool(model) is True
    assert model[A] is True

    # test nonlinear function
    assert z3_satisfiable((x ** 2 >= 2) & (x < 1) & (x > -1)) is False

    f = symbols('f1', cls=Function)
    model = z3_satisfiable(f(A))
    assert bool(model) is True

    f,h = symbols('f h', cls=Function)
    x,y,c2 = symbols('x y c2')

    assert z3_satisfiable(Eq(h(x, y), h(y, x))) == {Q.eq(h(x, y), h(y, x)): True}

    expr = And(
        Ne(x, y),
        Eq(f(x), f(y)),
        Ne(h(f(x)), h(f(y)))
    )
    assert z3_satisfiable(expr) is False

    expr = And(
        Eq(x, y),
        Ne(f(x), f(y))
    )
    assert z3_satisfiable(expr) is False


def test_z3_predicate_equivalence():
    # https://github.com/sympy/sympy/issues/29851
    z3 = import_module("z3")
    if z3 is None:
        skip("Z3 is not installed")
    x = symbols('x')
    expr = Not(Implies(Q.eq(x, 0),Q.ge(x, 0)))
    assert z3_satisfiable(expr) is False


def test_z3_vs_lra_dpll2():
    z3 = import_module("z3")
    if z3 is None:
        skip("z3 not installed.")

    def boolean_formula_to_encoded_cnf(bf):
        cnf = CNF.from_prop(bf)
        enc = EncodedCNF()
        enc.from_cnf(cnf)
        return enc

    def make_random_cnf(num_clauses=5, num_constraints=10, num_var=2):
        assert num_clauses <= num_constraints
        constraints = make_random_problem(num_variables=num_var, num_constraints=num_constraints, rational=False)
        clauses = [[cons] for cons in constraints[:num_clauses]]
        for cons in constraints[num_clauses:]:
            if isinstance(cons, Unequality):
                cons = ~cons
            i = randint(0, num_clauses-1)
            clauses[i].append(cons)

        clauses = [Or(*clause) for clause in clauses]
        cnf = And(*clauses)
        return boolean_formula_to_encoded_cnf(cnf)

    lra_dpll2_satisfiable = lambda x: dpll2_satisfiable(x, use_lra_theory=True)

    for _ in range(50):
        cnf = make_random_cnf(num_clauses=10, num_constraints=15, num_var=2)

        try:
            z3_sat = z3_satisfiable(cnf)
        except z3.z3types.Z3Exception:
            continue

        lra_dpll2_sat = lra_dpll2_satisfiable(cnf)

        # z3 and dpll2 may find differend models so we shouldn't
        # test the models directly for equality
        assert lra_dpll2_sat is not None
        assert z3_sat is not None
        lra_dpll2_is_sat = lra_dpll2_sat is not False
        z3_is_sat = z3_sat is not False

        assert z3_is_sat == lra_dpll2_is_sat


def test_issue_27733():
    # original regression
    x, y = symbols('x,y')
    clauses = [[1, -3, -2], [5, 7, -8, -6, -4], [-10, -9, 10, 11, -4], [-12, 13, 14], [-10, 9, -6, 11, -4],
               [16, -15, 18, -19, -17], [11, -6, 10, -9], [9, 11, -10, -9], [2, -3, -1], [-13, 12], [-15, 3, -17],
               [-16, -15, 19, -17], [-6, -9, 10, 11, -4], [20, -1, -2], [-23, -22, -21], [10, 11, -10, -9],
               [9, 11, -4, -10], [24, -6, -4], [-14, 12], [-10, -9, 9, -6, 11], [25, -27, -26], [-15, 19, -18, -17],
               [5, 8, -7, -6, -4], [-30, -29, 28], [12], [14]]

    encoding = {Q.gt(y, i): i for i in range(1, 31) if i != 11 and i != 12}
    encoding[Q.gt(x, 0)] = 11
    encoding[Q.lt(x, 0)] = 12

    cnf = EncodedCNF(clauses, encoding)
    assert satisfiable(cnf, use_lra_theory=True) is False


def test_issue_27733_second_fix():
    # regression for flawed initial fix of issue 27733
    x0, x1 = symbols('x0 x1')
    clauses = [[1, 2], [-3, -4]]
    encoding = {Q.gt(x0, x1): 1, Q.lt(x1, x0): 2, Q.le(x1, x0): 3, Q.ge(x0, x1): 4}
    cnf = EncodedCNF(clauses, encoding)
    assert satisfiable(cnf, use_lra_theory=True) is False


def test_satisfiable_all_models_lra():
    x = symbols('x')
    clauses = [[1, 2]]
    encoding = {Q.gt(x, 0): 1, Q.lt(x, 0): 2}
    cnf = EncodedCNF(clauses, encoding)

    models = list(satisfiable(cnf, all_models=True, use_lra_theory=True))
    assert len(models) == 2
    assert {Q.gt(x, 0): True, Q.lt(x, 0): False} in models
    assert {Q.lt(x, 0): True, Q.gt(x, 0): False} in models

def test_satisfiable_true_pycosat():
    import pytest
    pytest.importorskip('pycosat')
    from sympy.logic.inference import satisfiable
    assert satisfiable(True, algorithm='pycosat') == {True: True}
    assert list(satisfiable(True, algorithm='pycosat', all_models=True)) == [{True: True}]

def test_issue_30714():
    from sympy import ITE, symbols, to_cnf
    from sympy.logic.inference import satisfiable
    a, c = symbols('a c')
    expr = ~a & ~c & ~ITE(c, a, True)
    assert satisfiable(expr, algorithm='dpll2') is False
    assert satisfiable(to_cnf(expr), algorithm='dpll2') is False

def test_satisfiable_true_minisat22():
    import pytest
    pytest.importorskip('pysat')
    from sympy.logic.inference import satisfiable
    assert satisfiable(True, algorithm='minisat22') == {True: True}
    assert list(satisfiable(True, algorithm='minisat22', all_models=True)) == [{True: True}]

def test_satisfiable_true_z3():
    import pytest
    pytest.importorskip('z3')
    from sympy.logic.inference import satisfiable
    assert satisfiable(True, algorithm='z3') == {True: True}

def test_sat_backend_result_contract():
    from sympy.assumptions.cnf import EncodedCNF
    from sympy.abc import x, y
    from sympy.external import import_module

    backends = [
        ("dpll2", None),
        ("pycosat", "pycosat"),
        ("minisat22", "pysat"),
        ("z3", "z3"),
    ]

    for algo, pkg in backends:
        if pkg is not None and import_module(pkg) is None:
            continue

        # 1. Trivial True, tautology, and empty EncodedCNF
        for expr in (True, Or(x, Not(x)), EncodedCNF()):
            assert satisfiable(expr, algorithm=algo) == {True: True}
            assert list(satisfiable(expr, algorithm=algo, all_models=True)) == [{True: True}]

        # 2. Trivial False, contradiction, and [set()] EncodedCNF
        for expr in (False, And(x, Not(x)), EncodedCNF([set()])):
            assert satisfiable(expr, algorithm=algo) is False
            assert list(satisfiable(expr, algorithm=algo, all_models=True)) == [False]

        # 3. Non-trivial UNSAT
        unsat_expr = And(Or(x, y), Or(x, Not(y)), Or(Not(x), y), Or(Not(x), Not(y)))
        assert satisfiable(unsat_expr, algorithm=algo) is False
        assert list(satisfiable(unsat_expr, algorithm=algo, all_models=True)) == [False]

        # 4. Satisfiable (single model)
        sat_expr = And(Or(x, y), Not(x))
        assert satisfiable(sat_expr, algorithm=algo) == {x: False, y: True}
        assert list(satisfiable(sat_expr, algorithm=algo, all_models=True)) == [{x: False, y: True}]

        # 5. Model enumeration (multiple models)
        multi_expr = Or(x, y)
        models = list(satisfiable(multi_expr, algorithm=algo, all_models=True))
        assert len(models) == 3
        assert {x: False, y: False} not in models
