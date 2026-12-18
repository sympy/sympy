from __future__ import annotations
from sympy.logic._matrix_match import _matrix_match
from sympy.testing.pytest import raises


def test_matrix_match():
    a = ((0, 1, 2), (1, 0, 1), (0, 1, 2), (2, 1, 0))
    b = tuple(tuple(a[i][j] for j in (2, 0, 1)) for i in (3, 1, 0, 2))
    r, c = _matrix_match(a, b)
    assert sorted(r) == list(range(4))
    assert sorted(c) == list(range(3))
    assert tuple(tuple(b[i][j] for j in c) for i in r) == a
    assert _matrix_match(a, ((0, 1, 2),)) is None
    assert _matrix_match(((0, 1),), ((1, 1),)) is None
    assert _matrix_match(((1, 1), (1, 1)), ((1, 1), (1, 1))) is not None
    assert _matrix_match((('a', 'b'),), (('b', 'a'),)) == ((0,), (1, 0))
    raises(ValueError, lambda: _matrix_match((), ()))
    raises(ValueError, lambda: _matrix_match(((0,), (1, 2)), ((0,), (1,))))


def test_matrix_match_cycles():
    n = 8
    a = tuple(tuple(int(j in (i, (i+1) % n)) for j in range(n))
              for i in range(n))
    b = tuple(tuple(int(j in (i, (i//4)*4 + (i+1) % 4)) for j in range(n))
              for i in range(n))
    assert _matrix_match(a, b) is None
    b = tuple(tuple(a[i][j] for j in range(n-1, -1, -1))
              for i in (2, 4, 6, 0, 3, 5, 7, 1))
    r, c = _matrix_match(a, b)
    assert tuple(tuple(b[i][j] for j in c) for i in r) == a


def test_matrix_match_hub():
    # A common hub connects all the cycles. Its degree fixes its image.
    def matrix(lengths):
        n = sum(lengths)
        edges = [(i, n) for i in range(n)]
        start = 0
        for k in lengths:
            edges.extend((start+i, start+(i+1) % k) for i in range(k))
            start += k
        return [tuple('x' if j in edge else '.' for j in range(n+1))
                for edge in edges]

    a = matrix([3, 3, 3, 3])
    assert _matrix_match(a, matrix([3, 3, 6])) is None
    # A failed first guess must still allow a different pairing.
    a, b = matrix([3, 6]), matrix([6, 3])
    r, c = _matrix_match(a, b)
    assert [tuple(b[i][j] for j in c) for i in r] == a


def test_matrix_match_deep_search():
    # A hub with many equivalent leaves requires one guess per leaf.
    # The search must not depend on Python's recursion limit.
    n = 1000
    a = [(1,) + (0,)*i + (1,) + (0,)*(n-i-1) for i in range(n)]
    b = [row[1:] + row[:1] for row in a]
    r, c = _matrix_match(a, b)
    assert sorted(r) == list(range(n))
    assert sorted(c) == list(range(n+1))
    assert [tuple(b[i][j] for j in c) for i in r] == a
