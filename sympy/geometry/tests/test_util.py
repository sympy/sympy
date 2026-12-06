from __future__ import annotations

import pytest
from sympy.core.numbers import Float, pi
from sympy.core.function import (Derivative, Function)
from sympy.core.singleton import S
from sympy.core.symbol import Symbol
from sympy.functions import exp, cos, sin, tan, cosh, sinh
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.geometry import Point, Point2D, Line, Polygon, Segment, convex_hull,\
    intersection, centroid, Point3D, Line3D, Ray, Ellipse, Circle, turtle_points
from sympy.geometry.util import idiff, closest_points, farthest_points, _ordered_points, are_coplanar
from sympy.printing.str import StrPrinter
from sympy.solvers.solvers import solve
from sympy.testing.pytest import raises


def test_turtle_points():
    a = Symbol('a')
    theta = Symbol('theta')
    for cmds in ('r 3 u 2 l 3 d 2', 'R 3 U 2 L 3 D 2'):
        assert list(turtle_points(cmds)) == [
            (0, 0), (3, 0), (3, 2), (0, 2), (0, 0)]
    assert list(turtle_points('f a t 90 '*4)) == [
        (0, 0), (a, 0), (a, a), (0, a), (0, 0)]
    assert list(turtle_points('f 20 t -45 f 10')) == [
        (0, 0), (20, 0), (20 + 5*sqrt(2), -5*sqrt(2))]
    assert list(turtle_points('t 90 r 2 f 3 d 1 f -2')) == [
        (0, 0), (2, 0), (2, 3), (2, 2), (2, 0)]
    A = Symbol('A')
    assert list(turtle_points('T theta F A')) == [
        (0, 0), (A*cos(pi*theta/180), A*sin(pi*theta/180))]
    assert list(turtle_points('f .25 t 180 f 1/4')) == [
        (0, 0), (S(1)/4, 0), (0, 0)]
    assert list(turtle_points('')) == [(0, 0)]
    raises(ValueError, lambda: list(turtle_points('r')))
    raises(ValueError, lambda: list(turtle_points('z 1')))


def test_idiff():
    x = Symbol('x', real=True)
    y = Symbol('y', real=True)
    t = Symbol('t', real=True)
    f = Function('f')
    g = Function('g')
    # the use of idiff in ellipse also provides coverage
    circ = x**2 + y**2 - 4
    ans = -3*x*(x**2/y**2 + 1)/y**3
    assert ans == idiff(circ, y, x, 3), idiff(circ, y, x, 3)
    assert ans == idiff(circ, [y], x, 3)
    assert idiff(circ, y, x, 3) == ans
    explicit  = 12*x/sqrt(-x**2 + 4)**5
    assert ans.subs(y, solve(circ, y)[0]).equals(explicit)
    assert True in [sol.diff(x, 3).equals(explicit) for sol in solve(circ, y)]
    assert idiff(x + t + y, [y, t], x) == -Derivative(t, x) - 1
    assert idiff(f(x) * exp(f(x)) - x * exp(x), f(x), x) == (x + 1)*exp(x)*exp(-f(x))/(f(x) + 1)
    assert idiff(f(x)**2 + x**2 - t, f(x), x) == -x/f(x)
    assert idiff(f(x)**2 + x**2 - t, f(x), x, 2).simplify() == (-x**2 - f(x)**2)/f(x)**3
    assert idiff(f(x) - y * exp(x), f(x), x) == y*exp(x)
    assert idiff(f(x) - y * exp(x), [f(x), y], x) == (y + Derivative(y, x))*exp(x)
    assert idiff(f(x) - y * exp(x), [y, f(x)], x) == -y + Derivative(f(x), x)*exp(-x)
    assert idiff(f(x) - g(x), [f(x), g(x)], x) == Derivative(g(x), x)
    # this should be fast
    fxy = y - (-10*(-sin(x) + 1/x)**2 + tan(x)**2 + 2*cosh(x/10))
    assert idiff(fxy, y, x) == -20*sin(x)*cos(x) + 2*tan(x)**3 + \
        2*tan(x) + sinh(x/10)/5 + 20*cos(x)/x - 20*sin(x)/x**2 + 20/x**3


def test_intersection():
    assert intersection(Point(0, 0)) == []
    raises(TypeError, lambda: intersection(Point(0, 0), 3))
    assert intersection(
            Segment((0, 0), (2, 0)),
            Segment((-1, 0), (1, 0)),
            Line((0, 0), (0, 1)), pairwise=True) == [
        Point(0, 0), Segment((0, 0), (1, 0))]
    assert intersection(
            Line((0, 0), (0, 1)),
            Segment((0, 0), (2, 0)),
            Segment((-1, 0), (1, 0)), pairwise=True) == [
        Point(0, 0), Segment((0, 0), (1, 0))]
    assert intersection(
            Line((0, 0), (0, 1)),
            Segment((0, 0), (2, 0)),
            Segment((-1, 0), (1, 0)),
            Line((0, 0), slope=1), pairwise=True) == [
        Point(0, 0), Segment((0, 0), (1, 0))]
    R = 4.0
    c = intersection(
            Ray(Point2D(0.001, -1),
            Point2D(0.0008, -1.7)),
            Ellipse(center=Point2D(0, 0), hradius=R, vradius=2.0), pairwise=True)[0].coordinates
    assert c == pytest.approx(
            Point2D(0.000714285723396502, -1.99999996811224, evaluate=False).coordinates)
    # check this is responds to a lower precision parameter
    R = Float(4, 5)
    c2 = intersection(
            Ray(Point2D(0.001, -1),
            Point2D(0.0008, -1.7)),
            Ellipse(center=Point2D(0, 0), hradius=R, vradius=2.0), pairwise=True)[0].coordinates
    assert c2 == pytest.approx(
            Point2D(0.000714285723396502, -1.99999996811224, evaluate=False).coordinates)
    assert c[0]._prec == 53
    assert c2[0]._prec == 20


def test_convex_hull():
    raises(TypeError, lambda: convex_hull(Point(0, 0), 3))
    points = [(1, -1), (1, -2), (3, -1), (-5, -2), (15, -4)]
    assert convex_hull(*points, **{"polygon": False}) == (
        [Point2D(-5, -2), Point2D(1, -1), Point2D(3, -1), Point2D(15, -4)],
        [Point2D(-5, -2), Point2D(15, -4)])


def test_centroid():
    p = Polygon((0, 0), (10, 0), (10, 10))
    q = p.translate(0, 20)
    assert centroid(p, q) == Point(20, 40)/3
    # An oppositely oriented polygon contributes negative area (a hole).
    outer = Polygon((0, 0), (4, 0), (4, 4), (0, 4))
    hole = Polygon((2, 1), (2, 2), (3, 2), (3, 1))
    assert (outer.area, hole.area) == (16, -1)
    assert centroid(outer, hole) == Point(59, 61)/30
    p = Segment((0, 0), (2, 0))
    q = Segment((0, 0), (2, 2))
    assert centroid(p, q) == Point(1, -sqrt(2) + 2)
    assert centroid(Point(0, 0), Point(2, 0)) == Point(2, 0)/2
    assert centroid(Point(0, 0), Point(0, 0), Point(2, 0)) == Point(2, 0)/3
    assert centroid(Point(0, 0), Segment((0, 0), (1, 1))) is None


def test_centroid_ellipse():
    # issue 31567: Ellipse and Polygon can be mixed since both contribute
    # signed area; an ellipse's weight is its area positioned at its center
    c1, c2 = Circle((0, 0), 1), Circle((4, 0), 1)
    assert centroid(c1, c2) == Point(2, 0)
    e = Ellipse((0, 0), 3, 1)
    p = Polygon((10, 0), (12, 0), (12, 2), (10, 2))
    assert (e.area, p.area, p.centroid) == (3*pi, 4, Point(11, 1))
    assert centroid(e, p) == Point(44, 4)/(3*pi + 4)
    assert centroid(p, e) == Point(44, 4)/(3*pi + 4)
    # mixtures with other entity types are still None
    assert centroid(e, Point(0, 0)) is None
    assert centroid(e, Segment((0, 0), (1, 1))) is None
    # a negatively oriented ellipse (negative hradius/vradius) contributes
    # negative signed area, like a hole
    p = Polygon((0, 0), (4, 0), (4, 4), (0, 4))
    h = Circle((1, 1), -1)
    assert centroid(p, h) == Point(32 - pi, 32 - pi)/(16 - pi)


def test_farthest_points_closest_points():
    from sympy.core.random import randint
    from sympy.utilities.iterables import subsets

    for how in (min, max):
        if how == min:
            func = closest_points
        else:
            func = farthest_points

        raises(ValueError, lambda: func(Point2D(0, 0), Point2D(0, 0)))

        # 3rd pt dx is close and pt is closer to 1st pt
        p1 = [Point2D(0, 0), Point2D(3, 0), Point2D(1, 1)]
        # 3rd pt dx is close and pt is closer to 2nd pt
        p2 = [Point2D(0, 0), Point2D(3, 0), Point2D(2, 1)]
        # 3rd pt dx is close and but pt is not closer
        p3 = [Point2D(0, 0), Point2D(3, 0), Point2D(1, 10)]
        # 3rd pt dx is not closer and it's closer to 2nd pt
        p4 = [Point2D(0, 0), Point2D(3, 0), Point2D(4, 0)]
        # 3rd pt dx is not closer and it's closer to 1st pt
        p5 = [Point2D(0, 0), Point2D(3, 0), Point2D(-1, 0)]
        # duplicate point doesn't affect outcome
        dup = [Point2D(0, 0), Point2D(3, 0), Point2D(3, 0), Point2D(-1, 0)]
        # symbolic
        x = Symbol('x', positive=True)
        s = [Point2D(a) for a in ((x, 1), (x + 3, 2), (x + 2, 2))]

        for points in (p1, p2, p3, p4, p5, dup, s):
            d = how(i.distance(j) for i, j in subsets(set(points), 2))
            ans = a, b = list(func(*points))[0]
            assert a.distance(b) == d
            assert ans == _ordered_points(ans)

        # if the following ever fails, the above tests were not sufficient
        # and the logical error in the routine should be fixed
        points = set()
        while len(points) != 7:
            points.add(Point2D(randint(1, 100), randint(1, 100)))
        points = list(points)
        d = how(i.distance(j) for i, j in subsets(points, 2))
        ans = a, b = list(func(*points))[0]
        assert a.distance(b) == d
        assert ans == _ordered_points(ans)

    # equidistant points
    a, b, c = (
        Point2D(0, 0), Point2D(1, 0), Point2D(S.Half, sqrt(3)/2))
    ans = {_ordered_points((i, j))
        for i, j in subsets((a, b, c), 2)}
    assert closest_points(b, c, a) == ans
    assert farthest_points(b, c, a) == ans

    # unique to farthest
    points = [(1, 1), (1, 2), (3, 1), (-5, 2), (15, 4)]
    assert farthest_points(*points) == {
        (Point2D(-5, 2), Point2D(15, 4))}
    points = [(1, -1), (1, -2), (3, -1), (-5, -2), (15, -4)]
    assert farthest_points(*points) == {
        (Point2D(-5, -2), Point2D(15, -4))}
    assert farthest_points((1, 1), (0, 0)) == {
        (Point2D(0, 0), Point2D(1, 1))}
    raises(ValueError, lambda: farthest_points((1, 1)))


def test_closest_points_rational_spacing():
    step = S.One/3
    for dx, dy in [(step, 0), (0, step)]:
        a, b, c = Point(0, 0), Point(dx, dy), Point(2*dx, 2*dy)
        assert closest_points(a, b, c) == {(a, b), (b, c)}


def test_closest_points_symbolic_spacing():
    x = Symbol('x', positive=True)
    a, b, c = Point(0, 0), Point(x + 1, 0), Point(2*x + 2, 0)
    assert closest_points(a, b, c) == {(a, b), (b, c)}


def test_closest_points_symbolic_ordering():
    x = Symbol('x', positive=True)
    a = Point(0, 0)
    for b, c in [(Point(x, 0), Point(2*x + 1, 0)),
                 (Point(0, x), Point(0, 2*x + 1)),
                 (Point(x, x), Point(2*x + 1, 2*x + 1))]:
        assert closest_points(a, b, c) == {(a, b)}


def test_algebraic_equilateral_triangle():
    s = 1 + sqrt(2)
    a, b, c = Point(0, 0), Point(s, sqrt(3)*s), Point(2*s, 0)
    pairs = {(a, b), (a, c), (b, c)}
    assert closest_points(a, b, c) == pairs
    assert farthest_points(a, b, c) == pairs


def test_symbolic_triangle_distances():
    x = Symbol('x', positive=True)
    s = x + 1
    a, b, c = Point(0, 0), Point(s, sqrt(3)*s), Point(2*s, 0)
    pairs = {(a, b), (a, c), (b, c)}
    assert closest_points(a, b, c) == pairs
    assert farthest_points(a, b, c) == pairs

    for height in (sqrt(3)*s + 1, sqrt(x + 3)*s):
        b = Point(s, height)
        assert closest_points(a, b, c) == {(a, c)}
        assert farthest_points(a, b, c) == {(a, b), (b, c)}


def test_closest_points_swapped_components():
    x = Symbol('x', positive=True)
    a, b, c = Point(0, 0), Point(x, 1), Point(x + 1, x + 1)
    assert closest_points(a, b, c) == {(a, b), (b, c)}


def test_farthest_points_symbolic_ordering():
    x = Symbol('x', positive=True)
    a, b, c = Point(0, 0), Point(0, 1), Point(1, x + 1)
    assert farthest_points(a, b, c) == {(a, c)}


def test_farthest_points_symbolic_gap():
    x = Symbol('x', real=True)
    y = Symbol('y', real=True)
    a, b = Point(0, 0), Point(1, x - y)
    assert farthest_points(a, b) == {(a, b)}


def test_closest_points_nonnegative_subexpression():
    x = Symbol('x', real=True)
    y = Symbol('y', real=True)
    s = (x - y)**2 + 1
    for step in (s, sqrt(s)):
        a, b = Point(0, 0), Point(0, step)
        assert closest_points(a, b, (0, 2*step + 1)) == {(a, b)}
        assert closest_points(a, b, (1, 2*step + 1)) == {(a, b)}
        c = Point(0, 2*step)
        assert closest_points(a, b, c) == {(a, b), (b, c)}
    x = Symbol('x', positive=True)
    y = Symbol('y', positive=True)
    s = x + 2*y
    a, b, c = Point(0, 0), Point(0, s), Point(s, -sqrt((x - y)**2 + 1))
    assert closest_points(a, b, c) == {(a, b)}


def test_farthest_points_nonnegative_subexpression():
    x = Symbol('x', real=True)
    y = Symbol('y', real=True)
    s = (x - y)**2 + 1
    for step in (s, sqrt(s)):
        a, b, c = Point(0, 0), Point(0, step), Point(1, 2*step + 1)
        assert farthest_points(a, b, c) == {(a, c)}


def test_closest_points_unevaluated():
    a, b, c = [Point(x, 0.2, evaluate=False) for x in (0.1, 0.2, 0.3)]
    expected = {(a, b), (b, c)}
    assert closest_points(a, b, c) == expected
    for d in (Point(S.Half, 10), Point(Float('0.5', 40), 10, evaluate=False),
              Point(0.10000000000000002, 10, evaluate=False)):
        assert closest_points(a, b, c, d) == expected
        assert closest_points(d, c, b, a, a) == expected


def test_farthest_points_unevaluated():
    a = Point(0.1, 0.1, evaluate=False)
    b = Point(0.2, 0.3, evaluate=False)
    c = Point(0.3, 0.1, evaluate=False)
    expected = {(a, b), (b, c)}
    assert farthest_points(a, b, c) == expected
    for d in (Point(S.One/5, S.One/5), Point(Float('0.2', 40), 0.2, evaluate=False),
              Point(0.20000000000000004, 0.2, evaluate=False)):
        assert farthest_points(a, b, c, d) == expected
        assert farthest_points(d, c, b, a, a) == expected


@pytest.mark.thread_unsafe(reason="changes global string printer settings")
def test_point_distances_independent_of_print_precision():
    a, b, c = [Point(x, 0.1, evaluate=False) for x in (0.1, 0.2, 0.3)]
    d = Point(0.2, 0.3, evaluate=False)
    old_dps = StrPrinter._global_settings.get('dps')
    try:
        StrPrinter.set_global_settings(dps=30)
        assert closest_points(a, b, c) == {(a, b), (b, c)}
        assert farthest_points(a, c, d) == {(a, d), (d, c)}
    finally:
        if old_dps is None:
            del StrPrinter._global_settings['dps']
        else:
            StrPrinter.set_global_settings(dps=old_dps)


def test_distinct_unevaluated_points():
    a = Point(S.One/3, 0)
    b = Point(0.333333333333333, 0, evaluate=False)
    c = Point(1, 0)
    assert closest_points(a, b) == {(b, a)}
    assert farthest_points(a, b) == {(b, a)}
    assert closest_points(a, b, c) == {(b, a)}
    assert farthest_points(a, b, c) == {(b, c)}

    p = Point(0.1, 0, evaluate=False)
    q = Point(0.10000000000000002, 0, evaluate=False)
    assert closest_points(p, q, c) == {(p, q)}
    assert farthest_points(p, q, c) == {(p, c)}

    r = Point(S.One/10, 0)
    assert closest_points(p, r, p) == {(r, p)}
    assert farthest_points(p, r, p) == {(r, p)}


def test_coincident_unevaluated_points():
    a = Point(S.One/10, 0)
    b = Point(0.1, 0, evaluate=False)
    c = Point(S.Half, 0)
    d = Point(0.5, 0, evaluate=False)
    for points in [(a, b, c, d), (d, c, b, a, b)]:
        assert closest_points(*points) == {(a, b), (c, d)}
        assert farthest_points(*points) == {(a, c), (a, d), (b, c), (b, d)}

    p = Point(0.5, 0, 1, evaluate=False)
    q = Point(S.Half, 0, 1)
    raises(ValueError, lambda: farthest_points(p, q))


def test_unevaluated_points_extreme_scales():
    a = Point(0, 0)
    for step in (Float('1e-5000', 30), Float('1e5000', 30)):
        b = Point(step, 0, evaluate=False)
        c = Point(2*step, 0, evaluate=False)
        assert closest_points(a, b, c) == {(a, b), (b, c)}
        assert farthest_points(a, b, c) == {(a, c)}


def test_closest_and_farthest_points_nearly_equilateral():
    a, b, c = Point(0, 0), Point(109552575, 189750626), Point(219105150, 0)
    assert a.distance(b)**2 == b.distance(c)**2 == a.distance(c)**2 + 1
    assert closest_points(a, b, c) == {(a, c)}
    assert farthest_points(a, b, c) == {(a, b), (b, c)}


def test_are_coplanar():
    a = Line3D(Point3D(5, 0, 0), Point3D(1, -1, 1))
    b = Line3D(Point3D(0, -2, 0), Point3D(3, 1, 1))
    c = Line3D(Point3D(0, -1, 0), Point3D(5, -1, 9))
    d = Line(Point2D(0, 3), Point2D(1, 5))

    assert are_coplanar(a, b, c) == False
    assert are_coplanar(a, d) == False
