from __future__ import annotations
from sympy.testing.pytest import slow
from sympy.core.cache import clear_cache
from sympy.core.function import diff
from sympy.core.function import expand
from sympy.core.numbers import (E, I, Rational, pi)
from sympy.core.singleton import S
from sympy.core.symbol import (Symbol, symbols)
from sympy.functions.elementary.complexes import (Abs, conjugate, im, re, sign)
from sympy.functions.elementary.exponential import (exp, log)
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.functions.elementary.trigonometric import (acos, asin, cos, sin, atan2, atan, sinc)
from sympy.integrals.integrals import integrate
from sympy.matrices.dense import Matrix
from sympy.simplify import simplify
from sympy.simplify.trigsimp import trigsimp
from sympy.algebras.quaternion import Quaternion
from sympy.testing.pytest import raises
import math
from itertools import permutations, product

w, x, y, z = symbols('w:z')
phi = symbols('phi')

def test_quaternion_construction():
    q = Quaternion(w, x, y, z)
    assert q + q == Quaternion(2*w, 2*x, 2*y, 2*z)

    q2 = Quaternion.from_axis_angle((sqrt(3)/3, sqrt(3)/3, sqrt(3)/3),
                                    pi*Rational(2, 3))
    assert q2 == Quaternion(S.Half, S.Half,
                            S.Half, S.Half)

    M = Matrix([[cos(phi), -sin(phi), 0], [sin(phi), cos(phi), 0], [0, 0, 1]])
    q3 = trigsimp(Quaternion.from_rotation_matrix(M))
    assert q3 == Quaternion(
        sqrt(2)*sqrt(cos(phi) + 1)/2, 0, 0, sqrt(2 - 2*cos(phi))*(-sign(sin(phi))**2 + sign(sin(phi)) + 1)/2)

    # 180-degree rotations (symmetric rotation matrices)
    Rx = Matrix([[1, 0, 0], [0, -1, 0], [0, 0, -1]])
    Ry = Matrix([[-1, 0, 0], [0, 1, 0], [0, 0, -1]])
    Rz = Matrix([[-1, 0, 0], [0, -1, 0], [0, 0, 1]])
    assert Quaternion.from_rotation_matrix(Rx) == Quaternion(0, 1, 0, 0)
    assert Quaternion.from_rotation_matrix(Ry) == Quaternion(0, 0, 1, 0)
    assert Quaternion.from_rotation_matrix(Rz) == Quaternion(0, 0, 0, 1)

    for q_orig in [
        Quaternion(0, 1, 0, 0),
        Quaternion(0, 0, 1, 0),
        Quaternion(0, 0, 0, 1),
        Quaternion(0, sqrt(2)/2, sqrt(2)/2, 0),
        Quaternion(0, sqrt(3)/3, sqrt(3)/3, sqrt(3)/3),
    ]:
        R_mat = q_orig.to_rotation_matrix()
        q_rec = Quaternion.from_rotation_matrix(R_mat)
        assert q_rec.norm() == 1
        assert (R_mat - q_rec.to_rotation_matrix()).applyfunc(simplify) == Matrix.zeros(3, 3)

    # Substitution consistency for symbolic rotation matrices (including 180-degree rotations)
    _s = Symbol("t", real=True)
    _m = Matrix([
        [cos(2 * _s), sin(2 * _s), 0],
        [sin(2 * _s), -cos(2 * _s), 0],
        [0, 0, -1]
    ])
    for angle in [0, pi / 6, pi / 4, pi / 3, pi / 2, 2 * pi / 3, 3 * pi / 4, pi]:
        q_sub_first = Quaternion.from_rotation_matrix(_m.subs(_s, angle))
        q_sym_sub = Quaternion.from_rotation_matrix(_m).subs(_s, angle)
        assert q_sub_first == q_sym_sub

    _m2 = Matrix([
        [-1, 0, 0],
        [0, cos(2 * _s), sin(2 * _s)],
        [0, sin(2 * _s), -cos(2 * _s)]
    ])
    for angle in [0, pi / 6, pi / 4, pi / 3, pi / 2, 2 * pi / 3, 3 * pi / 4, pi]:
        q_sub_first = Quaternion.from_rotation_matrix(_m2.subs(_s, angle))
        q_sym_sub = Quaternion.from_rotation_matrix(_m2).subs(_s, angle)
        assert q_sub_first == q_sym_sub

    nc = Symbol('nc', commutative=False)
    raises(ValueError, lambda: Quaternion(w, x, nc, z))


def test_quaternion_construction_norm():
    q1 = Quaternion(*symbols('a:d'))

    q2 = Quaternion(w, x, y, z)
    assert expand((q1*q2).norm()**2 - (q1.norm()**2 * q2.norm()**2)) == 0

    q3 = Quaternion(w, x, y, z, norm=1)
    assert (q1 * q3).norm() == q1.norm()


def test_issue_25254():
    # calculating the inverse cached the norm which caused problems
    # when multiplying
    p = Quaternion(1, 0, 0, 0)
    q = Quaternion.from_axis_angle((1, 1, 1), 3 * math.pi/4)
    qi = q.inverse()  # this operation cached the norm
    test = q * p * qi
    assert ((test - p).norm() < 1E-10)


def test_to_and_from_Matrix():
    q = Quaternion(w, x, y, z)
    q_full = Quaternion.from_Matrix(q.to_Matrix())
    q_vect = Quaternion.from_Matrix(q.to_Matrix(True))
    assert (q - q_full).is_zero_quaternion()
    assert (q.vector_part() - q_vect).is_zero_quaternion()


def test_product_matrices():
    q1 = Quaternion(w, x, y, z)
    q2 = Quaternion(*(symbols("a:d")))
    assert (q1 * q2).to_Matrix() == q1.product_matrix_left * q2.to_Matrix()
    assert (q1 * q2).to_Matrix() == q2.product_matrix_right * q1.to_Matrix()

    R1 = (q1.product_matrix_left * q1.product_matrix_right.T)[1:, 1:]
    R2 = simplify(q1.to_rotation_matrix()*q1.norm()**2)
    assert R1 == R2


def test_quaternion_axis_angle():

    test_data = [ # axis, angle, expected_quaternion
        ((1, 0, 0), 0, (1, 0, 0, 0)),
        ((1, 0, 0), pi/2, (sqrt(2)/2, sqrt(2)/2, 0, 0)),
        ((0, 1, 0), pi/2, (sqrt(2)/2, 0, sqrt(2)/2, 0)),
        ((0, 0, 1), pi/2, (sqrt(2)/2, 0, 0, sqrt(2)/2)),
        ((1, 0, 0), pi, (0, 1, 0, 0)),
        ((0, 1, 0), pi, (0, 0, 1, 0)),
        ((0, 0, 1), pi, (0, 0, 0, 1)),
        ((1, 1, 1), pi, (0, 1/sqrt(3),1/sqrt(3),1/sqrt(3))),
        ((sqrt(3)/3, sqrt(3)/3, sqrt(3)/3), pi*2/3, (S.Half, S.Half, S.Half, S.Half))
    ]

    for axis, angle, expected in test_data:
        assert Quaternion.from_axis_angle(axis, angle) == Quaternion(*expected)


def test_quaternion_axis_angle_simplification():
    result = Quaternion.from_axis_angle((1, 2, 3), asin(4))
    assert result.a == cos(asin(4)/2)
    assert result.b == sqrt(14)*sin(asin(4)/2)/14
    assert result.c == sqrt(14)*sin(asin(4)/2)/7
    assert result.d == 3*sqrt(14)*sin(asin(4)/2)/14


def test_quaternion_complex_real_addition():
    a = symbols("a", complex=True)
    b = symbols("b", real=True)
    # This symbol is not complex:
    c = symbols("c", commutative=False)

    q = Quaternion(w, x, y, z)
    assert a + q == Quaternion(w + re(a), x + im(a), y, z)
    assert 1 + q == Quaternion(1 + w, x, y, z)
    assert I + q == Quaternion(w, 1 + x, y, z)
    assert b + q == Quaternion(w + b, x, y, z)
    raises(ValueError, lambda: c + q)
    raises(ValueError, lambda: q * c)
    raises(ValueError, lambda: c * q)

    assert -q == Quaternion(-w, -x, -y, -z)

    q1 = Quaternion(3 + 4*I, 2 + 5*I, 0, 7 + 8*I, real_field = False)
    q2 = Quaternion(1, 4, 7, 8)

    assert q1 + (2 + 3*I) == Quaternion(5 + 7*I, 2 + 5*I, 0, 7 + 8*I)
    assert q2 + (2 + 3*I) == Quaternion(3, 7, 7, 8)
    assert q1 * (2 + 3*I) == \
    Quaternion((2 + 3*I)*(3 + 4*I), (2 + 3*I)*(2 + 5*I), 0, (2 + 3*I)*(7 + 8*I))
    assert q2 * (2 + 3*I) == Quaternion(-10, 11, 38, -5)

    q1 = Quaternion(1, 2, 3, 4)
    q0 = Quaternion(0, 0, 0, 0)
    assert q1 + q0 == q1
    assert q1 - q0 == q1
    assert q1 - q1 == q0


def test_quaternion_subs():
    q = Quaternion.from_axis_angle((0, 0, 1), phi)
    assert q.subs(phi, 0) == Quaternion(1, 0, 0, 0)


def test_quaternion_evalf():
    assert (Quaternion(sqrt(2), 0, 0, sqrt(3)).evalf() ==
            Quaternion(sqrt(2).evalf(), 0, 0, sqrt(3).evalf()))
    assert (Quaternion(1/sqrt(2), 0, 0, 1/sqrt(2)).evalf() ==
            Quaternion((1/sqrt(2)).evalf(), 0, 0, (1/sqrt(2)).evalf()))


def test_quaternion_log_real():
    x = Symbol('x', real=True, nonzero=True)
    q = Quaternion(x, 0, 0, 0)

    for n, angle in [(2, 0), (-2, pi)]:
        p = Quaternion(n, 0, 0, 0)
        assert p.log() == Quaternion(log(2), angle, 0, 0)
        assert p.log().exp() == p
        assert q.log().subs(x, n) == p.log()

    raises(ValueError, lambda: Quaternion(0, 0, 0, 0).log())


def test_quaternion_functions():
    q = Quaternion(w, x, y, z)
    q1 = Quaternion(1, 2, 3, 4)
    q0 = Quaternion(0, 0, 0, 0)

    assert conjugate(q) == Quaternion(w, -x, -y, -z)
    assert q.norm() == sqrt(w**2 + x**2 + y**2 + z**2)
    assert q.normalize() == Quaternion(w, x, y, z) / sqrt(w**2 + x**2 + y**2 + z**2)
    assert q.inverse() == Quaternion(w, -x, -y, -z) / (w**2 + x**2 + y**2 + z**2)
    assert q.inverse() == q.pow(-1)
    raises(ValueError, lambda: q0.inverse())
    assert q.pow(2) == Quaternion(w**2 - x**2 - y**2 - z**2, 2*w*x, 2*w*y, 2*w*z)
    assert q**(2) == Quaternion(w**2 - x**2 - y**2 - z**2, 2*w*x, 2*w*y, 2*w*z)
    assert q1.pow(-2) == Quaternion(
        Rational(-7, 225), Rational(-1, 225), Rational(-1, 150), Rational(-2, 225))
    assert q1**(-2) == Quaternion(
        Rational(-7, 225), Rational(-1, 225), Rational(-1, 150), Rational(-2, 225))
    assert q1.pow(-0.5) == NotImplemented # type: ignore
    raises(TypeError, lambda: q1**(-0.5))

    assert q1.exp() == Quaternion(
        E * cos(sqrt(29)),
        2 * E * sinc(sqrt(29)),
        3 * E * sinc(sqrt(29)),
        4 * E * sinc(sqrt(29)))

    # exp of a purely real quaternion must not divide by a zero vector norm
    assert q0.exp() == Quaternion(1, 0, 0, 0)
    assert Quaternion(2, 0, 0, 0).exp() == Quaternion(exp(2), 0, 0, 0)
    assert Quaternion(x, 0, 0, 0).exp() == Quaternion(exp(x), 0, 0, 0)

    qc = Quaternion(0, 1, I, 0, real_field=False)
    assert qc*qc == Quaternion(0, 0, 0, 0)
    assert qc.exp() == Quaternion(1, 1, I, 0)

    assert q1.log() == \
    Quaternion(log(sqrt(30)),
               2 * sqrt(29) * acos(sqrt(30)/30) / 29,
               3 * sqrt(29) * acos(sqrt(30)/30) / 29,
               4 * sqrt(29) * acos(sqrt(30)/30) / 29)
    raises(ValueError, lambda: q0.log())


    assert q1.pow_cos_sin(2) == \
    Quaternion(30 * cos(2 * acos(sqrt(30)/30)),
               60 * sqrt(29) * sin(2 * acos(sqrt(30)/30)) / 29,
               90 * sqrt(29) * sin(2 * acos(sqrt(30)/30)) / 29,
               120 * sqrt(29) * sin(2 * acos(sqrt(30)/30)) / 29)

    assert diff(Quaternion(x, x, x, x), x) == Quaternion(1, 1, 1, 1)
    assert Quaternion(x, 0, 0, 0).exp().diff(x) == \
        Quaternion(exp(x), 0, 0, 0)

    assert integrate(Quaternion(x, x, x, x), x) == \
    Quaternion(x**2 / 2, x**2 / 2, x**2 / 2, x**2 / 2)

    assert Quaternion(1, x, x**2, x**3).integrate(x) == \
    Quaternion(x, x**2/2, x**3/3, x**4/4)

    assert Quaternion(sin(x), cos(x), sin(2*x), cos(2*x)).integrate(x) == \
    Quaternion(-cos(x), sin(x), -cos(2*x)/2, sin(2*x)/2)

    assert Quaternion(x**2, y**2, z**2, x*y*z).integrate(x, y) == \
    Quaternion(x**3*y/3, x*y**3/3, x*y*z**2, x**2*y**2*z/4)

    assert Quaternion.rotate_point((1, 1, 1), q1) == (S.One / 5, 1, S(7) / 5)
    n = Symbol('n')
    raises(TypeError, lambda: q1**n)
    n = Symbol('n', integer=True)
    raises(TypeError, lambda: q1**n)

    assert Quaternion(22, 23, 55, 8).scalar_part() == 22
    assert Quaternion(w, x, y, z).scalar_part() == w

    assert Quaternion(22, 23, 55, 8).vector_part() == Quaternion(0, 23, 55, 8)
    assert Quaternion(w, x, y, z).vector_part() == Quaternion(0, x, y, z)

    assert q1.axis() == Quaternion(0, 2*sqrt(29)/29, 3*sqrt(29)/29, 4*sqrt(29)/29)
    assert q1.axis().pow(2) == Quaternion(-1, 0, 0, 0)
    assert q0.axis().scalar_part() == 0
    assert (q.axis() == Quaternion(0,
                                   x/sqrt(x**2 + y**2 + z**2),
                                   y/sqrt(x**2 + y**2 + z**2),
                                   z/sqrt(x**2 + y**2 + z**2)))

    assert q0.is_pure() is True
    assert q1.is_pure() is False
    assert Quaternion(0, 0, 0, 3).is_pure() is True
    assert Quaternion(0, 2, 10, 3).is_pure() is True
    assert Quaternion(w, 2, 10, 3).is_pure() is None

    assert q1.angle() == 2*atan(sqrt(29))
    assert q.angle() == 2*atan2(sqrt(x**2 + y**2 + z**2), w)

    assert Quaternion.arc_coplanar(q1, Quaternion(2, 4, 6, 8)) is True
    assert Quaternion.arc_coplanar(q1, Quaternion(1, -2, -3, -4)) is True
    assert Quaternion.arc_coplanar(q1, Quaternion(1, 8, 12, 16)) is True
    assert Quaternion.arc_coplanar(q1, Quaternion(1, 2, 3, 4)) is True
    assert Quaternion.arc_coplanar(q1, Quaternion(w, 4, 6, 8)) is True
    assert Quaternion.arc_coplanar(q1, Quaternion(2, 7, 4, 1)) is False
    assert Quaternion.arc_coplanar(q1, Quaternion(w, x, y, z)) is None
    raises(ValueError, lambda: Quaternion.arc_coplanar(q1, q0))

    assert Quaternion.vector_coplanar(
        Quaternion(0, 8, 12, 16),
        Quaternion(0, 4, 6, 8),
        Quaternion(0, 2, 3, 4)) is True
    assert Quaternion.vector_coplanar(
        Quaternion(0, 0, 0, 0), Quaternion(0, 4, 6, 8), Quaternion(0, 2, 3, 4)) is True
    assert Quaternion.vector_coplanar(
        Quaternion(0, 8, 2, 6), Quaternion(0, 1, 6, 6), Quaternion(0, 0, 3, 4)) is False
    assert Quaternion.vector_coplanar(
        Quaternion(0, 1, 3, 4),
        Quaternion(0, 4, w, 6),
        Quaternion(0, 6, 8, 1)) is None
    raises(ValueError, lambda:
        Quaternion.vector_coplanar(q0, Quaternion(0, 4, 6, 8), q1))

    assert Quaternion(0, 1, 2, 3).parallel(Quaternion(0, 2, 4, 6)) is True
    assert Quaternion(0, 1, 2, 3).parallel(Quaternion(0, 2, 2, 6)) is False
    assert Quaternion(0, 1, 2, 3).parallel(Quaternion(w, x, y, 6)) is None
    raises(ValueError, lambda: q0.parallel(q1))

    assert Quaternion(0, 1, 2, 3).orthogonal(Quaternion(0, -2, 1, 0)) is True
    assert Quaternion(0, 2, 4, 7).orthogonal(Quaternion(0, 2, 2, 6)) is False
    assert Quaternion(0, 2, 4, 7).orthogonal(Quaternion(w, x, y, 6)) is None
    raises(ValueError, lambda: q0.orthogonal(q1))

    assert q1.index_vector() == Quaternion(
        0, 2*sqrt(870)/29,
        3*sqrt(870)/29,
        4*sqrt(870)/29)
    assert Quaternion(0, 3, 9, 4).index_vector() == Quaternion(0, 3, 9, 4)

    assert Quaternion(4, 3, 9, 4).mensor() == log(sqrt(122))
    assert Quaternion(3, 3, 0, 2).mensor() == log(sqrt(22))

    assert q0.is_zero_quaternion() is True
    assert q1.is_zero_quaternion() is False
    assert Quaternion(w, 0, 0, 0).is_zero_quaternion() is None

def test_quaternion_conversions():
    q1 = Quaternion(1, 2, 3, 4)

    assert q1.to_axis_angle() == ((2 * sqrt(29)/29,
                                   3 * sqrt(29)/29,
                                   4 * sqrt(29)/29),
                                   2 * acos(sqrt(30)/30))

    assert (q1.to_rotation_matrix() ==
            Matrix([[Rational(-2, 3), Rational(2, 15), Rational(11, 15)],
                    [Rational(2, 3), Rational(-1, 3), Rational(2, 3)],
                    [Rational(1, 3), Rational(14, 15), Rational(2, 15)]]))

    assert (q1.to_rotation_matrix((1, 1, 1)) ==
            Matrix([
                [Rational(-2, 3), Rational(2, 15), Rational(11, 15), Rational(4, 5)],
                [Rational(2, 3), Rational(-1, 3), Rational(2, 3), S.Zero],
                [Rational(1, 3), Rational(14, 15), Rational(2, 15), Rational(-2, 5)],
                [S.Zero, S.Zero, S.Zero, S.One]]))

    theta = symbols("theta", real=True)
    q2 = Quaternion(cos(theta/2), 0, 0, sin(theta/2))

    assert trigsimp(q2.to_rotation_matrix()) == Matrix([
                                               [cos(theta), -sin(theta), 0],
                                               [sin(theta),  cos(theta), 0],
                                               [0,           0,          1]])

    assert q2.to_axis_angle() == ((0, 0, sin(theta/2)/Abs(sin(theta/2))),
                                   2*acos(cos(theta/2)))

    assert trigsimp(q2.to_rotation_matrix((1, 1, 1))) == Matrix([
               [cos(theta), -sin(theta), 0, sin(theta) - cos(theta) + 1],
               [sin(theta),  cos(theta), 0, -sin(theta) - cos(theta) + 1],
               [0,           0,          1,  0],
               [0,           0,          0,  1]])


def test_rotation_matrix_homogeneous():
    q = Quaternion(w, x, y, z)
    R1 = q.to_rotation_matrix(homogeneous=True) * q.norm()**2
    R2 = simplify(q.to_rotation_matrix(homogeneous=False) * q.norm()**2)
    assert R1 == R2


def test_quaternion_rotation_iss1593():
    """
    There was a sign mistake in the definition,
    of the rotation matrix. This tests that particular sign mistake.
    See issue 1593 for reference.
    See wikipedia
    https://en.wikipedia.org/wiki/Quaternions_and_spatial_rotation#Quaternion-derived_rotation_matrix
    for the correct definition
    """
    q = Quaternion(cos(phi/2), sin(phi/2), 0, 0)
    assert(trigsimp(q.to_rotation_matrix()) == Matrix([
                [1,        0,         0],
                [0, cos(phi), -sin(phi)],
                [0, sin(phi),  cos(phi)]]))


def test_quaternion_multiplication():
    q1 = Quaternion(3 + 4*I, 2 + 5*I, 0, 7 + 8*I, real_field = False)
    q2 = Quaternion(1, 2, 3, 5)
    q3 = Quaternion(1, 1, 1, y)

    assert Quaternion._generic_mul(S(4), S.One) == 4
    assert (Quaternion._generic_mul(S(4), q1) ==
            Quaternion(12 + 16*I, 8 + 20*I, 0, 28 + 32*I))
    assert q2.mul(2) == Quaternion(2, 4, 6, 10)
    assert q2.mul(q3) == Quaternion(-5*y - 4, 3*y - 2, 9 - 2*y, y + 4)
    assert q2.mul(q3) == q2*q3

    z = symbols('z', complex=True)
    z_quat = Quaternion(re(z), im(z), 0, 0)
    q = Quaternion(*symbols('q:4', real=True))

    assert z * q == z_quat * q
    assert q * z == q * z_quat


def test_issue_16318():
    #for rtruediv
    q0 = Quaternion(0, 0, 0, 0)
    raises(ValueError, lambda: 1/q0)
    #for rotate_point
    q = Quaternion(1, 2, 3, 4)
    (axis, angle) = q.to_axis_angle()
    assert Quaternion.rotate_point((1, 1, 1), (axis, angle)) == (S.One / 5, 1, S(7) / 5)
    #test for to_axis_angle
    q = Quaternion(-1, 1, 1, 1)
    axis, angle = q.to_axis_angle()
    assert sum(i**2 for i in axis) == 1
    assert cos(angle/2) == q.normalize().a


@slow
def test_to_euler():
    q = Quaternion(w, x, y, z)
    q_normalized = q.normalize()

    seqs = ['zxy', 'zyx', 'zyz', 'zxz']
    seqs += [seq.upper() for seq in seqs]

    for seq in seqs:
        euler_from_q = q.to_euler(seq)
        q_back = simplify(Quaternion.from_euler(euler_from_q, seq))
        assert q_back == q_normalized


def test_to_euler_iss24504():
    """
    There was a mistake in the degenerate case testing
    See issue 24504 for reference.
    """
    q = Quaternion.from_euler((phi, 0, 0), 'zyz')
    assert trigsimp(q.to_euler('zyz'), inverse=True) == (phi, 0, 0)


def test_to_euler_numerical_singilarities():

    def test_one_case(angles, seq):
        q = Quaternion.from_euler(angles, seq)
        assert q.to_euler(seq) == angles

    # symmetric
    test_one_case((pi/2,  0, 0), 'zyz')
    test_one_case((pi/2,  0, 0), 'ZYZ')
    test_one_case((pi/2,  pi, 0), 'zyz')
    test_one_case((pi/2,  pi, 0), 'ZYZ')

    # asymmetric
    test_one_case((pi/2,  pi/2, 0), 'zyx')
    test_one_case((pi/2,  -pi/2, 0), 'zyx')
    test_one_case((pi/2,  pi/2, 0), 'ZYX')
    test_one_case((pi/2,  -pi/2, 0), 'ZYX')


@slow
def test_to_euler_options():
    def test_one_case(q):
        angles1 = Matrix(q.to_euler(seq, True, True))
        angles2 = Matrix(q.to_euler(seq, False, False))
        angle_errors = simplify(angles1-angles2).evalf()
        for angle_error in angle_errors:
            # forcing angles to set {-pi, pi}
            angle_error = (angle_error + pi) % (2 * pi) - pi
            assert angle_error < 10e-7

    for xyz in ('xyz', 'XYZ'):
        for seq_tuple in permutations(xyz):
            for symmetric in (True, False):
                if symmetric:
                    seq = ''.join([seq_tuple[0], seq_tuple[1], seq_tuple[0]])
                else:
                    seq = ''.join(seq_tuple)

                for e1, e2, e3, e4 in product([-1, 0, 1], repeat=4):
                    q = Quaternion(e1, e2, e3, e4)
                    if not q.is_zero_quaternion():
                        test_one_case(q)


def test_issue_28556():
    """Test that Quaternion.log handles purely real quaternions correctly."""
    # Test positive real quaternion
    q1 = Quaternion(1, 0, 0, 0)
    result1 = q1.log()
    assert result1 == Quaternion(0, 0, 0, 0)  # log(1) = 0

    # Test another positive real quaternion
    q2 = Quaternion(E, 0, 0, 0)
    result2 = q2.log()
    assert result2 == Quaternion(1, 0, 0, 0)  # log(e) = 1

    # Test symbolic real quaternion
    r = Symbol('r', positive=True)
    q3 = Quaternion(r, 0, 0, 0)
    result3 = q3.log()
    assert result3 == Quaternion(log(r), 0, 0, 0)


def test_issue_30560():
    from sympy import sqrt, Rational, cosh, tanh, Symbol, I, S
    from sympy.algebras.quaternion import Quaternion
    t = Symbol("t", real=True)
    tq = Rational(3,4)

    q = Quaternion(
        2**tq*sqrt(sqrt(2) + 2)*sqrt(cosh(t) + 1)/(4*sqrt(cosh(t))),
        2**tq*sqrt(sqrt(2) + 2)*sqrt(cosh(t))*tanh(t)/(4*sqrt(cosh(t) + 1)),
        2**tq*sqrt(2 - sqrt(2))*sqrt(cosh(t) + 1)/(4*sqrt(cosh(t))),
        (-2**tq*sqrt(2 - sqrt(2))*sqrt(cosh(t))*tanh(t)/(4*sqrt(cosh(t) + 1)))
    )

    # Norm should be purely real (evaluates exactly to 2**(1/4))
    assert q.norm() == 2**(S(1)/4)

    # Inverse components should be purely real
    inv = q.inverse()
    assert not inv.has(I)


def test_leading_sign():
    from sympy.algebras.quaternion import leading_sign
    assert leading_sign() == 1
    assert leading_sign(0) == 1
    assert leading_sign(0, 0) == 1
    assert leading_sign(5) == 1
    assert leading_sign(-3) == -1
    assert leading_sign(0, 4) == 1
    assert leading_sign(0, -7) == -1
    assert leading_sign(0, 0, -2) == -1
    assert leading_sign(3, -5) == 1
    assert leading_sign(-3, 5) == -1

    _x = Symbol('x')
    assert leading_sign(_x) == -sign(_x)**2 + sign(_x) + 1

def test_issue_31799():
    for a in (1, -1):
        axis, angle = Quaternion(a, 0, 0, 0).to_axis_angle()
        assert axis == (1, 0, 0)
        assert cos(angle) == 1
    q = Quaternion(1, 1, I, 0, real_field=False)
    axis, angle = q.to_axis_angle()
    assert angle == 0
    assert axis != (S.One, S.Zero, S.Zero)


def test_quaternion_real_field_preservation():
    q = Quaternion(1 + I, 2, 0, 1, real_field=False)
    expected_inv = Quaternion(
        Rational(7, 29) + Rational(3, 29)*I,
        Rational(-10, 29) + Rational(4, 29)*I,
        0,
        Rational(-5, 29) + Rational(2, 29)*I,
        real_field=False,
    )
    q_inv = q.inverse()
    assert q_inv.real_field is False
    assert [simplify(c) for c in q_inv.args] == list(expected_inv.args)
    assert (q.product_matrix_left.inv() * Matrix([1, 0, 0, 0])).applyfunc(simplify) == (
        q_inv.to_Matrix().applyfunc(simplify)
    )
    assert (q * q_inv).real_field is False
    assert [simplify(c) for c in (q * q_inv).args] == [1, 0, 0, 0]
    assert (q_inv * q).real_field is False
    assert [simplify(c) for c in (q_inv * q).args] == [1, 0, 0, 0]
    assert [simplify(c) for c in (q * q**-1).args] == [1, 0, 0, 0]

    qc = Quaternion(2, 3, 5, 7, real_field=False)
    qr = Quaternion(1, 0, 0, 0)
    qc_I = Quaternion(2*I, 3*I, 5*I, 7*I, real_field=False)

    assert qc * I == qc_I
    assert (qc * I).real_field is False
    assert (I * qc) == qc_I
    assert (I * qc).real_field is False

    assert (-qc).real_field is False
    assert (-qc) * I == -(qc * I)

    assert (qc + 0).real_field is False
    assert (qc + 0) * I == qc_I
    assert (qc + (1 + I)).real_field is False
    assert (qc - 0).real_field is False
    assert (qc + qr).real_field is False
    assert (qr + qc).real_field is False
    assert (qc - qr).real_field is False

    assert (qc * qc).real_field is False
    assert (qc * qc) * I == qc * (qc * I)
    assert (qc * qr).real_field is False
    assert (qr * qc).real_field is False
    assert (2 * qc).real_field is False
    assert (qc * 2).real_field is False
    assert (qc / 2).real_field is False
    assert (2 / qc).real_field is False

    assert qc.conjugate().real_field is False
    assert qc.conjugate() * I == Quaternion(2*I, -3*I, -5*I, -7*I, real_field=False)
    assert qc.normalize().real_field is False
    assert (qc**0).real_field is False
    assert (qc**1).real_field is False
    assert (qc**2).real_field is False
    assert (qc**2) * I == qc * (qc * I)
    assert (qc**-2).real_field is False

    q_pcs = q.pow_cos_sin(2)
    assert q_pcs.real_field is False
    assert all(abs((a - b).evalf()) < 1e-12 for a, b in zip(q_pcs.args, (q**2).args))

    assert qc.exp().real_field is False
    assert qc.log().real_field is False
    assert Quaternion(2, 0, 0, 0, real_field=False).log().real_field is False
    assert qc.evalf().real_field is False
    assert qc.subs(x, 1).real_field is False
    assert qc.subs(x, 1) * I == qc_I
    assert Quaternion(x, I*x, 0, 1, real_field=False).subs(x, 2).real_field is False
    assert Quaternion(x, x**2, 0, I*x, real_field=False).diff(x).real_field is False
    assert Quaternion(x, x**2, 0, I*x, real_field=False).integrate(x).real_field is False
    assert qc.vector_part().real_field is False
    assert qc.axis().real_field is False
    assert qc.index_vector().real_field is False

    q_real = Quaternion(1, 2, 3, 4)
    assert (q_real + qr).real_field is True
    assert (q_real * qr).real_field is True
    assert (-q_real).real_field is True


def test_quaternion_is_zero_complex_null():
    z1 = Quaternion(1, I, 0, 0, real_field=False)
    assert z1.norm() == 0
    assert z1.is_zero_quaternion() is False
    raises(ValueError, lambda: z1.to_euler('xyz'))
    raises(ValueError, lambda: z1.inverse())

    n = Quaternion(0, 1, I, 0, real_field=False)
    k = Quaternion(0, 0, 0, 1)
    assert n.norm() == 0
    assert n.is_zero_quaternion() is False
    assert n.parallel(k) is False
    assert n.orthogonal(n) is True
    assert n.orthogonal(Quaternion(0, 1, -I, 0, real_field=False)) is False

    assert Quaternion(x, I*x, 0, 0, real_field=False).is_zero_quaternion() is None
    nz = Symbol('nz', nonzero=True)
    assert Quaternion(nz, I*nz, 0, 0, real_field=False).is_zero_quaternion() is False
    assert Quaternion(0, 0, 0, 0, real_field=False).is_zero_quaternion() is True
    assert Quaternion(1, w, x, y).is_zero_quaternion() is False
    assert Quaternion(w, x, y, z, norm=1).is_zero_quaternion() is False

    t = Symbol('t', real=True)
    assert Quaternion(cos(t), sin(t), 0, 0).is_zero_quaternion() is False
    assert Quaternion(0, cos(t), sin(t), 0).parallel(k) is False
    assert Quaternion(cos(t)**2 + sin(t)**2 - 1, 0, 0, 0).is_zero_quaternion() is True
    assert Quaternion(x, I*x, 0, 0).is_zero_quaternion() is None


def test_quaternion_real_field_cache_isolation():
    clear_cache()
    assert Quaternion(1, real_field=False).conjugate().real_field is False
    assert Quaternion(1).conjugate().real_field is True
    assert Quaternion(1).conjugate() * I == Quaternion(0, 1, 0, 0)

    clear_cache()
    assert conjugate(Quaternion(1, real_field=False)).real_field is False
    assert conjugate(Quaternion(1)).real_field is True
    assert conjugate(Quaternion(1)) * I == Quaternion(0, 1, 0, 0)

    clear_cache()
    assert Quaternion(1).conjugate().real_field is True
    assert Quaternion(1, real_field=False).conjugate().real_field is False
    assert Quaternion(1, real_field=False).conjugate() * I == Quaternion(I, 0, 0, 0, real_field=False)

    clear_cache()
    c_c = conjugate(Quaternion(1, real_field=False), evaluate=False)
    c_r = conjugate(Quaternion(1), evaluate=False)
    assert c_c.doit().real_field is False
    assert c_r.doit().real_field is True

    clear_cache()
    assert Quaternion(1, real_field=False).subs(x, 2).real_field is False
    assert Quaternion(1).subs(x, 2).real_field is True
    assert Quaternion(1).subs(x, 2) * I == Quaternion(0, 1, 0, 0)

    clear_cache()
    assert Quaternion(1).subs(x, 2).real_field is True
    assert Quaternion(1, real_field=False).subs(x, 2).real_field is False
    assert Quaternion(1, real_field=False).subs(x, 2) * I == Quaternion(I, 0, 0, 0, real_field=False)

    clear_cache()
    assert Quaternion(x, 1, 0, 0, real_field=False).evalf(subs={x: 2}).real_field is False
    assert Quaternion(x, 1, 0, 0).evalf(subs={x: 2}).real_field is True
