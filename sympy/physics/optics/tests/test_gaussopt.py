from __future__ import annotations
from sympy.core.evalf import N
from sympy.core.numbers import (Float, I, Rational, oo, pi, zoo)
from sympy.core.symbol import symbols
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.functions.elementary.trigonometric import atan2
from sympy.matrices.dense import Matrix
from sympy.polys.polytools import cancel, factor
from sympy.testing.pytest import raises

from sympy.physics.optics import (BeamParameter, CurvedMirror,
  CurvedRefraction, FlatMirror, FlatRefraction, FreeSpace, GeometricRay,
  RayTransferMatrix, ThinLens, conjugate_gauss_beams,
  gaussian_conj, geometric_conj_ab, geometric_conj_af, geometric_conj_bf,
  rayleigh2waist, waist2rayleigh)


def streq(a, b):
    return str(a) == str(b)


def test_gauss_opt():
    mat = RayTransferMatrix(1, 2, 3, 4)
    assert mat == Matrix([[1, 2], [3, 4]])
    assert mat == RayTransferMatrix( Matrix([[1, 2], [3, 4]]) )
    assert [mat.A, mat.B, mat.C, mat.D] == [1, 2, 3, 4]

    d, f, h, n1, n2, R = symbols('d f h n1 n2 R')
    lens = ThinLens(f)
    assert lens == Matrix([[   1, 0], [-1/f, 1]])
    assert lens.C == -1/f
    assert FreeSpace(d) == Matrix([[ 1, d], [0, 1]])
    assert FlatRefraction(n1, n2) == Matrix([[1, 0], [0, n1/n2]])
    assert CurvedRefraction(
        R, n1, n2) == Matrix([[1, 0], [(n1 - n2)/(R*n2), n1/n2]])
    assert FlatMirror() == Matrix([[1, 0], [0, 1]])
    assert CurvedMirror(R) == Matrix([[   1, 0], [-2/R, 1]])
    assert ThinLens(f) == Matrix([[   1, 0], [-1/f, 1]])

    mul = CurvedMirror(R)*FreeSpace(d)
    mul_mat = Matrix([[   1, 0], [-2/R, 1]])*Matrix([[ 1, d], [0, 1]])
    assert mul.A == mul_mat[0, 0]
    assert mul.B == mul_mat[0, 1]
    assert mul.C == mul_mat[1, 0]
    assert mul.D == mul_mat[1, 1]

    angle = symbols('angle')
    assert GeometricRay(h, angle) == Matrix([[    h], [angle]])
    assert FreeSpace(
        d)*GeometricRay(h, angle) == Matrix([[angle*d + h], [angle]])
    assert GeometricRay( Matrix( ((h,), (angle,)) ) ) == Matrix([[h], [angle]])
    assert (FreeSpace(d)*GeometricRay(h, angle)).height == angle*d + h
    assert (FreeSpace(d)*GeometricRay(h, angle)).angle == angle

    p = BeamParameter(530e-9, 1, w=1e-3)
    assert streq(p.q, 1 + 1.88679245283019*I*pi)
    assert streq(N(p.q), 1.0 + 5.92753330865999*I)
    assert streq(N(p.w_0), Float(0.00100000000000000))
    assert streq(N(p.z_r), Float(5.92753330865999))
    fs = FreeSpace(10)
    p1 = fs*p
    assert streq(N(p.w), Float(0.00101413072159615))
    assert streq(N(p1.w), Float(0.00210803120913829))

    w, wavelen = symbols('w wavelen')
    assert waist2rayleigh(w, wavelen) == pi*w**2/wavelen
    z_r, wavelen = symbols('z_r wavelen')
    assert rayleigh2waist(z_r, wavelen) == sqrt(wavelen*z_r)/sqrt(pi)

    a, b, f = symbols('a b f')
    assert geometric_conj_ab(a, b) == a*b/(a + b)
    assert geometric_conj_af(a, f) == a*f/(a - f)
    assert geometric_conj_bf(b, f) == b*f/(b - f)
    assert geometric_conj_ab(oo, b) == b
    assert geometric_conj_ab(a, oo) == a

    s_in, z_r_in, f = symbols('s_in z_r_in f')
    assert gaussian_conj(
        s_in, z_r_in, f)[0] == 1/(-1/(s_in + z_r_in**2/(-f + s_in)) + 1/f)
    assert gaussian_conj(
        s_in, z_r_in, f)[1] == z_r_in/(1 - s_in**2/f**2 + z_r_in**2/f**2)
    assert gaussian_conj(
        s_in, z_r_in, f)[2] == 1/sqrt(1 - s_in**2/f**2 + z_r_in**2/f**2)

    l, w_i, w_o, f = symbols('l w_i w_o f')
    assert conjugate_gauss_beams(l, w_i, w_o, f=f)[0] == f*(
        -sqrt(w_i**2/w_o**2 - pi**2*w_i**4/(f**2*l**2)) + 1)
    assert factor(conjugate_gauss_beams(l, w_i, w_o, f=f)[1]) == f*w_o**2*(
        w_i**2/w_o**2 - sqrt(w_i**2/w_o**2 - pi**2*w_i**4/(f**2*l**2)))/w_i**2
    assert conjugate_gauss_beams(l, w_i, w_o, f=f)[2] == f

    z, l, w_0 = symbols('z l w_0', positive=True)
    p = BeamParameter(l, z, w=w_0)
    assert p.radius == z*(pi**2*w_0**4/(l**2*z**2) + 1)
    assert p.w == w_0*sqrt(l**2*z**2/(pi**2*w_0**4) + 1)
    assert p.w_0 == w_0
    assert p.divergence == l/(pi*w_0)
    assert p.gouy == atan2(z, pi*w_0**2/l)
    assert p.waist_approximation_limit == 2*l/pi

    p = BeamParameter(530e-9, 1, w=1e-3, n=2)
    assert streq(p.q, 1 + 3.77358490566038*I*pi)
    assert streq(N(p.z_r), Float(11.8550666173200))
    assert streq(N(p.w_0), Float(0.00100000000000000))


def test_beam_transformation_precision():
    p = BeamParameter(Rational(530, 10**9), 1, w=Rational(1, 1000))
    lenses = [ThinLens(Rational(1, 2)), ThinLens(2), ThinLens(3)]
    combined = lenses[2]*lenses[1]*lenses[0]
    exact = p
    for lens in lenses:
        exact = lens.apply_beam(exact, ndig=None)
    assert exact == combined.apply_beam(p, ndig=None)
    assert exact.z == (-1020000*pi**2 - 185394)/(2890000*pi**2 + 339889)
    assert exact.z_r == 190800*pi/(2890000*pi**2 + 339889)

    p = BeamParameter(530e-9, 1, w=0.001)
    for ndig in (15, 30):
        seq = p
        for lens in lenses:
            seq = lens.apply_beam(seq, ndig=ndig)
        assert isinstance(seq.z, Float)
        assert isinstance(seq.z_r, Float)
        assert seq.z._prec == Float(1, ndig)._prec
        expected = combined.apply_beam(p, ndig=ndig)
        assert abs(seq.z - expected.z) < Rational(10)**(2 - ndig)
        assert abs(seq.z_r - expected.z_r) < Rational(10)**(2 - ndig)
    assert lenses[0]*p == lenses[0].apply_beam(p)
    assert combined*p == combined.apply_beam(p, ndig=15)
    raises(ValueError, lambda: combined.apply_beam(p, ndig=0))

    p = BeamParameter(1, 1, z_r=2, n=2)
    assert FreeSpace(0)*p == p
    assert (ThinLens(2)*p).q == -Rational(6, 5) + 8*I/5
    assert isinstance(ThinLens(2).apply_beam(p, ndig=15).z, Float)
    assert ThinLens(2).apply_beam(p, ndig=None).n == 2
    m = RayTransferMatrix(1, I, 1, 2)
    q = (m.A*p.q + m.B)/(m.C*p.q + m.D)
    assert cancel(m.apply_beam(p, ndig=None).q - q) == 0
    x = symbols('x')
    m = ThinLens(x)
    q = p.q/(1 - p.q/x)
    assert cancel((m.apply_beam(p, ndig=None).q - q).expand(complex=True)) == 0


def test_beam_automatic_precision():
    p = BeamParameter(1, Float(10**20 + 1, 40), z_r=2.0)
    out = FreeSpace(-10**20)*p
    assert out.z == Float(1, 40)
    assert out.z_r == Float(2, 40)

    # A unit determinant preserves the refractive index.
    p = BeamParameter(1.0, 1, z_r=2, n=1.5)
    assert FreeSpace(0)*p == p


def test_beam_refraction():
    p = BeamParameter(1, 1, z_r=2, n=2)
    for m in (FlatRefraction(2, 1), CurvedRefraction(3, 2, 1)):
        q = m*p
        assert q.n == 1
        assert q.w == p.w
    m = FlatRefraction(2, 1)
    assert FlatRefraction(1, 2)*(m*p) == p
    assert (FreeSpace(3)*m)*p == FreeSpace(3)*(m*p)

    x = symbols('x')
    m = RayTransferMatrix(1, 0, 0, x)
    assert (m*p).n == 2/x
    for v in (2, -2, I):
        assert (m*p).n.subs(x, v) == (m.subs(x, v)*p).n
    m1 = RayTransferMatrix(1, 0, 0, -2)
    m2 = RayTransferMatrix(1, 0, 0, -3)
    assert (m2*(m1*p)).n == ((m2*m1)*p).n == Rational(1, 3)
    assert (RayTransferMatrix(1, I, 1, 2)*p).n == Rational(4, 5) + 2*I/5
    assert (RayTransferMatrix(1, 0, 0, 0)*p).n == zoo

    assert (ThinLens(2.0)*p).n == 2
    assert (FlatRefraction(2, 1.5)*p).n == Float(1.5)
    assert FlatRefraction(2, 1.5).apply_beam(p, ndig=30).n._prec == Float(1, 30)._prec
    assert FlatRefraction(2, 1).apply_beam(p, ndig=30).n == 1


def test_beam_index_precision():
    p = BeamParameter(1, 0, z_r=2, n=1.0)
    m = RayTransferMatrix(1, 0, 0, Float(3, 50))
    assert m.apply_beam(p, ndig=50).n == Rational(1, 3).evalf(50)
    assert (m*p).n == Rational(1, 3).evalf(50)

    p = BeamParameter(1, 0, z_r=2, n=Float(1, 50))
    m = RayTransferMatrix(1, 0, 0, 3)
    q = m*p
    assert q.n == Rational(1, 3).evalf(50)
    assert q.z_r == Rational(2, 3)
    assert m.apply_beam(p, ndig=15).n == Rational(1, 3).evalf(15)
    assert ThinLens(2).apply_beam(p, ndig=15).n == p.n

    p = BeamParameter(1, 0, z_r=Float(2, 50), n=1.0)
    q = m*p
    assert q.n == Rational(1, 3).evalf(15)
    assert q.z_r == Rational(2, 3).evalf(50)
    p = BeamParameter(1, 0, z_r=Float(2, 50), n=1)
    assert (m*p).n == Rational(1, 3)
    m = RayTransferMatrix(1, 0, 0, Float(3, 20))
    assert (m*p).n == Rational(1, 3).evalf(20)
