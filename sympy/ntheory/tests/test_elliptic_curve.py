from __future__ import annotations
from sympy.ntheory.elliptic_curve import EllipticCurve, EllipticCurvePoint


def test_elliptic_curve():
    # Point addition and multiplication
    e3 = EllipticCurve(-1, 9)
    p = e3(0, 3)
    q = e3(-1, 3)
    r = p + q
    assert r.x == 1 and r.y == -3
    r = 2*p + q
    assert r.x == 35 and r.y == 207
    r = -p + q
    assert r.x == 37 and r.y == 225
    # Verify result in http://www.lmfdb.org/EllipticCurve/Q
    # Discriminant
    assert EllipticCurve(-1, 9).discriminant == -34928
    assert EllipticCurve(-2731, -55146, 1, 0, 1).discriminant == 25088
    # Torsion points
    assert len(EllipticCurve(0, 1).torsion_points()) == 6
    e_gen1 = EllipticCurve(4, 0, a1=-2, a2=0, a3=2)
    pts1 = e_gen1.torsion_points()
    assert [(p.x, p.y, p.z) for p in sorted(pts1)] == [
        (0, -2, 1),
        (0, 0, 1),
        (0, 1, 0),
    ]
    assert all(p in e_gen1 for p in pts1)
    e_gen2 = EllipticCurve(-5, -3, a1=-2, a2=-1, a3=0)
    pts2 = e_gen2.torsion_points()
    assert [(p.x, p.y, p.z) for p in pts2] == [(0, 1, 0)]
    assert all(p in e_gen2 for p in pts2)
    e_gen3 = EllipticCurve(-1, 0, a1=2, a2=0, a3=2)
    pts3 = e_gen3.torsion_points()
    assert [(p.x, p.y, p.z) for p in sorted(pts3)] == [(-1, 0, 1), (0, 1, 0)]
    assert all(p in e_gen3 for p in pts3)
    # Issue 28546: -O should return canonical infinity point
    O = EllipticCurvePoint.point_at_infinity(e3)
    assert (-O).x == O.x and (-O).y == O.y and (-O).z == O.z
    # Issue 28529
    curv = EllipticCurve(0, 0, 0, 1, 1, 0)
    assert (curv(0,0,1) + -curv(0,0,1)).z == 0
