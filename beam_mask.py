"""Experimental benchmark for masking numeric atoms in Gaussian optics.

Run python beam_mask.py [precision|none|float|once|all|rationalize]
[exact|float] [ndig]. The precision mode defaults to 15 decimal digits;
pass None for exact computation. Other modes retain the earlier benchmarks.
This is a scratch experiment, not a proposed change to the optics API.
"""
from sympy import (
    Dummy, Float, Rational, S, cancel, default_sort_key,
)
from sympy.physics.optics import BeamParameter, RayTransferMatrix, ThinLens
from time import perf_counter
import sys


def masks(exprs, mode):
    nums = set().union(*(e.atoms(Float) for e in exprs))
    if mode == 'all':
        nums |= set().union(*(e.atoms(Rational) for e in exprs)) - {
            S.Zero, S.One, S.NegativeOne}
    return {v: Dummy(real=True) for v in sorted(nums, key=default_sort_key)}


def transform(A, B, C, D, z, r):
    a, dz = z.as_numer_denom()
    b, dr = r.as_numer_denom()
    if dz == dr:
        d = dz
    else:
        a, b, d = a*dr, b*dz, dz*dr
    ab = a*a + b*b
    den = (C*a + D*d)**2 + (C*b)**2
    rp = C*(A*ab + B*a*d) + D*d*(A*a + B*d)
    ip = b*d*(A*D - B*C)
    return cancel(rp/den), cancel(ip/den)


def step(m, p, *, ndig=15):
    """Round Floats at entry, compute exactly, then round the coordinates.

    Exact inputs are not rounded at entry. ndig=None requires exact inputs
    and leaves the result exact. Wavelength and refractive index are retained.
    The formula assumes real matrix entries and beam coordinates.
    """
    vals = [*m, p.z, p.z_r]
    floats = set().union(*(e.atoms(Float) for e in (*m, *p.args)))
    if ndig is None:
        if floats:
            raise ValueError('Exact computation requires exact inputs')
    elif floats:
        mp = {f: Rational(f.evalf(ndig)) for f in floats}
        vals = [v.xreplace(mp) for v in vals]
    rp, ip = transform(*vals)
    if ndig is not None:
        rp, ip = rp.evalf(ndig), ip.evalf(ndig)
    return BeamParameter(p.wavelen, rp, z_r=ip, n=p.n)


def benchmark_step(m, p, mode):
    vals = [*m, p.z, p.z_r]
    mp = masks(vals, mode) if mode in ('float', 'all') else {}
    if mode == 'rationalize':
        mp = {f: Rational(f) for v in vals for f in v.atoms(Float)}
    rp, ip = transform(*(v.xreplace(mp) for v in vals))
    if mode in ('float', 'all'):
        back = {v: k for k, v in mp.items()}
        rp, ip = rp.xreplace(back), ip.xreplace(back)
    return BeamParameter(p.wavelen, rp, z_r=ip, n=p.n)


def main(mode='precision', typ='float', ndig=None):
    if ndig is not None:
        if mode not in ('precision', 'none', 'rationalize'):
            raise ValueError('ndig is incompatible with Dummy masking')
        mode = 'precision'
        ndig = None if ndig == 'None' else int(ndig)
    elif mode == 'precision':
        ndig = 15
    if typ == 'exact':
        p = BeamParameter(Rational(530, 10**9), 1, w=Rational(1, 1000))
    else:
        p = BeamParameter(530e-9, 1, w=.001)
    fs = [S.Half if typ == 'exact' else Float(.5), 2, 3, 4, 5, 6, 7, 8]
    if mode == 'once':
        mp = masks([p.z, p.z_r, *[v for f in fs for v in ThinLens(f)]], 'float')
        p = BeamParameter(p.wavelen, p.z.xreplace(mp), z_r=p.z_r.xreplace(mp), n=p.n)
        back = {v: k for k, v in mp.items()}
    for i, f in enumerate(fs):
        t = perf_counter()
        m = ThinLens(f)
        if mode == 'once':
            m = RayTransferMatrix(*[v.xreplace(mp) for v in m])
        if mode == 'precision':
            p = step(m, p, ndig=ndig)
        else:
            p = benchmark_step(m, p, mode)
        dt = perf_counter() - t
        v = p.z.xreplace(back) if mode == 'once' else p.z
        print(mode, typ, i+1, 'ops', v.count_ops(), 'sec', round(dt, 5),
              'value', float(v), flush=True)
        if dt > 3 or v.count_ops() > 10000:
            break


if __name__ == '__main__':
    main(*sys.argv[1:4])
