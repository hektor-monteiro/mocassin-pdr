#!/usr/bin/env python3
"""H-058: write dataPDR/h2/hminus_photodetach.dat, the H- photodetachment cross-section of McLaughlin et al. (2017).

    python -I tools/h058_hminus_mclaughlin.py JPBaa6c1fSuppdata1.dat > dataPDR/h2/hminus_photodetach.dat
    python -I tools/h058_hminus_mclaughlin.py JPBaa6c1fSuppdata1.dat --check

JPBaa6c1fSuppdata1.dat is the paper's supplementary data h-pdcross_final (McLaughlin, Stancil, Sadeghpour & Forrey
2017, J. Phys. B 50, 114001; https://iopscience.iop.org/article/10.1088/1361-6455/aa6c1f/data; md5
3777ec3c2ed8d6368d7e3a29e5edf586): the recommended single-photon single-electron cross-section, photon energy [eV]
and sigma [Mb], 35909 points. Its lines are written as published but one: after 1090 eV the table repeats its
1000 eV point, and that copy is left out, so that the energies increase. --check prints what hmRead
(source/hminus_mod.f90) prints from the file at start-up: the points and their range, the cross-section at 1.46 eV,
and the radiative attachment at 1e2, 1e3 and 1e4 K by detailed balance, computed as hmRead computes them."""
import hashlib
import math
import sys

MD5 = '3777ec3c2ed8d6368d7e3a29e5edf586'
# hminus_mod's constants (cgs)
KB, HP, CL, ME = 1.380649e-16, 6.62607015e-27, 2.99792458e10, 9.1093837015e-28
HCRYD, EVERG = 2.1799153e-11, 1.602176634e-12
EARYD = 6082.99 * HP * CL / HCRYD
HEAD = ['# H- photodetachment cross-section (DEVLOG-H2 H-058), read by hminus_mod\'s hmRead.',
        '# McLaughlin, Stancil, Sadeghpour & Forrey 2017, J. Phys. B 50, 114001: the recommended merged and scaled',
        '# single-photon single-electron cross-section, the paper\'s supplementary data h-pdcross_final',
        '# (JPBaa6c1fSuppdata1.dat, md5 %s; https://iopscience.iop.org/article/10.1088/1361-6455/aa6c1f/data).' % MD5,
        '# Written by tools/h058_hminus_mclaughlin.py; do not edit by hand. The lines are as published but one: after',
        '# 1090 eV the table repeats its 1000 eV point, and that copy is left out. Cite the paper.',
        '# Column 1: photon energy [eV]. Column 2: cross-section [Mb = 1e-18 cm2].',
        '# hmRead needs increasing energies above the electron affinity; sigma is linear between the points and zero',
        '# outside them. The published header follows.']


def read(path):
    raw = open(path, 'rb').read()
    if hashlib.md5(raw).hexdigest() != MD5:
        sys.exit('%s: md5 %s, expected %s' % (path, hashlib.md5(raw).hexdigest(), MD5))
    lines = raw.decode('ascii').split('\n')
    if lines[-1] != '':
        sys.exit('%s: no newline at the end' % path)
    lines = lines[:-1]
    head, body = lines[:4], lines[4:]
    if not all(s.startswith('#') for s in head) or any(s.startswith('#') for s in body):
        sys.exit('%s: not four header lines and then data' % path)
    keep, drop, first = [], [], {}
    for s in body:
        e, sg = (float(v) for v in s.split())
        if keep and e <= keep[-1][1]:
            drop.append((s, e, sg))
            continue
        keep.append((s, e, sg))
        first.setdefault(e, sg)
    if len(drop) != 1 or drop[0][1] != 1000.0 or first.get(1000.0) != drop[0][2]:
        sys.exit('%s: expected one repeated 1000 eV point out of order, found %s' % (path, drop))
    if min(sg for _, _, sg in keep) < 0. or keep[0][1] * EVERG / HCRYD <= EARYD:
        sys.exit('%s: a negative sigma, or a point at or below the electron affinity' % path)
    return head, keep


def milne(E, S, t):
    """hmRead's radiative attachment [cm3 s-1] at t [K]: trapezoids on the points, photon energy in Ryd."""
    th = KB * t / HCRYD
    s, fp = 0., 0.
    for p in range(len(E)):
        x = (E[p] - EARYD) / th
        f = S[p] * E[p] ** 2 * math.exp(-x) if x < 600. else 0.
        if p > 0:
            s += 0.5 * (f + fp) * (E[p] - E[p - 1])
        fp = f
        if x >= 600.:
            break
    return 0.25 * (HP * HP / (2. * math.pi * ME * KB * t)) ** 1.5 * (8. * math.pi / CL ** 2) * (HCRYD / HP) ** 3 * s


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    head, keep = read(sys.argv[1])
    if '--check' in sys.argv[2:]:
        E = [e * EVERG / HCRYD for _, e, _ in keep]
        S = [sg * 1e-18 for _, _, sg in keep]
        e0 = 1.46 * EVERG / HCRYD
        lo = max(i for i in range(len(E) - 1) if E[i] <= e0)
        s146 = S[lo] + (S[lo + 1] - S[lo]) * (e0 - E[lo]) / (E[lo + 1] - E[lo])
        print('points %d at %.6e - %.6e eV' % (len(E), keep[0][1], keep[-1][1]))
        print('cross-section at 1.46 eV [cm2] %.6e' % s146)
        print('radiative attachment at 1e2, 1e3, 1e4 K [cm3 s-1] %.6e %.6e %.6e'
              % tuple(milne(E, S, 10. ** (1. + 0.05 * (i - 1))) for i in (21, 41, 61)))
    else:
        sys.stdout.write('\n'.join(HEAD + head + [s for s, _, _ in keep]) + '\n')
