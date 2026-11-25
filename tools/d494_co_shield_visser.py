#!/usr/bin/env python3
"""D-494: write dataPDR/co_shield_visser2009.d, the 12C16O shielding functions of Visser, van Dishoeck & Black (2009).

    python -I tools/d494_co_shield_visser.py CO_shielding_functions.zip > dataPDR/co_shield_visser2009.d
    python -I tools/d494_co_shield_visser.py CO_shielding_functions.zip --check [v_turb in km/s, default 1]

CO_shielding_functions.zip is the authors' archive (https://home.strw.leidenuniv.nl/~ewine/photo, "CO
Photodissociation"; md5 36f2829251adca598664fd88efc9c5fe). Its eight 12C/13C = 69 tables,
shield.{03,30}.{5,20,50,100}.69-557-36.dat, give Theta for 12C16O on the same N(12CO) x N(H2) grid at b(CO) = 0.3 and
3.0 km/s and T_ex(CO) = 5, 20, 50 and 100 K; their 12C16O blocks are written as printed. --check evaluates the
interpolation COSHIELD (source/pdr/shield.F90) makes, at the three points readCOShield (source/pdr_mod.f90) prints at
start-up."""
import hashlib
import math
import re
import sys
import zipfile

MD5 = '36f2829251adca598664fd88efc9c5fe'
BS = (('03', 0.30), ('30', 3.00))
TS = (('5', 5.0), ('20', 20.0), ('50', 50.0), ('100', 100.0))
KB, MP = 1.38065040e-16, 1.67262164e-24          # source/pdr/healpix_types.F90
CHECK = ((1e15, 1e20, 30.), (1e17, 1e21, 15.), (1e13, 1e19, 100.))
NUM = re.compile(r'^[0-9]\.[0-9]+E[+-][0-9]+$')


def parse(txt, name):
    L = txt.split('\n')
    hdr = {}
    for s in L[:7]:
        k, v = s.split('=')
        hdr[k.strip()] = v.split()
    nco, nh2 = int(hdr['n[N(12CO)]'][0]), int(hdr['n[N(H2)]'][0])
    i, j, k0 = L.index('N(12CO)'), L.index('N(H2)'), L.index('12C16O')
    aco = [L[i + 1 + q].strip() for q in range(nco)]
    ah2 = [L[j + 1 + q].strip() for q in range(nh2)]
    vals = []
    for s in L[k0 + 1:]:
        t = s.split()
        if not t or not NUM.match(t[0]):
            break
        vals += t
    if len(vals) != nco * nh2 or not all(NUM.match(v) for v in aco + ah2 + vals):
        sys.exit('%s: the 12C16O block does not parse (%d values for %d x %d)' % (name, len(vals), nco, nh2))
    if min(float(v) for v in vals) <= 0.:
        sys.exit('%s: a Theta <= 0' % name)
    return dict(hdr=hdr, aco=aco, ah2=ah2, th=[vals[q * nco:(q + 1) * nco] for q in range(nh2)])


def tables(zpath):
    raw = open(zpath, 'rb').read()
    if hashlib.md5(raw).hexdigest() != MD5:
        sys.exit('%s: md5 %s, expected %s' % (zpath, hashlib.md5(raw).hexdigest(), MD5))
    z = zipfile.ZipFile(zpath)
    out = []
    for bs, bv in BS:
        for ts, tv in TS:
            name = 'shield.%s.%s.69-557-36.dat' % (bs, ts)
            t = parse(z.read(name).decode('ascii'), name)
            h = t['hdr']
            if (abs(float(h['b(CO,H2,H) (km/s)'][0]) - bv) > 1e-9 or abs(float(h['Tex(CO,H2) (K)'][0]) - tv) > 1e-9
                    or h['[12C]/[13C]'][0] != '69'):
                sys.exit('%s: header does not match its name: %s' % (name, h))
            out.append((name, bv, tv, t))
    for name, bv, tv, t in out[1:]:
        if t['aco'] != out[0][3]['aco'] or t['ah2'] != out[0][3]['ah2']:
            sys.exit('%s: column grid differs from %s' % (name, out[0][0]))
    return out


def build(zpath):
    T = tables(zpath)
    t0 = T[0][3]
    out = ['# MOCASSIN-PDR (DEVLOG D-494): 12C16O shielding functions Theta of Visser, van Dishoeck & Black (2009, A&A 503, 323).',
           '# Written by tools/d494_co_shield_visser.py from the authors\' archive CO_shielding_functions.zip',
           '#   (https://home.strw.leidenuniv.nl/~ewine/photo, md5 %s); do not edit by hand.' % MD5,
           '# Theta = k / (chi k0) for 12C16O: self-shielding and shielding by H2, H and the other CO isotopologues (their',
           '#   eq. 2), for N(H) = 5e20 cm-2, 5.2e15 cm-2 of H2 in J = 4-7 (except at N(H2) = 1), 12C/13C = 69, 16O/18O = 557',
           '#   and 18O/17O = 3.6. The Doppler widths of H2 and H and T_ex(H2) go with b(CO) and T_ex(CO) as in each table',
           '#   (the comment line before its block). Values as printed in the tables.',
           '# Format, after these comments:',
           '#   nco nh2 nb nt',
           '#   N(12CO) [cm-2] (nco values), N(H2) [cm-2] (nh2), b(CO) [km/s] (nb), T_ex(CO) [K] (nt), one line each;',
           '#   then for each b(CO) (outer) and T_ex(CO) (inner) nh2 lines of nco Theta: line j at N(H2)_j, value i at N(12CO)_i.',
           '%d %d %d %d' % (len(t0['aco']), len(t0['ah2']), len(BS), len(TS)),
           ' '.join(t0['aco']),
           ' '.join(t0['ah2']),
           ' '.join('%.2f' % bv for _, bv in BS),
           ' '.join('%.2f' % tv for _, tv in TS)]
    for name, bv, tv, t in T:
        h = t['hdr']
        out.append('# %s: b(CO,H2,H) = %s km/s, T_ex(CO,H2) = %s K' % (name, ' '.join(h['b(CO,H2,H) (km/s)']),
                                                                       ' '.join(h['Tex(CO,H2) (K)'])))
        out += [' '.join(row) for row in t['th']]
    return out, T


def locate(ax, x):
    y = min(max(x, ax[0]), ax[-1])
    i = 0
    while i < len(ax) - 2 and ax[i + 1] <= y:
        i += 1
    return i, (y - ax[i]) / (ax[i + 1] - ax[i])


def coshield(T, nco, nh2, tg, vturb_kms):
    """COSHIELD's Visser branch: log10 Theta multilinear in log10 N(12CO), log10 N(H2), log10 b(CO), log10 T_ex."""
    t0 = T[0][3]
    aco = [math.log10(float(v)) for v in t0['aco']]
    ah2 = [math.log10(float(v)) for v in t0['ah2']]
    ab = [math.log10(bv) for _, bv in BS]
    at = [math.log10(tv) for _, tv in TS]
    b = math.sqrt(2.0 * KB * tg / (28.0 * MP) + (vturb_kms * 1e5) ** 2) / 1e5
    x = (math.log10(max(nco, 1.0)), math.log10(max(nh2, 1.0)), math.log10(b), math.log10(tg))
    loc = [locate(a, xx) for a, xx in zip((aco, ah2, ab, at), x)]
    s = 0.
    for i4 in (0, 1):
        for i3 in (0, 1):
            for i2 in (0, 1):
                for i1 in (0, 1):
                    w = 1.
                    for (ix, f), ii in zip(loc, (i1, i2, i3, i4)):
                        w *= f if ii else 1. - f
                    th = T[(loc[2][0] + i3) * len(TS) + loc[3][0] + i4][3]['th']
                    s += w * math.log10(float(th[loc[1][0] + i2][loc[0][0] + i1]))
    return 10. ** s, b


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    out, T = build(sys.argv[1])
    if '--check' in sys.argv[2:]:
        rest = [a for a in sys.argv[2:] if a != '--check']
        vt = float(rest[0]) if rest else 1.0
        print('data lines %d, comment lines %d' % (sum(1 for s in out if not s.startswith('#')),
                                                   sum(1 for s in out if s.startswith('#'))))
        for nco, nh2, tg in CHECK:
            th, b = coshield(T, nco, nh2, tg, vt)
            print('Theta(N(CO) %.1e, N(H2) %.1e, T %.1f K, b(CO) %.4f km/s) = %.6e' % (nco, nh2, tg, b, th))
    else:
        print('\n'.join(out))
