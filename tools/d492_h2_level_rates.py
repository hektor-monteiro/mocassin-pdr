#!/usr/bin/env python3
"""D-492: write dataPDR/rates_h2_levels.d, the rate coefficients of reactions with H2 by rovibrational level.

    python -I tools/d492_h2_level_rates.py SI_PART_A.pdf > dataPDR/rates_h2_levels.d
    python -I tools/d492_h2_level_rates.py SI_PART_A.pdf --check

SI_PART_A.pdf is Part A of the supplementary information of Gonzalez-Lezana et al. 2026 (Phys. Chem. Chem. Phys. 28,
4065): state-to-state rate coefficients of C+ + H2(v,j) -> CH+(v',j') + H at 50, 100, 500, 1000 and 1500 K for 31
initial levels. Each level's total, the sum of its printed product rows, is fitted with alpha (T/300)^beta exp(-gamma/T)
by least squares in ln k. The O + H2 coefficients are Table 1 of Veselinova et al. 2021 (A&A 648, A76) as printed.
Needs pdftotext (poppler). --check also reads dataPDR/h2/energy_X.dat."""
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(sys.argv[0])) if sys.argv[0] not in ('-', '') else os.path.join(os.getcwd(), 'tools')
ROOT = os.path.dirname(HERE)
TT = np.array([50., 100., 500., 1000., 1500.])
# Veselinova et al. 2021, Table 1: v, j, alpha [cm3 s-1], beta, gamma [K]; fits valid 100-3000 K (v = 0, j = 0-3: 200-3000 K)
VES = """
0 0 4.873e-14 2.9453 3145.4
0 1 3.849e-14 3.0578 2827.4
0 2 2.975e-14 3.2066 2378.9
0 3 1.642e-14 3.5176 1818.9
0 4 6.650e-15 3.9662 1224.9
0 5 7.522e-15 3.9510 1045.5
0 6 8.392e-15 3.9388 912.4
0 7 1.097e-14 3.8553 848.8
0 8 1.538e-14 3.7356 793.8
0 9 1.968e-14 3.6597 703.5
0 10 2.823e-14 3.5505 662.5
1 0 5.833e-15 4.1903 354.2
1 1 1.504e-14 3.7943 484.4
1 2 2.956e-14 3.5601 466.7
1 3 3.277e-14 3.5936 296.4
1 4 5.233e-14 3.4386 308.0
1 5 6.747e-14 3.3745 307.5
1 6 7.963e-14 3.3506 303.9
1 7 2.245e-13 2.9066 554.3
1 8 3.009e-13 2.8003 535.9
1 9 3.708e-13 2.7379 474.3
1 10 4.796e-13 2.6591 404.5
2 0 2.308e-13 2.7935 319.1
2 1 6.629e-13 2.3507 475.4
2 2 1.993e-12 1.8977 610.9
2 3 3.118e-12 1.7319 600.6
2 4 2.491e-12 1.8734 482.1
2 5 1.890e-12 2.0457 397.2
2 6 1.905e-12 2.0860 382.1
2 7 3.816e-12 1.7968 533.1
2 8 6.600e-12 1.5654 591.6
2 9 8.468e-12 1.4712 547.7
2 10 9.667e-12 1.4332 463.3
3 0 2.949e-12 1.8080 279.0
3 1 8.269e-12 1.3639 417.9
3 2 1.634e-11 1.0928 453.1
3 3 1.633e-11 1.1446 403.6
3 4 1.482e-11 1.2310 407.4
3 5 1.296e-11 1.3220 373.7
3 6 1.582e-11 1.2313 344.8
3 7 3.020e-11 0.9518 442.9
3 8 3.933e-11 0.8634 443.7
3 9 4.666e-11 0.8169 426.5
3 10 4.734e-11 0.8362 360.0
4 0 1.269e-11 1.2721 87.9
4 1 2.537e-11 0.9839 181.8
4 2 2.834e-11 0.9737 116.5
4 3 2.708e-11 1.0343 75.0
4 4 2.721e-11 1.0737 123.5
4 5 3.099e-11 1.0361 156.3
4 6 3.686e-11 0.9562 111.5
4 7 4.902e-11 0.8408 103.4
4 8 6.081e-11 0.7665 95.3
4 9 7.297e-11 0.7072 84.2
4 10 9.703e-11 0.6053 148.6
5 0 3.758e-11 0.8816 -63.7
5 1 4.797e-11 0.8114 -7.2
5 2 5.290e-11 0.8122 -3.4
5 3 5.541e-11 0.8329 10.3
5 4 6.032e-11 0.8214 49.8
5 5 6.902e-11 0.7596 37.8
5 6 8.384e-11 0.6871 62.7
5 7 1.083e-10 0.5929 69.8
5 8 1.237e-10 0.5479 10.4
5 9 1.410e-10 0.5093 -0.5
5 10 1.547e-10 0.4875 2.9
6 0 6.124e-11 0.8417 -9.7
6 1 8.904e-11 0.6775 -24.5
6 2 1.220e-10 0.5626 1.1
6 3 1.243e-10 0.5739 -6.8
6 4 1.225e-10 0.5886 -30.5
6 5 1.365e-10 0.5445 -35.3
6 6 1.487e-10 0.5239 -35.0
6 7 1.729e-10 0.4752 -23.5
6 8 2.050e-10 0.4161 -29.7
6 9 2.280e-10 0.3848 -33.5
6 10 2.422e-10 0.3759 -27.0
7 0 1.686e-10 0.5093 -5.7
7 1 1.829e-10 0.4753 -28.7
7 2 1.971e-10 0.4509 -27.7
7 3 2.007e-10 0.4486 -32.0
7 4 2.088e-10 0.4367 -37.6
7 5 2.292e-10 0.4004 -29.9
7 6 2.390e-10 0.3966 -25.6
7 7 2.644e-10 0.3703 -11.1
7 8 3.021e-10 0.3258 -2.9
7 9 3.261e-10 0.3056 2.5
7 10 3.319e-10 0.3127 9.5
"""


def sqm_totals(pdf):
    """{(v, j): array of the five totals}, {(v, j): rows summed} from the SI's tables."""
    txt = subprocess.run(['pdftotext', '-layout', pdf, '-'], capture_output=True, text=True, check=True).stdout
    head = re.compile(r'C\+ \+ H2 \(v = (\d), j = (\d+)\) → H\+')
    row = re.compile(r'^\s*\(\s*(\d+),\s*(\d+)\)\s+(.*)$')
    num = re.compile(r'([0-9.]+)\((\d+)\)')
    tot, nrow, cur = {}, {}, None
    for line in txt.split('\n'):
        m = head.search(line)
        if 'Table' in line and m:
            cur = (int(m.group(1)), int(m.group(2)))
            tot[cur] = np.zeros(5)
            nrow[cur] = 0
            continue
        r = row.match(line) if cur else None
        if r:
            vals = [float(a) * 10.0 ** (-int(b)) for a, b in num.findall(r.group(3))]
            if len(vals) != 5:
                sys.exit('unparsed row in table %s: %s' % (cur, line.strip()))
            tot[cur] += vals
            nrow[cur] += 1
    if len(tot) != 31:
        sys.exit('expected 31 tables, found %d' % len(tot))
    return tot, nrow


def fit(k):
    """alpha, beta, gamma rounded as written, and the largest relative deviation at the five temperatures."""
    A = np.vstack([np.ones(5), np.log(TT / 300.), -1. / TT]).T
    c = np.linalg.lstsq(A, np.log(k), rcond=None)[0]
    a, b, g = float('%.4e' % math.exp(c[0])), round(float(c[1]), 4), round(float(c[2]), 1)
    dev = max(abs(a * (t / 300.) ** b * math.exp(-g / t) / kk - 1.) for t, kk in zip(TT, k))
    return a, b, g, dev


def line(r1, r2, p1, p2, v0, v1, j0, j1, typ, a, b, g, tmin, src):
    return '%-4s %-4s %-4s %-4s %2d %2d %2d %2d %-3s %11.4e %8.4f %8.1f %6.1f %s' % (
        r1, r2, p1, p2, v0, v1, j0, j1, typ, a, b, g, tmin, src)


def build(pdf):
    tot, nrow = sqm_totals(pdf)
    out = ['# MOCASSIN-PDR (DEVLOG D-492): rate coefficients of reactions with H2 by rovibrational level of X.',
           '# Written by tools/d492_h2_level_rates.py; do not edit by hand.',
           '#',
           '# reactant1 reactant2 product1 product2 vmin vmax Jmin Jmax type alpha beta gamma Tmin source',
           '#   fit: k = alpha (T/300)^beta exp(-gamma/T) [cm3 s-1]; when gamma < 0, T below Tmin is taken as Tmin',
           '#   red: the network row\'s own alpha, beta, gamma, with gamma lowered by the level\'s energy E:',
           '#        k = alpha (T/300)^beta exp(-max(0, gamma - E/k_B)/T); the four numbers on the line are not used',
           '#   cx:  H+ + H2(v) -> H2+ + H by the level\'s v from dataPDR/h2/hplus_h2_cx.dat, which hminus_mod reads',
           '#        (DEVLOG-H2 H-059, H-060); the four numbers on the line are not used',
           '# A level takes the first line, in this order, whose reaction and (v, J) ranges contain it; a level that',
           '# no line contains keeps the network\'s own coefficient. The pair (reactants, products) must match',
           '# exactly one row of the network.',
           '#',
           '# C+ + H2 -> CH+ + H: Gonzalez-Lezana et al. 2026 (Phys. Chem. Chem. Phys. 28, 4065), supplementary',
           '#   Part A: per initial level the sum of the state-to-state coefficients over the printed product rows at',
           '#   50, 100, 500, 1000, 1500 K, fitted in ln k. Levels above those computed take the nearest computed one.']
    p = {}
    for (v, j) in sorted(tot):
        a, b, g, dev = fit(tot[(v, j)])
        p[(v, j)] = (a, b, g)
        out.append(line('C+', 'H2', 'CH+', 'H', v, v, j, j, 'fit', a, b, g, 50., 'GonzalezLezana2026'))
    for v, j0 in ((0, 13), (1, 10), (2, 5)):
        out.append(line('C+', 'H2', 'CH+', 'H', v, v, j0 + 1, 99, 'fit', *p[(v, j0)], 50.,
                        'GonzalezLezana2026_v%dJ%d' % (v, j0)))
    for j in range(5):
        out.append(line('C+', 'H2', 'CH+', 'H', 3, 99, j, j, 'fit', *p[(2, j)], 50., 'GonzalezLezana2026_v2J%d' % j))
    out.append(line('C+', 'H2', 'CH+', 'H', 3, 99, 5, 99, 'fit', *p[(2, 5)], 50., 'GonzalezLezana2026_v2J5'))
    out += ['#',
            '# O + H2 -> OH + H: Veselinova et al. 2021 (A&A 648, A76), Table 1 (fits valid 100-3000 K; v = 0,',
            '#   j = 0-3: 200-3000 K). j > 10 takes j = 10 of the same v; v > 7 takes v = 7.']
    ves = {}
    for s in VES.split('\n'):
        if s.strip():
            q = s.split()
            ves[(int(q[0]), int(q[1]))] = (float(q[2]), float(q[3]), float(q[4]))
    for (v, j), (a, b, g) in sorted(ves.items()):
        out.append(line('O', 'H2', 'OH', 'H', v, v, j, j, 'fit', a, b, g, 100., 'Veselinova2021'))
    for v in range(8):
        out.append(line('O', 'H2', 'OH', 'H', v, v, 11, 99, 'fit', *ves[(v, 10)], 100., 'Veselinova2021_v%dJ10' % v))
    for j in range(10):
        out.append(line('O', 'H2', 'OH', 'H', 8, 99, j, j, 'fit', *ves[(7, j)], 100., 'Veselinova2021_v7J%d' % j))
    out.append(line('O', 'H2', 'OH', 'H', 8, 99, 10, 99, 'fit', *ves[(7, 10)], 100., 'Veselinova2021_v7J10'))
    out += ['#',
            '# C + H2 -> CH + H (endothermic by 0.99 eV) and CH + H2 -> CH2 + H: no state-specific data. For v >= 1',
            '#   the threshold is lowered by the level\'s energy (Agundez et al. 2010, ApJ 713, 662: v >= 2 at about',
            '#   the collision rate for C); v = 0 keeps the network\'s thermal coefficient.',
            line('C', 'H2', 'CH', 'H', 1, 99, 0, 99, 'red', 0., 0., 0., 0., 'Agundez2010'),
            line('CH', 'H2', 'CH2', 'H', 1, 99, 0, 99, 'red', 0., 0., 0., 0., 'Agundez2010'),
            '#',
            '# OH + H2 -> H2O + H: v >= 1 at the H2(v=1) coefficient of Agundez et al. 2010, Table 1 (Zellner &',
            '#   Steinert 1981; Truong 1995; 250-2000 K); v = 0 keeps the network\'s thermal coefficient.',
            line('OH', 'H2', 'H2O', 'H', 1, 99, 0, 99, 'fit', 1.52e-11, 1.33, 902., 250., 'Agundez2010'),
            '#',
            '# H+ + H2 -> H2+ + H: every level by its v, Savin et al. 2004 (v = 0) and Janev, Reiter & Samm 2003',
            '#   (v >= 1), as tabulated in dataPDR/h2/hplus_h2_cx.dat (tools/h059_hplus_h2_cx.py).',
            line('H+', 'H2', 'H2+', 'H', 0, 99, 0, 99, 'cx', 0., 0., 0., 0., 'Savin2004_Janev2003')]
    return out, tot, nrow


def levels():
    """(v, J, E [K]) of energy_X.dat, its first data line (Cloudy's version tag) skipped as h2ReadX skips it."""
    lv, magic = [], False
    for s in open(os.path.join(ROOT, 'dataPDR', 'h2', 'energy_X.dat')):
        q = s.split('#')[0].split('//')[0].split()
        if not q:
            continue
        if not magic:
            magic = True
            continue
        if len(q) == 3:
            lv.append((int(q[0]), int(q[1]), float(q[2]) * 1.4387769))
    return lv


def check(out, tot, nrow):
    ent = []
    for s in out:
        if s.startswith('#'):
            continue
        q = s.split()
        ent.append(((q[0], q[1], q[2], q[3]), int(q[4]), int(q[5]), int(q[6]), int(q[7]), q[8],
                    float(q[9]), float(q[10]), float(q[11]), float(q[12])))
    print('entries %d' % len(ent))
    for k in sorted(tot):
        a, b, g, dev = fit(tot[k])
        print('C+ (v,J)=(%d,%2d) rows %2d  alpha %.4e beta %7.4f gamma %7.1f  max dev %.1f%%'
              % (k + (nrow[k], a, b, g, 100 * dev)))
    lv = levels()
    print('levels in energy_X.dat: %d' % len(lv))

    def coeff(reac, v, j, T):
        for (r, v0, v1, j0, j1, typ, a, b, g, tmin) in ent:
            if r == reac and v0 <= v <= v1 and j0 <= j <= j1:
                t = max(T, tmin) if g < 0 else T
                return a * (t / 300.) ** b * math.exp(-g / t)
        return None
    print('Boltzmann-weighted coefficients [cm3 s-1]:')
    for T in (100., 300., 500., 1000., 1500., 3000., 8000.):
        w = np.array([(2 * j + 1) * (3 if j % 2 else 1) * math.exp(-E / T) for v, j, E in lv])
        w /= w.sum()
        kc = sum(wi * coeff(('C+', 'H2', 'CH+', 'H'), v, j, T) for wi, (v, j, E) in zip(w, lv))
        ko = sum(wi * coeff(('O', 'H2', 'OH', 'H'), v, j, T) for wi, (v, j, E) in zip(w, lv))
        print('T %6.0f  C+ + H2 %.3e  (Hierl 1997 x%.2f, REDUCED x%.1f)   O + H2 %.3e  (REDUCED x%.2f)' %
              (T, kc, kc / (7.4e-10 * math.exp(-4537 / T)), kc / (1e-10 * math.exp(-4640 / T)),
               ko, ko / (3.14e-13 * (T / 300) ** 2.7 * math.exp(-3150 / T))))
    for reac in sorted({e[0] for e in ent}):
        n = sum(1 for v, j, E in lv if any(e[0] == reac and e[1] <= v <= e[2] and e[3] <= j <= e[4] for e in ent))
        print('%-24s levels by level %d of %d' % (' '.join(reac), n, len(lv)))


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    out, tot, nrow = build(sys.argv[1])
    if '--check' in sys.argv[2:]:
        check(out, tot, nrow)
    else:
        print('\n'.join(out))
