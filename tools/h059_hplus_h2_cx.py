#!/usr/bin/env python3
"""H-059: write dataPDR/h2/hplus_h2_cx.dat - H+ + H2(X, v) -> H2+ + H by v, and the levels into which H + H2+ ->
H2 + H+ forms.

    python -I tools/h059_hplus_h2_cx.py > dataPDR/h2/hplus_h2_cx.dat
    python -I tools/h059_hplus_h2_cx.py --check

The tables are transcribed here from their sources:
  - v = 0: the quantal rate coefficient of Savin et al. 2004 (ApJ 606, L167; Table 1, their eq. 4, valid 1e2 - 3e4 K
    and held at those ends), for H2(v = 0, J = 0);
  - v = 1 - 14: the Maxwellian average of the cross-sections of Janev, Reiter & Samm 2003 (Collision Processes in
    Low-Temperature Hydrogen Plasmas, Forschungszentrum Juelich report Jul-4105; eqs. 144-147 and Table 31), whose
    energy is the proton's in the frame of H2 at rest, 1.5 times the centre-of-mass energy;
  - the levels: the cross-sections of H + H2+(v = 0) -> H+ + H2(v') for v' = 0 - 7 at centre-of-mass energies
    0.2 - 7.7 eV (Janev et al. 2003, Table 44, from Krstic's IOSA calculation), linear between the energies and held
    at the end values outside them, averaged over a Maxwellian; only their shares are used: the total stays the
    network's H + H2+ -> H2 + H+.
The rate coefficients are J-independent, as the data are. --check prints what hmRead prints at start-up and the
integration's convergence."""
import math
import sys

import numpy as np

AMU, KB, EV = 1.66053906660e-24, 1.380649e-16, 1.602176634e-12
MP, MH2 = 1.007276, 2.015650                      # [u], hminus_mod's
LT = [2.0 + 0.05 * i for i in range(53)]          # log10 T [K], 100 K - 39.8 kK
SAVIN = (2.1237150e4, [-3.3232183e-07, 3.3735382e-07, -1.4491368e-07, 3.4172805e-08, -4.7813720e-09, 3.9731542e-10,
                       -1.8171411e-11, 3.5311932e-13])
# Janev et al. 2003, Table 31: v -> E0v [eV], a1..a6, b1..b11 (eq. 145); v = 0 only for --check's comparison
T31 = {0: (2.67, 18.60, -1.66, 2.53, 1.93, 0.00, 0.00, 17.3, 105.0, 2.0, 1.0e4, -1.12, 3.64e-4, 0.90, 5.03e-19, 4.00,
           5.87e-28, 5.50),
       1: (1.74, 2.51, -0.56, 4.21, 4.07, 1.0e-5, 1.00, 58.0, 11.28, 0.246, 1.00, 0.00, 3.92e-5, 1.11, 4.95e-17, 3.65,
           3.88e-26, 5.20),
       2: (1.17, 3.01, -0.63, 7.04, 10.74, 1.0e-5, 1.00, 26.53, 25.20, 0.65, 1.00, 0.00, 1.56e-6, 1.45, 5.50e-19, 4.00,
           8.50e-27, 5.30),
       3: (0.48, 4.50, -0.57, 5.00, 14.62, 1.0e-5, 1.00, 39.50, 9.35, 0.51, 1.00, 0.00, 5.32e-7, 1.60, 3.52e-20, 4.25,
           3.50e-27, 5.40),
       4: (0.00, 24.0, 0.32, 0.00, 0.00, 0.145, 1.84, 10.8, 0.00, 0.00, 1.00, -0.297, 2.92e-4, 0.76, 4.93e-11, 2.35,
           2.62e-27, 5.50),
       5: (0.00, 11.75, 0.092, 0.00, 0.00, 3.86e-3, 2.86, 20.0, 0.00, 0.00, 1.00, -0.193, 1.36e-5, 1.15, 4.46e-12, 2.61,
           4.31e-27, 5.50),
       6: (0.00, 11.58, 0.091, 0.00, 0.00, 3.84e-3, 2.87, 20.04, 0.00, 0.00, 1.00, -0.192, 1.34e-5, 1.15, 4.46e-12, 2.61,
           4.31e-27, 5.50),
       7: (0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 33.0, 0.00, 0.00, 1.00, -0.022, 1.22e-2, 0.36, 6.51e-8, 1.78,
           3.25e-23, 4.86),
       8: (0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 30.0, 0.00, 0.00, 1.00, -0.017, 1.87e-2, 0.375, 9.0e-10, 2.18,
           1.85e-25, 5.25)}
# Janev et al. 2003, Table 44: H + H2+(v = 0) -> H+ + H2(v'), 1e-16 cm2, at these centre-of-mass energies [eV]
E44 = [0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.7]
S44 = [[3.6, 0.95, 0.22, 7.7e-2, 4.1e-2, 2.5e-2, 2.0e-2, 1.8e-2, 1.8e-2, 2.4e-2],
       [4.9, 1.4, 0.36, 0.13, 7.0e-2, 3.8e-2, 3.4e-2, 3.9e-2, 5.0e-2, 0.11],
       [5.2, 1.7, 0.48, 0.20, 0.13, 8.0e-2, 7.1e-2, 9.0e-2, 0.12, 0.26],
       [8.3, 3.2, 1.1, 0.49, 0.33, 0.28, 0.36, 0.50, 0.68, 1.02],
       [10.8, 18.3, 24.7, 22.2, 20.0, 16.1, 13.8, 11.9, 10.0, 8.2],
       [0.0, 0.15, 0.22, 0.31, 0.42, 0.65, 1.20, 1.40, 1.36, 1.15],
       [0.0, 0.0, 4.6e-2, 6.5e-2, 9.2e-2, 0.16, 0.24, 0.26, 0.28, 0.27],
       [0.0, 0.0, 0.0, 3.8e-2, 5.0e-2, 6.2e-2, 6.3e-2, 5.9e-2, 5.5e-2, 6.7e-2]]


def savin(T):
    t = min(max(T, 1e2), 3e4)
    a, b = SAVIN
    return math.exp(-a / t) * sum(bi * math.log(t) ** i for i, bi in enumerate(b))


def sigma(v, E):
    """Janev et al. 2003: H+ + H2(v) total charge transfer [cm2] at the proton's energy E [eV] (H2 at rest)."""
    if v >= 9:
        f = 1.0 if v == 9 else 1.97 / (v - 8) ** 1.23
        return 1e-16 * 27.0 * f / (E ** 0.033 + 9.85e-10 * E ** 2.16 + 1.66 * f * 1e-25 * E ** 5.25)
    E0, a1, a2, a3, a4, a5, a6, b1, b2, b3, b4, b5, b6, b7, b8, b9, b10, b11 = T31[v]
    slow = np.zeros_like(E)
    if a1 > 0:
        ok = E > E0
        thr = (1.0 - (E0 / E[ok]) ** a3) ** a4 if E0 > 0 else 1.0
        slow[ok] = a1 * E[ok] ** a2 * thr * np.exp(-a5 * E[ok] ** a6)
    fast = b1 * np.exp(-b2 / E ** b3) / (b4 * E ** b5 + b6 * E ** b7 + b8 * E ** b9 + b10 * E ** b11)
    if E0 > 0:                                    # the fits hold from the threshold (Janev et al. 2003, p. 59)
        fast = np.where(E > E0, fast, 0.0)
    return 1e-16 * (slow + fast)


def janev_k(v, T, n=20001):
    mu = MP * MH2 / (MP + MH2) * AMU
    e0 = T31[v][0] / 1.5 if v in T31 else 0.0     # the threshold in the centre-of-mass frame [eV]
    e = e0 + np.logspace(-10 if e0 > 0 else -4, 3, n)     # centre-of-mass energy [eV], from the threshold
    f = sigma(v, 1.5 * e) * e * np.exp(-e * EV / (KB * T))
    return math.sqrt(8.0 / (math.pi * mu)) * (KB * T) ** -1.5 * EV * EV * np.trapezoid(f, e)


def shares(T, n=20001):
    e = np.logspace(-4, math.log10(200.0), n)
    w = e * np.exp(-e * EV / (KB * T))
    r = np.array([np.trapezoid(np.interp(e, E44, s) * w, e) for s in S44])
    return r / r.sum()


def tables(n=20001):
    K = [[savin(10 ** t) for t in LT]] + [[janev_k(v, 10 ** t, n) for t in LT] for v in range(1, 15)]
    P = np.array([shares(10 ** t, n) for t in LT]).T
    return K, P


if __name__ == '__main__':
    K, P = tables()
    if '--check' in sys.argv[1:]:
        K2, P2 = tables(40001)
        dk = max(abs(K[v][i] / K2[v][i] - 1) for v in range(1, 15) for i in range(len(LT)))
        dp = float(np.max(np.abs(P - P2)))
        i4 = LT.index(4.0)
        print('grid %d points, log10 T %.2f - %.2f; v = 0 - %d; v\' = 0 - %d' % (len(LT), LT[0], LT[-1], len(K) - 1, len(P) - 1))
        print('at 1e4 K: k(v=0) %.6e, k(v=4) %.6e cm3 s-1, share into v\'=4 %.6f' % (K[0][i4], K[4][i4], P[4][i4]))
        print('integration: 20001 against 40001 points, largest |dk/k| %.1e, largest |d share| %.1e' % (dk, dp))
        print('Janev et al.\'s v = 0 (not used) over Savin et al.\'s at 1e3, 1e4, 2e4 K: %s'
              % ' '.join('%.3f' % (janev_k(0, T) / savin(T)) for T in (1e3, 1e4, 2e4)))
    else:
        out = ['# MOCASSIN-PDR (DEVLOG-H2 H-059): H+ + H2(X, v) -> H2+ + H by v, and the shares of H + H2+ -> H2(v\') + H+',
               '# by v\'; read by hminus_mod\'s hmRead. Written by tools/h059_hplus_h2_cx.py; do not edit by hand.',
               '# v = 0: Savin et al. 2004 (ApJ 606, L167), Table 1, held at 1e2 and 3e4 K; v = 1 - 14: the Maxwellian',
               '#   average of the cross-sections of Janev, Reiter & Samm 2003 (Forschungszentrum Juelich report Jul-4105,',
               '#   eqs. 144-147, Table 31). The coefficients do not depend on J, as the data do not.',
               '# v\': Janev et al. 2003, Table 44 (H + H2+(v = 0), from Krstic\'s IOSA cross-sections), Maxwellian shares;',
               '#   the total is the network\'s H + H2+ -> H2 + H+. Cite Savin et al. 2004 and Janev et al. 2003.',
               '# Format, after these comments: nT nV nB; the nT values of log10 T [K] (an even grid); nV rows',
               '#   "v log10 k [cm3 s-1]" for v = 0 .. nV-1; nB rows "v\' share" for v\' = 0 .. nB-1 (each T sums to 1).',
               '%d %d %d' % (len(LT), len(K), len(P)),
               ' '.join('%.2f' % t for t in LT)]
        out += ['%d %s' % (v, ' '.join('%.6f' % math.log10(k) for k in K[v])) for v in range(len(K))]
        out += ['%d %s' % (v, ' '.join('%.6e' % p for p in P[v])) for v in range(len(P))]
        sys.stdout.write('\n'.join(out) + '\n')
