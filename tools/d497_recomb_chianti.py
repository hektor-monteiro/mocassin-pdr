#!/usr/bin/env python3
"""D-497: write data/recombination_chianti10.1.dat, the total recombination coefficients (radiative and dielectronic)
of every recombining ion of H to Zn, from the CHIANTI 10.1 database.

    python -I tools/d497_recomb_chianti.py CHIANTI_DIR > data/recombination_chianti10.1.dat
    python -I tools/d497_recomb_chianti.py CHIANTI_DIR --check

CHIANTI_DIR is a CHIANTI 10.1 database tree (its VERSION file reads 10.1; https://www.chiantidatabase.org). For each
recombining ion X^(q+), Z = 1-30 and q = 1-Z, it reads <el>_<q+1>.rrparams (required) and <el>_<q+1>.drparams
(absent only for the bare nuclei, which have no dielectronic recombination) and writes one record holding the fits
with their numbers as CHIANTI prints them, after a comment line with CHIANTI's reference for each. --check prints
the record counts and evaluates the coefficient as recomb_mod's recombAlpha (source/recomb_mod.f90) does, at the
six points readRecombData prints at start-up."""
import math
import os
import re
import sys
import unicodedata

EL = 'h he li be b c n o f ne na mg al si p s cl ar k ca sc ti v cr mn fe co ni cu zn'.split()
ROMAN = 'I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII XVIII XIX XX XXI XXII XXIII XXIV XXV XXVI XXVII XXVIII XXIX XXX XXXI'.split()
NUM = re.compile(r'^[-+]?[0-9]*\.?[0-9]+([eEdD][-+]?[0-9]+)?$')
CHECK = ((1, 1, 1.0e4), (2, 1, 1.0e4), (6, 1, 50.0), (8, 2, 1.0e4), (12, 2, 1.0e4), (16, 3, 1.0e4))


def ascii_(s):
    return unicodedata.normalize('NFKD', s).encode('ascii', 'ignore').decode('ascii')


def text(path):
    raw = open(path, 'rb').read()
    try:
        return raw.decode('utf-8')
    except UnicodeDecodeError:
        return raw.decode('latin-1')


def read(path):
    """(type, data lines as token lists, reference) of a CHIANTI .rrparams or .drparams file. The data end at the line
    -1 or, where a file lacks it, at the first line starting with %."""
    L = [l.strip() for l in text(path).split('\n')]
    typ = int(L[0].split()[0])
    data, k = [], 1
    while k < len(L) and L[k] != '-1' and not L[k].startswith('%'):
        if L[k]:
            data.append(L[k].split())
        k += 1
    rest = [l for l in L[k:] if l and l != '-1' and not l.startswith('%') and not l.startswith('filename')]
    # the reference: the author lines (they have commas) up to the first line with a year, joined
    ref = []
    for l in rest:
        if ',' in l or ';' in l:
            ref.append(l)
        if ref and re.search(r'(19|20)[0-9][0-9]', l):
            break
    ref = ' '.join(ref) if ref else (rest[0] if rest else '')
    for row in data:
        if not all(NUM.match(t) for t in row):
            sys.exit('%s: a data line does not parse: %s' % (path, row))
    return typ, data, ascii_(ref)[:160]


def ion(z, q, chianti):
    el = EL[z - 1]
    lab = '%s_%d' % (el, q + 1)
    rp = os.path.join(chianti, el, lab, lab + '.rrparams')
    dp = os.path.join(chianti, el, lab, lab + '.drparams')
    if not os.path.exists(rp):
        sys.exit('%s: missing' % rp)
    rt, rd, rref = read(rp)
    if len(rd) != 1 or int(rd[0][0]) != z or int(rd[0][1]) != q + 1:
        sys.exit('%s: expected one line for Z %d ion %d, got %s' % (rp, z, q + 1, rd))
    if rt in (1, 2):
        if rd[0][2] != '1' or len(rd[0]) != (7 if rt == 1 else 9):
            sys.exit('%s: type %d line has %d tokens, index %s' % (rp, rt, len(rd[0]), rd[0][2]))
        rr = rd[0][3:]
    elif rt == 3:
        if len(rd[0]) != 4:
            sys.exit('%s: type 3 line has %d tokens' % (rp, len(rd[0])))
        rr = rd[0][2:]
    else:
        sys.exit('%s: unknown RR type %d' % (rp, rt))
    if os.path.exists(dp):
        dt, dd, dref = read(dp)
        if any(int(r[0]) != z or int(r[1]) != q + 1 for r in dd):
            sys.exit('%s: a line is not Z %d ion %d' % (dp, z, q + 1))
        if dt == 1:
            if len(dd) != 2 or len(dd[0]) != len(dd[1]) or not 3 <= len(dd[0]) <= 11:
                sys.exit('%s: type 1 needs two lines of equal length' % dp)
            e, c = dd[0][2:], dd[1][2:]
        elif dt == 2:
            if len(dd) != 1 or len(dd[0]) != 6:
                sys.exit('%s: type 2 needs one line of six tokens' % dp)
            c, e = dd[0][2:4], dd[0][4:6]                   # A, B and T0, T1
        else:
            sys.exit('%s: unknown DR type %d' % (dp, dt))
    else:
        if q != z:
            sys.exit('%s: missing for an ion that is not a bare nucleus' % dp)
        dt, e, c, dref = 0, [], [], 'none (bare nucleus)'
    return dict(z=z, q=q, lab=lab, rt=rt, rr=rr, rref=rref, dt=dt, e=e, c=c, dref=dref)


def records(chianti):
    ver = open(os.path.join(chianti, 'VERSION')).read().split()
    if not ver or ver[0] != '10.1':
        sys.exit('%s: VERSION is %s, not 10.1' % (chianti, ver))
    return [ion(z, q, chianti) for z in range(1, 31) for q in range(1, z + 1)]


def write(R):
    out = ['# MOCASSIN-PDR (DEVLOG D-497): total recombination coefficients, radiative (RR) plus dielectronic (DR), of every',
           '#   recombining ion of H to Zn, X^(q+) + e- -> X^((q-1)+), from the fits of the CHIANTI database, version 10.1',
           '#   (.rrparams and .drparams), with their numbers as CHIANTI prints them. Written by tools/d497_recomb_chianti.py',
           '#   from a CHIANTI 10.1 tree; do not edit by hand. Read by readRecombData and evaluated by recombAlpha',
           '#   (source/recomb_mod.f90).',
           '# CHIANTI is distributed freely; acknowledge it and state the version (https://www.chiantidatabase.org):',
           '#   Dere et al. 1997, A&AS 125, 149; Dere et al. 2023, ApJS 268, 52. Most fits are Badnell 2006, ApJS 167, 334',
           '#   (RR) and the series of Badnell et al. 2003, A&A 406, 1151 (DR); each record\'s own references precede it.',
           '# Each record, one line: Z q rrType r1 r2 r3 r4 r5 r6 drType n E1 ... E9 c1 ... c9, unused values 0.',
           '#   rrType 1: alpha = r1/[s (1+s)^(1-r2) (1+sqrt(T/r4))^(1+r2)], s = sqrt(T/r3) (Badnell 2006, Verner & Ferland',
           '#             1996); 2: the same with r2 -> r2 + r5 exp(-r6/T); 3: alpha = r1 (T/1e4 K)^(-r2).',
           '#   drType 0: none; 1: alpha = T^(-3/2) sum_i c_i exp(-E_i/T), i = 1..n (E in K); 2: alpha = c1 T^(-3/2)',
           '#             exp(-E1/T) (1 + c2 exp(-E2/T)) (CHIANTI\'s A, B, T0, T1).',
           '#   Units: alpha [cm3 s-1], T [K].']
    for r in R:
        rr = r['rr'] + ['0.0'] * (6 - len(r['rr']))
        e = r['e'] + ['0.0'] * (9 - len(r['e']))
        c = r['c'] + ['0.0'] * (9 - len(r['c']))
        out.append('# %s %s <- %s (%s): RR %s | DR %s' % (EL[r['z'] - 1].capitalize(), ROMAN[r['q'] - 1], ROMAN[r['q']], r['lab'],
                                                     r['rref'], r['dref']))
        out.append('%2d %2d %d %s %d %d %s %s' % (r['z'], r['q'], r['rt'], ' '.join(rr), r['dt'], len(r['e']), ' '.join(e), ' '.join(c)))
    return out


def alpha(r, T):
    """recombAlpha's evaluation (source/recomb_mod.f90)."""
    p = [float(x) for x in r['rr']] + [0.0] * (6 - len(r['rr']))
    if r['rt'] in (1, 2):
        b = p[1] + (p[4] * math.exp(-p[5] / T) if r['rt'] == 2 else 0.0)
        s = math.sqrt(T / p[2])
        a = p[0] / (s * (1.0 + s) ** (1.0 - b) * (1.0 + math.sqrt(T / p[3])) ** (1.0 + b))
    else:
        a = p[0] * (T / 1.0e4) ** (-p[1])
    e = [float(x) for x in r['e']]
    c = [float(x) for x in r['c']]
    d = 0.0
    if r['dt'] == 1:
        d = T ** -1.5 * sum(ci * math.exp(-ei / T) for ci, ei in zip(c, e))
    elif r['dt'] == 2:
        d = c[0] * T ** -1.5 * math.exp(-e[0] / T) * (1.0 + c[1] * math.exp(-e[1] / T))
    return a + max(d, 0.0)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    R = records(sys.argv[1])
    if '--check' in sys.argv[2:]:
        out = write(R)
        print('records %d, data lines %d, comment lines %d' % (len(R), sum(1 for s in out if not s.startswith('#')),
                                                               sum(1 for s in out if s.startswith('#'))))
        for k in (1, 2, 3):
            print('RR type %d: %d ions' % (k, sum(1 for r in R if r['rt'] == k)))
        for k in (0, 1, 2):
            print('DR type %d: %d ions' % (k, sum(1 for r in R if r['dt'] == k)))
        by = {(r['z'], r['q']): r for r in R}
        for z, q, T in CHECK:
            print('alpha(Z %2d, q %d, T %8.1f K) = %.6e' % (z, q, T, alpha(by[(z, q)], T)))
    else:
        print('\n'.join(write(R)))
