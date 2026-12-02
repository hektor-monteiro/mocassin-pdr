# H2 data

Copied unmodified from Cloudy c25.00 (`data/h2/`), the data set of its
large H2 model (Shaw et al. 2005, ApJ 624, 794). The original references are
in each file's `#` header lines:

| file | content | source (per the file header) |
|---|---|---|
| energy_X.dat | X-state rovibrational energies | Komasa et al. 2011 (compiled by K. Kaplan 2016) |
| transprob_X.dat | X-state quadrupole A values | Wolniewicz, Simbotin & Dalgarno 1998, ApJS 115, 293 |
| coll_rates_H_15.dat | H + H2 (de-excitation, incl. reactive) | Lique 2015, MNRAS 453, 810 |
| coll_rates_He_ORNL.dat | He + H2 | Lee et al. (ORNL) |
| coll_rates_H2ortho_ORNL.dat | o-H2 + H2 | Wan et al. 2018, ApJ 862, 132 |
| coll_rates_H2para_ORNL.dat | p-H2 + H2 | Wan et al. 2018, ApJ 862, 132 |
| coll_rates_Hp.dat | H+ + H2 | Gerlich 1990, J. Chem. Phys. 92, 2377 |
| energy_{B,C_plus,C_minus,B_primed,D_plus,D_minus}.dat | rovibrational energies of the excited electronic states B, C+, C-, B', D+, D- | Abgrall, Roueff & Drira 2000, A&AS 141, 297 |
| transprob_{same six}.dat | A values of their lines to X | Abgrall, Roueff & Drira 2000 |
| dissprob_{same six}.dat | their dissociation rate [s^-1] and the kinetic energy released [eV] | Abgrall, Roueff & Drira 2000 |
| energy_dissoc.dat | dissociation energies of the electronic states | as given in the file |
| hminus_deposit.dat | H- + H -> H2(v,J) + e-, rate coefficient by level at 10-1e4 K | Launay, Le Dourneuf & Zeippen 1991, A&A 252, 842 |
| hminus_photodetach.dat | H- photodetachment cross-section, photon energy [eV] and sigma [Mb] (not Cloudy's: the paper's supplementary data) | McLaughlin, Stancil, Sadeghpour & Forrey 2017, J. Phys. B 50, 114001 |
| hplus_h2_cx.dat | H+ + H2(v) -> H2+ + H by v (log10 k on a log10 T grid) and the shares of H + H2+ -> H2(v') + H+ (not Cloudy's: written by tools/h059_hplus_h2_cx.py) | Savin et al. 2004, ApJ 606, L167 (v = 0); Janev, Reiter & Samm 2003, Juelich report Jul-4105 (v >= 1, the shares) |

Added at H-004 (UV pumping): the last four rows. The reading rule is
Cloudy's: a line starting with `#` is a comment, and a file's data end at the
first empty line. That rule is why only v = 0-2 of D- is used: energy_D_minus.dat
has an empty line before the levels "above the dissociation limit".

Added at H-057 (H- and dissociative attachment, a diagnostic until H-060 handed them
to the level model and the chemistry): the two hminus rows, read by source/hminus_mod.f90. hminus_deposit.dat is Cloudy's file, unmodified.
hminus_photodetach.dat is not Cloudy's. Since H-058 it holds the recommended
cross-section of McLaughlin et al. 2017; until then it held the 33 points of
Cloudy's hmiopc table (Doughty, Fraser & McEachran 1966). It is written from the
paper's supplementary data h-pdcross_final (JPBaa6c1fSuppdata1.dat, md5
3777ec3c2ed8d6368d7e3a29e5edf586, at
https://iopscience.iop.org/article/10.1088/1361-6455/aa6c1f/data), its lines as
published but for one repeated 1000 eV point:

    LC_ALL=C python -I tools/h058_hminus_mclaughlin.py JPBaa6c1fSuppdata1.dat > dataPDR/h2/hminus_photodetach.dat
    LC_ALL=C python -I tools/h058_hminus_mclaughlin.py JPBaa6c1fSuppdata1.dat --check

The file's md5 is 415004db9b180dd88806f9b777e3fe51. Cite McLaughlin et al. 2017.

Added at H-059 (the same diagnostic; since H-060 the level model and the network's row 154
use it): hplus_h2_cx.dat, read by source/hminus_mod.f90.
It is written by `LC_ALL=C python -I tools/h059_hplus_h2_cx.py > dataPDR/h2/hplus_h2_cx.dat`
from the tables the tool transcribes (Savin et al. 2004, Table 1; Janev et al. 2003,
Table 31 with eqs. 144-147, and Table 44); `--check` prints the start-up values. md5
9ee1cdc9bf6f64ab53e286493a74eb57. Cite Savin et al. 2004 and Janev et al. 2003.

These are Cloudy's defaults for the five colliders (`h2.cpp`). Cloudy's
licence (zlib) applies to its distribution:

    Copyright (C) 1978-2025 Gary J. Ferland and others.
    This software is provided 'as-is', without any express or implied
    warranty.  In no event will the author be held liable for any damages
    arising from the use of this software.
    Permission is granted to anyone to use this software for any purpose,
    including commercial applications, and to alter it and redistribute it
    freely, subject to the following restrictions:
    1. The origin of this software must not be misrepresented; you must not
       claim that you wrote the original software. If you use this software
       in a product, an acknowledgment in the product documentation would be
       appreciated but is not required.
    2. Altered source versions must be plainly marked as such, and must not be
       misrepresented as being the original software.
    3. This notice may not be removed or altered from any source distribution.

MOCASSIN-PDR's H2 model (source/h2_mod.f90) is a re-implementation in
Fortran from Cloudy's equations and these data; where it follows a Cloudy
convention (linear interpolation in T held at the table ends, g-bar estimates
for same-spin pairs without data) the code says so. Two of its routines are
translated or adapted from Cloudy's source:
h2ShieldFederman (from shieldFederman, rt_continuum_shield_fcn.cpp) and
h2FormDist (from mole_h2_create.cpp); so is yanH2xSec in
source/ionization_mod.f90 (from Yan_H2_CS, mole_h2_etc.cpp). The notice above
applies to them, and a note above each marks it as altered (DEVLOG D-436).
