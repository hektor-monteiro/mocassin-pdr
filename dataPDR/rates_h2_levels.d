# MOCASSIN-PDR (DEVLOG D-492): rate coefficients of reactions with H2 by rovibrational level of X.
# Written by tools/d492_h2_level_rates.py; do not edit by hand.
#
# reactant1 reactant2 product1 product2 vmin vmax Jmin Jmax type alpha beta gamma Tmin source
#   fit: k = alpha (T/300)^beta exp(-gamma/T) [cm3 s-1]; when gamma < 0, T below Tmin is taken as Tmin
#   red: the network row's own alpha, beta, gamma, with gamma lowered by the level's energy E:
#        k = alpha (T/300)^beta exp(-max(0, gamma - E/k_B)/T); the four numbers on the line are not used
#   cx:  H+ + H2(v) -> H2+ + H by the level's v from dataPDR/h2/hplus_h2_cx.dat, which hminus_mod reads
#        (DEVLOG-H2 H-059, H-060); the four numbers on the line are not used
# A level takes the first line, in this order, whose reaction and (v, J) ranges contain it; a level that
# no line contains keeps the network's own coefficient. The pair (reactants, products) must match
# exactly one row of the network.
#
# C+ + H2 -> CH+ + H: Gonzalez-Lezana et al. 2026 (Phys. Chem. Chem. Phys. 28, 4065), supplementary
#   Part A: per initial level the sum of the state-to-state coefficients over the printed product rows at
#   50, 100, 500, 1000, 1500 K, fitted in ln k. Levels above those computed take the nearest computed one.
C+   H2   CH+  H     0  0  0  0 fit  1.1296e-10   0.3085   4650.0   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  1  1 fit  9.6566e-11   0.3989   4482.5   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  2  2 fit  1.1147e-10   0.3234   4145.2   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  3  3 fit  9.5434e-11   0.4148   3626.2   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  4  4 fit  1.0960e-10   0.3770   2960.4   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  5  5 fit  9.6468e-11   0.4201   2129.0   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  6  6 fit  1.1363e-10   0.3466   1165.7   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  7  7 fit  9.5107e-11   0.4517     44.6   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  8  8 fit  3.8137e-10  -0.1267    -28.6   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0  9  9 fit  4.8358e-10  -0.1017    -23.7   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0 10 10 fit  5.4924e-10  -0.0890    -21.9   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0 11 11 fit  6.0203e-10  -0.1114    -19.1   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0 12 12 fit  5.8233e-10  -0.0744    -19.4   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0 13 13 fit  6.0044e-10  -0.0922    -15.3   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  0  0 fit  3.8290e-10  -0.1539    -18.7   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  1  1 fit  4.1862e-10  -0.0592    -29.3   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  2  2 fit  4.2020e-10  -0.1004    -23.2   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  3  3 fit  4.6068e-10  -0.1145    -23.0   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  4  4 fit  4.8570e-10  -0.0743    -23.2   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  5  5 fit  4.9353e-10  -0.0539    -25.0   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  6  6 fit  5.2392e-10  -0.0444    -26.7   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  7  7 fit  5.5365e-10  -0.0447    -27.3   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  8  8 fit  5.9509e-10  -0.0647    -25.3   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1  9  9 fit  6.1554e-10  -0.0791    -23.1   50.0 GonzalezLezana2026
C+   H2   CH+  H     1  1 10 10 fit  5.4990e-10  -0.0602    -23.5   50.0 GonzalezLezana2026
C+   H2   CH+  H     2  2  0  0 fit  5.7634e-10  -0.0509    -22.7   50.0 GonzalezLezana2026
C+   H2   CH+  H     2  2  1  1 fit  5.7676e-10  -0.0374    -24.2   50.0 GonzalezLezana2026
C+   H2   CH+  H     2  2  2  2 fit  5.6343e-10  -0.0406    -22.9   50.0 GonzalezLezana2026
C+   H2   CH+  H     2  2  3  3 fit  5.8160e-10  -0.0462    -23.7   50.0 GonzalezLezana2026
C+   H2   CH+  H     2  2  4  4 fit  5.7152e-10  -0.0472    -24.1   50.0 GonzalezLezana2026
C+   H2   CH+  H     2  2  5  5 fit  5.2809e-10  -0.0392    -25.3   50.0 GonzalezLezana2026
C+   H2   CH+  H     0  0 14 99 fit  6.0044e-10  -0.0922    -15.3   50.0 GonzalezLezana2026_v0J13
C+   H2   CH+  H     1  1 11 99 fit  5.4990e-10  -0.0602    -23.5   50.0 GonzalezLezana2026_v1J10
C+   H2   CH+  H     2  2  6 99 fit  5.2809e-10  -0.0392    -25.3   50.0 GonzalezLezana2026_v2J5
C+   H2   CH+  H     3 99  0  0 fit  5.7634e-10  -0.0509    -22.7   50.0 GonzalezLezana2026_v2J0
C+   H2   CH+  H     3 99  1  1 fit  5.7676e-10  -0.0374    -24.2   50.0 GonzalezLezana2026_v2J1
C+   H2   CH+  H     3 99  2  2 fit  5.6343e-10  -0.0406    -22.9   50.0 GonzalezLezana2026_v2J2
C+   H2   CH+  H     3 99  3  3 fit  5.8160e-10  -0.0462    -23.7   50.0 GonzalezLezana2026_v2J3
C+   H2   CH+  H     3 99  4  4 fit  5.7152e-10  -0.0472    -24.1   50.0 GonzalezLezana2026_v2J4
C+   H2   CH+  H     3 99  5 99 fit  5.2809e-10  -0.0392    -25.3   50.0 GonzalezLezana2026_v2J5
#
# O + H2 -> OH + H: Veselinova et al. 2021 (A&A 648, A76), Table 1 (fits valid 100-3000 K; v = 0,
#   j = 0-3: 200-3000 K). j > 10 takes j = 10 of the same v; v > 7 takes v = 7.
O    H2   OH   H     0  0  0  0 fit  4.8730e-14   2.9453   3145.4  100.0 Veselinova2021
O    H2   OH   H     0  0  1  1 fit  3.8490e-14   3.0578   2827.4  100.0 Veselinova2021
O    H2   OH   H     0  0  2  2 fit  2.9750e-14   3.2066   2378.9  100.0 Veselinova2021
O    H2   OH   H     0  0  3  3 fit  1.6420e-14   3.5176   1818.9  100.0 Veselinova2021
O    H2   OH   H     0  0  4  4 fit  6.6500e-15   3.9662   1224.9  100.0 Veselinova2021
O    H2   OH   H     0  0  5  5 fit  7.5220e-15   3.9510   1045.5  100.0 Veselinova2021
O    H2   OH   H     0  0  6  6 fit  8.3920e-15   3.9388    912.4  100.0 Veselinova2021
O    H2   OH   H     0  0  7  7 fit  1.0970e-14   3.8553    848.8  100.0 Veselinova2021
O    H2   OH   H     0  0  8  8 fit  1.5380e-14   3.7356    793.8  100.0 Veselinova2021
O    H2   OH   H     0  0  9  9 fit  1.9680e-14   3.6597    703.5  100.0 Veselinova2021
O    H2   OH   H     0  0 10 10 fit  2.8230e-14   3.5505    662.5  100.0 Veselinova2021
O    H2   OH   H     1  1  0  0 fit  5.8330e-15   4.1903    354.2  100.0 Veselinova2021
O    H2   OH   H     1  1  1  1 fit  1.5040e-14   3.7943    484.4  100.0 Veselinova2021
O    H2   OH   H     1  1  2  2 fit  2.9560e-14   3.5601    466.7  100.0 Veselinova2021
O    H2   OH   H     1  1  3  3 fit  3.2770e-14   3.5936    296.4  100.0 Veselinova2021
O    H2   OH   H     1  1  4  4 fit  5.2330e-14   3.4386    308.0  100.0 Veselinova2021
O    H2   OH   H     1  1  5  5 fit  6.7470e-14   3.3745    307.5  100.0 Veselinova2021
O    H2   OH   H     1  1  6  6 fit  7.9630e-14   3.3506    303.9  100.0 Veselinova2021
O    H2   OH   H     1  1  7  7 fit  2.2450e-13   2.9066    554.3  100.0 Veselinova2021
O    H2   OH   H     1  1  8  8 fit  3.0090e-13   2.8003    535.9  100.0 Veselinova2021
O    H2   OH   H     1  1  9  9 fit  3.7080e-13   2.7379    474.3  100.0 Veselinova2021
O    H2   OH   H     1  1 10 10 fit  4.7960e-13   2.6591    404.5  100.0 Veselinova2021
O    H2   OH   H     2  2  0  0 fit  2.3080e-13   2.7935    319.1  100.0 Veselinova2021
O    H2   OH   H     2  2  1  1 fit  6.6290e-13   2.3507    475.4  100.0 Veselinova2021
O    H2   OH   H     2  2  2  2 fit  1.9930e-12   1.8977    610.9  100.0 Veselinova2021
O    H2   OH   H     2  2  3  3 fit  3.1180e-12   1.7319    600.6  100.0 Veselinova2021
O    H2   OH   H     2  2  4  4 fit  2.4910e-12   1.8734    482.1  100.0 Veselinova2021
O    H2   OH   H     2  2  5  5 fit  1.8900e-12   2.0457    397.2  100.0 Veselinova2021
O    H2   OH   H     2  2  6  6 fit  1.9050e-12   2.0860    382.1  100.0 Veselinova2021
O    H2   OH   H     2  2  7  7 fit  3.8160e-12   1.7968    533.1  100.0 Veselinova2021
O    H2   OH   H     2  2  8  8 fit  6.6000e-12   1.5654    591.6  100.0 Veselinova2021
O    H2   OH   H     2  2  9  9 fit  8.4680e-12   1.4712    547.7  100.0 Veselinova2021
O    H2   OH   H     2  2 10 10 fit  9.6670e-12   1.4332    463.3  100.0 Veselinova2021
O    H2   OH   H     3  3  0  0 fit  2.9490e-12   1.8080    279.0  100.0 Veselinova2021
O    H2   OH   H     3  3  1  1 fit  8.2690e-12   1.3639    417.9  100.0 Veselinova2021
O    H2   OH   H     3  3  2  2 fit  1.6340e-11   1.0928    453.1  100.0 Veselinova2021
O    H2   OH   H     3  3  3  3 fit  1.6330e-11   1.1446    403.6  100.0 Veselinova2021
O    H2   OH   H     3  3  4  4 fit  1.4820e-11   1.2310    407.4  100.0 Veselinova2021
O    H2   OH   H     3  3  5  5 fit  1.2960e-11   1.3220    373.7  100.0 Veselinova2021
O    H2   OH   H     3  3  6  6 fit  1.5820e-11   1.2313    344.8  100.0 Veselinova2021
O    H2   OH   H     3  3  7  7 fit  3.0200e-11   0.9518    442.9  100.0 Veselinova2021
O    H2   OH   H     3  3  8  8 fit  3.9330e-11   0.8634    443.7  100.0 Veselinova2021
O    H2   OH   H     3  3  9  9 fit  4.6660e-11   0.8169    426.5  100.0 Veselinova2021
O    H2   OH   H     3  3 10 10 fit  4.7340e-11   0.8362    360.0  100.0 Veselinova2021
O    H2   OH   H     4  4  0  0 fit  1.2690e-11   1.2721     87.9  100.0 Veselinova2021
O    H2   OH   H     4  4  1  1 fit  2.5370e-11   0.9839    181.8  100.0 Veselinova2021
O    H2   OH   H     4  4  2  2 fit  2.8340e-11   0.9737    116.5  100.0 Veselinova2021
O    H2   OH   H     4  4  3  3 fit  2.7080e-11   1.0343     75.0  100.0 Veselinova2021
O    H2   OH   H     4  4  4  4 fit  2.7210e-11   1.0737    123.5  100.0 Veselinova2021
O    H2   OH   H     4  4  5  5 fit  3.0990e-11   1.0361    156.3  100.0 Veselinova2021
O    H2   OH   H     4  4  6  6 fit  3.6860e-11   0.9562    111.5  100.0 Veselinova2021
O    H2   OH   H     4  4  7  7 fit  4.9020e-11   0.8408    103.4  100.0 Veselinova2021
O    H2   OH   H     4  4  8  8 fit  6.0810e-11   0.7665     95.3  100.0 Veselinova2021
O    H2   OH   H     4  4  9  9 fit  7.2970e-11   0.7072     84.2  100.0 Veselinova2021
O    H2   OH   H     4  4 10 10 fit  9.7030e-11   0.6053    148.6  100.0 Veselinova2021
O    H2   OH   H     5  5  0  0 fit  3.7580e-11   0.8816    -63.7  100.0 Veselinova2021
O    H2   OH   H     5  5  1  1 fit  4.7970e-11   0.8114     -7.2  100.0 Veselinova2021
O    H2   OH   H     5  5  2  2 fit  5.2900e-11   0.8122     -3.4  100.0 Veselinova2021
O    H2   OH   H     5  5  3  3 fit  5.5410e-11   0.8329     10.3  100.0 Veselinova2021
O    H2   OH   H     5  5  4  4 fit  6.0320e-11   0.8214     49.8  100.0 Veselinova2021
O    H2   OH   H     5  5  5  5 fit  6.9020e-11   0.7596     37.8  100.0 Veselinova2021
O    H2   OH   H     5  5  6  6 fit  8.3840e-11   0.6871     62.7  100.0 Veselinova2021
O    H2   OH   H     5  5  7  7 fit  1.0830e-10   0.5929     69.8  100.0 Veselinova2021
O    H2   OH   H     5  5  8  8 fit  1.2370e-10   0.5479     10.4  100.0 Veselinova2021
O    H2   OH   H     5  5  9  9 fit  1.4100e-10   0.5093     -0.5  100.0 Veselinova2021
O    H2   OH   H     5  5 10 10 fit  1.5470e-10   0.4875      2.9  100.0 Veselinova2021
O    H2   OH   H     6  6  0  0 fit  6.1240e-11   0.8417     -9.7  100.0 Veselinova2021
O    H2   OH   H     6  6  1  1 fit  8.9040e-11   0.6775    -24.5  100.0 Veselinova2021
O    H2   OH   H     6  6  2  2 fit  1.2200e-10   0.5626      1.1  100.0 Veselinova2021
O    H2   OH   H     6  6  3  3 fit  1.2430e-10   0.5739     -6.8  100.0 Veselinova2021
O    H2   OH   H     6  6  4  4 fit  1.2250e-10   0.5886    -30.5  100.0 Veselinova2021
O    H2   OH   H     6  6  5  5 fit  1.3650e-10   0.5445    -35.3  100.0 Veselinova2021
O    H2   OH   H     6  6  6  6 fit  1.4870e-10   0.5239    -35.0  100.0 Veselinova2021
O    H2   OH   H     6  6  7  7 fit  1.7290e-10   0.4752    -23.5  100.0 Veselinova2021
O    H2   OH   H     6  6  8  8 fit  2.0500e-10   0.4161    -29.7  100.0 Veselinova2021
O    H2   OH   H     6  6  9  9 fit  2.2800e-10   0.3848    -33.5  100.0 Veselinova2021
O    H2   OH   H     6  6 10 10 fit  2.4220e-10   0.3759    -27.0  100.0 Veselinova2021
O    H2   OH   H     7  7  0  0 fit  1.6860e-10   0.5093     -5.7  100.0 Veselinova2021
O    H2   OH   H     7  7  1  1 fit  1.8290e-10   0.4753    -28.7  100.0 Veselinova2021
O    H2   OH   H     7  7  2  2 fit  1.9710e-10   0.4509    -27.7  100.0 Veselinova2021
O    H2   OH   H     7  7  3  3 fit  2.0070e-10   0.4486    -32.0  100.0 Veselinova2021
O    H2   OH   H     7  7  4  4 fit  2.0880e-10   0.4367    -37.6  100.0 Veselinova2021
O    H2   OH   H     7  7  5  5 fit  2.2920e-10   0.4004    -29.9  100.0 Veselinova2021
O    H2   OH   H     7  7  6  6 fit  2.3900e-10   0.3966    -25.6  100.0 Veselinova2021
O    H2   OH   H     7  7  7  7 fit  2.6440e-10   0.3703    -11.1  100.0 Veselinova2021
O    H2   OH   H     7  7  8  8 fit  3.0210e-10   0.3258     -2.9  100.0 Veselinova2021
O    H2   OH   H     7  7  9  9 fit  3.2610e-10   0.3056      2.5  100.0 Veselinova2021
O    H2   OH   H     7  7 10 10 fit  3.3190e-10   0.3127      9.5  100.0 Veselinova2021
O    H2   OH   H     0  0 11 99 fit  2.8230e-14   3.5505    662.5  100.0 Veselinova2021_v0J10
O    H2   OH   H     1  1 11 99 fit  4.7960e-13   2.6591    404.5  100.0 Veselinova2021_v1J10
O    H2   OH   H     2  2 11 99 fit  9.6670e-12   1.4332    463.3  100.0 Veselinova2021_v2J10
O    H2   OH   H     3  3 11 99 fit  4.7340e-11   0.8362    360.0  100.0 Veselinova2021_v3J10
O    H2   OH   H     4  4 11 99 fit  9.7030e-11   0.6053    148.6  100.0 Veselinova2021_v4J10
O    H2   OH   H     5  5 11 99 fit  1.5470e-10   0.4875      2.9  100.0 Veselinova2021_v5J10
O    H2   OH   H     6  6 11 99 fit  2.4220e-10   0.3759    -27.0  100.0 Veselinova2021_v6J10
O    H2   OH   H     7  7 11 99 fit  3.3190e-10   0.3127      9.5  100.0 Veselinova2021_v7J10
O    H2   OH   H     8 99  0  0 fit  1.6860e-10   0.5093     -5.7  100.0 Veselinova2021_v7J0
O    H2   OH   H     8 99  1  1 fit  1.8290e-10   0.4753    -28.7  100.0 Veselinova2021_v7J1
O    H2   OH   H     8 99  2  2 fit  1.9710e-10   0.4509    -27.7  100.0 Veselinova2021_v7J2
O    H2   OH   H     8 99  3  3 fit  2.0070e-10   0.4486    -32.0  100.0 Veselinova2021_v7J3
O    H2   OH   H     8 99  4  4 fit  2.0880e-10   0.4367    -37.6  100.0 Veselinova2021_v7J4
O    H2   OH   H     8 99  5  5 fit  2.2920e-10   0.4004    -29.9  100.0 Veselinova2021_v7J5
O    H2   OH   H     8 99  6  6 fit  2.3900e-10   0.3966    -25.6  100.0 Veselinova2021_v7J6
O    H2   OH   H     8 99  7  7 fit  2.6440e-10   0.3703    -11.1  100.0 Veselinova2021_v7J7
O    H2   OH   H     8 99  8  8 fit  3.0210e-10   0.3258     -2.9  100.0 Veselinova2021_v7J8
O    H2   OH   H     8 99  9  9 fit  3.2610e-10   0.3056      2.5  100.0 Veselinova2021_v7J9
O    H2   OH   H     8 99 10 99 fit  3.3190e-10   0.3127      9.5  100.0 Veselinova2021_v7J10
#
# C + H2 -> CH + H (endothermic by 0.99 eV) and CH + H2 -> CH2 + H: no state-specific data. For v >= 1
#   the threshold is lowered by the level's energy (Agundez et al. 2010, ApJ 713, 662: v >= 2 at about
#   the collision rate for C); v = 0 keeps the network's thermal coefficient.
C    H2   CH   H     1 99  0 99 red  0.0000e+00   0.0000      0.0    0.0 Agundez2010
CH   H2   CH2  H     1 99  0 99 red  0.0000e+00   0.0000      0.0    0.0 Agundez2010
#
# OH + H2 -> H2O + H: v >= 1 at the H2(v=1) coefficient of Agundez et al. 2010, Table 1 (Zellner &
#   Steinert 1981; Truong 1995; 250-2000 K); v = 0 keeps the network's thermal coefficient.
OH   H2   H2O  H     1 99  0 99 fit  1.5200e-11   1.3300    902.0  250.0 Agundez2010
#
# H+ + H2 -> H2+ + H: every level by its v, Savin et al. 2004 (v = 0) and Janev, Reiter & Samm 2003
#   (v >= 1), as tabulated in dataPDR/h2/hplus_h2_cx.dat (tools/h059_hplus_h2_cx.py).
H+   H2   H2+  H     0 99  0 99 cx   0.0000e+00   0.0000      0.0    0.0 Savin2004_Janev2003
