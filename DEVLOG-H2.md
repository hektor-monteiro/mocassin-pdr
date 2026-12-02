# DEVLOG-H2 - the H2 level model (branch h2-model)

The development log of the `h2-model` branch (DEVLOG D-388): the same rules
as DEVLOG.md - every discussion and decision gets an entry, a summary row
here and a dated body below, with what was measured, what it means and what
is not yet known. Entries are H-numbered; at the final merge they are folded
into DEVLOG.md. Production's own history (D-001..D-388 and on) is in
DEVLOG.md and arrives here by merge.

| ID | Summary | Status | Date |
|---|---|---|---|
| H-001 | **Branch created at the user's go-ahead (D-388): `h2-model` from c27e658, tagged `pdr-coupling-v1.1` on production, in worktree ~/software/mocassin_h2, with this log and a CLAUDE.md note (own install prefix, own runs/, merge production in regularly).** Plan: D-387's transition-zone H2 excess is diagnosed on production first; then stage A (D-385), the post-processing H2 level model | Done | 2026-09-28 |
| H-002 | **Production's D-389 merged in, and turned into requirements for the H2 model.** Cloudy's pn150k H2 lines all come from the PDR (2.121 um at emission-weighted 118 K, pumped; rotational lines at ~60 K). Whether the transition zone adds collisional emission (Aleman & Gruenwald) turns on the TZ H2 abundance, 1e-10 (Cloudy) / 1e-7 (ours) / 1e-5 (A&G), which is set by how gas-phase H2 survives electrons. So the model needs: level-resolved formation (H2+ route at 1.83 eV, H- associative detachment, grains); destruction of excited levels by electrons (dissociative attachment) and by collisions; collisions with e-, H+, H at thousands of K; UV pumping; and, in stage B, the chemistry's TZ H2 following from it. First validation target: Cloudy's pn150k PDR H2 lines (d389-cloudy-h2s has the per-zone emissivities) | Open | 2026-09-28 |
| H-003 | **Stage A, step 1: the X-state level solver (`source/h2_mod.f90`), re-implemented from Cloudy c25.00's data and conventions, matches Cloudy's large H2 model to 0-0.5% on every level that collisions and radiative decay set, across 15 one-zone models (T 50-3000 K, n_H 1e2-1e6).** Data vendored into dataPDR/h2 with provenance and the zlib notice (X energies, Wolniewicz et al. A values, the five default collision sets). Levels: 302 X, energy-ordered; colliders H, He, o-H2, p-H2, H+; linear-in-T interpolation held at the table ends; g-bar for same-spin pairs without data; detailed balance on (2J+1)(2I+1). One defect found by the comparison and fixed: transprob_X lists some transitions twice (E2 + M1, Pachucki & Komasa 2011), which Cloudy adds; overwriting them had doubled v=1 populations at low density. Test: `make h2Test`, `tools/h003_compare.py runs/h003-cloudy-lev`. Not yet included: formation into levels, destruction, cosmic rays, UV pumping (the non-thermal populations, which is where the remaining differences are), electrons. All four flavours build | Done | 2026-09-28 |
| H-004 | **Stage A, step 2: ultraviolet pumping. The excited electronic states (B, C+, C-, B', D+, D-: 1,592 levels, 32,453 lines to X, Abgrall et al. 2000) are in `h2_mod`, with the cascade back into X, the Solomon dissociation rate per level, and formation on grains in Takahashi & Uehara's (v, J) distribution. Against 16 one-zone Cloudy models (T 100 and 1000 K, n_H 1e2-1e6, FUV 1-1e4 Habing), with Cloudy's own populations put in: pump rate per level 1.000, Solomon rate of H2g 1.000, radiative rate into each level 0.996-1.001.** Solomon rate of H2* 0.94-0.96, and 0.997-0.998 once Cloudy's direct photodissociation of H2* (all H2* taken at 2.5 eV) is added - a process not yet in ours. **Our own populations differ from Cloudy's by 0.07 dex in the median (v >= 1 levels 8-21% lower in each model's median at 1-100 Habing, ground levels up to 24% higher at 1e4), and the cause is Cloudy's bookkeeping, not its rates:** it applies its network's H2g Solomon rate a second time as a uniform sink on the H2g levels, solves the levels without a sum rule, and rescales every population by one factor f (1.06-1.11 at n <= 1e4, read off its own saved rates). Our rates put through that scheme reproduce Cloudy's populations to 0.002-0.018 dex in 15 of 16 models (0.040 in the other) and its f to 0.021 or better. Not adopted: ours replaces each destroyed molecule by a formed one and keeps the sum. Line ratios are unaffected (2-1 S(1)/1-0 S(1) = 0.53-0.55 at low density in both, equal to 0.005 in 15 models). Three hypotheses discarded (formation distribution, H- route, LTE-distributed sources). Two of 18 Cloudy models had too little H2 for its large model to run. Next: line self-shielding | Done | 2026-10-02 |
| H-005 | **Stage A, step 3: self-shielding of the pumping lines and trapping of the fluorescent photons, marched through a Cloudy PDR slab (100 K, n_H 1e4, 100 Habing, to A_V = 3). The model's shielding - a Voigt line integrated numerically, damping from the upper level's total decay rate, averaged through each zone - follows Draine & Bertoldi's (1996) shielding function without its overlap factor to 0.79-1.00 from N(H2) = 1e18 to 1e21. Cloudy's own H2g Solomon rate is 0.28-0.36 of DB96 at N(H2) = 1e17-1e20, because it takes each line's damping from that line's own A: the upper level's total decay rate is 20x larger in the median (8-157).** Machinery checked first, with Cloudy's choices put in (Federman fit, own-A damping, its optical depths): line-centre tau and damping agree to 0.04% and 0.00% over 1,216 thick lines; pump rate per level in the shielded zones 0.97-1.00 of Cloudy's at N(H2) = 1e15-1e20; with photon trapping the H2g Solomon rate 0.93-0.97; and through Cloudy's closure (H-004) its excited fraction 0.92-0.98. **For the same slab the model's excited-level columns are 2.4x Cloudy's (v >= 1 levels 1.7-3.9x, median 2.45), and all its pumping absorptions 3.2x the Cloudy-like march's.** Not in yet: line overlap (DB96's factor is 0.9 at 1e19, 0.7 at 1e20, 0.3 at 1e21; 30% of the pumping lies above 1e20). Our ortho/para ratio reaches 60 in a thin layer at N(H2) ~ 1e16 (Cloudy 5.4), unchecked. Next: line overlap, then the field and columns from a MOCASSIN run | Done | 2026-10-02 |
| H-006 | **Stage A, step 4: line overlap. Each pumping line's shielding is now its own times the mean transmission of all the other H2 lines over the frequencies where it absorbs, a six-point quadrature placed by the line's own absorption (`lineOverlap`). Against the exact integral on a 0.05 cm^-1 grid across the whole band, the factor overlap puts on the H2g Solomon rate is reproduced to 0.2-1.6% from N(H2) = 1e17 to 3e20 and 4.5% at 1e21 (exact 0.96, 0.93, 0.86, 0.65, 0.49, 0.32), and the exact factor is within 5% of Draine & Bertoldi's overlap term.** In the slab the model's shielding is now 0.70-0.95 of the full DB96 fit at 1e18-1e21. **H-005's numbers are revised: overlap lowers the model's total pumping by 33% (H-005 estimated 20%), and its excited-level columns are 1.63x Cloudy's (v >= 1 levels 1.25-2.77, median 1.66), not 2.44x.** Cost ~55 ms per call, so a cell computes it once and reuses it while iterating. Not in: shading by H I Lyman lines; a photon absorbed in another line's wing is counted as lost, not as a pump of that line. Next: the field and level columns from a MOCASSIN run | Done | 2026-10-02 |
| H-007 | **Stage A, step 5: the level model inside MOCASSIN, on the finished model (`pdr_mod` `h2LevelModel`, called on every rank before the final output; 3D build).** Per cell: MOCASSIN's Te and the chemistry's densities; the MC field in the bin of each pumping line, split as pdrStep splits it (direct part behind the star-ward level columns, diffuse part on traceDiffuseSites' scattering sites behind their two-leg level columns); line shielding and overlap averaged through the cell's own column; photon escape over the twelve line rays; formation on silicate and carbonaceous surfaces in the proportion of the chemistry's own rate on each. Other cells' populations are the previous sweep's; sweeps repeat until four lines move by under 1%. Output: lineFluxH2.out, h2Cells.out (with the chemistry's own H2 photodissociation rate beside the levels'), h2Pop.bin. **First full run (hiipdr 21^3, 4,661 cells): 4 sweeps, 286 s on 14 ranks; 1-0 S(1) = 6.2e33 erg/s = 7.2e-4 Hbeta, 2-1 S(1)/1-0 S(1) = 0.53; the levels' Solomon rate is 2.6x the chemistry's in the ionized gas, 1.5-1.8x in unshielded cold gas, 0.4-0.7x in shielded gas.** The in-code field conversion agrees with an offline one from pdrFUVspec.out to 3-8%. The result is sensitive to how the cell's own column is treated (4.6x in 1-0 S(1) between leaving it out of the diffuse part and averaging through it): the pumping layer is inside one or two cells. **pn150k 41^3 against Cloudy: 2.12 um 1.12x, 17.0 um 1.03x, 28.2 um 0.85x, 12.28 um 2.36x; the totals agree by cancellation (2.12 and 17.0 um 1.5-4.7x Cloudy's where H2 turns on, 0.3-0.8x deep), the column ortho/para is 0.04-0.06 against 0.31 because the shielded gas is 15-20 K colder (both near thermal), and N(0,4) is 2.2-2.5x at every depth (hypothesis: the damping width, as H-005; collisions ruled out). Level model 62 of 98 min, overlap 53% of the timed work. hiipdr 21/31/41^3: 1-0 S(1) 6.22/8.38/8.64e33 erg/s (+35%, +3.0%), totals converge, the transition's H2 profile does not** | Done | 2026-10-02 |
| H-008 | **The damping width alone, as a diagnostic (one line of h2LineParams, not committed): pn150k rerun with each line damped by its own A, as Cloudy does, against H-007's run with the upper level's total decay rate. The two runs are byte-identical outside the level model (MOCASSIN is reproducible at fixed np), so the comparison is exact. With Cloudy's width the 12.28 um excess goes (2.37x -> 0.62x Cloudy; N(0,4) 0.56-0.91x along the axes), but every pumped line falls 2.1-3.8x: 2.12 um 0.52x Cloudy, 17.0 um 0.31x, 28.2 um 0.23x. Lines behind < 1e14 cm^-2 of H2 are unchanged; behind > 1e16 they fall to 0.18-0.41 (sqrt(1/20) = 0.22, the damping wings). In the H-005 slab the same change takes the excited columns from 1.63x to 0.60x Cloudy's.** So H-007's agreement of three lines was two factors of 2-4 cancelling. The model keeps its width (the natural width; Cloudy itself uses the upper level's lifetime for every other species, its H2 alone the line's A). What remains with equal widths (0.23-0.62) is not isolated: the closure, the colder gas, the H2 at the front | Done | 2026-10-03 |
| H-009 | **Cloudy's closure on pn150k (diagnostic patch kept in tools/patches/, validated on H-004's 16 one-zone models: populations within 0.003-0.032 dex of Cloudy's, f 1.002-1.082). With Cloudy's width and closure together the four H-007 lines are 0.63 (2.12 um), 0.27 (28.2), 0.37 (17.0) and 0.77 (12.28) of Cloudy's; the closure raises all by ~1.2. Over Cloudy's 40 strongest H2 lines (tools/h009_lines.py) the 11 vibrational para lines are then 0.85-1.03 of Cloudy's and the 20 ortho lines 0.49-0.68: what is left in the pumped lines is the ortho/para ratio of the gas, which follows our colder shielded gas.** H-007's 1-0 S(1) agreement = width x2.1 x closure /1.2 x ortho fraction ~0.55-0.6. Our chemistry destroys H2 almost only by photodissociation (93-100% to 0.43 pc); Cloudy's, deep, 25-69%, the rest by Cl+, HCl+, O+ and cosmic rays (no chlorine in our network). The closure alone (model's width) raises the lines by the same 1.17-1.21: the two choices are independent to 1-2%. The width's factor is larger for para lines (x3.2) than ortho (x2.2), as para pumping sits deeper in the damping wings. Nothing changes in the code | Done | 2026-10-03 |
| H-010 | **Cloudy's small H2 model computes no line intensities** (H2_LinesAdd returns when the large model is off): H2g, one H2* pseudo-level, Solomon and pumping rates from fits in G0 and total N(H2) (Elwert et al. 2005), fixed H2* decay 2e-7 s^-1, fitted heating, Glover & Abel rotational cooling. Not usable: no lines, and fitted stand-ins for what MOCASSIN computes. From Cloudy's large model: the lowest 70 levels by matrix and the rest by back-substitution applies to our solve (a median pn150k H2 cell has 10 levels above 1e-8, 80 above 1e-10); its H2/H > 1e-8 limit covers only 0.8% of pn150k's cells; its overlap at line centre is too crude (1-6% vs 14-35%). The overlap (53% of the cost) is best cut by reuse across sweeps | Discussion | 2026-10-03 |
| H-011 | **The level model 2.5x faster on pn150k (3,736 -> 1,474 s; the run 98 -> 60 min) and 4x on hiipdr 21^3 (283 -> 71 s), lines within 2.5e-4 of H-007 and the rest of the outputs byte-identical.** A third of the wall time was ranks waiting: the i7-14700's 8 performance and 12 efficiency cores run 14 ranks at speeds 2x apart, which no static deal sees; the ranks now take cells from a shared MPI-3 counter (a window MPI allocates: one on the program's memory stalls on its target and was slower than the static deal). lineOverlap reorganised exactly (separate long and short lists, windows as index ranges, branch-free wing sums, thin lines in wavenumber order with pointers): 2.3-2.5x. The solution: collision rates cached by T, Gauss column by column, byte-identical, 3.2x. Shielding prepared once per cell and per line. A cell's passes no longer floored at three (1.0-1.6 instead of 3.0; lines move by at most 6.6e-5). Dropped: a grid for the far wings (4e-4 error, no gain), -O3 -march=native (not established) | Done | 2026-10-03 |
| H-012 | **Stage B, step 1: the chemistry's H2 photodissociation rate is the level model's. `iterateMC` calls `h2LevelModel(grid, 1)` every PDR iteration before the PDR step (one sweep from the last call's populations, on this iteration's field and the last chemistry), and pdrStep hands the reaction the cell's Solomon rate in place of the network's single-line rate; CALC_HEATING reads the same rate. Every cell with gas is solved; no switch; the 1D build keeps the network's rate and says so.** hiipdr 21^3, B against A: sum rule unchanged (-1.9e-7 .. +3e-8); x(H2) 1.3-2.5x higher at 7-10.5 pc (shielded gas, where the levels' rate is the lower), half at the 5.7 pc edge; the front one cell (0.97 pc) toward the star; Te unchanged to 0.5 K; Hbeta unchanged to 1e-4; vibrational lines 1.07x, rotational 1.24-1.26x (*corrected 2026-10-04, H-014: the 21^3 grid's; at 31^3, with step 2 too, 0.82-0.83x and 0.92-1.03x, the edge thinning as on pn150k*). **Convergence, 11 against 16 iterations: B's lines move 0.1-1.6%, A's 0.2-2.7%, Hbeta 2.5% in both (the ionized gas's own convergence, D-365's L-40); B/A 1.09x and 1.27-1.29x at 16.** Per call the Solomon rate moves 50-60% (median per cell) between iterations but 3.4% on a fixed field: the Monte Carlo field's noise in each line's bin, ~1.5x the band-integrated rate's; in the transition x(H2) per cell scatters ~2x more than in A, the cloud's total destruction by 1.4%. Cost +2.4 min (11 iterations). Groundwork for step 2 in h2_mod, not called: dissociation heating per level, net collisional heating within X. **pn150k (2026-10-04): the opposite sign, for the same reason - at the transition's lit edge the levels' rate is 1.3-2.5x the chemistry's, so 0.195-0.325 pc loses 59-95% of its H2 and the front moves one cell (0.015 pc) out; 1-0 S(1) 0.73x, rotational 0.80-0.95x; against Cloudy's 40 strongest lines ortho 0.86-1.05 -> 0.69-0.77, para 1.63-2.63 -> 1.47-2.40. Not converged in 9 iterations: the per-call rate change falls 0.86 -> 0.33 and is 9% on a fixed field; 1-0 S(1) still rising 15-17% a step. +8 min (1 h 08 min)** The converged comparison is H-013's | Done | 2026-10-03 |
| H-013 | **Stage B, step 2a: the H2 heating from the levels, beside 3D-PDR's, nothing handed over. h2LevelModel gives per cell the atoms' kinetic energy from dissociation and the net heating by collisions within X (Cloudy's HeatDiss, HeatDexc; the latter is also H2's line cooling, which nothing in either code has), and the kinetic energy of a molecule formed on a grain by energy conservation on Takahashi & Uehara's distribution (silicate 0.834 eV, carbonaceous 1.142; 3D-PDR 1.5; Cloudy gives the gas nothing for it). pdrStep keeps 3D-PDR's three H2 terms; h2Cells.out has both, per H, with MOCASSIN's budget (tools/h012_heat.py).** Outputs byte-identical otherwise. hiipdr 21^3: levels/3D-PDR = formation 0.55, dissociation 1.08 (0.438 eV), collisions 32x pumping but never above 0.6% of the heating; the three 0.67, i.e. 3-7% off the PDR's heating if handed over. pn150k at 14 iterations: H-012's transition settles (1-0 S(1) steps halving, ~2% left; rate change on a fixed field 1.9%), front one cell inside stage A's at 9, lines 0.90-1.06 of A's; heating ratios 0.76 / 1.07 / 5.5, the three 0.87, collisions never above 1.2%. **Step 2b: the three handed over in pdrStep, held through MOCASSIN's temperature search like the rest of pdrHeatXtra; on hiipdr every PDR shell 0.3-1.0 K (1-3%) colder, lines within 2%; on pn150k 0.1-4 K, lines within 1%.** **Stage B against stage A on pn150k, both at 14 iterations (A was not converged at 9 either: lines +6-10%): the warm lit edge thins (x(H2) 0.06-0.74 of A's at 0.195-0.325 pc), the shielded gas gains 5-8%, the front stays within a cell; 1-0 S(1) and 2-1 S(1) 0.82-0.83x, rotational 0.91-1.00x; against Cloudy's 40 strongest lines ortho 0.92-1.15 -> 0.81-0.95, para 1.75-2.81 -> 1.71-2.73 (the width, H-008)** | Done | 2026-10-04 |
| H-014 | **Artifacts: stage B on the three comparison pages.** `tools/h013_figures.py`: stage A against stage B against Cloudy in the Cloudy pages' style, six panels per fixture (transition, the photodissociation rate each chemistry used, T_gas, the H2 heating terms, the H2 line emissivities, carbon); pn150k both at 14 iterations, hiipdr 21^3 at 11. H2 Lines in MOCASSIN v4 gains a Stage B section with both fixtures; hiipdr Against Cloudy v19 and 150 kK PN Against Cloudy v17 gain a section marked as the h2-model branch, everything else on them unchanged. Read off: pn150k's edge n(H2) at A_V 0.20 is 1.6x Cloudy's in stage B against 26x in stage A, crossing unchanged (0.395/0.396 vs 0.368); hiipdr's crossing 1.505 -> 1.409 vs 1.090. **Then, at the user's question, the pages' whole-model figures too: pn150k from the stage-B run, hiipdr from a new 31^3 stage-B run (the page's resolution; stage A at 31^3 is H-007's run, which reproduces the page's numbers). At 31^3 hiipdr behaves like pn150k: the edge thins (x(H2) 0.12-0.46 of A's), the crossing moves 0.04 mag (1.447 -> 1.407), vibrational lines 0.82-0.83x, rotational 0.92-1.03x - the 21^3 ratios (1.05x, 1.23-1.27x) were the grid's.** Pages: H2 Lines v5, hiipdr v20, pn150k v18 | Done | 2026-10-04 |
| H-015 | **The pages rebuilt on stage B, every number from the pages' own tools: hiipdr Against Cloudy v21 (31^3), 150 kK PN Against Cloudy v19/v20 (14 iterations), hiipdr Against 3D-PDR v2 with the reference re-run on stage B's face field (G0 119.73, from x(H+) < 0.3; `d275_3dpdr_reference.py` now reads pdrGrid v2; new `h014_3dpdr_kpis.py` reproduces the D-275 page), H2 Lines v6 (cost past H-011, stage B's calls).** **pn150k is not converged at 9 iterations: from 9 to 14, He II 4686 +16%, [O III] 4363 +13%, the He2+ front 0.083 -> 0.087 pc (Cloudy 0.088), Hbeta -1.5%, in stage A and B alike, while the convergence percentage stays at 92%; production's 9-iteration runs are affected.** Against 3D-PDR now: crossing 1.407 vs 1.548 (1.192 vs 1.558 at D-275), PDR gas 0.25-0.34 of the slab's (0.11-0.34), deep C+ 0.2 of it (1e-7). Corrected: D-275's field slope 3.34/mag and H2O claim, v16's CO 0.09x, v18's stage B cost. Stage B's level-model time on pn150k 62.5 min per 14-iteration run against stage A's 24.4 | Done | 2026-10-04 |
| H-016 | **Stage A first, the level model only at the end? From the logs: on pn150k 41^3 stage B's calls take 62.5 min per 14-iteration run, 29 of them during the PDR's build-up (iterations 4-9), against stage A's single 24.4-min call; a cold start on a converged model needs 2-3 sweeps (the first overshoots dissociations by 38%); the coupling's tail halves per iteration (pumping +7%, +4%, +2%, +1%, +0.5% over iterations 10-14).** Estimate: switching at iteration 10 saves ~20 min (15-20%) at 41^3; fine grids need threads in the level model more than a schedule. An iteration keyword would be the run-time ownership switch CLAUDE.md warns about; if adopted, the network rate becomes only the starting guess, with stage B's own convergence test before the run may finish. Proposed test: stage A to 9, mocassinWarm with stage B 10-14, against the all-stage-B run. **Decided: not adopted - the user keeps the full level solution every iteration, as the more self-consistent; the test is not run** | Done | 2026-10-04 |
| H-017 | **What is pending, at the user's question: the merge of stage B (D-388: after every benchmark; not yet the 1D flavour, the warm start, the fine grids), iteration counts and a convergence test that sees helium and slow drifts (L-40, H-015; *corrected: x(H2) is tested, at 10% per iteration*), and the physics divergences O-02, L-43, L-33, L-37, pn150k's neon and low ions, deep O+/He+ against 3D-PDR.** New: `h2Pop.bin` is written and never read, so a warm start restarts the level model cold | Discussion | 2026-10-04 |
| H-018 | **Production's D-391 merged in (e60a836, no conflicts): the per-cell x(H2) test had passed every cell since D-216 and now runs after the chemistry; a model-integrated test (emission measures, H0/H2/CO contents, weighted temperatures; convTotals, default 2% over 3 iterations) gates the stop and every run reports whether it converged.** By it, the pages' runs were not converged: pn150k at 14 (He2+ 5.8% over the window, lines up to 5% from iteration 20), hiipdr 31^3 at 11 (O+ 5.9%, lines up to 8%); 2% is reached at 17 and 15. Merged branch: four flavours and h2Test/h2Slab rc 0; a stage B run reports the new test and exits cleanly | Done | 2026-10-04 |
| H-019 | **The integrated test decides the stop (production D-392 merged, 2abfebe; default 2%, the strict end of the user's 2-5%), and the pages' runs are re-made at convergence: stage B for hiipdr 31^3 and pn150k 41^3 stopped by the test, stage A at the same counts, then the 3D-PDR reference and the four pages.** hiipdr stops at 15, pn150k at 18; all four pages republished | Done | 2026-10-05 |
| H-020 | **The warm start resumes the level populations: h2Pop.bin was written and read by nothing, so a resumed run's first call started from Boltzmann; it is now read back when it describes this grid and level set (checked), else Boltzmann as before, said.** Resumed, the first call is within 0.6% of the checkpointed run's last (Solomon dissociations); withheld, +93%. With production's D-393 (the PDR continues instead of being re-seeded) merged in | Done | 2026-10-04 |
| H-021 | **The user: "lets work on the gaps in H2 formation and destruction" (H-017 items 4-5). L-33 is withdrawn (production D-394, merged): Cloudy forms 94-95% of its grain H2 as H2*, a channel the comparison never read; with it, our grain coefficient is 0.86-1.00 of Cloudy's (pn150k) and 0.50-0.91 (hiipdr, silicate surface energies). L-43 stands: transition-zone H2 24-665x Cloudy's at A_V 0.05-0.13 on pn150k, where Cloudy's H2* is 0.5-1.3% of its H2 and its H- outnumbers its H2 10^2-10^4 times. The plan: the level model takes the level-resolved channels (H2+ + H and H- + H into levels, dissociative attachment and the H2+ charge transfer back out by detailed balance, H- in local balance), measured first** | In progress | 2026-10-05 |
| H-022 | **Diagnostic: hiipdr stage B with Cloudy's Cazaux & Tielens surface energies (tools/patches/h022_ct02_cloudy_set.patch, not adopted), seeded against runs/h019-B-hii31 at 15 iterations. The crossing moves 1.400 -> 1.363 (Cloudy 1.090): the parameter set is 0.04 of the 0.31 mag, the rest is not formation. Lit-edge H2 x2.9-4.5 (still 63x short of Cloudy's at A_V 1.0), T +0.5-1.3 K, H2 lines +14-33%, everything else <1%** | Done | 2026-10-05 |
| H-023 | **D-395's seeded pairs on this branch (reaction 332, e- + H2+ -> e- + H + H+, merged from production), at the converged counts.** hiipdr (`runs/h023-eh2p-hii31`, 15 iterations, 40:55): the zone's H2+ falls 2-2.8x and its H2 halves where x(H+) = 0.5-0.99, still 14-62x Cloudy's. pn150k (`runs/h023-eh2p-pn41`, 18, 2:29:55): H2+ falls 2.6-7x, to 3-4x Cloudy's (was 9-22x); H2 falls 1.6-4.1x, still 30-230x. Fronts, crossings, Hbeta and every PDR shell unchanged; the H2 lines within 0.2%. What is left of the zone's H2 is the level-resolved part of H-021's plan | Done | 2026-10-05 |
| H-024 | **H-022's 'next': hiipdr's lit edge cell by cell. The 4000x column lag was a definition - h2Cells' N(H2) is the column to a cell's near face, and at A_V 0.50 the cells are the front cells themselves; at the cell centre it is 2-3x Cloudy's - and what was left was mostly the reference.** Like for like the lit-edge H2 at A_V 0.55-0.60 is 1.95-2.4x low, which formation (0.49-0.55, the silicate surface energies) and destruction (0.97-1.28) reproduce. The rest of hiipdr's gap was in Cloudy: no microturbulence, and the small H2 model's Elwert et al. (2005) shielding, 1.4-3.3x stronger than its own large model at N = 1e15-1e17 (production D-396, merged). Cloudy's crossing moves 1.090 -> 1.280 against our 1.400; n(H2) like for like is 1.0x Cloudy's at A_V 0.70 and 0.54x at 1.0 (H-022: 7x and 280x short). Our FUV field falls faster with A_V than Cloudy's, so it is not the field. hiipdr's H2 lines against Cloudy's large model, measured for the first time: ortho 0.82-0.84, para 1.13-1.19 (corrected the same day: 0.37 and 0.50 were against an emergent line list, D-396) | Done | 2026-10-05 |
| H-025 | **H-024's 'found, not fixed' was not an on-axis curiosity: every shielding column was sampled once per step of a cell width, and the path between the target cell's face and the end of the first step was never counted. Against the exact path on the same ray, the star-ward N(H2) was a median 0.46-0.75 of the true one through hiipdr's transition and 0.64-0.82 through pn150k's (production D-397, merged: `rayCells`).** The level model's `starColumns` and site columns take the same routine. Checked: the new columns equal an independent exact integral in all 15,191 cells (1.000); A_V equals 0.159737 mag/pc times the exact path in every cell to 3e-8, where the sampled A_V was off by -0.058 to +0.057 mag (median -0.028) at the inner cavity's edge; 36 mirrored rays agree with a brute-force walk to 3e14 cm. Also (production D-398): a scattering site's first leg runs to the site, not to the near face of its cell. **Measured (seeded pairs): hiipdr's crossing 10.028 -> 9.847 (D-397) -> 9.781 pc (D-398), A_V 1.396 against Cloudy's 1.280; pn150k's 0.3706 -> 0.3637 pc, A_V 0.393 against 0.368. Every H2 line falls, 6-8% on hiipdr and 3-4% on pn150k; the ortho/para split against Cloudy does not move (hiipdr ortho 0.75-0.78, para 1.05-1.10; pn150k 0.91-1.11, 1.88-2.62).** The site walk costs 1.4-1.6x, 4-5% of the level model | Done | 2026-10-09 |
| H-026 | **The damping width in stage B, where the levels' rate is the chemistry's (H-008's one line, now `tools/patches/h008_cloudy_width.patch`; a diagnostic, not adopted). hiipdr, seeded pair at 15 iterations: with each line damped by its own A, as Cloudy's H2, the H/H2 crossing moves from A_V 1.396 to 1.188 (9.78 to 8.52 pc, two cells), past Cloudy's 1.280 (8.95 pc). The remaining 0.12 mag was therefore not 'the width and the surface energies': it is +0.21 from the width and -0.09 from everything else.** The split by spin goes with it: ortho 0.46-0.57 and para 0.50-0.54 of Cloudy's, where they were 0.75-0.78 and 1.05-1.10; with equal widths every H2 line is about half Cloudy's, as on pn150k in stage A (H-008). Fronts, Hbeta and the C+/C crossing do not move; the transition gas is 1-4 K warmer (to within 2.3 K of Cloudy's at 7.8-9.7 pc) on 13% less heating, [C II] 158 um -2.2%. **pn150k, seeded pair at 18 iterations (2026-10-10): the crossing moves from A_V 0.393 to 0.294 (0.364 to 0.275 pc, six cells), past Cloudy's 0.368: +0.099 from the width against a published gap of 0.026.** Its ortho lines come to 0.45-0.69 and its para lines to 0.70-0.93 of Cloudy's (0.91-1.11 and 1.88-2.62); a factor 1.3-1.6 between the spins stays, the colder shielded gas (H-009). The PDR is 1.5-3.2 K warmer and still 8-12 K below Cloudy's; CO 2-1 +42%. **Cloudy's saved rates show its chlorine (Cl+ + H2, HCl+ + H2) is 25-50% of its H2 sink from A_V 0.26 on; Cloudy rerun without chlorine (`runs/h026-cloudy-pn-noCl`) crosses at 0.326. If the pieces add, pn150k's +0.026 = +0.099 (width) - 0.042 (chlorine, which the REDUCED network lacks) - 0.031 (the rest); hiipdr, with no chlorine in either model, +0.116 = +0.208 - 0.092.** The model keeps its width; whether to add chlorine to the network is open | Done | 2026-10-10 |
| H-027 | **Production's D-402 (one x(X+): the same neutral/first-ion balance in both solvers) merged; what it does to this branch's H2 results.** Seeded pairs with H-026's published runs, level model in the loop (stage B). The H/H2 crossing does not move: hiipdr A_V 1.3961 -> 1.3962, pn150k 0.3931 -> 0.3927. hiipdr lines / Hbeta: 1-0 S(1) 7.032e-4 -> 6.988e-4 (-0.6%), 2-1 S(1) -0.6%, 0-0 S(0), S(1), S(2) -1.8, -0.8, +0.2%. pn150k: 1-0 S(1) 9.449e-4 -> 9.383e-4 (-0.7%), 2-1 S(1) -0.7%, 0-0 S(2) -0.5%, 0-0 S(1) -2.4%, S(0) -4.0% - the transition zone 3-6% colder, which traces to one charge-transfer coefficient (He+ + H; D-402, L-48). Ionized-zone H2 unchanged on hiipdr, +7-8% on pn150k (17-19 times Cloudy's; not attributed). No change to the level model; its cost per call is the day's (x1.20-1.28 on untouched code). hiipdr's outer shell now reaches the 10 K floor and is left out of the atomic and CO lines (not of `lineFluxH2.out`'s H2 lines, which move 0.1% between the two floors) | Done | 2026-10-10 |
| H-028 | **Production's D-403 merged (charge transfer with H by the gas at hand in both solvers; hydrogen's side of He+ + H in `ionBalance`; the temperature floor's default at 2.725 K); what it does to this branch's H2 results: nothing beyond 0.3%.** Seeded against H-027's runs. Crossings: pn150k A_V 0.3927 -> 0.3927, hiipdr 1.3962 -> 1.3959. pn150k lines against H-027's: 1-0 S(1) +0.3%, 0-0 S(0), S(1), S(2) +0.1, -0.1, +0.1%; hiipdr's within 0.1%. So pn150k's 0-0 S(0) and S(1) stay 3.9 and 2.5% below their values from before the shared ionization balance, with the Kingdon & Ferland fit back above 6,000 K: H-027's reading, that this loss was the size of helium's coefficient at the front, is refuted - it is the transfer below 6,000 K, where MOCASSIN had effectively none before, cooling the gas behind the front (4,805 -> 4,642 -> 4,614 K, 519 -> 485 -> 488 K). hiipdr run with no floor keyword gives what `teFloor 2.725` gave. One merge conflict (`pdr_mod.f90`, before the solve; both sides kept: the level model's H2 rate and D-403's charge-transfer rows). Page: H2 Lines in MOCASSIN, version 11 | Done | 2026-10-11 |
| H-029 | **Production's D-404 merged (the ionization balance solved a second time after the chemistry, counted at every iteration and kept at the last); what it does to this branch's H2 results: nothing beyond 0.1%.** The kept solve runs before the level model's final call, so `lineFluxH2.out` is computed on the ions that are written. Seeded against H-028's runs, which the new runs follow to the last iteration (the second solve is discarded until then). Crossings: pn150k A_V 0.3927 -> 0.3927, hiipdr 1.3959 -> 1.3959 (neither by 0.0001). pn150k lines against H-028's: 1-0 S(1) +0.02%, 0-0 S(0), S(1), S(2) +0.10, +0.07, +0.01%; hiipdr's within 0.04%; the largest change among all the lines of `lineFluxH2.out` is 0.10% (pn150k) and 0.04% (hiipdr), both 0-0 S(0). The medians by spin and the ionized-zone H2 (34-210 times Cloudy's) are unchanged. Production's result, for the record here: the delay of one iteration between the two solvers was the cause of their disagreement (neutral cells more than 10% apart, first -> second solve: pn150k H 15.5 -> 0.0%, O 28.8 -> 0.0%; hiipdr H 28.4 -> 0.0%, O 21.1 -> 9.7%), and the written hydrogen budget closes before its rescale (off by 1% in 57.6% and 19.9% of cells -> none). Two merge conflicts (`iteration_mod.f90`, `pdr_mod.f90`), both sides kept. Page: H2 Lines in MOCASSIN, version 12 | Done | 2026-10-13 |
| H-030 | **Production's D-405 on this branch's executable: the damping across iterations no longer holds back a cycle, the H2 does not move without it, and the two derailed iterations at the start of the chemistry are the damping together with H-013's heating term.** Seeded pairs, `iterDamp 0` against 0.25, the level model in the loop: no cell flips on either nebula; crossings pn150k A_V 0.3927 -> 0.3930, hiipdr 1.3959 -> 1.3951; none of pn150k's 2,644 H2 lines by 1% (largest +0.77%), hiipdr's of the tables +1.1 to +1.6% over an Hbeta 0.55% lower. Temperature balance not reached at iterations 5, 6: 72, 25% (pn150k) and 89, 79% (hiipdr) of cells with the damping, none without; production's damped arm, with no level model, has none either. With every iteration's cells kept: about 35 deep hiipdr cells lose more than half their H2 for one iteration, each on a single ionizing packet (L-51), and cells the symmetry makes equal differ in H2 by up to 11% along z before the transition (L-53). No source changed; the default is unchanged, the user's decision | Done | 2026-10-13 |
| H-031 | **Production's D-406 on this branch: the damping across iterations is off by default (`iterDamp` 0, the user's decision), and H2den has one rounding for every writer.** The four flavours, `h2Test` and `h2Slab` build; the round trips of both of H-030's undamped runs are byte for byte; a fresh hiipdr run with the new default is `runs/d405-hii31-d0` byte for byte in all 26 output files, the level model's included. The pages' models are H-030's undamped runs: crossings pn150k 0.3930, hiipdr 1.3951; against Cloudy ortho/para pn150k 0.91-1.11 / 1.89-2.62, hiipdr 0.76-0.78 / 1.06-1.12, 1-0 S(1) 1.11 and 0.77. H-030's two derailed iterations do not occur by default. H2 Lines in MOCASSIN v14 | Done | 2026-10-14 |
| H-032 | **Production's D-408 on this branch's executable: the level model's H2 lines are converged in the packet count at the default.** The series ran on `mocassin.h031` (hiipdr 31^3 at 6e6-3.84e8 packets, pn150k 41^3 at 6e6 and 2.4e7). hiipdr's 1-0 S(1) 0.769/0.772/0.774/0.775 of Cloudy's, +0.8% from 6e6 to 3.84e8, and of its 2,693 lines none moves by 1% from 16x to 64x; pn150k's named six within 0.82% at 4x. What packets do not change is L-53: H2 +10% on the cells nearest z = 0 in the transition at every count, the largest systematic in an H2 map's transition zone. The level model costs 175-219 s on hiipdr at every count | Done | 2026-10-14 |
| H-033 | **Production's D-410 on this branch's executable: the z pattern is the twelve ray directions' frame, and 48 directions remove it; the H2 lines never carried it.** Diagnostic builds of this tree (tools/patches/d410_*.patch, not applied to the code). Rotated to ring axis x, hiipdr's n(H2) excess moves to the x = 0 cells; with HEALPix nside = 2 it is gone. The level model's lines move by -0.31 to -0.55% with 48 directions, and their emissivity per cell shows no orientation beyond the seed's noise (2.5%) where n(H2) carries +11%. The level model's finished call takes 1.18 times as long, the run 1.48 times. The user kept the twelve (2026-10-15) | Done | 2026-10-14 |
| H-034 | **Emission-line maps of H2 and CO (the user: "I want to work on generating the emission line maps for H2 and CO lines so I can start doing some scientific tests").** A tool, tools/h034_maps.py, from what every finished run already writes: the level model's populations (h2Pop.bin, h2Cells.out) and the chemistry's escaping coolant emission (pdrLineEm.out). Per line, each cell's emissivity, the octant unfolded, and surface-brightness maps along x, y and z in FITS, each checked against the line's total. Result (11:15): seven runs mapped; every CO map returns lineFluxMol.out within 3e-6 and every H2 map lineFluxH2.out less the flagged cells (lgBlack: MOCASSIN and lineFluxMol.out leave them out, lineFluxH2.out does not; up to 2.9e-4). No orientation in any map (H2 0.993-1.016 at 1x, 0.996-1.000 at 64x). Not noise: at hiipdr's unresolved front cells at one radius differ by orientation (1-0 S(1) axis columns -11% at 3.2 pc; production's D-412), and hiipdr's outer CO scatters per cell by 0.45-0.60 in ln x(CO) at 16x and 64x. Rings: 1-0 S(1) 4.9 pc projected (predicted ~6), CO at the edge in both models, whose CO is under 0.1% of the carbon there | Done | 2026-10-15 |
| H-035 | **A user manual for a complete PDR + H2 run, from the test_Problem benchmark (the user: "write a small manual to help another user run a complete PDR model including H2 based on the test_problem benchmark setup. Save it in a markdown file").** doc/manual-pdr-h2.md: build and install, the input (test_Problem plus the PDR keywords, autoPackets removed), memory, running, what the run writes, the checks, the maps. Its recipe is test-run as written (runs/h035-testproblem). Result: tested as written (runs/h035-testproblem-c): the integrated test passed at 17 iterations, 34 min at 14 ranks; a molecular shell (2,259 cells x(H2) > 0.1, all carbon in CO); hydrogen budget 3.9e-9 over all species; 1-0 S(1) 8.1e-5 Hbeta. Found on the way: production's D-413 (five-column Q files); test_Problem's PAHs are refused and its silicates alone form no H2 (Tdust(0,0) ~1e-6 K from empty size bins, run b), so the manual uses the pn150k fixture's grains; the map tool read lineFluxMol.out's last component block (fixed) | Done | 2026-10-15 |
| H-036 | **test_Problem's own astrosilicate + PAH dust in a PDR + H2 run, with production's D-414 (the mean dust temperature over the bins that hold grains) and D-415 (Im(m) for the PAH Q file, from graphite as WD01 take it) - the user's decisions after H-035.** Two runs: the original mixture, and run b's silicates alone as the test of D-414 by itself. Result: the original mixture runs (PAH read with Im(m), carbonaceous yield, the integrated test at 17, budget 5.5e-9), and every cell forms H2 on grains (T_dust 97-423 K, was 1e-6 K). But the shell stays atomic, x(H2) <= 4e-7: the grains carry 3.4e-23 cm^2 per H, a fiftieth of interstellar, so R_form = 1.6e-19 against a photodissociation rate of 3.5e-7/s. pn150k's grains (H-035 c) give 1.4e-17 and x(H2) = 0.5. Found: a PREFIX over ~90 characters truncates the atomic-data paths silently (128-character variable) | Done | 2026-10-16 |
| H-037 | **Line maps of test_Problem, and a dust temperature per material registered (the user: "log the Dust temperature per material idea for future implementation. Create an artifact for the test_problem run showing the H2 and CO images and profiles like the one created for the other models").** The idea is production's D-417, merged (15c5e69): three designs, the call sites, the test, and the formula's estimate (R_form x1.35-1.73 in the original mixture's dense gas, still atomic). Maps of the three test_Problem runs (silicate + PAH, silicate alone, pn150k's graphite) return their tables within 1.2e-5. test_Problem is a dense ring (8e4, R 0.032-0.123 pc) in a slab (1e4, |z| <= 0.071 pc), so the page (Test Problem Line Maps, https://claude.ai/artifact/YUcrUd15ZjRaDzXyStZmho) adds face-on and edge-on views, centre cuts, the gas structure and a dust comparison, and replaces the sphere's tests with two exact x <-> y tests. Noise per pixel pair: 1.5-15% in the original-dust runs, 14-75% in the molecular run at the same 1e7 packets. Found: the face-on maps of both original-dust runs are 3.0-5.5% fainter on the y side in the rotational lines (0-0 S(1) 0.945 and 0.948, 95% 0.934-0.958 and 0.938-0.958) while the input is exactly symmetric; cause not tested. H-036's Results and Status, filed above its heading, moved under it | Done | 2026-10-16 |
| H-038 | **The branch installed for the user's runs (the user: "I will need to run some models using this latest version. Install it so I can use it").** h2-model's 78a74bd (production up to D-417), the 3D flavour, into ~/.local/mocassin_h2 as the manual installs it, after make clean: the worktree's binaries had runs/h036-prefix compiled in, and make does not rebuild for a new PREFIX. Four flavours, h2Test and h2Slab rc 0; the replaced files (the 2026-10-05 programs, the PAH file without Im(m), three Cloudy inputs) kept in runs/_h2prefix_backup_2026-10-17. Result: the installed binary reruns h036b-tp-orig (7 ranks, seed 1001, every data file from the prefix) byte for byte, 24 of 25 outputs, and summary.out but for its clock times, as predicted. Production's ~/.local install (2026-10-05) not touched | Done | 2026-10-17 |
| H-039 | **The test_Problem page gains gas slices and Hbeta contours (the user: "include slice plots showing the input Hdensity, the Te and Ne so we can evaluate those results as well. Include an option to overlay Hbeta line emission contours on the molecular image plot").** Hbeta per cell is the code's own, from mocassinPlot (HIRecLines(4,2) n_H dV, as output_mod sums it), projected like the H2 and CO lines with the flagged cells left out: 8 x the cells' sum returns lineFlux.out's Hbeta to 1.0000009-1.0000013, as predicted. The page (version 3) adds contours at 0.5-1e-3 of the Hbeta peak on the maps, and slices of the input n_H and the runs' T_e and n_e in any plane, with a cut under each slice and a region table. Found: the flagged cells are exactly the cells at the 30,000 K cap, all in the cavity; n_e/n_H = 3.75e-4 in the original-dust ring and slab is C + Mg + Si + S once ionized; the x <-> y T_e scatter of swapped cells (H-037's 41%) is 0.9% in the slab and 2.6-3.0% in the ring, and 54% in the 1e3 gas, from about 70 pairs, 14-17 of them on opposite sides of 1,000 K (not tested) | Done | 2026-10-17 |
| H-040 | **Production's D-418 merged and installed (the user: "Proceed with the suggested strategy").** D-418 (188ba92): equilibrium gave the lower INDEX of each level pair the Boltzmann factor, and niII.dat lists 4F9/2 (8393.9 cm-1) before 2D3/2 (1506.9), so below 13.96 K the Ni II rates overflowed and NaN spread from the cooling to T_e, the grains and the chemistry - the crash of the NGC 7009 K1a filtered-star run (iteration 10, SIGSEGV). Merged at bb4f9aa; four flavours, h2Test and h2Slab rc 0; make clean, then the 3D flavour installed into ~/.local/mocassin_h2 (pdr-coupling-v1.1-243-gbb4f9aa), the replaced bin/ kept in runs/_h2prefix_backup_2026-10-17_d418. The installed binary runs the K1a starvation test that crashed (7 ranks) to its end: 0 NaN, 0 "Singular matrix" (was 318,500), 0 CVODE failures (was 15,825). Both K1a models rerun with it, filtered first | Done | 2026-10-17 |
| H-041 | **Production's D-419 merged (fa876a9): code changes are planned at extra-high effort and implemented by the `code-executor` subagent at high effort (the user's rule).** The agent definition (`.claude/agents/code-executor.md`) and CLAUDE.md's section "Code changes are planned, then executed" arrive here by the merge, with no conflict; the branch note at the top of this CLAUDE.md is kept. On this branch the executor builds with `PREFIX=$HOME/.local/mocassin_h2` and also builds h2Test and h2Slab, and logs here (H-numbers). No code changed | Done | 2026-10-19 |
| H-042 | **Production's D-420 and D-421 merged, built and tested here (the user: "H2 probably isn't a collider in gas-grain heat exchange ... make a plan for this fix and execute it"; scope "Both, tested apart").** Merges 1b5df3e (D-420: H2 a collider in the gas-grain exchange), 01b782d (D-421: the term's 4 pi), 7f8a263 and 1ccd351 (their DEVLOG results). The four flavours, h2Test and h2Slab, rc 0 at both steps (01b782d's mocassin md5 81cfe877). Nothing installed: ~/.local/mocassin_h2 is still bb4f9aa. Runs in runs/d420-* and runs/d421-*, the K1a inputs copied out of the read-only folder. Results in production's DEVLOG: cold-cell coupling 1.08-1.20 of BFM's rate; the K1a cold cores warm but stay well below the dust; the ionized gas 2.3-3.4% cooler in every dusty model | Done | 2026-10-19 |
| H-043 | **Molecular cells whose held PDR heating swings between iterations (found in H-042's runs).** In 18-23 K1a cells and 95-119 hiipdr cells per run (x(H2) > 0.1), the PDR heating the last temperature search held is over 3x what the written model rebuilds for heat(5..10): cosmic rays, turbulence, the chemistry's 13 tagged reactions, and the levels' three terms. Bulk median 0.97-1.00; cold cells close to 2%. Already in the K1a baselines, before D-420. It carried D-421's H2 line misses: dust10 (51,1,1) at 955 K holds 1.51e-22 per H against a rebuilt -1.73e-22. The held value is the previous iteration's (updateCell runs before pdrStep, and D-404's ion pass has no thermal balance), so the excess is at least partly a swing between iterations, not shown to be a missing term. Code read, and ruled out: damping, skipped cells, the local zeta, double-summed level results, an inconsistent level solve. Not resolved; the decisive record (heat(1:12) per pdrStep per cell) is a code change awaiting a plan and the user's word | Open | 2026-10-19 |
| H-044 | **The D-420/D-421 binary installed into ~/.local/mocassin_h2 (the user: "install the new binary").** The four flavours, h2Test and h2Slab rebuilt at 338c272 with the h2 prefix: rc 0 (18:55-18:57). The replaced bin/ (bb4f9aa's, H-040; mocassin md5 8bbe67d7) is kept in runs/_h2prefix_backup_2026-10-19_d421/. make clean, then the 3D flavour installed: rc 0, binaries 18:57:59, pdr-coupling-v1.1-260-g338c272 (mocassin md5 5179c87e), data path in the prefix. The source is 01b782d's (no diff in source/, Makefile, tools/), and the installed mocassin differs from the binary D-421's runs used (81cfe877) in 29 bytes: 9 in the version string and the 20-byte build-id hash, nothing else. Every K1a run from here on has both fixes; the K1a pages and runs before it have neither. Production's ~/.local (3fb58aa-dirty, 2026-10-05) is not touched | Done | 2026-10-19 |
| H-045 | **Pushing h2-model to GitHub (the user: "should I push ~/software/mocassin_h2 ?").** The branch is in the same repository, so it would go to hektor-monteiro/mocassin-pdr (public) as its own branch; main stays production's. It has no upstream, so with push.default upstream a plain `git push` fails: `git push -u origin h2-model` creates the branch and sets it. It adds 141 commits over production (H-001 on 2026-09-28 to the D-423 merge): 72 files, 27 of them dataPDR/h2, Cloudy c25.00's data copied unmodified with its zlib notice and sources in dataPDR/h2/README.md; largest blob 1.5 MB; no secrets found; runs/ ignored. Those commits exist on this disk only. Advice: push it after main, as a backup; it is work in progress (H-043 open). Nothing pushed **The user pushed h2-model (3395717) on 2026-10-21; production's release pdr-coupling-v1.2 (D-425) merged here as 1ed9714** | Done 2026-10-21 | 2026-10-20 |
| H-046 | **This branch merged into production and released as `pdr-coupling-v2.0` (production DEVLOG D-429, D-430); H2 development continues here.** Merge c1ea374 on production, no conflict; four flavours, h2Test and h2Slab rc 0. Release check with the production build: hiipdr 31^3 reproduces this branch's d421-hii31 in every output file but summary.out's clock times; pn150k 41^3 against d405-pn41-d0 (D-418, D-420, D-421 measured there for the first time with the levels in the loop) healthy, ionized T_e x0.996, H2 lines within 0.22%, the cold cell to the dust temperature. The release commit 53c17eb came back here as a fast-forward; CLAUDE.md now carries one note true in both checkouts. Open items carried into the release: H-002, H-021/L-43, H-037, H-043 | Done | 2026-10-21 |
| H-047 | **Production's release `pdr-coupling-v2.0.1` merged into this branch, with the D-438 fix (the user: "Apply the fix also to h2-model branch").** Merge 24e8e6c of production 7fdaa9e (D-432..D-439: documentation, licensing notices, the guards that let PDR builds run models without `pdr`), no conflict; this branch now differs from production only in DEVLOG-H2.md. Four flavours, h2Test and h2Slab build rc 0 (PREFIX ~/.local/mocassin_h2, not installed); HII40 on this branch's 3D build converges at 18 iterations, byte-identical to production's plain build | Done | 2026-10-24 |
| H-048 | **Production's documentation increment 3 (D-440) merged into this branch (the user: "Merge what has been done in h2-model branch").** Merge d26e8f3 of production de586ae (D-440: tutorials/dust-gas-pdr, examples/tutorial, mocread multiChemistry support, h034_maps.py's data-directory fallback), no conflict; no change in source/, Makefile, data/ or dataPDR/, so nothing rebuilt; this branch again differs from production only in DEVLOG-H2.md. ~/.local/mocassin_h2 not reinstalled: its share/doc examples lack examples/tutorial until the next install | Done | 2026-10-24 |
| H-049 | **Production's D-441 (dust-only models run; writeSED counts the light escaping from an inactive source cell) and D-442 (the 1D dust benchmark page) merged into this branch (the user: "Merge what has been done in h2-model branch then Proceed to increment 4").** Merge ebeeb9b of production 4135ebb, no conflict; the branch again differs from production only in DEVLOG-H2.md. Four flavours, h2Test and h2Slab build rc 0 (PREFIX ~/.local/mocassin_h2, not installed); p0tau10 (fixture + randomSeed 1001) on this branch's 3D build is byte-identical to production's D-441 T3 run in every output but summary.out's clock lines. ~/.local/mocassin_h2 still holds 92a17d3's binaries, without D-441 | Done | 2026-10-24 |
| H-050 | **Production's release `pdr-coupling-v2.0.2` (D-443) and documentation increment 5 (D-444) merged in.** Merge 5a76742 of production 53eab97, no conflict; no change in source/, Makefile, data/ or dataPDR/ since H-049, so nothing rebuilt; the branch again differs from production only in DEVLOG-H2.md. D-444 records 26 defects of the MOCASSIN core as L-64..L-89 (none fixed); they apply to this branch equally. The v2.0.2 tag is on production's a048fc7, an ancestor of this merge | Done | 2026-10-25 |
| H-051 | **Production's D-445 to D-463 merged in (the user, D-463: "merge these changes to the other branches in the repository").** Merge 2d6f697 of production 46f697d, no conflict; the branch again differs from production only in DEVLOG-H2.md. It brings in four source changes, each a change to what a run computes: D-447 (H I collisional excitation emitted), D-450 (re-emission diagnostic, a Q file's largest radius, hydrogen's charge transfer from higher stages), D-454 (SED.out continuum only, SEDlines.out) and D-462 (stochastic heating, qheat_mod). It also brings D-458 (Cloudy comparisons as a static sphere) and L-98 (D-463). The four flavours and h2Test, h2Slab and qhTest build with rc 0 (runs/h051/build.log). Nothing rerun or installed; ~/.local/mocassin_h2 is still 92a17d3's | Done | 2026-11-07 |
| H-052 | **Production's D-463 close and D-464 merged in (the user, asked whether to bring docs and h2-model up to date: "yes").** Merge ace30ad of production 174c628, no conflict; the branch again differs from production only in DEVLOG-H2.md. Documentation only: L-99 records that the resonance lines (Lya among them) are not transferred, only destroyed at the emitting cell's escape probability, and D-464 recounts the original `resLinesTransfer` treatment. No source change, nothing rebuilt | Done | 2026-11-07 |
| H-053 | **Production's D-465 to D-470 merged in (the user, after GitHub's main was updated: "update docs and h2-model").** Merge 374f6f3 of production 48bfdd5, no conflict; the branch again differs from production only in DEVLOG-H2.md. Documentation only, nothing rebuilt: source/, the Makefile, data/, dataPDR/ and tools/ are unchanged from 174c628 (D-466's fieldAverage was removed by D-467, which restored the source). It brings D-465 (the High limitations ranked), D-466/D-467 (fieldAverage built, tested and removed, tag d466-fieldaverage-reverted), D-468/D-469 (L-55 on hiipdr is L-26's field noise; pathStretch does not replace the packets) and D-470 (origin pushes over SSH; CLAUDE.md's "Pushing"). h2-model pushed to GitHub on the user's go-ahead, with docs (fast-forwarded to 48bfdd5) | Done | 2026-11-19 |
| H-054 | **Production's D-471 to D-494 merged in (the user: "lets merge these changes into The h2 worktree").** Merge 63688d2 of production d7f73cd, no conflict; the branch again differs from production only in DEVLOG-H2.md. It brings in three source changes, each a change to what a run computes: D-489 (C+ + OH from Dagdigian 2019, rates_reduced.d), D-492 (five reactions of H2 by level from the level model's populations, dataPDR/rates_h2_levels.d, 3D build) and D-494 (the CO shielding of Visser et al. 2009, dataPDR/co_shield_visser2009.d, both builds). The four flavours and h2Test, h2Slab and qhTest build with rc 0 (runs/h054/build.log). Nothing rerun or installed: ~/.local/mocassin_h2 is still 2026-10-24's and its dataPDR has neither new file, which the new code needs (a missing file stops the run) | Done | 2026-11-26 |
| H-055 | **Production's D-495 to D-497 merged in (the user: "merge recomb-chianti into production and The h2 worktree, update best model pages and documentation").** Merge 3f47264 of production c6e4818 (which merged recomb-chianti ecd81b8), with no conflict; the branch again differs from production only in DEVLOG-H2.md. One source change alters what a run computes. D-497: every stage's total recombination coefficient comes from CHIANTI 10.1's fits (Badnell RR and DR for most ions), through recomb_mod (readRecombData, recombAlpha) and data/recombination_chianti10.1.dat. radRecFit, dielectronic, the oxygen DR fallback (L-66, closed) and frontLines' V&F copy are gone. Through the chemistry's linked recombination (D-358), C+ + e- is Badnell's low-T DR: neutral C rises x2.5 behind the fronts. The level model's inputs (C and C+ colliders, e-) move with it. Production's A/B: hiipdr [S IV] 3.18 -> 1.11 of Cloudy; pn150k [C I] 609/370 0.46 -> 1.17; H2 lines -1.6 to +1.0%. Build check: four flavours, PREFIX=~/.local/mocassin_h2, then h2Test, h2Slab and qhTest, all rc 0 (runs/h055). The data file is installed into this prefix (md5 580275ea). pytest 109, sphinx rc 0, fortref only unpushed | Done | 2026-11-28 |
| H-056 | **Production's D-497 documentation and Part 4 record merged in (the user: "merge production into h2-model again so it gets the docs and the DEVLOG").** Merge 50d4673 of production 2b38d29, with no conflict; the branch again differs from production only in DEVLOG-H2.md. The four commits (9a889a9, 12a8b71, f22bfe0, 2b38d29) change no source, Makefile, data, dataPDR or tools file, so nothing a run computes moves and no rebuild is needed. They bring the docs benchmarks on hii-41e, pn-61e and the Lexington D-497 runs, two number corrections, and DEVLOG D-497's Part 4. Docs: pytest 109 passed, sphinx rc 0, fortref check only fortref.unpushed. Nothing pushed. | Done | 2026-11-28 |
| H-057 | **The ionized-zone H2 excess on the D-497 runs, and the way back into H-021's plan (the user: "lets go back to work on H2 excess in the ionized zone").** Measured on production's best runs hii-41e and pn-61e (h2-model's code is production's since H-055), with copies of D-495's scripts (runs/h057/ana). Radial medians, MOCASSIN over Cloudy: H2/nH 3.5-16x in hiipdr's ionized gas and 50x in its last bin before the front (D-495: 3.5-16x, 54x); 12-30x in pn150k's, 72x in its innermost bin and 137-147x at the front (D-495: 14-30x, 76x, 153-161x). D-497's recombination data moved it by at most 15%. Budgets at the same sampled cells: Cloudy destroys H2 12-49x (hii) and 20-62x (pn) faster per molecule, 95-99% of it by e- + H2* -> H + H-. MOCASSIN forms 0.20-0.34x and 0.37-0.42x of Cloudy's H2. The formation ratio times the destruction ratio reproduces the H2 ratio within 4%. D-495's attribution stands. In pn150k's transition zone (x(H+) 0.034) Cloudy makes 93% of its H2 by H + H- -> H2* + e-, and MOCASSIN makes 81% of its own by H + H2+ into ground H2; neither route exists in the other code. So H-021 steps 1-3 (H- in local balance, formation into levels, attachment out of them by detailed balance) are needed together. **Plan approved (stage A, measure only; the user chose stage A first, current literature, reruns of hii-41e and pn-61e).** New module hminus_mod, called by the level model's solveCell in the calls on the finished model only. It computes H- in local balance on the cell's own field, e- + H2(v,J) <-> H + H- level by level and a trial population solve, and writes output/h2Hminus.out. Nothing feeds back, so every other output must stay byte-identical. Data: photodetachment from Doughty, Fraser & McEachran 1966, Cloudy's table (McLaughlin et al. 2017 could not be obtained), and radiative attachment from it by detailed balance. Launay et al. 1991 by level, scaled to the measured total of Kreckel et al. 2010 (2.19x Launay's at 300 K, 1.30x at 1e4 K). Stenrup et al. 2009 for H- + H+; Barklem & Amarsi 2024 for electron detachment, 17-19x below the Janev fit Cloudy uses; Glover & Abel 2008 k15/k16/k28; UMIST for the metal ions. Levels above the H + H- energy (120 of 302) take the threshold value, and the exact reverse is written beside it (capped/exact 0.84-0.93 in the ionized gas). Predicted, among others: identity of every old output; the attachment per H2 at the sampled cells fixed in advance (hiipdr 4.0e-7..4.2e-8, pn150k 2.6e-6..7.0e-7 s-1); projected stage-B ionized-gas H2 1.8-9x Cloudy's (hiipdr) and 2-4x (pn150k). **Measured (hii-41h, pn-61h; every old output byte-identical, the attachment columns as predicted):** n(H-) within 25% of Cloudy's; photodetachment 0.94-1.48x (hii) and 1.26-2.37x (pn) Cloudy's, not attributed. The projected stage-B ionized-gas H2 is 2.0-3.9x Cloudy's in hiipdr and 3.6-9.4x in pn150k (6.5-12.7x with the trial populations); pn150k's prediction is missed. The level-resolved attachment is a fiftieth of Cloudy's lumped rate, and the H- route adds formation. In the transition zone the H- route adds more H2 than it removes (pn150k x(H+) 0.034: 1.5x -> 5.6x Cloudy's). The diagnostic costs +5-16% of the final level-model call and +0.8-2.5% of the run. Stage B is the user's decision | Measured | 2026-11-30 |
| H-058 | **McLaughlin et al. 2017's H- photodetachment cross-section, obtained (the user sent the paper and pointed at the authors' database: "Attached is the McLaughlin et al. 2017 paper").** The archived database page (web.archive.org, 2016-05-15) predates the paper and holds no H- data; the journal's supplementary data (iopscience.iop.org/article/10.1088/1361-6455/aa6c1f/data) is reachable from this machine and gives both tables: h-pdcross_final (35909 points, 0.7543 eV - 100 keV, Mb; md5 3777ec3c) and h-rarate_final (radiative attachment, 20 K - 1e8 K; md5 47a3bcb6), kept in runs/h058/src. One stray point (a second 1000 eV line after 1090 eV, a copy of the first) breaks the order and is the only defect. Against Doughty 1966 (H-057's table): within 0.3-5% at 0.8-8 eV, 1.5-1.8x at 12-15 eV (the n = 2 resonances, 199 Mb peak at 10.93 eV), 0.73x at 24 eV, and nonzero above Doughty's 24.8 eV end. Detailed balance on its nodes gives the authors' attachment rates within 2.2% (20 K) to 2.6% (1e5 K). On MOCASSIN's bins, averaged per bin, the photodetachment rate of a 40 kK blackbody rises 11-12% and of a 150 kK one 22-32%; point values would hit or miss the narrow resonances (bin 350 of pn150k: 6.4 Mb at its centre, 13.9 Mb averaged). **Plan approved.** hminus_mod reads a table of any length (photon energy in eV, sigma in Mb). Sigma is linear between the points, the photodetachment sum takes sigma averaged over each frequency bin (pdInt, pdLocate), and the Milne integral is taken by trapezoids on the table's points; splineNat goes. The electron affinity is put in MOCASSIN's Rydberg unit (hcRyd is 109739.48 cm-1, not R_inf: a 2e-5 mix inherited from H-057, 0.17% of the attachment at 100 K). The new tools/h058_hminus_mclaughlin.py writes dataPDR/h2/hminus_photodetach.dat (md5 415004db, 35921 lines) from the supplementary file, and README, notices and docs follow. Measured by seeded 21^3 smoke pairs (hii-41e's input against H-057's smoke-B; pn-61e's input, old and new binary), with no full reruns. Predicted: every old output byte-identical, and in h2Hminus.out only the sigma-dependent columns move. Start-up values: sigma(1.46 eV) 3.950562e-17; attachment 1.018330e-16, 8.403714e-16, 3.135620e-15 at 1e2, 1e3, 1e4 K. Photodetachment new/old 1.08-1.14 (hii) and 1.15-1.35 (pn) in the ionized gas; attachment 1.013-1.035 at 5-15 kK; n(H-) 0.88-0.99. **Done (653a103).** One blocker in the runs (B1): the old binary had been given the new data file. Resolved by Revision 1, a copy of dataPDR with the pre-swap file. Both seeded pairs (hiipdr's and pn150k's inputs at 21^3) are byte-identical in every old output. In h2Hminus.out only the sigma-dependent columns move, and the start-up values are exactly those predicted. Column 7 matches the replica to the print. **The photodetachment rate rises only 3.7-9.6% (hiipdr) and 2.6-5.0% (pn150k) in the ionized gas, and 2.2-3.6% beyond the fronts.** The predictions were 8-14% and 15-35%, from a blackbody field: missed. The cells' photodetaching photons are therefore mostly at 1-5 eV, where the two cross-sections agree within 0.5-3.5%. So H-057's photodetachment ratios to Cloudy are a difference in the field at 1-5 eV, not in the cross-section; which part of the field is not tested. n(H-) in the ionized gas: 0.95-1.01 (hiipdr) and 1.02-1.03 (pn150k), where the attachment's +2-4% outweighs the detachment. In cold gas (10-40 K) the radiative attachment falls to 0.34-0.66 of Doughty's, which overstated the threshold. H-057's conclusions stand | Done | 2026-11-30 |
| H-059 | **The level-resolved channels H-057 left out, measured before any hand-off (the user named two of H-057's stage-B options, "hand H- to the chemistry as measured, add the missing level-by-level channels first and re-measure"; asked for the order: "Channels first, then hand-off").** H-059 adds to the diagnostic, not to the chemistry: H+ + H2(v,J) -> H2+ + H, which is exothermic from v >= 4, and the levels into which H2+ + H -> H2 + H+ forms. Then hii-41 and pn-61 are rerun and re-measured. H-060 then hands H- and every measured channel to the chemistry. Found so far: Cloudy c25 has no level-resolved H+ + H2 -> H2+ + H. It puts all of H2+ + H into v = 4, J = 0 (mole_h2_form.cpp, after a Krstic preprint) and makes no H2* + H+ -> H2+ + H. MOCASSIN's REDUCED network has the thermal reaction (row 154, UMIST 1.0e-10 exp(-21200/T)), and D-492's rates_h2_levels.d could resolve it by level. In the diagnostic it is computed beside the network's, so that nothing feeds back. **Plan approved.** Data: Savin et al. 2004 for v = 0, and Janev, Reiter & Samm 2003 (Juelich Jul-4105, open; Maxwellian average of their fits, held from the threshold) for v = 1-14. The H2+ + H product shares come from Janev Table 44 (Krstic, H2+(v = 0)): v' = 4 takes 0.33 at 100 K and 0.83 at 1e4 K; the total stays the network's. The new tools/h059_hplus_h2_cx.py writes dataPDR/h2/hplus_h2_cx.dat (md5 9ee1cdc9). hmCell gains five columns (34): the network's and the level-resolved charge transfer per H2, its v >= 4 share, the trial's, and the share into v' = 4. The trial now takes the charge transfer as a sink and H2+ + H in those shares. In planning, on H-057's populations: 2-17% of the ionized gas's H2 is in v >= 4, so the level-resolved rate is 20-245x the network's thermal one and 0.5-0.9x the attachment. Projected stage-B H2 against Cloudy: hii 1.8-3.1x (H-057 2.0-3.8x), pn 2.7-6.2x (3.6-9.4x), pn transition zone 5.4x (5.6x): it does not reverse. Reruns hii-41i and pn-61i, with a smoke gate first. **Measured (62e4a65; smoke-D, hii-41i, pn-61i, every old output byte-identical; the new columns as predicted to the print).** The level-resolved charge transfer is 21-245x the network's thermal rate in the ionized gas, 76-96% of it from v >= 4. Projected stage-B H2 against Cloudy on the current populations: hiipdr 1.78-3.14x (13.0x at x(H+) 0.990), pn150k 2.69-6.34x; on the trial populations 1.79-3.15x and 5.1-7.4x. H-057 gave 1.97-3.81x and 3.7-9.5x. pn150k's transition zone (x(H+) 0.034) is 5.39x (trial 5.01x), against 1.49x now: the channels do not reverse H-057's result. H2+ returns to H2 there (f_back 0.62), and the H- route's formation dominates. In the trial, H2+ + H's new product levels raise the attachment by up to 1.5x and the transition zone's charge transfer by 1.18-1.29x; predicted to fall, both missed. On the full models, H-058's swap raises photodetachment by 1.04-1.10 (hii) and 1.03-1.16 (pn) in the ionized gas. Cost +0.7% of the final level-model call (pn). Next: H-060, the hand-off | Measured | 2026-12-01 |
| H-060 | **The hand-off: H- and the measured level-resolved channels into the chemistry (the user, after H-059's results: "Plan H-060 now").** H-059 showed that the channels lower the projected ionized-gas H2 to 1.8-3.1x (hii) and 2.7-6.3x (pn) Cloudy's, but leave pn150k's transition zone at about 5x (1.5x now). The remaining gap is Cloudy's lumped H2* attachment (50x the level-resolved rate), to be reported, not tuned. The hand-off feeds back into the chemistry and the level populations, so the benchmarks rerun, and it merges to production only after them. **Plan approved (effective rows, the user's choice).** The level model's own solution takes the attachment and H+ + H2(v) as sinks and forms molecules by grains, H- + H and H2+ + H in proportion to their rates, with H- recomputed at every pass. The chemistry takes two appended rows: 333 (H2 + e- -> H + H-, the attachment net of the H- that returns) and 334 (H- + H -> H2 + e-, radiative attachment's H- that makes H2). Both are 0 in the file, set per cell from the level model and found by their non-species 'H-'. Row 154 goes by level through D-492's new type cx. Predicted: ionized-gas H2 x0.58-0.77 (hii) and x0.34-0.74 (pn), the pn transition zone x3.4, the PDR within 1%, rows 333/334/154 equal to the level model within 5%. Runs: smoke-E, then hii-41j and pn-61j. **Measured (f734f37; smoke-E, smoke-F, hii-41j, pn-61j).** smoke-E's rows check failed in neutral cells; Revision 1 attributed it to lag (the chemistry runs on the previous call's coefficients) and smoke-F confirmed it (median |ratio - 1| fell over tenfold). Conservation exact, inner convergence unchanged. Ionized-gas H2 new/old equals H-059's trial projection within 0.007 (hii) and 0.002 (pn): against Cloudy 1.80-3.15x and 12.5x at x(H+) 0.990 (was 2.48-5.44x, 16.3x) in hiipdr, 5.14-7.35x (was 7.6-22x) in pn150k. pn150k's transition zone x3.5-3.9 (5.2x Cloudy's at x(H+) 0.034, 0.47x at 0.015), where CO and OH rise with H2. PDR totals within 0.2%; pn150k's atomic cells just behind the front move up to x1.18 (0.06% of the H2). Rows 333/334/154 within 5% in the ionized gas; missed in a few PDR cells (lag) and row 334 at 0.015 (1.053). Lines: lineFlux.out within 0.11%, CO to J_up 12 within 1.2%, H2 1-0 S(1) +0.3% and +1.6% (pn's prediction +2-15% missed), total H2 lines +0.2% and +0.8%; weak lines move more: high-J H2 up to 1.23 and 1.89, pn's CO J_up >= 15 2.9-12x (2.4e-9 of its CO luminosity), excited by H2 in the transition zone (emissivity = CO x H2 ratio per cell; 12co.dat's only partners are p- and o-H2, where electrons outnumber H2 3e4 times: open). No cost beyond the variance. The merge into production is the user's decision | Measured | 2026-12-02 |
| H-061 | **h2-model merged into production (D-498) and production's merge fast-forwarded here (the user: "merge h2-model into production, follow with the benchmark and best-model pages. log CO excitation as something for future implementation. Update the docs so that they are consistent with the current state of the code").** Production merged h2-model (01936ae) as 3393086 with no conflict; its build R498p reproduced h2-model's smoke-F (31/32 outputs byte-identical, summary.out's clocks apart) and Lexington HII40; the docs benchmarks moved to hii-41j and pn-61j, a docs audit followed, CO's excitation by electrons was logged as D-499 (L-100), and the Best Model (v7, v8) and long (v39) pages were republished. h2-model fast-forwarded to production's 2cdc65b; since f734f37 only dataPDR/h2/README.md changed in the code paths (text), so nothing is rebuilt. The branch again differs from production only in this file's later entries | Done | 2026-12-02 |

---

## H-001 - The branch (2026-09-28)

The user agreed to D-388's refinements ("proceed"). Created:
  - **tag `pdr-coupling-v1.1`** (annotated) on production at c27e658, the
    commit recording D-388;
  - **branch `h2-model`** from the same commit, checked out in the worktree
    `~/software/mocassin_h2`;
  - **this log**, and a note at the top of this branch's CLAUDE.md: log
    here, install with `PREFIX=$(HOME)/.local/mocassin_h2`, runs in this
    worktree, merge production in regularly, and the feedback stage is
    physics when merged, not a keyword.

**One hazard found while setting up.** Both checkouts' binaries have the
data directory compiled in (`-DPREFIX`, Makefile line 26:
`$(HOME)/.local`). A plain `make install` from this branch would therefore
change the data that production runs read. The Makefile assigns PREFIX
without `override`, so `make PREFIX=...` on the command line is enough.

### Plan (from D-385, D-387, D-388)

  1. **On production:** find what sets the transition-zone H2 in MOCASSIN
     (100-1000x Cloudy's, D-387). Grain formation near 1e4 K, and missing
     ionized-gas destruction (EUV photoionization of H2, electron
     collisional dissociation) are the candidates. A fix belongs to
     production and merges in here.
  2. **Here, stage A.** An H2 level model on the converged model, as post-
     processing:
       - ~300 X levels, with the B and C states radiatively;
       - collisions with H, He, H2, H+ and e- (Aleman & Gruenwald 2011's
         set; Cloudy's data where it has them);
       - UV pumping with per-line self-shielding along D-377's 12 rays;
       - outputs lineFluxH2.out, `mol`-style maps, and the model's Solomon
         rate against the chemistry's.
     Validated on pn150k against Cloudy's big H2 model, and against
     Aleman & Gruenwald's H2/Brgamma at 150 kK.
  3. **Here, stage B:** the feedback, after stage A is validated.

---

## H-002 - Requirements from D-389 (2026-09-28)

Production (pdr-photoionization) diagnosed D-387's transition-zone H2 excess
as D-389, merged in here.

### What it shows

  - **Cloudy's pn150k H2 lines all come from the PDR.** Per-zone
    emissivities in `runs/d389-cloudy-h2s` (production worktree), r^2
    weighted:
      - 1-0 S(1) 2.121 um arises at an emission-weighted 118 K, pumped;
      - 0-0 S(0), S(1), S(2) arise at 59-61 K;
      - none arises at x(H+) > 0.05.
  - **Cloudy's TZ destroys gas-phase H2 before it relaxes.** It forms H2*
    by H + H- (~90%) and H + H2+ (5-7%), and destroys it by e- + H2* -> H
    + H- (~100%). The ground H2 left is grain-made.
  - **Ours** (REDUCED) turns H2+ + H into ground H2 directly, 500x more.
  - **Aleman & Gruenwald's code** keeps ~1e-5, which makes the TZ a
    collisional H2 emitter.

### Requirements for the H2 model

  1. **Formation into specific levels.** Grains (a Black & Dalgarno-type
     distribution), the H2+ route (1.83 eV), and H- associative detachment
     (Launay et al. 1991 level-resolved), even though REDUCED has no H-. The
     H- route can be taken from the model's own H- balance or added to the
     network. That is a design decision for later.
  2. **Destruction by level:** dissociative attachment by electrons
     (strongly v-dependent), and collisional dissociation from excited
     levels (Lepp & Shull 1983's distribution, or level-resolved rates).
  3. **Colliders** e-, H+, H, He and H2 over 10-2e4 K.
  4. **UV pumping** with per-line self-shielding (D-385).
  5. **Stage B:** the chemistry's H2 in the TZ follows from 1-2 rather
     than from REDUCED's ground-state-only channels. That is where L-43 is
     cured.

### Validation targets

  - Cloudy pn150k's PDR H2 lines: 1-0 S(1) 8.0e-5 Hbeta, 0-0 S(0) 1.7e-4
    (D-384), with their depth profiles from the rerun. *(Corrected
    2026-10-02, D-390: 8.0e-5 was the 2.12101 um line; Cloudy's 1-0 S(1)
    is `H2 2.12125m`, 9.4e-4 Hbeta.)*
  - Aleman & Gruenwald's H2/Brgamma at 150 kK.
  - Where the codes disagree (the TZ), the result is reported, not tuned.

---

## H-003 - The X-level solver, checked against Cloudy (2026-09-28)

The user: "proceed" (stage A, D-385/H-002). Built in the h2-model worktree.

### What was built

  - **`dataPDR/h2/`:** seven files copied unmodified from Cloudy c25.00's
    data/h2, with a README giving provenance, the per-file references and
    Cloudy's zlib notice:
      - X energies (Komasa et al. 2011);
      - X A values (Wolniewicz et al. 1998, plus Pachucki & Komasa 2011 M1);
      - collision rates for the five colliders Cloudy uses by default: H
        (Lique 2015), He (ORNL), o-H2 and p-H2 (Wan et al. 2018), H+
        (Gerlich 1990).
    2.8 MB.
  - **`source/h2_mod.f90`**, standalone (not yet in the MOCASSIN build):
      - `h2ReadX` parses the data: `#` and `//` comments cut, the magic
        number, the temperature grid, then (v', J', v, J, k(T)) rows;
      - levels are sorted by energy;
      - `h2SolveX(T, dens(5), pops)` solves statistical equilibrium under
        collisions (table, else g-bar for same-spin pairs, linear in T and
        held at the ends, detailed balance on (2J+1)(2I+1)) and radiative
        decay;
      - a dense Gaussian elimination with partial pivoting, level 1's
        equation replaced by normalization.
    Each convention follows Cloudy's source (h2.cpp, atmdat.cpp
    InterpCollRate, mole_h2_coll.cpp) so the check is like for like. The
    header says it is a re-implementation, not a translation.
  - **`source/h2Test.f90`** and the `make h2Test` target: a case file in,
    populations out.
  - **`tools/h003_compare.py`:** builds each case from Cloudy's own zone
    (H, H+, He from `save species densities`; o-H2 and p-H2 from `save H2
    populations`), runs h2Test, and compares level by level.

### The reference: 15 one-zone Cloudy models

`runs/h003-cloudy-lev` (this worktree), from Cloudy's tsuite template
`h2_cr_grains.in`:
  - a 30 kK blackbody with the ionizing part extinguished and the FUV at
    1e-8 erg s^-1 cm^-2 (pumping negligible);
  - cosmic-ray background, ISM abundances;
  - constant T = 50, 100, 300, 1000, 3000 K; n_H = 1e2, 1e4, 1e6;
  - one zone, three iterations, `database H2`.
~10 s each.

### Result

On every level that collisions and radiative decay set, ours/Cloudy is
0.995-1.005:
  - v = 0, J = 0-7 at T >= 1000 K;
  - v = 0, J <= 3-4 at 100 K;
  - v = 1, J = 1, 3 (the 2.12 um upper level) at 1000 and 3000 K;
  - all 75 levels above 1e-10 at 3000 K, 1e2 cm^-3 (median 0.000 dex).
Ortho/para agrees to 0.1% at T >= 300 K and to 2.4% at 50 K, where
Cloudy's grain conversion and o/p = 3 formation act.

Populations are never negative, and sum to 1 within the printed precision
(as low as 1e-318 at 50 K).

**Where it differs, it is missing physics.** The v >= 2 and high-J levels
at 50-300 K, and the high levels at 3000 K and high density, are orders of
magnitude above collisional equilibrium in Cloudy. There they are set by
formation into excited levels, cosmic rays and residual pumping, none of
which is in yet.

**One defect found by the comparison, fixed.** transprob_X.dat lists some
v = 1 -> 0 transitions twice: the E2 value, then an M1 component (Pachucki
& Komasa 2011), e.g. (1,1)->(0,1) 4.289e-7 then 7.131e-10. Cloudy adds the
components (`Aul() += Aul`). The first reader overwrote them, which cut
v = 1's decay in half and doubled its population at low density (2.0x at
1000 K, 1e2 cm^-3). It now adds them.

### Not yet in

Formation into specific levels (grains, H2+, H-), destruction by level
(dissociative attachment, collisional dissociation), cosmic-ray excitation,
UV pumping through B/C/B'/D with self-shielding, and electrons as
colliders (Aleman & Gruenwald; Cloudy has none). Next: UV pumping, the
process that makes pn150k's H2 lines (D-389).

### Status

Done. The four MOCASSIN flavours build on the branch (h2_mod is not yet in
them) and so does h2Test.

## H-004 - Ultraviolet pumping, checked against Cloudy (2026-10-02)

The user: "proceed with next steps". H-003's log named the step: UV
pumping, the process that makes pn150k's H2 lines (D-389).

### What was built

  - **Data:** 19 more files copied unmodified from Cloudy c25.00's data/h2
    (README updated): energies, A values to X and dissociation rates of the
    six excited electronic states B, C+, C-, B', D+, D- (Abgrall, Roueff &
    Drira 2000), and the dissociation energies. dataPDR/h2 is now 3.7 MB.
  - **`h2ReadElec`:** 1,592 excited levels and 32,453 lines to X.
      - Cloudy's reading rule is followed: a file's data end at its first
        empty line. That is why D- stops at v = 2 (75 levels of 352): the
        file has an empty line before the levels "above the dissociation
        limit". 3,138 D- lines are dropped with them, and 392 lines whose
        lower level is beyond the 302 X levels.
      - Ortho/para of the excited levels follows Cloudy: B, C+, B', D+ are
        ortho for even J; C- and D- for odd J. No line changes the spin.
      - A line listed twice would add, as in X; none is.
  - **`h2PumpRates(eta, W, kdiss, pump)`:** for a photon occupation number
    eta at each line (shielding is the caller's):
      - absorption l -> u at A_ul (g_u/g_l) eta;
      - the excited level returns to X level l' with probability
        A_ul'/Gamma_u or dissociates with probability D_u/Gamma_u,
        Gamma_u = sum A (1 + eta) + D_u;
      - so W(l, l') is a rate matrix within X, kdiss(l) the Solomon rate
        out of each level, pump(l) the total absorption rate.
    The excited levels are never populations to solve for; they live
    ~1e-8 s.
  - **`h2FormDist(surf, phi)`:** the (v, J) distribution of H2 formed on a
    grain, Takahashi & Uehara 2001, for ice, silicate and carbonaceous
    surfaces, as Cloudy applies it by default.
  - **`h2Solve(T, dens, eta, phi, pops, ...)`:** collisions and radiative
    decay (H-003, now `h2CollRad`) plus W, with a sink kdiss per level and
    the closure that every molecule destroyed is replaced by one formed in
    phi. The sum of the populations is fixed at 1. `h2SolveX` is the same
    balance without a field.
  - **`h2Test`:** a second case format with a field file and the three
    surface weights; `dump` writes W and the collision matrix.
  - **`tools/h004_compare.py`** (five checks, below),
    **`tools/h004_figures.py`** and **`tools/h004_cloudy_grid.sh`**.

### The reference: 18 one-zone Cloudy models

`runs/h004-cloudy-pump` (not tracked; `tools/h004_cloudy_grid.sh` writes
the inputs): H-003's setup with a real field and without
`no induced processes`: a 30 kK blackbody cut at 1 Ryd, 1.6e-3 erg cm^-2
s^-1 x (1, 1e2, 1e4) over 0.4412-1 Ryd; T = 100, 1000 K; n_H = 1e2, 1e4,
1e6; one zone. Saved: populations with their rates, the continuum, species
densities, the network's H2 and H2* creation and destruction rates, the
grain formation rate per size bin.

Two of them (n_H = 1e2 at 1e4 Habing, both T) have H2/H ~ 1e-10 and Cloudy
never evaluates its large model there. 16 are compared.

Each comparison uses Cloudy's own zone: its colliders, its continuum as an
occupation number per mesh cell (what its pump rate uses), and its
carbon/silicate split of grain formation (46-55% on carbonaceous
grains).

### Result 1: the rates agree

With Cloudy's populations put into our rates, so that only the rates are
compared:

| check | ours / Cloudy, 16 models |
|---|---|
| A: pump rate out of each of the 70 levels Cloudy solves by matrix | 1.000 (min 1.000, max 1.000) |
| S: Solomon rate of H2g (levels below 4100 cm^-1) | 1.000 |
| S: Solomon rate of H2* | 0.938-0.962 |
| S: the same plus Cloudy's direct photodissociation of H2* | 0.997-0.998 |
| B: radiative rate into each level (return from the excited states plus decays from higher X levels) | median 0.999-1.000, min 0.996, max 1.001 |

The H2* difference is a process, not an error: Cloudy's network adds
direct photodissociation into the continuum with every H2* molecule taken
at 2.5 eV (6e-19 cm^2 times the photon flux from 1.07896 Ryd - 2.5 eV to
1.14 Ryd; its source marks it "a pretty bad approximation"). Rebuilt from
the same field it closes the gap. Ours has no direct photodissociation yet.

The formation distribution also agrees: the fraction formed above
4100 cm^-1 is 0.9771 in ours and 0.97713 in Cloudy's network.

### Result 2: the populations differ by ~0.07 dex, and why

Our solution against Cloudy's populations (check C):

| | 1-100 Habing | 1e4 Habing |
|---|---|---|
| v >= 1 levels, ours/Cloudy, median per model | 0.79-0.92 | 0.96-1.00 |
| the same, all levels | 0.61-1.03 | 0.77-1.09 |
| v = 0, J = 0-3 | 0.88-1.09 | 0.66-1.24 |
| median abs(log10 ratio), all 302 levels | 0.035-0.104 | 0.003-0.018 |
| 1-0 S(1) emissivity per H2 | 0.84-0.95 (1.00 at 1000 K, 1e6, 1 Habing) | 0.97-1.04 |

Line ratios are not affected: 2-1 S(1)/1-0 S(1) is 0.527-0.546 at
n_H = 1e2 in ours and 0.529-0.547 in Cloudy (the pure-fluorescence value),
and the two agree to 0.005 in 15 models and to 0.012 in the other.

**The cause is how Cloudy closes its level system** (mole_h2.cpp,
atom_leveln.cpp), read off its source and then measured:
  - the formation source into the levels is fixed by its chemistry
    network, in cm^-3 s^-1;
  - `H2_X_sink_and_source` adds to every H2g level a uniform sink
    "sink_left" = the network's total H2 destruction rate minus the sinks
    resolved by level. The network's rate is the Solomon rate, which the
    level solver already has through the excited states; so the H2g
    Solomon rate is applied twice;
  - the levels are solved without a sum rule (the 70 lowest by matrix with
    sources and sinks, the rest one by one as in/out), and every
    population is then multiplied by `H2_renorm_conserve` = n(H2)/sum.
At the fixed point a level above the matrix therefore has
n out = f (in + source) with f that factor. Cloudy's own saved rates
show it: f = 1.0885 (16-84%: 1.0880-1.0907) over the 232 levels above the
matrix at 100 K, 1e2, 1 Habing; 1.06-1.11 at n_H <= 1e4 and <= 100 Habing,
1.00 at 1e6 and at 1e4 Habing.

**Check D: our rates through that scheme.** With the same double sink, no
sum rule and a factor f fixed by the sum, our rates give:

| | 16 models |
|---|---|
| f, ours against Cloudy's | within 0.007 in 15, 0.021 in the other (e.g. 1.0822 / 1.0885, 1.0601 / 1.0636) |
| median abs(log10 ratio) of populations | 0.002-0.018 in 15 models, 0.040 in T1000_n6_G0 (0.035-0.104 for our solution at 1-100 Habing) |
| twelve key levels (v = 0-6) | 0.96-1.05 in 13 models |

So the difference of check C is Cloudy's closure, to within a few percent.

**Not adopted.** Our closure - each destroyed molecule replaced by a formed
one, the sum fixed - is the statistical equilibrium of the processes that
are in. Cloudy's rescaling raises its excited populations above what its
own rates support. Reported as a divergence, not tuned away.

### Hypotheses discarded on the way

  - **The formation distribution differs.** No: the fraction above
    4100 cm^-1 agrees to four digits, and in the 1e4-Habing models the
    source implied by Cloudy's rates is 0.92-1.00 of phi F level by level.
  - **Formation through H-** (4% of formation at 1000 K, 1e2). No: the
    excess is the same at 100 K, where that route is 0.1%.
  - **Cloudy's LTE-distributed "source_left".** No: at 100 K it cannot
    reach v >= 5, where the excess was first seen.
The excess was proportional to each level's radiative input (8.85% of it,
to three digits, in five levels), which is what pointed to a factor on
the whole balance.

### What is not yet known

  - **Check D's residuals.** Three models keep many levels more than 5%
    from Cloudy's in check D (levels above 1e-8): T1000_n2_G0 (99 levels,
    worst (2,27) at 0.64), T1000_n6_G0 (246, around 0.9) and T100_n6_G2
    (133). v = 0, J = 0-1 at 100 K, n_H = 1e6 and 1e2-1e4 Habing are
    0.54-0.95 of Cloudy's (0.66-1.04 in our solution). Candidates, none
    tested: the H- route (4% of formation at 1000 K, 1e2), Cloudy's other
    network formation routes put into the levels in an LTE distribution,
    its grain-surface ortho-para conversion.
  - **One residual is identified:** (4,0) is 0.75 of Cloudy's in
    T1000_n4_G4. Cloudy puts all of H2+ + H -> H2 + H+ into that level.
  - **Direct photodissociation from excited levels** is 4-6% of the H2*
    destruction in Cloudy's crude form. Ours needs it level by level
    (Allison & Dalgarno 1969), with the other destruction processes.
  - **Self-shielding.** All of this is an unshielded field. In a PDR the
    pumping lines are optically thick and the rates fall by orders of
    magnitude; that is the next step.
  - Whether Cloudy's absolute H2 line intensities in a full model carry
    the same factor f: these are one-zone models. To be measured when a
    slab is compared.

### Figures

`tools/h004_figures.py` on the arrays of `h004_compare.py --save`:
excitation diagram and population ratio against level energy, for
T100_n4_G2 and T1000_n6_G4. Published with the two tables as the artifact
"H2 Pumping Check": https://claude.ai/artifact/NcToc4rA4vGTRygK9EYc1r

### Status

Done. The four MOCASSIN flavours build on the branch (h2_mod is still
outside them) and so does h2Test. H-003's comparison is unchanged by the
refactoring.

## H-005 - Self-shielding and photon trapping, checked on a Cloudy slab (2026-10-02)

The user: "proceed" (to H-004's next step, line self-shielding checked
against a Cloudy slab).

### What was built

  - **`h2Voigt`:** the Voigt function (Humlicek 1982).
  - **`h2Shield(tau0, a[, dtau])`:** the fraction of a beam left in a
    Voigt line of central optical depth tau0 and damping parameter a,
    S = (1/sqrt(pi)) int H(a,x) exp(-tau0 H(a,x)/H(a,0)) dx, integrated
    numerically and tabulated once with its integral W (the curve of
    growth) on 161 x 29 points (tau0 1e-4..1e16, a 1e-7..1). With `dtau` it
    returns the mean through a layer that adds dtau, (W(tau0 + dtau) -
    W(tau0))/dtau: a cell thick in a line is averaged, not sampled.
  - **`h2LineShield(Ncol, b, shield[, dNcol])`:** per line,
    tau0 = N_l (g_u/g_l) A_ul lambda^3/(8 pi^1.5 b) and
    a = Gamma_u lambda/(4 pi b), Gamma_u = sum A + D_u the upper level's
    total decay rate.
  - **`h2LineEscape(Ncol(:,dirs), b, beta)`** and `beta` in `h2PumpRates`
    and `h2Solve`: a photon emitted in a thick line is absorbed again on
    the spot, so each decay counts by its escape probability, the mean over
    directions of the same function S. The excited level's other decays
    and its dissociation take the share.
  - **`h2ShieldFederman`:** Cloudy's default fit (Federman, Glassgold & Kwan
    1979), for the like-for-like check only.
  - **`source/h2Slab.f90`** (`make h2Slab`): the level model marched through
    a slab zone by zone, as it will be run on a finished MOCASSIN model -
    each zone's gas and continuum given, levels solved, their columns
    shading the next zone; two passes so that the far-side column is known
    for the escape. Modes `voigt` (the model) and `federman` (Cloudy's
    choices). The ortho and para H2 that collide are the model's own,
    iterated in each zone.
  - **Tools:** `tools/h005_cloudy_slab.py` (writes the Cloudy inputs),
    `h005_compare.py` (the march and checks T, O, R, D, P, N),
    `h005_cuts.py` (rate-by-rate checks in the shielded zones),
    `h005_figures.py`.
  - **Makefile:** h2Test.o and h2Slab.o now depend on h2_mod.o. Without
    it a changed interface left a stale driver that crashed.

**S and W were checked** against an independent quadrature (scipy's wofz):
0.04% and 0.03% at worst over tau0 1e-2..1e11, a 1e-6..1e-1. The Federman
fit is 0.98-1.18 of S over the same grid.

### The reference

`runs/h005-cloudy-slab/n4_G2_T100`: H-004's field at 100 Habing,
n_H = 1e4 cm^-3, constant 100 K, `database H2`, two iterations, stopped at
A_V = 3 (634 zones, N(H2) = 2.7e21). Saved per zone: densities, all 302
level populations, H2 rates, the continuum every 5 zones; at the end the
level columns and every line's optical depth.
`set save resolution 1e-6 absorption` takes the line absorption out of
the saved continuum, which is then the field the pump rates use
(checked in six of the 128 saved blocks: smooth to 3% across neighbouring
cells at 912-1100 A, 8% in the last).

Then the same slab stopped at the zones where N(H2) reaches 1e15, 1e17,
1e19, 1e20 (`_N15` .. `_N20`), which gives Cloudy's full last-zone output
in shielded gas: each level's rates in and out, and the network's Solomon
rates.

### Result 1: the machinery, like for like

With Cloudy's choices put in:

| check | result |
|---|---|
| line-centre tau0, ours from Cloudy's level columns / Cloudy's line-specific tau, 1,216 lines with tau0 > 1 | median 1.0004, 1.000-1.004 |
| damping from the line's own A / Cloudy's | 1.0000, 0.9995-1.0005 |
| pump rate per level in the last zone at N(H2) = 1e15, 1e17, 1e19, 1e20 (Cloudy's total tau) | median 0.999, 1.000, 0.991, 0.972 |
| the same with the line-specific tau (no overlap) | 1.005, 1.015, 1.020, 1.028 |
| H2g Solomon rate there, no trapping | 0.912, 0.892, 0.848, 0.806 |
| with trapping | 0.949, 0.972, 0.963, 0.925 |
| excited fraction f*, our rates through Cloudy's closure (H-004) | 0.958, 0.980, 0.964, 0.922 |
| Cloudy's rescaling factor f, from its rates / from ours | 1.0825 / 1.0703, 1.0722 / 1.0615, 1.0621 / 1.0488, 1.0643 / 1.0430 |

The 1-3% in the pump rate at 1e19 and 1e20 is the continuum: the saved
field is the zone's far face, and that zone holds 16% and 9% of the column.

**Trapping is needed.** Without it the rate into v = 0, J = 0-5 from the
excited states was up to 2,200x Cloudy's in the shielded zones, and the
Solomon rate 10-20% low: Cloudy multiplies each decay by its escape
probability (two-sided), which closes the thick lines to the ground levels
and sends those decays to excited levels and to dissociation. With the
same in ours the Solomon rate comes within 3-8%. The residual is the
escape function: ours is S along the two normals, Cloudy's is Hummer's K2
with a wing correction plus destruction by the continuum.

**Line overlap in Cloudy** (its optical depth holds the other lines at each
line's centre): total over specific tau0 is 1.000 in the median, 1.13 at
the 84th percentile, 5.5 at the 95th; it changes the pump rate per level by
1-6% in the median at these four depths (13% for one level).

**The like-for-like march** (`federman`) ends with v = 0, J = 0-2 columns
at 0.999-1.002 of Cloudy's and N(H2*) at 0.73 (v >= 1 levels 0.60-0.90). The
missing quarter is Cloudy's closure, not a rate: in the four truncated
slabs our closed solution has f* = 0.60-0.77 of Cloudy's where our rates
through Cloudy's scheme give 0.92-0.98.

### Result 2: the model's own shielding against Draine & Bertoldi

The H2g Solomon rate over its surface value, with the continuum's own
attenuation at 912-1100 A divided out, against DB96's eq. 37 at
b = 0.908 km/s:

| N(H2) [cm^-2] | 1e14 | 1e15 | 1e16 | 1e17 | 1e18 | 1e19 | 1e20 | 3e20 | 1e21 |
|---|---|---|---|---|---|---|---|---|---|
| model / DB96 | 1.19 | 1.57 | 1.42 | 1.27 | 1.03 | 1.03 | 1.30 | 1.67 | 2.63 |
| model / DB96 without its overlap factor | 1.19 | 1.57 | 1.42 | 1.25 | 0.99 | 0.91 | 0.88 | 0.86 | 0.79 |
| Cloudy-like march / DB96 | 1.25 | 1.56 | 0.99 | 0.68 | 0.28 | 0.28 | 0.33 | 0.42 | 0.66 |
| Cloudy itself / DB96 (truncated slabs) | | 2.23 | | 0.35 | | 0.28 | 0.36 | | |

In the damping-wing regime the model follows DB96 without overlap to
0.79-1.00, and what separates it from the full DB96 is the overlap factor,
which the model does not have. Cloudy sits 2.8-3.6x below.

**The cause in Cloudy** is in its source and in its output:
`mole_h2_create.cpp` sets `dampXvel = Aul/EnergyWN/PI4`, the line's own
A, and the saved damping constants equal A_ul lambda/(4 pi b) to 0.05%.
The natural width of a line is the upper level's total decay rate. Over
the 1,216 thick lines that rate is 20x the line's A in the median
(16-84%: 7.8-157), and the wing shielding goes as sqrt(a). (Cloudy's
hydrogenic lines use the level lifetime, `iso_create.cpp`.)

**Consequence for the same slab:**

| | model / Cloudy | Cloudy-like march / Cloudy |
|---|---|---|
| N(v=0, J=0-2) | 0.994-1.004 | 0.999-1.002 |
| N(0,4), N(0,5), N(0,7) | 3.01, 2.45, 2.25 | 0.76, 0.67, 0.63 |
| N(1,3), upper level of 2.12 um | 2.64 | 0.80 |
| N(H2*), all levels above 4100 cm^-1 | 2.44 | 0.73 |
| v >= 1 levels | 1.72-3.94, median 2.45 | 0.60-0.90, median 0.74 |
| pumping absorptions through the slab [cm^-2 s^-1] | 9.73e8 | 3.08e8 |

So for a PDR like this one the model's fluorescent H2 emission is about
2.4x Cloudy's, and D-389's Cloudy line fluxes for pn150k (2.121 um at
8.0e-5 Hbeta) are low by a factor of this order if the same holds there.
Not measured on pn150k. *(Corrected 2026-10-02, D-390 and H-007: the
8.0e-5 was a different line; Cloudy's 1-0 S(1) is 9.4e-4 Hbeta, and the
level model inside MOCASSIN gives 1.12x it on pn150k. The level the
slab's damping difference raised most, N(0,4), is 2.2-2.5x Cloudy's
there.)*

### Where the pumping happens

Share of all absorptions below N(H2): 4% below 1e16, 14% below 1e18, 33%
below 1e19, 71% below 1e20, 90% below 3e20. So 30% of the pumping lies
where DB96's overlap factor is below 0.7. Weighting each bin by that
factor gives about 0.8 for the whole: **overlap would lower the model's
total pumping here by roughly 20%.** An estimate, not a calculation.

### Divergences reported, not tuned

  - **The closure** (H-004), now also in shielded gas: Cloudy's excited
    populations are 1.3-1.7x our closed solution's for the same rates.
  - **The damping width**: above.
  - **Ortho/para.** In our march the local ortho/para ratio rises to 12 at
    N(H2) = 1e15 and peaks at 60 at 1.4e16 (76 in the Cloudy-like march),
    above 6 from 5e14 to 9e16, and is back to 2.3 by 1e18; Cloudy's peaks
    at 5.4. The cause in ours, inferred from the closure and not measured
    separately: the ortho lines are thick first, so para H2 is dissociated
    faster (20x for a ratio of 60, since what is destroyed is replaced
    3:1), and conversion by H+ and H is slower than destruction there.
    Cloudy's second, uniform Solomon sink dilutes the selectivity. The
    layer holds less than 1e17 cm^-2, so the columns do not see it
    (v = 0, J = 0-2 agree to 0.6%).

### Hypotheses discarded on the way

  - **The saved continuum still carries line absorption.** No: it is
    smooth, and the extra attenuation beyond dust at A_V > 1.5 is the C I
    ionization continuum.
  - **Cloudy's network Solomon rate does not fall with depth.** My error:
    the table reader took the first zone's row of a per-zone file.
  - **Cloudy's small return into v = 0 at depth cannot be trapping, since
    its escape probability is at least 0.5 at the far face.** Wrong: the
    last zone is taken at its inner face and its own optical depth lies on
    the far side.
  - A crash of h2Test after the interface change was a stale object file
    (Makefile dependency, fixed), not the code.

### What is not yet known

  - **Line overlap** in the model: the ~20% above is an estimate from
    DB96's factor. H I Lyman lines are not in it either.
  - **The ortho/para ratio of 60:** no independent calculation to compare
    with.
  - **The escape function.** Two normal directions here; twelve rays in a
    MOCASSIN run. Its effect on the result is the 10-20% of the trapping
    itself; the difference between escape functions was not isolated.
  - **Other conditions.** One slab: 100 K, 1e4, 100 Habing, no turbulence.
    Thermal balance, warmer gas and higher field/density are untested.
  - **Coarse cells.** The zone average of S is exact for a uniform cell,
    but a MOCASSIN cell across the H/H2 transition is not uniform. Not
    tested.
  - **The continuum.** At A_V > 1.5 the C I ionization continuum takes a
    large part of the 912-1100 A field in Cloudy. Whether MOCASSIN's FUV
    field in PDR cells has that opacity is to be checked at the
    integration step.
  - Whether Cloudy's damping width is a known choice or a defect: not
    looked up.

### Figures

`tools/h005_figures.py`: the shielding of the Solomon rate against N(H2)
(model, Cloudy-like march, Cloudy at four depths, DB96 with and without
overlap), and the level columns over Cloudy's against level energy.
Published with the tables as the artifact "H2 Shielding Check":
https://claude.ai/artifact/UGwgcHXfQ72aNyBnEG194Q

### Status

Done. The four MOCASSIN flavours build on the branch (h2_mod is still
outside them), and h2Test and h2Slab. H-003's and H-004's comparisons are
unchanged.

## H-006 - Line overlap (2026-10-02)

The user: "proceed" (to H-005's next step: line overlap, then the field
and columns from a MOCASSIN run). This entry is the overlap.

### The exact reference

`tools/h006_exact.py`. For the level columns the slab march has at a
depth, the optical depth of all H2 lines together is built on a 0.05 cm^-1
grid from 84,000 to 119,500 cm^-1 (710,000 points; every line with
tau0 > 1e-3 a Voigt profile, 8,400-13,800 of them), and each line's
shielding is integrated through it,
S_i = int phi_i exp(-tau_total) dnu, against the same with the line alone.
1,158 lines out of the H2g levels, six depths, ~1.5 min each.

| N(H2) [cm^-2] | 1e17 | 1e18 | 1e19 | 1e20 | 3e20 | 1e21 |
|---|---|---|---|---|---|---|
| exact factor on the H2g Solomon rate | 0.962 | 0.933 | 0.861 | 0.654 | 0.490 | 0.315 |
| DB96's overlap term, exp(-8.5e-4 sqrt(1 + N/5e14)) | 0.988 | 0.962 | 0.880 | 0.681 | 0.514 | 0.299 |

The two agree to 5%, which also checks the reference itself.

### What was built

  - **`lineOverlap`** (in `h2LineShield`, and alone as `h2LineOverlap`):
    S_i = S(tau_i, a_i) x mean of exp(-tau_others) over line i's own
    absorption. The mean is a quadrature on six points, three on each side
    at the offsets where 1/6, 1/2 and 5/6 of that side's absorption has
    happened. Those offsets are tabulated with S (a third table), so a thin
    line samples its core and a damped line its wings, which lie hundreds
    of Doppler widths out.
  - tau_others at a point is the sum of the other lines' profiles: the
    Voigt function within 12 Doppler widths of the other line, its
    Lorentzian wing beyond, dropped below 1e-4. Lines with tau0 >= 0.01
    shade. Those whose wing reaches more than 100 cm^-1 are summed for
    every line; the rest are found by bisection in wavenumber order. A thin
    line takes the far part once, at its centre.
  - `h2LineShield(..., overlap=)` takes factors already in hand, so a cell
    that iterates on its own populations computes the overlap once.
    h2Slab does that, at mid-zone.
  - `h2Test <dir> overlap <columns> <b>` prints every line's shielding
    with and without overlap; `tools/h006_compare.py` sets it against the
    exact reference; `tools/h006_figures.py`.

**Three points per side were chosen by test** (a Python prototype against
the exact reference): the Solomon factor over the exact one is 0.86-1.03
with one point per side, 0.99-1.02 with two, 0.98-1.04 with three, and
the line-by-line rms falls from 0.03-0.45 to 0.03-0.21.

### Result: the model's overlap against the exact one

| N(H2) [cm^-2] | 1e17 | 1e18 | 1e19 | 1e20 | 3e20 | 1e21 |
|---|---|---|---|---|---|---|
| Solomon factor, model | 0.962 | 0.930 | 0.858 | 0.643 | 0.491 | 0.329 |
| model / exact | 1.001 | 0.998 | 0.997 | 0.984 | 1.004 | 1.045 |
| pump rate per level, v = 0, J = 0-7, model / exact | 0.997-1.002 | 0.982-1.005 | 0.990-1.006 | 0.996-1.024 | 0.997-1.032 | 0.997-1.086 |
| line by line, weighted rms | 0.02 | 0.05 | 0.07 | 0.13 | 0.17 | 0.21 |

The scatter line by line reaches 21% (rms) at 1e21; the sums over a
level are within 9% and the Solomon rate within 4.5%. The table's own S is within 1.2% of
the exact single-line integral.

### The slab again, with overlap in the model

`h005_compare.py` on the same Cloudy slab (the Cloudy-like march has no
overlap of ours and is unchanged):

| | H-005 (no overlap) | now |
|---|---|---|
| shielding / DB96 at N(H2) = 1e18, 1e19, 1e20, 3e20, 1e21 | 1.03, 1.03, 1.30, 1.67, 2.63 | 0.95, 0.84, 0.76, 0.70, 0.74 |
| pumping absorptions through the slab [cm^-2 s^-1] | 9.73e8 | 6.53e8 |
| N(v=0, J=0-2) / Cloudy | 0.994-1.004 | 0.998-1.001 |
| N(1,3) / Cloudy | 2.64 | 1.70 |
| N(H2*) / Cloudy | 2.44 | 1.63 |
| v >= 1 levels / Cloudy | 1.72-3.94, median 2.45 | 1.25-2.77, median 1.66 |

**H-005's headline is revised.** Overlap lowers the model's total pumping
in this slab by 33%, not the ~20% H-005 estimated from DB96's factor, and
the excited-level columns are 1.63x Cloudy's, not 2.44x. One reason the
estimate was low, not measured separately: the pumped rotational levels
(v = 0, J >= 4) carry part of the pumping themselves, so less pumping
means fewer of them and less pumping again.

The model now sits 5-30% below the full DB96 fit in the damped regime and
20-50% above it at 1e14-1e17. Not chased: the fit is for their conditions
and populations, and our H2g rate carries the pumped J levels and the
band's uneven dust attenuation.

Cloudy's own overlap (the other lines at each line's centre, H-005) moves
its pump rates by 1-6%; the exact effect here is 14-35% at 1e19-1e20.
With wings 20x too narrow there is little to overlap.

### Cost

One overlap call is ~55 ms at these columns (32,453 lines, up to 13,800
shading). The march takes 59 s a pass with one call per zone, against
about 20 s without. For a MOCASSIN run: one call per cell and path.

### What is not yet known

  - **H I Lyman lines** shade the band too (Ly-beta and up, each ~2 A wide
    at N(H I) = 1e21). Not in.
  - **Cross-pumping.** A photon absorbed in another line's wing is counted
    as lost; it is in fact a pump of that line. That is in neither the
    exact reference nor the model: the reference is exact for the
    shielding, not for where the absorbed photon goes. Each line's own
    pumping is unaffected.
  - **Escape.** The trapping (beta) takes each line alone, no overlap.
  - **Why the model is 16-30% below DB96 at 1e19-1e21:** not isolated.
  - The ortho/para peak (58 at 1.1e16) and the other open items of H-005
    stand, but one: **the C I continuum.** Production's pdrStep records
    (D-350) that MOCASSIN's opacity carries C I photoionization absorption,
    so the field handed to the level model will already have it.

### Figures

`tools/h006_figures.py`: the overlap factor against N(H2), exact, model
and DB96. `tools/h005_figures.py` re-run for the slab. The artifact "H2
Shielding Check" is updated in place:
https://claude.ai/artifact/UGwgcHXfQ72aNyBnEG194Q

### Status

Done. The four MOCASSIN flavours, h2Test and h2Slab build. H-003's and
H-004's comparisons are unchanged, and so are H-005's like-for-like
numbers (the Cloudy-like march and the truncated slabs).

## H-007 - The level model inside MOCASSIN (2026-10-02)

The user: "proceed" (to H-006's next step: feeding the model the field and
columns from a MOCASSIN run).

### Where it runs, and on what

`h2LevelModel(grid)` in `pdr_mod.f90`, called from `iteration_mod` on
every rank at the final iteration (both exits: converged, and maximum
iterations), before rank 0 writes the output. Stage A: nothing feeds back.
3D build only (the 1D build has neither the site walk nor the line rays;
a stub says so). One grid, point sources.

Per cell, from the finished model:

| what | from |
|---|---|
| T | MOCASSIN's Te |
| n(H), n(He), n(H+), n(H2) | the chemistry's abundances times Hden |
| ortho and para H2 that collide | the level model's own, iterated |
| Doppler width | thermal at Te plus `pdrVturb` |
| field at each pumping line | Jste and Jdif in the line's bin (MOCASSIN's own rule for line bins), as a photon occupation number |
| direct part, Jste - Jdif | shielded by the level columns from the star to the cell (computeAVradial's march), averaged through the cell along the star's direction |
| diffuse part, Jdif | on traceDiffuseSites' scattering sites, each behind its two-leg level column, averaged through the cell's mean chord 4V/A |
| escape of each line | mean over the twelve line rays of traceLineRays |
| formation | Takahashi & Uehara on silicate and carbonaceous surfaces, weighted by the chemistry's H2_FORMATION_RATE on each surface alone |

Dust and continuous opacity (C I included, D-350) are already in the MC
field; the level model adds only the H2 lines' shading.

**Level columns are level by level.** The chemistry's columns are N(H2);
here each path's column of every one of the 302 levels is built from the
level populations of the cells on it and the chemistry's n(H2) there.
traceDiffuseSites now records each site's cell, ray and step and the
cells it stepped through, so the second leg can be rebuilt per level; its
results for the chemistry are unchanged.

**The sites are binned, not looped.** A cell has hundreds of sites, and
32,453 lines each. Per level, the site weights go into a histogram of
log N_l (0.1 dex), and each line is shielded bin by bin. Overlap is taken
per group of sites by total N(H2) (below 1e17: none; 1e17-1e19;
1e19-3e20; above), at the group's weighted mean level columns.

**Sweeps.** Other cells' populations are the previous sweep's (as the
coolants' are the previous iteration's in pdrStep), from Boltzmann
populations at Te on the first. Sweeps repeat until 1-0 S(1), 2-1 S(1),
0-0 S(0) and 0-0 S(1) all move by less than 1%.

**Output** (`h2Lines_mod.f90`, called from outputGas): `lineFluxH2.out`,
`h2Cells.out`, `h2Pop.bin`; described in the man page.
`tools/h007_report.py` summarises a run.

### Two defects on the way

  - **A local `nH2` hid the species index `NH2`** (Fortran is
    case-insensitive; D-075's trap): `pdrAbun(cellP, NH2)` was indexed
    with a real. One cell "solved", zero luminosity. Renamed; `nC` too.
  - **The diffuse part first left the cell's own column out** (as the
    chemistry does, D-088) while the direct part was averaged through it.
    The diffuse part then carried almost all the pumping in the cells
    where H2 turns on, and the level model's Solomon rate was 4-12x the
    chemistry's there. Averaging the sites' shielding through the cell's
    mean chord as well brought it to ~1 and 1-0 S(1) down 4.6x
    (3.2e34 -> 6.9e33 erg/s on the test model). The size of that change
    is the point: see "resolution" below.

### Checks

  - **Field conversion.** The unshielded Solomon rate recomputed offline
    from the shell-averaged spectrum of pdrFUVspec.out (h2Test, same T) is
    2.30e-7 and 1.00e-7 s^-1 in shells 2 and 3; the cells' mean from the
    run is 2.22e-7 and 9.23e-8 (0.97, 0.92). Shell membership was
    reconstructed, not read.
  - **In the Draine field** the level model's unshielded Solomon rate is
    6.36e-11 s^-1 (pumping 5.05e-10, one dissociation per 8.1
    absorptions); the network's coefficient is 5.18e-11.
  - Populations sum to 1 by construction; all four MOCASSIN flavours,
    mocassinOutput and mocassinPlot build.

### First full run: hiipdr 21^3

`runs/h007-full-hii21` (production's d381-hii21 input; 4,661 active
cells, 11 iterations, 14 ranks). The whole run took 10 min 11 s, of which
the level model 286 s: 4 sweeps of 59-79 s. Rank-seconds per sweep:
overlap ~285, solution ~255, shielding ~76, escape ~22, sites ~7.

| line | L [erg/s] | L / Hbeta |
|---|---|---|
| 1-0 S(1) 2.12 um | 6.22e33 | 7.2e-4 |
| 2-1 S(1) 2.25 um | 3.30e33 | 3.8e-4 |
| 0-0 S(0) 28.2 um | 2.08e33 | 2.4e-4 |
| 0-0 S(1) 17.0 um | 2.90e33 | 3.4e-4 |
| 0-0 S(3) 9.66 um | 3.63e33 | 4.2e-4 |

2-1 S(1)/1-0 S(1) = 0.53, the fluorescent value, as it should be at
n_H = 100.

**The levels' Solomon rate against the chemistry's**, on the same field
split and the same total columns (median per radial bin):

| where | levels / chemistry |
|---|---|
| ionized gas, T ~ 9,000 K | 2.4-2.6 |
| cold, unshielded (N(H2) < 1e14) | 1.5-1.8 |
| N(H2) to the cell 1e15-1e17 | 0.6-0.7 |
| deeper | 0.4-0.6 |

Three things separate them, none of them a bug in either:
  - the network's coefficient is for the Draine field, and the level
    model's rate in that field is 1.23x it; the 40 kK star's field rises
    toward 912 A where Draine's falls;
  - at 9,000 K the molecules are in excited levels (82% above
    4100 cm^-1), which dissociate faster;
  - the chemistry shields with one Federman line of radiative width
    8e7 s^-1 at the near face of the cell (D-088); the level model
    averages through the cell and has line overlap.
Resolving this is stage B.

Ortho/para peaks at 22 (median of a radial bin) where N(H2) to the cell
is ~1e15, as in the slab (H-005).

### pn150k 41^3 against Cloudy

`runs/h007-full-pn41` (production's d381-pn41 input; 35,384 active cells,
14 ranks). The whole run took 1 h 37 min 34 s, of which the level model
3,736 s: 4 sweeps of 763, 1,170, 1,005 and 798 s. Cloudy's model is
D-389's `runs/d389-cloudy-h2s/150k` (1D sphere, inner radius 1e16 cm),
its per-zone emissivities integrated over its sphere by
`tools/h007_report.py --cloudy`.

| line | this work, L / Hbeta | Cloudy, L / Hbeta | ratio |
|---|---|---|---|
| 1-0 S(1) 2.12 um | 1.062e-3 | 9.45e-4 | 1.12 |
| 0-0 S(0) 28.2 um | 1.44e-4 | 1.69e-4 | 0.85 |
| 0-0 S(1) 17.0 um | 5.67e-4 | 5.48e-4 | 1.03 |
| 0-0 S(2) 12.28 um | 1.084e-3 | 4.59e-4 | 2.36 |

2-1 S(1)/1-0 S(1) = 0.51 (fluorescent). Cloudy's are with D-390's
correction: D-384 had read the 2.12101 um line as 1-0 S(1).

**Where the lines come from, by gas temperature** (share of each line's
luminosity):

| | < 200 K | 200-1,000 K | 1,000-3,000 K | > 3,000 K |
|---|---|---|---|---|
| 2.12 um, this work | 83.2% | 13.9% | 1.3% | 1.6% |
| 2.12 um, Cloudy | 92.0% | 7.0% | 0.6% | 0.4% |
| 28.2, 17.0, 12.28 um, both | 98.9-100% | 0-1.1% | 0 | 0 |

So the transition zone does not carry these lines in either code; the
2.12 um line has a warmer tail here. By N(H2) to the cell, 30% of 2.12 um
is from cells behind less than 1e16 cm^-2 and 51% behind less than 1e18.

**The totals agree, the profiles do not.** Per radial shell, this work over
Cloudy (each normalised to its own Hbeta):

| shell [pc] | Te, this work / Cloudy [K] | n(H2) this work / Cloudy | 17.0 | 12.28 | 28.2 | 2.12 | share of Cloudy's 12.28 |
|---|---|---|---|---|---|---|---|
| 0.17-0.19 | 243 / 202 | 0.052 / 0.013 | 4.66 | 2.44 | 3.13 | 2.59 | 1% |
| 0.19-0.21 | 120 / 119 | 0.86 / 1.18 | 3.68 | 2.11 | 1.46 | 1.84 | 2% |
| 0.21-0.23 | 72 / 98 | 7.8 / 18.8 | 2.91 | 2.82 | 0.84 | 1.63 | 3% |
| 0.23-0.26 | 55 / 79 | 24 / 55 | 2.06 | 2.61 | 0.97 | 1.47 | 7% |
| 0.26-0.30 | 47 / 67 | 63 / 125 | 1.39 | 2.34 | 0.99 | 1.24 | 13% |
| 0.30-0.35 | 40 / 61 | 144 / 242 | 1.06 | 2.52 | 0.84 | 0.98 | 16% |
| 0.35-0.40 | 36 / 59 | 244 / 327 | 0.82 | 2.61 | 0.66 | 0.73 | 14% |
| 0.40-0.50 | 31 / 53 | 361 / 396 | 0.59 | 2.43 | 0.70 | 0.50 | 23% |
| 0.50-0.60 | 26 / 41 | 430 / 442 | 0.37 | 1.92 | 1.45 | 0.34 | 18% |

(medians of the cells / zones in a shell). The 17.0 and 2.12 um lines are
1.5-4.7x Cloudy's where H2 turns on and 0.3-0.8x in the shielded gas, and
the two nearly cancel in the totals. The 0.85-1.12 agreement of three
lines is therefore not a sign that the codes agree in each place, and is
not claimed as one. The 12.28 um line is 1.9-2.8x Cloudy's at every depth.

**Level columns along a radius.** Along the three grid axes (cells with
the other two indices 1), against Cloudy's printed columns (J = 4 and
v = 1 J = 3 from its emissivities, which reproduce its printed J = 2 and 3
columns to 0.001 dex):

| log N [cm^-2] | this work, x / y / z axis | Cloudy |
|---|---|---|
| H2 | 20.54 / 20.50 / 20.53 | 20.58 |
| ortho / para | 0.037 / 0.057 / 0.044 | 0.306 |
| v=0 J=0 | 20.52 / 20.47 / 20.51 | 20.46 |
| v=0 J=1 | 19.09 / 19.22 / 19.15 | 19.95 |
| v=0 J=2 | 17.10 / 17.46 / 17.16 | 17.20 |
| v=0 J=3 | 16.37 / 16.87 / 16.47 | 16.31 |
| v=0 J=4 | 15.66 / 15.67 / 15.73 | 15.32 |
| v=1 J=3 | 13.05 (x) | 12.97 |

  - **Ortho/para is 5-8x lower here, and the gas is what sets it.** Both
    codes' ratios are near thermal at their own gas temperature (9
    exp(-170.5/T) is 0.31 at 50 K and 0.04 at 33 K), and the shielded gas
    here is 15-20 K colder than Cloudy's (26-40 K against 41-61 K). The
    temperature is MOCASSIN's thermal balance with 3D-PDR's cooling, not
    the level model's. The colder gas also explains the deep 17.0 um
    (ortho J = 3) at 0.4-0.8x.
  - **N(0,4) is 2.2-2.5x Cloudy's,** which is the 12.28 um excess. J = 4
    lies 1,682 K up, so in gas below 100 K it is populated by the UV
    cascade and formation, not by collisions. H-005's slab, same physics
    and same Cloudy conventions except the damping width, gave N(0,4)
    3.0x Cloudy's from the damping width alone (Cloudy's lines damped by
    A_ul, the model's by the upper level's whole decay rate). That is the
    leading hypothesis; it is not tested on pn150k. *(Corrected
    2026-10-03, H-008: the 3.0 was H-005's model / Cloudy before overlap,
    with several choices differing at once, not the damping width alone.
    Measured alone in H-008, the width moves N(0,4) by 3.3x in the slab
    and 2.5-3.9x on pn150k, and the hypothesis holds for 12.28 um, but
    the width moves every pumped line about as much.)* A second candidate,
    discarded: the colliders (95% para-H2 here, 77% in Cloudy). Wan et
    al.'s J = 4 -> 2 rate at 30-50 K is 5.5-5.9e-14 cm^3 s^-1 for both
    (coll_rates_H2{ortho,para}_ORNL.dat), so at n(H2) ~ 400 cm^-3 the
    collisions take 2e-11 s^-1 against J = 4's A of 2.8e-9 s^-1: J = 4 is
    emptied by its own decay, whoever collides.

**The levels' Solomon rate against the chemistry's** (median per radial
bin): 3.0-3.3 in the ionized gas (12-16 kK), 2.3-2.6 at N(H2) < 1e15,
1.4 at ~1e17, 0.9-1.2 at 1e18-2e19, 0.5-0.8 deeper. The same pattern as
hiipdr; the unshielded ratio is larger here, where both the star and the
ionized gas are hotter (the two not separated).

**Cost.** Over the four sweeps, 39,476 rank-seconds are timed: overlap
53%, solution 25%, shielding 17%, escape 3%, sites 1%. The level model's
wall time is 52,300 rank-seconds, so a quarter of it is outside the timed
parts: ranks waiting at the reduction for the slowest one, and the field
set-up. Overlap is the place to make it cheaper.

### Resolution

A hiipdr cell at 21^3 is 1 pc; its own H2 column where the molecule turns
on is 1e14-1e18 cm^-2, the whole range over which the pumping lines go
from thin to damped. The level model's answer there depends on how the
cell's own column is treated, by the 4.6x above. The shielding average
through a cell is exact for a uniform cell; these cells are not uniform.
The 21^3 / 31^3 / 41^3 series measures how much this matters
(`runs/h007-full-hii{21,31,41}`, production's d381 hiipdr input at each
size, 11 iterations, 14 ranks):

| grid | active cells | Hbeta [1e36 erg/s] | 1-0 S(1) [1e33 erg/s] | 1-0 S(1) / Hbeta | 0-0 S(0) [1e33] | 0-0 S(1) [1e33] | sweeps | level model [s] | run |
|---|---|---|---|---|---|---|---|---|---|
| 21^3 | 4,661 | 8.582 | 6.22 | 7.25e-4 | 2.08 | 2.90 | 4 | 286 | 10 min |
| 31^3 | 15,204 | 9.296 | 8.38 | 9.02e-4 | 2.67 | 4.09 | 5 | 1,073 | 34 min |
| 41^3 | 35,377 | 8.802 | 8.64 | 9.81e-4 | 2.75 | 4.34 | 5 | 3,544 | 1 h 47 min |

**The line luminosities converge:** 21 -> 31 raises 1-0 S(1) by 35%,
31 -> 41 by 3.0% (0-0 S(0) +28% then +3.1%; 0-0 S(1) +41% then +6.3%).
1-0 S(1)/Hbeta moves more, +24% then +8.8%, because Hbeta itself moves
by +8.3% then -5.3% with the grid; that is MOCASSIN's ionized gas, not
the level model.

**The profile does not converge.** Shell by shell (1 pc shells), the
H2 in the transition keeps rising with resolution, and its emission per
molecule falls to compensate:

| shell [pc] | 31/21: 1-0 S(1) | H2 | per molecule | 41/31: 1-0 S(1) | H2 | per molecule |
|---|---|---|---|---|---|---|
| 4-5 | 0.90 | 0.71 | 1.27 | 1.19 | 1.32 | 0.90 |
| 5-6 | 1.22 | 1.00 | 1.22 | 1.09 | 2.05 | 0.53 |
| 6-7 | 1.75 | 2.65 | 0.66 | 1.08 | 3.60 | 0.30 |
| 7-8 | 1.74 | 2.18 | 0.80 | 1.06 | 2.36 | 0.45 |
| 8-9 | 1.34 | 1.34 | 1.00 | 1.00 | 2.15 | 0.47 |
| 9-10 | 1.33 | 1.29 | 1.03 | 0.81 | 1.31 | 0.62 |
| 10-11 | 1.04 | 1.05 | 0.99 | 0.82 | 1.21 | 0.68 |
| 11-12 | 0.98 | 1.05 | 0.93 | 0.71 | 0.99 | 0.71 |

The H2 that moves is the chemistry's: the self-shielding front sharpens
as its cells shrink, and the H2 at 5-9 pc grows 2-3.6x from 31 to 41.
The 1-0 S(1) of a shell follows the pumping in it (the pumping-weighted
ratio tracks the luminosity ratio to a few per cent at 21 -> 31), and
the total follows the number of Lyman-Werner photons the H2 absorbs.
Once the front absorbs most of them, the total depends only weakly on
where it sits. That reading predicts that the totals stay converged and
the profile goes on moving until the front is resolved. It has not been
tested beyond 41^3, which is the largest grid that fits at 14 ranks.

At 41^3, 50% of 1-0 S(1) is from cells behind less than 1e16 cm^-2 of
H2 (64% at 21^3, 55% at 31^3); 98.9% is from gas below 200 K.

### Observations, not chased

  - **Warm restarts with `pdrStartIter 1` are not a faithful test bed.**
    The first tests restarted d381-hii21 for one iteration with
    pdrStartIter set to 1. The outer cloud's n(H2) came out at 0.03-0.5
    where the full run has 49 cm^-3: the chemistry appears to be re-seeded
    without molecules at the PDR's first iteration. Likely my change of
    pdrStartIter rather than a defect of mocassinWarm; not diagnosed.
    Full runs are used instead.
  - Production's d381-hii21 was run at np = 2; this one at 14. Hbeta
    agrees to 0.02% and CO 1-0 to 0.5%; CO 6-5 differs by 46%.

### Not yet known

  - **The 12.28 um excess on pn150k** (N(0,4) 2.2-2.5x Cloudy's at every
    depth): whether the damping width accounts for it, as in H-005's slab.
    The test is the level model run with Cloudy's width (A_ul) on the same
    model.
  - **The pumping layer**: 2.12 and 17.0 um are 1.5-4.7x Cloudy's where H2
    turns on. Geometry (3D cells against a 1D march), the diffuse field and
    the chemistry's H2 profile all differ there; none of them is isolated.
  - **The shielded gas's temperature** (15-20 K below Cloudy's on pn150k,
    and with it ortho/para 5-8x lower) is the coupled model's thermal
    balance; the level model only inherits it.
  - **Cost**: overlap is 53% of the timed work on pn150k and a quarter of
    the wall time is outside the timed parts (waiting at the reduction).
  - **The profile at resolution**: hiipdr's line totals move 3-6% from
    31^3 to 41^3, but the H2 in the transition still grows 2-3.6x per
    shell. Where the line comes from is not converged at 41^3.
  - Formation by routes other than grains (H2+ + H, H-) is not
    distributed over levels; cells with no grain formation would take a
    Boltzmann distribution (none in this model).
  - H2 inside the ionized gas (T ~ 9,000 K): the collision tables are
    held at their ends, and electrons are not colliders yet.
  - Dust extinction of the H2 lines on their way out is not applied.
  - Plane-parallel models, multiple grids, the 1D build.
  - ~~Cost on a 35k-cell model (estimated ~10 min a sweep at 14 ranks).~~
    Measured: 13-20 min a sweep on pn150k (above).

### Status

Done (2026-10-02). Stage A's level model runs inside MOCASSIN on the
finished model and writes its lines; pn150k is compared with Cloudy and
hiipdr's line totals converge with resolution. All four flavours,
mocassinOutput, mocassinPlot, h2Test and h2Slab build. Not pushed. The findings
that need work (the 12.28 um excess, the pumping layer, the cost) are
above; nothing here feeds back into the chemistry (stage B).

## H-008 - The damping width, alone, on pn150k and the slab (2026-10-03)

The user: "proceed" (to H-007's next step: the level model on pn150k with
Cloudy's damping width, to test the hypothesis for the 12.28 um excess).

### The test

One line of `h2LineParams` changed, as a diagnostic, not committed:

    -      a = (h2uAtot(h2tU(i)) + h2uDiss(h2tU(i)))*lam/(4._dp*pi*b)
    +      a = h2tA(i)*lam/(4._dp*pi*b)

`h2LineParams` is the only place the width is formed. It feeds each line's
own shielding (`h2LineShield`), the overlap (`h2LineOverlap`), the escape
(`h2LineEscape`) and the shielding of the diffuse sites' histograms in
`pdr_mod`, so the test changes the width everywhere and nothing else.
Built into `runs/h008-aul-pn41/mocassin.h008` and the slab's
`h2Slab.aul`; the source was then restored and all four flavours,
mocassinOutput, mocassinPlot, h2Test and h2Slab rebuilt from it.

With A_ul the cold-gas lines with A below ~6e3 s^-1 have a below the
shielding table's edge (1e-7) and take the edge. They are thick only up to
tau0 ~ 300, where a tau0 < 3e-5 and the wings carry less than 1% of the
equivalent width, so the clamp does not matter.

**The two pn150k runs are identical outside the level model.** At the same
input and the same number of ranks, every output file of `runs/h008-aul-pn41`
other than lineFluxH2.out, h2Cells.out and h2Pop.bin is byte-identical to
H-007's `runs/h007-full-pn41` (summary.out apart from its timestamps).
MOCASSIN's Monte Carlo is reproducible at fixed np, so this comparison
carries no Monte Carlo scatter. (CLAUDE.md's "two runs of the same fixture
differ" holds across np, as d381-hii21 at np = 2 against 14 did, H-007.)

The run took 1 h 07 min; the level model 2,265 s in 4 sweeps (H-007's
3,736 s): overlap 10,449 rank-seconds (21,108), shielding 4,831 (6,672),
solution 7,995 (9,793). Narrower wings reach fewer other lines.

### pn150k

`tools/h008_compare.py runs/h007-full-pn41 runs/h008-aul-pn41 --cloudy
.../d389-cloudy-h2s/150k --rin 1.0e16`:

| line / Hbeta | the model's width (H-007) | Cloudy's width | Cloudy | model's / Cloudy | Cloudy's width / Cloudy | Cloudy's width / model's |
|---|---|---|---|---|---|---|
| 1-0 S(1) 2.12 um | 1.062e-3 | 4.95e-4 | 9.45e-4 | 1.12 | 0.52 | 0.47 |
| 0-0 S(0) 28.2 um | 1.44e-4 | 3.94e-5 | 1.69e-4 | 0.85 | 0.23 | 0.27 |
| 0-0 S(1) 17.0 um | 5.67e-4 | 1.71e-4 | 5.48e-4 | 1.03 | 0.31 | 0.30 |
| 0-0 S(2) 12.28 um | 1.087e-3 | 2.86e-4 | 4.59e-4 | 2.37 | 0.62 | 0.26 |

The pumping summed over the H2 falls to 0.38 and the levels' Solomon rate
to 0.40. 2-1 S(1)/1-0 S(1) stays fluorescent (0.51).

**Where the width matters**, by N(H2) to the cell (the share is of the
2.12 um line in H-007's run; the rest is Cloudy's width over the model's):

| N(H2) to the cell [cm^-2] | share of 2.12 um | 2.12 | 28.2 | 17.0 | 12.28 |
|---|---|---|---|---|---|
| < 1e14 | 10.5% | 1.00 | 1.00 | 1.00 | 1.00 |
| 1e14-1e16 | 19.5% | 0.85 | 0.78 | 0.76 | 0.84 |
| 1e16-1e17 | 8.6% | 0.26 | 0.40 | 0.29 | 0.30 |
| 1e17-1e18 | 12.8% | 0.20 | 0.27 | 0.20 | 0.18 |
| 1e18-1e19 | 22.6% | 0.25 | 0.25 | 0.23 | 0.21 |
| 1e19-1e20 | 20.7% | 0.34 | 0.27 | 0.30 | 0.25 |
| > 1e20 | 5.3% | 0.41 | 0.28 | 0.34 | 0.27 |

Thin lines do not care; behind 1e16 cm^-2 the pumping is in the damping
wings, where the equivalent width goes as sqrt(a), and the upper levels'
total decay rate is 20x the line's A in the median (H-005): sqrt(1/20) =
0.22. Measured, 0.18-0.41.

Per radial shell, luminosity over Cloudy's (the model's width | Cloudy's):

| shell [pc] | 2.12 um | 28.2 um | 17.0 um | 12.28 um |
|---|---|---|---|---|
| 0.17-0.19 | 2.54 / 2.49 | 3.08 / 3.04 | 4.58 / 4.45 | 2.39 / 2.36 |
| 0.19-0.21 | 1.80 / 1.30 | 1.43 / 1.12 | 3.61 / 2.56 | 2.07 / 1.65 |
| 0.21-0.23 | 1.60 / 0.43 | 0.83 / 0.32 | 2.86 / 0.82 | 2.76 / 0.82 |
| 0.23-0.26 | 1.45 / 0.30 | 0.95 / 0.25 | 2.02 / 0.40 | 2.57 / 0.47 |
| 0.26-0.30 | 1.22 / 0.30 | 0.97 / 0.24 | 1.37 / 0.31 | 2.29 / 0.47 |
| 0.30-0.35 | 0.96 / 0.29 | 0.83 / 0.21 | 1.04 / 0.28 | 2.48 / 0.58 |
| 0.35-0.40 | 0.72 / 0.25 | 0.65 / 0.17 | 0.81 / 0.25 | 2.56 / 0.65 |
| 0.40-0.50 | 0.49 / 0.19 | 0.69 / 0.19 | 0.58 / 0.19 | 2.38 / 0.63 |
| 0.50-0.60 | 0.34 / 0.14 | 1.42 / 0.39 | 0.36 / 0.13 | 1.88 / 0.51 |

Level columns along the three axes (log N, x / y / z), and Cloudy's:

| | the model's width | Cloudy's width | Cloudy |
|---|---|---|---|
| ortho / para | 0.037 / 0.057 / 0.044 | 0.034 / 0.054 / 0.041 | 0.306 |
| v=0 J=2 | 17.10 / 17.46 / 17.16 | 16.47 / 17.35 / 16.59 | 17.20 |
| v=0 J=3 | 16.37 / 16.87 / 16.47 | 15.83 / 16.77 / 15.98 | 16.30 |
| v=0 J=4 | 15.66 / 15.67 / 15.73 | 15.07 / 15.28 / 15.18 | 15.32 |
| v=1 J=3 | 13.05 / 13.17 / 13.13 | 12.80 / 12.95 / 12.90 | 12.97 |

With Cloudy's width, 64% of 2.12 um is from gas below 200 K and 32% from
200-3,000 K (H-007: 83% and 15%; Cloudy: 92% and 7%): the cold, shielded
part falls and the thin warm front does not.

### The slab, with the same single change

H-005's slab (100 K, n_H 1e4, 100 Habing), the model as of H-006 (with
overlap), marched with `h2Slab.aul` in voigt mode: only the width differs
from the model's own march (`voigt.cols`); the Cloudy-like march
(`federman.cols`, Federman fit, own-A width, no averaging through the
zone, no overlap of ours) is unchanged.

| / Cloudy | the model | the model, Cloudy's width | Cloudy-like march |
|---|---|---|---|
| N(H2*), E > 4100 cm^-1 | 1.63 | 0.60 | 0.73 |
| v >= 1 levels, median (range) | 1.66 (1.25-2.77) | 0.62 (0.51-0.75) | 0.74 (0.60-0.90) |
| N(0,4) | 1.95 | 0.58 | 0.76 |
| N(0,5), N(0,7) | 1.62, 1.53 | 0.54, 0.53 | 0.67, 0.63 |
| N(1,3) | 1.70 | 0.64 | 0.80 |
| N(0,0-2) | 1.00 | 1.00 | 1.00 |

The width alone moves the excited levels by 2.5-3.3x here (N(0,4) 3.3x).

### What it means

  1. **The hypothesis holds for 12.28 um.** With Cloudy's width, N(0,4) is
     0.56-0.91x Cloudy's along the axes and the line 0.62x; the uniform
     2.4x excess of H-007 is gone.
  2. **But the width moves every pumped line about as much** (2.1-3.8x on
     the totals), so with the same width as Cloudy all four lines are
     below Cloudy's, by 0.23-0.62. H-007's agreement of three lines was two
     factors of 2-4 in opposite directions: the wider line raises ours, and
     something else lowers it. The 12.28 um line stood out only because it
     has less of the something else.
  3. **The model keeps its width.** The natural width of a line is the
     upper level's total decay rate, here sum A + dissociation. Cloudy
     itself uses the upper level's lifetime for its database species
     (`cont_createpointers.cpp:481`), its iso-sequences (`iso_create.cpp`
     485, 1445) and its UTA lines (radiative plus autoionization,
     `atmdat_readin.cpp:1234`); its H2 alone takes the line's own A
     (`mole_h2_create.cpp:630`), with no comment on why. The 2-4x is a
     difference to report between the codes, not one to close.
  4. **What remains**, with the widths equal: 0.52 (2.12 um), 0.62
     (12.28), 0.31 (17.0), 0.23 (28.2). Candidates, none isolated:
       - the closure: for the same rates Cloudy's excited populations are
         1.3-1.7x our closed solution's (H-004, H-005); in the slab, the
         model with Cloudy's width sits at 0.60 of Cloudy, close to
         pn150k's 0.52-0.62 for the two lines fed by pumping alone;
       - the gas: the rotational lines fall further (0.23-0.31), and they
         are the ones with a thermal part and an ortho/para dependence;
         our shielded gas is 15-20 K colder (H-007);
       - the H2 at the front: our n(H2) is 0.4-0.5x Cloudy's at
         0.21-0.30 pc (H-007), where the cold-gas pumping starts.

### Not yet known

  - Which of the three remaining candidates sets the 0.23-0.62. The closure
    can be tested on pn150k the way H-004 tested it in isolation (the
    model's rates through Cloudy's scheme).
  - Why the y axis's J = 2 and J = 3 columns sit 0.8-0.9 dex above the x
    and z axes' with Cloudy's width (0.3-0.5 dex with the model's): one
    axis is a single line of cells; not looked at.
  - Whether Cloudy's H2 width is a deliberate choice: the source does not
    say; not asked.

### Status

Done. The test is in the log, not in the code; the model keeps the upper
level's total decay rate as each line's width. `tools/h008_compare.py`
compares two runs of a model with each other and with Cloudy.

## H-009 - Cloudy's closure on pn150k, and the ortho/para split (2026-10-03)

The user: "proceed" (H-008's next step: the closure test on pn150k, the
model's rates through Cloudy's scheme as H-004 did for one-zone models).

### The test

A diagnostic patch to `h2Solve`, not committed to the code but kept as
`tools/patches/h009_cloudy_closure.patch` (applies to dd9f753 and later):
`balanceCloudy` replaces the closure. As H-004's check D:
  - a formation source fixed in advance, phi times F, F the destruction
    rate per H2 of the populations handed in (the previous iteration's);
  - the H2g Solomon rate of those populations added again as a uniform
    sink on the 9 levels below 4100 cm^-1 (Cloudy's "sink_left");
  - no sum rule: the 70 lowest levels solved together, the levels above
    with all their input scaled by the same factor f as the source, and f
    fixed so that the populations add up to 1.

**Validated first on H-004's 16 one-zone models** (h2Test, iterated four
times from zero for the validation only):

| | median abs(log10) of populations / Cloudy's | f |
|---|---|---|
| our closure (H-004 check C) | 0.035-0.104 at 1-100 Habing | - |
| check D (Python, H-004) | 0.002-0.040 | 1.001-1.086 |
| this patch | 0.003-0.032 | 1.002-1.082 |

Two defects on the way, both in the test, not the model: a plain secant on
f jumped across the pole of sum(n)(f) (beyond the root the system turns
singular and the sum changes sign) and fell back to our closure in 6 of
the 16 models; it now steps up from f = 1 as check D scans, halving the
step where populations turn negative, and refines in the bracket
(Illinois). And h2Test hands each case the previous case's populations,
so the patch first took F and the H2g rate from the wrong model; in a
MOCASSIN run they are the same cell's previous iteration.

**What F leaves out.** In the emulation the formation is the levels'
Solomon rate. Our chemistry's budget (`tools/d356_channels.py` on the
run's sampled cells) supports that: photodissociation is 93-100% of H2
destruction out to 0.43 pc, 83% at 0.47 and 67% at 0.60 pc. Cloudy's own
pn150k (`150k.H2de`) is different: beyond 0.21 pc photodissociation is
25-69%, and H2 + Cl+ -> HCl+ (17-28%), H2 + HCl+ -> H2Cl+ (up to 20%),
H2 + O+ -> OH+ (2-8%) and cosmic rays (up to 9%) take the rest. Our
33-species network has no chlorine. Cloudy's levels therefore see a larger
uniform sink and a larger formation source deep than this emulation
gives; that part of its closure is not emulated.

### The runs

`runs/h009-aulcl-pn41`: Cloudy's width (H-008's patch) and Cloudy's
closure together. `runs/h009-cl-pn41`: Cloudy's closure alone, with the
model's width (queued behind it). Both byte-identical to H-007's run
outside the level model, as in H-008.

Cost: the search for f takes ~25 linear solves per call. The level model
took 14,561 s in 4 sweeps (H-008's 2,265 s); the solution step is
25,000-28,600 rank-seconds a sweep against ~2,000. The whole run took
4 h 30 min.

### Cloudy's closure, with Cloudy's width

| line / Hbeta | Cloudy's width (H-008) | + Cloudy's closure | Cloudy | / Cloudy, H-008 | / Cloudy, now | closure's factor |
|---|---|---|---|---|---|---|
| 1-0 S(1) 2.12 um | 4.95e-4 | 5.96e-4 | 9.45e-4 | 0.52 | 0.63 | 1.20 |
| 0-0 S(0) 28.2 um | 3.94e-5 | 4.59e-5 | 1.69e-4 | 0.23 | 0.27 | 1.17 |
| 0-0 S(1) 17.0 um | 1.71e-4 | 2.03e-4 | 5.48e-4 | 0.31 | 0.37 | 1.19 |
| 0-0 S(2) 12.28 um | 2.86e-4 | 3.52e-4 | 4.59e-4 | 0.62 | 0.77 | 1.23 |

The closure raises everything by about the same 1.2 (H-004's unshielded f
was 1.06-1.11, H-005's shielded slab ~1.37). Per radial shell the rise is
largest at the front (1.14-1.6 at 0.17-0.21 pc, where the lines are now
1.7-5x Cloudy's) and 1.08-1.29 behind it; the shielded shells stay at
0.14-0.77 of Cloudy's.

### The ortho/para split

The four lines of H-007 are three ortho and one para. Cloudy's
"save lines" file has hundreds of H2 lines; `tools/h009_lines.py` matches
its 40 strongest to ours (air to vacuum, 2e-4) and divides each code's by
its own Hbeta. (Cloudy's file holds the intrinsic block first and the
emergent one, with dust extinction, second; the intrinsic is used. Its
2.12 um there is 1.005e-3 Hbeta, 6% above the 9.45e-4 from integrating its
emissivities: two integrations of Cloudy's own sphere.)

Median of ours / Cloudy's, by the upper level's v and spin:

| upper level | lines | the model (H-007) | Cloudy's width (H-008) | Cloudy's width and closure |
|---|---|---|---|---|
| v = 0, ortho | 6 | 0.86 | 0.34 | 0.42 |
| v = 0, para | 3 | 1.63 | 0.50 | 0.63 |
| v = 1, ortho | 8 | 1.05 | 0.48 | 0.58 |
| v = 1, para | 5 | 2.63 | 0.84 | 0.99 |
| v >= 2, ortho | 12 | 1.00 | 0.44 | 0.53 |
| v >= 2, para | 6 | 2.54 | 0.79 | 0.92 |

Line by line with both of Cloudy's conventions, the 11 vibrational para
lines are 0.85-1.03 of Cloudy's and the 20 vibrational ortho lines
0.49-0.68; within each group the spread is small.

**What it means.** With the same line width and the same closure as
Cloudy, the fluorescence of para-H2 agrees with Cloudy's to 0-15%, from
v = 1 to v = 5. What is left in the pumped lines is the spin: ortho lines
are 0.55-0.6 of para lines relative to Cloudy, at every v. Radiative
pumping and cascades keep the spin, so that is the ortho/para ratio of the
pumped gas, and H-007 found it lower here because the shielded gas is
15-20 K colder (both codes near thermal at their own temperature). The
rotational v = 0 lines are lower still (0.42 and 0.63), as they carry a
thermal part from that colder gas as well.

So H-007's 1-0 S(1) at 1.06x Cloudy's (on this file) is the product of
the width, x2.1 (ours physical); the closure, x1/1.2 (Cloudy's
convention); the ortho fraction of the gas, x~0.55-0.6 (the coupled
model's temperature); and what remains, ~1.0. The para lines, which do
not have the third factor, were 2.5-2.6x Cloudy's.

**The width's factor depends on the spin.** The model's width over
Cloudy's (medians of the same 40 lines): v = 1 ortho 2.19, para 3.15;
v >= 2 ortho 2.27, para 3.22; v = 0 ortho 2.51, para 3.26. Para pumping
starts mostly from J = 0, behind ~3e20 cm^-2, deep in the damping wings
where the width counts most; our ortho J = 1 column is 20x smaller
(19.1 against 20.5 dex). So the clean split above, ortho 0.55-0.6 of
para relative to Cloudy, is with Cloudy's width; with the model's width
it is 0.40, the gas's ortho/para and the width together.

### Not yet known

  - Whether the ortho deficit is the gas temperature alone, or also the
    ortho-para conversion (H+ and H exchange, grain surfaces): both codes
    are near thermal, which points to the temperature, but this is not a
    separate test.
  - Cloudy's extra destruction and formation from chlorine and O+
    chemistry in the shielded gas: not emulated, and our network has no
    chlorine.

### The closure alone, and the four runs together

`runs/h009-cl-pn41` (Cloudy's closure, the model's width): 3 h 57 min,
level model 12,303 s in 4 sweeps, no fall-backs. Each line / Hbeta over
Cloudy's (its emissivities integrated, as H-007):

| | 2.12 um | 28.2 um | 17.0 um | 12.28 um |
|---|---|---|---|---|
| the model (H-007) | 1.12 | 0.85 | 1.03 | 2.37 |
| Cloudy's closure | 1.34 | 0.99 | 1.22 | 2.86 |
| Cloudy's width (H-008) | 0.52 | 0.23 | 0.31 | 0.62 |
| Cloudy's width and closure | 0.63 | 0.27 | 0.37 | 0.77 |

The closure's factor is 1.17-1.21 with the model's width and 1.17-1.23
with Cloudy's; the width's is 0.47, 0.27, 0.30, 0.26 with our closure and
0.47, 0.27, 0.30, 0.27 with Cloudy's. The two choices act independently
to 1-2%. By spin (40 lines, medians, v = 1): ortho 1.05 -> 1.24, para
2.63 -> 3.04 with the closure alone.

`tools/h009_lines.py --fig`: ours/Cloudy per line against the upper
level's v, ortho and para, one panel per run.

### Status

Done (2026-10-03). Nothing in the code changes: the model keeps its width
and its closure. Between the codes, on pn150k: the width (x2-3.3, ours
physical), the closure (x1.2, Cloudy's convention) and the gas's
ortho/para (ortho lines 0.55-0.6 of para lines, the coupled model's
colder shielded gas). Once the first two are equal, para-H2 fluorescence
agrees with Cloudy's to 0-15%. The tree is rebuilt from the committed
source.

## H-010 - Cloudy's small H2 model: no lines; what Cloudy does for speed (2026-10-03)

The user: "lets look at Cloudy simple H2 model for some clues. Does it
calculate line intensities? Can we use it instead of the full model to
make it faster?"

### What the small model is (Cloudy c25.00 source and Hazy)

The default without `database H2`, the "three-level model" of TH85,
Burton et al. 1990 and Draine & Bertoldi 1996 as extended by Elwert et
al. (2005, IAU Symp. 235): H2g, one excited pseudo-level H2*, and
dissociation.
  - Solomon rates of H2g and H2* from fitting formulas in log G0 and the
    total N(H2) (`mole_reactions.cpp` 3910-4010); H2g -> H2* at a
    G0-dependent multiple of the Solomon rate.
  - H2* decays at a fixed A = 2e-7 s^-1 (`h2s_sp_decay`; the large
    model's average A when that is on).
  - De-excitation heating from a fit with factors in n_H and G0
    (`mole_drive.cpp` 285); rotational cooling from the Glover & Abel
    2008 function times n(H2) (`cool_eval.cpp` 255).
  - **No lines.** `H2_LinesAdd` returns at once when the large model is
    off (`mole_h2_io.cpp` 47); Hazy: H2 lines appear in the output only
    with the large model.

**Not usable here.** It has no line spectrum, and its rates are fits in
G0 and n_H with shielding by total N(H2), standing in for what MOCASSIN
computes (the field in each line's bin, 3D level columns): what
CLAUDE.md excludes. Our chemistry's Federman-based rate is already such
an approximation, and replacing it is stage B's point.

### What Cloudy's large model does for speed, and whether it applies

  - **The lowest levels by matrix, the rest by back-substitution** from
    the top down (`database H2 matrix`; 70 levels in H-004's models). On
    pn150k a median H2 cell (2n(H2)/n_H > 1e-4) has 10 levels above
    1e-8, 80 above 1e-10, 239 above 1e-12: most of our 302 x 302 dense
    solve (25% of the timed work) is on negligible levels. Applicable;
    to be checked against the full solve.
  - **The large model only where H2/H > 1e-8** (`database H2 limit`,
    TH85 expressions below): 0.8% of pn150k's cells (1.7% below 1e-6).
    No gain, and a gate.
  - **Overlap from the summed opacity at each line's centre** on its
    continuum mesh: cheap, but it moves pump rates by 1-6% where the
    exact effect is 14-35% (H-006). Not adoptable as it is; building the
    summed line opacity once per path on a grid and reading our six
    quadrature points from it could replace the per-line sums over
    neighbours.

The cost on pn150k is overlap 53%, solution 25%, shielding 17% (H-007).
None of the small model's simplifications touches the overlap; reusing it
across sweeps (it is recomputed each sweep while the columns barely move
after the second) is the larger saving.

### Status

Discussion; no code. The speed work, when taken up: warm start, overlap
reuse, matrix plus back-substitution, load balance by measured cost, each
checked against H-007 byte for byte where the physics is unchanged and to
the stated tolerance where it is not.

## H-011 - The level model made faster (2026-10-03)

The user: "proceed" (to H-010's next step: the speed work, warm start
excepted, which belongs to stage B).

### Where the time went

Timers added to every part of `solveCell`, to the star columns and to the
reduction, with each rank's time in the cell loop (they stay: the log now
prints three timing lines a sweep). hiipdr 21^3, H-007's code
(`runs/h011-prof-hii21`), per sweep in rank-seconds:

| | sweep 1 | sweep 2 | sweep 3 | sweep 4 |
|---|---|---|---|---|
| overlap | 196 | 309 | 284 | 278 |
| solution | 299 | 263 | 254 | 253 |
| shielding | 56 | 85 | 77 | 75 |
| escape, sites | 15 | 32 | 29 | 29 |
| field, formation, after the solution, star columns | 3.5 | 4.0 | 3.1 | 3.0 |
| waiting at the reduction | 249 | 404 | 388 | 379 |
| cell loop per rank, min / max [s] | 25 / 58 | 28 / 78 | 26 / 74 | 25 / 73 |

A third of the wall time was ranks waiting. **The cause is the machine:**
the i7-14700 has 8 performance cores (5.3-5.4 GHz) and 12 efficiency
cores (4.2 GHz); 14 ranks run on both, and a rank on an efficiency core
takes about twice as long over the same cells. The round-robin cell
assignment cannot see that, nor can any static one: a cell's cost
depends on the core.

### What changed

  1. **Dynamic scheduling.** The ranks take cells one at a time from a
     shared counter (MPI-3 `MPI_Fetch_and_op` on a window on rank 0),
     the dearest of the last sweep first and the first sweep in a fixed
     shuffled order; a faster core simply takes more. A cell's result
     does not depend on its rank (no random numbers, no rank state that
     changes a result), so the outputs do not change. Two traps, measured
     on a synthetic test (2,000 items of ~4 ms, 14 ranks): a window on
     the program's memory (`MPI_Win_create`) waits for rank 0 to enter
     MPI, 2.03 s, worse than the static deal's 1.73 s; a window MPI
     allocates (`MPI_Win_allocate`) is an atomic in shared memory, 1.10 s.
     The first version used the former and was slower than the static
     deal it replaced (238 s against 184 s). Open MPI 5.0.10 here warns
     that its UCX one-sided component failed and falls back; `--mca osc
     ^ucx` keeps the warning out of the log (`runs/h011-*.sh`).
  2. **lineOverlap, the same sums reorganised** (overlap factors within
     1.2e-15 of the old ones at every column tested): the shading lines
     also in two lists of their own, long and short, so that each
     exclusion window is a contiguous range instead of a test per term;
     the long lines' wings, now one coefficient over the distance
     squared, summed without branches in four partial sums; the thin
     lines taken in wavenumber order, so that their windows (all centred
     on the line, all widening with it) are followed by pointers instead
     of six binary searches each, and neighbouring lines touch
     neighbouring memory. Bench (`h011` scratch, columns cumulated along
     pn150k's x axis):

     | N(H2) [cm^-2] | 4.7e14 | 7e16 | 1e18 | 1e19 | 1e20 | 3e20 | 9e20 | 3e21 |
     |---|---|---|---|---|---|---|---|---|
     | ms per call, H-007 | 5.2 | 9.5 | 14.8 | 20.3 | 23.6 | 25.6 | 38.1 | 55.1 |
     | ms per call, now | 2.7 | 5.1 | 6.7 | 8.5 | 9.6 | 10.3 | 15.8 | 23.9 |

  3. **The solution** (populations byte-identical): `h2CollRad` keeps the
     rate coefficients and Boltzmann factors of its last temperature, as
     a cell iterates at one T (3.6 -> 0.37 ms); `gaussSolve` eliminates a
     column at a time, in memory order, each element getting the same
     operations as row by row (6.2 -> 2.0 ms). One solution 10.8 -> 3.4
     ms.
  4. **Shielding lookups** (bit-identical): the direct path's shielding
     prepared once per cell (`h2LineShieldPrep`: tau0, W(tau0) and the
     damping's place in the table) and evaluated per pass for the cell's
     own column (`h2LineShieldEval`); the damping's place computed once
     per line for the sites' histogram and the twelve escape directions.
  5. **No floor on a cell's passes.** The ortho/para loop stopped only
     after three solutions; now when the colliding ortho fraction moves
     less than 1e-4, so a cell settled in the last sweep takes one
     (1.2-1.7 solutions a cell instead of 3.0). This one changes numbers:
     over hiipdr 21^3's 4,104 lines, median 1.2e-5, at most 6.6e-5.

### Tried and dropped

  - **The long lines' far wings from a grid** (10 cm^-1, tapered in from
    100 to 200 cm^-1, cubic convolution, the near ones summed one by
    one): an approximation, with errors up to 4e-4 in the overlap factor
    (more than the 1e-5 estimated), and no faster once item 2 had made
    the direct sum cheap. Removed.
  - **h2_mod at -O3 -march=native**: up to 15-20% on the solution and 4%
    on the overlap, measured under contention, so not established; the
    portable -O2 build is kept.
  - perf was not available (kernel setting); the profile is timers.

### Results

**hiipdr 21^3**, each step a full run (`runs/h011-v*-hii21`):

| | level model [s] | outputs against H-007 |
|---|---|---|
| H-007's code, with timers | 283 | byte-identical |
| + overlap reorganised, solution cached, static deal by cost | 184 | lines equal to all printed digits |
| + shared counter on a program-memory window | 238 | the same |
| + shared counter on an MPI-allocated window | 113 | the same |
| + prepared shielding | 118 (a benchmark ran alongside) | the same |
| + thin lines in wavenumber order | 99 | lineFluxH2.out and h2Pop.bin byte-identical |
| + no floor on a cell's passes | 71 | 4,104 lines: median 1.2e-5, max 6.6e-5 |

**pn150k 41^3** (`runs/h011-pn41`, against H-007's `runs/h007-full-pn41`):

| | H-007 | now |
|---|---|---|
| sweeps [s] | 763, 1170, 1005, 798 | 274, 412, 416, 372 |
| level model [s] | 3,736 | 1,474 |
| whole run | 1 h 37 min 34 s | 1 h 00 min 22 s |
| sweep 2, rank-seconds: overlap / shielding / solution / escape / sites | 6960 / 1986 / 2697 / 473 / 158 | 3026 / 1396 / 655 / 365 / 146 |
| solutions per cell, sweeps 1-4 | 3+ | 2.15, 1.57, 1.09, 1.04 |
| cell loop per rank, sweep 4, min / max [s] | - | 368 / 370 |

All 4,027 lines of lineFluxH2.out are within 2.5e-4 of H-007's (median
1e-5); grid0.out, lineFlux.out and temperature.out are byte-identical (the
Monte Carlo is untouched). The standalone drivers still reproduce their
references: h2Test's one-zone populations against Cloudy (H-004 check C,
median |dex| 0.003-0.104) and h2Slab's voigt march (level columns within
1e-6 of H-006's).

On pn150k the overlap is now 55% of the work, the sites' shielding
histogram 26%, the solution 12%, the escape 7%.

### Not yet known

  - **Enough for stage B?** Stage B calls the level model every Monte
    Carlo iteration from the last one's populations, so one or two
    sweeps, not four: ~7-14 min an iteration on pn150k, 1.3-2.5 h over
    eleven. The next costs: the overlap (one direct and up to three site
    groups a cell, each 10-25 ms at these columns) and the sites'
    shielding histogram (37 ms a cell on pn150k against 13 on hiipdr).
  - Whether lines with no field in their bin can skip the overlap (exact,
    as their shielding multiplies zero): not measured how many there are.
  - 14 ranks on 8 performance and 12 efficiency cores: whether more ranks
    would pay, now that a slow core no longer holds the others back, is
    a memory question (CLAUDE.md's 46k-cell limit at 14).

### Status

Done (2026-10-03). All four flavours, mocassinOutput, mocassinPlot,
h2Test and h2Slab build. Not pushed.

## H-012 - Stage B, step 1: the chemistry takes its H2 photodissociation rate from the level model (2026-10-03)

The user: "proceed" (to H-011's recommendation: stage B next).

### Design

Stage B is the level model becoming the physics, not a keyword (D-388's
rule for the branch): there is no switch between the two rates.

  - **Where it runs.** `iterateMC` calls `h2LevelModel(grid, 1)` every PDR
    iteration, after computeAVdust, mocassinToPDR and (on the first PDR
    iteration) seedMolecules, and before the PDR step: on this
    iteration's Monte Carlo field, the chemistry's n(H2) of the last
    iteration (or the seed) and the last Te. One sweep a call, from the
    last call's populations (Boltzmann only on the first call); the
    finished model gets sweeps to convergence (`h2LevelModel(grid, 12)`,
    as before). The coupled iteration is the Monte Carlo's own.
  - **What it hands over.** In pdrStep, after CALCULATE_REACTION_RATES and
    D-358's photoionization rates, the H2 photodissociation reaction
    (NRH2) takes the level model's Solomon rate per molecule for the cell
    (`grid%h2Sol`): the 302 levels, every pumping line shielded and
    overlapped on the cell's own direct and diffuse paths, instead of the
    network's single-line rate. CALC_HEATING reads the same RATE(NRH2),
    so the photodissociation and pumping heating use it too - with their
    fixed energies (0.4 eV, 9 x 2.2 eV) still 3D-PDR's: step 2.
  - **Every cell with gas is solved**, also one without H2: its rate per
    molecule is what the chemistry needs there (stage A skipped n(H2) = 0).
  - **The 1D build** has no site walk or line rays: its chemistry keeps the
    network's rate, and says so once. A model the level model does not
    handle (more than one grid, plane-parallel illumination) keeps it too,
    as h2LevelModel returns before allocating h2Sol.
  - What stays the chemistry's: n(H2) itself, and the H2 columns that
    shield CO and C (pdrColH2).

### hiipdr 21^3, stage B against stage A (11 iterations, PDR from 4)

`runs/h012-b1-hii21` against `runs/h011-v7-hii21` (`tools/h012_compare.py`):

| | stage A | stage B |
|---|---|---|
| x(H) + 2x(H2) + x(H+) - 1, all cells | -1.5e-7 .. +3.0e-8 | -1.5e-7 .. +3.0e-8 |
| 2x(H2) = 0.5 first at (each axis) | 10.69 pc | 9.72 pc |
| Hbeta [1e36 erg/s] | 8.58200 | 8.58324 |
| 1-0 S(1), 2-1 S(1) / Hbeta | 7.25e-4, 3.85e-4 | 7.77e-4, 4.11e-4 (1.07x) |
| 0-0 S(0), S(1), S(2) / Hbeta | 2.42, 3.38, 4.41e-4 | 3.04, 4.25, 5.47e-4 (1.24-1.26x) |
| run time | 6 min 34 s | 8 min 59 s |

Per shell (medians): where the levels' rate is below the chemistry's
(shielded gas, 0.5-0.6x, H-007) x(H2) is 1.3-2.5x higher at 7-10.5 pc;
at the unshielded edge (5.7 pc), where it is above, x(H2) is half. Te is
unchanged to 0.5 K in every shell. The front moves one cell (0.97 pc)
toward the star.

*Corrected 2026-10-04 (H-014).* These line ratios are the 21^3 grid's. With
both steps at 31^3 (`runs/h007-full-hii31` against `runs/h013-b2b-hii31`)
the lit edge, inside one 0.97 pc cell here, is resolved: it thins as on
pn150k, the vibrational lines fall to 0.82-0.83 of stage A's and the
rotational lines move by -8 to +3%, and the crossing moves 0.04 mag
toward Cloudy's (1.447 -> 1.407) where 21^3 gave 0.10.

The first call starts from Boltzmann populations on the seeded molecules
and gives 0-0 S(0) and S(1) of 7e36 and 8e37 erg/s (the seed's H2 at the
ionized gas's temperature); the second 1e36 and 3e35, the third 6e33 and
4e33, and from the fourth on 2-4e33.

### Does the coupled iteration converge? 11 against 16 iterations

The 11-iteration run's lines were still rising 3% an iteration at its end
(below), so both stages were rerun to 16 iterations, same input otherwise
(`runs/h012-it16-A`, `-B`; A with H-011's binary, B with this one). Each
run is byte-identical to its 11-iteration twin through iteration 11's
level-model call (MOCASSIN at fixed np), so the difference is the five
iterations alone.

| L [1e33 erg/s] | A, 11 it. | A, 16 it. | B, 11 it. | B, 16 it. |
|---|---|---|---|---|
| 1-0 S(1) | 6.219 | 6.167 (-0.8%) | 6.667 | 6.746 (+1.2%) |
| 2-1 S(1) | 3.302 | 3.277 (-0.8%) | 3.529 | 3.573 (+1.2%) |
| 0-0 S(0) | 2.078 | 2.074 (-0.2%) | 2.613 | 2.654 (+1.6%) |
| 0-0 S(1) | 2.903 | 2.824 (-2.7%) | 3.646 | 3.650 (+0.1%) |
| Hbeta [1e36 erg/s] | 8.58200 | 8.36656 (-2.5%) | 8.58324 | 8.36568 (-2.5%) |
| 2x(H2) = 0.5 first at, x/y/z [pc] | 10.69 (all) | 10.69, 10.69, 9.72 | 9.72 (all) | 10.69, 9.72, 8.75 |
| run time | 6 min 34 s | 8 min 08 s | 8 min 59 s | 12 min 05 s |

B over A at 16 iterations: 1-0 S(1) and 2-1 S(1) 1.09x, 0-0 S(0), S(1),
S(2) 1.27-1.29x (1.07x and 1.24-1.26x at 11). The sum rule is the same in
all four (-1.9e-7 .. +3.0e-8).

Stage B's 1-0 S(1), the call at the start of each iteration, iterations
4-16 [1e33 erg/s]: 10.72, 8.57, 7.34, 5.85, 5.67, 6.19, 6.37, 6.59 | 6.57,
6.67, 6.80, 6.88, 6.75; the finished model 6.75. 0-0 S(1) from iteration 9:
3.31, 3.41, 3.62 | 3.57, 3.62, 3.72, 3.82, 3.66; finished 3.65. After the
seed transient (iterations 4-8) the line climbs 2-4% an iteration to
iteration 11 and then moves by -0.3 to +1.9% and back by 2.0%: no
oscillation and no runaway; whether a slow climb remains under the
iteration-to-iteration scatter one run cannot say.

What this establishes:

  - **The coupling does not slow the convergence.** Five more iterations
    move B's lines by 0.1-1.6%, A's by 0.2-2.7%, and Hbeta by 2.5% in both.
    The 11-iteration hiipdr model (D-349's setting; the fixture keeps 22)
    is not converged to better than ~3% in its own ionized gas, as D-365
    found (L-40): the 3.47 pc shell (the H+/H front) goes from x(H) 0.39
    to 0.44 and Te 8690 to 8570 K in both stages alike. The H2 lines
    follow it.
  - **Stage B's effect is stable** to 0.02 in the ratio across the five
    iterations.
  - The front moves by one cell (0.97 pc) between the 11- and 16-iteration
    runs along one axis in A and along two in B (one out, one in): the
    transition is resolved by one or two cells (H-007's 21/31/41 series)
    and its position on this grid is a cell-quantised quantity.
  - Costs: B adds 2 min 25 s at 11 iterations and 3 min 57 s at 16: 18-20 s
    per call at 1.5 solutions per cell after the transient (30 s at the
    first), and the finished model needs 2 sweeps instead of A's 4.

### The rate handed over: the field's noise against the coupling's residual

h2LevelModel now says how far each call moves the Solomon rate the
chemistry has been using (median and 90th percentile of |new/old - 1| over
the cells with x(H2) >= 1e-6 and a rate before). The binary with it and
with step 2's groundwork (below) was rerun on h012-b1's input
(`runs/h012-b1c-hii21`): **every output byte-identical to h012-b1's**
except summary.out's clock times.

| call (iteration) | 5 | 6 | 7 | 8 | 9 | 10 | 11 | finished model |
|---|---|---|---|---|---|---|---|---|
| cells | 2859 | 2234 | 2021 | 1958 | 1957 | 1972 | 1971 | 2008 |
| median \|new/old - 1\| | 0.97 | 0.71 | 0.60 | 0.57 | 0.53 | 0.60 | 0.62 | **0.034** |
| 90th percentile | 25 | 8.5 | 2.7 | 2.2 | 6.0 | 2.9 | 4.4 | **0.11** |

The finished model's call reads the same Monte Carlo field as iteration
11's (both after iteration 11's transport), with the chemistry of iteration
11's PDR step in between: on a fixed field, the coupled rate moves by 3.4%
(median). Between iterations it moves by 50-60%: **the field's own noise,
not the coupling.** Each pumping line reads the field in its own frequency
bin, and from one iteration's photons to the next that differs per cell by
much more than the band integral the chemistry's own rate uses.

Measured per cell, between the 11- and 16-iteration runs (median / 90th
percentile of |new/old - 1|, cells with x(H2) >= 1e-6; scratch script
`h012_noise.py`):

| r [pc] | cells | Sol(levels), A | Sol(chem), A | x(H2), A | Sol(levels), B | x(H2), B |
|---|---|---|---|---|---|---|
| 4.5-6.0 | 40-63 | 0.07 / 0.18 | 0.04 / 0.13 | 0.04 / 0.13 | 0.09 / 0.18 | 0.06 / 0.14 |
| 6.0-7.5 | 139 | 0.13 / 0.36 | 0.09 / 0.21 | 0.07 / 0.18 | 0.15 / 0.39 | 0.12 / 0.34 |
| 7.5-9.0 | 205 | 0.23 / 0.51 | 0.12 / 0.30 | 0.09 / 0.25 | 0.23 / 0.55 | 0.21 / 0.54 |
| 9.0-10.5 | 280 | 0.37 / 0.88 | 0.22 / 0.55 | 0.13 / 0.31 | 0.40 / 0.90 | 0.14 / 0.40 |
| 10.5-12.0 | 371 | 0.54 / 2.1 | 0.33 / 0.95 | 0.06 / 0.16 | 0.54 / 2.6 | 0.04 / 0.11 |
| 12.0-13.5 | 390 | 0.81 / 15 | 0.58 / 3.0 | 0.03 / 0.08 | 0.81 / 14 | 0.02 / 0.06 |
| 13.5-15.0 | 222 | 1.0 / 500 | 0.73 / 6.1 | 0.02 / 0.38 | 1.0 / 380 | 0.01 / 0.38 |

  - Both rates scatter more with depth, in both stages: the field's noise
    per cell grows as the photons reaching a cell thin out (L-26). The
    levels' rate scatters ~1.5x more than the chemistry's on the same
    field (12.0-13.5 pc: 0.81 against 0.58).
  - Weighted by the destruction, sum n(H2) |dSol| / sum n(H2) Sol: the
    levels' rate 0.30 (A) and 0.33 (B), the chemistry's 0.22 and 0.19. The
    destruction each chemistry used, n(H2) times its own rate: 0.14 in A,
    0.23 in B, cell by cell; **its cloud total moves 1.6% (A) and 1.4% (B).**
  - What it does to the chemistry: in the transition, 6-9 pc, x(H2) per
    cell moves 1.7-2.3x more in B than in A (7.5-9 pc: 0.21 against 0.09);
    deeper, where x(H2) is saturated, it does not (0.01-0.04). The lines,
    sums over many cells, move by under 2% (above).

So stage B hands the chemistry a rate as noisy as the field in each line's
bin. That is the physics read on this Monte Carlo field, not a defect; it
falls with more packets, which only a run can price. Averaging the field
over iterations would also cut it, and would be a change of MOCASSIN's
iteration, not of the level model: not made.

### Built for step 2, not yet called

In h2_mod, tested on a scratch driver and called by nothing yet (the rerun
above is byte-identical with them in):

  - `h2PumpRates(..., heatDis)`: per level, the kinetic energy the
    dissociations out of it leave in the gas [eV s^-1], each excited
    level's dissociation rate times the energy of its atoms (h2uKE).
  - `h2CollHeat(T, dens, pops)`: the net heating by collisions within X
    per molecule [erg s^-1], every downward collision giving its level
    difference to the gas and every upward one taking it (Cloudy's
    HeatDexc). On Boltzmann populations it is -6e-42 erg s^-1 (zero to
    rounding: detailed balance); on pumped ones, positive.
  - On the scratch driver's pumped cell the mean kinetic energy per
    dissociation is 0.505 eV (3D-PDR fixes 0.4).

### pn150k 41^3 under stage B (2026-10-04)

`runs/h012-b1-pn41` (this commit's binary) against H-011's stage-A run
`runs/h011-pn41`, same input (9 iterations, PDR from 4, 35,384 cells):

| | stage A | stage B | B/A |
|---|---|---|---|
| x(H) + 2x(H2) + x(H+) - 1 | -1.1e-7 .. +3.0e-8 | -1.1e-7 .. +3.0e-8 | |
| Hbeta [1e36 erg/s] | 0.02725 | 0.02725 | 1.000 |
| 2x(H2) = 0.5 first at, x/y/z [pc] | 0.379, 0.409, 0.379 | 0.394, 0.425, 0.394 | one cell (0.015 pc) out |
| x(H2) at 0.195 / 0.238 / 0.282 pc | 5.7e-4 / 1.9e-2 / 6.5e-2 | 2.7e-5 / 9.2e-4 / 1.3e-2 | 0.05 / 0.05 / 0.19 |
| x(H2) at 0.455 / 0.585 pc | 0.362 / 0.442 | 0.368 / 0.459 | 1.02 / 1.04 |
| 1-0 S(1) / Hbeta | 1.062e-3 | 7.79e-4 | 0.73 |
| 2-1 S(1), 0-0 S(0), S(1), S(2) | | | 0.72, 0.95, 0.80, 0.93 |
| run time | 1 h 00 min 22 s | 1 h 08 min 29 s | |

**The opposite of hiipdr's sign, for the same reason.** In stage A the
levels' rate over the chemistry's is, by shell, 2.5 at 0.152 pc, 1.7 at
0.195, 1.3 at 0.238, 1.06 at 0.282, then 0.88 down to 0.47 at 0.585 pc. Where
it is above one the molecules the chemistry had there go, their shielding
with them, and the rate in B is 11x A's at 0.195 pc: the lit edge of the
transition (0.195, 0.238, 0.282, 0.325 pc; 130 to 40 K) loses 95, 95, 81
and 59% of its H2 and the front moves one cell out;
deeper, where the levels' rate is the lower, there is 2-4% more. In hiipdr
the levels' rate is below the chemistry's through most of the transition,
so the transition gained H2.

Against Cloudy's 40 strongest H2 lines (`tools/h009_lines.py`, median
ours/Cloudy by upper level):

| upper level | lines | A | B |
|---|---|---|---|
| v = 0, ortho | 6 | 0.86 | 0.69 |
| v = 0, para | 3 | 1.63 | 1.47 |
| v = 1, ortho | 8 | 1.05 | 0.77 |
| v = 1, para | 5 | 2.63 | 2.40 |
| v >= 2, ortho | 12 | 1.00 | 0.71 |
| v >= 2, para | 6 | 2.54 | 2.31 |

The ortho lines fall by 0.71-0.73 and the para lines by 0.90: the H2 that
goes is the warm edge's, ortho-rich. (With Cloudy's width and closure,
H-009, the para lines agreed and the ortho lines were 0.49-0.68: the width
still multiplies everything here.)

**Not converged in 9 iterations.** The per-call change of the Solomon
rate falls steadily, 0.86, 0.71, 0.59, 0.44, 0.33 (median, iterations 5-9),
which is the transition still moving rather than noise; on the finished
model's fixed field it is 0.092 (median), 0.27 (90%), against hiipdr's
0.034 and 0.11. 1-0 S(1) per call, iterations 4-9: 14.9, 22.4, 21.7, 15.4,
15.9, 18.6, finished 21.2 [1e30 erg/s] - 15-17% a step over the last two.
The cost per PDR iteration is 4-5.5 min (the call's 300-340 s); the
finished model takes 3 sweeps (781 s) instead of A's 4 (1,474 s).

### Not yet known

  - Whether the noisier rate moves the converged transition, or only
    scatters it: one 21^3 run per stage cannot separate the two.
  - Where pn150k's coupled transition settles: a longer run (next).
  - The heating (step 2): 3D-PDR's H2 terms are fixed energies on the
    level model's rate - 1.5 eV per formation, 0.4 eV per dissociation,
    9 x 2.2 eV per dissociation for the pumping, damped by a critical
    density - and nothing anywhere cools by H2 lines: neither 3D-PDR's
    coolants (C+, C, O, CO) nor MOCASSIN's include H2.

---

## H-013 - Stage B, step 2: the H2 heating, measured before it is handed over (2026-10-03)

The user: "proceed" (stage B, H-012's next step).

### What the gas gets from H2 now

MOCASSIN adds the PDR heating it has no term for (pdrHeatXtra, D-131) to
its balance, held fixed through its temperature search. Three of those
terms are H2's, at 3D-PDR's fixed energies (heatingfunctions.F90):

  - formation on grains, 1.5 eV per molecule (Hollenbach & Tielens 1999);
  - photodissociation, 0.4 eV per dissociation on RATE(NRH2) - the level
    model's rate since H-012;
  - FUV pumping, 9 x 2.2 eV per dissociation, times 1/(1 + n_cr/n) with
    Hollenbach & McKee's critical density.

Nothing cools by H2: the coolants are CO, C+, C and O (pdrCoolants in
both fixtures), and MOCASSIN cools only by its atoms and ions.

### What the level model has for the same physics (Cloudy's HeatDiss and HeatDexc)

  - **Dissociation**: each excited level's dissociation rate times the
    kinetic energy of its atoms (h2uKE, Abgrall et al.), summed over the
    X levels that pump into it: per molecule, sum_l pop_l heatDis_l.
  - **Collisions within X**: every downward collision gives the gas its
    level difference, every upward one takes it, at Te (`h2CollHeat`).
    This is both the heating by the pumped and formed molecules' energy
    and the cooling by H2's own lines: positive where pumping keeps the
    levels above their Boltzmann ratio, negative where the gas is hotter
    than they are. It replaces both the pumping term and the H2 cooling
    nobody has.
  - **Formation**: the binding energy D = 4.478 eV of a molecule formed on
    a grain goes to the grain, into the molecule's levels (formation
    pumping, already in the populations, from where it is radiated or
    collisionally given to the gas, above) and into its motion. Cloudy
    puts the grain's part into the grain's heating (ChemEnH2) and gives
    the gas nothing for the motion: Xtrans enters its mole_h2_create.cpp
    only through E_rot, and its reaction-enthalpy heating, which skips
    grain reactions as the grains' business, is compiled out
    (cool_eval.cpp, `#if 0`). Here the kinetic part is the gas's.

Takahashi & Uehara's partition, by energy conservation on the formation
distribution the model uses (h2FormDist: kinetic = D - E_dust(v) -
E(v,J), averaged over phi), against their nominal fractions X D (scratch
driver `form_test.f90`):

| surface | kinetic | grain | internal (vib + rot) | sum | TU X_trans D | TU X_dust D |
|---|---|---|---|---|---|---|
| ice | 0.711 | 0.198 | 3.569 (2.841 + 0.728) | 4.478 | 0.537 | 0.179 |
| silicate | 0.834 | 0.486 | 3.158 (2.348 + 0.810) | 4.478 | 0.672 | 0.448 |
| carbonaceous | 1.142 | 1.815 | 1.522 (0.740 + 0.781) | 4.478 | 1.120 | 1.791 |

[eV per molecule formed]. The sums are D to the last digit; the kinetic
energy is 24% above the nominal X_trans D on silicate because the
distribution's mean vibrational energy (2.35 eV) sits below its peak X_vib
D: the conserved value is the one consistent with the populations.

Cloudy's own pn150k (`d389-cloudy-h2s/150k.heat`): H2 photodissociation
heating is 0.4-1.0% of the heating in the 240 zones where it is listed
(5.6e17-1.9e18 cm), grain photoelectric 97% at most; collisional heating
or cooling within X is never listed.

### Step 2a: the three terms beside 3D-PDR's, every cell, nothing handed over

h2LevelModel now also gives, per cell (grid%h2Heat): the dissociation
heating and the collisional heating per molecule, and the kinetic energy
per molecule formed. pdrStep keeps CALC_HEATING's three H2 terms
(grid%pdrHeatH2, reduced over the ranks like pdrHeat). h2Cells.out gets
both, per H nucleus as MOCASSIN's budget, with MOCASSIN's own heating and
cooling at the balance point (mocBud) and the energies per event;
`tools/h012_heat.py` compares them by shell and in total.

Nothing is handed over: `runs/h013-b2a-hii21` (h012-b1's input) is
byte-identical to h012-b1 in every output except h2Cells.out, whose 19
old columns are identical in every row (13 new), and summary.out's clock
times. All four flavours build.

### hiipdr 21^3 (2026-10-04)

The formation partition follows the model's own grains: hiipdr's dust is
astronomical silicate only, so 0.834 eV kinetic and 0.486 eV on the grain
in every cell; pn150k's is graphite only (1.142 and 1.815 eV).

Grid totals [erg s^-1, the octant]: MOCASSIN's heating 2.34e37 (the H II
region's photoionization, mostly).

| term | levels | 3D-PDR | ratio |
|---|---|---|---|
| formation | 5.83e33 | 1.05e34 | 0.55 (0.834 against 1.5 eV) |
| dissociation | 2.54e33 | 2.35e33 | 1.08 (0.438 eV per dissociation, dissociation-weighted, range 0.07-0.91; 0.4) |
| collisions within X / FUV pumping | +2.0e32 | 6.4e30 | 32 |
| the three | 8.58e33 | 1.29e34 | 0.67 |

The collisional term heats in 2,076 cells (+2.4e32) and cools in 2,585
(-3.8e31, the deep cold gas). By shell, as fractions of MOCASSIN's heating
at its balance point (medians):

| r [pc] | Te [K] | 2x(H2) | levels: formation, dissociation, collisions | 3D-PDR: formation, photodissociation, pumping | the three, levels / 3D-PDR |
|---|---|---|---|---|---|
| 3.47 | 8690 | 3e-8 | 2e-7, 2e-6, -7e-6 | 3e-7, 2e-6, 5e-7 | (-0.8) |
| 4.86 | 51 | 8e-7 | 0.035, 0.018, 4e-5 | 0.063, 0.017, 2e-16 | 0.66 |
| 7.64 | 44 | 0.007 | 0.072, 0.036, 0.0026 | 0.130, 0.035, 3e-12 | 0.68 |
| 9.03 | 38 | 0.19 | 0.093, 0.046, 0.0063 | 0.168, 0.045, 8e-11 | 0.69 |
| 10.42 | 33 | 0.71 | 0.072, 0.035, 0.0055 | 0.131, 0.033, 2e-10 | 0.70 |
| 13.20 | 22 | 0.97 | 0.038, 0.0039, 0.0014 | 0.064, 0.0038, 2e-11 | 0.60 |
| 17.36 | 11 | 0.98 | 0.070, 0, -7e-17 | 0.125, 0, 0 | 0.57 |

  - Formation is the largest of the three everywhere (3D-PDR's 1.5 eV gives
    it 6-17% of the heating; the level model's 0.834 eV, 4-9%).
  - Dissociation agrees to 8%.
  - **The collisional term is never above 0.6% of the heating** here;
    3D-PDR's pumping term is 1e-10 of it, its critical density being 1e11
    cm^-3 and more at these temperatures (4e11 at 50 K in molecular gas).
    So on hiipdr it would not matter whether the term follows T inside
    MOCASSIN's temperature search or is held, as pdrHeatXtra's other
    terms are.
  - Handing the three over would take 3-7% off the heating in the PDR
    shells (the H2 share x 0.3-0.45), nearly all of it through the
    formation energy.

### pn150k 41^3 at 14 iterations (2026-10-04)

`runs/h013-b2a-pn41-it14`: H-012's pn150k input with maxIterateMC 14
(the run's own copy), this step's binary. Its six level-model calls
through iteration 9 repeat `runs/h012-b1-pn41`'s to every printed digit.

**Where H-012's coupled transition settles.** 1-0 S(1) per call,
iterations 9-14: 18.6, 20.9, 23.1, 24.4, 25.2, 25.6, finished 26.0
[1e30 erg/s] - steps of 12, 10, 5.4, 3.5, 1.7, 1.6%, halving: some 2%
remain. The per-call change of the Solomon rate falls 0.33 (iteration
9), 0.28, 0.25, 0.24, 0.24, 0.23: a floor, the field's noise (hiipdr's
is 0.5-0.6 at its packet count). On the finished model's fixed field
it is 0.019 (median), 0.062 (90%), against 0.092 and 0.27 at 9.

| | A, 9 it. | B, 9 it. | B, 14 it. |
|---|---|---|---|
| 2x(H2) = 0.5 first at, x/y/z [pc] | 0.379, 0.409, 0.379 | 0.394, 0.425, 0.394 | 0.364, 0.394, 0.349 |
| x(H2) at 0.238 / 0.325 / 0.412 pc | 1.9e-2 / 0.142 / 0.307 | 9.2e-4 / 0.058 / 0.285 | 3.1e-3 / 0.116 / 0.337 |
| Te at 0.152 pc (the H+/H front) [K] | 3167 | 3070 | 4239 |
| Hbeta [1e36 erg/s] | 0.02725 | 0.02725 | 0.02685 |
| 1-0 S(1) / Hbeta | 1.062e-3 | 7.79e-4 | 9.68e-4 |
| 2-1 S(1), 0-0 S(0), S(1), S(2), over A at 9 | 1 | 0.72, 0.95, 0.80, 0.93 | 0.90, 1.06, 0.99, 1.06 |

So H-012's pn150k result at 9 iterations was mostly the transition still
on its way: at 14 the front is one cell inside stage A's (at 9), the
lit edge still has less H2 (0.238 pc: 1/6 of A's) and the deeper gas
more, and the lines are 0.90-1.06 of A's. The ionized gas moves too
(Hbeta -1.5%, the front's Te +38%), so stage A itself needs 14
iterations for the comparison: `runs/h013-A-pn41-it14`, queued.

**The heating**, grid totals [erg s^-1, the octant]: MOCASSIN's 2.53e35.

| term | levels | 3D-PDR | ratio |
|---|---|---|---|
| formation | 3.31e31 | 4.33e31 | 0.76 (1.142 against 1.5 eV, graphite) |
| dissociation | 1.17e31 | 1.09e31 | 1.07 (0.438 eV per dissociation, range 0.13-0.68) |
| collisions within X / FUV pumping | +2.8e30 | 5.1e29 | 5.5 |
| the three | 4.75e31 | 5.47e31 | 0.87 |

The collisional term heats in most cells (+3.9e30) and cools in 737
(-1.1e30). By shell, as fractions of MOCASSIN's heating (medians):
formation 2.2-9.3% (3D-PDR's 2.8-12.1%), dissociation 0.8-3.3% (both),
collisions 0.09-1.15% (3D-PDR's pumping 2e-6 at 0.195 pc, 1e-9 deeper,
3e-4 at the front's 4200 K). Handing the three over takes 0.5-1.7% off
the PDR's heating. Cloudy's H2 photodissociation heating in its own
pn150k is 0.4-1.0% of its heating; our dissociation term is 0.8-3.3% of
ours, in gas 15-20 K colder (H-007).

### Step 2b: the handover (built; runs queued)

In pdrStep, after CALC_HEATING (3D build), the three H2 terms become the
level model's for the cell, on the chemistry's own rate and abundances:

  - formation: RATE(NRGR) n_H n(H) times the kinetic energy per molecule
    formed on this cell's grains (h2Heat 3);
  - dissociation: n(H2) times the atoms' kinetic energy per molecule
    (h2Heat 1), which is the levels' Solomon rate the chemistry already
    uses (H-012) times the energy of each dissociation;
  - collisions within X: n(H2) times the net heating per molecule at the
    level model's Te (h2Heat 2), negative where H2 cools the gas.

heat(12) is TOTAL_HEATING's sum again (heat(1) and heat(3) are not in it),
and pdrHeatXtra carries the three as it carried 3D-PDR's: held through
MOCASSIN's temperature search, following Te from one iteration to the
next. pdrHeatH2 keeps 3D-PDR's values for comparison. The collisional term
is net, as Cloudy's HeatDexc (which Cloudy splits by sign into heating and
cooling): MOCASSIN's balance only needs H - C, and at its root
H = C > 0, so the convergence test against thLimit x heatInt (teSolver
0, both fixtures; update_mod.f90:688) is still met there. The 1D build, and models h2LevelModel does not
handle, keep 3D-PDR's terms (h2Heat is never allocated there).

Whether holding the collisional term through the search is enough: on
hiipdr it is never above 0.6% of the heating (above), and on pn150k
(`runs/h013-b2a-pn41-it14`, below) never above 1.2%. It is.

### Step 2b on hiipdr 21^3 (2026-10-04)

`runs/h013-b2b-hii21` against `runs/h013-b2a-hii21` (the same input; 2a
hands nothing over, so its physics is H-012's):

| | 2a (3D-PDR's H2 heating) | 2b (the levels') |
|---|---|---|
| Te at 4.86 / 7.64 / 9.03 / 10.42 pc [K] | 51.4 / 43.9 / 37.7 / 33.3 | 50.7 / 42.9 / 36.7 / 32.6 |
| Te at 15.97 / 17.36 / 18.75 pc [K] | 12.6 / 11.4 / 10.7 | 12.3 / 11.1 / 10.5 |
| x(H2) by shell | | within 1-2% |
| 2x(H2) = 0.5 first at | 9.72 pc (all axes) | 9.72 pc (all axes) |
| sum rule | -1.5e-7 .. +3.0e-8 | -1.5e-7 .. +3.0e-8 |
| 1-0 S(1), 2-1 S(1) / Hbeta | 7.77e-4, 4.11e-4 | 7.63e-4, 4.04e-4 (0.98) |
| 0-0 S(0), S(1), S(2) / Hbeta | 3.04, 4.25, 5.47e-4 | 3.07, 4.17, 5.49e-4 (0.98-1.01) |
| Hbeta [1e36 erg/s] | 8.58324 | 8.58172 |
| run time | 9 min 02 s | 10 min 16 s |

Taking 3-7% off the PDR's heating (the formation energy, 0.834 against
1.5 eV, nearly all of it) cools every PDR shell by 0.3-1.0 K (1-3%), the
same sign in all of them; the chemistry and the lines move by no more
than the iteration-to-iteration scatter (H-012). The binary that ran
and a clean build of this commit have the same code and data; only
the embedded `git describe` string differs (5ce1ee0 against 2975daa).

### Step 2b on pn150k 41^3, 14 iterations (2026-10-04)

`runs/h013-b2b-pn41-it14` against `runs/h013-b2a-pn41-it14` (the same input):

| | 2a | 2b |
|---|---|---|
| Te at 0.152 (the front) / 0.195 / 0.238 / 0.325 pc [K] | 4239 / 142.9 / 60.5 / 40.8 | 4143 / 138.5 / 60.2 / 40.5 |
| Te at 0.368-0.585 pc | | within 0.1-0.3 K |
| x(H2) by shell | | within 1-2% (+10% at the front) |
| 2x(H2) = 0.5 first at, x/y/z [pc] | 0.364, 0.394, 0.349 | 0.364, 0.394, 0.349 |
| sum rule | -1.0e-7 .. +3.0e-8 | -1.0e-7 .. +3.0e-8 |
| 1-0 S(1), 2-1 S(1), 0-0 S(0), S(1), S(2), 2b over 2a | | 0.99, 0.99, 1.00, 1.00, 1.00 |
| Hbeta [1e36 erg/s] | 0.02685 | 0.02684 |
| heating: the three H2 terms, levels / 3D-PDR | 0.87 | 0.87 |

On pn150k the handover takes 0.5-1.7% off the PDR's heating (above), and
the gas answers by 0.1-4 K, most of it in the warm layer where H2 turns
on (0.195 pc, 143 -> 139 K); the lines move by under 1%. The run took 2 h
10 min against 2a's 1 h 40 min: its iterations 2-11 ran 1.3-1.9x slower,
level-model calls included (the same work in both), and 12-14 at 2a's
speed (calls of 280, 277, 278 s against 278, 278 s), so that was the
machine, not the change.

### Stage B against stage A on pn150k, both at 14 iterations (2026-10-04)

`runs/h013-A-pn41-it14` (H-011's binary, the 14-iteration input) against
`runs/h013-b2b-pn41-it14` (stage B with both steps):

**Stage A was not converged at 9 either**: from 9 to 14 iterations its
lines rise 6-10% (1-0 S(1) 1.09x, 2-1 S(1) 1.10x, 0-0 S(0)-S(2) 1.06-1.08x),
its front moves one cell in (0.379, 0.409, 0.379 -> 0.364, 0.379, 0.364 pc)
and Hbeta falls the same 1.5% as stage B's. Run time 1 h 14 min, the level
model 1,463 s (4 sweeps).

| | A, 14 it. | B, 14 it. | B/A |
|---|---|---|---|
| 2x(H2) = 0.5 first at, x/y/z [pc] | 0.364, 0.379, 0.364 | 0.364, 0.394, 0.349 | within a cell |
| x(H2) at 0.195 / 0.238 / 0.282 / 0.325 pc | 4.3e-4 / 2.0e-2 / 7.3e-2 / 0.156 | 2.6e-5 / 3.2e-3 / 3.3e-2 / 0.116 | 0.06 / 0.16 / 0.46 / 0.74 |
| x(H2) at 0.368 / 0.455 / 0.585 pc | 0.245 / 0.368 / 0.443 | 0.239 / 0.399 / 0.463 | 0.98 / 1.08 / 1.05 |
| Te by shell | | | within 0.1-3 K (the heating, above) |
| 1-0 S(1) / Hbeta | 1.162e-3 | 9.63e-4 | 0.83 |
| 2-1 S(1), 0-0 S(0), S(1), S(2) | | | 0.82, 1.00, 0.91, 0.99 |
| Hbeta [1e36 erg/s] | 0.02685 | 0.02684 | 1.000 |

Against Cloudy's 40 strongest H2 lines (median ours/Cloudy):

| upper level | lines | A, 9 it. | A, 14 it. | B, 14 it. | B/A at 14 |
|---|---|---|---|---|---|
| v = 0, ortho | 6 | 0.86 | 0.92 | 0.81 | 0.88 |
| v = 0, para | 3 | 1.63 | 1.75 | 1.71 | 0.98 |
| v = 1, ortho | 8 | 1.05 | 1.15 | 0.95 | 0.83 |
| v = 1, para | 5 | 2.63 | 2.81 | 2.73 | 0.97 |
| v >= 2, ortho | 12 | 1.00 | 1.10 | 0.90 | 0.82 |
| v >= 2, para | 6 | 2.54 | 2.71 | 2.63 | 0.97 |

What stage B does on pn150k, converged: where the levels' rate is above
the chemistry's (the lit edge, 0.15-0.3 pc) the warm molecular layer
thins - x(H2) down to 0.06-0.74 of A's - and the shielded gas behind it
gains 5-8%. The ortho lines lose 12-18% (the vibrational ones, 1-0 S(1)
and 2-1 S(1), 17-18%), because the edge is the warm, ortho-rich part of
the cloud; the para lines, vibrational or rotational, 0-3%. The front stays within a cell of stage A's.
Against Cloudy the ortho lines go from 0.92-1.15 to 0.81-0.95 and the para
lines stay 1.7-2.7x, which is the damping width (H-008: x3.2 on para,
x2.2 on ortho) and not changed here.

### Not yet known

  - Whether 14 iterations are enough for either stage on pn150k: B's
    1-0 S(1) steps were halving with ~2% to go; A's 9-to-14 change says
    the ionized gas itself (Hbeta, the front's Te) was still settling.
    The fixture's input says 9.
  - The field's per-line noise (H-012) under more packets.
  - The remaining H-002 requirements: formation into levels by the H-
    and H2+ routes, and destruction of excited H2 by electrons, which
    matter in the transition zone (D-387, D-389).

---

## H-014 - Artifacts: stage B on the three comparison pages (2026-10-04)

The user: "update the comparison artifacts including the hiipdr and 150kpn
so I can look at the plots".

### Figures

`tools/h013_figures.py` (new): stage A against stage B on one fixture, with
Cloudy where it has the quantity, in the Cloudy pages' style (d260_roellig's
readers, bins, A_V axis from the star and radius on the upper axis). Six
panels: the transition (x(H+), x(H), 2x(H2)); the H2 photodissociation
rate each chemistry used (stage A the network's, stage B the levels';
Cloudy's PHOTON + H2 -> 2H for H2 and H2*, over n(H2), from its saved
destruction rates); the gas temperature; stage B's three H2 heating terms
against 3D-PDR's and Cloudy's photodissociation heating; the emissivity of
2.12, 17.0 and 28.2 um (Cloudy's zones from .h2emis); C+, C and CO.

  - pn150k: `runs/h013-A-pn41-it14` against `runs/h013-b2b-pn41-it14`;
    Cloudy `d389-cloudy-h2s/150k`, which is the page's own d302 model
    (both `Database H2 limit -10`) with more saves.
  - hiipdr: `runs/h011-v7-hii21` against `runs/h013-b2b-hii21` (21^3, 11
    iterations); Cloudy `d277-cloudy/hiipdr`, the page's, which has only
    Cloudy's small H2 model: no Cloudy lines, rate or heating there.
  - The numbers in the pages' tables are the pages' own tools on these
    runs: `d285_kpis.py` / `d285_kpis_hiipdr.py` (crossing, selected
    depths, front, C+ = C), `h012_heat.py`, `h009_lines.py`.

Read off the figures and tools, in addition to H-012/H-013:

  - pn150k: H/H2 crossing A_V 0.395 (A) and 0.396 (B) against Cloudy's
    0.368; n(H2) at A_V 0.20 / 0.30 / 0.50 = 0.42 / 81 / 381 (A), 0.025 / 39
    / 412 (B), 0.016 / 110 / 394 (Cloudy): at the edge stage B is 1.6x
    Cloudy's where stage A was 26x, at 0.30 it is further (0.36 against
    0.73). Cloudy's rate per molecule tracks stage A's network rate in the
    ionized gas and stage B's levels at the edge, and is below both deep.
    Both stages make some 2.12 um in the ionized transition zone, where
    Cloudy has none (D-387, D-389).
  - hiipdr 21^3: crossing 1.505 (A) and 1.409 (B) against 1.090; n(H2) at
    A_V 1.00 / 1.50 = 0.021 / 24.3 (A), 0.035 / 34.9 (B), 14.1 / 46.2
    (Cloudy); the front 3.770 pc in both against 3.765 (in A_V 0.521 against
    0.446: the 21^3 cell); C+ = C 2.164 / 2.165 against 2.950.

### Pages

  - **H2 Lines in MOCASSIN v4** (https://claude.ai/artifact/B98zztmSp6yCK9NAy83PE8):
    a "Stage B" section after the summary, with both fixtures' six figures
    in a two-column grid (a click widens one to the row), pn150k's line and
    40-line tables at A 9, A 14 and B 14 iterations, hiipdr's table, and
    the noise and cost; kicker, lead, a "Stage B" finding and the footer
    updated. The stage-A sections are unchanged.
  - **hiipdr Against Cloudy v19** (https://claude.ai/artifact/PBCP2hf3SzMMn5t6PYLDtx)
    and **150 kK PN Against Cloudy v17** (https://claude.ai/artifact/DofNhQwr6apCKo2BR8y1JV):
    a section "The H2 level model as the physics", marked as the h2-model
    branch, after the headline numbers: what stage B hands over, the runs,
    the six figures (in the pages' zoom viewer), a table and a reading;
    the eyebrow and the lede note the update. Nothing else on either page
    changed (asserted replacements on the published versions, which were
    read in full before republishing). The production figures and numbers
    stay production's (d377 runs); the new sections say where the branch's
    runs differ (hiipdr 21^3 against the page's 31^3; pn150k 14
    iterations against 9).
  - Builders in the scratchpad (`h007page/gen.py` with `stageb.html`,
    `h013pages/build.py`). Rendered headless at 1100 and 400 px before
    publishing; one wording slip found that way and fixed (the hiipdr
    section said "the figures above" of figures that come below it).

### The whole-model figures, and hiipdr at 31^3

The user: "You did not update the figures of The whole model, star to cloud
edge, with the new runs?" They had not been: the first version of this entry
added a section and left the pages' main Roellig figures on production's
d377 runs.

  - The three figures (`tools/d260_roellig.py --cloudy`, no options, the
    pages' Cloudy models) are now stage B's: pn150k from
    `runs/h013-b2b-pn41-it14` (449 ionized and 34,935 PDR cells), hiipdr from
    a new `runs/h013-b2b-hii31`. The figure text names the run, and says
    that the headline numbers and the tables further down are still the
    production run's (not rebuilt). Builder: `h013pages/build_whole.py`
    after `build.py`, asserted replacements inside that section only, and
    the embedded images checked byte for byte against the new SVGs.
  - **hiipdr at 31^3.** The page's figures are 31^3, so stage B was run at
    the fixture's own settings: 31^3, 11 iterations, seed 1001, 14 ranks,
    30 min 54 s (`runs/h013-b2b-hii31`, step 2b's binary). Its stage A is
    H-007's `runs/h007-full-hii31` (the same input; stage A's MOCASSIN
    physics does not depend on the level model), which reproduces the
    production page's own numbers: front 3.841 pc, crossing A_V 1.447 (the
    page: 1.446), T_gas 51.3 and 46.8 K at A_V 0.70 and 1.00 (the page: the
    same).

| hiipdr 31^3 | stage A | stage B | Cloudy |
|---|---|---|---|
| H/H2 crossing A_V | 1.447 | 1.407 | 1.090 |
| n(H2) at A_V 0.70 / 1.00 / 1.50 [cm^-3] | 3.5e-4 / 0.19 / 30.0 | 8.5e-5 / 0.050 / 34.8 | 5.8e-4 / 14.1 / 46.2 |
| T_gas at A_V 0.70 / 1.00 / 2.00 [K] | 51.3 / 46.8 / 22.1 | 50.6 / 46.0 / 21.8 | 48.0 / 49.3 / 28.4 |
| C+ = C, A_V | 2.266 | 2.266 | 2.950 |
| front, radial shells [pc] | 3.841 | 3.842 | 3.765 |
| 2x(H2) = 0.5 first at (all axes) [pc] | 11.02 | 10.37 | |
| 1-0 S(1), 2-1 S(1) / Hbeta | 9.02, 4.80e-4 | 7.45, 3.95e-4 (0.83, 0.82) | |
| 0-0 S(0), S(1), S(2) / Hbeta | 2.87, 4.40, 5.27e-4 | 2.97, 4.05, 5.31e-4 (1.03, 0.92, 1.01) | |
| Hbeta [1e36 erg/s] | 9.29574 | 9.29664 | |
| sum rule | -1.8e-7 .. +3.0e-8 | -1.8e-7 .. +3.0e-8 | |

**At 31^3 hiipdr behaves like pn150k.** At the lit edge (4.9-7.6 pc) the
levels' rate is 1.2-2x the network's and x(H2) falls to 0.12-0.46 of stage
A's; behind it (9-12 pc), where the levels' rate is 0.5-0.8x, x(H2) is
1.06-1.20x. The pumped lines fall to 0.82-0.83 and the rotational lines move
by -8 to +3%. Heating: levels / 3D-PDR = 0.56 (formation), 1.06
(dissociation, 0.431 eV), the three 0.67, the collisional term at most 0.65%
of the heating; every PDR shell 0.2-1.0 K colder. On a fixed field the
finished model's call moves the rate by 2.4% (median), 7.8% (90%).

**The 21^3 hiipdr numbers of H-012, H-013 and this entry's first version
were the grid's.** There the vibrational lines rose 5-7% and the rotational
23-27%, and the crossing moved 0.10 mag; the lit edge sat inside one 0.97 pc
cell and its loss of H2 was not resolved. The pages now carry the 31^3 pair
(hiipdr Against Cloudy v20, H2 Lines in MOCASSIN v5, both with the 21^3
reading named as superseded); 150 kK PN Against Cloudy is v18.

### Status

Done. The pages are private until shared from each page's Share menu.

## H-015 - The pages rebuilt on stage B; the 3D-PDR reference re-run; pn150k's iteration count (2026-10-04)

The user: "update all relevant artifacts to reflect new model results".

H-014 put stage B into the pages as a section and as the whole-model
figures; every other number on the two Cloudy pages was still production's
(the d377 runs), and the 3D-PDR page was still D-275's. Each page is now
rebuilt on the stage B runs, every number from the page's own tools.

### hiipdr Against Cloudy v21

`runs/h013-b2b-hii31` (31^3, 11 iterations, 74.6%) throughout: header,
headline numbers, selected depths, the ionized gas matched in radius, the line
table and the reading, from `d285_kpis_hiipdr.py`, `d326_check.py` and the
pages' line script. The stage B section becomes "Since version 18" with a
table against version 18 (`runs/d377-hii`); the matched-models table names the
level model; the history sections' "now" columns are relabelled. Crossing
1.407 (Cloudy 1.090), C+ = C 2.266 (2.950), PDR T 22-49 K (29-50), front
3.842 pc (3.765). Builder `h013pages/build_hii21.py` after `build.py` and
`build_whole.py`.

### 150 kK PN Against Cloudy v19, v20

`runs/h013-b2b-pn41-it14` (41^3, 14 iterations, 91.7%, 2 h 20 min) throughout,
with a table of version 16 (`runs/d377-pn`, 9 iterations) | stage A at 14 |
stage B at 14 | Cloudy. Builder `h013pages/build_pn19.py`.

**pn150k is not converged at 9 iterations, in the ionized gas.** Stage A at
14 iterations (`runs/h013-A-pn41-it14`) against stage A at 9
(`runs/h011-pn41`), same input, seed and 14 ranks:

| | stage A, 9 it. | stage A, 14 it. | stage B, 14 it. | Cloudy |
|---|---|---|---|---|
| Hbeta [1e34 erg/s] | 2.725 | 2.685 | 2.684 | 2.78 |
| He II 4686 / Hbeta | 0.2898 | 0.3368 | 0.3368 | 0.279 |
| [O III] 4363 | 0.1567 | 0.1774 | 0.1775 | 0.155 |
| [O III] 5007 | 13.01 | 13.79 | 13.79 | 13.19 |
| [O IV] 25.9 um | 4.12 | 4.49 | 4.49 | 4.75 |
| He I 5876 | 0.0915 | 0.0861 | 0.0861 | 0.077 |
| He2+ front [pc] | 0.0831 | 0.0870 | 0.0870 | 0.0880 |
| converged | 92.1% | 92.0% | 91.7% | |

Stage B agrees with stage A at 14 to 0.1% in the ionized gas, and stage A at
9 reproduces production's version 16 run (5 ranks) to 0.1% there (Hbeta 2.725
against 2.726, He II 0.2898 against 0.2896). So the change is the iteration
count, and production's 9-iteration pn150k runs are not converged in the He2+
zone: five more iterations move the He2+ front onto Cloudy's (6% short ->
1%) and [O IV] to 5% low, while He II 4686 goes from 4% to 21% above Cloudy
and [O III] 4363 from 1% to 15%. **The convergence percentage did not see
it** (92.1% at 9, 92.0% at 14 in stage A): the quantity it tests does not
include the He2+ zone's lines. Whether 14 iterations are enough has not been
tested; production's fixture is unchanged (nothing in the production
worktree is touched from this branch).

Corrections on the page:

  - Version 16's "CO ... 0.09x at A_V 0.30" was version 15's number
    (`runs/d363-pn`: 2.32e-7 / 2.69e-6 = 0.086) carried over; version 16's
    own run had 0.072. Now 0.033 (stage A at 14: 0.085, with twice the H2).
  - Version 18's "Stage B costs 4-5.5 min per PDR iteration": measured, the
    call takes 4.6-5.5 min on a quiet machine (B2a's run: 278-332 s after a
    first call of 170 s as the PDR switches on) and adds 3.7-4.7 min to each
    PDR iteration after the first (B2a - A14 at iterations 5-14, B14 - A14 at
    12-14; the first adds 1.1 min). v19 said 4.6-5.4 and "to each"; v20
    corrects both.
  - Stage B's run took 2 h 20 min (01:52-04:12). Its iterations 2-11 ran
    1.2-1.9x slower than B2a's, which does the same work, and the
    fixed-work parts of its level-model calls (the site search) 1.4x
    slower, so the machine was slower then; why is not known (the hiipdr
    21^3 test overlapped only its first nine minutes). Iterations 12-14 took
    6.8-7.1 min, as B2a's.
  - The stage B section said "the 9 iterations of the run above" when the
    run above became the 14-iteration one; the rail rounded stage A's
    n(H2) at A_V 0.20 to 26x Cloudy's (0.419 / 0.01577 = 26.6, now 27x);
    two history sentences claimed the present tense ("Hbeta now agrees to
    1.9%", "since this version (D-371)").

### hiipdr Against 3D-PDR v2

The page was D-275's (2026-09-14): `runs/d266-cfull` against
`runs/d275-3dpdr-hiipdr` at G0 123.79.

  - **`tools/d275_3dpdr_reference.py` could not read today's runs.** It read
    `pdrGrid.out` v1 (45 columns, the zone flag first), which D-352 replaced.
    It now reads either layout through `d260_roellig.read_pdrgrid` and takes
    the PDR as the figures' own label, x(H+) < 0.3 (`read_run`), asserting
    that the face A_V is the figures' A_front; the parameter template can be
    passed (this worktree has no `runs/d257-3dpdr-standalone`). On
    `runs/d266-cfull` it reproduces D-275's depth grid byte for byte and its
    parameter file except G0: 127.04 against the flag's 123.79, because the
    two definitions differ in 2 cells at A_V 0.472 (14 face cells instead of
    12). Reading the flag reproduces 123.79 from 12 cells exactly.
  - **Stage B's face field is 119.73 Draine** (12 cells at A_V 0.4659,
    16-84% 118.6-129.7), 6% below d266's on the same definition. A_V / N_H
    is unchanged (PDR fit 5.1714e-22 on B31, 5.1709e-22 on d266; the
    reference keeps D-264's 5.177e-22), the composition file is identical,
    and the slab's grid is byte-identical. The reference was re-run in
    `runs/h014-3dpdr-hii31` with D-257's binary and D-275's chemistry files:
    rc 0, under a minute, x(H) + 2x(H2) + x(H+) closes to 3.0e-8, carbon at
    2.2e-4. The lower G0 cools the reference by 0.9% (median; at most 1.9%)
    and moves its crossing 1.558 -> 1.548.
  - **`tools/h014_3dpdr_kpis.py`** (new) computes the page's numbers with
    `d285_kpis_hiipdr.py`'s conventions, so the MOCASSIN side of both hiipdr
    pages is one computation. On the D-275 pair it reproduces the page:
    crossing 1.192 / 1.558 (the page: 1.20 / 1.56), C+ = C 2.128 / never,
    PDR T 21-26 / 83-181 K (22-26), every selected-depth entry, 108-1035
    cells per bin, and the ratio ranges (e- 0.74-1.01, C+ 0.94-1.00, H+
    0.25-0.56, field 0.81 then 0.37-0.49, dust 0.97-1.19).
  - **Two D-275 statements do not reproduce.** (1) "MOCASSIN's field falls
    at 3.34 per magnitude": no method gives it (all PDR cells 2.98, the
    median profile 3.27, the selected-depth medians 3.16, A_V 0.55-2.5
    3.31), because the field is not one exponential (on d266 3.84 e-folds
    per magnitude at 0.55-1.5, 2.82 at 1.5-2.9); the page now gives the two
    segments. (2) "CH and H2O sit above it past A_V 1": on d266 H2O was 3-21x
    *below* the reference at A_V 1.0-2.0 (CH 14-49x above); the page says
    so. Neither was a conclusion anything rested on.

| MOCASSIN / reference | D-275 (d266) | now (B31) |
|---|---|---|
| crossing A_V | 1.192 / 1.558 | 1.407 / 1.548 |
| C+ = C, A_V | 2.128 / never | 2.266 / never |
| PDR T_gas, A_V 0.7-2.0 [K] | 21-26 / 83-181 | 22-49 / 82-180 |
| T_gas ratio, selected depths | 0.11-0.34 | 0.25-0.34 |
| T_dust ratio | 0.97-1.19 | 1.03-1.29 |
| field ratio at 0.55 / 0.7-2.0 / 2.5-2.9 | 0.81 / 0.37-0.55 / 0.47-0.49 | 0.79 / 0.46-0.58 / 0.77-1.01 |
| field e-folds per mag, 0.55-1.5 / 1.5-2.9 (reference 3.02) | 3.84 / 2.82 | 3.60 / 2.45 |
| n(H2) ratio at 0.70 / 1.00 | 1/30 / 3.4 | 1/1350 / 1/24 |
| H2 MOCASSIN = reference at A_V | 0.84 | 1.24 |
| C+ ratio at 2.5-2.9 | 1e-7 | 0.19-0.21 |
| e- ratio at 2.5-2.9 | 0.14-0.16 | 0.27-0.28 |
| O+ ratio at 0.7-1.5 / 2.5-2.9 | 5e-5-3e-3 / 0.004-0.04 | 0.012-0.040 / 6-51 |
| He+ ratio at 2.5-2.9 | 12-14 | 6-7 |
| CO ratio to 1.5 / at 2.5-2.9 | 4-9 / 11-23 | 0.6-2.9 / 14-24 |

Read: the PDR gas is a quarter to a third of the reference's temperature
where it was a ninth to a third; deep carbon no longer collapses (O-01); at
depth MOCASSIN's field now equals the slab's, where it was half; the lit edge
has far less H2 than the slab's (1/1350 at A_V 0.70; stage A had 4x more
than stage B there). Not known: which of D-276 .. D-390 and H-012/H-013
made each change (the Cloudy pages' history takes them one at a time against
Cloudy; not here), and why deep O+ runs 6-51x above the slab's, with He+
6-7x (not investigated).

### H2 Lines in MOCASSIN v6

Its cost had never been brought past H-007: the summary still said the level
model took 62 of a 98-minute run. Now: once on the finished model 25 of 60
minutes since H-011 (1,474 s); in stage B a call per PDR iteration, 4.6-5.5
min on a quiet machine, 62.5 min over a 14-iteration run (B2a's 12 calls)
against stage A's single 24.4-min call (`runs/h013-A-pn41-it14`, 4 sweeps,
1,462 s). Stage B's final call starts from the last iteration's populations
and converges in 2 sweeps (541 s on pn150k, 128 s on hiipdr 31^3); hiipdr
31^3's calls take 66-105 s, 12.9 min in all, and its 11 iterations 31 min.
"Not yet known": the colder shielded gas no longer says the thermal balance
is untouched (stage B's H2 heating moves it 0.1-4 K); two items added, how
many iterations pn150k needs and whether the field's per-line noise biases
the rate.

### Status

Done: hiipdr Against Cloudy v21, 150 kK PN Against Cloudy v20, hiipdr Against
3D-PDR v2, H2 Lines in MOCASSIN v6. Not rebuilt: Fine Grids Against Cloudy,
which would need stage B runs on the fine grids (hours each at fewer ranks);
it stays production's.

## H-016 - Stage A first, the level model only at the end? (2026-10-04)

The user: "Could we use the H2 chemistry from before the level calculations
to get close to convergence and include full level calculation just at the
end to get more time efficiency?"

### What the existing runs say (logs only, no new runs)

  - **Cost**, pn150k 41^3, 14 ranks, quiet machine (`runs/h013-b2a-pn41-it14`,
    which does stage B's work): the level model's 12 calls take 62.5 min:
    170 s at iteration 4, 278-332 s at 5-14, 541 s for the finished model (2
    sweeps). The calls at iterations 4-9, while the PDR builds up
    (convergence 0.3% -> 92%), take 29 min. Stage A's single call on its
    converged model takes 24.4 min (`runs/h013-A-pn41-it14`, 4 sweeps).
  - **A cold start needs 2-3 sweeps.** On stage A's converged model, sweeps
    1-4 give Solomon dissociations 2.05, 1.51, 1.49, 1.49e44 s^-1 and 1-0
    S(1) 4.97, 3.16, 3.12, 3.12e31 erg/s: the first sweep overshoots by 38%
    and 59%, because the pumping lines' self-shielding starts from the
    initial populations.
  - **The coupling has a slow tail of its own.** In the all-stage-B run,
    after the PDR has built up, the pumping absorptions per call are 7.06,
    7.53, 7.82, 7.97, 8.04, 8.09e44 s^-1 at iterations 9-14 (increments
    halving) and 1-0 S(1) rises 2.07 -> 2.59e31 (+25%); the median per-cell
    rate change per call falls 0.86, 0.66, 0.64, 0.43, 0.33, 0.28, 0.25,
    0.24, 0.23 (iterations 5-13) to the Monte Carlo floor. Stage A's lines
    rose 6-10% over 9 -> 14 iterations, so part of the tail is common to
    both stages (the ionized gas still converging, H-015) and part is the
    coupling's.
  - **The two fixed points are close where the shielding is set:** crossing
    0.395 / 0.396, shielded gas within 5-8%, T within 1 K past A_V 0.3. They
    differ at the warm edge (n(H2) at A_V 0.20 17x lower in stage B) and in
    the lines (1-0 S(1) 0.83x).

### Estimate, not measured

Stage A for iterations 4-9 and stage B for 10-14 (the first call with 3
sweeps) would save the build-up calls (29 min) less the cold start's extra
sweeps (~10 min): ~20 min of B2a's 108, 15-20%; hiipdr 31^3 about 5 of 31 min.
The tail above suggests stage B needs 4-5 iterations after the switch;
that is the number to measure.

Fine grids: a cold call costs more per cell on larger grids (0.86, 0.99, 1.40
rank-seconds per cell at hiipdr 21^3 / 31^3 / 41^3, H-007's runs: the paths
are longer). Extrapolated, one sweep on pn150k 81^3 at the 3 ranks memory
allows would take hours, so the schedule alone would not make stage B
affordable there; letting each rank's level model use several cores
(threads over cells) would be the larger lever. Not measured either.

### The rule

CLAUDE.md lists "switches that select ownership at run time" among the
largest sources of defects. A keyword "levels from iteration N" is one: set
too late, a run finishes on stage A physics and looks converged, and
MOCASSIN's convergence percentage would not notice (H-015: 92% in both
stages, blind to a 16% change in He II). If adopted, the design would make
the network rate only the starting guess: no keyword; the run cannot finish
until stage B has had its iterations and passed its own test (median
per-cell rate change at the noise floor; pumping total and H2 lines steady
to ~1% between calls), followed by the finished model's call. That is the
user's decision.

### Proposed test, no code change

Stage A stopped at iteration 9, then `mocassinWarm` with stage B for
iterations 10-14, against `runs/h013-b2b-pn41-it14` at the same total
iteration count; the same on hiipdr 31^3 (stage A to 7, stage B 8-11, against
`runs/h013-b2b-hii31`). First check that the warm start resumes the PDR state
on this branch.

### Decision

The user: "lets keep the full level solution since it is more self
consistent." Stage B stays as built: the level model is solved every PDR
iteration from the first, and the chemistry's H2 photodissociation and the
thermal balance's H2 heating come from it throughout. No schedule and no
keyword; the warm-restart test is not run. The cost stands as measured
(+3.7-4.7 min per PDR iteration on pn150k 41^3).

### Status

Closed (2026-10-04).

## H-017 - What is pending (2026-10-04)

The user: "what other important to-do items we have pending?" Compiled from
this log, production's DEVLOG (D-267's register and its closures) and the
limitations register in `doc/pdr-status.md`; one item is new (marked).

**Decisions for the user**

  1. **Merging stage B into production.** D-388: stage B "stays on the branch
     until every benchmark is re-validated". Done: hiipdr 31^3 and pn150k
     41^3 against Cloudy, hiipdr against 3D-PDR (H-014, H-015). Not done:
     the 1D flavour (it keeps the network's rate, H-012), the warm start, the
     fine grids. *New:* `output/h2Pop.bin` is written (h2Lines_mod) and read
     by nothing, so a resumed run restarts the level model cold, whose first
     sweep overshoots the dissociations by 38% (H-016); with L-14
     (warm-versus-cold equivalence never verified) and D-351's PDR arrays
     missing from the checkpoint.
  2. **Iteration counts and the convergence test.** pn150k needs at least 14
     iterations (H-015); hiipdr's H II front still moves at 11 (L-40). The
     per-cell test has no helium stage (L-40) and nothing for H2 (H-016), so
     its percentage cannot say when either is done. *(Corrected 2026-10-04,
     D-391: it does test x(H2), since D-179, gated at x(H2) > 1e-5, at the
     fixtures' `convLimit 0.10` - a 10% change per iteration. What it cannot
     see is a tail under that: stage B's pumping total moved 7, 4, 2, 1, 0.5%
     per iteration (H-016), and He II about 3% (H-015).)*

**Physics divergences still open**

  3. pn150k's PDR is a third colder than Cloudy's (O-02): photoelectric
     heating per H 0.27-0.44 of Cloudy's, the field no longer the cause.
  4. Transition-zone H2 100-1000x Cloudy's (L-43); the level model lacks
     H-002's requirements 1-3 (formation into levels by the H2+ and H-
     routes, electron colliders, dissociative attachment).
  5. Grain H2 formation 5-25x Cloudy's (L-33), not decomposed.
  6. Unresolved front cells dominate [O I] (L-37); the sub-cell correction is
     an offline estimate (`frontLines`, D-382).
  7. pn150k's ionized gas at 14 iterations: [Ne III] +41-43%, [Ne II] +32%,
     [O II] +20%, He II 4686 +21% against Cloudy; not investigated.
  8. hiipdr's deep carbon (O-01/L-3, mostly Monte Carlo noise at 31^3, L-26)
     and, against 3D-PDR, deep O+ 6-51x and He+ 6-7x the slab's (H-015;
     L-34's missing H+ channels are related).

**Smaller**

  9. The error bars are a four-seed ensemble of pre-D-348 code.
  10. H2 lines are not extincted on their way out (needed for observations,
      not for Cloudy's intrinsic lines).
  11. Stage B's cost: the level model is single-core per rank; threads over
      cells would make the fine grids feasible (H-016).
  12. Low priority at the user's direction: V1/V2 slabs and `ifront` (L-11);
      `mocassinPlot` unrun (L-20).

## H-018 - Production's D-391 merged in: the convergence test (2026-10-04)

The user: "proceed as suggested" (H-017's first item: fix the convergence
test). A production fix (DEVLOG D-391, dc302f2), merged as D-388 asks (merge
e60a836, no conflicts).

What D-391 found and changed, in short: the per-cell x(H2) test had passed
every cell since D-216 (it ran before the chemistry and compared H2den with
the copy just taken of it); it now runs after the chemistry. A
model-integrated test - the emission measure of every ion stage holding 1% of
its element's, the H0/H2/CO contents, the gas temperature weighted by
n_e n(H+), n(H0) and n(H2) - must change by at most `convTotals` (default 2%)
over 3 iterations before a run may stop, and every run now ends saying
whether it converged.

For this branch:
  - **H-017's correction holds and goes further**: x(H2) was tested (D-179)
    but the test could not fail, so stage B's slow H2 tail (H-016) was
    invisible to it as well as to the 10% tolerance.
  - **The pages' runs were not converged** by D-391's measure: pn150k at 14
    iterations (H-015) has the He2+ emission measure moving 5.8% over the
    last 3 iterations and lines up to 5% from iteration 20 (production
    physics, `runs/d391-cv-pn41b`); hiipdr 31^3 at 11, 5.9% (O+) and lines
    up to 8%. The rule passes 2% at 17 (pn150k) and 15 (hiipdr). Stage B's
    own tail (pumping +1, +0.5% at iterations 13-14, H-016) is within that.
    Re-running the pages at converged counts waits on the user's choice of
    counts (production's fixtures are unchanged).
  - Checks on the merged branch: all four flavours and h2Test/h2Slab rc 0
    (own PREFIX); `runs/h018-merge-hii21` (stage B, 21^3, 6 iterations, 14
    ranks): the level model each PDR iteration as before, the integrated
    test reported each iteration, "NOT CONVERGED after 6 iterations: n(H0)
    changed 79.6%", clean exit.

### Status

Done.

## H-019 - The stop decided by the integrated test; the pages' runs at convergence (2026-10-04)

The user, on D-391: "I want the new test to decide when to stop. I think a
tolerance of 2% to 5% is quite good given observational uncertainties. Then
proceed as recommended."

  - Production's D-392 merged in (2abfebe, no conflicts): a run stops when its
    model-integrated quantities moved by at most convTotals (default 2%, the
    strict end of the user's range) over 3 iterations; the cell percentage is
    reported only. All four flavours and h2Test/h2Slab rc 0 on the merge.
  - **The recommended next step, under way: the comparison pages' runs at
    convergence** (`runs/h019-chain.sh`), each at 14 ranks, seed 1001, the
    pages' inputs with only the iteration line changed:
      - stage B, hiipdr 31^3 and pn150k 41^3 (`h019-B-*`, this branch's
        binary): `maxIterateMC 30 90.`, stopped by the integrated test;
      - stage A at the same counts (`h019-A-*`, H-011's binary, mocassin.h011,
        which has a fixed count only) so each A/B pair compares equal
        iterations; production's D-391 snapshots show stage A physics (=
        production's, the convergence % equal to every digit at 9 and 14)
        passes 2% at 15 (hiipdr) and 17 (pn150k);
      - then the 3D-PDR reference on the new stage B hiipdr, and the four
        pages rebuilt on them.

### hiipdr 31^3: stage B stops at 15

`runs/h019-B-hii31` (binary at 2abfebe, `maxIterateMC 30 90.`) passed the
integrated test at iteration 15: largest change over the window 1.958% (Ne+).
The trail, from the run's own report: 19.6% (n(H0)) at 9, 8.70% (n(H0)) at 10,
5.94% (O+) 11, 4.12% (N+) 12, 3.22% (O+) 13, 2.33% (O+) 14, 1.96% (Ne+) 15 -
the slowest quantities are the front's low ions, as D-391 found on production.
The cell count read 69.5% at 15 (68.6-69.7% from iteration 10 on); H-013's
11-iteration run read 74.6%, its x(H2) half passing every cell (D-391). Run time
41:46 (the code's own "total run time per processor"); stage A at the same 15,
`runs/h019-A-hii31` (mocassin.h011), 33:38.

**B15 repeats H-013's B11 through iteration 11.** The resonance-line packet
counts ([D376] lines) are identical at every iteration and the level model's
per-call Solomon statistics identical for every in-run call, so H-013's
`runs/h013-b2b-hii31` against this run is the four extra iterations alone:

| quantity                         | B11 (H-013) | B15     | Cloudy |
|----------------------------------|-------------|---------|--------|
| Hbeta [1e36 erg/s]               | 9.297       | 9.166   | 9.96   |
| front, radial shells [pc]        | 3.842       | 3.831   | 3.765  |
| H/H2 crossing, C+ = C [A_V]      | 1.407, 2.266| 1.400, 2.275 | 1.090, 2.950 |
| [C II] 158 / Hbeta               | 0.1528      | 0.1544  | 0.134  |
| C II] 2326 / Hbeta               | 0.2458      | 0.2385  | 0.174  |
| [O I] 6300 / Hbeta               | 0.06728     | 0.06888 | 0.0104 |
| H2 lines (1-0 S(1) ... 0-0 S(2)) | -           | +2.6 to +3.5% | - |

T_gas at A_V 0.70 / 1.00 did not move (50.6 / 46.0 K).

**Stage A against stage B at 15** (the pair differs in stage B alone):
crossing 1.443 -> 1.400 (0.04 mag toward Cloudy's 1.090, still 0.31 past it);
front 3.831 both; C+ = C 2.274 / 2.275; Hbeta 9.1655 / 9.1657. On stage A's
own field and H2 the levels' rate is 2.3-2.6x the network's in the ionized gas
(the 0.7-3.5 pc shells), 1.2-2.0x at the lit edge (4.9-7.6 pc) and 0.1-0.8x in
the shielded gas; H2 at the lit edge falls to 0.12-0.46 of stage A's and is
1.07-1.20x behind it. The vibrational lines are 0.83 of stage A's, the
rotational -7 to +4%; [C II] 158 -2.6%, [C I] 609/370 -4/-9%, the CO ladder -4
to -9% (less H2 at the edge, less CO). Taking 3-7% off the PDR's heating
cools every PDR shell by 0.1-1.0 K. H2 heating, levels / 3D-PDR over the grid:
formation 0.56, dissociation 1.09, all three 0.67. Per H2 formed on this
silicate the gas gets 0.834 eV; per dissociation 0.433 eV (dissociation-
weighted) - **the hiipdr page said 0.44, a value carried over from pn150k's
0.438; v22 says 0.43.**

Per cell the levels' Solomon rate moves by a median 50-58% from call to call
over the last eight calls (0.96 at the second call), the field noise of each
pumping line's own frequency bin (H-012), while the integrated test settles to
2%.

**Checks on the page numbers.** nums.py (the page tools' logic returning
values) rebuilds version 21's selected-depth and ionized-gas rows from version
21's run exactly (12 of 12), and the "version 18" column of the page's history
table from runs/d377-hii digit for digit. H2 in the ionized gas over Cloudy's
at 1.55 / 3.07 pc is the median of the cells within 0.35 pc over Cloudy
interpolated at the radius (validated: d377-hii 3.91 / 27.7, h013-b2b-hii31
2.81 / 18.1, the published 3.9 / 28 and 2.8 / 18); now 3.9 / 28 (A15) and
2.8 / 18 (B15). Cloudy's front, 3.7645 pc, is 3.76 to two figures: the page
had rounded the printed 3.765 up to 3.77.

### The hiipdr pages (2026-10-05)

  - **hiipdr Against Cloudy v22** (https://claude.ai/artifact/PBCP2hf3SzMMn5t6PYLDtx,
    version 1791169091-5c00): every number and both sets of figures on the
    A15/B15 pair; a new first section, "The run stops when the model has
    converged", with the B11 -> B15 table above; the "Since version 18" table
    now has stage A at 15 as its own column, so version 18 -> stage A is the
    iteration count and stage A -> now is stage B. Built by asserted
    replacements on version 21 as published (byte-identical to the local
    build), every number from nums.py, table rows rebuilt in the old cells'
    formats (the same code rebuilds version 21's rows from version 21's run).
    Two wording corrections besides the numbers: "the first section below"
    now points at the right section, and links take the theme's blue (they
    were the browser's dark blue on the dark theme).
  - **hiipdr Against 3D-PDR v3** (https://claude.ai/artifact/Wyx5Xzwb2QYCL8mCpcVzQk,
    version 1791169150-812e): built on B15 and the reference re-run on its
    face field (G0 119.10, runs/h019-3dpdr-hii31) earlier in this entry's
    work; its one statement about stage A ("4x more H2 at A_V 0.70") checked
    on the A15/B15 pair: 4.14.

### pn150k 41^3: stage B stops at 18 (2026-10-05)

`runs/h019-B-pn41` passed at 18: 1.503% (He2+), after 7.40, 5.37 and 4.15% at
14-16 (the n(H0)-weighted temperature) and 2.01% (He2+) at 17; cell count
85.4% (91.7% at 14 in H-013's run, its x(H2) half vacuous). Run 2:51:46;
stage A at 18 (`runs/h019-A-pn41`) 1:28:38. B18 repeats H-013's B14 through
iteration 14 ([D376] counts and every in-run Solomon line identical). 14 -> 18:
He II 4686 +2.6%, H2 lines +1.3 to +2.9%, He2+ front 0.0870 -> 0.0877 pc
(Cloudy 0.0880). A18 against B18: crossing 0.395 / 0.393 (does not move);
ionized gas within 0.03%; n(H2) at A_V 0.20 24x -> 1.5x Cloudy's, at 0.30 0.72
-> 0.40; ortho lines -10 to -16%, para -1 to -2%; 1-0 S(1) 0.85x, 1.05x
Cloudy's; T within 1 K; CO 2-1 +16%; levels/3D-PDR heating 0.76, 1.10, 0.88.
Per cell the Solomon rate moves a median 23% per call.

**Cost, and the machine.** Stage B's calls took 350-448 s (first 188 s, final
two sweeps 751 s), its settled iterations 9.6-10.2 min against stage A's 3.1:
the level model adds 6.5-7.1 min. H-013's run did the same work at 277-281 s
over its last three calls and 397-458 s before them; the first two
iterations, identical work, took 3.5-3.8 min in B18 and 4.9-5.1 in A18 three
hours later. The machine's speed varies by up to 1.4x; the ranks are not
pinned to the i7-14700's P/E cores; untested. **Correction:** the pn150k page
v20 gave H-013's run as 2 h 20 min; the code's own count is 2:10:23 (ten
minutes were queued time).

### Pages (2026-10-05)

  - 150 kK PN Against Cloudy v21 (DofNhQwr6apCKo2BR8y1JV, 1791174359-8475): the
    A18/B18 pair throughout, a "run stops when converged" section with the
    B14 -> B18 table, the cost and the correction above.
  - H2 Lines in MOCASSIN v7 (B98zztmSp6yCK9NAy83PE8, 1791174425-e5e0): stage B
    on both converged pairs; the iteration item of "Not yet known" replaced
    by the machine's speed; energies per dissociation 0.43-0.44 eV.
  - With hiipdr v22 and 3D-PDR v3 above, all four pages are on converged runs.

### Status

Done.

## H-020 - The warm start resumes the level populations (2026-10-04)

The warm-start fix recommended before the merge decision (H-017), with
production's D-393 (the warm start continues the PDR, merged as b145dfb).

**Defect.** `output/h2Pop.bin` was written (h2Lines_mod) and read by nothing,
so a resumed run's first level-model call started from Boltzmann
populations. **Fix.** At the first call of a warm start, h2LevelModel reads
the file back (`h2PopResume`) when it describes this grid and level set: the
cell count, h2NX, every level's v and J and energy are checked, and on any
mismatch, a truncated file or none the call starts from Boltzmann as before
and says which.

**Test.** `runs/h018-merge-hii21` (stage B, 21^3, 6 iterations) resumed twice
with mocassinWarm on 4 ranks, the first call compared with the checkpointed
run's last:

| first resumed call | 1-0 S(1) | pumping | Solomon dissociations |
|---|---|---|---|
| h018's last call | 5.389e33 erg/s | 1.225e47 s^-1 | 2.212e46 s^-1 |
| populations resumed (`h020-warm-pop`) | +0.2% | -0.4% | -0.6% |
| file withheld (`h020-warm-nopop`) | +127% | +105% | +93% |

Resumed, the first call lands within 0.6% of where the run left off, on a new
Monte Carlo field (1.45 solutions per cell against 1.67 from Boltzmann);
without it, the first resumed chemistry would have been handed twice the H2
photodissociation rate. Both test runs were stopped after their first call
(only that was being tested; D-393 tested the continuation over 8 iterations).
All four flavours and h2Test/h2Slab rc 0.

Still not in the checkpoint: the last call's Solomon rates and H2 heating
(h2Sol, h2Heat), which the first call recomputes before the chemistry reads
them, so nothing stale is used; and production's per-coolant split and extra
heating (L-14, D-393).

### Status

Done.

## H-021 - The gaps in H2 formation and destruction: one was a measurement (2026-10-05)

The user: "lets work on the the gaps in H2 formation and destruction", the
two physics items H-017 listed: 4 (L-43, transition-zone H2 100-1000x
Cloudy's) and 5 (L-33, grain formation 5-25x Cloudy's).

### L-33: withdrawn (production D-394, merged in)

`tools/h021_h2form.py` takes the grain formation coefficient apart one
ingredient at a time, on the converged stage B runs (H-019) against Cloudy.
MOCASSIN's coefficient is h2Cells.out's (the chemistry's own;
rebuilding it from T, T_d and the [D195] areas agrees to 3e-5).

Cloudy forms most of its grain H2 as H2* (`grn,H,H=>grn,H2*`): 95.1% on
pn150k (`runs/d389-cloudy-h2s`) and 94.2% on hiipdr. The hiipdr number comes from
`runs/h021-cloudy-hii`, a rerun of production's `runs/d356-cloudy-hii` that
saves the H2* and H- channels, its input otherwise identical; it took 306 s. D-356 and
D-358 compared only the ground channel. With both channels the coefficient is:

  - **pn150k**: 0.86-1.00 of Cloudy's at A_V 0.20-0.65 (graphite);
  - **hiipdr**: 0.50, 0.60, 0.74, 0.86, 0.91, 0.90 at A_V 0.55, 0.70, 1.0,
    1.5, 2.0, 2.9 (silicate).

Against the ground channel alone it is 18-20x (pn150k) and 8.5-15.6x
(hiipdr), which are L-33's numbers. Ingredient by ingredient:

  - area: x1.04-1.05;
  - grain temperatures bin by bin: 0.95-1.04;
  - gas temperature: 0.79-1.03;
  - **the Cazaux & Tielens surface energies on silicate: 0.45-0.70 at
    T_d 26-37 K.** 3D-PDR's per-material set gives silicate 0.59 at 30 K,
    where Cloudy's single set gives 0.99.

Cloudy's own formula on its own inputs reproduces its saved total to
0.92-1.08. On silicate, then, MOCASSIN forms H2 at about half Cloudy's rate
through hiipdr's transition. That is a candidate share of hiipdr's deeper
crossing (1.40 against 1.09), and is not measured. pn150k's graphite
efficiencies agree, and so does its crossing.

### L-43: real, and what it needs

**Does Cloudy's H2* change the transition zone?** It might have, as it did for
L-33, but it does not. In pn150k's zone (`runs/d389-cloudy-h2s`, .dens389)
Cloudy's H2* is 0.5-1.3% of its H2 at A_V 0.03-0.13, and 40% only at 0.15,
just past the front. The excess is therefore real: our n(H2) (stage B, 18
iterations) over Cloudy's H2 + H2* is:

| A_V  | ours/Cloudy |
|------|-------------|
| 0.05 | 24          |
| 0.10 | 665         |
| 0.15 | 77          |

**Cloudy holds 2e-8 to 4e-6 cm^-3 of H- there, 10^2-10^4 times its H2.**

**Our channels** (`tools/d356_channels.py` on `runs/h019-B-pn41`), at
A_V 0.02-0.15:

  - formation: grains 28-78%, and H + H2+ -> H2 + H+ 22-85%. The H2+ route
    leads from A_V 0.075 outward.
  - destruction: photoionization (the network's H2 + CRP slot carries
    MOCASSIN's own, D-358) 33-83%, photodissociation 13-66%, H+ + H2 ->
    H2+ + H up to 23%. Electron-impact dissociation is 2-3%.

The H2+ route puts H2 straight into the network's ground state, where it
lives 10^7-10^8 s.

**Cloudy** (D-389, `mole_h2.cpp`, `mole_h2_form.cpp`, `mole_reactions.cpp`):

  - gas-phase formation goes into excited levels. H- + H -> H2(v,J) + e follows
    Launay, Le Dourneuf & Zeippen 1991 (state-specific rates,
    data/h2/hminus_deposit.dat). H2+ + H -> H2* + H+ goes into the levels above
    H2*'s energy, LTE-weighted in the large model and v = 4 in the small one;
  - the per-level sinks in the large model are:
      - dissociative attachment e + H2(v,J) -> H- + H (`H2_X_Hmin_back`: the
        total reverse rate times Launay's distribution);
      - collisional dissociation from each level ("rates are just guesses");
      - continuum photodissociation;
      - the network's other sinks, spread evenly.
  - in the zone, H2* is formed by H- + H (~90%) and destroyed by e + H2* ->
    H + H- (~100%) before it relaxes. What is left in ground H2 is grain-made.

### The plan

The level-resolved channels belong to the level model. It owns the levels;
the 33-species network has no H-, and only `rates_full.d` (215 species) does.

  1. **Formation into levels**:
      - H2+ + H at the network's own rate. Cloudy puts it at v = 4; a
        state-resolved set (Krstic 2002) is to be looked for first;
      - H- + H at Launay's state-specific rates, read from Cloudy's file
        into dataPDR/h2 as the other H2 data were (H-003).
  2. **H- in local steady state, per cell**:
      - formation: radiative attachment (Milne-related to photodetachment,
        so no extra constant) and dissociative attachment;
      - destruction: photodetachment on MOCASSIN's own field in the cell,
        associative detachment, mutual neutralization with H+, and electron
        detachment.
  3. **Destruction out of levels**:
      - dissociative attachment by detailed balance from Launay's rates, level
        by level, not Cloudy's distribution-weighted shortcut;
      - H+ + H2(v,J) -> H2+ + H by detailed balance from the H2+ route's
        distribution;
      - collisional dissociation from high levels, if data better than
        Cloudy's guesses exist.
  4. **Stage A first**, as at H-013: on the finished pn150k model, measure:
      - n(H-) against Cloudy's;
      - the destruction per H2 molecule by channel;
      - the net formation the network would get.

     Predict the zone's H2 before handing anything over.
  5. **Then stage B**: hand the chemistry, as rate coefficients like the
     Solomon rate:
      - the level-averaged H+ + H2 charge transfer;
      - the net H- route (2H -> H2, electron-catalysed, the stoichiometry of
        the grain slot);
      - the dissociative attachment destruction (H2 -> 2H once H- is
        neutralized or detached).

     How H- itself enters the network is the design decision H-002 left open:
     carried in the level model (recommended, above) or added as a species.

Electron collisions within X (H-002 requirement 3) are separate, and come
after.

### Status

In progress (L-33 done; L-43 step 1 next).

## H-022 - How much of hiipdr's crossing is the silicate surface energies (2026-10-05)

H-021 found that MOCASSIN forms H2 on hiipdr's silicate at 0.45-0.70 of
Cloudy's rate at T_d 26-37 K. The cause is 3D-PDR's per-material Cazaux &
Tielens surface energies against Cloudy's single set. Is that hiipdr's deeper
crossing? This is a diagnostic, so nothing is adopted. Both parameter sets are
from the literature, and one is not to be chosen because it closes a gap.

**The run:** `runs/h022-ct02-hii31`, built with
`tools/patches/h022_ct02_cloudy_set.patch` (h2_form.F90 given Cloudy's
E_S 200, E_HP 600, E_HC 1e4, E_H2 320 K for both materials). The source was
restored after the build. Input, seed (1001), 14 ranks and 15 iterations are
those of `runs/h019-B-hii31`: `convTotals 1e-6` keeps the test from stopping
it early. Run time 40:29.

| quantity | 3D-PDR set (B15) | Cloudy's set | Cloudy |
|---|---|---|---|
| H/H2 crossing, A_V | 1.400 | 1.363 | 1.090 |
| front, radial shells [pc] | 3.831 | 3.831 | 3.765 |
| C+ = C, A_V | 2.275 | 2.275 | 2.950 |
| n(H2) at A_V 0.70 / 1.00 / 1.50 | 8.5e-5 / 0.050 / 35.5 | 2.5e-4 / 0.223 / 38.0 | 5.8e-4 / 14.1 / 46.2 |
| T_gas at A_V 0.70 / 1.00 / 1.50 [K] | 50.6 / 46.0 / 33.3 | 51.9 / 46.8 / 33.8 | 48.0 / 49.3 / 43.5 |
| 1-0 S(1), 2-1 S(1) / Hbeta | 7.67, 4.06e-4 | 10.18, 5.42e-4 (x1.33) | - |
| 0-0 S(0), S(1), S(2) | | x1.14, 1.26, 1.16 | |
| [C II], [O I] 63, [C I], CO 1-0..3-2 | | within 1% | |
| Hbeta | 9.1657 | 9.1655 | |

**What it means.** The silicate surface energies are worth 0.04 mag of
hiipdr's 0.31 mag crossing gap, about an eighth. With Cloudy's set, the
lit-edge H2 still falls short of Cloudy's by 2.3x at A_V 0.70 and 63x at 1.0.
The deeper transition is therefore mostly not grain formation. The
destruction is what remains: the levels' photodissociation rate on MOCASSIN's
own field. That field is 2.5-4.6x the old prescription's through this
transition (D-350), and the levels' rate is 1.2-2.0x the network's on it
(H-019). Comparing the destruction rate per H2 molecule with Cloudy's,
depth by depth, is the measurement this points to. Cloudy's
`PHOTON,H2=>H,H` over its n(H2) is in
`runs/d356-cloudy-hii` and `runs/h021-cloudy-hii` (.H2de).

The H2 lines are sensitive to the parameter set (+14-33%): more H2 at the
lit edge means more pumping. That sensitivity is worth stating wherever our
H2 lines are compared with Cloudy's on silicate.

### The destruction side, measured

Photodissociation per H2 molecule, hiipdr, medians in +-5% A_V bins. Ours is
h2Cells.out of `runs/h019-B-hii31` (stage B, the levels') and of
`runs/h019-A-hii31` (stage A, the network's). Cloudy's is `PHOTON,H2=>H,H`
plus both `PHOTON,H2*=>` dissociation channels over n(H2), from
`runs/h021-cloudy-hii`. N(H2) is ours to the cell along the star-ward ray,
and Cloudy's from its face.

| A_V | ours (B) | Cloudy | B/Cloudy | A/Cloudy | diffuse share of our LW field | N(H2) ours | N(H2) Cloudy |
|---|---|---|---|---|---|---|---|
| 0.50 | 1.3e-8 | 1.5e-8 | 0.91 | 0.47 | 0.59 | 3.4e9 | 1.4e13 |
| 0.60 | 5.3e-9 | 4.6e-9 | 1.14 | 0.52 | 0.66 | 1.6e13 | 8.4e13 |
| 0.70 | 2.2e-9 | 5.4e-10 | 4.1 | 1.0 | 0.71 | 5.8e13 | 4.7e14 |
| 0.80 | 7.0e-10 | 8.8e-13 | 794 | 98 | 0.75 | 1.7e14 | 1.4e17 |
| 0.90 | 1.3e-10 | 7.9e-14 | 1656 | 207 | 0.77 | 3.9e14 | 3.3e18 |
| 1.00 | 4.8e-12 | 1.6e-14 | 296 | 73 | 0.80 | 2.0e15 | 2.0e19 |
| 1.20 | 7.3e-14 | 2.4e-15 | 30 | 29 | 0.85 | 8.2e17 | 1.2e20 |
| 1.50 | 2.0e-15 | 3.4e-16 | 5.8 | 9.9 | 0.90 | 6.2e19 | 3.6e20 |

Across A_V 0.70-0.80 Cloudy's rate falls 600x, as its H2 column passes
1e15-1e17 and shields itself, while ours falls 3x. At A_V 0.5-0.6 the two
agree to 10-15%, where neither is self-shielded. The divergence is a feedback
that starts at A_V 0.6-0.7: there our formation is 0.5-0.6 of Cloudy's (H-021)
and our destruction 1.1-4x, so n(H2) is 7x lower at 0.70 and the column that
shields grows that much more slowly. Formation alone moves the crossing
0.04 mag (above), so most of the shift is the destruction. In the
transition, 59-90% of our Lyman-Werner field is scattered light, and its part
of the rate is 2-5x the direct part. The scattered field is shielded by the
two-leg columns of its scattering sites (D-348), not by the star-ward column.

**The scattered field is not under-shielded; the column is low from the
start.** The scattered part of our rate is 3.1x the direct part at A_V 1.0
while it carries 4x the direct field (diffuse share 0.80). Its mean shielding
factor is therefore about 0.8 of the direct beam's, as two-leg columns in a
closed shell should give: an inward site's two legs sum to the star-ward
column, and a sideways or outward one's exceed it. What differs is the H2
column itself, ours to Cloudy's at the same A_V:

  - A_V 0.50: 3.4e9 against 1.4e13, 4000x lower, where the rates still agree;
  - A_V 0.60: 5x;
  - A_V 0.70: 8x;
  - A_V 0.80: 830x;
  - A_V 1.0: 1e4x.

Every later difference is that lag fed back through self-shielding.

**Next, and not done:** where the lag at A_V 0.5 comes from. Our star-ward
column (pdrColH2) up to the lit edge is 4000x below Cloudy's, although our
ionized-gas H2 is 3-18x Cloudy's per cm^3. Whether pdrColH2 counts the H2 of
the ionized cells at all is the first thing to check. Then the edge's H2 at
A_V 0.50-0.65 cell by cell, with its formation and destruction, against
Cloudy's zones.

### Status

Done (diagnostic). The destruction measurement points at the H2 column at the
lit edge, which our model builds far more slowly than Cloudy's (next).

## H-023 - D-395's seeded pairs: reaction 332 on the converged stage B runs (2026-10-05)

Production D-395 added reaction 332, e- + H2+ -> e- + H + H+ (Janev et al.
1987, 2e-7 exp(-30720/T)). It is the network's missing H2+ sink in ionized
gas, behind L-43's transition-zone H2 excess. The change was merged here per
D-388; the four flavours, h2Test and h2Slab build with rc 0, and it is
installed into this branch's PREFIX.

The pairs are this branch's converged stage B runs, rerun with the new
binary at the same input, seed (1001), 14 ranks and iteration count, with
`convTotals 1e-6` so the test does not stop them early:

  - hiipdr: `runs/h023-eh2p-hii31` against `runs/h019-B-hii31` (15);
  - pn150k: `runs/h023-eh2p-pn41` against `runs/h019-B-pn41` (18).

The tool is `scratchpad/h023_compare.py`. It bins cells by their own x(H+),
and Cloudy's H2 is H2 + H2*.

### hiipdr (40:55)

| x(H+) | cells | n(H2+) new/old | 2n(H2)/n_H new/old | ours/Cloudy, new |
|---|---|---|---|---|
| 0.99-1.00 | 107 | 0.51 | 0.97 | 25 |
| 0.95-0.99 | 19 | 0.36 | 0.51 | 56 |
| 0.80-0.95 | 4 | 0.37 | 0.46 | 14 |
| 0.50-0.80 | 12 | 0.47 | 0.49 | 62 |
| 0.20-0.50 | 20 | 0.64 | 0.65 | 43 |
| 0.05-0.20 | 19 | 0.93 | 0.95 | 4.8 |
| 0.01-0.05 | 12 | 0.89 | 1.06 | 0.9 |

  - front 3.8312 -> 3.8310 pc;
  - H/H2 crossing 1.4004 -> 1.3996;
  - Hbeta 9.16568 -> 9.16518;
  - H2 lines x0.998-0.999;
  - every PDR shell's x(H2) and T_e to 1.000.

The H2+ drop is the rate table's x2.1 at hiipdr's 8-9 kK. D-395's 4-10x
was predicted for pn150k's 1-2e4 K.

### pn150k (2:29:55)

Cloudy's H2+ is saved for this model (`runs/d389-cloudy-h2s`, .dens389).

| x(H+) | cells | n(H2+) new/old | n(H2+) ours/Cloudy, old -> new | 2n(H2)/n_H new/old | H2 ours/Cloudy, new |
|---|---|---|---|---|---|
| 0.99-1.00 | 167 | 0.14 | 530 -> 75 | 0.59 | 2500 |
| 0.95-0.99 | 122 | 0.19 | 22 -> 4.2 | 0.37 | 32 |
| 0.80-0.95 | 72 | 0.20 | 20 -> 3.9 | 0.24 | 75 |
| 0.50-0.80 | 50 | 0.26 | 15 -> 4.0 | 0.28 | 230 |
| 0.20-0.50 | 60 | 0.38 | 9.4 -> 3.6 | 0.41 | 190 |
| 0.05-0.20 | 68 | 0.64 | 5.1 -> 3.2 | 0.64 | 100 |
| 0.01-0.05 | 154 | 1.08 | 2.4 -> 2.6 | 0.92 | 0.1 |

  - front 0.12814 -> 0.12814 pc; He++ front 0.08773 -> 0.08769 pc;
  - H/H2 crossing 0.3930 -> 0.3933;
  - Hbeta unchanged to four figures;
  - H2 lines: 1-0 S(1) x0.998, 2-1 S(1) x0.999, 0-0 S(0), S(1), S(2) x1.002,
    1.001, 1.002;
  - PDR shells' x(H2) 0.97-1.006, T_e within 0.4%.

At fixed A_V, ours over Cloudy's H2 + H2* goes 24 -> 16 at A_V 0.05,
670 -> 205 at 0.10 and 74 -> 71 at 0.15 (H-021's table: 24, 665, 77).

### What it means for the plan (H-021)

  - The H2+ supply is now within 3-4x of Cloudy's, so step 1's first half
    (H2+ + H at the network's rate) has the right input.
  - The H2 that is left, 30-230x Cloudy's on pn150k, is the level-resolved
    part: formation into excited levels and their destruction by electrons.
    It is unchanged as the next step.
  - Its weight in the lines is unchanged too: the zone carries 1.1% of
    1-0 S(1) on pn150k, and the lines moved by 0.2% here.

### Status

Done.

## H-024 - hiipdr's lit edge, cell by cell: a column definition and the references (2026-10-05)

H-022 ended on "where the lag at A_V 0.5 comes from": our star-ward H2 column
4000x below Cloudy's at the lit edge, though our ionized-gas H2 is 3-18x
Cloudy's per cm^3. Its first question was whether the chemistry's column
counts the ionized cells at all. Tool: `scratchpad/h024_edge.py <run> <Cloudy
prefix>`, our cells binned in A_V (+-0.02 mag, medians) against Cloudy's zone
at that A_V.

### The column counts the ionized cells

`computeAVradial`'s star-ward march adds n(H2) ds over every active cell but
the target (D-350 removed the zone test); so does the level model's
`starColumns`. Not the cause.

### The lag was a definition

h2Cells.out's "N(H2) to cell" (column 17, 1-based) is the level column to the
cell's near face. The cell's own H2 is left out of it and enters the
shielding averaged through the cell. Our cells are 0.65 pc, about 0.08 mag of
A_V each. The cells H-022 binned at A_V 0.50 are the front cells themselves
(median x(H+) 0.015), so their column to the face is the ionized gas's,
3.4e9.

Cloudy's own ionized column is 4e8. Both codes build their H2 column only past
the front. Measured to the cell centre (to the face plus half the cell's
own):

  - A_V 0.50: 6.2e12 against Cloudy's 1.85e13 (3x);
  - A_V 0.55: 2.2e13 against Cloudy's 4.25e13 (1.9x).

**Two more corrections to H-022:**

  - Its Cloudy photodissociation per molecule divided every channel (H2 and
    H2*) by ground H2 alone. Per H2 + H2*, Cloudy's rates are lower by 1.33,
    1.23, 1.16, 1.08 and 1.01 at A_V 0.45, 0.50, 0.55, 0.60 and 0.70.
  - A trap found on the way: `save pdr` writes 2n(H2)/n_H and 2n(H2*)/n_H
    (`save_do.cpp`), not n/n_H. The first pass of this tool doubled Cloudy's
    H2 by taking it at face value.

### Against the old reference, ingredient by ingredient

At A_V 0.55-0.60, `runs/h021-cloudy-hii`:

  - 2n(H2)/n_H is 1.95-2.4x below Cloudy's;
  - grain formation per cm^3 is 0.49-0.55 (H-021: the silicate surface
    energies);
  - photodissociation per molecule is 0.97-1.28.

The product reproduces the abundance ratio. From A_V 0.65 the gap grows (7x
at 0.70, 98x at 0.75) as Cloudy's column passes 1e14-1e15 and shields
itself, and ours does not.

### The shielding each code uses

Shielding factor against N(H2), from the formulas. Cloudy's small model is
Elwert et al. (2005), checked against its saved ground-state rate below.

| N(H2) | Elwert, b 0.64 (Cloudy as run) | Elwert, b 1.19 | DB96, b 1.19 | 3D-PDR `H2SHIELD1`, 1 km/s |
|---|---|---|---|---|
| 1e14 | 0.50 | 0.67 | 0.74 | 0.61 |
| 1e15 | 0.043 | 0.10 | 0.15 | 0.053 |
| 4e15 | 0.0060 | 0.014 | 0.028 | 0.012 |
| 1e16 | 2.2e-3 | 4.2e-3 | 1.1e-2 | 5.3e-3 |
| 1e17 | 4.4e-4 | 6.5e-4 | 2.5e-3 | 1.8e-3 |
| 1e18 | 1.1e-4 | 1.6e-4 | 7.5e-4 | 7.4e-4 |

  - b = 0.64 km/s is H2's thermal width at 50 K. 1.19 is that with
    MOCASSIN's 1 km/s added, the level model's b.
  - H-005's slab puts the level model at 1.19, 1.57, 1.42 and 1.27 of DB96 at
    1e14-1e17, and Cloudy's large model at 2.23 and 0.35 of DB96 at 1e15 and
    1e17.
  - **Cloudy's saved rate follows Elwert's form:**
      - k_g / (a 4.6e-11 f_E G0) is 0.67 -> 0.22 over A_V 0.45-1.5, with G0 the
        TH85 field Cloudy saves times the face's DB96/TH85;
      - through the transition, A_V 0.50 -> 0.80, f_E falls 2460x and the rate
        11660x;
      - the slow drift is the DB96 band fading faster than the TH85 G0.

Two things in Cloudy's hiipdr reference, then:

  - no microturbulence, which is a factor 1.7-2.5 at 3e14-1e16;
  - the small model's fit, which shields 1.4-3.3x more than Cloudy's own
    line-by-line model at 1e15-1e17.

Both are corrected in production D-396 (merged): `turbulence 1 km/s no
pressure`, and `Database H2`.

### Against the corrected reference

`runs/d396-cloudy-hii` in production: its H/H2 crossing moves 1.090 -> 1.172
(turbulence) -> 1.280 (and the large model), against our 1.400. Ours over
Cloudy's at the lit edge, stage B:

| A_V | 0.55 | 0.60 | 0.65 | 0.70 | 0.75 | 0.80 | 0.85 | 0.90 | 1.00 |
|---|---|---|---|---|---|---|---|---|---|
| 2n(H2)/n_H | 0.65 | 0.72 | 0.97 | 0.98 | 1.18 | 1.34 | 1.92 | 2.64 | 0.54 |
| photodissociation per H2 | 0.77 | 0.74 | 0.60 | 0.63 | 0.55 | 0.51 | 0.37 | 0.26 | |

  - **Up to A_V 0.9, ours holds about as much H2 as Cloudy's or more.** Our
    formation is half (the surface energies), and our destruction is
    0.5-0.77x. Our FUV field is 0.8-0.86 of Cloudy's there (the next check),
    and our shielding is no stronger.
  - **Then Cloudy runs away.** Its H2 rises 70x from A_V 0.9 to 1.0, ours 14x.
    Cloudy's column is passing 1e15-1e17 there, where its damping is each
    line's own A (H-005, H-008: about 3x more shielding at N > 1e17 than the
    natural width). That is the candidate for the 0.12 mag left; it is not
    measured.

### The field is not the cause

Our chi (Draine) times 1.71 against Cloudy's saved G0 (Habing, TH85), cells
binned in A_V:

| A_V | 0.30 | 0.50 | 0.70 | 1.00 | 1.60 | 2.50 |
|---|---|---|---|---|---|---|
| ratio | 1.09 | 1.04 | 0.81 | 0.80 | 0.61 | 0.43 |

The two bands are not defined the same way, so the absolute ratio is not
exact. The trend is: our FUV falls faster with depth than Cloudy's. Less
field would put our transition shallower, not deeper.

### hiipdr's H2 lines, against Cloudy for the first time

**Corrected the same day.** This section first gave ours as 0.373 (ortho,
v = 1), 0.505 (para), 0.33 (rotational ortho) of Cloudy's. Those were against
`hiipdr.lines`, saved with `save lines ... emergent`. That file holds emergent
intensities under a header that says intrinsic: its Hbeta is 0.357 of the
intrinsic one, so an infrared H2 line over it is 2.2x its intrinsic ratio
(D-396, corrected). The same holds for pn150k's `150k.lines`, whose first
block `tools/h009_lines.py` has always read: it is the first iteration's,
with Hbeta 0.89 of the converged intrinsic and 1-0 S(1)/Hbeta 6% high.

Against the intrinsic list of the last iteration (`.linesint`, now saved by
both Cloudy inputs; 1-0 S(1)/Hbeta in it equals Cloudy's emissivity summed
over its sphere, 9.24e-4):

`tools/h009_lines.py runs/d396-cloudy-hii/hiipdr.linesint runs/h019-B-hii31
runs/h023-eh2p-hii31`, ours over Cloudy's large model, its 40 strongest
lines:

| upper level | lines | ours / Cloudy |
|---|---|---|
| v = 0, ortho | 4 | 0.84 |
| v = 0, para | 1 | 1.19 |
| v = 1, ortho | 6 | 0.83 |
| v = 1, para | 6 | 1.17 |
| v >= 2, ortho | 9 | 0.82 |
| v >= 2, para | 14 | 1.13 |

1-0 S(1) is 0.83 of Cloudy's, 2-1 S(1) 0.82, 0-0 S(0), S(1), S(2) 1.31,
0.86, 1.19. D-395 changes none by more than 0.2%.

The split by spin is the one pn150k shows, much smaller: there the para lines
are 1.95-2.72 and the ortho lines 0.96-1.17 of Cloudy's (stage B, against the
intrinsic list of D-396's reference; the published 0.83-0.98 and 1.74-2.77
were against the first block of the old one). H-008 and H-009 traced
pn150k's to three things: the damping width (ours, the natural width, gives
3.2x the para lines and 2.2x the ortho lines that Cloudy's own-A width
gives), Cloudy's closure (which raises every line by 1.2), and our colder
gas's ortho/para. It is not decomposed on hiipdr.

### Found, not fixed

The level model's `starColumns` steps a ray in cell widths and samples each
step at its middle. On a ray along a grid axis the samples fall on the cell
boundaries, so the nearest-point lookup can give a step to the wrong
neighbour. The ray to cell (1,1,9) counts cell 8 for 2e18 cm and cell 7 not at
all: 3.33e13 against 3.95e13 summed exactly, 16% on that ray. The
chemistry's own column is the separate march above.

### What it means

  - H-022's "every later difference is that lag fed back through
    self-shielding" is withdrawn.
  - Like for like, hiipdr's lit edge agrees with Cloudy's to 0.65-2.6x
    through A_V 0.9, with half the formation rate. What remains is Cloudy's
    later, sharper run-away, 0.12 mag on the crossing:
      - the silicate surface energies are 0.04 of it (H-022);
      - the damping width is the leading candidate for the rest.

### Not yet known

  - The damping width's share, measured. H-008's one-line patch on hiipdr
    would give it.
  - Whether `starColumns`' sampling moves anything that matters (an exact
    segment march is the fix).
  - hiipdr's H2 lines at 0.37-0.50, by cause.

### Status

Done.

## H-025 - The shielding columns, integrated: exact ray paths and the site's first leg (2026-10-05)

H-024 ended on a found-not-fixed: `starColumns` samples a ray once per step
of a cell width, and on a grid axis the samples fall on cell faces. Measured
over every cell (`tools/h025_columns.py`), the defect is general and
one-sided. It is in production's `computeAVradial` too, so the fix is
production's (D-397, D-398, merged here per D-388). This entry is the
measurement, the level model's side, and the checks.

### The measurement

The tool rebuilds the sampled march and the exact path length through each
cell on the same ray, both with the run's own n(H2). The rebuilt march
reproduces h2Cells.out's "N(H2) to cell" to 1% in every cell (15,191 on
`runs/h019-B-hii31`, 35,377 on `runs/h019-B-pn41`). The code's column over
the exact one:

| exact N(H2) [cm^-2] | hiipdr median | 5% of cells below | pn150k median | 5% below |
|---|---|---|---|---|
| 1e14-1e15 | 0.73 | 0.57 | 0.73 | 0.41 |
| 1e15-1e16 | 0.53 | 0.20 | 0.67 | 0.23 |
| 1e16-1e17 | 0.46 | 0.03 | 0.64 | 0.40 |
| 1e17-1e18 | 0.52 | 0.04 | 0.73 | 0.53 |
| 1e18-1e19 | 0.64 | 0.35 | 0.82 | 0.65 |
| 1e19-1e20 | 0.75 | 0.27 | 0.92 | 0.84 |
| 1e20-1e21 | 0.95 | 0.84 | 0.97 | 0.93 |

**Why.** The steps are placed from the target cell's centre, at 0.5, 1.5,
2.5 ... steps. The cell reaches 0.5-0.87 of a cell width from its centre
along a ray, so the first sample is inside the target, whose column is left
out. The path from the target's face to the end of that step is in the
neighbour and is counted for nothing. n(H2) rises 5-10x per cell through the
transition, so that neighbour is most of the column.

The production log had been showing it. Its scale check (`Nwalk/N`,
`AVwalk/AV`, D-348) compares two sampled marches of the same path with
different step phases. In `runs/h023-eh2p-hii31` `Nwalk/N` read 1.61, 0.88,
0.59 and 1.05 in the first four A_V bins, and `AVwalk/AV` 0.72 in the first.

### The change, on this branch

  - `starColumns` takes `rayCells` (the exact length of the ray in each
    cell), traced from the cell's centre to the star as `computeAVradial`
    traces it. Its own stepping and `nearestAxB` are gone.
  - The walk the level model reads from `traceDiffuseSites` is now the cells
    each ray crosses with the length in each (`wkLen`); it was steps of one
    length (`wkDs`).
  - D-398: a site's first leg adds the site's cell's own column from its
    near face to its centre (`difSrc(:,6)`), as production's does.

All flavours, h2Test and h2Slab rc 0.

### Checked

A 5-iteration run (`runs/h025-smoke-hii31`, D-397 only) and a debug build
that dumped three cells' rays (`runs/h025-raydump`; the dump code is not
committed):

  - **Star-ward columns**: h2Cells.out's column over the tool's exact
    integral is 1.000 in all 15,191 cells (min 1, max 1). The tool finds the
    crossings by sorting, the code face by face.
  - **A_V**: 0.159737 mag/pc times the exact path through active cells, in
    every cell, to 3e-8.
  - **The old A_V was not exact either.** It was off by -0.058 to +0.057 mag
    (median -0.028, rms 1.8%). The dust is uniform, but the inner cavity
    (Rin 0.97 pc, 1.5 cells) is not, and the sampled march misjudged its
    edge. A_V = 0.1594 (r - 1.148 pc) before, 0.1598 (r - 1.052 pc) now,
    and the scatter about that line falls from 0.044 to 0.028 mag (what is
    left is the cavity's staircase). Production predicted "A_V does not
    move"; that failed for this reason.
  - **Mirrored rays**: for cells (2,3,4), (1,1,5) and (10,7,3), all 36
    HEALPix rays against a brute-force walk in 2e14 cm steps with the
    coordinates folded at the lower faces. Every cell's length and the total
    path agree to 3e14 cm, the order of cells on all 36, and each segment's
    start to 1e14 cm. The on-axis cell (1,1,5) reflects on two axes.
  - The scale check now reads 1.0000 in every bin, as it must: both sides
    are the same routine.

### Cost

One site per cell crossed, not one per step: 531 sites per cell at the lit
edge where there were 356. The site walk's share of a sweep doubles (29 to
55 rank-seconds of about 1,500). The sweeps of these runs take 1.3x longer
than `runs/h023-eh2p-hii31`'s, but so does the solve step, whose code did not
change; the machine's speed varies by that much (H-019).

Over whole runs (the level model's calls summed; rank-seconds of the site
walk summed):

| run | calls | level model [s] | site walk [rank-s] | run time |
|---|---|---|---|---|
| hiipdr, D-395 (`h023-eh2p-hii31`) | 13 | 1,102 | 507 | 40:55 |
| hiipdr, + D-397 (`h025-rays-hii31`) | 13 | 1,258 | 802 | 49:12 |
| hiipdr, + D-398 (`h026-site-hii31`) | 13 | 1,207 | 832 | 44:38 |
| pn150k, D-395 (`h023-eh2p-pn41`) | 16 | 5,640 | 2,147 | 2:29:55 |
| pn150k, + D-397 + D-398 (`h026-site-pn41`) | 16 | 5,152 | 2,926 | 2:24:17 |

(Sums corrected at H-026: this table first had each call's time with its
fraction of a second dropped, 6-9 s low.)

The site walk costs 1.4-1.6x what it did: 4-5% of the level model's
rank-seconds where it was 3% (the overlap step is 45-48%). The pn150k runs
were made on different days and the later one is the faster.

### The models: measured (2026-10-09)

Seeded pairs at the converged counts, 14 ranks: hiipdr 15 iterations,
pn150k 18. The pn150k run finished on 2026-10-05 and was read on 2026-10-09.
Production's D-397 and D-398 hold the tables; what belongs to this branch:

**hiipdr** (D-397 alone, then D-398 added), against Cloudy's large model
with turbulence (H-024):

| | D-395 | + D-397 | + D-398 | Cloudy |
|---|---|---|---|---|
| H/H2 crossing, radius [pc] | 10.028 | 9.847 | 9.781 | 8.946 |
| H/H2 crossing, each run's A_V | 1.400 | 1.406 | 1.396 | 1.280 |
| 1-0 S(1) / Hbeta | 7.65e-4 | 7.20e-4 | 7.03e-4 | 9.24e-4 |
| 0-0 S(0), S(1), S(2) / Hbeta [1e-4] | 3.04, 4.18, 5.46 | 2.93, 4.02, 5.19 | 2.86, 3.94, 5.08 | 2.32, 4.84, 4.61 |
| 40 strongest lines, median ours / Cloudy: ortho v = 0, 1, >= 2 | 0.84, 0.83, 0.81 | 0.79, 0.78, 0.77 | 0.78, 0.76, 0.75 | |
| the same, para | 1.19, 1.17, 1.13 | 1.13, 1.11, 1.07 | 1.10, 1.09, 1.05 | |

**pn150k** (both together):

| | D-395 | + D-397 + D-398 | Cloudy |
|---|---|---|---|
| H/H2 crossing, radius [pc] | 0.3706 | 0.3637 | 0.3278 |
| H/H2 crossing, each run's A_V | 0.3933 | 0.3931 | 0.3675 |
| 1-0 S(1) / Hbeta | 9.87e-4 | 9.45e-4 | 8.47e-4 |
| 0-0 S(0), S(1), S(2) / Hbeta [1e-4] | 1.55, 5.74, 11.7 | 1.49, 5.56, 11.3 | 0.78, 4.81, 4.49 |
| 40 strongest lines, median ours / Cloudy: ortho v = 0, 1, >= 2 | 0.95, 1.16, 1.11 | 0.91, 1.11, 1.07 | |
| the same, para | 1.95, 2.73, 2.69 | 1.88, 2.62, 2.58 | |

  - **The transitions moved towards the star, by 0.25 pc (0.039 mag) on
    hiipdr and 0.007 pc (0.008 mag) on pn150k.** The A_V axes moved the other
    way (+0.03 and +0.007 mag: they were sampled too), so in A_V the
    crossings read as they did.
  - **Every H2 line falls: 6-8% on hiipdr, 3-4% on pn150k**, ortho and para
    alike. The atomic layer that feeds them is thinner.
  - **The ortho/para split against Cloudy does not move** (para over ortho
    1.38-1.41 on hiipdr before and 1.40-1.43 after; 2.0-2.4 on pn150k in
    both). The columns were not its cause. H-008's damping width stays the measured part of it
    on pn150k.
  - On hiipdr the ortho lines are now 0.75-0.78 of Cloudy's, further than
    they were (0.81-0.84); the para lines 1.05-1.10, nearer (1.13-1.19).
  - The level model's star-ward column equals the independent exact
    integral in all 35,377 cells of the pn150k run too.

### Not yet known

  - D-397's and D-398's separate shares on pn150k: one run carries both.
  - What holds the rest of the crossing gap, 0.12 mag on hiipdr and 0.026 on
    pn150k. The silicate surface energies are 0.04 of hiipdr's (H-022); the
    damping width's share there is not measured (H-008's patch on hiipdr
    would).
  - Whether hiipdr's ortho lines at 0.75-0.78 are the crossing (ours is
    still 0.84 pc further out) or the excitation.

### Pages (2026-10-09)

Published from this branch's runs (production D-398 has the links): hiipdr
Against Cloudy version 23, 150 kK PN Against Cloudy version 22, H2 Lines in
MOCASSIN version 8. The H2 page has a new first section, "Like for like",
with both fixtures' lines against Cloudy's intrinsic lists; its stage B and
stage A sections stay as measured at H-019 and say which reference and line
list they used.

### Status

Done.

## H-026 - The damping width in stage B: the crossing with Cloudy's width (2026-10-09)

The user: "Proceed" (to the step recommended after H-025: measure the damping
width's share of hiipdr's remaining 0.12 mag with H-008's patch).

### The test

H-008's one line, each line damped by its own A as Cloudy's H2 is, instead of
by the upper level's total decay rate. It is now kept as
`tools/patches/h008_cloudy_width.patch`; it is a diagnostic and is not in the
code. H-008 ran it in stage A, where the level model only read the finished
model, so it could move the lines and nothing else. Since stage B (H-012,
H-013) the levels' photodissociation rate and heating are the chemistry's, so
the same line now moves the transition.

`runs/h026-aul-hii31` (binary `mocassin.h026aul`: a79ceac plus the patch; the
source was restored and the branch's 3D binaries rebuilt, rc 0) against
`runs/h026-site-hii31`: same input, seed, 15 iterations, 14 ranks. It ran
37:25 (44:38); the level model's 13 calls took 886 s (1,207 s), the overlap
step 243 rank-seconds a sweep against 524, as narrower wings reach fewer
lines. Last integrated-test report 1.96% on Ne+ (2.02%).

### Where the gap is (the model's own width)

A_V at which 2n(H2)/n_H passes a value (ours: medians of cells in 0.02 mag
bins, interpolated; Cloudy: its zones, `runs/d396-cloudy-hii`):

| 2n(H2)/n_H | ours | ours, Cloudy's width | Cloudy | ours - Cloudy | Cloudy's width - Cloudy |
|---|---|---|---|---|---|
| 1e-4 | 0.909 | 0.900 | 0.942 | -0.033 | -0.042 |
| 1e-3 | 0.981 | 0.943 | 0.991 | -0.009 | -0.047 |
| 1e-2 | 1.072 | 0.997 | 1.020 | +0.052 | -0.023 |
| 0.1 | 1.221 | 1.044 | 1.090 | +0.131 | -0.046 |
| 0.5 | 1.397 | 1.187 | 1.280 | +0.117 | -0.093 |
| 0.9 | 1.652 | 1.450 | 1.653 | -0.001 | -0.204 |

With its own width the model turns H2 on where Cloudy does (0.01 mag at
1e-3) and is molecular where Cloudy is (0.9 at 1.65). The whole gap opens
between A_V 1.0 and 1.2, where Cloudy runs away and ours does not: there our
photodissociation rate per molecule is 5-7x Cloudy's at the same A_V.

### With Cloudy's width

| | the model's width | Cloudy's width | Cloudy |
|---|---|---|---|
| H/H2 crossing, radius [pc] | 9.781 | 8.515 | 8.946 |
| H/H2 crossing, A_V | 1.396 | 1.188 | 1.280 |
| ionization front [pc] | 3.8312 | 3.8310 | 3.7644 |
| C+ = C, radius [pc] | 15.251 | 15.251 | |
| Hbeta [1e36 erg/s] | 9.166 | 9.166 | 10.02 |
| 1-0 S(1) / Hbeta | 7.03e-4 | 5.23e-4 | 9.24e-4 |
| 2-1 S(1) / 1-0 S(1) | 0.530 | 0.532 | |
| 0-0 S(0), S(1), S(2) / Hbeta [1e-4] | 2.86, 3.94, 5.08 | 1.26, 2.31, 2.30 | 2.32, 4.84, 4.61 |
| [C II] 158 um / Hbeta | 0.1538 | 0.1504 | 0.1151 |
| CO 1-0, 2-1, 3-2 / Hbeta [1e-6] | 1.405, 2.115, 0.469 | 1.417, 2.136, 0.477 | |

The crossing moves 0.208 mag, 1.27 pc, two cells (a cell is 0.648 pc, 0.104
mag). It was 0.116 mag deeper than Cloudy's and is 0.092 mag shallower.

In each run's own A_V (medians of the cells within 0.025 mag; Cloudy's zone at
that A_V). The column is to the cell's near face:

| A_V | 2n(H2)/n_H over Cloudy's: model's width | Cloudy's width | rate per H2 over Cloudy's: model's width | Cloudy's width | N(H2) to the cell: model's width | Cloudy's width | Cloudy |
|---|---|---|---|---|---|---|---|
| 0.70 | 0.79 | 0.80 | 0.74 | 0.74 | 5.7e13 | 5.7e13 | 1.8e14 |
| 0.80 | 0.92 | 0.92 | 0.73 | 0.72 | 1.7e14 | 1.7e14 | 4.7e14 |
| 0.90 | 2.83 | 3.68 | 0.24 | 0.17 | 5.5e14 | 5.6e14 | 1.6e15 |
| 1.00 | 0.76 | 4.17 | 1.01 | 0.15 | 5.5e15 | 6.9e15 | 3.5e16 |
| 1.05 | 0.14 | 2.52 | 5.78 | 0.29 | 3.7e16 | 6.9e16 | 7.3e17 |
| 1.10 | 0.13 | 1.93 | 6.71 | 0.37 | 1.4e17 | 6.3e17 | 4.3e18 |
| 1.15 | 0.17 | 1.79 | 5.77 | 0.36 | 4.9e17 | 7.4e18 | 1.2e19 |
| 1.20 | 0.24 | 1.63 | 4.87 | 0.37 | 1.5e18 | 2.1e19 | 2.6e19 |
| 1.30 | 0.47 | 1.41 | 3.12 | 0.33 | 8.2e18 | 7.0e19 | 6.3e19 |
| 1.40 | 0.75 | 1.25 | 1.89 | 0.29 | 3.2e19 | 1.4e20 | 1.2e20 |
| 1.50 | 0.95 | 1.18 | 1.13 | 0.21 | 8.0e19 | 2.3e20 | 1.7e20 |
| 1.70 | 1.00 | 1.05 | 1.00 | 0.23 | 2.3e20 | 4.1e20 | 3.6e20 |
| 2.00 | 1.01 | 1.01 | 0.69 | 0.19 | 5.1e20 | 6.9e20 | 6.5e20 |

At fixed radius (shell medians), Cloudy's width over the model's:

| r [pc] | A_V | n(H2) | rate per H2 | T [K]: model's width | Cloudy's width | Cloudy |
|---|---|---|---|---|---|---|
| 5.8 | 0.77 | 1.007 | 0.997 | 50.5 | 50.5 | 45.6 |
| 6.5 | 0.89 | 1.09 | 0.92 | 49.0 | 49.0 | 45.0 |
| 7.1 | 0.98 | 2.00 | 0.45 | 46.9 | 46.9 | 43.8 |
| 7.8 | 1.08 | 16.1 | 0.051 | 43.8 | 44.9 | 42.5 |
| 8.4 | 1.18 | 8.29 | 0.067 | 40.9 | 43.7 | 42.2 |
| 9.1 | 1.29 | 3.34 | 0.103 | 38.2 | 42.4 | 41.9 |
| 9.7 | 1.39 | 1.82 | 0.144 | 36.4 | 39.9 | 41.1 |
| 10.4 | 1.50 | 1.27 | 0.186 | 34.2 | 36.1 | 39.5 |
| 11.0 | 1.59 | 1.11 | 0.219 | 31.9 | 32.7 | 37.2 |
| 12.3 | 1.80 | 1.03 | 0.230 | 26.5 | 26.6 | 31.5 |
| 14.0 | 2.07 | 1.005 | 0.265 | 21.1 | 21.1 | 25.2 |

Inside 6 pc nothing moves (the columns there are below 2e14 cm^-2, the
Doppler core).

The rate at equal column, to take the feedback out (ours: column to the
cell's centre, medians per half dex; Cloudy: its zone at that column; each at
its own A_V):

| log N(H2) | A_V: model's width | Cloudy's width | Cloudy | rate over Cloudy's: model's width | Cloudy's width |
|---|---|---|---|---|---|
| 14.0-14.5 | 0.75 | 0.75 | 0.70 | 0.44 | 0.44 |
| 15.0-15.5 | 0.89 | 0.89 | 0.91 | 0.49 | 0.60 |
| 16.0-16.5 | 0.95 | 0.93 | 0.99 | 1.09 | 1.14 |
| 16.5-17.0 | 0.99 | 0.95 | 1.01 | 2.11 | 2.06 |
| 17.0-17.5 | 1.04 | 0.99 | 1.02 | 2.48 | 2.09 |
| 17.5-18.0 | 1.10 | 1.00 | 1.04 | 2.08 | 1.65 |
| 18.0-18.5 | 1.15 | 1.03 | 1.07 | 1.45 | 0.86 |
| 18.5-19.0 | 1.22 | 1.08 | 1.11 | 1.11 | 0.59 |
| 19.0-19.5 | 1.31 | 1.15 | 1.17 | 0.83 | 0.52 |
| 19.5-20.0 | 1.43 | 1.25 | 1.28 | 0.60 | 0.49 |
| 20.0-20.5 | 1.64 | 1.45 | 1.48 | 0.36 | 0.33 |
| 20.5-21.0 | 2.07 | 1.96 | 1.91 | 0.26 | 0.16 |

Over Cloudy's 40 strongest H2 lines (`tools/h009_lines.py`, its intrinsic
list), median of ours over Cloudy's:

| upper level | lines | the model's width | Cloudy's width | Cloudy's width / the model's |
|---|---|---|---|---|
| v = 0, ortho | 4 | 0.78 | 0.46 | 0.60 |
| v = 0, para | 1 | 1.10 | 0.50 | 0.45 |
| v = 1, ortho | 6 | 0.76 | 0.57 | 0.75 |
| v = 1, para | 6 | 1.09 | 0.54 | 0.50 |
| v >= 2, ortho | 9 | 0.75 | 0.56 | 0.75 |
| v >= 2, para | 14 | 1.05 | 0.52 | 0.50 |

The levels' H2 heating summed over the grid falls to 0.65 (formation 0.68,
dissociation 0.60): fewer atoms are cycled.

### What it means

  1. **The 0.12 mag was not 'the surface energies and, for the rest, the
     width'** (H-024, H-025, and the hiipdr page's version 23). The width
     alone is 0.21 mag, 1.8x the gap, and with Cloudy's width ours forms its
     H2 0.09 mag *before* Cloudy's. The gap is the difference of two larger
     things: +0.21 from the width and -0.09 from everything else. With
     Cloudy's surface energies as well (0.04 mag the same way, H-022, not run
     together) it would be about -0.13.
  2. **The 'everything else' has the sign H-008 found on pn150k**: with equal
     widths ours absorbs less in the lines than Cloudy does. Here the rate
     per molecule at equal column is 0.49-0.59 of Cloudy's from 3e18 to 1e20
     cm^-2 and 0.16-0.33 beyond, and every H2 line is 0.46-0.57 of Cloudy's
     (pn150k, stage A: 0.23-0.62).
  3. **The two codes' shielding differs in shape, not only in the wings.**
     At 3e16-1e18 cm^-2 ours is 1.6-2.5x Cloudy's rate with either width;
     below 3e15 it is 0.44-0.60 with either. The width acts from about 1e18
     on: at equal column our rate with the model's width is 1.2-1.9x that
     with Cloudy's, behind 0.1-0.2 mag more dust, so the width's own factor
     is larger than that. The 16x in n(H2) at 7.8 pc is that factor fed back
     through the column.
  4. **On hiipdr the split by spin is the width, all of it.** Para over ortho
     against Cloudy goes from 1.40-1.43 to 0.93-1.08. The width multiplies
     our para lines by 2.0-2.2 and our vibrational ortho lines by 1.34 (the
     rotational ones by 1.67); on pn150k, in stage A, 3.2 and 2.2 (H-009).
     H-025's "whether hiipdr's ortho lines at 0.75-0.78 are the crossing or
     the excitation" is answered: neither, it is the width acting less on
     them than on the para lines.
  5. **Part of 'our PDR is colder than Cloudy's' at 8-10 pc is the hydrogen
     being atomic.** With Cloudy's width the gas at 7.8-10.4 pc is 1.0-4.2 K
     warmer, and at 7.8-9.7 pc within 2.3 K of Cloudy's (it was up to 4.6 K
     colder), on 13% less heating (at 9.1 pc: photoelectric 2.56e-26 ->
     2.41e-26 erg/s per H, the chemistry's terms 4.66e-27 -> 2.09e-27).
     MOCASSIN's collisional line cooling balances that at the higher
     temperature, which is what the coolants' colliders going from H to half
     as many H2 would do; the coolants were not separated. Beyond 11 pc,
     where both runs are molecular, the 4-5 K stays.
  6. **Nothing changes in the code.** The natural width of a line is its
     upper level's total decay rate; Cloudy uses that for every species but
     its H2 (H-008). The difference is reported with its size: 0.21 mag on
     hiipdr's crossing, 1.3-2.2x on its lines.

### Not yet known

  - pn150k: `runs/h026-aul-pn41` against `runs/h026-site-pn41` (18
    iterations), launched 2026-10-09 23:48. (Measured 2026-10-10: the
    pn150k section below.)
  - What makes up the -0.09 mag and the half-strength lines at equal width.
    Candidates, none isolated here: line overlap, which ours has (Draine &
    Bertoldi's factor is 0.9 at 1e19, 0.7 at 1e20, 0.3 at 1e21, the trend of
    the equal-column table); our FUV falling faster with depth (0.80 of
    Cloudy's at A_V 1.0, 0.61 at 1.6, H-024); Cloudy's closure (1.2 on the
    lines, H-009); the cell: 0.1 mag wide where n(H2) rises 16x in one.
  - Why ours is 2x Cloudy's rate at 3e16-1e18 cm^-2 with either width. That
    is where a cell's own column is most of the column (H-007).
  - The transition is two cells from Cloudy's with one width and one cell
    with the other: the resolution series (H-007: the profile was not
    converged at 41^3) has not been repeated in stage B.

### Pages (2026-10-10)

hiipdr Against Cloudy, version 24 (https://claude.ai/artifact/PBCP2hf3SzMMn5t6PYLDtx):
a new first section, "With Cloudy's H2 line width, the transition moves past
Cloudy's", with the pair's transition, rate, line emissivities and the 40
lines by spin as figures, and the tables above. Version 23's "the second is
not yet measured on this model" and its "0.12 mag deeper" bullet now say
what was measured. The page's own numbers are unchanged: its run is the
model's. The pn150k and H2 pages wait for the pn150k run.

### pn150k (2026-10-10)

`runs/h026-aul-pn41` (the same binary, `mocassin.h026aul`) against
`runs/h026-site-pn41`: same input, seed 1001, 18 iterations, 14 ranks, rc 0.
It ran 2:42:12; the baseline's 2:24:17 was five days earlier, so the two
times do not compare (the machine's speed is not steady). The level model's
16 calls took 5,311 s (5,152 s); in the last sweep the overlap step took
1,507 rank-seconds against 1,834, every other part 6-34% more. Last
integrated-test report 1.51% on He2+ (1.49%).

| | the model's width | Cloudy's width | Cloudy |
|---|---|---|---|
| H/H2 crossing, radius [pc] | 0.3636 | 0.2745 | 0.3278 |
| H/H2 crossing, A_V | 0.393 | 0.294 | 0.368 |
| H+ front, He2+ front [pc] | 0.1282, 0.0877 | 0.1281, 0.0877 | 0.1279, 0.0880 |
| Hbeta [1e34 erg/s] | 2.678 | 2.678 | 2.779 |
| 1-0 S(1) / Hbeta | 9.45e-4 | 5.86e-4 | 8.47e-4 |
| 2-1 S(1) / 1-0 S(1) | 0.503 | 0.507 | 0.506 |
| 0-0 S(0), S(1), S(2) / Hbeta [1e-4] | 1.49, 5.56, 11.31 | 0.57, 2.62, 3.70 | 0.78, 4.80, 4.48 |
| n(H2) at A_V 0.20 / 0.30 / 0.50 [cm^-3] | 0.019 / 45 / 413 | 0.019 / 275 / 468 | 0.014 / 110 / 395 |
| T_gas at A_V 0.20 / 0.30 / 0.50 / 0.65 [K] | 168 / 46.7 / 30.5 / 24.7 | 165 / 49.4 / 31.0 / 24.8 | 172 / 60.8 / 45.4 / 36.1 |
| n(CO) at A_V 0.30 / 0.65 [cm^-3] | 1.1e-7 / 6.4e-6 | 7.3e-7 / 8.2e-6 | 1.9e-6 / 1.8e-6 |
| [C II] 158, [O I] 63 um / Hbeta | 0.1974, 0.2603 | 0.1913, 0.2595 | 0.3373, 0.1754 |
| [C I] 609, 370 um / Hbeta [1e-4] | 1.60, 1.86 | 1.55, 1.79 | 2.55, 4.23 |
| CO 2-1 / Hbeta [1e-7] | 1.87 | 2.66 | 2.79 |
| He II 4686, [O III] 5007 / Hbeta | 0.3454, 13.91 | 0.3455, 13.92 | 0.2793, 13.18 |

The crossing moves 0.099 mag, 0.089 pc, 5.9 cells (a cell is 0.0152 pc,
0.0168 mag). It was 0.026 mag deeper than Cloudy's and is 0.073 mag
shallower. A_V at which 2n(H2)/n_H passes a value (cells in 0.01 mag bins):

| 2n(H2)/n_H | ours | ours, Cloudy's width | Cloudy | ours - Cloudy | Cloudy's width - Cloudy |
|---|---|---|---|---|---|
| 1e-4 | 0.211 | 0.211 | 0.217 | -0.006 | -0.006 |
| 1e-3 | 0.230 | 0.227 | 0.230 | 0.000 | -0.003 |
| 1e-2 | 0.251 | 0.238 | 0.239 | +0.012 | -0.001 |
| 0.1 | 0.305 | 0.251 | 0.268 | +0.036 | -0.017 |
| 0.5 | 0.393 | 0.294 | 0.368 | +0.025 | -0.074 |
| 0.9 | 0.574 | 0.434 | 0.661 | -0.087 | -0.227 |

With Cloudy's width ours follows Cloudy's rise to within 0.006 mag up to
2n(H2)/n_H = 0.01 and then turns molecular faster than Cloudy does.

In each run's own A_V (cells within 0.01 mag; Cloudy's zone at that A_V; the
column is to the cell's near face):

| A_V | 2n(H2)/n_H over Cloudy's: model's width | Cloudy's width | rate per H2 over Cloudy's: model's width | Cloudy's width | N(H2) to the cell: model's width | Cloudy's width | Cloudy |
|---|---|---|---|---|---|---|---|
| 0.18 | 0.92 | 0.89 | 0.99 | 1.00 | 3.5e13 | 3.7e13 | 1.7e14 |
| 0.22 | 1.97 | 2.23 | 0.48 | 0.43 | 1.4e15 | 1.4e15 | 2.4e15 |
| 0.26 | 0.25 | 2.91 | 6.06 | 0.41 | 1.3e17 | 8.0e17 | 1.2e18 |
| 0.30 | 0.40 | 2.47 | 5.07 | 0.40 | 1.9e18 | 1.7e19 | 8.9e18 |
| 0.34 | 0.60 | 1.85 | 3.90 | 0.41 | 8.6e18 | 5.1e19 | 2.6e19 |
| 0.38 | 0.81 | 1.54 | 2.88 | 0.40 | 2.5e19 | 9.4e19 | 5.1e19 |
| 0.42 | 0.93 | 1.35 | 2.43 | 0.40 | 5.2e19 | 1.4e20 | 8.5e19 |
| 0.46 | 1.01 | 1.25 | 2.01 | 0.39 | 8.8e19 | 1.9e20 | 1.2e20 |
| 0.50 | 1.04 | 1.18 | 1.77 | 0.37 | 1.3e20 | 2.4e20 | 1.6e20 |
| 0.58 | 1.05 | 1.10 | 1.58 | 0.38 | 2.3e20 | 3.5e20 | 2.6e20 |
| 0.66 | 1.04 | 1.07 | 1.48 | 0.35 | 3.2e20 | 4.5e20 | 3.5e20 |

At fixed radius (shell medians), Cloudy's width over the model's:

| r [pc] | A_V | n(H2) | rate per H2 | T [K]: model's width | Cloudy's width | Cloudy |
|---|---|---|---|---|---|---|
| 0.19 | 0.200 | 1.00 | 0.98 | 174.0 | 167.7 | 133.8 |
| 0.21 | 0.222 | 1.17 | 0.83 | 94.0 | 92.2 | 97.6 |
| 0.23 | 0.245 | 8.27 | 0.105 | 64.7 | 65.7 | 78.0 |
| 0.25 | 0.265 | 10.98 | 0.066 | 53.7 | 55.2 | 67.3 |
| 0.27 | 0.288 | 7.69 | 0.072 | 48.6 | 50.9 | 60.4 |
| 0.29 | 0.311 | 5.05 | 0.085 | 45.2 | 48.0 | 56.4 |
| 0.31 | 0.332 | 3.50 | 0.100 | 42.5 | 45.7 | 54.5 |
| 0.33 | 0.354 | 2.52 | 0.118 | 40.3 | 43.3 | 52.8 |
| 0.35 | 0.377 | 1.95 | 0.136 | 38.4 | 41.0 | 51.4 |
| 0.37 | 0.399 | 1.62 | 0.153 | 36.8 | 38.9 | 50.3 |
| 0.40 | 0.432 | 1.36 | 0.175 | 34.6 | 36.1 | 48.3 |
| 0.45 | 0.487 | 1.16 | 0.202 | 31.3 | 32.0 | 44.9 |
| 0.55 | 0.598 | 1.05 | 0.240 | 26.0 | 26.2 | 37.6 |

The rate at equal column (as for hiipdr above; Cloudy's is its
photodissociation of H2 and H2* over their sum):

| log N(H2) | A_V: model's width | Cloudy's width | Cloudy | rate over Cloudy's: model's width | Cloudy's width |
|---|---|---|---|---|---|
| 14.0-14.5 | 0.185 | 0.185 | 0.180 | 0.85 | 0.84 |
| 15.0-15.5 | 0.214 | 0.213 | 0.216 | 0.77 | 0.80 |
| 16.0-16.5 | 0.233 | 0.230 | 0.234 | 1.77 | 1.63 |
| 16.5-17.0 | 0.244 | 0.235 | 0.239 | 1.84 | 1.39 |
| 17.0-17.5 | 0.255 | 0.240 | 0.244 | 1.98 | 1.16 |
| 17.5-18.0 | 0.272 | 0.247 | 0.252 | 2.08 | 0.83 |
| 18.0-18.5 | 0.294 | 0.257 | 0.265 | 1.95 | 0.68 |
| 18.5-19.0 | 0.323 | 0.273 | 0.287 | 1.71 | 0.69 |
| 19.0-19.5 | 0.364 | 0.298 | 0.326 | 1.55 | 0.80 |
| 19.5-20.0 | 0.430 | 0.350 | 0.390 | 1.34 | 0.80 |
| 20.0-20.5 | 0.569 | 0.480 | 0.513 | 0.94 | 0.56 |

(The last half dex, 20.5-21.0, holds 2,365 of the model's cells against
14,402 of the other run's and is left out.)

Over Cloudy's 40 strongest H2 lines, median of ours over Cloudy's:

| upper level | lines | the model's width | Cloudy's width | Cloudy's width / the model's |
|---|---|---|---|---|
| v = 0, ortho | 5 | 0.91 | 0.45 | 0.50 |
| v = 0, para | 3 | 1.88 | 0.70 | 0.37 |
| v = 1, ortho | 7 | 1.11 | 0.69 | 0.62 |
| v = 1, para | 6 | 2.62 | 0.93 | 0.36 |
| v >= 2, ortho | 10 | 1.07 | 0.69 | 0.64 |
| v >= 2, para | 9 | 2.58 | 0.90 | 0.35 |

Line by line, with Cloudy's width the 22 ortho lines are 0.43-0.73 of
Cloudy's and the 18 para lines 0.67-0.95. The levels' H2 heating summed over
the grid falls to 0.49 (formation 0.53, dissociation 0.47, the collisional
term 0.24).

### pn150k's 'everything else': Cloudy's chlorine

At equal width the rate per molecule at equal A_V is 0.35-0.41 of Cloudy's
photodissociation rate from A_V 0.26 to 0.66. But photodissociation is not
all that destroys Cloudy's H2 there. From its saved destruction rates
(`.H2de`, `.H2sde` of `runs/d396-cloudy-pn`; net sinks of H2 + H2* only,
`tools/h026_cloudy_sinks.py`):

| A_V | Cloudy's sink per H2 [s^-1] | photodissociation | Cl+ + H2 -> HCl+ + H | HCl+ + H2 -> H2Cl+ + H |
|---|---|---|---|---|
| 0.20 | 1.65e-9 | 1.00 | 0.00 | 0.00 |
| 0.23 | 4.71e-11 | 0.99 | 0.01 | 0.00 |
| 0.26 | 5.23e-13 | 0.64 | 0.23 | 0.02 |
| 0.30 | 1.39e-13 | 0.54 | 0.27 | 0.08 |
| 0.34 | 5.70e-14 | 0.51 | 0.27 | 0.14 |
| 0.38 | 3.13e-14 | 0.48 | 0.28 | 0.17 |
| 0.46 | 1.32e-14 | 0.40 | 0.29 | 0.20 |
| 0.58 | 5.48e-15 | 0.27 | 0.29 | 0.21 |
| 0.66 | 3.69e-15 | 0.20 | 0.27 | 0.19 |

The two chlorine reactions are 25-50% of Cloudy's H2 sink from A_V 0.26 on
(H-009 had noted them beyond 0.21 pc and left them out of its closure
patch). The REDUCED network has no chlorine (its 33 species are H, He, C, O
and Mg bearing). hiipdr's Cloudy model has chlorine off, as MOCASSIN's
hiipdr has no chlorine, and photodissociation is 97-100% of its sink at A_V
0.9-1.3: this is pn150k's only.

To size it, Cloudy was run without chlorine: `runs/h026-cloudy-pn-noCl`,
the reference's input with `element chlorine off` and its three chlorine
output lines removed (593 zones, 2 iterations, 212 s). The two
models side by side: `tools/h026_cloudy_pair.py`. A diagnostic on the
reference; the page's Cloudy model is unchanged.

| Cloudy | the reference | without chlorine |
|---|---|---|
| H/H2 crossing, A_V | 0.3675 | 0.3259 |
| H/H2 crossing, radius [pc] | 0.3278 | 0.2908 |
| A_V where 2n(H2)/n_H = 1e-3 / 1e-2 / 0.1 / 0.9 | 0.230 / 0.239 / 0.268 / 0.661 | 0.230 / 0.238 / 0.258 / 0.518 |
| n(H2) at A_V 0.26 / 0.30 / 0.38 / 0.50 [cm^-3] | 36.6 / 110 / 271 / 395 | 55.5 / 176 / 347 / 446 |
| sink per H2 at A_V 0.30 / 0.38 / 0.50 [s^-1] | 1.39e-13 / 3.13e-14 / 9.5e-15 | 7.3e-14 / 1.67e-14 / 4.4e-15 |
| photodissociation's share at A_V 0.30 / 0.38 / 0.50 | 0.54 / 0.48 / 0.35 | 0.82 / 0.84 / 0.69 |
| T_gas at A_V 0.30 / 0.38 / 0.50 [K] | 60.8 / 52.2 / 45.4 | 61.7 / 55.2 / 47.6 |
| 1-0 S(1) / Hbeta | 8.47e-4 | 9.35e-4 |
| 0-0 S(0), S(1), S(2) / Hbeta [1e-4] | 0.78, 4.80, 4.48 | 1.11, 4.31, 4.35 |
| Hbeta [1e34 erg/s] (its zones summed) | 2.776 | 2.776 |

Cloudy's crossing moves 0.042 mag toward the star without chlorine, more
than the 0.026 mag the pages carry.

### What it means, with both models

  7. **On pn150k too the gap is a difference of larger things.** The width
     alone is 0.099 mag, 3.9x the published 0.026, and with Cloudy's width
     ours forms its H2 0.073 mag before Cloudy's. Against Cloudy without
     chlorine it is 0.031 mag before. So, if the pieces add, +0.026 =
     +0.099 (the width) - 0.042 (Cloudy's chlorine, which our network does
     not have) - 0.031 (the rest). The pieces were measured in different
     codes and one at a time; that they add is an assumption. hiipdr, with
     no chlorine in either model: +0.116 = +0.208 - 0.092.
  8. **The agreement of the two crossings to 0.026 mag on pn150k was a
     cancellation**, as H-008 found for its lines: a line width that
     shields ours less, against a sink Cloudy has and ours lacks plus the
     same residual as on hiipdr.
  9. **The chlorine is a gap in our chemistry, not a convention.** Cl+ +
     H2 -> HCl+ + H is fast and exothermic, and chlorine (I.P. 12.97 eV)
     stays ionized through the atomic gas: in Cloudy's model it is 99% Cl+
     at A_V 0.20, 38% at 0.26, 12% at 0.30 and 1-3% at 0.38-0.46 (its
     `.ele_Cl`), so behind the transition the Cl+ that reacts is what
     photoionization of Cl resupplies. On this model it carries a
     quarter to a half of Cloudy's H2 destruction where photodissociation
     is shielded. Our network cannot represent it without new species (Cl,
     Cl+, HCl, HCl+, H2Cl+), and the network is generated code selected at
     compile time. Not done here; it is a decision for the user. Adding it
     would move our crossing *away* from Cloudy's (deeper), by something
     like the 0.04 mag it moves Cloudy's; that number is Cloudy's, not
     ours.
  10. **The split by spin is mostly the width on pn150k, not all of it.**
     Para over ortho against Cloudy goes from 2.1-2.4 to 1.3-1.6 (hiipdr:
     1.40-1.43 to 0.93-1.08). The width multiplies our para lines by
     2.7-2.9 and our ortho lines by 1.6-2.0 (stage A, H-009: 3.2 and 2.2).
     What is left on pn150k is what H-009 found: the ortho/para ratio of
     shielded gas that is 11-14 K colder than Cloudy's. With equal widths
     the vibrational para lines are 0.90-0.93 of Cloudy's and the ortho
     lines 0.69.
  11. **The shape of the shielding repeats.** At equal column ours is
     1.2-2.0x Cloudy's rate at 1e16-3e17 cm^-2 with either width (hiipdr
     1.1-2.5x at 1e16-1e18), and with Cloudy's width 0.68-0.83 of it from
     3e17 to 1e20 (hiipdr 0.49-0.86 from 1e18). The residual has one sign
     on both models and is smaller on pn150k.
  12. **On pn150k little of the colder PDR is the atomic hydrogen.** With
     Cloudy's width the gas at 0.25-0.40 pc is 1.5-3.2 K warmer and still
     8-12 K below Cloudy's (it was 11-14 K below). On hiipdr the same test
     closed the gap at 7.8-9.7 pc to 2.3 K. Cloudy without chlorine is
     itself 1-3 K warmer at A_V 0.30-0.50.
  13. **CO follows.** With Cloudy's width n(CO) at A_V 0.30 rises 6.7x and
     CO 2-1 by 42%, to 0.95 of Cloudy's (0.67); [C II] 158 falls 3.1%, [C I]
     3.0-3.6%, [O I] 63 0.3%. The ionized nebula does not move (0.03%).
  14. **The model keeps its width**, as point 6. The difference is 0.10 mag
     on pn150k's crossing and 1.6-2.9x on its lines.

### Not yet known (after pn150k)

  - The residual at equal width, with one sign on both models: -0.09 mag
    and half-strength lines on hiipdr, -0.03 mag (against Cloudy without
    chlorine) and lines at 0.45-0.93 on pn150k. The candidates of the list
    above stand, none isolated.
  - What chlorine would do in our own network. Its size here is Cloudy's:
    0.042 mag on its crossing, +10% on its 1-0 S(1), +43% on 0-0 S(0), -10%
    on 0-0 S(1). Cloudy without chlorine was not rerun as the reference for
    the line comparison, so the per-line medians above are against the
    model with chlorine.
  - Whether the pieces add: the width in Cloudy (its own H2 with the
    natural width) is not something its input can set, so the cross term
    cannot be measured from that side.
  - Cloudy's other sinks. Without chlorine photodissociation is still only
    0.82-0.84 of its H2 sink at A_V 0.26-0.38 and 0.37-0.75 beyond (O+,
    cosmic rays, H2+); ours is 93-100% photodissociation out to 0.43 pc
    (H-009).

### Pages (2026-10-10, pn150k and the H2 lines)

  - 150 kK PN Against Cloudy, version 23
    (https://claude.ai/artifact/DofNhQwr6apCKo2BR8y1JV): a new first
    section, "The 0.026 mag agreement is a cancellation: a line width, and
    chlorine": the pair's transition, rate, line emissivities and 40 lines
    by spin, what destroys Cloudy's H2 (shares against A_V), the four
    transitions (two runs, two Cloudy models), and the tables above with
    Cloudy without chlorine as a fourth column. Version 22's "the para
    lines stay 1.9-2.6x Cloudy's through its line damping width" now
    carries the stage B measurement, and "H2 forms just past Cloudy's" the
    three pieces.
  - H2 Lines in MOCASSIN, version 9
    (https://claude.ai/artifact/B98zztmSp6yCK9NAy83PE8): a new first
    section, "The damping width where the level model is the physics", both
    models side by side. Version 8's "on hiipdr it is not decomposed" and
    its open item "hiipdr's lines by cause" are replaced by what was
    measured.
  - hiipdr Against Cloudy, version 24, republished: 1-0 S(1) with Cloudy's
    width is 5.23e-4 (the page had 5.24e-4, from a ratio that
    `tools/h009_lines.py` prints to three decimals; the lines now come from
    each run's `lineFluxH2.out`, as in the table above), and a paragraph on
    the companion model. The platform counts the republish as its version
    25; the page still says 24.

The page builders and numbers scripts are in the session's scratchpad
(`h026wpages/`: `numsw.py`, `figcl.py`, `build_hii24.py`, `build_pn23.py`,
`build_h2v9.py`), not in the repository, as for the earlier versions.

Point 7's residual was first written as 0.032 mag; it is 0.0315 and rounds
to 0.031, as the pages have it (corrected the same day; commit 568a98d's
message still says 0.032).

### Status

Done (2026-10-10). The patch is `tools/patches/h008_cloudy_width.patch`; the
code is unchanged. Open, for the user: whether the network gets chlorine.

## H-027 - Production's D-402 merged: what one x(X+) does to the H2 results (2026-10-10)

D-402 (`DEVLOG.md`) made the neutral/first-ion balance of H, He, C, O and Mg
the same one in MOCASSIN's `ionBalance` and in the chemistry solve. It is a
production fix, made there and merged here (0c0d5c7, 9542ac6, 3bc4983,
03d80d3, 82e7769, ff87858; one conflict, the allocations in
`iteration_mod.f90`, both sides kept). All four flavours, `h2Test` and
`h2Slab` built at 82e7769. The full runs were made on this branch, with the
level model in the loop, as seeded pairs with H-026's published runs
(`runs/h026-site-hii31`, 15 iterations; `runs/h026-site-pn41`, 18).

### Measured

| | baseline | D-402 | Cloudy |
|---|---|---|---|
| hiipdr H/H2 crossing, A_V | 1.3961 | 1.3962 | 1.2799 |
| hiipdr 1-0 S(1) / Hbeta | 7.032e-4 | 6.988e-4 (-0.6%) | 9.235e-4 |
| hiipdr 2-1 S(1) | 3.727e-4 | -0.6% | 4.934e-4 |
| hiipdr 0-0 S(0), S(1), S(2) | | -1.8, -0.8, +0.2% | |
| pn150k H/H2 crossing, A_V | 0.3931 | 0.3927 | 0.3675 |
| pn150k 1-0 S(1) / Hbeta | 9.449e-4 | 9.383e-4 (-0.7%) | 8.479e-4 |
| pn150k 2-1 S(1) | 4.751e-4 | -0.7% | 4.293e-4 |
| pn150k 0-0 S(0), S(1), S(2) | | -4.0, -2.4, -0.5% | |

hiipdr's figures are the run with `teFloor 2.725` (`runs/d402-c-hii31-cmb`);
with the default 10 K floor (`runs/d402-c-hii31`) the H2 lines differ by
0.05-0.17%. H2 itself is unchanged to 0.5% through hiipdr's PDR and to 1%
past pn150k's transition; the thresholds x(H2) = 1e-4 ... 0.9 on pn150k move
by at most 0.0009 pc (6% of a cell). The pumping medians against Cloudy's
are unchanged (pn150k v=0 ortho 0.912 -> 0.910, para 1.883 -> 1.882).

pn150k's two lowest rotational lines lose 2.4 and 4.0% because the
transition zone is 3-6% colder (4,805 -> 4,642 K at r 0.145-0.16 pc, 519 ->
485, 173 -> 167): more neutral helium at the front absorbs more of the hard
photons, and that is `ionBalance` now having He+ + H -> He + H+ at the
network's coefficient, 1.7-3.1 times Kingdon & Ferland's at 5,000-12,000 K
(D-402's own section; `doc/pdr-status.md` L-48 - which set should be the one
in hot gas is open).

Ionized-zone H2: unchanged on hiipdr; +7-8% at 0.03-0.06 pc on pn150k (15-17
-> 17-19 times Cloudy's, L-43), not attributed.

### The level model's cost

Untouched code. Per call 111.7 s against 92.8 on hiipdr (13 calls) and 412 s
against 322 on pn150k (16): the 2026-10-05 runs against this afternoon's,
x1.20 and x1.28. That ratio is the machine's (memory: timings vary 1.4x
between sessions) and was used in D-402 to show the rest of the run costs
nothing measurable more.

### What it changes for this branch's open items

  - Chlorine (H-026, D-400): the user's rule is one x(Cl+). An element added
    to the link table now gets that by construction.
  - hiipdr's outer shell (A_V 2.7-3.0) reaches the default 10 K floor and is
    flagged; flagged cells are left out of `lineFlux.out` and
    `lineFluxMol.out`. Whether the floor stays at 10 K is the user's
    decision (D-402, L-30).

### Pages (2026-10-10)

"H2 Lines in MOCASSIN" is version 10
(https://claude.ai/artifact/B98zztmSp6yCK9NAy83PE8): a new first section
with the tables above for both nebulae, the 40 lines by spin before and
after, and four figures; the summary's "Now" numbers are the new runs'
(pn150k ortho 0.91-1.11 and para 1.88-2.62 of Cloudy's, hiipdr 0.74-0.77
and 1.05-1.10; 1-0 S(1) 1.11 and 0.76). The sections after it are as they
were measured on H-026's runs and say so. The two comparison pages were
rebuilt on the same runs (D-402, "Pages"). Builders in the session's
scratchpad, `d402pages/build_h2v10.py`.

D-402 was corrected the same day: its line comparison had read only the
recombination lines. Nothing in this entry depended on it (the H2 lines
are read from `lineFluxH2.out`).

### Not yet known

  - Why pn150k's ionized-zone H2 is 7-8% higher.
  - What pn150k's 0-0 S(0) and S(1) would be with the charge-transfer
    fits made for ionized gas in both solvers (D-402, L-48): not run.

### Status

Done (2026-10-10). No code of this branch changed.


## H-028 - Production's D-403 merged: the charge-transfer data checked, and what H-027 got wrong (2026-10-11)

The user, on D-402's three open items: "Proceed with your recommendations".
D-403 (`DEVLOG.md`) is production's: for charge transfer with H both
solvers use, per reaction, the fit made for the gas at hand (helium's and
magnesium's Kingdon & Ferland inside its stated range and the network's
outside; oxygen's stay on the network's, which are Stancil et al. 1999, the
data Cloudy uses too); hydrogen's side of He+ + H is computed in
`ionBalance` with its own He+; `teFloor` defaults to 2.725 K. Merged here
as 6778adb, with one conflict in `pdr_mod.f90` before the solve - both
sides kept (the level model's H2 photodissociation rate, H-012, and
D-403's charge-transfer rows). All four flavours, `h2Test` and `h2Slab`
rc 0. Runs on this branch, seeded, the level model in the loop:
`runs/d403-hii31` (15 iterations, 52:44) and `runs/d403-pn41` (18, 3:00:41).

### Measured

| | before one balance (H-026) | one balance (H-027) | now | Cloudy |
|---|---|---|---|---|
| pn150k H/H2 crossing, A_V | 0.3931 | 0.3927 | 0.3927 | 0.3675 |
| pn150k 1-0 S(1) / Hbeta | 9.449e-4 | 9.383e-4 | 9.410e-4 | 8.473e-4 |
| pn150k 0-0 S(0) | 1.493e-4 | 1.434e-4 | 1.435e-4 | 7.76e-5 |
| pn150k 0-0 S(1) | 5.557e-4 | 5.424e-4 | 5.420e-4 | 4.804e-4 |
| pn150k 0-0 S(2) | 1.131e-3 | 1.126e-3 | 1.127e-3 | 4.481e-4 |
| hiipdr H/H2 crossing, A_V | 1.3961 | 1.3962 | 1.3959 | 1.2799 |
| hiipdr 1-0 S(1) / Hbeta | 7.032e-4 | 6.988e-4 | 6.993e-4 | 9.237e-4 |
| hiipdr 0-0 S(0), S(1), S(2) against H-027 | | | 0.0, +0.1, 0.0% | |

The medians by spin of Cloudy's 40 strongest lines are unchanged (pn150k
ortho 0.91-1.11, para 1.88-2.62; hiipdr 0.74-0.78, 1.05-1.10). H2 in
pn150k's partly ionized gas is 34-210 times Cloudy's at the same x(H+), as
at H-027. The level model's cost per call is unchanged (6,572 s for 16
calls against 6,598 the same day).

### What H-027 got wrong

H-027 said pn150k's 0-0 S(0) and S(1) lost 4.0 and 2.4% because the gas
behind the ionization front was 3-6% colder, and that this was "one
charge-transfer coefficient (He+ + H; D-402, L-48)" - the network's being
1.7-3.1 times Kingdon & Ferland's at 5,000-12,000 K. The first half
stands. The second does not: with the Kingdon & Ferland fit back above
6,000 K the two lines are where H-027 left them (-3.9, -2.5% from H-026)
and so is the temperature (4,805 -> 4,642 -> 4,614 K at 0.15 pc, 519 -> 485
-> 488 K at 0.17). That gas is below 6,000 K, where MOCASSIN's balance had
effectively no transfer before D-402 and both solvers now have the
network's: He+ there fell by a third at D-402 and stays, and the neutral
helium takes more of the hard photons that heat it. D-403 has the shell
table.

### Pages

"H2 Lines in MOCASSIN" is version 11
(https://claude.ai/artifact/B98zztmSp6yCK9NAy83PE8): a new first section
with the tables above for both nebulae at the three stages; the summary's
"Now" numbers are these runs'; H-027's section is marked as measured then,
with its "one coefficient" marked refuted in part. The two comparison
pages were rebuilt on the same runs (D-403, "Pages").

### Not yet known

  - What helium's coefficient should be between 1,000 and 6,000 K, where
    the network's is 2.4-3.4 times what Cloudy uses (D-403, L-48): it sets
    pn150k's 0-0 S(0) and S(1) by 3.9 and 2.5%.
  - Why pn150k's ionized-zone H2 is 7-8% higher than before the shared
    balance (H-027's item, unchanged).

### Status

Done (2026-10-11). No code of this branch changed.

## H-029 - Production's D-404 merged: a second solve of the ionization balance, and nothing in the H2 moves (2026-10-13)

The user, on the cells in which the two solvers still disagreed (D-403,
L-47): "can we try including a second solve of MOCASSIN's balance after the
chemistry only at the last iteration to see if that is indeed effective?
Maybe that is enough for consistency?" D-404 (`DEVLOG.md`) is production's.
Inside an iteration `ionBalance` runs before the chemistry, so the terms it
takes from the chemistry are the previous iteration's. D-404 solves it
again after the chemistry, at the same temperature, at every iteration: the
result is counted against the chemistry's own X+/X and the model is put
back, so a run takes the path it took before. At the stop the last
iteration's second solve takes the first's place in the ions that are
written (`ionKeepSecond`), damped as the first was.

Merged here in three steps: 0bb7260 (2026-10-11, the first version),
997efdf (2026-10-13, the kept solve reworked: the one made straight after
the chemistry, not a third from the damped state) and 98c08c3 (the closed
entry and the status document; no source). The first two each had the same
two conflicts, resolved with both sides kept: `pdr_mod.f90`'s public list,
and the two stop branches of `iteration_mod.f90`, where `ionKeepSecond` is
placed **before** `h2LevelModel(grid(1:nGrids), 12)`. So the level model's
final call, the one that writes `lineFluxH2.out`, `h2Cells.out` and
`h2Pop.bin`, reads the kept ions and electrons; its calls inside the loop
read the first solve's, as before. All four flavours, `h2Test` and
`h2Slab` rc 0 on 997efdf.

Runs on this branch, seeded, the level model in the loop, same inputs as
H-028's: `runs/d404b-hii31` (15 iterations, 40:02) and `runs/d404c-pn41`
(18, 2:35:41). Both follow H-028's runs line for line up to the stop
(`tools/d404_second/read404.py <run> <base run>`: the per-iteration
`[D402]`, `[D354]`, `[D362]`, convergence and "balance not reached" lines
are identical). `runs/d404-hii31` and `runs/d404-pn41` are the first
version's (a third solve at the stop; withdrawn, D-404), and
`runs/d404b-pn41` was stopped in its sixth iteration for a reboot the user
asked for - not a result.

### Measured

| | H-028 | now | Cloudy |
|---|---|---|---|
| pn150k H/H2 crossing, A_V | 0.3927 | 0.3927 | 0.3675 |
| pn150k 1-0 S(1) / Hbeta | 9.410e-04 | 9.411e-04 (+0.02%) | 8.473e-04 |
| pn150k 0-0 S(0) / Hbeta | 1.435e-04 | 1.437e-04 (+0.10%) | 7.758e-05 |
| pn150k 0-0 S(1) / Hbeta | 5.420e-04 | 5.424e-04 (+0.07%) | 4.804e-04 |
| pn150k 0-0 S(2) / Hbeta | 1.127e-03 | 1.127e-03 (+0.01%) | 4.481e-04 |
| hiipdr H/H2 crossing, A_V | 1.3959 | 1.3959 | 1.2799 |
| hiipdr 1-0 S(1) / Hbeta | 6.993e-04 | 6.993e-04 (+0.01%) | 9.237e-04 |
| hiipdr 2-1 S(1) / Hbeta | 3.706e-04 | 3.706e-04 (+0.01%) | 4.936e-04 |
| hiipdr 0-0 S(0) / Hbeta | 2.812e-04 | 2.813e-04 (+0.04%) | 2.318e-04 |
| hiipdr 0-0 S(1) / Hbeta | 3.913e-04 | 3.914e-04 (+0.01%) | 4.845e-04 |
| hiipdr 0-0 S(2) / Hbeta | 5.089e-04 | 5.089e-04 (+0.00%) | 4.606e-04 |

Neither crossing moves by 0.0001 mag. Over every line the two runs share
in `lineFluxH2.out` (3,993 on pn150k, 4,083 on hiipdr) the largest change
is 0.10% and 0.04%, in both the 0-0 S(0) line of the table. Hbeta is
unchanged to 0.001% (pn150k) and 0.003% (hiipdr). The medians by spin of
Cloudy's 40 strongest lines are unchanged (pn150k ortho 0.91-1.11, para
1.88-2.62; hiipdr 0.74-0.78, 1.05-1.10), and H2 in pn150k's partly ionized
gas is 34-210 times Cloudy's at the same x(H+), as at H-028.

That nothing moves is what the design allows: the temperature, the
chemistry's abundances (H2 among them) and the radiation field of the
written model are the ones H-028's runs ended on. What the kept solve
changes for the level model is the ions and electrons it collides the H2
with: n_e by more than 10% in 0.1% of pn150k's neutral cells and 1.6% of
hiipdr's, the written H+/H in 7.2% and 20.7%. The lines above are what
that amounts to.

### Production's result, as far as it bears on this branch

Per cent of the neutral cells in which the chemistry's X+/X and MOCASSIN's
differ by more than 10%, last iteration (hiipdr 15,062 cells, pn150k
34,970):

| | pn150k, first solve | second | hiipdr, first solve | second |
|---|---|---|---|---|
| H | 15.5 | 0.0 | 28.4 | 0.0 |
| He | 0.4 | 0.0 | 13.2 | 0.0 |
| C | 0.1 | 0.0 | 1.5 | 0.0 |
| O | 28.8 | 0.0 | 21.1 | 9.7 |
| Mg | 0.0 | 0.0 | 12.9 | 0.0 |

The delay of one iteration was the cause. hiipdr's oxygen remainder is
deep, cold gas in which O+ is trimmed out of MOCASSIN's ion matrix and
keeps a value that cannot carry a source from molecules (D-404, L-50). The
hydrogen budget x(H) + x(H+) + 2x(H2) of the ions as written was off 1 by
more than 1% in 57.6% of pn150k's cells and 19.9% of hiipdr's before the
rescaling step (D-220) repaired it, because the first solve shares out the
hydrogen left by the molecules of the iteration before; with the second
solve it is off in none. The second solve was kept in all 35,384 of
pn150k's cells and in 15,203 of hiipdr's 15,204.

What still separates the written ions from the chemistry's (more than 10%
apart in 6.4% of pn150k's neutral cells for H, 13.4% of hiipdr's) is the
damping across iterations, which mixes the last solve with the model of
the iteration before; production holds that as L-49, noted by the user for
later.

### Cost

The level model took 5,777 s for its 16 calls on pn150k and 1,056 s for 13
on hiipdr; H-028's runs had 6,572 s and 1,431 s for the same calls. The
calls inside the loop are the same work on the same path, so the
difference (x0.88, x0.74) is the machine's from one session to another, as
at H-027 (x1.20-1.28 on untouched code), not the code's. The second solve
itself costs two `ionBalance` solves per cell per iteration (the control
and the solve on the new terms).

### Pages

"H2 Lines in MOCASSIN" is version 12
(https://claude.ai/artifact/B98zztmSp6yCK9NAy83PE8): a new first section
with the solver counts by iteration for both nebulae and the tables above;
the summary's "Now" numbers are these runs'. The two comparison pages were
rebuilt on the same runs (D-404).

### Not yet known

  - Whether the H2 would move if the second solve were kept at **every**
    iteration instead of the last: that changes the path of the run and
    has not been run. The counts suggest little (the second solve changes
    n_e by more than 10% in at most 0.1% of pn150k's neutral cells at any
    iteration, and in at most 2.1% of hiipdr's from the sixth on, after
    53.8 and 22.7% at the fourth and fifth), but that is an inference, not
    a measurement.
  - The level model's populations are not re-converged against a
    temperature solved on the kept ions: D-404 re-solves neither the
    temperature nor the chemistry.
  - H-028's two items stand: helium's coefficient between 1,000 and
    6,000 K, and why pn150k's ionized-zone H2 is 7-8% higher than before
    the shared balance.

### Status

Done (2026-10-13). No code of this branch changed beyond the merges.

## H-030 - Production's D-405: the damping across iterations, re-evaluated on this branch's executable (2026-10-13)

The user, 2026-10-11, during D-404: "perhaps we should also re-evaluate the
effect of damping since we have made many changes to the code since it has
been implemented." And on 2026-10-13: "lets work on the Damping
re-evaluation". D-405 (`DEVLOG.md`) is production's entry and holds the
measurements; this one says what they are for this branch. No source
changed in either. Merged here: f7ec5e7 (the entry, the status document
and `tools/d405_damp/`).

All but one pair of D-405's runs are this branch's executable
(`mocassin.d404b`, md5 3ba0c9dc..., 997efdf: the level model in the loop),
in this worktree: the damped arms are H-029's runs (`runs/d404b-hii31`,
`runs/d404c-pn41`), the undamped arms the same input and seed with
`iterDamp 0.` added (`runs/d405-hii31-d0`, `runs/d405-pn41-d0`); both
hiipdr arms again with every iteration's cells kept (`-d0h`, `-d25h`,
byte-identical to the first two); and hiipdr undamped at four times the
packets (`-d0-p4`). The one pair on production's executable
(`runs/d405-prod-hii31-d25`, `-d0`, in production's worktree) is the
control for point 2 below.

### What it means here

**1. No cycle, and the H2 does not move.** Without the damping no cell
flips (cold to above 3,000 K: none or one per iteration on hiipdr, 10-33
of 35,384 on pn150k, in either arm), and cell by cell the changes from
one iteration to the next are independent draws.

| | with the damping | without | Cloudy |
|---|---|---|---|
| pn150k H/H2 crossing, A_V | 0.3927 | 0.3930 | 0.3675 |
| pn150k 1-0 S(1) / Hbeta | 9.411e-04 | 9.437e-04 (+0.27%) | 8.473e-04 |
| pn150k 0-0 S(0) / Hbeta | 1.437e-04 | 1.448e-04 (+0.77%) | 7.758e-05 |
| pn150k 0-0 S(1) / Hbeta | 5.424e-04 | 5.459e-04 (+0.65%) | 4.804e-04 |
| pn150k 0-0 S(2) / Hbeta | 1.127e-03 | 1.129e-03 (+0.20%) | 4.481e-04 |
| hiipdr H/H2 crossing, A_V | 1.3959 | 1.3951 | 1.2799 |
| hiipdr 1-0 S(1) / Hbeta | 6.993e-04 | 7.105e-04 (+1.60%) | 9.237e-04 |
| hiipdr 2-1 S(1) / Hbeta | 3.706e-04 | 3.766e-04 (+1.61%) | 4.936e-04 |
| hiipdr 0-0 S(0) / Hbeta | 2.813e-04 | 2.844e-04 (+1.10%) | 2.318e-04 |
| hiipdr 0-0 S(1) / Hbeta | 3.914e-04 | 3.972e-04 (+1.48%) | 4.845e-04 |
| hiipdr 0-0 S(2) / Hbeta | 5.089e-04 | 5.147e-04 (+1.14%) | 4.606e-04 |

Of pn150k's 2,644 H2 lines above 1e-7 Hbeta none moves by 1% (largest
+0.77%, 0-0 S(0)). hiipdr's rise by 1.1-1.6% over Hbeta in the lines of
the table (2,674 of 2,690 by more than 1%, the largest 2.07%), of which
0.55% is Hbeta: the undamped run's ionized gas is three iterations
further along. In luminosity +0.5 to +1.1%.

**2. The two derailed iterations are the damping's, through H-013's
heating term.** H-029's figures showed a jump in the two solvers'
disagreement at iteration 7 on hiipdr. Cells whose temperature balance is
not reached, iterations 4 to 7:

| | pn150k, damped | undamped | hiipdr, damped | undamped |
|---|---|---|---|---|
| 4 | 0% | 0% | 13% | 14% |
| 5 | 72% | 0% | 89% | 0% |
| 6 | 25% | 0% | 79% | 0% |
| 7 | 0% | 0% | 0% | 0% |

The blend carries the starting temperature into the chemistry a quarter
at a time (median T after the chemistry's first iteration: pn150k 196 K
damped, 23 K undamped; hiipdr 140 and 11 K). `h2LevelModel` computes the
H2 heating at the temperature it finds, and `pdrHeatXtra` holds it
through MOCASSIN's temperature search (H-013). At a temperature far above
the one the levels are populated for, the term is a net cooling
(-1.7e-24 erg/s per H at hiipdr's iteration 5 against +1.9e-27 undamped)
and no temperature balances it. The control is the pair on
production's executable, which has no level model: its damped arm carries
the same remnant (median 140 K after the chemistry's first iteration,
11 K undamped) and reaches its balance in every cell from the fifth
iteration on. So the two derailed iterations need both, the damping and
this term; with either one gone they do not occur. Everything else of
D-405 is the same on the two executables.

**3. Cells that lose their H2 for one iteration.** Followed cell by cell
without the damping, hiipdr has 76-103 neutral cells per iteration whose
x(H+) is more than ten times their own median (52 times in the median,
He+ 112 times, the FUV field unchanged), 60-77 of which lose 30% or more
of their H2 for that iteration, and about 35 more than half (median
molecular fraction 0.98 -> 0.38 -> 0.98). pn150k: 10-28 and 8 in eight
iterations. Each is one packet of ionizing radiation absorbed in a cell
deep in the neutral gas, answered by a chemistry that is solved in steady
state. Where it comes from is read in production's code and supported by
the histories (D-405, L-51): a far-ultraviolet packet absorbed by neutral
carbon is re-emitted from the hydrogen and helium spectrum. Not isolated
by a run. For the level model it is 0.3% of hiipdr's deep H2 in the sums,
and a cell with the wrong populations in a map. At four
times the packets there are 107-146 such cells per iteration at 26 times
their median, and 23 drops of more than half the H2 in six iterations
(202 at 6e6); the H2 lines of the table move by 0.44% at most and the
crossing by 0.002 mag.

**4. A pattern in the H2 that follows z.** Of six cells that the octant's
symmetry makes one cell of the model, the one nearest z = 0 has 11% more
H2 than the two nearest x = 0 and y = 0 just behind pn150k's front, 6% at
A_V 0.25-0.35, 1.8% at 0.35-0.44 and under 0.6% in the molecular gas; it
does not average away over iterations (L-53). The shielding columns of
H-021 to H-025 are integrated along twelve directions fixed in the grid
frame, symmetric in x and y and not in z. That they are the cause is not
tested.

### Not yet known

  - Whether the default changes: the user's decision. Until it does the
    pages' model, and H-029's runs, stand.
  - What closes L-51's channel, and what the H2 looks like with it closed.
  - Whether the z pattern is the twelve rays (a run at another ray level).

### Status

Done. No code. Pages: H2 Lines in MOCASSIN v13, and the two Cloudy pages.

## H-031 - Production's D-406: the damping off by default, on this branch (2026-10-14)

The user, after D-405 and H-030: "lets change the default to 0 since it
works better." D-406 (`DEVLOG.md`) is production's entry: `iterDamp`
defaults to 0 (`common_mod.f90`), and H2den, which the restore
(`resetGrid`) had rounded as the damping step does, is now rounded one
way by every writer, the chemistry's (`pdrStep`, its seed, the damping
step, `resetGrid`). Merged here: 7acf29f (8c446f6: the source, the entry,
the status document).

### What it means here

  - **The level model's runs are now undamped.** No writer of an
    undamped run changed, so this branch's executable with the new
    default does what H-030's undamped runs did. The pages' models become
    those runs: `runs/d405-hii31-d0` (15 iterations) and
    `runs/d405-pn41-d0` (18; its test passes at 15, fails at 17 on T(H0)
    and passes again at 18, so a run of the fixture would stop at 15).
    For the H2 that is H-030's "without" columns: crossings pn150k
    0.3927 -> 0.3930, hiipdr 1.3959 -> 1.3951; pn150k's lines by 0.77% at
    most; hiipdr's lines of the tables +1.1 to +1.6% over an Hbeta 0.55%
    lower. Against Cloudy, ortho and para: pn150k 0.91-1.11 and
    1.89-2.62, hiipdr 0.76-0.78 and 1.06-1.12; 1-0 S(1) 1.11 and 0.77
    (1.11 and 0.76 damped).
  - **The derailed iterations go.** H-030's two iterations at the start
    of the chemistry in which most cells missed their temperature balance
    (the damping together with H-013's heating term, which is computed at
    the written temperature) do not occur without the damping. A run that
    sets `iterDamp 0.25` again is expected to have them (not run).

### Checks on this branch

  - The four flavours, with `mocassinOutput` and `mocassinPlot`, and
    `h2Test` and `h2Slab`, build with rc 0 and no errors
    (`PREFIX=$HOME/.local/mocassin_h2`).
  - The round trip (`mocassinOutput`, new) of both undamped runs
    (`runs/h031-rt-hii-d0`, `runs/h031-rt-pn-d0`): every output file byte
    for byte, `summary.out` but for the two `T(H+)` lines the output stage
    appends (as on production, and with the old executable). The level
    model's files are not rewritten by `mocassinOutput` (no populations are
    loaded), so this does not test them.
  - **The default.** D-405's undamped hiipdr input without its
    `iterDamp 0.` line, on the new executable (`runs/h031-hii31-def`):
    every one of its 26 output files byte-identical to
    `runs/d405-hii31-d0`, the level model's `lineFluxH2.out`,
    `h2Cells.out` and `h2Pop.bin` included, `summary.out` but for its
    clock times; the log prints `iterDamp 0.00`. 34:24 against 39:47
    (machine timing). pn150k's was not repeated (2 h 32 min); no writer of
    an undamped run changed, and its round trip is exact.

### Not yet known

  - As H-030: what closes L-51's channel; whether the z pattern is the
    twelve rays; and the field's accumulation over iterations, which the
    user has not taken up.

### Status

Done. Merged: 7acf29f (the source), 946d026 (production's entry
completed). Pages: H2 Lines in MOCASSIN v14 and the two Cloudy pages (hiipdr
v29, 150 kK PN v28), all on the undamped runs.

## H-032 - Production's D-408: the packet series, read for the H2 lines (2026-10-14)

D-408 ran on this branch's executable (`mocassin.h031`, md5 391fb1b3...), so
every run of the series also has the level model's output. These are
`lineFluxH2.out`, `h2Cells.out` and `h2Pop.bin` (H-007), in
`runs/d405-hii31-d0`, `runs/d405-hii31-d0-p4`, `runs/d408-hii31-p16`,
`runs/d408-hii31-p64`, `runs/d405-pn41-d0` and `runs/d408-pn41-p4`.
Production's D-408 and D-409 have the full series; this entry is what it
says about H2.

### The H2 lines, over Cloudy's (its saved emissivities over its sphere, D-390)

| hiipdr 31^3 | 6e6 | 2.4e7 | 9.6e7 | 3.84e8 |
|---|---|---|---|---|
| 1-0 S(1) 2.12 um | 0.769 | 0.772 | 0.774 | 0.775 |
| 2-1 S(1) 2.25 um | 0.763 | 0.765 | 0.768 | 0.769 |
| 0-0 S(0) 28.2 um | 1.227 | 1.229 | 1.227 | 1.227 |
| 0-0 S(1) 17.0 um | 0.820 | 0.823 | 0.827 | 0.828 |
| 0-0 S(2) 12.3 um | 1.117 | 1.120 | 1.119 | 1.120 |
| lines moving by more than 1% from the count before, of 2,693 | | 0 | 28 (1.0-1.1%) | 0 |
| H/H2 crossing [A_V] (Cloudy 1.280) | 1.395 | 1.393 | 1.394 | 1.394 |
| level model [s] | 175 | 191 | 204 | 219 |

1-0 S(1) gains 0.8% from 6e6 to 3.84e8 packets, 0-0 S(1) 1.0%, and the
rest less. pn150k at 2.4e7 against 6e6: 1-0 S(1) +0.19%, 2-1 S(1) +0.15%,
0-0 S(0) -0.82%, S(1) -0.34%, S(2) +0.48%, S(3) +0.26%. Of its 2,644
lines above 1e-7 Hbeta, 301 move by 1.0-1.8% (v >= 6) and none by 5%; its
level model took 786 and 565 s (the machine; the 1x ran on 2026-10-13).
**For the H2 lines of D-383's science products, the default 6e6 packets
are enough.** The carbon turn, [C I] and CO are not (production's D-408),
and CO still moves at 3.84e8.

### What the packets do not change: L-53

The H2 of the cell nearest z = 0 over the x and y ones, in sets the octant
makes one cell:

  - hiipdr: +11.4 / +9.4 / +10.0 / +10.1% at A_V 0.46-1.00 and +6.7 /
    +5.3 / +5.0 / +4.9% at 1.00-1.48, from 6e6 to 3.84e8 packets.
  - pn150k: +10.7 / +11.2% at A_V 0.13-0.25 and +5.7 / +5.3% at
    0.25-0.35, at 6e6 and 2.4e7.

The field, T and n_e carry under 0.5% of it. A line map of the transition
zone takes this pattern from the H2. In a total it averages over the three
orientations, but what that does to a luminosity is not measured. At 16x
it is the largest systematic in such a map. The candidate is the twelve
shielding rays (z is the HEALPix polar axis). The test is a run at another
ray level, which is not done without the user's word (production's
D-409).

### Not yet known

  - What the z pattern does to the H2 line totals (a run without it, i.e.
    another ray set, would show).
  - Whether a field accumulated over iterations, if the user takes it up
    (D-409), moves the H2 lines at all. The series says it should not.

### Status

Done. Merged: f312df0 (production's D-408, D-409 and the status as of
D-409). Pages: the three are updated with the series in their next
versions (hiipdr v30, 150 kK PN v29, H2 Lines in MOCASSIN v15).

## H-033 - Production's D-410: the z pattern and the ray set, read for H2 (2026-10-14)

D-410 (production's log, the user's request) tested L-53 with diagnostic
builds of this tree. The two patches are tools/patches/d410_rays_axis_x.patch
and d410_rays_nside.patch (commit 521ba9c), built in runs/d410-src and
runs/d410-src48 and not applied to the code. The twelve HEALPix nside = 1
directions of traceDiffuseSites and traceLineRays place the diffuse field's
scattering sites, the level model's diffuse pumping and every line's escape
(the level model's N12 too). The direct field is radial.

### n(H2), hiipdr 31^3 at 6e6 packets (iterations 9-15)

| A_V band | twelve, ring axis z: x / y / z | ring axis x | 48 directions |
|---|---|---|---|
| 0.46-1.00 | -5.2 / -5.2 / **+11.4%** | **+8.8** / -4.9 / -3.3 | +0.2 / +0.4 / -0.6 |
| 1.00-1.48 | -5.0 / -1.3 / **+6.7%** | **+2.3** / -1.3 / -1.0 | -2.0 / +1.6 / +0.4 |

The excess follows the frame, and with 48 directions what is left is the
seed's noise, which all three runs share (x - y -3.6% at 1.00-1.48, the
reference's -3.7%).

### The level model's lines

  - **Totals.** 48 directions against the twelve: 1-0 S(1) -0.54%, 2-1
    S(1) -0.55%, 0-0 S(0) -0.48%, S(1) -0.31%, S(2) -0.40%, S(3) -0.42%,
    and none of 2,693 lines above 1e-7 Hbeta by 1%. The rotated twelve:
    within 0.17%, as relabelling a symmetric model requires.
  - **Per cell (what a map is made of).** The emissivity of 1-0 S(1) and
    0-0 S(1) in the sets of six equivalent cells shows no orientation
    beyond 2.5% in any of the three runs, at A_V 0.46-1.48, where n(H2)
    carries +11% and +7%. The +1.2 to +2.5% on y in 1-0 S(1) is in all
    three runs, so it is the seed's. Reading, not tested apart: a pumped
    line's emission follows the pumping rate times n(H2), which in
    photodissociation-limited gas the formation rate holds, whatever
    shields the field. So H-032's "the largest systematic in an H2 map's
    transition zone" holds for maps of n(H2), not for the H2 lines. CO's
    lines carry it per cell (+9-12%), but in cells that give 8e-5 of CO
    1-0's luminosity on hiipdr, so no line map shows it (production's
    D-410).
  - **Cost.** The level model's call on the finished model takes 205.6 s
    with 48 directions against 174.6 s (1.18). The run takes 59:14
    against 40:07; most of the increase is the chemistry's four times as
    many sites.

### Not yet known

  - pn150k with 48 directions.
  - Whether the scattering sites or the line rays carry n(H2)'s pattern;
    CO's lines point to the line rays for CO.

### Status

Done. Merged: b68eee3 (production's D-410). The user kept the twelve
(2026-10-15, D-410); the 48 stay a patch. H2 Lines in MOCASSIN v17 (2026-10-15)
says so where v16 had the choice open. Pages: H2 Lines in MOCASSIN v16 (a first section on
the test, with the orientation figure; version 15's two statements on the
pattern annotated), published 2026-10-14 22:51.

## H-034 - Emission-line maps of H2 and CO (2026-10-15)

The user: "for now I want to work on generating the emission line maps for
H2 and CO lines so I can start doing some scientific tests."

### What exists

  - **D-383 (production):** maps of the chemistry's coolant lines (CO, and
    MOCASSIN's own lines) through mocassinPlot. plot.in's 'mol' entries go
    to plot.out, which tools/d383_maps.py makes into emissivity cubes and
    x/y/z maps (lineMaps.fits). Its sums reproduced lineFluxMol.out to 1e-5.
    H2 was "not possible yet: no H2 level model".
  - **The level model now writes all that an H2 map needs**, on every
    finished run. h2Pop.bin has every cell's level populations; h2Cells.out
    has each cell's i, j, k and n(H2). lineFluxH2.out defines a line's
    luminosity as L = sum n(H2) pop_u A_ul h nu V (optically thin, no dust
    extinction), with the A values of dataPDR/h2/transprob_X.dat and the
    energies of energy_X.dat.
  - **pdrLineEm.out has every cell's escaping emission** [erg/s/cm^3] of the
    chemistry's coolant transitions, which is what lineFluxMol.out sums.
    The transitions are in the order of the input's pdrCoolants, upper level
    outer and lower level inner. CO is in it, so CO needs no mocassinPlot
    run.

### The tool (tools/h034_maps.py)

  - **Per line, each cell's emissivity** j = L_cell / (4 pi V)
    [erg s^-1 cm^-3 sr^-1]:
      - H2 from the populations, with A and nu from the data files the
        level model reads;
      - CO from pdrLineEm.out, its column found from the coolant files'
        own radiative transitions, not from a fixed index.
  - **The octant unfolded** as in d383_maps.py: the cells on the symmetry
    planes appear once, at their full width.
  - **Surface-brightness maps along x, y and z**, I = sum j dl
    [erg s^-1 cm^-2 sr^-1], in one FITS file per run with a linear
    coordinate in pc. The emissivity cubes are optional.
  - **Each map checked against the line's total** in lineFluxH2.out or
    lineFluxMol.out (4 pi times its integral over the sky), and the
    ratio written in its header.
  - **What the maps are:** intrinsic. There is no dust extinction (the
    near-IR H2 lines would lose some of A_K ~ 0.1 A_V) and no velocity axis.
    CO's emission is each cell's own escaping emission (the escape
    probabilities of D-377), with no absorption by the cells between it and
    the observer. Those are the line tables' own conventions, so the maps
    and the tables agree by construction.

### Predictions (written before the tool is run)

  1. Every map's integral returns its line's total in lineFluxH2.out or
     lineFluxMol.out within 1e-4. The populations are stored in single
     precision, and the tables print 6 digits.
  2. The maps are round: their azimuthal spread at a given projected radius
     is the cells' noise. The H2 lines show no orientation beyond the
     seed's 2.5% (H-033).
  3. On hiipdr, 1-0 S(1) is a ring at the projected radius of the H/H2
     transition (r ~ 6 pc of the 19.4 pc sphere, A_V ~ 1.4 from the star;
     the sphere's radius corrected from 18 pc at 10:48, the prediction unchanged).
     CO 1-0 is limb-brightened toward the edge of the sphere, since its
     light comes from beyond A_V 1.9 (D-410).
  4. On pn150k, the H2 and CO rings sit in the thin PDR between the front
     (0.128 pc) and the edge (0.61 pc).

The runs: the default models of the pages (runs/d405-hii31-d0,
runs/d405-pn41-d0), and for CO the 64x hiipdr run (runs/d408-hii31-p64,
which CO's packet series favours) and pn150k at 4x (runs/d408-pn41-p4).

### What the maps return (prediction 1)

Results recorded 2026-10-15 11:15. Seven runs mapped: hiipdr at 1x, 4x,
16x and 64x (d405-hii31-d0, d405-hii31-d0-p4, d408-hii31-p16,
d408-hii31-p64), hiipdr with 48 directions (d410-hii31-n2), and pn150k at
1x and 4x (d405-pn41-d0, d408-pn41-p4).

  - **Within 3e-6 where no cell is flagged** (d405-hii31-d0, d410-hii31-n2):
    all 14 lines, against lineFluxH2.out and lineFluxMol.out.
  - **Missed at first where cells are flagged.** CO 1-0 came out 3.2e-4
    above its table on d405-hii31-d0-p4 and 1.4e-4 above it on
    d408-hii31-p16:
      - MOCASSIN flags a cell (lgBlack, update_mod.f90) when its thermal or
        ionization balance is not reached, or T >= 30000 K. It leaves the
        cell out of lineFlux.out, and lineFluxMol.out uses the same test
        (output_mod.f90).
      - pdrLineEm.out writes every cell. The level model does not test the
        flag, so lineFluxH2.out includes flagged cells.
      - One to three cells are flagged per run. On hiipdr at 4x it is one
        cell at 19.1 pc; on pn150k at 1x, two at 0.26-0.28 pc.
      - The prediction had not foreseen that the two tables count different
        cells.
  - **The tool now leaves flagged cells out of every map**, as MOCASSIN
    does, so the H2 and CO maps are made of the same cells. The primary
    header's NFLAG counts them; each map's LFLAG holds what they carried.
    After the change:
      - CO is within 3e-6 of lineFluxMol.out in all seven runs.
      - H2 is within 3e-6 of lineFluxH2.out once LFLAG is added back. Without
        it, H2 sits below its table by the flagged share: up to 2.9e-4 on
        pn150k at 1x, 1.9e-4 on hiipdr at 64x.
  - **lineFluxH2.out's count diverges from the other tables.** Recorded, not
    changed: having the level model's sums leave flagged cells out would
    change h2Lines_mod.f90, so it waits for the user's word.

### Round, and where it is not noise (prediction 2)

**The test is exact.** In an octant on a cubic grid, these pairs of map
columns cross cells at the same set of radii:
  - columns (a,b) and (b,a);
  - column (n,0) and column (a,b), when a^2 + b^2 = n^2.

So a spherically symmetric model gives each pair equal intensity, exactly.
  - **A swapped pair** compares one image axis with the other: x with y in
    the z map, y with z in the x map (where D-410's pattern would show), and
    x with z in the y map.
  - **An axis pair** compares a column of symmetry-plane cells with a column
    of interior cells.

An annulus-based spread, tried first, measures the steep radial gradient
across the annulus: 2-23%, and the same at 1x and 64x.

  - **No orientation: met.** The light-weighted swap ratio, over the bright
    part (I > 1e-2 of the peak) and all three maps, for H2 1-0 S(1) and 0-0
    S(0):

    | run | swap ratio |
    |---|---|
    | hiipdr 1x | 0.993-1.016 |
    | hiipdr 64x | 0.996-1.000 |
    | hiipdr 48 directions | 0.995-1.016 |
    | pn150k 1x | 0.995-1.011 |
    | pn150k 4x | 0.994-1.001 |

    CO 1-0 gives 0.982-1.020.
  - **The pairs' scatter is the packets' noise for H2.** 1-0 S(1) is +-11-13%
    per pair at 1x and +-1.4-2.7% at 64x on hiipdr (sqrt 64 = 8). On
    pn150k it is +-7-11% at 1x and +-4-7% at 4x. pn150k's CO behaves the same
    way: CO 1-0 goes from +-15% to +-7-8%.
  - **Not noise (1): hiipdr's ionization front.**
      - **In the maps.** At p = 3.2 pc (n = 5) the axis columns are
        0.886-0.898 of the off-axis ones in all six axis directions at 64x,
        and 0.86-0.97 at 1x. At 6.5 pc they are 1.02-1.03.
      - **It is not the symmetry planes.** I first read it as the plane cells
        being more ionized, from their median against the interior's profile
        at the same radius. That comparison moved from 0.82 to 0.59 at 3.0-3.5
        pc when only the profile's bin edges changed, so it was discarded.
      - **Cell sets at exactly the same radius** (e.g. (0,1,4) against
        (2,2,3)) differ by orientation, with a sign that changes from one
        radius to the next. x(H0) differs by 0.45-1.33x and chiFUV by 0.92-1.17x
        at 2.7-4.0 pc. Two interior sets differ as much as a plane set and an
        interior set do: chiFUV 1.11 at r^2 = 41.
      - **Its size.** The spread of ln x(H0) across sets at one radius is
        0.29 at 0.80-0.95 r_front and 0.19 at 0.95-1.10 r_front.
      - **It does not move.** It is the same at 1x and 64x, with 48
        directions, and at 41^3 (0.28 and 0.19; h007-full-hii41). On pn150k
        it is 0.011-0.016, at 1x and 4x alike.
      - **The front is unresolved.** x(H0) goes from 0.05 to 0.8 within
        0.64 cells at 31^3 and 0.67 cells at 41^3, so the front narrows with
        the cell. pn150k's front spans 1.54 cells.
      - **Reading, not tested.** Cells whose centres sit at the same radius
        straddle an unresolved front differently by orientation: a cube spans
        +-0.5 cell in radius along an axis and +-0.87 along the body
        diagonal. pn150k's spread is 20x smaller where a front 2.4x gentler
        per cell would give about 2.4x, so this reading is incomplete.
      - **What it leaves in a map.** H2 1-0 S(1) pixels at projected radii
        near the front differ by ~10%, deterministically. The rotational
        lines and CO lie past the front.
      - **Production's D-412** records it.
  - **Not noise (2): hiipdr's outer CO.**
      - **Per cell.** CO 1-0's emissivity scatters about its radial profile
        (rms of ln):

        | shell [pc] | 1x | 16x | 64x |
        |---|---|---|---|
        | 10-12 | 0.29 | 0.09 | 0.09 |
        | 12-14 | 0.71 | 0.16 | 0.09 |
        | 14-16 | 0.86 | 0.27 | 0.16 |
        | 16-18 | 0.48 | 0.55 | 0.45 |
        | 18-19.4 | 0.32 | 0.60 | 0.60 |

      - **Inside 16 pc it falls with the packets.** Beyond 16 pc it does
        not.
      - **Little of it repeats cell by cell.** The residuals correlate 0.18
        at 17-19.4 pc between 16x and 64x, against 0.52 at 10-14 pc. With 1x,
        whose noise is large, they correlate 0.02-0.19.
      - **It is the abundance.** 92-106% of the variance is x(CO)'s. The
        escape probability carries 0.4-1% rms and the excitation 1-19%.
      - **The cell's own T and chiFUV do not follow it** (|r| <= 0.42 and
        <= 0.29).
      - **The outer carbon moves with the packets** (D-408): C+/C is 0.2 at
        16-18 pc at 1x and 4.0 at 64x.
      - **In the maps** it gives CO 1-0 +-17% per pixel pair at 64x (+-16% at
        1x).
  - **The faint outskirts at 1x** (I < 1e-2 of the peak, hiipdr):
      - The level model's pumping rate is zero in over half the cells beyond
        16 pc: no packet reached them. So the outskirts are a few cells,
        mirrored.
      - The planes' half-volume cells take fewer packets, which makes the
        axis spikes: axis/off-axis 0.28-1.36 at 11-13 pc, near zero beyond.
      - At 64x the axis pairs are within 0.89-1.04 out to 13 pc.
      - 48 directions give the same as 12, so this is not the ray set.

### Where the rings sit (predictions 3 and 4)

hiipdr, d405-hii31-d0 (front 3.80 pc, 2n(H2) = n(H) at 9.77 pc, C+ = C at
15.15 pc, edge 19.4 pc). Radii in pc: the z map's peak in one-cell annuli,
the 3D emissivity's peak (the shells whose median is within 2% of the
largest), and the radius holding half the line's luminosity:

| line | projected | 3D peak | half the light |
|---|---|---|---|
| 1-0 S(1) | 4.86 | 5.51-6.16 | 7.59 |
| 2-1 S(1) | 4.86 | 5.51-6.16 | 7.50 |
| 0-0 S(0) | 8.10 | 8.75 | 9.37 |
| 0-0 S(3) | 6.81 | 7.45-8.10 | 8.48 |
| CO 1-0 | 16.53 | 19.12 (the outermost shell) | 17.88 |
| CO 6-5 | 14.58 | 14.58 | 15.62 |

(Corrected 2026-10-15 11:28, while building the quick-look page. The table
first gave single shells: 6.16, 5.51 and 8.10 for 1-0 S(1), 2-1 S(1) and
0-0 S(3). 1-0 S(1)'s emissivity is flat between 5.51 and 6.16 pc, the two
medians 0.07% apart, so which shell came out on top depended on how the
cells were weighted. The page weights each octant cell by its volume.)

  - **Prediction 3 for 1-0 S(1): missed.** The projected ring is at 4.9 pc,
    not ~6. The H/H2 transition is at 9.8 pc, not 6. The vibrational lines
    come from the partly molecular gas 1-4 pc beyond the front, where the
    pumping is strong; the ~6 pc falls in their 3D peak, which is flat from
    5.5 to 6.2 pc, not at the transition.
    The rotational lines sit at the transition.
  - **Prediction 3 for CO 1-0, limb-brightened: met.** Peak over centre is
    2.1 at 1x and 2.8 at 64x. Its emissivity peaks in the outermost shell.
    High-J CO sits deeper: 4-3 to 6-5 peak at 14.6-15.2 pc in 3D, at the
    C+ = C crossing.
  - **Prediction 4: met.** pn150k: front 0.129 pc, 2n(H2) = n(H) at
    0.364 pc, edge 0.61 pc.
      - 1-0 S(1), 2-1 S(1) and 1-0 Q(1) are at 0.174 pc projected and in
        3D, with half the light within 0.28-0.29 pc. 1-0 S(0) sits deeper:
        0.22 projected, 0.27-0.28 in 3D (corrected 11:28: it was counted
        with the other vibrational lines).
      - The rotational lines are at 0.22-0.25 pc projected, 0.24-0.31 in 3D
        (0.25-0.30 before the 11:28 correction), half the light within
        0.32-0.38 pc.
      - CO is at 0.51-0.54 pc projected. In 3D it peaks in the outermost
        shell, with half the light within 0.53-0.56 pc.
      - CO 6-5's projected peak at 1x is one hot cell at 0.04 pc, gone at
        4x.
  - **CO's light is set by where the grid ends.** In both models CO is a
    trace at the edge. CO/(C+ + C + CO) is 1-2e-5 at 0.50-0.62 pc on
    pn150k and 4-9e-4 at 16-19.4 pc on hiipdr. Both models end before the
    transition, so a CO map's brightness and ring radius follow the
    boundary. A model meant for CO maps has to reach past it.

### The products

  - **`runs/<run>/output/maps_h2co.fits`**, for the seven runs:
      - MAP{X,Y,Z}_<line>, e.g. MAPZ_H21to0S1 and MAPZ_CO1to0, in
        erg/s/cm2/sr. Each header has LINE, SPECIES, LAMBDA, the levels,
        LTOT, LMAP, LFLAG and a linear WCS in pc.
      - XAXIS, YAXIS and ZAXIS: cell centres and widths in cm.
      - LINES: LTABLE, LCELLS, LMAP and LFLAG per line.
  - **maps_h2co_cubes.fits** (the emissivity, erg/s/cm3/sr) for
    d405-hii31-d0 and d405-pn41-d0.
  - **maps_h2co.png**, a quick look along z, for all seven runs.
  - **What to use for a test:**
      - H2: the 1x runs, +-7-13% per pixel pair; hiipdr at 64x, +-1.4-3%.
      - CO: hiipdr at 64x (D-408), which still has +-17% per pixel pair in CO
        1-0; pn150k at 4x, +-7-8%.
      - Every map has the octant's mirror symmetry, so its noise appears
        four times.

### Not yet known

  - What sets the direction spread at hiipdr's front, beyond the unresolved
    front (production's D-412).
  - What sets hiipdr's outer per-cell x(CO) scatter, which 64x does not
    reduce.
  - pn150k past 4x, for CO.
  - Whether lineFluxH2.out should leave flagged cells out (the user's
    word).

### Status

Done (2026-10-15): the tool and the maps of seven runs. Predictions: 1 met
once flagged cells are handled (they were not foreseen); 2 met for
orientation, not met for "noise only" at hiipdr's front and in its outer CO;
3 half met (1-0 S(1)'s radius missed, CO met); 4 met.

Page (the user: "put the maps and radial profiles on a quick-look page so I
can inspect it"): H2 and CO Line Maps, version 1, published 2026-10-15
11:29 (https://claude.ai/artifact/MjdfSU63xkvfzvuyhGXLBU).
  - **What it shows:** the 14 lines' maps along z, x and y for hiipdr at
    1x and 64x and pn150k at 1x and 4x, in log or linear over 2-6 decades,
    with the pixel readout. Beside each map, the radial profile, projected
    I(p) or emissivity j(r), with its 16-84% band and the other packet
    count dashed. Below: the transition radii, each line's checks and the
    exact roundness tests, a gallery of all 14 lines, and every line's
    profile normalized to its peak.
  - **How it is built:** the scratchpad's h034page/data.py (the numbers,
    from the runs' maps_h2co.fits and cells) and build.py (the page). The
    maps are embedded as 16-bit log intensity over 8 decades (2.6 MB). The
    3D statistics weight each octant cell by its volume.


## H-035 - A user manual for a complete PDR + H2 run, from test_Problem (2026-10-15)

The user: "now write a small manual to help another user run a complete PDR
model including H2 based on the test_problem benchmark setup. Save it in a
markdown file".

### What the manual has to get right (read from the code, 11:42)

  - **The H2 level model has no keyword.** In an h2-model build with
    PDRGEOM=3D it runs whenever `pdr 1`: one sweep per iteration before
    the chemistry (stage B, H-012) and up to 12 on the finished model
    (iteration_mod.f90). The 1D build skips it and says so.
  - **The binary reads its data under the PREFIX it was built with**
    (data/, dustData/, and dataPDR/ when pdrDataDir is not given), so a
    new user needs `make install` with the same PREFIX.
  - **test_Problem's autoPackets cannot stay.** It multiplies the packets
    by 1.5 in every iteration whose converged-cell percentage is under 95%
    and improved by 20% or less (iteration_mod.f90:3189-3207). A PDR model
    plateaus at 72-92% (D-391), so the packets would grow every iteration.
  - **convTotals defaults to 2%** (D-392), the stop the user chose. The
    fixtures' `convTotals 1.e-6` is for paired fixed-count runs only.
  - **test_Problem has a PDR to compute.** Its baseline puts 17% of the
    hydrogen in H I: a shell of n_H = 8e4 cm^-3 at 2-4e17 cm, beyond the
    front of a 200 kK star. multiChemistry, the density file and the dust
    file all reach the chemistry per cell (abFileIndex, Ndust).
  - **Its dust** is 0.07-50 um silicates and PAHs. Large grains give grey
    FUV extinction (benchmarks/pdr/README.md). The manual keeps them, since
    the model owns its dust, and says what that means.

### The test (predictions written before it runs)

runs/h035-testproblem: test_Problem's input with autoPackets removed (1e7
packets fixed), the cap at 30, and the PDR block of the fixtures (reduced
network, zeta 5e-17, the four coolants, pdrStartIter 4, randomSeed 1001).
Binary: h2-model at 583eafd, built as the manual says. 14 ranks.

  1. It stops on the integrated test, between iterations 15 and 25.
  2. x(H) + 2x(H2) + x(H+) = 1 within 1e-6 in every cell.
  3. The shell makes H2: cells with x(H2) > 0.1, H2 lines in
     lineFluxH2.out and CO lines in lineFluxMol.out.
  4. About 12 GB at 14 ranks (0.47 GB + 38 kB per active cell per rank,
     9,260 active cells), and 1-2 h.

### The first launch (11:44) and production's D-413

The run stopped at start-up with "End of file" in dustData/PAHneu_30.cat.
D-313's test for a Q file's optional Im(m) column could not tell five
columns from six (production's D-413, fixed at 4551160). With the fix, the
file is read as five columns and the run meets D-313's intended refusal: a
Q file with no Im(m) cannot give a photoelectric yield, and a PDR's gas
temperature rests on that yield. So the manual drops the PAH species from
test_Problem's dust, as the silicates (an n,k file) carry their own yield.
The test is relaunched with that one change to the dust and the D-413 binary.

### Run b at iteration 12 (12:02): the shell stays atomic

runs/h035-testproblem-b, with test_Problem's silicates alone:
  - **The neutral gas is all atomic.** 3,778 of 4,661 active cells have
    x(H) > 0.5, but x(H2) is 2e-7 at most and x(CO) 8e-11. The largest A_V
    from the star is 1.45. convergence.out marks n(H2) and n(CO) as under 1%
    of the hydrogen (not significant), and T(H0) is 470 K.
  - **Reading, not tested apart:** the grains are 0.07-50 um. That leaves
    little grain surface to form H2 on and little FUV extinction, against a
    200 kK star of 7e37 erg/s.
  - **Prediction 3 is missed**, at least for this dust.
  - **There are 4,661 active cells, not 9,260.** Rout cuts the cube to an
    octant sphere (about 52% of it is active); prediction 4's memory number
    used the whole cube. Measured: 8.6 GB at 14 ranks, 0.61-0.62 GB per
    rank.
  - **The stop test is led by the hot ions,** He2+ and O3+, still growing
    and slowing down: O3+ 61%, 25%, 81%, 57%, 39%, 16% and 9% over
    iterations 7-14.

### Variant c (prepared at 12:02, run after b), and its prediction

runs/h035-testproblem-c is run b's input with the pn150k fixture's grains:
dust_species.dat and dust_sizes.dat from benchmarks/pdr/pn150k (graphite
0.005-0.25 um, the six-column grph-avg.cat), and `MdMg constant 2.4827e-3`
(the fixture's dust-to-gas mass ratio) in place of test_Problem's Ndust file.

Prediction: the dense shell becomes molecular. There are cells with
x(H2) > 0.1, and H2 1-0 S(1) and CO 1-0 come out at least 100 times run b's.

### Run b, finished (12:04): why the shell stays atomic

  - **The run.** It stopped on the integrated test at iteration 17 (1.73%,
    O2+) in 10:24 per processor, with a clean exit. 4,661 cells are active
    and 3 flagged.
  - **The hydrogen budget closes to 2.6e-8** in every cell.
  - **The neutral gas.** 3,792 cells have x(H) > 0.5. x(H2) is 2.1e-7 at
    most, and x(CO) 8.2e-11.
  - **The lines.** Hbeta is 4.90e35 erg/s and 1-0 S(1) 8.3e29 erg/s, which
    is 1.7e-6 Hbeta. The grid holds 1.76e50 H2 molecules.
  - **The cause is measured: no H2 forms on grains anywhere.** The level
    model's log says "4661 cells solved (4661 without grain formation)".
      - The dust temperature the bridge reads, Tdust(0,0), is 2.0e-6 to
        8.0e-6 K in every cell (pdrRad.out).
      - That is the trap benchmarks/pdr/README.md describes (D-073, D-092).
        Tdust(0,0) is a number-weighted mean over the whole size grid.
        test_Problem's grid runs 1e-4 to 5 um, and the silicates fill only
        the bins from 0.07 um up. The PAHs filled the small bins; dropping
        them (D-413) left those bins empty and the mean at nothing.
      - The grain area is not zero, 2.26e-23 cm^2 per H, against Cazaux &
        Tielens' 8.47e-22. A_V/N_H is 5.33e-23, a tenth of interstellar.
  - **Predictions.**
      - 1, the stop: met, at 17.
      - 2, the budget: met.
      - 3, a molecular shell: missed, for the reason above.
      - 4: the memory came in at 8.6 GB. The prediction counted the whole
        cube; the formula with the 4,661 active cells gives 9.1 GB. The time
        was 10 minutes, not 1-2 h.
  - **What the manual takes from it:** a size grid must span its species'
    own sizes. Variant c's does: pn150k's grid runs exactly 0.005-0.25 um.
  - **Open, for the user:** whether Tdust(0,0) should be the mean over the
    grains present, rather than over the whole grid. As it stands, an empty
    bin turns off H2 formation, silently.

### Variant c, finished (12:39): the recipe of the manual

  - **The run.** It stopped on the integrated test at iteration 17 (1.76%,
    n(CO)) in 33:38 per processor, with a clean exit. 4,661 cells are
    active and 19 flagged. The flagged cells carry under 4e-14 of any H2
    line and none of CO's.
  - **Grain formation works.** The grain area is 5.7e-22 cm^2 per H, against
    Cazaux & Tielens' 7.9e-22 for carbon. The level model reports "0 without
    grain formation", and T_dust is 27-281 K.
  - **The shell is molecular.**
      - 2,259 cells have x(H2) > 0.1, up to 0.5.
      - x(CO) reaches 3.0e-4, all the carbon.
      - A_V from the star reaches 10.3.
      - convergence.out: n(H2) 1.12e12 against n(H0) 3.1e11, so 88% of the
        neutral hydrogen is in H2.
  - **The lines.**
      - 1-0 S(1): 3.76e31 erg/s, 8.1e-5 Hbeta.
      - 0-0 S(1): 5.17e31 erg/s, 1.1e-4 Hbeta.
      - 0-0 S(2): 2.52e31 erg/s, 5.4e-5 Hbeta.
      - CO 1-0: 1.35e30 erg/s.
      - Hbeta: 4.65e35 erg/s.
  - **The prediction for c, half met.** The shell is molecular, and CO 1-0
    is 1e11 times run b's. But 1-0 S(1) is 45 times run b's, not 100 or
    more: run b's trace H2, pumped by an unshielded field, still shines in
    the pumped lines.
  - **The cost** is mostly the level model. Its first sweep took 212 s, then
    about 80 s per iteration, against 24 s in run b.
  - **The maps** (h034_maps.py, as the manual runs it). The H2 lines trace
    the inner face of the dense gas, about 0.06 pc out. That gas is a box
    (n_H = 8e4 from 1.2e17 cm out along the axes), so the ring is square.
    CO fills the disc.

### Two corrections the runs made

  - **The map tool read the wrong block of lineFluxMol.out.** With
    multiChemistry, lineFluxMol.out has the total and then a block per
    component. tools/h034_maps.py kept the last block, so c's CO maps came
    out 1.09-1.13 times their "table". Fixed: it now reads the first block
    only. c's CO maps are within 3e-6, and d405-hii31-d0 is unchanged.
    H-034's seven runs have one component each, so their checks stand.
  - **The hydrogen budget needs every species.** In c,
    x(H) + 2x(H2) + x(H+) misses 1.5e-5 in the worst cell, all of it
    water. Counting the hydrogen of all 33 species closes it to 3.9e-9 (run
    b 4.1e-9, pn150k 1.6e-10). Prediction 2, read as the three-term sum, is
    missed in c and met in b. The manual's check counts every species.

### Status

Done (2026-10-15): doc/manual-pdr-h2.md, tested as written (variant c). It
also reports run b, which shows why test_Problem's own dust makes no H2.
Not done:
  - `make install` was not repeated: the prefix's data were installed on
    2026-10-05, and data/ and dustData/ have not changed since.
  - The open question of Tdust(0,0) above is left for the user's word.
    (Decided 2026-10-16: the mean over the bins that hold grains,
    production's D-414; tested in H-036.)


## H-036 - test_Problem's original dust, after D-414 and D-415 (2026-10-16)

The user, after H-035: "H2 formation average only over bins that actually
contain grains. How can we obtain the necessary constants for PAH? The code
should be able to run with the astrosilicate plus PAH mixture as in the
original test problem."

Done on production and merged (901f1e8):
  - **D-414:** the mean dust temperature is a mean over the bins that hold
    grains. It is exact where a species fills the grid: at a fixed seed,
    21 of 22 outputs are byte-identical.
  - **D-415:** dustData/PAHneu_30.cat carries Im(m), graphite's 2/3-1/3
    axis-weighted k, as WD01 eq. 15 takes it for all carbonaceous grains
    (tools/qfile_addk.py).

### The runs (launched 15:18, both at once, 7 ranks each)

The binary is installed with its data in a scratch prefix (make install
PREFIX=scratchpad/pfx), which holds the new PAH file. The user's own
installs are not touched.
  - **runs/h036-tp-orig:** test_Problem's input with only the manual's
    changes to input.in (autoPackets removed, the cap at 30, the PDR
    block). Its dust files are the original ones: astroSilD2003_base.nk
    with weight 0.98 over 0.07-50 um, PAHneu_30.cat with 0.02 over
    1e-5 - 0.002 um, dust_sizes.dat and the Ndust file.
  - **runs/h036-tp-sil:** run b's input exactly (the silicates alone). It
    tests D-414 by itself against run b.

### Predictions

  1. **tp-sil.**
      - T_dust in the dense gas is tens of K, not 2-8e-6 K.
      - The level model reports 0 cells without grain formation.
      - x(H2) reaches at least 1e3 times run b's 2e-7.
      - Whether cells reach x(H2) > 0.1 is open: the silicate area per H
        is 2.3e-23 cm^2, 37 times under Cazaux & Tielens'.
  2. **tp-orig.**
      - The log reads PAHneu_30.cat as 30 x 1201 with 6 columns.
      - setGrainYield builds the PAH's yield as carbonaceous (W 4.4 eV),
        and the run starts.
      - The PAHs dominate the grain area, so H2 forms: there are cells
        with x(H2) > 0.1, and CO 1-0 is at least 1e6 times run b's.
      - T_dust(0,0) is the PAHs' equilibrium temperature, hotter than the
        silicates'.
  3. **Both** stop on the integrated test within the cap of 30, and close
     the hydrogen budget over all species within 1e-7.

### The first launch (15:18): a prefix too long for MOCASSIN's file names

Both runs crashed at start-up with SIGSEGV on every worker rank. Rank 0 went
on into seedPDR. Bisected with runs of one minute each:
  - yesterday's binary at 7 ranks runs;
  - today's at 14 ranks crashes.
So the binary was the cause, not the rank count. The cause was the build,
not the code:
  - makeElements (hydro_mod.f90) holds each atomic-data path in a
    `character(len=128)` variable: PREFIX, then /share/mocassin/, then the
    file name.
  - The scratch prefix is 116 characters long, so the paths were
    truncated. `inquire` then found no file, and that ion's data were
    skipped without a message.
  - getDustT (D-414) is called only from updateCell, during the
    iterations, so it could not have been the cause.

Rebuilt into runs/h036-prefix (46 characters) and relaunched at 15:23
(runs/h036b-tp-orig, runs/h036b-tp-sil). Both start and iterate.

**A latent defect, recorded and not changed:** any PREFIX longer than about
90 characters loses the atomic data silently and crashes. The manual says
so. Raising the variable to 512 characters is a one-line fix, for the
user's word.

### Results (15:49)

| | tp-orig: astrosilicate + PAH | tp-sil: silicates alone | run b (before D-414) |
|---|---|---|---|
| stop | integrated test at 17 (1.64%, O2+) | at 17 (1.76%, O2+) | at 17 (1.73%) |
| time per processor (7 ranks, two runs at once) | 25:25 | 24:54 | 10:24 (14 ranks) |
| flagged cells | 3 | 3 | 3 |
| hydrogen budget, all species | 5.5e-9 | 4.6e-9 | 4.1e-9 |
| T_dust | 97-423 K | 39.5-155 K | 2-8e-6 K |
| cells forming H2 on grains | all 4,661 | all 4,661 | none |
| x(H2), largest | 3.9e-7 | 4.2e-7 | 2.1e-7 |
| H2 molecules in the grid | 1.57e51 | 1.56e51 | 1.76e50 |
| 1-0 S(1) / Hbeta | 1.47e-5 | 1.50e-5 | 1.68e-6 |
| CO 1-0 [erg/s] | 2.5e20 | 2.2e20 | 1.4e19 |

**Why the shell stays atomic,** read in its 384 dense neutral cells
(n_H = 8e4; medians, h2Cells.out):

| run | T_dust | A_V | R_form [cm^3/s] | photodissociation [1/s] | x(H2) |
|---|---|---|---|---|---|
| tp-sil | 57.7 K | 0.72 | 1.60e-19 | 3.5e-7 | 4.8e-8 |
| tp-orig | 143.5 K | 0.71 | 1.55e-19 | 3.2e-7 | 5.0e-8 |
| variant c (pn150k's grains) | 40.6 K | 5.15 | 1.43e-17 | 7e-46 | 0.5 |

  - **The balance accounts for it.** R n_H / rate = 1.6e-19 x 8e4 /
    3.5e-7 = 3.7e-8, against the 4.8e-8 computed.
  - **The cause is the grains.** test_Problem's carry 3.4e-23 cm^2 of
    surface per H (2.2e-23 silicate, 1.2e-23 PAH), about a fiftieth of
    Cazaux & Tielens'. Their A_V per H is a tenth of interstellar. With so
    little formation, the column cannot build up to self-shield (N(H2) to a
    cell 4e14 cm^-2, against 3.7e21 in c).
  - **tp-orig forms H2 at tp-sil's rate with 1.5 times the area.** Reading,
    not tested apart: its mean T_dust, 143.5 K, is pulled up by the hot
    PAHs, and H2 formation applies one T_dust to both channels (D-414's
    "not changed"). A temperature per material would separate them.

**Predictions:**
  1. tp-sil: T_dust tens of K, met (39.5-155 K). Grain formation in every
     cell, met. x(H2) at least 1e3 times run b's: missed, it is twice
     (and the H2 content 9 times). Cells over 0.1: none.
  2. tp-orig:
      - 6 columns, a carbonaceous yield (W 4.39 eV) and a run that starts:
        met.
      - The PAHs dominate the grain area: missed. They carry 1.2e-23
        against the silicates' 2.2e-23.
      - x(H2) > 0.1, and CO 1-0 at least 1e6 times run b's: missed. CO is
        18 times run b's.
      - T_dust hotter than the silicates': met.
  3. Both stop on the test, met. The budget within 1e-7, met.

**For the user:** the code runs test_Problem's astrosilicate + PAH mixture,
as asked. That dust cannot make the shell molecular around this star.
pn150k's grains do (H-035's variant c), and the manual now gives both.

### Status

Done (2026-10-16). The manual (doc/manual-pdr-h2.md) is updated: the dust
section gives both choices with their results, and section 2 gives the
PREFIX limit. Open, for the user's word:
  - a T_dust per grain material for H2 formation (registered for future
    development on 2026-10-16: production's D-417, H-037);
  - the 128-character path variable;
  - Im(m) columns for the other Draine Q files.

(Moved here on 2026-10-16: the Results and Status above had been filed at
the end of H-035, above this entry's heading. Their text is unchanged.)


## H-037 - Line maps of test_Problem (2026-10-16)

The user: "log the Dust temperature per material idea for future
implementation. Create an artifact for the test_problem run showing the H2
and CO images and profiles like the one created for the other models."

The first half is production's D-417, merged here (15c5e69): a dust
temperature per grain material for H2 formation, registered for future
development. It records three designs, the call sites (this branch's level
model among them), the test, and an estimate from the formula: R_form 1.35
to 1.73 times today's in tp-orig's dense neutral cells, the shell still
atomic. No code changed.

### The maps

tools/h034_maps.py was run on runs/h036b-tp-orig and runs/h036b-tp-sil.
runs/h035-testproblem-c already had its maps from H-035, made with the tool
as it stands. Every map returns its line table:
  - CO: 0.999996-1.000001 of lineFluxMol.out;
  - H2: 0.999997-1.000012 of lineFluxH2.out. The flagged cells are left out
    of the maps and hold under 2e-14 of any line here.

Flagged cells: 3, 3 and 19.

### What the page adds for this model

test_Problem is not spherical. From its density file
(input/test_gas_21x21x21.dat):
  - a ring of n_H = 8e4 cm^-3, from R = 0.032 to 0.123 pc from the z axis;
  - a slab of 1e4 out to the grid's edge, ring and slab both within
    |z| <= 0.071 pc;
  - 1e3 in the cavity inside the ring and above and below the slab.

So H-034's page was adapted:
  - The z maps are the face-on view, the x and y maps edge-on.
  - Beside the annulus means and the shell emissivities, cuts through each
    map's centre along both image axes.
  - The ring and slab are drawn on the maps, and the ring's extent on the
    profiles.
  - A "Compare with" choice among the three dusts. The profile's axis spans
    both curves; CO's differ by 1e10-1e12.

H-034's roundness tests assume a sphere, so two exact tests replace them.
The input is symmetric under x <-> y: the density and dust files equal
their own transposes exactly, and the star sits at the centre. The tests:
  - **Face-on swap:** the z map against itself with x and y swapped, in one
    quadrant, each pair once. The pixel at (x = b, y = a) is set against
    (x = a, y = b), with a > b, so the ratio reads y side over x side.
  - **Edge-on views:** the x view against the y view, pixel by pixel, in
    one quadrant.

Pixels under 1% of the peak are left out, and a test with fewer than 20
pairs is not reported.

### What they show

**Noise.** The rms of ln(ratio) per pair:

| run | vibrational H2 | rotational H2 | CO |
|---|---|---|---|
| silicate + PAH, silicate alone | 1.5-2.4% | 5.1-8.7% | 5.9-15.3% |
| pn150k's graphite | 14.8-22.9% | 14.3-20.3% | 34-75% |

At the same 1e7 packets, the molecular run's maps are noise-limited, CO
above all.

**An offset that is not noise.** In both original-dust runs the face-on
maps are fainter on the y side than on the x side:
  - the rotational lines by 3.0-5.5%. 0-0 S(1) is 0.945 in tp-orig and
    0.948 in tp-sil; the 95% bootstrap intervals over the pairs are
    0.934-0.958 and 0.938-0.958 (157 pairs, about 90 effective);
  - the vibrational lines by 0.25-0.74% (tp-sil's interval for 1-0 S(1),
    0.990-0.998, excludes 1; tp-orig's, 0.994-1.001, does not);
  - CO by 1-9%, on 24-28 pairs.

The x and y views agree to 0.3% in H2 (1.000-1.003) and 0.9% in CO. In
pn150k's run the face-on test reports two vibrational lines, 1-0 S(0) and
2-1 S(1) (64-75 pairs, 1.012-1.033, inside their +-18-23% scatter), and CO
(0.94-0.96, inside +-40-75%). Its other H2 lines have under 20 pairs.

In tp-orig's cells, set against their swapped partners ((i,j,k) against
(j,i,k), all 2,211 active pairs; mean ln of x side over y side, and its
standard error):

| quantity | rms per pair | mean ln |
|---|---|---|
| T_gas | 41% | -0.018 +- 0.009 |
| n_e | 36% | -0.018 +- 0.008 |
| x(H2) | 18% | +0.005 +- 0.004 |
| J(FUV) | 3.2% | -0.0022 +- 0.0007 |
| T_dust | 1.2% | -0.0022 +- 0.0003 |

What makes the face-on y side fainter is not tested. Nothing is attributed.

**Where the light sits** (z maps; half-light radii are 3D):

| run | 1-0 S(1) | rotational lines | CO |
|---|---|---|---|
| both original dusts | brightest annulus 0.110 pc, half within 0.117-0.118 | half within 0.20-0.23 pc: the slab and the gas outside the ring | half within 0.08-0.12 pc |
| pn150k's graphite | the cavity wall, 0.058 pc (H/H2 at 0.057); half within 0.064 | half within 0.067-0.076 | half within 0.10-0.17 pc |

### The page

Test Problem Line Maps, version 2, published 2026-10-16 22:43
(https://claude.ai/artifact/YUcrUd15ZjRaDzXyStZmho). Version 1 said
+-14-21% for pn150k's H2 noise; the full range is 14-23%. (Version 3,
2026-10-17, adds gas slices and Hbeta contours: H-039.)

  - **What it shows:** for each dust, the 14 lines' maps along z
    (face-on), x and y (edge-on), in log or linear over 2-6 decades, with
    the pixel readout. Beside each map, its annulus mean, its centre cuts or
    its shell emissivity, with another dust's for comparison. Below: the
    line's checks, the two exact tests, the transition radii, a gallery of
    all 14 lines, every line's normalized profile, the model and the notes.
  - **How it is built:** in the scratchpad's h037page/:
      - data.py writes the numbers from the runs' maps_h2co.fits and their
        cells;
      - radii.py takes the transition radii with tools/d260_roellig's
        reader. test_Problem names its composition by multiChemistry, so
        the reader's element list is taken from that file. Both components
        name the same file, abunPN150.in;
      - build.py writes the page (0.79 MB).

### Status

Done (2026-10-16): D-417 logged on production and merged; the maps and the
page. Open:
  - what makes the face-on y side fainter in the original-dust runs;
  - whether lineFluxH2.out should leave out the flagged cells (H-034, the
    user's word).

---

## H-038 - The branch installed for the user's runs (2026-10-17)

The user (2026-10-17): "I will need to run some models using this latest
version. Install it so I can use it."

**What is installed.** h2-model's HEAD, 78a74bd
(`pdr-coupling-v1.1-239-g78a74bd`), which holds production up to D-417
(7020835, merged at 15c5e69). No source, Makefile or data commit has come
after 901f1e8, the merge of D-414 and D-415 whose binary ran H-036's runs
and made H-037's maps, so the installed code is the code those runs used.

**Where.** The branch's prefix, `~/.local/mocassin_h2`, in the 3D flavour
(the one in which the level model runs), as the manual
(doc/manual-pdr-h2.md, section 2) installs it:

    make PDR=1 PDRGEOM=3D PREFIX=$HOME/.local/mocassin_h2 install

Production's own install in `~/.local` is not touched: its bin/ is
3fb58aa-dirty of 2026-10-05, 105 production commits behind, and its
`share/mocassin` is read by other checkouts' binaries too (D-330, D-388).

**What it replaced:**
  - bin/: the four programs of d26489e (2026-10-05 08:40, 187 commits
    behind);
  - share/mocassin: dustData/PAHneu_30.cat (the file without D-415's
    Im(m)) and three of the benchmarks' Cloudy inputs
    (pdr/hiipdr/cloudy/README.md and hiipdr.in, pdr/pn150k/cloudy/
    150k_PDR.in). data/ and dataPDR/ were already the repository's.
  - The replaced files are kept in the worktree's
    runs/_h2prefix_backup_2026-10-17/ (md5: mocassin 351c7c03...,
    PAHneu_30.cat 309df0fa...).

**The build** (scratchpad h038_install.sh; tracked tree clean, so no
`-dirty`):
  - `make clean` first. The worktree's binaries of 2026-10-16 15:23 had
    runs/h036-prefix compiled in, and make does not rebuild for a new
    PREFIX (.pdrflag stamps only PDR and PDRGEOM). A plain `make install`
    would have installed programs that read their data from a run
    directory.
  - The four flavours, h2Test and h2Slab: rc 0, no errors (10:01-10:03).
  - `make clean`, then the install: rc 0, 64 compiles, all with
    `-DPREFIX="/home/hmonteiro/.local/mocassin_h2"` and
    `-DRAYTHEIA -DRAYTHEIA_MO`.

**Checks on the install:**
  - the four installed programs are byte-identical to the worktree's,
    carry `pdr-coupling-v1.1-239-g78a74bd` and name the prefix in their
    data paths;
  - data/, dustData/, dataPDR/, benchmarks/ and examples/ under the prefix
    are the repository's (`diff -r`: no file differs; PAHneu_30.cat md5
    0a7018ab...);
  - SUNDIALS resolves through the rpath (~/software/sundials-7.8.0/lib),
    with no LD_LIBRARY_PATH;
  - the prefix is 34 characters, under D-416's ~90.

### The run test (prediction written before the launch, 10:05)

runs/h038-install-check: h036b-tp-orig's input with `pdrDataDir` removed,
so the binary reads dataPDR (and its h2/) from the prefix by default; the
installed binary itself, not a copy; 7 ranks and seed 1001 as h036b. The
code is h036b's (its binary mocassin.h036 is 901f1e8-dirty, with no
source, Makefile or data commit since) and the data are the same bytes
(runs/h036-prefix against the repository: no file differs in data/,
dustData/ or dataPDR/). No output names a path or the version.

Prediction: every output file byte-identical to h036b-tp-orig's but
summary.out, which differs only in its clock times (as in D-414's
before/after); run.log differs in its timings. About 25 min (h036b took
00:25:25 per processor, beside another 7-rank run).

### Results (10:20)

  - rc 0, stopped by the integrated test at iteration 17 as h036b did;
    00:15:12 per processor, alone on the machine.
  - It read the prefix: the log's data directories are the prefix's data/
    and dustData/, the coolants come from its dataPDR/, and with no
    `pdrDataDir` the level model takes `PREFIX/share/mocassin/dataPDR/h2`
    (pdr_mod.f90:5271). PAHneu_30.cat is read with 6 columns (Im(m)), as
    in h036b. No error in the log.
  - **24 of the 25 output files are byte-identical** to h036b-tp-orig's,
    lineFluxH2.out, h2Cells.out and h2Pop.bin among them. summary.out
    differs in 34 lines, all of them the 17 iterations' `finished at`
    clock times. The prediction holds.

So the installed programs are the ones that made H-036's runs and H-037's
maps, and they read their data from the prefix.

### Status

Done (2026-10-17): installed in `~/.local/mocassin_h2`; run with
`mpirun -np 14 $HOME/.local/mocassin_h2/bin/mocassin` (the manual,
section 5). Not done: production's `~/.local` install (2026-10-05, without
D-413-D-415) is left as it is, for the user's word.

---

## H-039 - The test_Problem page: gas slices and Hbeta contours (2026-10-17)

The user (2026-10-17): "for the artifact showing the lines for the
test_problem, include slice plots showing the input Hdensity, the Te and Ne
so we can evaluate those results as well. Include an option to overlay
Hbeta line emission contours on the molecular image plot".

**Where the numbers come from.**
  - n_H: the run's input density file. grid1.out's n_H equals it in every
    active cell (checked: largest difference 0).
  - T_e and n_e: grid1.out, the values the run ended with.
  - Hbeta: the code's own emissivity per cell, from mocassinPlot
    (plot.in `line 2`: HIRecLines(4,2) n_H dV, the Storey & Hummer table of
    D-371, the quantity output_mod sums for lineFlux.out). It is projected
    as tools/h034_maps.py projects the H2 and CO lines, with the flagged
    cells left out as output_mod leaves them out (line 634).
  - The flagged cells are exactly the cells at 30,000 K: update_mod.f90
    clips T_e there and sets lgBlack (lines 900, 930). 3, 3 and 19 in the
    three runs.

### Hbeta per cell (prediction written before the runs, 10:31)

mocassinPlot, the installed binary (H-038), on 1 rank (every rank writes
plot.out), in runs/h039-hbeta/<run>: a copy of each run's input with a
plot.in that asks for Hbeta alone, and links to its output files, so the
runs' own directories are not written to.

Prediction: for all three runs, 8 x the sum of plot.out over the active
cells that are not flagged equals lineFlux.out's Hbeta to within 1e-5.
output_mod sums the same HIRecLines(4,2) n_H dV in single precision and
skips the flagged cells. The flagged cells' own share is not predicted.

### Results (10:33)

  - mocassinPlot: rc 0, 2-3 s per run.
  - 8 x the sum over the active cells that are not flagged, against
    lineFlux.out's Hbeta: 1.0000009 (silicate + PAH), 1.0000010
    (silicate alone), 1.0000013 (pn150k's grains). The prediction holds.
  - The flagged cells hold 4.2e-5, 4.2e-5 and 5.9e-4 of the cells' Hbeta.
    No cell outside the model has any. mocassinPlot's cell volumes
    (grid4.out) are the maps tool's to 2e-7.
  - The maps are on the line maps' grid (checked), and each of the three
    projections returns lineFlux.out's Hbeta by the same ratio.

### What the slices show

The page's region table: volume-weighted medians with 16-84% ranges, over
each region's cells that are not flagged. The cavity is the 1e3 gas inside
the ring's inner edge (0.032 pc) within the slab's height; the halo is the
rest of the 1e3 gas.

| region (cells, volume) | T_e [K] silicate + PAH | T_e silicate alone | T_e pn150k's grains | n_e/n_H silicate + PAH | n_e/n_H pn150k's grains |
|---|---|---|---|---|---|
| cavity (53, 0.8%) | 21,100 (19,200-24,400) | 21,100 (19,200-24,400) | 24,800 (22,300-28,500) | 1.21 | 1.21 |
| ring (384, 7.5%) | 60.3 (53.6-67.0) | 56.0 (50.6-61.5) | 28.3 (16.9-82.9) | 3.75e-4 (to 4.25e-4) | 6.5e-5 (4.0e-5-3.7e-4) |
| slab (1519, 31.9%) | 29.6 (25.3-34.2) | 27.2 (23.7-31.1) | 26.5 (19.4-36.4) | 3.75e-4 | 2.4e-4 (6.0e-5-3.7e-4) |
| halo (2705, 59.8%) | 19.3 (18.6-12,700) | 18.2 (17.4-12,700) | 60.9 (48.4-12,600) | 3.78e-4 (to 1.13) | 3.81e-4 (to 1.12) |

  - **The flagged cells are all in the cavity** (3, 3 and 19), beside
    cells at 19,000-28,500 K.
  - **Electrons in the neutral gas.** In the original-dust ring and slab,
    n_e/n_H = 3.75e-4 is C + Mg + Si + S of abunPN150.in (3e-4 + 3e-5 +
    3e-5 + 1.5e-5), once ionized: there C+ is 99.9% of the carbon and
    x(H+) <= 3e-5 (84th percentile). In pn150k's ring the median cell has
    95% of its carbon in CO.
  - **x <-> y.** The x-z and y-z planes hold the same input gas. In the
    original-dust runs, swapped cells agree in T_e to 0.9% rms in the slab
    and 2.6-3.0% in the ring, but differ by 54% in the 1e3 gas. There
    69-72 pairs (of 2,210) differ by more than 65%, and without them the
    scatter is 2.3-3.0%. 14-17 of those pairs have one cell above 1,000 K
    and the other below. In pn150k's run the ring and slab differ by
    22-25%, the 1e3 gas by 61%. H-037's 41% rms is this.
  - Not attributed, and not tested: the pn150k grains' warmer halo (61 K
    against 18-19 K) and colder ring (28 K against 56-60 K); what makes
    swapped cells of the 1e3 gas land on opposite sides of 1,000 K.

### The page

Test Problem Line Maps, version 3, published 2026-10-17 10:52
(https://claude.ai/artifact/YUcrUd15ZjRaDzXyStZmho). Added:
  - **Hbeta contours** on the map viewer, on by default. They are drawn at
    0.5, 1e-1, 1e-2 and 1e-3 of the Hbeta map's peak, for the run and
    projection shown, by marching squares in log I through the pixel
    centres. The readout gives Hbeta at the pixel, and a legend names the
    overlays.
  - **The gas in slices.** The input n_H, T_e and n_e in the x-y, x-z or
    y-z plane at any cell offset:
      - log or linear scale, with one colour range across the three runs
        or the run's own;
      - the flagged cells outlined;
      - under each slice, its cut through a selected cell, horizontal or
        vertical, with the comparison run dashed;
      - a readout of the cell in both runs;
      - the region table.
  - The notes "Reading the slices and the Hbeta contours", and a column
    "Hbeta map / table" in the runs table.
  - **Checks:**
      - no script errors;
      - a scripted test (hover, click, slider, plane, scale, range, cut
        direction, the dust from the gas bench, the contour toggle, edge-on
        contours, the map readout) did what each control should;
      - light, dark and 400 px rendered and inspected.
  - **Builders** (scratchpad h037page/): data.py, which now also reads
    h039-hbeta/<run>/output/plot.out, grid1.out and the density file;
    build.py. Version 2's are kept as build_v2.py, data_v2.json and
    tp-maps_v2.html. Every number version 2 had is unchanged in the new
    data (checked).

### Status

Done (2026-10-17). Open, besides H-037's:
  - the dusts' T_e differences in the halo and the ring (not attributed);
  - what makes swapped cells of the 1e3 gas differ.

## H-040 - Production's D-418 merged and installed (2026-10-17)

The user (2026-10-17), after D-418's diagnosis and its proposal (fix in
production, merge into h2-model, install, rerun the K1a models): "Proceed
with the suggested strategy." Asked whether the bare-star model should be
rerun as well, so that both K1a models use one binary, they took the
strategy as proposed, which included it.

**What came in.** D-418 (188ba92, production): the collision rates of a
level pair now take the Boltzmann factor at the lower-ENERGY level, not
the lower index. niII.dat lists 4F9/2 (8393.9 cm-1) as level 2 and 2D3/2
(1506.9 cm-1) as level 3. Below 13.96 K exp(+9909/T) overflowed, the
unpivoted LU returned NaN, and the NaN spread from coolColl to T_e, the
grain charge and the chemistry. That is what crashed the NGC 7009 K1a
filtered-star run (~/Documentos/NGC7009_K1a, iteration 10, SIGSEGV);
D-418 has the rest. The merge is bb4f9aa, with no conflicts.

**The build and install** (the H-038 procedure):
  - The four flavours, with PREFIX=$HOME/.local/mocassin_h2, a make clean
    before each: rc 0 (20:27-20:28). h2Test and h2Slab: rc 0.
  - The replaced bin/ (78a74bd's, H-038; mocassin md5 67c94c39...) is kept in
    runs/_h2prefix_backup_2026-10-17_d418/.
  - `make clean`, then `make PDR=1 PDRGEOM=3D PREFIX=$HOME/.local/mocassin_h2
    install`: rc 0, binaries 20:29:23, version string
    pdr-coupling-v1.1-243-gbb4f9aa, data path in the prefix.

**Check.** The K1a starvation test (runs/starve-test there: LStar 1e-9,
11^3, the knot's abundances and dust, the PDR from iteration 2) crashed
with 78a74bd at 7 ranks. With the installed binary at 7 ranks it runs all
4 iterations to rc 0, with:
  - 0 "insane eta" (was 168);
  - 0 "Singular matrix" (was 318,500);
  - 0 CVODE failures (was 15,825);
  - 0 [D120] non-finite (was 7);
  - 0 NaN in grid1.out and pdrGrid.out (was 633 and 1270).

**Next.** Both K1a models are rerun with this binary, the filtered star
first (runs/rerun_d418.sh, systemd unit k1a-rerun-d418, from 20:30). The
pre-D-418 bare run is kept as runs/k1a-ps_preD418, the crashed one as
runs/k1a-ps-filt_crashed_it10. The filtered run passing iteration 9
without NaN is D-418's attribution test.

### Status

Done (2026-10-17).

## H-041 - Production's D-419 merged: plan at xhigh, execute with the code-executor (2026-10-19)

The user asked for a "code-executor" subagent that follows a plan exactly,
does not redesign and flags anything that blocks the plan. The user also
asked for a CLAUDE.md rule that code changes are planned with extra effort
and implemented by it at high effort. Both are production's D-419 (83bd0e4),
merged here at fa876a9.

  - **No conflicts.** The merge added three files' worth of changes:
    `.claude/agents/code-executor.md` (new), CLAUDE.md's section (28 lines,
    after Build) and DEVLOG.md's D-419. This CLAUDE.md keeps its branch
    note at the top.
  - **What the agent does differently here** follows from this CLAUDE.md
    and is written into the agent:
    - it builds with `PREFIX=$HOME/.local/mocassin_h2`, running `make clean`
      before a PREFIX change;
    - it builds h2Test and h2Slab as well as the four flavours;
    - it writes H-numbered entries in this log, and never in DEVLOG.md;
    - it installs into `~/.local/mocassin_h2` only on the user's go-ahead,
      quoted in the plan.

No code changed, so nothing was rebuilt. The agent has not yet been used on
a change.

### Status

Done (2026-10-19).

## H-042 - Production's D-420 and D-421 merged, built and tested here (2026-10-19)

The user: "H2 probably isn't a collider in gas-grain heat exchange ... make
a plan for this fix and execute it", and chose "Both, tested apart". The two
fixes are production's D-420 and D-421. The plan,
~/.claude/plans/iridescent-stirring-pie.md, was carried out by the
code-executor (production's D-419) in two parts. The tests ran here, because
the K1a runs that showed the symptom used this branch's install.

  - **Merges**, all with no conflict:
    - 1b5df3e: D-420, ce32641, H2 as a collider;
    - 01b782d: D-421, 0568eb0, the 4 pi;
    - 7f8a263 and 1ccd351: the DEVLOG results and L-9's closure.
    The first two carry git's default merge message without the
    attribution lines, as fa876a9 did.
  - **Builds.** `runs/d420-scripts/build_h2.sh` ran the four flavours,
    h2Test and h2Slab with this branch's PREFIX, rc 0 throughout:

    | merge | done by | mocassin md5 | version |
    |---|---|---|---|
    | 1b5df3e | 11:20:57 | ac08827f | pdr-coupling-v1.1-252-g1b5df3e |
    | 01b782d | 12:53:13 | 81cfe877 | pdr-coupling-v1.1-255-g01b782d |

    Neither is -dirty.
  - **Nothing installed.** ~/.local/mocassin_h2/bin/mocassin is still
    bb4f9aa (md5 8bbe67d7), the binary the K1a runs used. An install needs
    the user's word.
  - **Runs**, in runs/, 14 ranks, seed 1001, through queue.sh under
    systemd-run:
    - d420-k1a-dust10 and d420-hii31;
    - d421-k1a-dust10, d421-k1a-core and d421-hii31.
    The K1a inputs were copied out of ~/Documentos/NGC7009_K1a/runs, with
    `convTotals 1.e-6` appended so each run takes 30 iterations as its
    baseline did. The hiipdr input is H-031's, unchanged. Every run ended
    with rc 0, a clean exit, and 0 NaN, Singular, CVODE, "insane eta" and
    flagged cells.
  - **Results** are in production's DEVLOG, D-420 and D-421:
    - the cold-cell coupling is 1.08-1.20 of BFM's rate, from 0.0175 in the
      K1a cores before both fixes;
    - the K1a cold cores warm (coldest 3.84 -> 6.41 K and 6.55 -> 12.50 K)
      but stay well below the dust;
    - the ionized gas is 2.3% (K1a) and 3.4% (hiipdr) cooler.
    The H2 rotational-line misses come from H-043, which this branch's
    held H2 heating may be part of.
  - **For the K1a work:**
    - every K1a model run with the installed binary predates both fixes;
    - its report, ~/Documentos/NGC7009_K1a/report/code_issues.md item 2,
      calls the H2 omission NEW. It was logged at D-305 (L-9). The folder is
      read only, so the report is not edited.
  - **Scripts** are in runs/d420-scripts/ (on disk, git-ignored): compare.py,
    and the analysis scripts stale2.py, heatsplit.py, heatcensus.py,
    h2vol.py and cell.py.

### Status

Done (2026-10-19).

## H-043 - Molecular cells whose held PDR heating swings between iterations (2026-10-19)

Found while diagnosing H-042's H2 line misses. Measured, with the code read;
nothing changed.

**What is held.**
  - pdrStep sets pdrHeatXtra = heat(5) + ... + heat(10)
    (pdr_mod.f90:4545). On this branch heat(5..7) are the level model's
    (H-013):
    - formation, at pdrRate(NRGR) and the kinetic energy per H2 formed;
    - dissociation;
    - the net collisional exchange within X, h2CollHeat.
    heat(8..10) are 3D-PDR's: cosmic rays, turbulence and the chemistry's
    13 tagged reactions.
  - The next temperature search adds pdrHeatXtra/Hden to heatInt
    (update_mod.f90:2449), held at every trial T. thermBudget's column 2 is
    that addition at the last evaluation.

**The order within an iteration** (iteration_mod.f90):
  1. h2LevelModel, one sweep (:1043), at the T_e and field the iteration
     starts with;
  2. updateCell, the T search (:1261), with the pdrHeatXtra of the previous
     pdrStep;
  3. pdrStep (:1986), which sets the next pdrHeatXtra at the new T_e, with
     h2Heat from step 1.
D-404's second ionization solve follows, but it returns before the thermal
balance (update_mod.f90:337-344). The finished model then gets 12 sweeps of
the level model (:3254, :3283). So the written thermBudget column is
iteration N-1's pdrStep. pdrGrid.out, h2Cells' 3D-PDR terms (pdrHeatH2) and
its levels' terms are iteration N's.

**The rebuild** (runs/d420-scripts/heatsplit.py, heatcensus.py). From the
written model:
  - heat(8) = 9.4 eV zeta x(H2), with zeta = 5e-17;
  - heat(9) = 7e-29 per H, at v_turb = 1 km/s;
  - heat(10) from pdrGrid's abundances and rates_reduced.d at the final T_e,
    over the 13 reactions tagged in run.log;
  - heat(5..7) from h2Cells' columns 21-23.

| run | molecular cells | median held/rebuilt | over 3x | over 10x | T_e of those over 3x, median (max) |
|---|---|---|---|---|---|
| k1a-flow-q-dust10 (bb4f9aa) | 218 | 0.970 | 18 | 6 | 46.9 K (166.8) |
| d420-k1a-dust10 | 223 | 0.969 | 18 | 6 | 47.2 K (165.3) |
| d421-k1a-dust10 | 218 | 0.970 | 23 | 11 | 47.8 K (204.7) |
| k1a-flow-q-core3.5e5 (bb4f9aa) | 271 | 0.985 | 22 | 8 | 56.5 K (102.1) |
| d421-k1a-core | 268 | 0.995 | 23 | 7 | 56.1 K (131.9) |
| d420-hii31 | 13549 | 1.000 | 95 | 44 | 25.1 K (37.5) |
| d421-hii31 | 13547 | 1.000 | 119 | 56 | 25.1 K (49.7) |

  - In the cells over 3x, the part not rebuilt is 38-80% of all their
    heating.
  - In cold, steady cells the rebuild closes to 2%. For example, hiipdr
    (15,18,12) at 10.6 K: held 7.29e-28, rebuilt 7.29e-28.
  - (51,1,1) of d421-k1a-dust10 is outside the count, because its rebuilt
    total is negative. Its numbers, per H:
    - held 1.51e-22;
    - cosmic rays 3.7e-28, turbulence 7.0e-29, chemistry 7.3e-27;
    - the levels -1.73e-22, its H2 line cooling at 955 K;
    - pumping 1.6e-37 s^-1, and 3D-PDR's photodissociation and pumping
      heating at the last pdrStep exactly 0.
  - hiipdr cells at A_V 2.2-2.6 sit at about 11 K or 35-50 K, and swapped
    between d420 and d421 in both directions.

**Ruled out, by reading the code:**
  - damping: iterDamp is 0, and it damps abundances only;
  - pdrStep skipping a cell: it has no return;
  - a local cosmic-ray rate: ZETALOCAL is pdrZetaMod, the input's;
  - the level model's per-rank results summed twice: r1Tmp is cleared each
    sweep (pdr_mod.f90:5412);
  - an inconsistent level solve. h2Solve is a direct steady-state solve at
    T (h2_mod.f90:1516), and h2CollHeat uses the same T, colliders and
    populations. With no pumping, the exchange can return to the gas at
    most what formation puts in, about 2e-25 per H in (51,1,1).

**The hypothesis from before this entry, now narrowed.** Earlier today the
excess in (51,1,1) was read as the held H2 term (heat(7)) going stale
through the T search or flipping sign between passes, like D-166's coolant
flaw. Against iteration N's state, a consistent level solve cannot give
+1.5e-22 there, so the stale-heat(7) reading would need pumping that
iteration N does not have. What the two-iteration order leaves open is
iteration N-1:
  - its field, in cores where half the cells get no FUV packet (D-421 (b));
  - its T_e;
  - its chemistry.
Any of these could have set a heating that iteration N no longer has. So
the excess is at least partly the PDR heating swinging between iterations.
It is not shown to be a missing term.

**What it does.**
  - It carries D-421's H2 line misses: dust10's 0-0 S(2) x13.5 through
    (51,1,1), and the core's 0-0 S(1) x1.10 through (39,3,3) and (43,1,4).
  - D-420's 6% in 0-0 S(1)/S(0) came through warm transition cells that may
    be the same class.
  - In the K1a runs, the H2 rotational lines carry this rather than the
    physics of any one change.

**Not yet known.**
  - Which term swings, and why.
  - Whether production has it. There heat(5..7) are 3D-PDR's, and the swing
    has not been checked.
  - Whether it settles with more iterations, or is a period-2 cycle.

**The decisive measurement** records, for a list of cells at every pdrStep:
heat(1:12), h2Heat(1:3), h2Sol, h2Pump, the T_e it was evaluated at, and
the held value each T search used. That is a code change. It needs a plan
and the user's word.

### Status

Open (2026-10-19).

## H-044 - The D-420/D-421 binary installed (2026-10-19)

The user (2026-10-19, 18:54), after H-042's report listed the install as
their decision: "install the new binary".

**What is installed.** h2-model at 338c272. Its source is 01b782d's, the
D-421 code merge: `git diff 01b782d HEAD -- source Makefile tools` is
empty, and the three commits since (7f8a263, 1ccd351, 338c272) carry the
DEVLOG entries only. So the binary holds D-420 (H2 a gas-grain collider)
and D-421 (the term in each balance's own units) on top of bb4f9aa's
D-418.

**The build and install** (the H-038/H-040 procedure, runs/d420-scripts/
build_h2.sh and install_h2.sh, logs h2_build_inst1019.log and
h2_install.log):
  - The four flavours, PREFIX=$HOME/.local/mocassin_h2, make clean before
    each: rc 0, 0 errors (18:55:52-18:57:22). h2Test and h2Slab: rc 0.
  - The replaced bin/ (bb4f9aa's, H-040; mocassin md5 8bbe67d7) is kept in
    runs/_h2prefix_backup_2026-10-19_d421/.
  - `make clean`, then `make PDR=1 PDRGEOM=3D PREFIX=$HOME/.local/mocassin_h2
    install`: rc 0, 0 errors, binaries 18:57:59, version string
    pdr-coupling-v1.1-260-g338c272 in all four, data path
    ~/.local/mocassin_h2/share/mocassin/.
  - md5: mocassin 5179c87e, mocassinWarm d04021e2, mocassinOutput a436f48f,
    mocassinPlot 28599e41.

**Check.** No new run. The installed mocassin and the binary D-421's runs
used (runs/d421-*/mocassin.d421, 01b782d, md5 81cfe877, built with the same
prefix) are the same size, 1,529,216 bytes. `cmp -l` finds 29 differing
bytes:
  - 9 in the version string (offset 1,288,669: 260-g338c272 for
    255-g01b782d);
  - 20 at offsets 864-883, the SHA-1 of .note.gnu.build-id (0x350 + 16),
    which hashes the rest.
Nothing else differs. So the installed code is the code H-042's runs
tested (d421-k1a-dust10, d421-k1a-core, d421-hii31: rc 0, clean, 0 NaN,
0 flagged).

**What it means for the K1a work.**
  - Every K1a run from now on has both fixes. Every K1a run and page before
    it has neither: the cold cores warm (6.41 and 12.50 K at the coldest)
    and the ionized gas cools 2-3.5% (D-421).
  - H-043 is not resolved. The K1a H2 rotational lines stay unconverged.

**Not touched.** Production's install in ~/.local (pdr-coupling-v1.1-8-
g3fb58aa-dirty, 2026-10-05) has neither fix. Its update was not asked for.

### Status

Done (2026-10-19).

## H-045 - Pushing h2-model to GitHub (2026-10-20)

The user (2026-10-20), after production's D-423: "should I push
~/software/mocassin_h2 ?"

**What it would be.** ~/software/mocassin_h2 is a worktree of the same
repository, so its branch would go to hektor-monteiro/mocassin-pdr (public)
as a branch named h2-model. The remote's main stays production's.
  - h2-model has no upstream, and push.default is `upstream`, so a plain
    `git push` from the worktree fails. `git push -u origin h2-model` (from
    either checkout) creates the remote branch and sets the upstream, after
    which a plain `git push` from the worktree works.
  - It holds every production commit (by merge) plus 141 of its own, H-001
    (e94a1bd, 2026-09-28) to the D-423 merge (bc1b13e). If pushed before
    main, production's commits go up with it; the order does not matter.
  - Over production: 72 files, +63,587 lines. New: 27 in dataPDR/h2, 24 in
    tools/ (5 of them patches of this repository's source), 4 in source/,
    DEVLOG-H2.md and a doc. Largest blob 1.5 MB
    (dataPDR/h2/coll_rates_He_ORNL.dat). No tokens, keys or passwords in the
    added lines. runs/ is ignored.
  - dataPDR/h2 is Cloudy c25.00's data/h2, copied unmodified, with the
    original references and Cloudy's zlib notice in dataPDR/h2/README.md
    (H-001, H-004), which is what that licence asks of a redistribution.

**Advice given.** Push it, after main, as its own branch.
  - These 141 commits, a month of work and the commits that the K1a runs and
    the installed binary (H-044) name, exist on this disk only.
  - It is work in progress (H-043 open; the K1a H2 rotational lines
    unconverged). DEVLOG-H2.md says so, and the branch is not the default.
  - DEVLOG-H2.md becomes public with it, K1a results included. That is the
    user's call.

### Status

Open (2026-10-20): nothing pushed, awaiting the user.

Done (2026-10-21): the user pushed from their own terminal; origin/h2-model
went to 3395717 (doc/h2-radiation-molecules, the LaTeX description) at
09:15:52, with production's main at 62c6e53 (DEVLOG D-423). The same day
production was released as pdr-coupling-v1.2 at 584e633 (D-425), merged
here as 1ed9714 (DEVLOG.md and README.md only). The H2 model is not part
of that release; this branch stays work in progress.

---

## H-046 - Merged into production as pdr-coupling-v2.0 (2026-10-21)

Production's DEVLOG D-429 (the merge and its check) and D-430 (the release)
hold the detail; this is the branch's record of it.

  - **The merge.** On production, `git merge --no-ff h2-model` gave c1ea374
    with no conflict: production's tree became this branch's, plus D-429's
    opening. The four flavours, h2Test and h2Slab built rc 0 there
    (pdr-coupling-v1.2-154-gc1ea374).
  - **The check, with the production build** (runs in production's
    runs/_release_v2):
    - hiipdr 31^3 with d421-hii31's input reproduces it in all 26 output
      files, apart from summary.out's 15 clock times;
    - pn150k 41^3 with d405-pn41-d0's input (seed 1001, 18 iterations) is
      the first run here of D-418, D-420 and D-421:
      - healthy (3 flagged cells against 2);
      - ionized median T_e x0.9964; Hbeta +0.49%; forbidden lines -0.8 to
        -2.7%;
      - H2 1-0 S(1) 0.9982, 2-1 S(1) 0.9978, 0-0 S(0)-S(2) 0.9981-0.9998;
      - the one cold-core cell 21.53 -> 24.51 K against dust at 24.43 K;
      - the level model took 97.7 of the run's 149 minutes.
    Every predicted range was met.
  - **The release.** pdr-coupling-v2.0 is on 53c17eb, which carries the
    README, CLAUDE.md and man page rewritten for the H2 model. It came back
    to this branch as a fast-forward of `git merge pdr-photoionization`.
  - **From here.**
    - H2 work continues on this branch, logged here, and reaches production
      by merging once validated.
    - Production is merged in as before.
    - CLAUDE.md is now the same text on both branches, so the note at its
      top is no longer branch-specific.
  - **Open, carried into the release:**
    - H-002 (the transition zone's H2 abundance);
    - H-021/L-43 (transition-zone H2 above Cloudy's);
    - H-037 (test_Problem's x <-> y asymmetry);
    - H-043 (held PDR heating swinging in some molecular cells).
  - **Not done:** no push. ~/.local/mocassin_h2 is unchanged (338c272, the
    same code as the tag).

### Status

Done (2026-10-21).

---

## H-047 - Release pdr-coupling-v2.0.1 merged in, with the D-438 fix (2026-10-24)

The user (2026-10-24): "tag a new release (pdr-coupling-v2.0.1) that
includes the D-438 fix. Apply the fix also to h2-model branch". The release
is production DEVLOG D-439 (tag on 7fdaa9e).

**The defect.** Production DEVLOG D-438: a PDR build (3D or 1D) segfaulted
in the first iteration on any model without the `pdr` keyword. Seven
diagnostics in `update_mod.f90` and `output_mod.f90` read arrays that
setMotherGrid/resetGrid allocate only with `pdr`, or Hden, which exists only
with gas. This branch had them too, since they date from D-138 to D-236.
The fix (6d05ce1) guards each read inside its `#ifdef PDR` block. Nothing a
`pdr` run computes changes: production's T4 found a hiipdr21 run on the 3D
build byte-identical in every output to the pre-fix binary's.

**The merge.** `git merge pdr-photoionization` at 723a7e8 brought in 24
commits (production f4d8bf1..7fdaa9e: D-437's documentation increment, D-438,
D-439) as merge 24e8e6c, with no conflict. After it, `git diff
pdr-photoionization h2-model` lists only DEVLOG-H2.md: this branch has had
no code of its own since H-046.

**Checks** (2026-10-24, PREFIX ~/.local/mocassin_h2, runs/h047/):
  - `make mocassin`, `make PDR=1 mocassin`, `make PDR=1 mocassinWarm`,
    `make PDR=1 PDRGEOM=3D all` and `make PDR=1 PDRGEOM=3D h2Test h2Slab`:
    each rc 0, no errors; the binaries report
    pdr-coupling-v2.0.1-6-g24e8e6c.
  - HII40 (benchmarks/gas with maxIterateMC 60, randomSeed 1001, 14 ranks)
    on this branch's 3D build: converged at 18 iterations, clean exit;
    lineFlux.out, grid0-2, temperature.out, ionratio.out and SED.out are
    byte-identical to production's plain-build run
    (mocassin_docs/runs/docs-v2.0/lex-HII40).
  - The data installed in ~/.local/mocassin_h2 match the branch's data/ and
    dataPDR/ apart from the two Badnell fit files production removed at
    D-435, which no code reads.

**Installed (2026-10-24, the user: "Yes").** `make clean && make PDR=1
PDRGEOM=3D PREFIX=$HOME/.local/mocassin_h2 install` at 92a17d3: rc 0. The
binaries report pdr-coupling-v2.0.1-7-g92a17d3, replacing 338c272's, which
had the defect. Check: the installed quickstart HII40, run with
~/.local/mocassin_h2/bin/mocassin at 14 ranks, converged at 18 iterations.
Its lineFlux.out, grid1.out and grid2.out are byte-identical to production's
documented run.

**Not done:** nothing is pushed.

### Status

Done (2026-10-24).

## H-048 - Documentation increment 3 merged in (2026-10-24)

The user (2026-10-24): "Merge what has been done in h2-model branch then
Proceed to increment 4". What had been done since H-047 is production's
documentation increment 3 (production DEVLOG D-440).

**The merge.** `git merge --no-ff pdr-photoionization` at 5dbc89e brought in
9 commits (production 7fdaa9e..de586ae) as merge d26e8f3, with no conflict:
the tutorial page docs/tutorials/dust-gas-pdr.md and its figures,
examples/tutorial (the test problem with pn150k's graphite, plot_slices.py,
check_model.py), tools/mocread.py reading multiChemistry models,
tools/h034_maps.py finding its data without pdrDataDir, and the README,
manual-pointer and DEVLOG changes. `git diff 24e8e6c d26e8f3 -- source
Makefile data dataPDR` is empty, so no build was redone; `git diff
pdr-photoionization h2-model` again lists only DEVLOG-H2.md.

**Not done:** ~/.local/mocassin_h2 is not reinstalled. Its binaries need
nothing from this merge, but its share/doc/mocassin/examples has no
tutorial/ directory until the next `make install` (production's ~/.local
neither). Nothing is pushed.

### Status

Done (2026-10-24).

## H-049 - D-441 and D-442 merged in (2026-10-24)

The user (2026-10-24): "Merge what has been done in h2-model branch then
Proceed to increment 4". Increment 4a (production DEVLOG D-441, D-442) is done
and merged into production (4135ebb), and reaches this branch as planned.

**What came in** (production 832e971..4135ebb, merge ebeeb9b, no conflict):
  - D-441, code:
      - iterateMC no longer copies gas-only arrays into the iteration-start
        snapshots of a model without gas, which crashed every dust-only
        model in iteration 1;
      - dust-only runs stop on the converged-cell share;
      - writeSED adds escapedPackets' bucket 0, where a source in an
        inactive cell books the packets that leave without interacting,
        and its trailer is in 1e36 erg/s.

    Every output but SED.out is unchanged for gas and PDR runs (production's
    T4, T5). SED.out changes for every model whose source sits in a cavity.
  - D-441, fixtures: the 1D dust fixtures allow 30 iterations.
  - D-442: the 1D dust benchmark page, mocread's read_dust and full
    read_sed, docs/bench/ercref.py and dust.py.
  - `git diff pdr-photoionization h2-model` lists only DEVLOG-H2.md.

**Checks** (runs/h049/, PREFIX ~/.local/mocassin_h2):
  - **Builds:** `make clean` then mocassin, PDR=1 mocassin, PDR=1
    mocassinWarm and PDR=1 PDRGEOM=3D all, then h2Test h2Slab; each rc 0.
    The 3D binary (md5 7ac0c9b8a137897c4a88e75d2394a02a) reports
    pdr-coupling-v2.0.1-40-gebeeb9b.
  - **Data:** the prefix's dustData/sil-dlee.nk and nuDustRyd.dat are
    identical to production's.
  - **p0tau10** (benchmarks/dust/1D fixture + randomSeed 1001, 14 ranks) on
    that binary stops "NOT CONVERGED after 30 iterations: converged cells
    93.85%", as production's T3 did. SED.out, dustGrid.out, grid0.out,
    grid3.out, photoSource.out, tauNu.out, pdrFUV.out and pdrFUVspec.out are
    byte-identical to T3's; summary.out differs only in its clock lines.

**Not done:** ~/.local/mocassin_h2 is not reinstalled; its binaries are still
92a17d3's (H-047), without D-441. Nothing is pushed.

### Status

Done (2026-10-24).

## H-050 - Release v2.0.2 and documentation increment 5 merged in (2026-10-25)

What production did after H-049 reaches this branch by merge 5a76742 (production
53eab97), with no conflict:
  - D-443: release `pdr-coupling-v2.0.2`, tagged on a048fc7;
  - D-444: the documentation chapters on the MOCASSIN core
    (docs/physics/mocassin/), with 26 defects of the core recorded as
    L-64..L-89 in doc/pdr-status.md, none fixed;
  - D-444: 25 references in references.bib, and a docs/.gitignore rule that
    re-includes the chapter directory, which the root rule for the
    executable `mocassin` hid.

`git diff 0e18054 5a76742 -- source Makefile data dataPDR` is empty, so nothing
was rebuilt; `git diff pdr-photoionization h2-model` lists only DEVLOG-H2.md.

The defects apply to this branch as much as to production. The ones that touch
what the H2 work computes are:
  - L-78: free-free emission above the H and He edges uses another cell's Gaunt
    factors;
  - L-88: the resonance-line escape probability samples eight directions;
  - L-79 and L-89: dust heating and means with several species.

None is fixed here either.

**Not done:** ~/.local/mocassin_h2 is still 92a17d3's (H-047). Nothing is pushed.

### Status

Done (2026-10-25).

---

## H-051 - Production's D-445 to D-463 merged in (2026-11-07)

The user (production D-463): "merge these changes to the other branches in
the repository". What production did after H-050 reaches this branch by
merge 2d6f697 (production 46f697d), with no conflict. This branch's own
commits since H-050 change only DEVLOG-H2.md, so `git diff
pdr-photoionization h2-model` again lists only DEVLOG-H2.md.

**What it brings, by what a run computes:**
  - **D-447:** collisional excitation of H I is emitted as well as cooled
    (Lya and Halpha), and the grains absorb that Lya.
  - **D-450:**
    - pdfSrc and reemission.out record the re-emission by emitter;
    - a Q file's largest grain radius is no longer extrapolated;
    - hydrogen's balance takes the charge transfer of the heavy elements'
      stages above 1+, in its own rate and in the rate handed to the
      chemistry.
  - **D-454:** SED.out is the continuum, and the transported lines go to
    SEDlines.out.
  - **D-462:** stochastic heating (`quantumHeatGrain`) on the grain's whole
    heating, with qheat_mod, qhTest and tools/d462_qheat_check.py. Without
    the keyword nothing changes, bit for bit.
  - **The rest, which changes nothing a run computes:**
    - D-458 makes Cloudy's `sphere static` the standard for comparisons;
    - D-456/D-457 and D-459 to D-461 are analyses, documentation and the
      ~/.local reinstall;
    - D-463 logs L-98, the stochastic-heating level grid.

D-447 and D-450 change H2 results here, as they did production's: D-447 and
D-450 C change the H I/H+ balance and the Lya field, through the
chemistry's rate and the H2 level model's pumping. D-454 changes only the
SED's bookkeeping, and D-462 acts only with the keyword. The H2 benchmarks of this
branch have not been rerun with them.

**Builds** (runs/h051/build.sh and build.log, `PREFIX=$HOME/.local/mocassin_h2`,
make clean between flavours):
  - the four flavours: rc 0, 0 errors;
  - h2Test, h2Slab and qhTest: rc 0;
  - the version string is pdr-coupling-v2.0.2-87-g2d6f697;
  - qhTest's md5 (37063ffa) is production's, since qheat_mod is standalone.

**Not done.** ~/.local/mocassin_h2 is still 92a17d3's (H-047). No model was
rerun. Nothing is pushed.

### Status

Done (2026-11-07).

---

## H-052 - Production's D-463 close and D-464 merged in (2026-11-07)

What production did after H-051 reaches this branch by merge ace30ad
(production 174c628), with no conflict. `git diff pdr-photoionization
h2-model` again lists only DEVLOG-H2.md.

The changes are documentation only, with nothing in source/, the Makefile,
data/, dataPDR/ or tools/, so nothing was rebuilt:
  - D-463's close: the merges of H-051 recorded on production;
  - D-464: L-99 (Medium), the resonance lines are not transferred. A packet
    drawn on one of them is destroyed by the emitting cell's dust with
    probability 1 - f_esc; the rest is traced thin, and nothing scatters
    it.
  - D-464 also recounts how the original dusty MOCASSIN treated these lines
    through `resLinesTransfer`.

L-99 matters here too. The H2 level model reads `Jste`, which near 1216 A
holds only the thin escaping Lya. A resonant-scattering transfer would change
that field.

Nothing is pushed.

### Status

Done (2026-11-07).

## H-053 - Production's D-465 to D-470 merged in (2026-11-19)

The user, after GitHub's main was updated to production's 48bfdd5:
"update docs and h2-model".

What production did after H-052 reaches this branch by merge 374f6f3
(production 48bfdd5), with no conflict. `git diff pdr-photoionization
h2-model` again lists only DEVLOG-H2.md.

The changes are documentation only. `git diff --stat 174c628 48bfdd5`
over source/, the Makefile, data/, dataPDR/, tools/, benchmarks/ and
examples/ is empty, so nothing was rebuilt. D-466 had added the
`fieldAverage` code; D-467 removed it by restoring the source to 6e08049,
whose source is 174c628's. What arrives:
  - D-465: the High limitations ranked for the 3D PDR+H2 model.
  - D-466 and D-467: the field averaged over iterations (`fieldAverage`)
    built, tested on hiipdr and removed; the code is kept under the tag
    `d466-fieldaverage-reverted`, which is local only.
  - D-468: H-043's heating census on D-466's hiipdr series. The cells whose
    held PDR heating swings over 10x fall 49/16/1/0 at 1x/4x/16x/64x the
    packets, so on hiipdr L-55 is L-26's field noise. K1a's warm cells,
    which carry the H2 rotational lines, are not tested.
  - D-469: the path biasing (`pathStretch 0.5`) does not replace the
    packets; the named H2 lines at 4x were 0.2-0.4% off 64x's.
  - D-470: `origin` pushes over SSH, and CLAUDE.md's new "Pushing" section
    allows a push only on the user's explicit go-ahead for it. The merge
    brings that CLAUDE.md here, so the rule holds in this worktree too.

### Pushed

On the user's go-ahead, after a dry run showing both as fast-forwards:
  - `docs`, fast-forwarded in ~/software/mocassin_docs from 174c628 to
    48bfdd5, to GitHub's docs;
  - `h2-model`, with this entry, to GitHub's h2-model.
No tag is pushed.

### Status

Done (2026-11-19).

## H-054 - Production's D-471 to D-494 merged in (2026-11-26)

The user, after production was pushed to GitHub's main (33088d3): "lets
merge these changes into The h2 worktree".

What production did after H-053 reaches this branch by merge 63688d2
(production d7f73cd: 33088d3 and the DEVLOG note of that push), with no
conflict. `git diff pdr-photoionization h2-model` again lists only
DEVLOG-H2.md.

**Source changes.** `git diff --stat 48bfdd5 63688d2 -- source Makefile
dataPDR tools` lists 11 files. Three changes alter what a run computes,
each A/B-tested on production's best models:
  - **D-489:** C+ + OH (reactions 94, 95) at the quantum statistical rate of
    Dagdigian (2019), in dataPDR/rates_reduced.d.
  - **D-492:** C+ + H2, O + H2, C + H2, CH + H2 and OH + H2 take their
    coefficients level by level from this branch's own level model.
    - The cell's coefficient is the mean over the 302 populations.
    - The data are in dataPDR/rates_h2_levels.d, written by
      tools/d492_h2_level_rates.py; the code is readH2LevelRates and
      applyH2LevelRates in pdr_mod.f90.
    - 3D build only.
  - **D-494:** CO's shielding is that of Visser, van Dishoeck & Black
    (2009), at each cell's own CO line width (T and pdrVturb) and T_ex = T.
    - The data are in dataPDR/co_shield_visser2009.d, written by
      tools/d494_co_shield_visser.py.
    - The code is COSHIELD in shield.F90 and readCOShield in pdr_mod.f90.
    - Both builds.

D-492 is the first change that feeds the level model's populations into the
chemistry's reaction coefficients. Until then they set the Solomon rate,
the H2 heating and the H2 lines (since pdr-coupling-v2.0, D-429/D-430).

**Not changed by code:** documentation and analysis, D-471 to D-494. These
are the Cloudy comparisons and audits (D-483 to D-491), the best-model pages
and benchmark docs (D-480 onward), and the documentation of the data.

**Build check (runs/h054/build.sh, a copy of H-051's).**
- The four flavours, `make clean` between, with
  PREFIX=$HOME/.local/mocassin_h2, then h2Test, h2Slab and qhTest: all rc 0,
  0 errors (runs/h054/build.log).
- The binaries carry the h2 prefix (28 strings).
- As in production's logs, the version line is empty: the
  `pdr-coupling-v` string is not in the binary.

**Not done:**
- Nothing rerun.
- Nothing installed. ~/.local/mocassin_h2 still holds the 2026-10-24
  binaries, and its dataPDR has neither rates_h2_levels.d nor
  co_shield_visser2009.d. The new code stops if either is missing.
- Until a `make PREFIX=$HOME/.local/mocassin_h2 install`, runs of this
  branch's new binaries need pdrDataDir at this worktree's dataPDR.

### Pushed

On the user's go-ahead ("push both"), after a dry run showing both as
fast-forwards:
  - production's `pdr-photoionization` to GitHub's main, 33088d3 ->
    d7f73cd (the DEVLOG note of D-494's push);
  - `h2-model`, with this entry, to GitHub's h2-model, from 7262f67.
No tag is pushed.

### Status

Done (2026-11-26).


## H-055 - Production's D-495 to D-497 merged in (2026-11-28)

The user: "merge recomb-chianti into production and The h2 worktree, update
best model pages and documentation".

**The merges.** Production merged recomb-chianti (ecd81b8, D-497) at
c6e4818. This branch then merged production at 3f47264, with no conflict
(`git merge-tree` first). `git diff pdr-photoionization h2-model` again
lists only DEVLOG-H2.md.

**What changes what a run computes: D-497 only.**
- **The data.** The total recombination coefficient into every stage of
  every element (radiative plus dielectronic) now comes from CHIANTI 10.1's
  fits:
  - Badnell (2006) RR and the dielectronic series of Badnell et al. (2003)
    onward for most ions;
  - the older fits CHIANTI keeps for the rest.
- **The code.** source/recomb_mod.f90 (readRecombData, recombAlpha) reads
  data/recombination_chianti10.1.dat, written by
  tools/d497_recomb_chianti.py. calcAlpha takes every stage from it.
- **Removed:** radRecFit, dielectronic, the oxygen DR fallback (L-66, closed)
  and frontLines' own V&F copy.
- **For this branch's physics:**
  - the chemistry's C+ + e- (D-358 links) is Badnell's low-T DR, x2.2-2.8 at
    30-100 K, so neutral C rises x2.5 behind the fronts;
  - Mg+ + e- is x0.6-1.3 at 10-300 K;
  - H+ and He+ are unchanged (H) or 5% (He).

  The level model's colliders and e- move with the chemistry.
- **Production's A/B on its best models:**
  - H2 lines -0.9 to -1.4% (hiipdr) and -1.6 to +1.0% (pn150k);
  - hiipdr [S IV] 10.5 3.18 -> 1.11 of Cloudy, and its CO lines x0.64-0.74;
  - pn150k [C I] 609/370 0.46 -> 1.17 of Cloudy.

  Details are in DEVLOG.md D-497.

**Build check** (runs/h055/build.sh, a copy of H-054's):
- the four flavours, `make clean` between, with
  PREFIX=$HOME/.local/mocassin_h2, then h2Test, h2Slab and qhTest: all rc 0,
  0 errors (runs/h055/build.log), with the prefix baked in (26 strings);
- data/recombination_chianti10.1.dat installed into
  ~/.local/mocassin_h2/share/mocassin/data (md5 580275ea), the only file the
  new code reads that the prefix lacked;
- docs: pytest 109 passed, sphinx rc 0, fortref check only
  fortref.unpushed.

Nothing is pushed.

## H-056 - Production's D-497 documentation merged in (2026-11-28)

The user: "merge production into h2-model again so it gets the docs and the
DEVLOG".

**The merge.** This branch merged production 2b38d29 at 50d4673, with no
conflict. `git diff pdr-photoionization h2-model` again lists only
DEVLOG-H2.md, and DEVLOG.md equals production's.

**What it brings.** Four production commits made after H-055's merge
(3f47264):
- 9a889a9: the hiipdr and pn150k docs benchmarks on hii-41e and pn-61e
  (manifest, committed inputs, re-reduced data, page numbers, index,
  status page header);
- 12a8b71: two number corrections (hiipdr's deep C+ falls to about a fifth;
  pn150k's CO lines rise 5-11%);
- f22bfe0: the Lexington page on the D-497 runs (lexington.toml, re-reduced
  data, rewritten text);
- 2b38d29: DEVLOG D-497 Part 4 (the merges, the production check, the docs
  and page updates).

None touches source/, Makefile, data/, dataPDR/ or tools/, so nothing a run
computes moves, and H-055's build check and install stand.

**Docs check:** pytest 109 passed, sphinx rc 0 (runs/h055/sphinx_h056.log),
fortref check only fortref.unpushed.

Nothing is pushed.

## H-057 - The ionized-zone H2 excess on the D-497 runs, and the way back into H-021 (2026-11-28)

The user: "lets go back to work on H2 excess in the ionized zone."

**Where the gap stands.** D-495 measured it on hii-41d and pn-61d. The best
runs are now production's hii-41e and pn-61e (D-497, CHIANTI recombination
data). h2-model's code is production's since H-055, so they are this
branch's baseline too. Two of D-495's scripts were copied, unchanged but for
their inputs, to runs/h057/ana: rad057 (rad495) and budget057 (budget495).
Both are scored against the same D-491 Cloudy reruns.

**Radial medians, H2/nH MOCASSIN over Cloudy** (Cloudy's front at
x(H+) = 0.5; D-495's values in brackets):

    hiipdr  r [pc]  1.11   1.39   1.67   1.95   2.23   2.51   2.79   3.07   3.35   3.63
            now     3.6    4.0    3.5    5.9    5.1    7.2    10     16     50     4000
            D-495   (3.6)  (4.1)  (3.5)  (5.9)  (5.1)  (7.1)  (10)   (16)   (54)   (4300)
    pn150k  r [pc]  0.010  0.022  0.034  0.047  0.059  0.072  0.084  0.097  0.109  0.122  0.130
            now     72     12     12     20     27     30     28     22     39     137    147
            D-495   (76)   (14)   (14)   (21)   (27)   (30)   (28)   (22)   (40)   (153)  (161)

As in D-495, hiipdr's 3.63 pc bin is the offset between the two fronts: 1 -
x(H+) there is 0.31 in MOCASSIN against 0.018 in Cloudy. D-497 moved the
ratio by at most 15%, lowering it slightly in pn150k's inner bins.

**Budgets** at the sampled cells (pdrReacRates.out, x(H+) >= 0.01), each
matched to the Cloudy zone nearest in log(1 - x(H+)):

| | hiipdr (7 cells, x(H+) 0.990-0.99994) | pn150k (7 cells, x(H+) 0.983-0.9994) |
| --- | --- | --- |
| H2 ratio, M/C | 2.5-16.3 | 7.6-21.9 |
| destruction per H2, C/M | 12-49 | 20-62 |
| e- + H2* -> H + H-, share of Cloudy's | 95-99% | 95-98% |
| formation, M/C | 0.20-0.34 | 0.37-0.42 |
| formation ratio x destruction ratio, against the measured | within 3% | within 4% |

These are D-495's numbers to within a few per cent. MOCASSIN destroys its
ionized-gas H2 by its own photoionization (H2 + CRP slot, 46-79%) and by
photodissociation (15-50%). It forms it on grains (62-100%), with H + H2+
making the rest.

**Two transition-zone cells of pn150k:**
- **x(H+) 0.034, 7,500 K.** MOCASSIN has 1.5x Cloudy's H2. Cloudy makes
  93% of its H2 by H + H- -> H2* + e- and destroys 95% of it by e- + H2*.
  MOCASSIN makes 81% of its own by H + H2+ -> H2 + H+, into ground H2, and
  destroys it by collisions with H (52%) and photodissociation (43%).
- **x(H+) 0.015, 4,800 K.** MOCASSIN has 0.12x Cloudy's H2, and both codes
  destroy it by photodissociation.

**What it means:**
- **D-495's attribution stands on the D-497 runs.** Cloudy's lumped
  dissociative attachment is the whole ionized-gas gap. MOCASSIN's network
  has no H-, no H2* and no attachment (L-43).
- **What the right physics can close.** D-495's offline estimate, the
  attachment level by level on MOCASSIN's own populations, lowers the
  ionized-gas H2 by x1.2-1.9 (hii) and x2.6-7 (pn). That leaves MOCASSIN at
  2-9x Cloudy's. The rest is Cloudy's lumped approximation, whose attachment
  is 6-58x the level-resolved rate. That rest is a divergence to report, not
  a gap to close.
- **H- must come in with the attachment.** In the transition zone, H- sets
  two things:
  - Cloudy's main formation route, H + H-;
  - how much of the attachment is a net sink, since an H- that meets H goes
    back to H2.

  In fully ionized gas H- is neutralized by H+ before it meets an H atom,
  and the attachment is a net sink there. H-021 steps 1-3 therefore go
  together:
  1. formation into levels: H- + H at Launay's state-specific rates, and
     H2+ + H;
  2. H- in local balance on MOCASSIN's own field;
  3. destruction out of the levels: attachment by detailed balance from
     Launay's rates, and H+ + H2(v,J).

  H-021 step 4 (stage A, measured on the finished model) comes first.
- **No compared line depends on the fully ionized gas's H2.** It is below
  1e-11 of nH there. The transition zone carries 2.9% of 2.12 um (D-465) and
  sets the zone's H3+, OH and HCO+.

**Next.** Plan H-021 steps 1-4 at xhigh, in plan mode. The decisions go to
the user while planning.

### Plan and predictions (2026-11-28)

The user chose (2026-11-28):
- stage A first;
- current literature for the H- rates;
- reruns of hii-41e and pn-61e with the new binary;
- Doughty et al. 1966 for the photodetachment for now, in its own file, after
  McLaughlin et al. 2017 proved unobtainable here (paywalled J. Phys. B, no
  arXiv copy, and the group's data server refuses connections);
- Launay's split over the levels, scaled to Kreckel's measured total.

The plan is ~/.claude/plans/iridescent-stirring-pie.md (H-057). The code goes
on h2-model, by the code-executor.

**Data checked in planning:**
- **Kreckel et al. 2010's total** (their Table S1 fit) gives 1.7528e-9,
  1.4868e-9 and 1.2877e-9 cm3 s-1 at 3000, 5000 and 7000 K. Barklem & Amarsi
  2024 (A&A 689, A100) tabulate it as 1.75e-9, 1.49e-9 and 1.29e-9. UMIST
  RATE22's Bruhns et al. fit gives 3.79e-9 at 300 K, against 3.81e-9.
  Launay's sum is 1.743e-9 at 300 K and 7.996e-10 at 1e4 K, so the scaling is
  x2.19 and x1.30.
- **Stenrup, Larson & Elander 2009 (PRA 79, 012713), eq. 48**, gives
  1.734e-7 at 300 K (the paper: 1.73e-7) and 4.51e-8 at 1e4 K. Croft et al.
  1999 give 3.6e-8 and Cloudy's Lepp fit 3.57e-8 at 1e4 K.
- **Radiative attachment** from Doughty's cross-section by detailed balance is
  within 3-13% of Glover & Abel 2008's Wishart-based k1 below 1e4 K, and
  13-24% below it at 1.5-2.5e4 K.
- **Electron detachment.** Barklem & Amarsi 2024's fit to the storage-ring
  data (Andersen et al. 1995, Vejby-Christensen et al. 1996) is 6.1e-10 at
  1e4 K. The Janev et al. 1987 fit that Glover & Abel and Cloudy use is
  1.05e-8 there, 17-19x higher at 1-2e4 K. In Cloudy's pn150k ionized gas
  that channel is 24-49% of H- destruction.
- **The photodetachment above 9.9 eV,** where McLaughlin's resonances lie,
  carries 13% of the rate for a 40 kK blackbody and 44% for a 150 kK one. In
  ionized gas with nothing above 13.6 eV, it is 8% and 20%. John 1988's fit to
  Wishart rises unphysically above 9.9 eV, so it was not used. Doughty's table
  runs to 24.8 eV.

**Cloudy's H- at the budget057 cells** (D-491 runs):
- **hiipdr ionized gas:**
  - photodetachment 3.6-12e-6 s-1, 42-71% of H- destruction;
  - mutual neutralization with H+ 22-43%;
  - electron detachment 5-12%;
  - He+ 3-5%.
- **pn150k ionized gas:**
  - H+ 43-56%;
  - electron detachment 24-49%;
  - photodetachment 8-17%, at 6.4-11e-6 s-1.
- **pn150k transition zone:** photodetachment 55-60%, associative detachment
  15-23%, H+ 17-20%.
- **Formation:** radiative attachment is 96-100% of H- formation everywhere,
  and attachment from H2 at most 4%.

**Design:**
- **Where it runs.** hminus_mod's hmCell is called from solveCell in the calls
  with nSweepMax > 1 only, after the cell's own solution, and fills
  grid(1)%h2Hm. writeH2Lines writes it to output/h2Hminus.out, 29 values per
  cell.
- **Photodetachment** is computed on the cell's own field, with the same sum
  over the bins as D-358's H2 photoionization.
- **Formation of H-:** radiative attachment (Milne, tabulated at start-up)
  and dissociative attachment.
- **Destruction of H-:**
  - photodetachment;
  - associative detachment (Kreckel);
  - detachment by H (Janev et al. 1987, Glover & Abel k15);
  - H+ (Stenrup);
  - H+ -> H2+ (Poulaert et al. 1978, k16);
  - electron detachment (Barklem & Amarsi);
  - He+ (Peart & Hayton 1994, k28);
  - C+, O+, Mg+ (UMIST, Harada & Herbst 2008).
- **e- + H2(v,J) by detailed balance**, level by level, with the factor
  4/g_vJ (m_H m_H-/(m_H2 m_e))^1.5 exp(-(D0 - E_A - E_vJ)/kT).
  - 120 of the 302 levels lie above the H + H- energy, and Launay's rates into
    them have no threshold even at 10 K. The exact reverse therefore diverges
    in cold gas.
  - Those levels take the value at the threshold. The exact reverse is
    written beside it, its factor bounded at e^50 (exact above 175 K).
  - Offline on hii-41e and pn-61e, capped over exact is 0.84-0.89 (hiipdr
    ionized gas), 0.91-0.93 (pn150k) and 0.66-0.83 (pn150k transition zone).
- **The trial population solve.** The attachment is a sink out of each level.
  The formation is shared by rate among grains (the cell's phi), H- + H
  (Launay's spread) and H2+ + H (v = 4 as Cloudy, J = 0 and 1 in the ratio
  1:3). The trial is not kept.
- **Order of the runs.** A seeded 21^3 smoke pair (the R497 binary, of the
  same source, against the new one) gates the reruns hii-41h (14 ranks) and
  pn-61h (5 ranks). The reruns use hii-41e's and pn-61e's inputs, with only
  pdrDataDir changed.

**Predictions:**
1. **Identity.** Every output file of smoke-B, hii-41h and pn-61h is
   byte-identical to smoke-A's, hii-41e's and pn-61e's, but the new
   h2Hminus.out. summary.out differs in its clock lines only.
2. **Start-up** (to 1e-5):
   - Launay data for 296 of 302 levels;
   - sigma(1.46 eV) = 3.924621e-17 cm2;
   - radiative attachment 1.120777e-16, 8.316437e-16 and 3.062204e-15 at
     1e2, 1e3 and 1e4 K;
   - Kreckel 3.814362e-9 and 1.036723e-9;
   - Launay's sum 1.742829e-9 and 7.995786e-10;
   - Stenrup 1.734321e-7 and 4.513517e-8.
3. **Attachment per H2 at the sampled cells, within 5e-3.** These are fixed in
   advance, since the populations, T and n_e are byte-identical. Columns 21
   (capped) and 23 (exact):

       hiipdr x(H+)   0.99994   0.99981   0.99915   0.99043
         capped       3.995e-7  2.389e-7  9.434e-8  4.170e-8
         exact        4.749e-7  2.802e-7  1.091e-7  4.672e-8
       pn150k x(H+)   0.99942   0.99863   0.98333   0.03362   0.01483
         capped       2.631e-6  1.749e-6  6.966e-7  3.728e-9  9.809e-10
         exact        2.821e-6  1.896e-6  7.628e-7  4.485e-9  1.490e-9

   The exact values are 1.25-1.40x D-495's level-resolved ones (Kreckel's
   scaling).
4. **H- in the fully ionized gas, against Cloudy at matched cells:**
   - the photodetachment rate is 0.7-1.4x Cloudy's;
   - hiipdr shares: photodetachment 40-75%, H+ 25-55%, e- at most 1%, He+
     1-6%;
   - pn150k shares: H+ 55-85%, photodetachment 10-35%, e- 1-6%, He+ at most
     6%;
   - n(H-) is 0.8-1.4x Cloudy's (hiipdr) and 1.3-2.5x (pn150k);
   - the share of H- going to H2 is below 1e-3 at x(H+) > 0.999, and below
     0.05 at 0.98-0.999.
5. **The trial and formation:**
   - trial over current attachment: 0.4-1.0 in the ionized gas;
   - H2 formed by H- + H over the present formation:
     - hiipdr: 0.001-0.05 at x(H+) > 0.999, 0.2-3 at 0.990;
     - pn150k: 0.05-2 at x(H+) 0.98-0.9995, 2-20 at 0.034.
6. **Projected stage-B H2** (offline, n(H2)' = (F + fRA f_AD) / (D + daG (1 -
   f_AD))):
   - hiipdr's fully ionized gas from 2.5-16x to 1.8-9x Cloudy's;
   - pn150k's from 7.6-22x to 2-4x;
   - the pn150k transition-zone cell (now 1.5x) moves by 0.5-5x, direction
     not predicted.
7. **Cost:**
   - the final level-model call +30-90% (hiipdr 493 s, pn150k 3408 s now);
   - the run time +1-6%;
   - memory under 0.1 GB more per rank.

### Part 1: the code (2026-11-28)

The code-executor implemented Part 1 on h2-model, and it is committed as
6cd7545. It stopped twice on blockers in the plan. Each went back to planning
and was resolved by a plan revision, approved before the executor resumed:
- **B1, at step 1.8(a).** docs/user-guide/outputs.md is generated by mocdocs
  from docs/reference/outputs.yaml, and git-ignored. mocdocs also reports
  every output file the compiled code opens that has no yaml entry, so the new
  open of output/h2Hminus.out would have failed the -W docs build.
  - Resolution (Revision 1): an h2Hminus.out entry in outputs.yaml, which
    gives the out-h2Hminus_out label.
  - Found with it: a trailing empty line at the end of h2-model.md, removed.
- **B2, at step 1.9.** The plan described units_snapshot.json wrongly. It
  counts every compiled file under all three profiles: h2_mod is 45/45/45 and
  recomb_mod 3/3/3.
  - Resolution (Revision 2): the update's diff is the right one. It adds four
    lines: hminus_mod in `compiled`, and 16 units under 1d, 3d and plain.

**The checks:**
- hminus_mod.f90 (450 lines) and hminus_photodetach.dat are byte-identical to
  the plan's text.
- hminus_deposit.dat is Cloudy's file (md5 0356488a).
- The eight pdr_mod blocks are at their anchors: 43 lines added, none
  removed.
- Line counts: common_mod +3, h2Lines_mod +30, Makefile +3.
- The goldens moved as planned: h2LevelModel to 6104, the 1D stub to
  6108-6117, h2PopResume to 6051-6102.
- The four flavours, h2Test, h2Slab and qhTest built with rc 0 and 0 errors.
- None of the 20 compiler warnings is in the new code. All are the existing
  MPI type and rank mismatches in pdr_mod and iteration_mod.
- Binaries: mocassin.3d.H057 md5 c2ba429f, mocassin.plain.H057 77ad19d9.
- Docs: pytest 109 passed; sphinx rc 0, with (out-h2Hminus_out)= once in the
  generated page; fortref check shows only fortref.unpushed.

Reviewed by the main session: the module, the data, the blocks and their
positions, the yaml entry, common_mod, h2Lines_mod and the Makefile.

### Part 2: the gate (2026-11-28)

The queue (runs/h057/queue.sh, systemd unit h057-queue) started at 22:56.
- **The smoke pair.** Both runs are hii-41e's input at 21^3, with 2e7
  packets, 5 iterations and np 14. smoke-A ran R497 (ecd81b8) and smoke-B
  H057.
  - Every output file of smoke-B is byte-identical to smoke-A's, but the new
    h2Hminus.out, summary.out included.
  - The gate passed at 23:06, and hii-41h started.
- **Start-up** (prediction 2): every one of hmRead's check values equals the
  planning value to all printed digits.
  - Launay data for 296 of 302 levels;
  - sigma(1.46 eV) = 3.924621e-17;
  - radiative attachment 1.120777e-16, 8.316437e-16, 3.062204e-15;
  - Kreckel 3.814362e-9, 1.036723e-9; Launay's sum 1.742829e-9, 7.995786e-10;
  - Stenrup 1.734321e-7, 4.513517e-8.
- **The replica** (runs/h057/ana/hm057.py), on smoke-B's 4,661 cells:
  - columns 7, 8, 10-14 and 17-23 agree with the file within 1e-4 (the
    file's five digits) in every cell above 30 K;
  - the cells below 27 K cannot be checked. h2Pop.bin stores the populations
    in real32, and up to 298 of the 302 underflow to zero there, while the
    code holds them in double. Their attachment is ~1e-200 s-1.
  - Found on the way: the file's es12.4 fields write a three-digit exponent
    without the E (6.7314-216), as Fortran does. A reader has to allow for
    it, and hm057.py does.
- **Cost:**
  - smoke-B ran 1.4x slower throughout, including the iterations without the
    diagnostic (iteration 2: 49 s against 35 s), which is the machine's known
    variance;
  - the final level-model call took 128.6 s against 83.3 s (x1.54), so about
    +10% once the variance is taken out.

  The best-run pair will give a cleaner number.

### Part 3, hiipdr: hii-41h (2026-11-29)

hii-41h ran from 23:06 to 04:30 (rc 0, 5:23:28 per processor, against
hii-41e's 5:15:30). pn-61h started at 04:30, on 5 ranks, about 23 h.
Analysis: runs/h057/ana/hm057.py, hm057_hii-41h.json.

**Identity (prediction 1, met).** All 31 of hii-41e's output files are
byte-identical in hii-41h. summary.out differs only in its 15 "finished at"
clock lines. h2Hminus.out is the only new file.

**Start-up (prediction 2, met).** The hmRead lines are those of the smoke
run, equal to the planning values.

**The replica.** It agrees within 1.1e-4 in every column above 1000 K, over
35,377 cells. The cold cells cannot be checked: their real32 populations
underflow.

**The attachment per H2 at the sampled cells (prediction 3, met to 1e-4).**

    x(H+)              0.99994   0.99981   0.99915   0.99043
    capped (col 21)    3.995e-7  2.389e-7  9.435e-8  4.170e-8
    exact (col 23)     4.749e-7  2.802e-7  1.091e-7  4.672e-8
    trial (col 27)     3.793e-7  2.227e-7  8.871e-8  4.176e-8

**Against Cloudy at the seven matched cells** (x(H+) 0.99994 to 0.99043):

| Quantity | Measured | Prediction | Result |
| --- | --- | --- | --- |
| Photodetachment rate, M/C | 1.31, 1.43, 1.48, 1.45, 1.36, 1.27, 0.94 | 0.7-1.4 | 3 of 7 above, by up to 6% |
| Photodetachment share | 40-75% | 40-75% | met |
| H+ share | 22-53% | 25-55% | the two innermost cells below, at 22% and 26% |
| e- detachment share | at most 1% | at most 1% | met |
| He+ share | 3-6% | 1-6% | met |
| n(H-), M/C | 0.75-1.01 | 0.8-1.4 | 3 of 7 below, by up to 7% |
| Share of H- that makes H2 | 3e-7 to 1e-5 (1.2e-4 at 0.990) | below 1e-3 | met |
| Trial over current attachment | 0.93-1.00 | 0.4-1.0 | met |
| H- + H formation over present formation | 0.008-0.13 above 0.999; 1.16 at 0.990 | 0.001-0.05 above 0.999; 0.2-3 at 0.990 | 2 cells above; the 0.990 cell met |

Notes on these:
- **Photodetachment.** MOCASSIN's rate is 1.27-1.48 times Cloudy's inside
  r = 3.1 pc, falling to 0.94 at x(H+) 0.990. This is the field at 0.75-25
  eV, and it is not attributed. Cloudy's shares at the same cells are
  photodetachment 42-71%, H+ 22-42%, e- 5-12% and He+ 3-5%.
- **n(H-).** It is lower than Cloudy's by as much as the photodetachment is
  higher. The e- detachment, 17x below Cloudy's Janev rate, removes only
  5-12% of Cloudy's loss.
- **The trial.** The populations hardly feel the sink: the attachment is
  0.1-1 times the other destruction, and it is spread over many levels.

**The projected stage-B H2** (n' = (F + fRA f_AD) / (D + daG (1 - f_AD))),
MOCASSIN over Cloudy:

    x(H+)          0.99994  0.99991  0.99981  0.99973  0.99945  0.99915  0.99043
    now            2.51     2.48     3.22     3.55     4.45     5.44     16.3
    projected      2.07     1.97     2.36     2.54     3.11     3.81     17.4
    with trial     2.09     1.99     2.41     2.59     3.19     3.90     17.4

- **In the fully ionized gas**, H2 falls by x0.70-0.82, and the ratio is
  2.0-3.9 (prediction 6: from 2.5-16 to 1.8-9, met for these cells).
- **At x(H+) 0.990** it rises by 7%. The H- route there forms 1.16 times
  MOCASSIN's present H2 formation, and the attachment removes less than
  that adds. Prediction 6 expected a fall, so it fails for this cell.
- **What this shows.** The level-resolved attachment is too weak to close
  hiipdr's gap. Cloudy's lumped attachment is 51x the capped rate here
  (2.05e-5, 95% of its 2.16e-5 total, against 4.0e-7 at 0.99994).

**Cost (prediction 7):**
- the final level-model call took 570.3 s against 493.4 s, +16%, below the
  predicted +30-90%;
- the iteration calls without the diagnostic took 276.2 s against 254.6 s
  (+8%, the machine's variance);
- the run took +2.5%, within the predicted 1-6%.

### Part 3, pn150k: pn-61h, and what stage A shows (2026-11-30)

pn-61h ran from 04:30 on 29 November to 02:54 on 30 November (rc 0,
22:24:32 per processor on 5 ranks, against pn-61e's 22:13:42). The queue is
finished. Analysis: runs/h057/ana/hm057.py, hm057_pn-61h.json.

**Identity (prediction 1, met).** All 31 of pn-61e's output files are
byte-identical in pn-61h. summary.out differs only in its 18 clock lines.

**The replica.** It agrees within 1.0e-4 in every column and every one of
the 117,289 cells. No pn150k cell is cold enough for the populations to
underflow.

**The attachment per H2 at the sampled cells (prediction 3, met).** The
three ionized-gas cells match to 1e-4, and the two transition-zone cells
within 0.2%:

    x(H+)              0.99942   0.99863   0.98333   0.03362   0.01483
    capped (col 21)    2.631e-6  1.749e-6  6.966e-7  3.725e-9  9.790e-10
    exact (col 23)     2.821e-6  1.896e-6  7.628e-7  4.481e-9  1.487e-9
    trial (col 27)     9.52e-7   6.66e-7   4.91e-7   5.54e-9   1.52e-9

**Against Cloudy at the nine matched cells.** Seven are in the ionized gas
(x(H+) 0.99942 to 0.98333) and two in the transition zone (0.034, 0.015).

| Quantity | Measured | Prediction | Result |
| --- | --- | --- | --- |
| Photodetachment rate, M/C | 2.37, 2.33, 2.24, 2.03, 1.55, 1.39, 1.26 (ionized); 1.42, 1.33 (zone) | 0.7-1.4 | missed |
| H+ share | 70-73% | 55-85% | met |
| Photodetachment share | 22-24% | 10-35% | met |
| e- detachment share | 2-4% | 1-6% | met |
| He+ share | 0-7% | at most 6% | one cell at 7% |
| n(H-), M/C | 0.98-1.24 (ionized); 0.75, 2.21 (zone) | 1.3-2.5 | missed |
| Share of H- that makes H2 | 1e-5 to 2.7e-4 | below 1e-3 / below 0.05 | met |
| Trial over current attachment | 0.36-0.70 (ionized); 1.49-1.55 (zone) | 0.4-1.0 | 4 cells just below 0.4 |
| H- + H formation over present formation | 0.47-2.52 (ionized); 3.3-3.4 (zone) | 0.05-2; 2-20 | the 0.983 cell just above 2 |

Notes on these:
- **Photodetachment.** It is 1.3-2.4 times Cloudy's, highest at the inner
  edge and falling outward. H2 photoionization, above 15.4 eV, agrees within
  5% (D-495), so the excess is in the field at 0.75-13.6 eV. Not attributed.
- **Cloudy's shares** at the same cells are H+ 43-56%, e- 24-49% and
  photodetachment 8-17%. The electron detachment Cloudy takes from Janev is
  replaced here by photodetachment.
- **n(H-).** Prediction 4's 1.3-2.5x assumed Cloudy's field. The extra
  photodetachment makes up for the missing electron detachment, so n(H-) is
  within 25% of Cloudy's.
- **The trial.** In pn150k's ionized gas, the attachment drains the levels
  it acts on: the trial rate is 0.36-0.70 of the rate on the present
  populations. In the transition zone, the formation by H- + H into Launay's
  (high) levels raises it 1.5x.
- **The H- route** forms 0.47-2.5 times MOCASSIN's present H2 formation in
  the ionized gas, and 3.3-3.4 times in the transition zone. That makes the
  formation fRA f_AD part of the projection matter.

**The projected stage-B H2, MOCASSIN over Cloudy:**

    x(H+)          0.99942  0.99931  0.99909  0.99863  0.99655  0.99115  0.98333  0.03362  0.01483
    now            7.60     8.38     8.72     8.68     10.1     14.7     21.9     1.49     0.12
    projected      3.73     3.97     3.91     3.62     3.90     5.91     9.39     5.59     0.48
    with trial     6.48     7.04     7.10     6.73     7.02     9.17     12.7     5.26     0.45

- **Prediction 6 is missed for pn150k.** It had 2-4x in the ionized gas;
  the projection is 3.6-9.4x, and 6.5-12.7x with the trial populations. The
  prediction left out two things: the H- route's own formation, and the
  populations' feedback.
- **The transition-zone cell rises 3.8x,** from 1.5x to 5.6x Cloudy's
  (prediction: 0.5-5x, direction not predicted, met). The cell at x(H+)
  0.015 rises 4x, from 0.12x to 0.48x.

**Cost (prediction 7).** The machine ran steadily: the iteration calls took
1747.4 s against 1741.4 s.
- The final level-model call took 3586.5 s against 3408.3 s, +5.2%, below
  the predicted +30-90%.
- The run took +0.8%, below the predicted 1-6%.

The diagnostic is cheaper than planned.

**What stage A shows:**
1. **The machinery is right.**
   - Every old output is unchanged on both best runs.
   - The start-up values and the attachment columns are what the plan
     computed offline.
   - The columns agree with an independent replica in every checkable cell.
2. **H- itself comes out close to Cloudy's.** n(H-) is within 25% of
   Cloudy's in both fixtures' ionized gas, and the channels agree, but for
   electron detachment (17-19x lower here, by the newer data) and
   photodetachment.
3. **The photodetachment rate differs, not attributed.** It is 0.94-1.48x
   (hiipdr) and 1.26-2.37x (pn150k) Cloudy's. The fields above 15.4 eV agree
   (D-495), so this concerns the field at 0.75-13.6 eV.
4. **The level-resolved attachment cannot reproduce Cloudy's ionized-gas
   H2.** The projected ionized-gas H2 falls by x0.7-0.8 (hiipdr) and x0.3-0.9
   (pn150k), and stays 2-4x and 4-13x above Cloudy's:
   - the level-resolved rate is a fiftieth of Cloudy's lumped one (D-495:
     6-58x);
   - the populations feel the sink (pn150k);
   - the same chemistry adds formation by H- + H.

   The rest is Cloudy's approximation, to be reported, not reproduced.
5. **In the transition zone, the same chemistry adds more H2 than it
   removes.** pn150k's x(H+) 0.034 cell goes from 1.5x to 5.6x Cloudy's, and
   hiipdr's x(H+) 0.990 cell rises 7%. Cloudy forms its zone H2 by H- + H
   into H2* and loses it by the lumped attachment.
   - A stage B carrying only the measured channels would therefore make
     L-43 worse there.
   - What is not in stage A, and could change this:
     - H+ + H2(v >= 4) -> H2+ + H, which is exothermic from those levels;
     - the levels into which H2+ + H forms (v = 4 here, after Cloudy);
     - collisional dissociation from high levels.
6. **Nothing observable is moved.** Stage A is a diagnostic. A stage B would
   move the zone's H2, and with it its H3+, OH and HCO+. The H2 lines take
   2.9% of 2.12 um from the zone (D-465).

**Open, for the user's decision:**
- stage B as measured;
- stage B with the missing level-resolved channels added first (H-021 step
  3: H+ + H2(v,J), the H2+ + H distribution);
- no stage B, keeping the diagnostic and reporting the divergence;
- separately, attributing the photodetachment field difference, and
  swapping in McLaughlin et al. 2017's cross-section when it can be
  obtained.

## H-058 - McLaughlin et al. 2017's H- photodetachment cross-section (2026-11-30)

### Context
H-057 used the photodetachment cross-section of Doughty, Fraser & McEachran
1966 (Cloudy's hmiopc table) because McLaughlin et al. 2017 (J. Phys. B 50,
114001) could not be obtained. The user sent the paper and pointed at the
authors' database site in the Web Archive (snapshot of 2016-05-15).

### The data
- **The archived site predates the paper.** Its 2016 index links only to the
  elastic, excitation, charge-transfer and molecular-opacity databases, and
  the Wayback index of physast.uga.edu holds no H- file.
- **The journal's supplementary data is reachable from this machine**
  (iopscience.iop.org/article/10.1088/1361-6455/aa6c1f/data). It gives both
  tables named in the paper:
  - `h-pdcross_final` (JPBaa6c1fSuppdata1.dat, 1903021 bytes, md5
    3777ec3c2ed8d6368d7e3a29e5edf586): the recommended single-electron
    cross-section, photon energy [eV] and sigma [Mb], 35909 points from
    0.7543 eV to 1e5 eV;
  - `h-rarate_final` (JPBaa6c1fSuppdata2.dat, md5
    47a3bcb6a69baf6aa7b16fc9346772ba): the radiative attachment rate
    coefficient, 20 K to 1e8 K.

  Both, with the paper (md5 442d4430), are kept in runs/h058/src (not
  tracked).
- **One defect.** After 1090 eV the table repeats its 1000 eV point
  (9.3019030206720878e-6 Mb), the join of two segments. Every other step
  increases. Dropping that line leaves 35908 increasing points.
- **The table starts at the authors' threshold.** Its first point,
  4.334e-4 Mb at 0.7543 eV, is their Wigner law 460.8 (E - E0)^1.5 Mb with
  E0 = 0.754204 eV (Drake). Our electron affinity, 6082.99 cm-1, is
  0.754195 eV.

### Checks (runs/h058/ana)
- **Against Doughty** (mcl_check.py), McLaughlin over Doughty:
  - 1.015, 1.005, 0.997 and 1.007 at 0.8, 1.0, 1.2 and 1.46 eV (39.51 Mb
    against 39.25 Mb at 1.46 eV);
  - 1.03-1.05 at 2-8 eV, 1.105 at 10 eV;
  - 1.82, 1.69 and 1.52 at 12, 13.6 and 15 eV. This is the n = 2 region: the
    Feshbach resonance peaks at 198.7 Mb at 10.93 eV, with the shape
    resonance and the n = 3-7 series above it. Doughty has none;
  - 1.01 at 20 eV and 0.73 at 24 eV;
  - above 24.8 eV (Doughty's last point), McLaughlin's continues (1.30 Mb
    there, 0.018 Mb at 100 eV), and Doughty's is zero.
- **Detailed balance against the authors' own attachment rates.** The Milne
  relation of hminus_mod, integrated by trapezoids on the table's own
  nodes, with our electron affinity, over h-rarate_final:
  0.978 (20 K), 0.983 (100 K), 0.986 (1e3 K), 0.996 (1e4 K), 1.016 (5e4 K)
  and 1.026 (1e5 K). The electron affinity accounts for 0.5% at 20 K; the
  rest is not attributed and is below every other uncertainty here.
  Doughty's Milne rate is 2.0x the authors' at 20 K (its spline is not the
  Wigner law at threshold), 1.08x at 100 K and 0.97x at 1e4 K.
- **The effect on the photodetachment rate** (mcl_rate.py). This uses
  MOCASSIN's own bins (hii-41h's and pn-61h's nuArray) and a blackbody
  field, so it is an estimate; the cells' fields are not written out below
  13.6 eV. McLaughlin over Doughty:
  - 40 kK: 1.106 cut at 13.6 eV, 1.120 uncut;
  - 150 kK: 1.218 cut, 1.321 uncut.

  The table must be averaged over each bin. A bin is 2.4% wide, about
  0.26 eV at 11 eV, and the resonances are meV wide. Point values at the bin
  centres would hit or miss them: pn150k's bin 350 has 6.4 Mb at its centre
  and 13.9 Mb averaged. With point values the estimate is 1.097-1.111
  (40 kK) and 1.178-1.293 (150 kK).
- **The swap does not explain H-057's difference from Cloudy.** Cloudy uses
  Doughty's table, so H-057's photodetachment ratios to Cloudy (0.94-1.48x
  hiipdr, 1.26-2.37x pn150k) are field differences. After the swap, those
  ratios carry the cross-section's +10-30% as well.

### Plan and predictions (2026-11-30)
Plan approved (the plan file: ~/.claude/plans/iridescent-stirring-pie.md).

**The code (hminus_mod only; pdr_mod's calls do not change):**
- **hmRead reads a table of any length:** photon energy [eV] and sigma
  [Mb], counted, then read. It stops if:
  - the table has fewer than two points;
  - an energy does not increase;
  - the first point is at or below the electron affinity;
  - a sigma is negative.
- **sigma is linear between the points and zero outside them.** cPd holds
  its running integral, so pdInt integrates it exactly between any two
  energies.
- **hmPhotoRate takes sigma averaged over each bin.** A bin's edges are the
  midpoints to its neighbours, and the end bins mirror theirs, which gives
  widFlx's widths. The sum is otherwise D-358's: J per bin times sigma over
  h nu.
- **The Milne integral** is taken by trapezoids on the table's own points,
  in photon energy. A point 600 kT above the threshold ends the sum.
- splineNat is removed; pdInt and pdLocate are added (16 -> 17 units).
- **The electron affinity in MOCASSIN's Rydberg.** eaRyd was eaWN/R_inf,
  but MOCASSIN's energies are in hcRyd = 2.1799153e-11 erg, which is
  109739.48 cm-1. That placed the threshold at 0.754209 eV instead of
  0.754195 eV. H-057 had the same mix. The new definition is
  eaWN*hP*cL/hcRyd, and it moves the attachment by 0.17% at 100 K and
  0.002% at 1e4 K.

**The data.** tools/h058_hminus_mclaughlin.py writes
dataPDR/h2/hminus_photodetach.dat from JPBaa6c1fSuppdata1.dat. The output
is our header, the published header, then the published lines without the
repeated 1000 eV point: 35921 lines, 1903810 bytes, md5
415004db9b180dd88806f9b777e3fe51. Its --check replicates hmRead. Both the
md5 and the --check values were obtained in planning by running the tool's
text from the plan.

**Redistribution** follows the precedent of González-Lezana 2026 and
Visser 2009: published tables, with attribution. A new THIRD_PARTY_NOTICES
row and dataPDR/h2/README.md give the source and the command.

**The measurement.** Seeded 21^3 smoke pairs, all at np 14:
- smoke-C (hii-41e's input, the new binary) against H-057's smoke-B;
- pn-smoke-B and pn-smoke-C (pn-61e's input at 21^3, 2e7 packets,
  5 iterations), with the old and the new binary.

No full reruns: hii-41 and pn-61 take 5.4 h and 22.4 h, and rerun with the
next change that needs them.

**Predictions:**
1. **Build.** The four flavours and h2Test, h2Slab and qhTest give rc 0.
   There is no warning in hminus_mod, and the snapshot goes from 16 to 17 in
   three lines.
2. **Start-up:**
   - McLaughlin, 35908 points, 0.7543 eV to 1e5 eV;
   - sigma(1.46 eV) = 3.950562e-17 (Doughty: 3.924621e-17);
   - radiative attachment 1.018330e-16, 8.403714e-16 and 3.135620e-15 at
     1e2, 1e3 and 1e4 K (Doughty: 1.120777e-16, 8.316437e-16,
     3.062204e-15);
   - the Launay, Kreckel and Stenrup values as in H-057.
3. **Identity.** Every old output is byte-identical in both pairs, and
   summary.out differs only in its clock lines.
   - In h2Hminus.out, columns 1-5, 8, 10-16, 18, 21, 23, 25 and 26 are
     identical.
   - Columns 6, 7, 9, 17, 19, 20, 22, 24 and 27-29 change.
   - Column 7 equals the replica's alpha(T) within 1e-6 relative.
4. **Photodetachment, new over old:**
   - smoke-C: 1.08-1.14 at x(H+) > 0.9 and 1.00-1.11 at x(H+) < 0.1;
   - pn-smoke: 1.15-1.35 and 1.00-1.22.
5. **Radiative attachment, new over old:** 1.013-1.035 at 5-15 kK (1.024
   at 1e4 K), 0.909 at 100 K and 1.010 at 1e3 K. These come from replicas
   of both algorithms; the old replica reproduces H-057's start-up values
   to all printed digits.
6. **n(H-), new over old,** in the ionized gas: 0.92-0.99 (smoke-C) and
   0.88-0.99 (pn-smoke).
7. **Cost.** hmRead adds under 1 s, and the final level-model call stays
   within 5% of the old binary's.

### Part 1: the code (2026-11-30)
The code-executor applied the plan as written in 653a103, with no blocker:
- **Data:** dataPDR/h2/hminus_photodetach.dat has md5 415004db, 35921
  lines and 1903810 bytes.
- **The tool's `--check`** gives the planned three lines (35908 points;
  3.950562e-17; 1.018330e-16, 8.403714e-16, 3.135620e-15).
- **source/hminus_mod.f90** has 486 lines. No splineNat, y2Pd, xmax or
  13.605693 remains, and "Doughty" appears only on the history line 17.
- **Build** (runs/h058/build.log): the four flavours and h2Test, h2Slab and
  qhTest give rc 0. mocassin.3d.H058 is c5a0a8dd and mocassin.plain.H058 is
  9cb8081a. Of warn.log's 20 warnings (the MPI argument mismatches of
  iteration_mod and pdr_mod, as before), none is in hminus_mod.
- **Docs:** the snapshot changes 16 to 17 in its three profiles only, pytest
  gives 109 passed, sphinx rc 0, and fortref check reports only
  fortref.unpushed.

**Review (main session).**
- The source diff matches E1-E9 and E2b line for line.
- The tool is byte-identical to the plan's text.
- The README, notices, h2-model.md and data.md edits are as planned.
- The executor noted that E2's comment sits two columns right of its
  neighbours. That is cosmetic, as planned, and left alone.

**A correction to the plan's Part 3 tolerance.** h2Hminus.out prints five
significant digits (es12.4), so "column 7 within 1e-6 of the replica"
cannot be checked from the file. The check is to the print, about 5e-5
relative, and the same holds for columns 9 and 17.

### Part 2: the smoke queue, blocker B1 (2026-11-30)
The queue (runs/h058/queue.sh, unit h058-queue) started at 08:17:28.
- **smoke-C ended rc 0 at 08:22,** and the hii gate passed: every old output
  is byte-identical to H-057's smoke-B.
- **B1: pn-smoke-B ended rc 1 at 08:24.** Every rank stopped in hmRead with
  "hminus_photodetach.dat holds 34 points, expected 33".
  - The old binary (mocassin.3d.H057) reads only Doughty's 33 points. Its
    pdrDataDir is the worktree's dataPDR, which since 653a103 holds
    McLaughlin's table.
  - The plan had given the old binary the new data. H-057's smoke-B, the hii
    reference, ran on 28 Nov before the swap, so it was not affected.
  - pn-smoke-C (new binary) runs on, and its outputs stand. The first queue's
    pn gate fails against the incomplete pn-smoke-B, as expected.
- **Resolution (plan Revision 1, approved).** pn-smoke-B reruns on
  runs/h058/dataPDR-H057: a copy of the worktree's dataPDR with
  hminus_photodetach.dat taken from 5c9da64 (md5 69f74962).
  - `diff -rq` shows only that file.
  - Only its input.in's pdrDataDir line changes. No output file records the
    path (on H-057's smoke-B, only run.log does), so the gate is unaffected.
  - The failed attempt is kept as run-B1.log and output-B1.
  - It runs as queue2.sh under unit h058-queue2.

**queue2** (unit h058-queue2) reran pn-smoke-B from 08:32:00 to 08:38:53,
rc 0. It printed H-057's start-up values (3.924621e-17; 1.120777e-16,
8.316437e-16, 3.062204e-15), and the pn gate passed at 08:38:53.

### Part 3: the measurement (2026-11-30)
runs/h058/ana/hm058.py, old binary against new, gives hm058_hii.json and
hm058_pn.json.

**Identity.** Both pairs are byte-identical in every output but
h2Hminus.out, and summary.out differs only in its clock lines.
- **hiipdr:** smoke-C against H-057's smoke-B.
- **pn150k:** pn-smoke-C against pn-smoke-B.

**h2Hminus.out.** Each pair has 4661 cells and identical headers.
- Columns 1-5, 8, 10-16, 18, 21, 23, 25 and 26 are identical in every
  cell.
- Columns 6, 7, 9, 17, 19, 20 and 24 differ in every cell.
- Columns 22 and 27-29 differ where the change reaches the fifth printed
  digit: 3738, 1152, 490 and 66 cells (hii), and 4598, 4655, 2039 and 387
  (pn).
- To the print:
  - column 7 matches the replica of hmRead's Milne table at the cells' T
    (4.96e-5 hii, 4.38e-5 pn);
  - column 9 equals column 6;
  - column 17 equals n(e) n(H) col 7 (1.06e-4, 8.41e-5).

**Start-up.** The new runs print the predicted lines to every digit:
- McLaughlin et al. 2017, 35908 points at 7.543000e-01 to 1.000000e+05 eV;
- 3.950562e-17;
- 1.018330e-16, 8.403714e-16 and 3.135620e-15.

The Launay, Kreckel and Stenrup lines are as in H-057.

**New over old, by x(H+)** (minimum, median, maximum):

| | hiipdr x>0.9 (48 cells, 8.3-9.7 kK) | hiipdr x<0.1 (4593) | pn150k x>0.9 (53, 11-19 kK) | pn150k x<0.1 (4557) |
| --- | --- | --- | --- | --- |
| photodetachment (col 6) | 1.037, 1.042, 1.096 | 1.022, 1.025, 1.036 | 1.026, 1.028, 1.050 | 1.024, 1.025, 1.026 |
| radiative attachment (col 7) | 1.021, 1.022, 1.023 | 0.34, 0.46, 1.017 | 1.026, 1.026, 1.043 | 0.52, 0.56, 1.021 |
| n(H-) (col 19) | 0.948, 1.003, 1.010 | 0.34, 0.46, 0.99 | 1.019, 1.020, 1.029 | 0.67, 0.71, 1.01 |

The 0.1-0.9 cells lie between: photodetachment 1.036-1.037 (hii) and 1.026
(pn).

**Scored:**
1. **Build: as predicted.**
2. **Start-up: exact.**
3. **Identity: as predicted,** once B1 was resolved.
4. **Photodetachment: missed in the ionized gas.**
   - Measured 1.037-1.096 against 1.08-1.14 predicted (hii), and
     1.026-1.050 against 1.15-1.35 (pn).
   - Beyond the fronts it is within the predicted ranges, but at their
     bottom (1.022-1.036 and 1.024-1.026).
   - The predictions used a blackbody field. The cells' fields carry far
     less of their photodetaching photons above 8 eV than the bare star
     does.
5. **Radiative attachment: as predicted** at 5-15 kK (hii 1.021-1.023).
   - pn's ionized cells are hotter, 11-19 kK, and their 1.026-1.043 is the
     replica's value at those T.
   - In cold gas the ratio is 0.34-0.66 at 9-40 K. Doughty's spline
     overstates the attachment near threshold (H-058's check: 2.0x the
     authors' rate at 20 K). The plan's 0.909 at 100 K covered only that T.
6. **n(H-) in the ionized gas: missed in pn150k.**
   - hiipdr: 0.948-1.010 against 0.92-0.99, partly in the range.
   - pn150k: 1.019-1.029 against 0.88-0.99, the wrong sign. Its +2.6%
     attachment outweighs a +2.8% detachment that carries only part of H-'s
     destruction.
7. **Cost.**
   - pn's same-session pair: the final level-model call takes 155.2 s old
     and 161.5 s new (+4.1%, within the 5%).
   - hii's pair ran two days apart (128.6 s against 99.8 s), which is the
     machine's variance.
   - hmRead was not timed by itself.

**What it means:**
- **The photodetaching photons are mostly at 1-5 eV.**
  - There, McLaughlin's and Doughty's cross-sections agree within
    0.5-3.5%. Above 10 eV they differ by up to 1.8x, and Doughty's is zero
    above 24.8 eV.
  - A rise of only 2.6-5% in pn150k's ionized gas therefore means the share
    above 10 eV is a few percent. An estimate from the hydrogen
    photoionization rate there (n_e alpha_B x(H+)/x(H0), about 3e-7 s-1)
    gives about 5%.
  - This follows from the measured ratios; the cells' spectra below 6 eV
    are not written out.
- **H-057's difference from Cloudy in photodetachment** (0.94-1.48x hii,
  1.26-2.37x pn) is therefore a difference in the field at 1-5 eV, not in
  the cross-section. That band holds the stellar Rayleigh-Jeans tail and
  the nebular continua (Balmer, Paschen, two-photon, free-free). Which of
  them differs is not tested; attributing it needs its own run or a
  spectrum written out per cell.
- **After the swap,** the photodetachment ratios to Cloudy grow by 2-10%,
  since Cloudy keeps Doughty's table.
- **H-057's conclusions stand.** The ionized-gas H- and its projected
  stage-B H2 move by a few percent at most.
- **In cold gas, H-'s formation by radiative attachment falls to 0.34-0.66
  of H-057's.** Doughty's threshold behaviour overstated it. That gas is
  not the ionized-zone question.

**Not done:** hii-41 and pn-61 are not rerun. They rerun with the next
change that needs them (stage B, or H-021's extra channels), and that choice
is still the user's.

### Status
Done.

## H-059 - The missing level-resolved channels, measured before the hand-off (2026-11-30)

### The decision
After H-058, the user named two of H-057's stage-B options: "hand H- to the
chemistry as measured, add the missing level-by-level channels first and
re-measure". Asked for the order, the user chose "Channels first, then
hand-off" over the hand-off first or both in one change.
- **H-059: the channels, in the diagnostic only.** Rerun hii-41 and pn-61
  and re-measure against Cloudy.
- **H-060: the hand-off.** H- and every measured channel go to the
  chemistry, and the benchmarks are rerun. That changes what production
  computes, so it merges only after the benchmarks.

The channels are the two that H-057 named as able to change its
transition-zone result:
1. **H+ + H2(v,J) -> H2+ + H,** exothermic from v >= 4 (the ionization
   energies differ by 1.83 eV, 14 760 cm-1);
2. **the levels into which H2+ + H -> H2 + H+ forms.** H-057's trial put
   them at v = 4, J = 0 and 1 (1:3), after Cloudy.

Collisional dissociation from high levels, H-057's third item, is not in
H-059.

### What the codes have
- **Cloudy c25.00:**
  - **No level-resolved H+ + H2 -> H2+ + H.** mole_reactions.cpp holds only
    H2/H2* + H+ -> H+ + H + H (collisional dissociation, rh2g_dis_h and
    rh2s_dis_h).
  - **H + H2+ -> H+ + H2 at 6.4e-10.** It goes to H2* and fills
    H2_X_formation[4][0] alone (mole_h2_form.cpp: "all goes into v=4 but no
    J information, assume into J = 0", citing a Krstic preprint).
- **MOCASSIN's REDUCED network:**
  - row 154, H+ + H2 -> H2+ + H, 1.0e-10 exp(-21200/T) (UMIST, the
    endothermicity as the barrier);
  - row 155, H + H2+ -> H2 + H+, 6.4e-10.

  Row 154 is used with the thermal coefficient. D-492's rates_h2_levels.d
  ("red": the barrier lowered by each level's energy) could resolve it by
  level, but that would feed back. For H-059 it is computed in the
  diagnostic beside the network's value.

### The data (2026-11-30)
- **Ichihara, Iwamoto & Janev 2000** (J. Phys. B 33, 4747) is behind a
  subscription this machine does not have.
- **Janev, Reiter & Samm 2003,** "Collision Processes in Low-Temperature
  Hydrogen Plasmas" (Forschungszentrum Juelich report Jul-4105), is open
  (eirene.de/Documentation/report_4105.pdf; 188 pages, md5 7098cafb). It is
  kept in runs/h059/src. It compiles, for this reaction:
  - **Section 5.2.1, Table 31:** fits of the total charge transfer by v
    (eqs. 144-147) for v = 0-14. They are valid from the threshold (v <= 3)
    or thermal energies up to 200 keV, in the proton's energy with H2 at
    rest.
  - **Table 32:** H2(v) is quasi-resonant with H2+(v'0); H2(v = 4) goes with
    H2+(v' = 0).
  - **Section 7.2.2, Table 44:** Krstic's IOSA cross-sections for
    H + H2+(v = 0) -> H+ + H2(v'), v' = 0-7, at 0.2-7.7 eV (centre of mass).
    v' = 4 dominates above 1 eV, but at 0.2 eV v' = 0-4 are within a factor
    of 3.
- **Savin et al. 2004** (ApJ 606, L167; astro-ph/0404288, md5 in
  runs/h059/src): the quantal rate for v = 0, J = 0, fitted to 4% at
  1e2-3e4 K. Glover & Abel 2008 use it.
  - Janev's v = 0 is 0.70, 1.34 and 1.23 times Savin's at 1e3, 1e4 and
    2e4 K. UMIST's row 154 is 0.41-0.48 times Savin's.
  - The plan takes Savin for v = 0 and Janev for v >= 1.
- **Below the threshold, Janev's fits for v <= 3 leak.** Their high-energy
  term has no threshold factor. The report states the fits hold from the
  threshold, so the tool zeroes the cross-section below it. This matters
  only below about 1000 K.
- **Maxwellian rates at 1e4 K:**
  - v = 0: 2.9e-11;
  - v = 1-3: 7.6e-11, 1.6e-10 and 4.5e-10;
  - v = 4-10: 3.9-6.1e-9;
  - v = 14: 1.0e-9.

### Sizing in planning (runs/h059/ana: janev_rates.py, cx059.py, proj059.py, pred059.py)
These use H-057's finished models: hii-41h and pn-61h, their h2Pop.bin
populations and h2Hminus.out's T and densities.
- **v >= 4 holds 2-17% of H2 in the ionized gas.** By x(H+), the median is
  0.17, 0.065, 0.042 and 0.035 (hii) and 0.17, 0.073, 0.052 and 0.024 (pn),
  for > 0.999, 0.98-0.999, 0.9-0.98 and 0.1-0.9.
- **The level-resolved charge transfer per H2:**
  - **Against the network's thermal value:** 24-114x (hii) and 15-42x (pn)
    in bin medians.
  - **Its source:** 68-97% comes from v >= 4.
  - **Against the attachment:** it is 0.5-0.9 of H-057's level-resolved
    attachment.
  - **Rotation:** lowering the threshold of v <= 3 by the rotational energy
    (D-492's 'red' convention) would add 10-30%. It is not used, because the
    data are J-independent (sudden approximation).
- **H-057's projection with the charge transfer added.** The added sink is
  (level-resolved - network) x (1 - f_back), where f_back is the share of
  H2+ that returns to H2 through H, from the network's rates at the cell.
  - hii, x(H+) > 0.999: 2.07-3.81 -> 1.78-3.14x Cloudy.
  - hii, x(H+) 0.990: 17.4 -> 13.0x.
  - pn, ionized: 3.6-9.4 -> 2.7-6.2x.
  - pn, transition zone (x(H+) 0.034): 5.59 -> 5.38x. f_back is 0.62 there.
  - pn, x(H+) 0.015: 0.48 -> 0.47x.

  The transition zone does not reverse: there, the H- route's formation
  dominates the change.

### Plan and predictions (2026-11-30)
Plan approved (the plan file: ~/.claude/plans/iridescent-stirring-pie.md).
- **The tool.** tools/h059_hplus_h2_cx.py holds the transcribed tables and
  writes dataPDR/h2/hplus_h2_cx.dat (34 lines, md5 9ee1cdc9).
  - Rate coefficients by v: log10 k on log10 T = 2.00-4.60, step 0.05.
  - The shares of H + H2+ -> H2(v'), v' = 0-7: Table 44 averaged over a
    Maxwellian, held at its end energies.
  - Its --check gives convergence 2.8e-7 (20001 against 40001 points).
- **hminus_mod:**
  - hmRead reads the file and checks the grid, the rows and that the shares
    sum to 1.
  - cxRates and cxShares interpolate it (log k linear in log T, held at
    100 K and 39.8 kK).
  - hmCell takes the network's row 154 coefficient from pdr_mod. It writes
    the network's per-H2 rate, the level-resolved one, its v >= 4 share, the
    trial's, and the share into v' = 4 (columns 30-34).
  - The trial's sink becomes attachment + charge transfer, and H2+ + H forms
    v' = 0-7 in the shares (J = 0 and 1, 1:3) instead of v = 4.
  - pdr_mod: 14 lines; h2Lines_mod: 34 columns; goldens +14; snapshot
    17 -> 19.
- **Runs:**
  - smoke-D against H-058's smoke-C (hii 21^3);
  - hii-41i (np 14) and pn-61i (np 5) against hii-41h and pn-61h. These also
    measure H-058's swap on the full models.

**Predictions:**
1. **Build:** rc 0 everywhere, no new warnings.
2. **Start-up:** the H-059 line prints 2.907977E-11, 4.851533E-09 and
   8.335322E-01.
3. **Identity:** the three gates pass.
   - smoke-D: columns 1-26 identical to smoke-C's.
   - The full runs: columns 1-5, 8, 10-16, 18, 21, 23, 25 and 26 identical.
     Columns 6, 7, 9, 17, 19, 20, 22 and 24 change by H-058's swap.
4. **The new columns at the sampled cells,** exactly (pred059.py, to the
   print):

   | Cell | col 31 | col 32 |
   | --- | --- | --- |
   | hii 0.99994 | 1.9897e-07 | 0.9570 |
   | hii 0.99043 | 2.9288e-08 | 0.8264 |
   | pn 0.99942 | 1.2642e-06 | 0.8757 |
   | pn 0.03362 | 2.8656e-09 | 0.7078 |

   - Col 30 is 8.5485e-10 and 1.1002e-09 (hii), and 3.0419e-08 and
     1.9803e-10 (pn).
   - By bin, col 31/col 30 is 23.7-245 (hii) and 20.6-63 (pn) at
     x(H+) > 0.9.
   - Col 34 is 0.79-0.87.
5. **The trial:** col 33/col 31 is 0.1-1.0 in the ionized gas.
6. **The projection on the current populations:** hii 1.8-3.1x (13.0x at
   0.990), pn 2.7-6.2x, transition zone 5.4x, all +-5%.
7. **The projection on the trial populations** lies between that and H-057's
   trial projection.
8. **H-058 on the full models:** photodetachment 1.02-1.10 (hii) and
   1.02-1.05 (pn) in the ionized gas, and n(H-) 0.95-1.03.
9. **Cost:** within 10% of the final level-model call, apart from the
   machine's variance.

### Part 1: the code (2026-11-30)
The code-executor applied the plan as written in 62e4a65, with no blocker:
- **Data:** the tool is byte-identical to the plan's text. Its --check gives
  the planned four lines, and dataPDR/h2/hplus_h2_cx.dat has md5 9ee1cdc9,
  34 lines.
- **Sources:** hminus_mod 603 lines, pdr_mod 6434, h2Lines_mod 210, all as
  planned.
- **Build:** the four flavours and h2Test, h2Slab and qhTest give rc 0.
  mocassin.3d.H059 is 8c37d13d and mocassin.plain.H059 is fbf1a23e.
  - warn.log has the same 20 MPI-argument warnings as before.
  - pdr_mod's three move by +13: Q2 and Q2b lie above them, and Q3 lies
    below.
  - None is in the new code.
- **Docs:** goldens +14, snapshot 17 -> 19, pytest 109, sphinx rc 0, and
  fortref reports only unpushed.

**Review (main session).** The source diff matches F1-F7, Q1-Q3 and the
h2Lines_mod edits block for block.

### Part 2-3: smoke-D and hiipdr (2026-11-30)
The queue (unit h059-queue) started at 09:17:31.

**smoke-D** (09:17-09:22, rc 0).
- **The gate passed:** every old output is byte-identical to H-058's
  smoke-C.
- **h2Hminus.out** (runs/h059/ana/hm059.py):
  - Columns 1-26 are identical in all 4661 cells; 27-29 change.
  - The replica gives columns 30, 31, 32 and 34 to the print (5.5e-5,
    5.5e-5, 5.9e-6, 1.2e-5).
- **The start-up line** prints 2.907977E-11, 4.851533E-09 and 8.335322E-01,
  as predicted.

**hii-41i** (09:22-15:01, rc 0).
- **The gate passed:** every old output is byte-identical to hii-41h.
- **h2Hminus.out** (hm059_hii.txt/json):
  - Columns 1-5, 8, 10-16, 18, 21, 23, 25 and 26 are identical in all 35377
    cells.
  - The replica of 30, 31, 32 and 34 agrees to 7.5e-5.
  - At the sampled cells, the new columns are the planning values (col 31
    1.990e-07, 1.773e-07, 1.233e-07, 1.017e-07, 6.829e-08, 5.414e-08 and
    2.929e-08).
- **By x(H+) > 0.9** (258 cells), new over old:
  - photodetachment (col 6) 1.037-1.101, median 1.046: H-058 on the full
    model;
  - radiative attachment (col 7) 1.021-1.024;
  - n(H-) (col 19) 0.946-1.009.

  New columns:
  - col 31/col 30: 23.7-245, median 66;
  - v >= 4 share: 0.81-0.96;
  - share into v' = 4: 0.81-0.83.
- **The trial.** The charge transfer on the trial populations over the
  current one (col 33/col 31) is 0.962-0.996. The new sink hardly moves the
  populations: those of v >= 4 are set by pumping and cascade, not by
  H+ + H2.
  - The trial attachment (col 27) is 1.005-1.109 times H-057's trial. It is
    higher because H2+ + H now feeds v' = 5-7 as well, and the levels lost
    to charge transfer are few.
- **Against Cloudy at the sampled cells:**
  - photodetachment 1.33-1.58x (H-057: 0.94-1.48x; the swap adds 4-10%),
    0.98x at x(H+) 0.990;
  - n(H-) 0.72-0.86x and 1.02x.
- **The projected stage-B H2 over Cloudy's,** H-057 -> H-059:

| x(H+) | now | H-057 | H-059, current populations | H-059, trial |
| --- | --- | --- | --- | --- |
| 0.99994 | 2.51 | 2.07 | 1.90 | 1.92 |
| 0.99991 | 2.48 | 1.97 | 1.78 | 1.79 |
| 0.99981 | 3.22 | 2.36 | 2.06 | 2.09 |
| 0.99973 | 3.55 | 2.54 | 2.18 | 2.21 |
| 0.99945 | 4.45 | 3.11 | 2.61 | 2.63 |
| 0.99915 | 5.44 | 3.81 | 3.14 | 3.15 |
| 0.99043 | 16.31 | 17.47 | 13.01 | 12.58 |

f_back is 0 everywhere here, because H2+ recombines with electrons before it
meets H.

**Scored (hiipdr):**
- **As predicted:**
  1. the build;
  2. the start-up values;
  3. identity;
  4. the new columns at the sampled cells, to the print;
  6. the projection on the current populations (1.78-3.14x and 13.0x
     against 1.8-3.1x and 13.0x);
  7. the trial projection, which lies at the current one;
  8. photodetachment 1.037-1.101 against 1.02-1.10. Its top is 0.1% above
     the range.
- **Partly missed:**
  - 5. col 33/col 31 is inside 0.1-1.0, but at its top. The trial attachment
    rises 1-11% where a fall was predicted.
  - 8. n(H-)'s 0.946 is just below the predicted 0.95-1.03.
- **Cost.** The last level-model call is in run.log. Compared with
  hii-41h's, which ran two days earlier, only the machine's variance would
  show.

### Part 3: pn150k, and what H-059 shows (2026-12-01)
**pn-61i** (2026-11-30 15:01 to 2026-12-01 13:42, rc 0).
- **The gate passed:** every old output is byte-identical to pn-61h.
- **h2Hminus.out** (hm059_pn.txt/json):
  - Columns 1-5, 8, 10-16, 18, 21, 23, 25 and 26 are identical in all
    117289 cells.
  - The replica of 30, 31, 32 and 34 agrees to 8.7e-5.
  - At the sampled cells the new columns are the planning values (col 31
    1.264e-06, 1.175e-06, 1.037e-06, 8.660e-07, 6.031e-07, 4.672e-07,
    4.170e-07, 2.866e-09 and 6.892e-10).
- **The H-059 start-up line** prints the predicted values.
- **The last level-model call** takes 3610.6 s, against pn-61h's 3586.5 s
  (+0.7%).

**By x(H+), new over old (pn150k):**

| | x(H+) > 0.9 (1017 cells) | 0.1-0.9 (507) | < 0.1 |
| --- | --- | --- | --- |
| photodetachment (col 6) | 1.027-1.162, median 1.029 | 1.026-1.027 | 1.024-1.027 |
| radiative attachment (col 7) | 1.027-1.076 | 1.021-1.027 | 0.53-1.02 |
| n(H-) (col 19) | 1.021-1.036 | 1.009-1.022 | 0.69-1.01 |
| trial attachment (col 27) | 0.82-1.46, median 1.14 | 1.15-1.52, median 1.47 | 1.00 |
| col 33/col 31 | 0.40-1.18, median 0.70 | 1.18-1.29 | 1.00 |
| col 31/col 30 | 20.6-63, median 26 | 12.3-20.6 | |
| col 32 (v >= 4) | 0.76-0.92 | 0.65-0.76 | |
| col 34 (v' = 4) | 0.848-0.865 | 0.81-0.85 | |

**Against Cloudy at the sampled cells (pn150k):**
- **Photodetachment** is 1.29-2.48x Cloudy's in the ionized gas (H-057:
  1.26-2.37x) and 1.45x and 1.36x at x(H+) 0.034 and 0.015.
- **n(H-)** is 1.00-1.28x, 0.75x and 2.20x.
- **The projected stage-B H2 over Cloudy's:**

| x(H+) | now | H-057 | H-057 trial | H-059 | H-059 trial | f_back |
| --- | --- | --- | --- | --- | --- | --- |
| 0.99942 | 7.60 | 3.76 | 6.91 | 2.87 | 5.64 | 0 |
| 0.99931 | 8.38 | 4.01 | 7.49 | 3.03 | 6.05 | 0 |
| 0.99909 | 8.72 | 3.94 | 7.54 | 2.95 | 5.97 | 0 |
| 0.99863 | 8.68 | 3.66 | 7.09 | 2.69 | 5.45 | 0 |
| 0.99655 | 10.13 | 3.94 | 7.08 | 2.79 | 5.12 | 0 |
| 0.99115 | 14.69 | 5.99 | 8.44 | 4.08 | 5.84 | 0 |
| 0.98333 | 21.92 | 9.53 | 10.80 | 6.34 | 7.36 | 0.001 |
| 0.03362 | 1.49 | 5.60 | 5.22 | 5.39 | 5.01 | 0.623 |
| 0.01483 | 0.12 | 0.47 | 0.45 | 0.47 | 0.44 | 0.816 |

  The H-057 columns differ from H-057's own by a few percent, because the
  runs now use McLaughlin's cross-section (H-058).

**Scored (pn150k; hiipdr is above):**
- **As predicted:**
  1. the build;
  2. the start-up values;
  3. identity;
  4. the new columns at the sampled cells, to the print;
  6. the projection on the current populations: 2.69-6.34x against
     2.7-6.2x, the transition zone 5.39x against 5.4x, and 0.47x against
     0.47x, all within the planned 5%;
  7. the trial projection, 5.1-7.4x, which lies between the current one
     (2.7-6.3x) and H-057's trial (6.9-10.8x);
  9. the cost, +0.7%.
- **Missed:**
  - 5. In the transition zone, col 33/col 31 is 1.18-1.29, above the range.
    The trial attachment rises 0.82-1.52x; a fall was predicted.
  - 8. pn's photodetachment reaches 1.162 (median 1.029) against
    1.02-1.05, and n(H-) 1.021-1.036 against 0.95-1.03.

**What H-059 shows:**
1. **The machinery is right on all three pairs.**
   - Every old output is unchanged.
   - The new columns are what the plan computed offline, cell by cell, to
     the print.
2. **H+ + H2(v,J) is as large a sink as the attachment.**
   - 2-17% of the ionized gas's H2 is in v >= 4.
   - There, charge transfer runs at 3-6e-9 cm3 s-1: 20-250x the network's
     thermal coefficient. The network has row 154 thermal only.
   - It removes H2 for good where H2+ recombines with electrons (f_back = 0
     in the ionized gas).
3. **The projected ionized-gas H2 falls further.**
   - On the current populations, by a factor 0.74-0.92 (hii) and 0.66-0.76
     (pn) of H-057's projection.
   - That gives 1.8-3.1x (hii) and 2.7-6.3x (pn) of Cloudy's, against 2.5-16x
     and 7.6-22x now.
   - On the trial populations, pn150k's levels empty partly and the
     projection is 5.1-7.4x.
4. **The transition zone does not reverse.** At pn150k's x(H+) 0.034, stage
   B gives 5.0-5.4x Cloudy's H2 against 1.49x now.
   - 62% of the H2+ made there returns to H2 through H.
   - The H- route's formation (H- + H, Cloudy's main formation there too)
     outweighs every level-resolved sink.
   - What remains is Cloudy's lumped attachment from H2*, which is 50x the
     level-resolved rate (H-057). That is Cloudy's approximation, not a
     channel MOCASSIN lacks.
5. **H2+ + H's product levels matter only through the trial.** Their spread
   (0.33-0.87 into v' = 4) raises the trial attachment by up to 1.5x in the
   transition zone and changes no projection there by more than 7%.

**For H-060** (the hand-off, the user's chosen next step), the measured
channels are:
- H- in local balance (photodetachment McLaughlin, the H-057 set);
- the attachment by level;
- H+ + H2(v,J) by level;
- H2+ + H into v' by Table 44's shares.

Expected effect on the models' H2:
- **Ionized gas:** roughly halves to thirds the excess over Cloudy.
- **Transition zone:** raises H2 3-4x over today's, which worsens L-43 against
  Cloudy there.

**Not done:** collisional dissociation from high levels (H-057's third
item).

### Status
Measured. H-060 next.

## H-060 - The hand-off: H- and the level-resolved channels into the chemistry (2026-12-01)

### The decision
H-059's results went to the user with three choices:
- plan the hand-off now;
- hold at the diagnostic;
- first test Cloudy with a level-resolved attachment.

The user chose "Plan H-060 now". The expected effect, from H-057's and
H-059's projections:
- the ionized gas's H2 excess over Cloudy falls 2-5x;
- pn150k's transition zone rises from 1.5x to about 5x Cloudy's.

The transition-zone change is a divergence to report: Cloudy's lumped
attachment from H2* is 50x the level-resolved rate.

### The design decision (2026-12-01)
- **How the level model reaches the chemistry now:**
  - the Solomon rate;
  - the grain formation (network row 328, H + H -> H2 on grains);
  - D-492's applyH2LevelRates, which sets a network row's coefficient per
    cell to the population-weighted mean of per-level coefficients
    (rates_h2_levels.d; types fit and red).

  D-395 added a reaction (332) by appending it to rates_reduced.d and
  writing its terms into the generated odes_reduced.c.
- **The two designs the user was offered:**
  1. **effective network rows,** with H- in local balance in hminus_mod;
  2. **H- as a new network species** with about ten reactions, which changes
     the species count, the outputs, warm starts and charge balance.

  The user chose the first: "Effective rows, H- in hminus_mod".
- **What it means.** hminus_mod owns H-, and the network reads rates from
  it, as with D-492 and D-358. Two rows are appended:
  - the attachment net of the H- that returns (H2 + e- -> 2H + e-);
  - the H- + H formation (H + H + e- -> H2 + e-).

  Their per-cell coefficients come from the level model, one iteration
  lagged. H+ + H2(v) goes through D-492's per-level coefficient of row 154.
  The level model's real solve takes H-059's trial ingredients.

### Plan and predictions (2026-12-01)
Plan approved (the plan file: ~/.claude/plans/iridescent-stirring-pie.md).
It gives 35 anchored EDIT blocks. All of them were applied to the current
files in memory during planning:
- line counts: hminus_mod 633, pdr_mod 6508, common_mod 1703, h2Lines_mod
  211, odes_reduced.c 204;
- the new golden pins.

**The code:**
- **hminus_mod:**
  - hmLevels: each level's kad (Launay over Kreckel), kda (capped detailed
    balance) and kcx (by v), and the distributions phiAD (Launay) and
    phiH2p (Table 44 shares, J = 0 and 1 in 1:3);
  - hmBalance: H- in local balance;
  - hmCxLevels: by v, for applyH2LevelRates;
  - hmCell: now on the solution itself, without the trial (columns 27 = 21
    and 33 = 31).
- **pdr_mod solveCell:**
  - The sink is n_e k_DA + n(H+) k_CX.
  - phiMix is (F_gr phi + R_AD phiAD + F_H2p phiH2p)/(sum).
  - H- is recomputed from the populations at every pass of the cell's loop,
    and once more after it.
  - That last balance gives two r1Tmp columns, k333 = sum pops k_DA (1 - fAD)
    [cm3 s-1] and k334 = alpha_RA n_e fAD [s-1]. They are reduced into
    grid%h2HmK.
  - h2Heat's slice is now explicit (4+nDg:6+nDg).
- **pdr_mod network and chemistry:**
  - initPDRnetwork finds rows 333 and 334 by structure (reactant or product
    'H-').
  - The chemistry driver sets pdrRate(333) and pdrRate(334) per cell after
    applyH2LevelRates.
  - h2LevelModel stops if the rows are missing.
- **rates_reduced.d / odes_reduced.c:**
  - 333 `H2,e-,,H,H-` removes H2 and gives two H;
  - 334 `H-,H,,H2,e-` forms H2 from two H;
  - the electrons follow from charge.
- **D-492:**
  - readH2LevelRates/applyH2LevelRates accept type cx (3).
  - tools/d492_h2_level_rates.py adds the H+ + H2 line and two
    header lines. Regenerated from the González-Lezana PDF in planning, the
    file differs from today's only by the six added lines: md5 0e68891e, 180
    lines.
- **Not handed over:**
  - H-'s own effect on the electrons and H+ (H+ is MOCASSIN's; H- is at
    most 1e-8 of the gas);
  - the heat of H- + H;
  - the 1D build (rows at 0).

**Runs:**
- smoke-E (hii 21^3) against H-059's smoke-D, checked before anything else;
- hii-41j and pn-61j against hii-41i and pn-61i.

**Predictions:**
1. **Build:** rc 0, no new warnings, the goldens moved as computed, the
   snapshot 19 -> 22.
2. **smoke-E:**
   - initPDR finds 333 and 334, and its other lines are unchanged;
   - conservation holds;
   - the network's rows 333 and 334 equal n(H2)·col 22 and col 17·col 20
     within 10%;
   - col 27 = 21 and col 33 = 31;
   - H2 falls in the ionized gas and rises at x(H+) 0.01-0.1.
3. **Ionized-gas H2, new over old** (H-059's trial projections, +-30%):
   - hiipdr 0.58-0.77, giving 1.8-3.2x Cloudy and 12.6x at x(H+) 0.990;
   - pn150k 0.34-0.74, giving 5.1-7.4x.
4. **pn150k's transition zone:** x3.4 at x(H+) 0.034 (5.0x Cloudy's) and x3.7
   at 0.015 (0.44x), each within a factor 1.5.
5. **The PDR:** H2, CO and C+ within 1%.
6. **Lines:**
   - ionic and recombination lines within 0.5%;
   - [C I] and CO within 3%;
   - H2 1-0 S(1) +2 to +15% (pn) and +-5% (hii);
   - other H2 lines +-10%.
7. **Converged rows 333, 334 and 154** equal the level model's values within
   5%.
8. **Cost:** each level-model call +0-10%, the run +0-5%.

### Part 1: the code (2026-12-01)
The code-executor applied the 35 EDIT blocks and the other steps in f734f37:
- **Line counts:** hminus_mod 633, pdr_mod 6508, common_mod 1703,
  h2Lines_mod 211, odes 204, rates_reduced.d 334, tool 275.
- **rates_h2_levels.d:** md5 0e68891e, 180 lines, and the diff is only the
  six lines. --check: H+ H2 H2+ H by level for 302 of 302.
- **Build:** the four flavours and three tests give rc 0. mocassin.3d.H060
  is e7dbbe6e and mocassin.plain.H060 c7e54780. The same 20 MPI warnings,
  none in the new code.
- **Docs:** goldens 5262-6184, 6188-6197 and 6131-6182; snapshot 19 -> 22;
  pytest 109.

**Docs blocker, fixed by a follow-up commit (main session, docs only).**
The strict sphinx build failed on limitation 18 of path-limitations.md.
- It quoted the old `call h2Solve(...phi...)` line (fortref.text), and its
  prose still said the solve had no sink.
- The plan had missed this item.
- The item is rewritten: the formation flux is tied to Solomon plus the
  attachment and charge-transfer sinks, and cosmic rays and ion-molecule
  destruction remain outside it.

After that, sphinx gives rc 0 and fortref reports only unpushed.

**Review (main session):** the network rows, the ODE terms, the structure
search, the chemistry hook, the allocation, the r1Sum slices and the new
solve are as planned.

### Part 2-3: smoke-E, smoke-F (2026-12-01)
**smoke-E** (hii 21^3, 5 iterations, 15:04-15:08, rc 0), against H-059's
smoke-D (runs/h060/ana/hm060.py, hm060_smoke.json).
- **initPDR** differs only in the reaction count (332 -> 334) and the new line
  "the H- route's rows ... 333 334".
- **[D220]** is 0.0000 with 0 cells off.
- **Columns:** col 27 = col 21 and col 33 = col 31 exactly.
- **"balance not reached":** 14, as in smoke-D.
- **n(H2) new/old by x(H+):** > 0.9 0.57-0.81 (median 0.61); 0.1-0.9
  0.79-3.83; 0.01-0.1 1.81-5.88; < 0.01 0.996-1.077 (median 1.000).
- **The network's rows over the level model's values** (333/n(H2) col 22,
  334/col 17 col 20, 154/n(H2) col 31):
  - ionized cells: 1.002-1.004, 0.93-1.001, 1.003-1.005;
  - x(H+) 0.6: 1.08, 0.54;
  - neutral cells: 0.51-2.6, 0.01-3.1, 0.5-2.1.

  The plan's 10% check failed there.

**Revision 1 (approved).** The hypothesis was lag. The chemistry runs on the
previous call's coefficients, built on the densities before that, while
hmCell writes on the final call. With only two PDR iterations, the PDR's
densities still move. The test was **smoke-F**, smoke-E's input with
maxIterateMC 10 (15:38-15:47, rc 0).
- **The rows' ratios:**
  - ionized cells: 0.9999-1.0001, 0.996-1.002, 0.9998-1.0001;
  - x(H+) 0.39: 1.0003, 1.0008, 0.9993;
  - neutral cells: 0.92-1.05, 0.71-1.05, 0.92-1.03.
- **The median |ratio - 1| at x(H+) < 0.6,** smoke-E -> smoke-F: 0.449 ->
  0.021 (333), 0.298 -> 0.027 (334), 0.374 -> 0.017 (154). That is more than
  tenfold. The ionized cells are within 0.4%.

**Lag confirmed. The pass criterion (a threefold fall, ionized cells within
2%) is met.** Row 334's two deepest cells (0.82, 0.71) carry n_e, which moves
most there.

### Part 3, hiipdr: hii-41j (2026-12-01)
hii-41j ran 15:48-21:03 (rc 0), against hii-41i (H-059's binary, same
input). Analysis: runs/h060/ana/hm060.py (hm060_hii.txt/json) and
h2lines060.py.
- **initPDR:** only the reaction count (334) and the H- route's line (333,
  334) are new.
- **[D220]:** 0.0000, 0 cells off.
- **Col 27 = col 21 and col 33 = col 31** exactly.
- **The network's rows against the level model's values,** at the 16
  sampled cells:
  - **333:** 0.970-1.011.
  - **154:** 0.970-1.006.
  - **334:** ionized cells 0.992-1.000; x(H+) 0.0018: 0.888; deep PDR
    1.00, 0.96, 1.14 and 2.67.

  Prediction 7 (within 5%) holds for 333 and 154. It is missed for row 334
  in three cells outside the ionized gas. Row 334 carries n_e, which still
  moves between iterations there; it is H-060's smoke-F lag, and the H-
  route is negligible in that gas.
- **n(H2) new/old by x(H+):**
  - > 0.9: 0.576-1.294 (median 0.607);
  - 0.1-0.9: 1.32-2.54 (median 1.98);
  - 0.01-0.1: 1.10-3.30 (median 2.70);
  - < 0.01: median 1.000 (p10 1.000, p90 1.001; 0.81-1.18 in front cells).
- **Against Cloudy, at H-057's sampled cells:**

| x(H+) | H2 M/C before (hii-41i) | after (hii-41j) | new/old | H-059 trial projection |
| --- | --- | --- | --- | --- |
| 0.99994 | 2.51 | 1.92 | 0.76 | 0.76 |
| 0.99991 | 2.48 | 1.80 | 0.73 | 0.72 |
| 0.99981 | 3.22 | 2.09 | 0.65 | 0.65 |
| 0.99973 | 3.55 | 2.21 | 0.62 | 0.62 |
| 0.99945 | 4.45 | 2.63 | 0.59 | 0.59 |
| 0.99915 | 5.44 | 3.15 | 0.58 | 0.58 |
| 0.99043 | 16.31 | 12.48 | 0.77 | 0.77 |

  The H- columns are unchanged against Cloudy: photodetachment 1.33-1.58x,
  n(H-) 0.72-1.02x.
- **Lines, new/old:**
  - lineFlux.out (ionic and recombination): 0.9999-1.0002;
  - lineFluxMol.out (CO, C, C+, O): 0.996-1.019;
  - lineFluxH2.out:
    - 1-0 S(1) 1.0033, 1-0 S(0) 1.0007, 2-1 S(1) 1.0033, 0-0 S(1) 1.0002;
    - median 1.004, range 0.9998-1.23 (the highest are weak high-v lines);
    - two new lines pass the file's 1e-6 cut.
- **Cost:** the final level-model call takes 496.9 s against 537.0 s; the
  run 5:14:38 against 5:39:35 (the machine's variance).

**Scored (hiipdr):**
1. **Build:** as predicted.
2. **smoke-E:** passed after Revision 1.
3. **Ionized-gas H2:** as predicted. The ratios equal H-059's trial
   projections to 0.01 at every sampled cell; 1.80-3.15x Cloudy and 12.5x at
   0.990, against the predicted 1.8-3.2x and 12.6x.
5. **The PDR:** within 1% in the bulk.
6. **Lines:** within every predicted range.
7. **Rows 333 and 154** within 5%. Row 334 is outside it in three deep
   cells.
8. **Cost:** no increase beyond the variance.

### Part 3, pn150k: pn-61j (2026-12-02)
pn-61j ran 2026-12-01 21:03 to 2026-12-02 19:26:59 (rc 0, np 5), against
pn-61i (H-059's binary, same input, randomSeed 1001). Analysis:
runs/h060/ana/hm060.py (hm060_pn.txt/json), h2lines060.py, and the main
session's direct reads of pdrGrid.out, pdrLineEm.out and lineFluxMol.out.
- **initPDR:** only the reaction count (334) and the H- route's line (333,
  334) are new.
- **[D220]:** 0.0000, 0 cells off.
- **Col 27 = col 21 and col 33 = col 31** exactly.
- **"balance not reached":** 66, as in pn-61i.
- **The network's rows against the level model's values,** at the 15
  sampled cells:
  - ionized cells (x(H+) >= 0.98): 333 0.997-1.001, 334 0.993-1.003, 154
    0.998-1.001;
  - transition zone: x(H+) 0.034 1.004, 1.022, 1.000; x(H+) 0.015 1.008,
    1.053, 1.000;
  - PDR: x(H+) 2.7e-4 1.23, 2.84, 1.16; x(H+) 8e-5 0.999, 0.869, 0.986; the
    five deeper cells within 3.5%.

  Prediction 7 (within 5%) holds in the ionized gas and the transition zone,
  except row 334 at x(H+) 0.015 (1.053). It is missed in two PDR cells,
  where all three rows (x(H+) 2.7e-4) or row 334 (8e-5) are off. The
  smoke-F lag fits: the chemistry runs on the previous call's coefficients.
  This run does not test it.
- **n(H2) new/old by x(H+):**
  - > 0.9: 0.285-0.862 (median 0.388);
  - 0.1-0.9: 0.309-2.72 (median 0.90);
  - 0.01-0.1: 2.05-4.18 (median 3.58);
  - < 0.01: median 1.001 (p10 0.999, p90 1.018; 0.82-2.64).
- **Against Cloudy, at H-057's sampled cells:**

| x(H+) | H2 M/C before (pn-61i) | after (pn-61j) | new/old | H-059 trial projection |
| --- | --- | --- | --- | --- |
| 0.99942 | 7.60 | 5.65 | 0.744 | 0.742 |
| 0.99931 | 8.38 | 6.06 | 0.723 | 0.722 |
| 0.99909 | 8.72 | 5.98 | 0.686 | 0.685 |
| 0.99863 | 8.68 | 5.47 | 0.630 | 0.628 |
| 0.99655 | 10.13 | 5.14 | 0.507 | 0.506 |
| 0.99115 | 14.69 | 5.85 | 0.398 | 0.398 |
| 0.98333 | 21.92 | 7.35 | 0.335 | 0.336 |
| 0.03362 | 1.49 | 5.23 | 3.51 | 3.35 |
| 0.01483 | 0.12 | 0.47 | 3.93 | 3.72 |

  In the ionized gas the ratios equal H-059's trial projections within
  0.002; in the transition zone they are 1.05x them. The H- columns against
  Cloudy: photodetachment 1.29-2.48x in the ionized gas; n(H-) 1.00-1.28x
  there, 0.77x at 0.034 and 2.27x at 0.015.
- **The PDR (x(H+) < 0.01, 115059 cells), new/old:**
  - **Totals:** H2 1.0010, CO 1.0012, C+ 1.0000, C 0.9999, OH 1.0021.
  - **Per cell:** median 1.000-1.002. The tail is wider than hiipdr's: H2
    p90 1.018 and p99 1.18, CO p90 1.015.
  - **Where the tail sits:** 14% of the cells move H2 by more than 1%, and
    5% (6227 cells) by more than 5%. Those 6227 are just behind the
    ionization front: x(H+) median 4e-4, the gas still atomic (2n(H2)/n_H
    median 3e-4), and H2 mostly rising (median x1.11). They hold 0.06% of
    the PDR's H2.
  - **T:** within 0.8%.
- **The transition zone (0.01-0.1, 706 cells), totals new/old:** H2 3.45, CO
  3.55, OH 3.50, C+ 1.0000, C 1.003, e- 1.000.
- **Lines, new/old:**
  - **lineFlux.out** (ionic, recombination, and C I, C II, O I): 0.9999-1.0011.
  - **lineFluxMol.out** holds CO only, 40 transitions; its second block is
    component 1, a copy.
    - J_up 1-12: 1.0013-1.0118.
    - 13-12: 1.040; 14-13: 1.31.
    - J_up 15-40: 2.9-12.2.
    - Total CO: 1.0015.
    - The lines with J_up >= 14 carry 2.4e-9 of the CO luminosity (3.4e-10
      before).
  - **lineFluxH2.out:**
    - 1-0 S(1) 1.0155, 1-0 S(0) 1.0016, 2-1 S(1) 1.0120, 0-0 S(0) 0.9996,
      0-0 S(1) 1.0012, 0-0 S(3) 1.0035;
    - total H2 line luminosity 1.0078;
    - lines above 0.1 of the strongest 0.9994-1.058, above 0.01 up to 1.071;
    - the largest ratios, up to 1.89, are weak lines from high-J levels
      (v = 4, J = 23, E_up 48 kK; at most 3e-4 of the strongest).
    - 17 new lines pass the file's 1e-6 cut, the largest 1.75e-6 of the
      strongest.
- **Where the high-J CO comes from.**
  - **Location (pdrLineEm.out):** CO 21-20 comes 74% (before) and 93%
    (after) from the cells at x(H+) 0.01-0.1, which emit 12.7x more of it.
    The emitting cells are at 3.6-8.0 kK (median 6.5 kK, grid1.out).
  - **The cause, tested cell by cell:** the emissivity ratio equals the CO
    ratio times the H2 ratio, p10-p90 0.997-1.001. The emission-weighted
    ratios are 3.54 (CO) x 3.55 (H2) = 12.68, against the emission's 12.67.
  - **The data behind it:** 12co.dat (LAMDA) has two collision partners,
    p-H2 and o-H2 (Yang et al. 2010). There are no electrons, H or He. In
    these cells n(H2)/n(e-) is 7.7e-6 to 7.4e-5 (median 2.9e-5).
  - **So:** the transition zone's CO lines are excited by H2 alone, where
    electrons outnumber it 3e4 times.
  - **Open:** how much CO excitation by electrons would add is not measured.
    The 12co.dat partner list is a data limitation that H-060 exposes but
    does not cause.
- **Cost:** the level-model calls average 1852.9 s against 1868.3 s (16
  calls); the final call 3451.8 s against 3610.6 s. The run took 22:23:44
  against 22:40:31. There is no increase beyond the machine's variance.

**Corrections to the hiipdr record above**, from the same reads:
- **The most-risen H2 lines** (up to 1.23) are high-J lines of v = 0-1, not
  high-v: v = 1, J = 27 and v = 0, J = 25-29, E_up 38-46 kK, at most 2e-3 of
  the strongest.
- **The 1.23 is outside prediction 6's +-10%** for the other H2 lines, so
  "within every predicted range" was wrong. The lines above 0.01 of the
  strongest are within it (0.9999-1.068).
- **lineFluxMol.out holds CO only.** C, C II and O I are in lineFlux.out
  (D-363).

**Scored (pn150k):**
3. **Ionized-gas H2:** as predicted. The ratio is 0.335-0.744 against the
   predicted 0.34-0.74, giving 5.14-7.35x Cloudy against the predicted
   5.1-7.4x. It equals H-059's trial projection within 0.002.
4. **The transition zone:** as predicted. x3.51 at x(H+) 0.034, giving 5.23x
   Cloudy against the predicted x3.4 and 5.0x; x3.93 at 0.015, giving 0.47x
   against x3.7 and 0.44x.
5. **The PDR:** the totals are within 0.2%. Per cell, 14% of the cells miss
   the 1% bound. They are the atomic gas just behind the front, holding 0.06%
   of the H2 (above).
6. **Lines:**
   - **Ionic and recombination:** as predicted.
   - **[C I]:** within 0.11%, as predicted.
   - **CO:** within 3% up to J_up 12. Missed for J_up >= 13 (1.04-12.2x):
     weak lines, excited by H2 in the transition zone (above).
   - **H2 1-0 S(1):** +1.55%, just below the predicted +2 to +15%: missed.
   - **Other H2 lines:** the strong ones within +-10%. Missed for weak high-J
     lines (up to 1.89).
7. **Rows:** within 5% in the ionized gas and at x(H+) 0.034. Missed in row
   334 at 0.015 (1.053) and in two PDR cells (above).
8. **Cost:** no increase beyond the variance. The predicted +0-10% was not
   seen.

### Conclusions (2026-12-02)
- **The hand-off does what H-059 projected.**
  - In the ionized gas, the H2 excess over Cloudy falls from 2.5-5.4x (16.3x
    at x(H+) 0.990) to 1.8-3.2x (12.5x) in hiipdr, and from 7.6-22x to
    5.1-7.4x in pn150k.
  - In pn150k's transition zone it rises from 1.5x to 5.2x at x(H+) 0.034.
    There H- + H now forms H2, as it does in Cloudy (93% of Cloudy's H2 there,
    H-057).
- **The PDR, ionic lines and strong molecular lines are unchanged** to the
  percent. Hbeta and every line of lineFlux.out move <0.11%.
- **What moves visibly is weak:**
  - CO lines from J_up 13 up (2.4e-9 of the CO luminosity);
  - high-J H2 lines (at most 3e-4 of the strongest);
  - both from the warm transition zone, where H2 and CO rose 3.5x.
- **What remains of the gap to Cloudy goes with the attachment.**
  - The level-resolved rate is a fiftieth of Cloudy's lumped attachment from
    H2* (H-057).
  - The attribution is not tested. H-059's Status lists the test: Cloudy
    with a level-resolved attachment.
  - Reported, not tuned.
- **New, open:**
  - **The CO coolant has H2 as its only collision partner,** which shows now
    that the transition zone holds CO. Electrons outnumber H2 3e4 times
    there.
  - **The chemistry's coefficients lag the level model by one call.** In
    pn150k's front cells this is still visible at iteration 18 (row 333 1.23,
    154 1.16 at x(H+) 2.7e-4).
- **Not done:**
  - **The merge to production,** which is the user's decision. The
    benchmark and best-model pages would follow it, as production's best runs
    would change.
  - **Production's 1D build** keeps rows 333 and 334 at 0.

### Status
Done on h2-model; measured on hii-41j and pn-61j. L-43 is updated in
doc/pdr-status.md (the source of docs/physics/limitations.md, which sphinx
regenerates; main session, docs only). The merge into production waits for
the user's decision.

## H-061 - h2-model merged into production (D-498); production fast-forwarded here (2026-12-02)

The user (2026-12-02), after H-060's report: "merge h2-model into production, follow with the benchmark and best-model
pages. log CO excitation as something for future implementation. Update the docs so that they are consistent with the
current state of the code". Recorded in production as D-498 and D-499.

- **Production** merged h2-model at 01936ae as 3393086, with no conflict.
  - Its build (R498p, runs/_d466 there): the four flavours and h2Test/h2Slab/qhTest give rc 0.
  - Its check, byte-identical except summary.out's clock lines:
    - smoke-F's input on its 3D build against this branch's runs/h060/smoke-F (31 of 32 outputs);
    - Lexington HII40 on its plain build (12 of 13).
- **The docs benchmarks** moved to this branch's hii-41j and pn-61j (production 5c368c0).
- **A docs audit** followed (ada666e): the README, CLAUDE.md, the docs overview and h2-model pages, and the H2 data
  README.
- **CO's excitation by electrons and atoms** is logged as future work: D-499 and limitation L-100.
- **The pages:**
  - hiipdr Best Model v7 and pn150k Best Model v8;
  - the long pages v39, with a first section on the H- route.
- **Here:** `git merge --ff-only pdr-photoionization` took h2-model from 01936ae to 2cdc65b.
  - Since f734f37, the source of the H060 binary, the code paths (source, Makefile, data, dataPDR, tools) differ only
    in dataPDR/h2/README.md's text, so nothing is rebuilt.
  - The h2 prefix's binaries stay those of H-060.
- **Nothing is pushed.**
