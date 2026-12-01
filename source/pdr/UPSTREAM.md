# Vendored 3D-PDR sources

Imported per DEVLOG **D-005**. Do not edit casually: every local change widens the
gap with upstream and has to be re-applied by hand at the next merge. Record any
edit here and in the DEV log.

| | |
|---|---|
| Upstream | https://github.com/itamos-ism/3D-PDR |
| Commit | `fabcdc646d7a54ae2ea3ba30bdd1a9f25a92e959` |
| Date | 2026-08-26 |
| Imported | 2026-08-28 |
| Licence | GPL-3.0-or-later (upstream `LICENSE`, identical to this repository's, and `paper/CITATION.cff`); MOCASSIN is GPL-2.0-or-later, and the combined work is distributed under GPL-3.0-or-later |
| Authors | T. G. Bisbas, Z. Zhu, B. A. L. Gaches, X.-J. Jiang, X. Tang, G. Zhang and contributors; RAYTHEIA (`m_Ray_box.F90`, `m_Mesh.F90`) by Z. Zhu |

Data files (`chemfiles/`) are vendored separately into `dataPDR/` at the repository
root, following the `data/` and `dustData/` convention.

## Local modifications

Keep this list short and each entry justified — every one of these has to be
re-applied by hand at the next upstream merge.

| File | Change | Why |
|------|--------|-----|
| `modules.F90` | added `chemPath` to `maincode_module`, default `'chemfiles/'` | D-022 |
| `read_species.F90` | opens via `chemPath` instead of the literal `"chemfiles/"` | D-022 |
| `read_rates.F90` | same, plus `use maincode_module, only: chemPath` | D-022 |
| `modules.F90` | `coolfile` widened from `len=50` to `len=200` | D-028 |
| `modules.F90`, `calculate_abundances.c`, `odes_reduced.c` | per-species formation/destruction rates exported from the ODE right-hand side and re-evaluated at the returned abundances (`odes_reduced.c` via `tools/patch_odes_capture.py`) | D-113 |
| `modules.F90`, `h2_form.F90` | `h2form_xsec_sil`/`h2form_xsec_gra`: host-measured grain area per H replaces the diffuse-ISM constants when supplied | D-195 |
| the files modified here (`modules.F90`, `read_species.F90`, `read_rates.F90`, `calculate_abundances.c`, `odes_reduced.c`, `h2_form.F90`, `calc_reac_rates.F90`, `escape_probability.F90`, `shield.F90`) | one-line modification notice at the top of the file (GPL v3 s.5(a)) | D-272, D-350, D-363, D-494 |
| `modules.F90`, `calc_reac_rates.F90` | `ray_lw_factor`: host-supplied per-ray factor on the field driving the four Lyman-Werner-window photoreactions (H2, HD, CO photodissociation; C I photoionization) - the ray's 11.2-13.6 eV share over the Draine field's. Not allocated: factor 1, upstream behaviour. `calc_reac_rates.F90` also gains the modification notice | D-350 |
| `modules.F90`, `escape_probability.F90` | `escape_beta`: the escape probability of each transition, handed to the host when it allocates the array (MOCASSIN's own C, C+ and O atoms take it). Not allocated: nothing written, upstream behaviour. `escape_probability.F90` also gains the modification notice | D-363 |
| `modules.F90`, `escape_probability.F90` | `escape_bg`: the host's mean intensity at each transition, used with the CMB as the line background in place of the fixed grain emissivity (`NGRAIN = 2e-12 n x metallicity`). Not allocated: the vendored emissivity, upstream behaviour | D-377 |
| `dataPDR/rates_reduced.d`, `odes_reduced.c` | reaction 332, e- + H2+ -> e- + H + H+ (2e-7 exp(-30720/T), Janev et al. 1987, as Cloudy's `mole_co_umisthack.dat` has it), appended to the rate file with its three terms (H2+ loss; H and H+ gain) in the generated right-hand side. The network had no electron-impact dissociation of H2+, Cloudy's main H2+ sink in ionized gas | D-395 |
| `dataPDR/rates_reduced.d`, `odes_reduced.c` | reactions 333, H2 + e- -> H + H-, and 334, H- + H -> H2 + e-: the H- route of the level model, whose H- the network does not hold (hminus_mod holds it in local balance, DEVLOG-H2 H-060). Both coefficients are 0 in the file and set per cell in the 3D build (pdr_mod, grid%h2HmK): 333 is the dissociative attachment net of the H- that returns to H2, its H- ending as H + e-; 334 is the H- from radiative attachment that makes H2, per H atom. In the right-hand side 333 removes H2 and gives two H, and 334 forms H2 from two H; the electrons follow from charge | H-060 |
| `dataPDR/rates_reduced.d` | reactions 94 and 95, C+ + OH -> CO+ + H and -> CO + H+: 3D-PDR's 7.7e-10 each replaced by the quantum statistical rate of Dagdigian (2019, J. Chem. Phys. 151, 054306), the total 2.6501e-9 (T/300)^-0.2213 exp(-4.941/T) fitted to his supplementary table (10-1000 K, within 4.7%) and split 0.80/0.20 as he finds; alpha 2.1201e-9 and 5.3002e-10 | D-489 |
| `modules.F90`, `odes_reduced.c` | `xe_extra`: electrons per H nucleus from ions the network has no species for (the host's stages above the first ion, and elements it does not carry), added to the sum of the network's own cations where the generated right-hand side builds `x_e`. Zero unless the host sets it: upstream behaviour. `odes_reduced.c` via `tools/patch_odes_xe.py`, re-runnable on any `odes_*.c` | D-402 |
| `dataPDR/species_reduced.d` | lines 4 and 6 relabelled CH5+ and H2+ (zero-based slots 3 and 5), the order in which the generated `odes_reduced.c` integrates them; labels only | D-258, D-357 |
| `healpix.F90` | HEALPix's copyright and licence notice restored at the top (upstream had dropped it), with the modification notice | D-434, D-436 |
| `dataPDR/16o.dat`, `dataPDR/12c.dat` | the `1D`/`1S` -> `3P_J` collision rates split by `g_J/9`; upstream gives each J the whole-term value. Re-apply with `tools/d285_split_3p.py`, which only touches rows still identical across J | D-285 |
| `modules.F90`, `shield.F90`, `calc_reac_rates.F90` | `CO_SHIELD_LNCO`, `CO_SHIELD_LNH2`, `CO_SHIELD_LB`, `CO_SHIELD_LT`, `CO_SHIELD_LTH`: the ¹²CO shielding functions of Visser et al. (2009) over N(¹²CO), N(H₂), b(CO) and T_ex(CO), supplied by the host; `COSHIELD` interpolates log10 Θ linearly in the four logarithms at the cell's b(CO), from its temperature and `v_turb`, with T_ex = T. `COSHIELD` and `COPDRATE` gain the argument `TGAS`, which `CALCULATE_REACTION_RATES` passes as `TEMPERATURE`. Not allocated: the vDB88 spline, upstream behaviour. `shield.F90` also gains the modification notice | D-494 |

Every change except the header notices is marked in place with its DEVLOG ID.

## Third-party code inside the vendored sources

Recorded at DEVLOG D-434 (licensing audit); see `../../THIRD_PARTY_NOTICES.md`:
- `healpix.F90`: routines from HEALPix `pix_tools.F90` (Copyright (C) 1997-2013
  K. M. Gorski, E. Hivon et al., GPL-2.0-or-later); the HEALPix notice, which the
  upstream file had dropped, is restored here (D-436). `healpix_types.F90` keeps
  its HEALPix header.
- `heapsort.F90`, `definitions.F90`: taken from the SEREN SPH code (C. P. Batty;
  Hubber et al. 2011).
- `calculate_abundances.c`: `check_flag` is the SUNDIALS example helper (BSD-3).
- **Numerical Recipes**: `spline.F90` (SPLINE, SPLINT, SPLIE2, SPLIN2; "Copied from
  Numerical Recipes") and `solvlevpop.F90` (GAUSS_JORDAN, GAUSS_JORDAN_writes, NR
  `gaussj`). Numerical Recipes' licence does not permit redistributing these routines;
  they are to be replaced by independently written code, and reported upstream.

The defaults preserve upstream behaviour exactly, so the vendored code still
builds and runs standalone. Otherwise the sources are byte-identical to upstream
except that `3DPDR.F90`, the standalone driver, is not imported.

## Compiled subset

The build compiles the object list in the `Makefile` (`PDR_MODULES`, `PDR_CODE`,
`PDR_C`), which follows upstream's `src/makefile`. The following vendored files
are deliberately **not compiled**, because MOCASSIN supplies the functionality:

| File | Replaced by |
|------|-------------|
| `input_parameters.F90` (`readparams`) | MOCASSIN input keywords (Phase 2) |
| `readdensity.F90` | MOCASSIN's grid |
| `UVfield.F90` (`calc_uvfield`) | the Monte Carlo radiation field (**D-001**) |
| `writeoutputs.F90` | MOCASSIN's output routines |
| `restart_io.F90` | MOCASSIN's `grid*.out` checkpoints (**D-006**) |
| `read_command_line.F90`, `logo.F90`, `writeparams.F90` | MOCASSIN's driver |
| `m_IOAndVisu.F90`, `analyse_chem.F90`, `dust_t.F90` | not in the frozen build matrix (**D-009**) |
| `odes_medium.c`, `odes_full.c`, `odes_mynetwork.c` | only the REDUCED network is built (**D-003**) |

They are kept in the tree so the vendored copy stays a faithful mirror of upstream
and future merges stay clean.

> **`read_input.F90` is NOT the parameter reader.** It is the LAMDA/RADEX coolant
> datafile reader, and it *is* required — `read_coolants.F90` calls it. The
> parameter reader is `input_parameters.F90`. D-005's original exclusion list was
> inferred from filenames and got this wrong; see the 2026-08-28f DEV log entry.

## Namespace hazard

3D-PDR's modules export very generic names — `maincode_module` exports `i`, `j`,
`k`, `p`; `global_module` exports `NH`, `NC`, `NO`. A blanket `use` of either
collides with ordinary local variables. **Always import with an explicit `only:`
list** (DEVLOG D-021).

Three procedure names exist in both codebases: `readinput`, `spline`, `splint`.
There is no link clash — MOCASSIN's are module procedures (name-mangled), 3D-PDR's
are bare externals — but a source file that `use`s `interpolation_mod` and also
calls 3D-PDR's `spline` will silently get MOCASSIN's.

## Hardcoded paths

`read_species.F90`, `read_rates.F90` and `input_parameters.F90` open their data
files through a hardcoded relative path, `chemfiles/...`. Until Phase 2 makes this
configurable, anything driving the chemistry must run from a directory containing a
`chemfiles` link to `dataPDR/`.
