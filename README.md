# MOCASSIN-PDR: Monte Carlo photoionisation, photodissociation-region and H2 modelling

**MOCASSIN-PDR** is MOCASSIN with the photodissociation-region chemistry and thermal balance of
[3D-PDR](https://github.com/itamos-ism/3D-PDR) coupled into it, and a detailed level model of H2. The
Monte Carlo radiation field, dust and ionisation structure computed by MOCASSIN drive the chemistry, so
that one model follows the gas from the H II region through the PDR into the molecular gas. The H2
level model solves the rovibrational populations of H2 in every cell from that same field. It sets the
H2 photodissociation rate and the H2 heating the model runs on, the rates of the reactions of H2 it
resolves level by level, and the H- route of H2's formation and destruction, and gives the H2 line
spectrum. It is
not the official MOCASSIN; see [Licence and credits](#licence-and-credits).

**MOCASSIN** is a fully 3D or 2D photoionisation and dust radiative transfer code which employs a Monte Carlo approach to the transfer of radiation through media of arbitrary geometry and density distribution. It was originally developed by Barbara Ercolano (https://mocassin.nebulousresearch.org/publications) for the modelling of photoionised regions like HII regions and planetary nebulae and has since expanded and been applied to a variety of astrophysical problems, including modelling clumpy dusty supernova envelopes, star forming galaxies, protoplanetary disks and inner shell fluorescence emission in the photospheres of stars and disk atmospheres.

The code can deal with arbitrary Cartesian grids of variable resolution, it has successfully been used to model complex density fields from SPH calculations and can deal with ionising radiation extending from Lyman edge to the X-ray. The dust and gas microphysics is fully coupled both in the radiation transfer and in the thermal balance.

The code is detailed in https://mocassin.nebulousresearch.org/

This repository is a fork of the official MOCASSIN repository, https://github.com/rwesson/mocassin.

## Current state

MOCASSIN-PDR is research code under active development. The coupled code runs on 3D grids with
ray-traced column densities. Its latest release is `pdr-coupling-v2.0.2` (2026-10-24, DEVLOG D-443), a fix release of
`pdr-coupling-v2.0` (2026-10-21, D-430), the first with the H2 level model, and science results should cite a release tag. The coupling has been compared with Cloudy (c25.00) and with
standalone 3D-PDR on the models in `benchmarks/pdr/`.

  - Every design decision, measurement and correction, including the hypotheses that turned out wrong, is
    recorded in [DEVLOG.md](DEVLOG.md), D-001 to D-431. The H2 level model's history is in
    [DEVLOG-H2.md](DEVLOG-H2.md), H-001 to H-045. The README cites entries by number.
  - What is validated, and what is known to be wrong and by how much, is summarised in
    [doc/pdr-status.md](doc/pdr-status.md), revised at D-431 (2026-10-21) for v2.0 and the H2 level
    model. Its section 3 lists only the open items; section 4 holds the closed ones.

Recent changes that move results:

  - **The H- route of H2 (D-498; DEVLOG-H2 H-057 to H-060).** In the 3D build the level model holds H-
    in local balance on each cell's own field (photodetachment of McLaughlin et al. 2017). Its own
    solution takes the dissociative attachment, e- + H2(v,J) -> H + H-, and the charge transfer
    H+ + H2(v,J) -> H2+ + H level by level as sinks, and forms H2 by grains, H- + H and H2+ + H into
    levels. The chemistry takes the H- route through two network rows set in each cell (H2 + e- -> H +
    H- and H- + H -> H2 + e-) and H+ + H2 -> H2+ + H by level. The ionised gas's H2 falls to 1.8-3.2
    times Cloudy's in hiipdr (it was 2.5-5.4) and 5.1-7.4 times in pn150k (7.6-22), and pn150k's
    transition zone gains H2 (5.2 times Cloudy's at x(H+) 0.034, 1.5 before). Every line of
    lineFlux.out moves by less than 0.11%.
  - **The H2 level model (D-429, v2.0).** In the 3D build, H2's photodissociation rate and heating come
    from its level populations, not from the network's single-line rate and 3D-PDR's fits. Results of
    every 3D PDR model differ from v1.x accordingly, and the model now gives the H2 line spectrum. See
    [The H2 level model](#the-h2-level-model).
  - **Gas–grain energy exchange (D-420, D-421, 2026-10-19).** H2 is now a collider in the exchange.
    Before, only atoms, ions and electrons were, so in molecular gas almost nothing coupled the gas to
    the dust. The term also enters each energy balance in that balance's own units: the gas side had
    been 4π too weak, and the grain side 4 times too weak. In dusty models the ionised gas is now
    cooler: the median T_e is 3.4% lower in hiipdr and 0.4% lower in pn150k. The difference is that
    gas–grain exchange carries 7.4% of hiipdr's cooling but only 1.5% of pn150k's. Shielded
    molecular gas now exchanges heat with the dust at the physical rate. Both models have been run
    with this change and the H2 model (DEVLOG-H2 H-042; D-429). The published comparison pages, and
    the Cloudy figures in `doc/pdr-status.md` section 2, predate it.
  - **[Ni II] level order (D-418).** The collision rates took the Boltzmann factor at the wrong level of
    one level pair. Below about 14 K this overflowed and crashed cold models.
  - **Dust Q files (D-413, D-415).** Five-column Q files had failed at start-up since D-313. The PAH
    file `dustData/PAHneu_30.cat` now carries Im(m), so PAHs can heat the gas photoelectrically.

## How the coupling works

The rule the coupling is built on: every quantity the two codes share is computed once, by the code that
owns it, and read by the other. The chemistry runs in every active cell. No zone threshold or input
keyword moves a quantity from one code to the other.

| Quantity | Computed by |
| :--- | :--- |
| Radiation field: stellar and diffuse, ionising and FUV, through gas and dust | MOCASSIN (Monte Carlo) |
| Dust: optical properties, temperature per species and size, charge, photoelectric heating (Weingartner & Draine 2001) | MOCASSIN |
| A_V, and the ratio of FUV to visual extinction | MOCASSIN, measured from the model's own grains |
| Ionisation balance of every element, and the electron density | MOCASSIN |
| Gas temperature: one thermal balance per cell | MOCASSIN, with the chemistry's heating and cooling terms in it |
| Gas–grain heat exchange: atoms, ions, electrons and H2 | MOCASSIN |
| Molecular abundances: the REDUCED network, 33 species, steady state | 3D-PDR, solved with CVODE |
| Columns for self-shielding | 3D-PDR's rays, 12 HEALPix directions per cell (`PDRGEOM=3D`), or a 1D slab |
| H2 formation on grains | Cazaux & Tielens (2002, 2004), at MOCASSIN's dust temperature |
| H2 level populations, H2 photodissociation rate, H2 heating, the rates of six H2 reactions by level, and H- in local balance with its two reactions | the H2 level model (3D build), on MOCASSIN's field and T_e and the chemistry's densities |
| CO cooling and line emission | the chemistry's level populations, with escape probabilities along the rays |
| C I, C II and O I lines and cooling | MOCASSIN's own atoms, with the chemistry's collision rates (H, H+, He, ortho/para-H2) and escape probabilities (D-363) |

Hydrogen is conserved by construction, x(HI) + 2x(H2) + x(HII) = 1 in every cell (D-220). The resonance
lines, Lyman α among them, are destroyed by the local dust with their escape probability in every
dust + gas run (D-376).

Each Monte Carlo iteration runs these steps:

1. Transfer the stellar and diffuse photon packets through the gas and dust.
2. In each cell, solve the ionisation balance, the dust temperatures and charge, and the thermal
   balance. The thermal balance uses the chemistry's heating and cooling from the last iteration.
3. From iteration `pdrStartIter` on, in the 3D build, solve the H2 levels in every cell with gas: one
   sweep, starting from the last populations, on this iteration's field. This gives the chemistry its
   H2 photodissociation rate, the coefficients of the H2 reactions it takes level by level and of the
   H- route's two rows, and the thermal balance its H2 heating.
4. Run the chemistry in every active cell on MOCASSIN's field, T_e, electron density and dust
   temperature. It returns the abundances and its heating and cooling.
5. Solve the ionisation balance again, after the chemistry (D-404).

The run stops when the model-integrated test passes; see [Convergence](#convergence). The H2 levels are
then solved again on the finished model until the lines settle, and the H2 line spectrum is written.

## The H2 level model

In the 3D build (`PDRGEOM=3D`), H2 is not one species with one photodissociation rate. Its level
populations are solved in every cell with gas (`source/h2_mod.f90`, driven from `source/pdr_mod.f90`).
The model is a Fortran re-implementation of the equations and data of Cloudy's large H2 model (Shaw et
al. 2005); where it follows one of Cloudy's conventions the code says so. Two routines, `h2ShieldFederman`
and `h2FormDist`, are translated or adapted from Cloudy's source (see
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).

In each cell it solves:

  - **The ground state X.** 302 rovibrational levels, with radiative decay and collisions with H, He,
    ortho- and para-H2 and H+ (Cloudy c25.00's default data sets).
  - **Ultraviolet pumping.** Pumping goes through the B, C+, C−, B′, D+ and D− states: 1,592 levels and
    32,453 lines to X. It includes the cascade back into X and the dissociation from each excited level,
    the Solomon process.
  - **Formation on grains.** New molecules enter the levels in Takahashi & Uehara's (2001)
    distribution, at the rate the chemistry forms H2, split between silicate and carbonaceous grains as
    the chemistry splits it.
  - **The field in each pumping line, from MOCASSIN's Monte Carlo field.** The direct part is shielded
    by the H2 level columns towards the star. The diffuse part comes from the scattering sites, shielded
    by their own columns.
  - **Self-shielding and photon trapping.** The Voigt profiles are integrated numerically, with overlap
    from all the other H2 lines. The fluorescent photons are trapped along the twelve rays.

Every PDR iteration, it hands the rest of the model:

  - **the chemistry's H2 photodissociation rate**, in place of the network's single-line rate (H-012);
  - **the coefficients of six reactions of H2**, each the mean over the populations of its levels' own
    coefficients (D-492, H-060): C+ + H2 -> CH+ + H, O + H2 -> OH + H, C + H2 -> CH + H,
    CH + H2 -> CH2 + H, OH + H2 -> H2O + H and H+ + H2 -> H2+ + H;
  - **the H- route** (D-498, H-060): H- is held in local balance (`source/hminus_mod.f90`), the
    populations carry the dissociative attachment and the charge transfer with H+ as sinks and the
    formation by grains, H- + H and H2+ + H, and the chemistry takes H2 + e- -> H + H- and
    H- + H -> H2 + e- through two rows set in each cell. H-'s own effect on the electrons is left out;
  - **three heating terms for the thermal balance**, in place of 3D-PDR's (H-013): formation,
    dissociation, and collisional exchange within X. The last of these is also H2's line cooling.

On the finished model it writes `lineFluxH2.out`, `h2Cells.out`, `h2LevelRates.out`, `h2Hminus.out`
and `h2Pop.bin` (see
[Input and output files](#input-and-output-files)). `mocassinWarm` resumes the populations from
`h2Pop.bin` (H-020).

**Where it runs.** The model is in the 3D build only. The 1D build keeps the network's single-line rate.
It skips itself, and says so in the log, when a model has more than one grid, uses `planeIonization`, or
has no diffuse field. There is no keyword to turn it off.

**Checks** (DEVLOG-H2):

| Test | Result | Entry |
| :--- | :--- | :--- |
| X-level populations against Cloudy's large model, 15 one-zone models (T 50–3000 K, n_H 10²–10⁶ cm⁻³) | within 0–0.5% on every level that collisions and decay set | H-003 |
| Pumping and Solomon rates against Cloudy, given Cloudy's populations, 16 one-zone models (1–10⁴ Habing) | pump rate per level 1.000, Solomon rate 1.000 | H-004 |
| Line overlap against the exact integral on a 0.05 cm⁻¹ grid | within 0.2–1.6% for N(H2) = 10¹⁷–3×10²⁰ cm⁻² | H-006 |
| hiipdr, H2 lines against Cloudy's large model, its 40 strongest | ortho 0.82–0.84, para 1.13–1.19; in the v2.0 release run ortho 0.71–0.80, para 0.95–1.09 | H-024; D-433 |
| hiipdr, packet count from 6×10⁶ to 3.84×10⁸ | 1-0 S(1) +0.8%, at 0.77 of Cloudy's; no line moves 1% from 16× to 64× | H-032 |
| pn150k, H2 lines against Cloudy | ortho 0.96–1.17, para 1.95–2.72; in the v2.0 release run ortho 0.89–1.16, para 1.65–2.69 | H-024; D-433 |
| hiipdr, H/H2 crossing | A_V 1.40, Cloudy 1.28 | H-024, H-026 |

pn150k's para lines are high mostly because of the line width. The model damps each line by its upper
level's total decay rate. Cloudy damps it by the line's own A, which is about 20 times smaller in the
median, so its lines absorb less in their wings and its H2 is pumped and dissociated less (H-005). Run
with Cloudy's width as a test, pn150k's para lines fall 3.2-fold and its ortho lines 2.2-fold (H-008,
H-024), and hiipdr's crossing moves to A_V 1.19, past Cloudy's (H-026). The model keeps its width: a
line's natural width is its upper level's total decay rate (H-008).

## Executables

- `mocassin`: The main MOCASSIN driver that is used to start a new simulation.
- `mocassinWarm`: Resumes an interrupted simulation using existing grid files. In a PDR build it also
  resumes the chemistry's state.
- `mocassinOutput`: Runs the output routines using the current grid files in the output subdirectory.
- `mocassinPlot`: Uses the current grid files in the output/ subdirectory to create 3d-emission maps.
  In a PDR run it also maps the CO lines (the `mol` entry, D-383).
- `h2Test`, `h2Slab`: standalone tests of the H2 level model, built with `make h2Test h2Slab` after a 3D
  build. `h2Test` solves the X-state levels for a given temperature and set of collider densities
  (H-003). `h2Slab` marches the pumping and shielding through a slab (H-005, H-006). Both are compared
  with Cloudy by the `tools/h00*` scripts. The H2 line maps are made by `tools/h034_maps.py` from a
  finished run (H-034).
- `qhTest`: standalone test of the stochastic grain heating (`source/qheat_mod.f90`), built with
  `make qhTest` in any flavour. It solves one grain's temperature distribution for a field read from a
  file; `tools/d462_qheat_check.py` builds the cases and checks it against numpy, a Monte Carlo of the
  grain's heating history and the equilibrium temperature (D-462).

## Building and installation

Building requires MPI and a Fortran compiler. On Debian/Ubuntu:
```bash
sudo apt-get install -y openmpi-bin libopenmpi-dev gfortran
```
The Makefile calls the compiler `mpif90.openmpi`, Debian's name for it. Elsewhere, add
`FC=mpif90 LD=mpif90` to the `make` commands below.

**Name the targets.** A bare `make` builds only the first object file, not the programs.

There are three builds:

| Command | What it builds |
| :--- | :--- |
| `make PDR=1 PDRGEOM=3D all` | The coupled code, with ray-traced columns and the H2 level model. Use it for 3D models. |
| `make PDR=1 all` | The coupled code, with 1D slab columns, without the H2 level model. |
| `make all` | MOCASSIN without the PDR. It needs no extra libraries. |

`all` builds the four executables. Run `make clean` between builds of different kinds, because they
share one object tree. The rest of the PDR configuration is fixed in the Makefile, whose comments
explain each flag.

### SUNDIALS (PDR builds only)

`PDR=1` requires **SUNDIALS >= 7.0.0**, because 3D-PDR links `-lsundials_core`, which 6.x does not have.
The Makefile looks for it in `$(HOME)/software/sundials-7.8.0`; give another location with
`SUNDIALS_DIR`:
```bash
make PDR=1 PDRGEOM=3D SUNDIALS_DIR=/path/to/sundials all
```
The library path is linked into the binaries, so nothing has to be set at run time.

Only the CVODE modules are needed. To build SUNDIALS (this requires `cmake`):
```bash
git clone https://github.com/LLNL/sundials.git && cd sundials && git checkout v7.8.0
cmake -B build -DCMAKE_INSTALL_PREFIX=<prefix> -DCMAKE_BUILD_TYPE=Release \
      -DBUILD_CVODE=ON -DBUILD_ARKODE=OFF -DBUILD_CVODES=OFF \
      -DBUILD_IDA=OFF -DBUILD_IDAS=OFF -DBUILD_KINSOL=OFF \
      -DEXAMPLES_ENABLE_C=OFF -DSUNDIALS_PRECISION=DOUBLE
cmake --build build -j && cmake --install build
```
`SUNDIALS_PRECISION=DOUBLE` is required, to match 3D-PDR's `real(kind=dp)`.

### Installing, and where the data are read from

The binaries read their atomic and dust data from `PREFIX/share/mocassin/`. That path is compiled in.
`PREFIX` defaults to `$(HOME)/.local` on Linux and `/usr/local` on macOS.

`make install` copies the four executables to `PREFIX/bin`. It copies `data/`, `dustData/`, `dataPDR/`
and `benchmarks/` to `PREFIX/share/mocassin/`, and the man page to `PREFIX/share/man/man1`. The H2
data are in `dataPDR/h2/`. In a PDR
build:
```bash
make clean
make PDR=1 PDRGEOM=3D PREFIX=$HOME/.local install
```
  - **Run `make clean` before changing `PREFIX`.** Make does not rebuild the objects for a new prefix,
    so the binaries would keep reading the old one.
  - **Keep `PREFIX` under about 90 characters.** A longer data path is truncated, that ion's data are
    skipped without a message, and the run crashes at start-up (D-416).

The atomic data in `data/` are CHIANTI 10.1, with some ions from Cloudy's Stout database (D-330).

## Running

MOCASSIN reads `input/input.in` from the working directory. It does not create `output/`, so make that
first:
```bash
mkdir -p output
mpirun -np <ranks> mocassin
```
**Memory grows with the number of ranks.** Every rank holds its own copy of the grid. For dust + gas +
PDR at `nbins 600`, measured on the development machine (D-370):

    memory ≈ (0.47 GB + 38 kB × active cells) × ranks

With 31 GB for the run, that allows about 46,000 active cells at 14 ranks, or 104,000 at 7. The H2 level
model stays within this. The tutorial's run of the test problem with the PDR and the H2 model (4,661 active
cells) peaked at 8.8 GB on 14 ranks, 0.63 GB per rank, against the formula's 0.65 (DEVLOG D-440).

**The H2 level model takes about half of a 3D PDR run's time or more.** In the reference runs it took
22 of hiipdr's 44 minutes (31³, 15 iterations) and 100 of pn150k's 152 (41³, 18 iterations). The ranks
share its cells dynamically, so cores of different speeds stay busy (H-011).

### PDR keywords

These keywords take effect only in a PDR build. `man/mocassin.1` documents them in full, under
PHOTODISSOCIATION REGIONS.

| Keyword | Meaning |
| :--- | :--- |
| `pdr 1` | Turn the chemistry on. Requires dust: without dust the FUV field is not transported. |
| `pdrDataDir "path"` | The species, rates and coolant data. Default: `PREFIX/share/mocassin/dataPDR`. |
| `pdrNetwork "reduced"` | Checked against the network compiled in, which is the only one; a mismatch stops the run. |
| `pdrCoolants n "file" ...` | The coolant data files in LAMDA format, e.g. `4 "12co.dat" "12c+.dat" "12c.dat" "16o.dat"`. |
| `pdrZeta` | Cosmic-ray ionisation rate [s⁻¹]. Default 1e-16. |
| `pdrVturb` | Turbulent velocity [km/s]. Default 1. |
| `pdrStartIter` | First Monte Carlo iteration at which the chemistry runs. Default 1. |
| `pdrDiagCool`, `pdrDiagRates`, `pdrDiagAV`, `pdrTrackCell`, `pdrSplitField` | Diagnostics only. |

**Some keywords are refused.** A keyword that selected alternative physics, or stood in for a quantity
the model computes, stops the run with a message. Examples are `pdrZoneLimit`, `pdrOwnDust` and
`pdrMetallicity`; the man page has the full list.

The keyword `frontLines` adds a post-processing estimate of the [O I] 6300, 6363 and 5577 lines with the
cells an ionisation front crosses resolved (D-382). It is an estimate, not the model's state.

### Convergence

The run stops when the model-integrated test passes. That test covers the emission measures, the H0, H2
and CO contents and the weighted temperatures. Each must change by less than `convTotals` (default 0.02)
over three iterations (D-391, D-392). `maxIterateMC` caps the number of iterations, and
`output/convergence.out` records the test at every iteration. The percentage of converged cells is
reported, not tested.

## Benchmarks

### Photoionisation and dust

`benchmarks/test_Problem` is a dusty model: a 200 kK star of 7×10³⁷ erg/s at the centre of a 21³ octant,
with gas and grain densities read from files: a ring of 8×10⁴ cm⁻³ inside a slab of 10⁴ cm⁻³, in a halo of
10³ cm⁻³. The documentation site's tutorial runs it with the PDR and the H2 model.
To run it:
```bash
cd benchmarks/test_Problem
mkdir -p output/
mpirun -np 1 ../../mocassin
```
- The Lexington benchmarks (Ercolano et al. 2003) are in `benchmarks/gas/`: HII20, HII40, PN75 and
  PN150. Their results with the current code are on the documentation site's Lexington page.
- 1D and 2D dust benchmarks are in `benchmarks/dust/1D` and `benchmarks/dust/2D`. Copy the input file
  you need to `input/input.in`, then run MOCASSIN.

### PDR models (`benchmarks/pdr/`)

| Model | What it is |
| :--- | :--- |
| `hiipdr` | The H II region and PDR of Bisbas et al. (2015), §5.4, on a 31³ grid. A matched Cloudy input is in `cloudy/`. |
| `pn150k` | A 150 kK planetary nebula, n_H = 1000 cm⁻³, 41³, with MRN graphite. A matched Cloudy input is in `cloudy/`. |
| `v1slab`, `v2slab` | 1D slabs. `make_density.py` writes their grids. `v1slab` is matched to a standalone 3D-PDR run. |
| `baseline3dpdr/` | Standalone 3D-PDR output: `v1.pdr.fin` for v1slab and `sec54.pdr.fin` for hiipdr. |
| `ifront` | A 1D grid graded to resolve an ionisation front (D-081). |
| `hiipdr-*` | Variants of `hiipdr` made for specific DEVLOG entries. |
| `results/` | Text output of earlier diagnostics. |

- **Fix `pdrDataDir` first.** Every PDR fixture sets it to an absolute path on the development machine.
  Point it at your `dataPDR/`, or delete the line to use the installed copy.
- **The 1D models are out of scope.** `v1slab`, `v2slab` and `ifront` were set aside when this version
  was taken to 3D production (D-338), and they have not been checked under the recent changes.
- `benchmarks/pdr/README.md` describes how the slabs are set up and how the standalone 3D-PDR baseline is
  regenerated.

## Input and output files

- **Input files**: Placed in the `input/` directory (e.g. `input.in`, abundance files, density distribution files, `dust_species.dat` and `dust_sizes.dat`).
- **Data files**: Located in `data/` (atomic data), `dustData/` (dust optical data) and `dataPDR/`
  (chemistry: species, reaction rates and coolant data).
- **Output files**: Saved in the `output/` directory (e.g. `ionratio.out`, `lineFlux.out`, `temperature.out`, `SED.out`, `grid0.out`, `grid1.out`, `grid2.out`, `grid3.out`, `dustGrid.out`).

PDR runs also write:

| File | Contents |
| :--- | :--- |
| `pdrGrid.out` | Per cell: the FUV field, effective A_V, PDR heating and cooling, and the 33 abundances. It is also the checkpoint `mocassinWarm` resumes from. |
| `pdrRad.out` | Per cell: A_V, the line field, the continuum in four bands, and the dust temperature. |
| `thermBudget.out` | Per cell: every heating and cooling term, the gas–grain term, and the grain charge and photoelectric diagnostics. |
| `pdrLineEm.out` | Per cell: each coolant transition's emissivity and escape probability. It is a checkpoint. |
| `lineFluxMol.out` | The CO lines, integrated over the grid. |
| `pdrFUV.out`, `pdrFUVspec.out` | Diagnostics of the FUV field. |
| `resLineEsc.out` | Per cell: the escape fraction of each resonance line. |
| `convergence.out` | The model-integrated quantities at every iteration. |
| `frontField.out`, `lineFluxFront.out` | Only with `frontLines`: the [O I] lines with the fronts resolved. |
| `lineFluxH2.out` | 3D build: the H2 lines above 10⁻⁶ of the strongest, integrated over the grid as optically thin and without dust extinction, in erg/s and relative to Hβ. |
| `h2Cells.out` | 3D build, per cell: n(H2), T_e, the levels' Solomon rate beside the chemistry's own, the pumping rate, ortho/para, the fraction above 4100 cm⁻¹, the H2 heating terms, and the columns. |
| `h2Pop.bin` | 3D build: the level populations of every cell (binary; the man page gives the layout). It is the checkpoint `mocassinWarm` resumes from. |
| `h2LevelRates.out` | 3D build, for the cells of `pdrReacRates.out`: the six reactions of H2 taken level by level, each level's coefficient and the cell's mean (D-492). |
| `h2Hminus.out` | 3D build, per cell: H- in local balance, its destruction by channel, the dissociative attachment and the charge transfer with H+ per H2, and the H2 formed by grains, H- + H and H2+ + H (H-057 to H-060). |

`thermBudget.out` is written by the last temperature solve, which comes before the last chemistry step.
So its PDR heating column is one iteration older than `pdrGrid.out`. In a cell that is still changing,
the two do not close.

## Validation and known limitations

The full list, with each figure's source, is in [doc/pdr-status.md](doc/pdr-status.md): what is validated
(section 2), what is open (section 3) and what has been closed (section 4). Some highlights
against Cloudy, on quantities both codes compute:

| Quantity | Agreement | Entry |
| :--- | :--- | :--- |
| N_H / A_V | 0.4% | D-305 |
| dust mass per H | 0.7% | D-305 |
| Mie cross sections against Draine's tabulated Q | 0.1–1% | D-305 |
| x(C+) through the PDR | 1.001–1.006 | D-304 |
| photoelectric heating per H per G0 | 0.66–1.10, no trend | D-304 |

These were measured before D-420 and D-421. The dust and A_V figures do not depend on those changes; the
heating figures have not been remeasured since.

Limitations to know before using the results:

  - **Shielded gas sees few FUV packets.** Deep in a molecular core a cell can receive no FUV packet in
    an iteration, so its photoelectric heating and temperature carry Monte Carlo noise (D-421). On hiipdr,
    CO in the outer PDR was still changing at 64 times the fixture's packet count (D-408).
  - **Thin ionisation fronts.** Where a front is thinner than a cell, lines that need both ionised and
    neutral gas, such as [O I] 6300, come out too bright. `frontLines` estimates the correction for
    [O I] (D-379 to D-382).
  - **Ray directions.** With 12 rays per cell, hiipdr's x(H2) at A_V 0.5–1 comes out about 11% higher
    in the cells of one symmetry plane than elsewhere, while the model's totals agree within 0.3%
    (D-410). 48 directions remove the pattern at 1.5 times the run time; the default stays at 12.
  - **H2 in the transition zone.** Where the gas is partly ionised, the network makes H2 through H2+, and
    our H2 there is 14–62 times Cloudy's in hiipdr and 30–230 times in pn150k (H-021, H-023, L-43).
    Cloudy forms excited H2 there, which electrons destroy before it relaxes (D-389). The level model
    inherits this abundance from the chemistry.
  - **Molecular cells whose PDR heating swings.** In some molecular cells, the PDR heating that the last
    temperature solve held is more than 3 times what the finished model rebuilds. That heating swings
    between iterations: 95–119 such cells in a hiipdr run. Treat the H2 rotational lines these cells
    carry as unconverged (H-043, open).
  - **Geometry the H2 model does not cover.** More than one grid, or `planeIonization`, skips the level
    model, and such a run takes its H2 photodissociation rate from the network (see
    [The H2 level model](#the-h2-level-model)).
  - **An unexplained asymmetry.** In the test problem's face-on maps, the rotational H2 lines are 3–5.5%
    fainter on the y side than on the x side, although the model is symmetric under x ↔ y. The cause is
    not known (H-037).

## Branches and versions

  - **`main`**: the code described here. It has included the H2 level model since `pdr-coupling-v2.0`.
  - **`h2-model`**: where the H2 level model is developed. Its log is `DEVLOG-H2.md`. Its work reaches
    `main` by merging, as it did for v2.0 (D-429).
  - **Tags**: `pdr-coupling-v1.0`, `v1.1`, `v1.2` and `v2.0` are releases. D-425 has v1.2's release
    notes and D-430 has v2.0's. Reverted work is kept under tags such as `d193-d195-reverted`.
  - The binaries carry the `git describe` version they were built from: `pdr-coupling-v2.0.2` at the
    tag, `pdr-coupling-v2.0.2-<n>-g<hash>` for a later commit.

## Documentation

- [mocassin-pdr.readthedocs.io](https://mocassin-pdr.readthedocs.io): the documentation site, with a
  [quickstart](https://mocassin-pdr.readthedocs.io/en/latest/getting-started/quickstart.html) that runs
  two small models and plots them.
- [The physics of MOCASSIN](https://mocassin-pdr.readthedocs.io/en/latest/physics/mocassin/index.html):
  the grid, the Monte Carlo transfer, the ionisation and thermal balance, the gas emission and the
  dust, as the code implements them, with the defects found while writing them.
- [DEVLOG.md](DEVLOG.md): the implementation history, one entry per decision.
- [DEVLOG-H2.md](DEVLOG-H2.md): the H2 level model's history, in the same form.
- [The tutorial](https://mocassin-pdr.readthedocs.io/en/latest/tutorials/dust-gas-pdr.html): a complete dust + gas + PDR + H2 model, from the test problem, with
  slices, line maps and a warm start (it replaces `doc/manual-pdr-h2.md`).
- [doc/h2-radiation-molecules/main.pdf](doc/h2-radiation-molecules/main.pdf): how the radiation field
  sets the molecular content, from the field and the dust through the H2 model to the chemistry.
- [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md): every third-party component, its licence and the
  notices it requires.
- [data/README.md](data/README.md), [dustData/README.md](dustData/README.md),
  [dataPDR/README.md](dataPDR/README.md), [dataPDR/h2/README.md](dataPDR/h2/README.md): the sources and
  terms of the bundled atomic, dust, chemistry and H2 data.
- [doc/pdr-status.md](doc/pdr-status.md): validation status and known limitations.
- [doc/dust.md](doc/dust.md): the dust input files, the optical data formats and what MOCASSIN computes
  from them.
- `man/mocassin.1`: every input keyword and output file.
- [source/pdr/UPSTREAM.md](source/pdr/UPSTREAM.md): the local changes to the vendored 3D-PDR.
- [benchmarks/pdr/README.md](benchmarks/pdr/README.md): the 1D slab benchmark and its standalone
  baseline.

## Licence and credits

MOCASSIN-PDR is distributed under the **GNU General Public License, version 3 or (at your option) any
later version** ([LICENSE](LICENSE)). The GPL covers the program's code. The data files in `data/`,
`dustData/` and `dataPDR/` are third-party scientific data redistributed under their providers' terms;
they are not licensed by the MOCASSIN-PDR authors. [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) lists
every third-party component and reproduces the notices their licences require, and each data directory
has a README with the per-file sources.

- **MOCASSIN** is Copyright (C) 2003-2007 Barbara Ercolano, with later changes by Roger Wesson and
  contributors, and is licensed under GPL version 2 or any later version. This fork starts from
  R. Wesson's version ([rwesson/mocassin](https://github.com/rwesson/mocassin)). Files changed here keep
  their original copyright notice and carry a modification note.
- **3D-PDR** ([itamos-ism/3D-PDR](https://github.com/itamos-ism/3D-PDR); T. G. Bisbas, Z. Zhu,
  B. A. L. Gaches, X.-J. Jiang, X. Tang, G. Zhang and contributors) is GPL version 3 or later. It is
  vendored under `source/pdr/`, and the local changes are listed in
  [source/pdr/UPSTREAM.md](source/pdr/UPSTREAM.md). Because 3D-PDR is GPL v3, the combined program can
  only be distributed under GPL v3 or later.
- **HEALPix** (Górski et al.): `source/pdr/healpix.F90` and `source/pdr/healpix_types.F90` contain
  HEALPix code, GPL version 2 or later.
- **SUNDIALS/CVODE** is BSD-3-Clause. It is linked, not included, apart from one helper function from
  its examples in `source/pdr/calculate_abundances.c`.
- **Cloudy** c25.00 (Copyright (C) 1978-2025 Gary J. Ferland and others; zlib licence): the H2 data in
  `dataPDR/h2/` are copied unmodified, 15 atomic-data files in `data/` are converted from its Stout
  database, and three routines are translated or adapted from its source (`yanH2xSec`,
  `h2ShieldFederman`, `h2FormDist`), each marked as altered in a note above the routine. The rest of the H2 level model re-implements
  the equations and conventions of Cloudy's large H2 model and is this project's code.
- **Known licensing issue.** Some routines in `source/pdr/spline.F90` and `source/pdr/solvlevpop.F90`
  (inherited from 3D-PDR), in `source/interpolation_mod.f90` (from MOCASSIN, unused) and three sort
  routines written here follow *Numerical Recipes*, whose licence does not permit redistributing them.
  They are listed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and are to be replaced by
  independently written code (DEVLOG D-434).

Work that uses MOCASSIN-PDR should cite:

- MOCASSIN: Ercolano et al. 2003, MNRAS 340, 1136; Ercolano, Barlow & Storey 2005, MNRAS 362, 1038;
  Ercolano et al. 2008, ApJS 175, 534
- 3D-PDR: Bisbas et al. 2012, MNRAS 427, 2100; 3D-PDR v2.0.0 (Bisbas et al. 2026, software, as its
  `CITATION.cff` asks, and its JOSS paper once published); RAYTHEIA, the ray tracer of the 3D build:
  Zhu et al. 2026, arXiv:2605.09882
- Molecular data, `dataPDR/*.dat` (LAMDA): Schöier et al. 2005, A&A 432, 369; van der Tak et al. 2020,
  Atoms 8, 15; plus the original paper for each molecule used (the files come from 3D-PDR; the date they
  were taken from LAMDA is not recorded)
- Reaction rates, `dataPDR/rates_*.d` (UMIST RATE12 subset): McElroy et al. 2013, A&A 550, A36
- Atomic data, `data/`: CHIANTI (Dere et al. 1997, A&AS 125, 149; version 10.1, Dere et al. 2023,
  ApJS 268, 52) and Stout (Lykins et al. 2015, ApJ 807, 118); He I recombination lines, Porter et al.
  2012, MNRAS 425, L28 and 2013, MNRAS 433, L89
- Dust optical data, `dustData/`: the papers named in each file and in `dustData/README.md`; DUSTY
  (Ivezić & Elitzur 1997, MNRAS 287, 799) for the files from its library
- Grain photoelectric heating and charging: Weingartner & Draine 2001, ApJS 134, 263
- H2 formation on grains: Cazaux & Tielens 2002, ApJ 575, L29; 2004, ApJ 604, 222
- The H2 level model follows Cloudy's large H2 model: Shaw et al. 2005, ApJ 624, 794. Its data:
  energies of X, Komasa et al. 2011, J. Chem. Theory Comput. 7, 3105; quadrupole A values of X,
  Wolniewicz, Simbotin & Dalgarno 1998, ApJS 115, 293; the excited electronic states, Abgrall, Roueff &
  Drira 2000, A&AS 141, 297; collisions with H, Lique 2015, MNRAS 453, 810; with ortho- and para-H2, Wan
  et al. 2018, ApJ 862, 132; with He, the ORNL data set distributed with Cloudy; with H+, Gerlich 1990, J. Chem. Phys. 92, 2377.
  The formation distribution is Takahashi & Uehara 2001, ApJ 561, 843.
- Cloudy, whose H2 model, data and three routines are used: Gunasekera et al. 2025, *The 2025 Release
  of Cloudy*, arXiv:2508.01102
- HEALPix: Górski et al. 2005, ApJ 622, 759
- SUNDIALS: Hindmarsh et al. 2005, ACM TOMS 31, 363; Gardner et al. 2022, ACM TOMS 48, 31

Related work: TORUS-3DPDR (Bisbas et al. 2015, MNRAS 454, 2828) couples 3D-PDR to a different
photoionisation code. M. Vasta's PhD thesis (UCL, 2010, *Modelling ionised and photodissociated
regions*) combined MOCASSIN with the UCL PDR code.
