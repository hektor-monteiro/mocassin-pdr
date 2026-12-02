# Benchmarks

The benchmark pages compare MOCASSIN-PDR with independent codes on fixed models:

| Model | What it is | Reference |
| :--- | :--- | :--- |
| {doc}`lexington` | The four photoionised nebulae of the Lexington 2000 workshop, two H II regions and two planetary nebulae, gas only, $13^3$ cells each | the seven codes of {cite:t}`Ercolano2003`, Tables 4–7 |
| {doc}`dust-1d` | Three spherical dust shells around a 2,500 K star, dust only (Draine & Lee silicate), $\tau(1\,\mu\mathrm{m})=1$, 10, 100 | DUSTY 2.01 and MOCASSIN 2005, Fig. 1 of {cite:t}`Ercolano2005` |
| {doc}`hiipdr` | The H II region and PDR of {cite:t}`Bisbas2015`, §5.4: a 40 kK star in gas of $n_{\mathrm H}=100$ cm⁻³ with silicate grains, $41^3$ cells | Cloudy c25.00, and standalone 3D-PDR |
| {doc}`pn150k` | A 150 kK planetary nebula, $n_{\mathrm H}=10^3$ cm⁻³, MRN graphite grains, $61^3$ cells | Cloudy c25.00 |

The 2D dust discs of {cite:t}`Pascucci2004` wait for that benchmark's data files ({doc}`dust-1d`
explains why). The rest of this page describes the two PDR models; {doc}`lexington` and
{doc}`dust-1d` describe their own method and runs.

## What is compared

Both models are uniform spheres around one source, computed in one octant
(`symmetricXYZ`). Cloudy solves the same sphere in one dimension, with matched
abundances, grains and cosmic-ray ionisation. Its inputs are in the repository
(`benchmarks/pdr/hiipdr/cloudy/` and `benchmarks/pdr/pn150k/cloudy/`).
The sphere is static (`sphere static`, {devlog}`D-458`), as MOCASSIN's nebula is: it has no
velocity field. Cloudy's default sphere assumes expansion, which lets lines leave through the
central hole ({devlog}`D-457`). In `pn150k` that sent the nebula's Ly$\alpha$ into the PDR and
doubled Cloudy's far-ultraviolet field there. These pages compared with the expanding runs
of {devlog}`D-396` until {devlog}`D-459`; {devlog}`D-458` sets the two geometries side by side. MOCASSIN's cells
are compared with Cloudy's zones at the same visual extinction from the star, $A_V$.
At each $A_V$ the figures show:
- **MOCASSIN-PDR:** the median of the cells in log-spaced $A_V$ bins, finer through the
  ionisation front, and the band between their 16th and 84th percentiles. The band
  shows the cell-to-cell spread of the 3D model at one $A_V$: Monte Carlo noise, and the
  geometry of the rays.
- **Cloudy:** its zones, as a dashed line.

Every quantity is defined in each model's `PROVENANCE.json` (`docs/bench/data/<model>/`).
The conventions that matter:
- $n_{\mathrm H}=n(\mathrm H)+n(\mathrm H^+)+2n(\mathrm{H_2})$ in both codes;
- Cloudy's H₂ counts H₂ and H₂*;
- in the tables, a front is where the binned medians first cross ($x(\mathrm H^+)=x(\mathrm H^0)$
  for the ionisation front); $A_\mathrm{front}$, the smallest $A_V$ of the cells with
  $x(\mathrm H^+)<0.3$ and the dotted line in the figures, places the bins.

At fixed radius MOCASSIN's $A_V$ agrees with Cloudy's within 0.003 mag in the median in `hiipdr`
and is about 2% lower in `pn150k`.

That `hiipdr` agreement depends on the grid. A cell is gas when its centre lies at or beyond the
inner radius, so where the gas starts depends on how the inner radius falls among the cell
centres. On $41^3$ it starts at 0.89 pc against Cloudy's 0.97 pc; on $31^3$ it starts at 1.04 pc,
and $A_V$ there was 0.02–0.03 mag lower than Cloudy's ({devlog}`D-478`). Offsets measured in $A_V$
and in radius therefore differ, and the profiles, compared at equal $A_V$, carry this shift.

Cells MOCASSIN flags and leaves out of the line emission (`lgBlack`: a cell whose thermal
balance was not reached or reached 30,000 K, or whose ionisation balance failed) are excluded from the statistics and counted on each page.

## The runs

The MOCASSIN results are the best runs so far ({devlog}`D-480`, {devlog}`D-481`, {devlog}`D-489`, {devlog}`D-492`, {devlog}`D-494`, {devlog}`D-497`, {devlog}`D-498`), and these pages
move to each new best run when it supersedes them. Both are the production code, built from the source of
commit `f734f37` ({devlog}`D-498`, merged into production as `3393086`), with the level model's H⁻ route
({ref}`sec:hminus`), the recombination coefficients of CHIANTI 10.1 ({ref}`sec:moc-ion-radrec`), the CO shielding
of {cite:t}`Visser2009` ({ref}`sec:co`, {devlog}`D-494`), six reactions of H₂ taking their rates level by level
from the level model ({ref}`sec:h2levels`, {devlog}`D-492`, {devlog}`H-060`) and C⁺ + OH at the rate of
{cite:t}`Dagdigian2019` ({devlog}`D-489`):

- **Build.** The 3D build, `make PDR=1 PDRGEOM=3D all`, after the other three flavours, each
  with rc 0 (binary md5 `e7dbbe6e`; built on the branch `h2-model` with its own install
  prefix, and reproduced by production's build: a seeded $21^3$ `hiipdr` run and `HII40` byte for
  byte, {devlog}`D-498`). At the commit these pages were reduced at, `source/`, `Makefile`, `data/`
  and `dataPDR/` are unchanged from `f734f37`.
- **Run settings.** `randomSeed 1001`. `convTotals 1.e-6` makes the run use every iteration of
  `maxIterateMC`, so the models are compared at fixed iteration counts.
  - `hiipdr` (`hii-41j`): $41^3$ cells and $6.83\times10^8$ packets per iteration, 15 iterations,
    5 h 15 min on 14 MPI ranks.
  - `pn150k` (`pn-61j`): $61^3$ cells and $8.64\times10^8$ packets, 18 iterations, 22 h 24 min on
    5 ranks, all the memory allows at this grid.

  Each is 64 times the packet tracks per cell that the default count gives on the fixture's own
  grid ($31^3$ and $41^3$), the count recommended for carbon and CO ({devlog}`D-409`,
  {devlog}`D-476`). The packets were scaled by $(40/30)^2$ and $(60/40)^2$ for the finer grids
  ({devlog}`D-478`).
- **Inputs.** Each run's exact input is committed in `docs/bench/inputs/` (`hii-41j`, `pn-61j`),
  including `pn150k`'s abundance file with the trace elements set to zero.
- **Convergence.** At the end the largest change of the model-integrated quantities over the
  last three iterations was:
  - 1.93% in `hiipdr` (the N⁺ emission measure; 2.55% and 3.4% in the two iterations before),
    within the default stopping tolerance of 2%;
  - 0.54% in `pn150k` (He⁺), within it.

Until {devlog}`D-480` these pages showed the release runs of `pdr-coupling-v2.0`, `rel-hii31` and
`rel-pn41` ({devlog}`D-429`, {devlog}`D-430`). They ran at $6\times10^6$ packets, on $31^3$ and
$41^3$ cells, and their inputs and manifest entries are kept.

The Cloudy models are the {devlog}`D-458` runs of Cloudy c25.00: the inputs of {devlog}`D-396`
with `sphere static`. The committed inputs match the physics commands of those runs exactly;
`reduce.py --check-cloudy` verifies this.

(sec:bench-since)=
### From the release runs to these

These steps separate the release runs from the runs shown.

**Two fixes made after `pdr-coupling-v2.0.2`.** The collisional excitation of H I is emitted
as well as cooled ({devlog}`D-447`). A Q file's largest grain, and the charge transfer of the
heavy elements' higher stages, are handled correctly ({devlog}`D-450`). {devlog}`D-451` reran both
models on the code with these fixes, with the same seed, packets, iterations and ranks:

- **`hiipdr`** is unchanged within the Monte Carlo noise: H$\beta$ ×0.999, the line ratios
  within 0.5%, and the H/H₂ and C⁺/C transitions where they were.
- **`pn150k`** changes. H$\beta$ goes from 0.959 to 0.942 of Cloudy's, and the Case B
  recombinations from 0.974 to 0.957 of the star's hydrogen-ionising photons (Cloudy: 0.991).
  The graphite now absorbs as its Q file says, so the far-ultraviolet reaches deeper:
  - the H/H₂ transition moves from $A_V$ 0.393 to 0.419 (Cloudy: 0.362);
  - the gas at $A_V$ 0.20, 0.30 and 0.65 is 13%, 4% and 3% warmer;
  - H₂ 1-0 S(1)/H$\beta$ rises by 10%;
  - [C I] 609 μm and CO 2-1 fall to 0.81 and 0.71 of the release run's.

**A third change** moves the escaping lines out of `SED.out` into `SEDlines.out` ({devlog}`D-454`).
It changes no other output: `hiipdr` rerun with it matches the {devlog}`D-451` run byte for byte
in every file but `SED.out`. No page here reads a gas model's `SED.out`, and the dust shells of
{doc}`dust-1d` emit no lines.

**64 times the packets** ({devlog}`D-476`):
- On `hiipdr` the C⁺/C transition moves from $A_V$ 2.29 to 2.80 (Cloudy 2.93), the gas at
  $A_V$ 2.5 warms from 11 to 17 K, and [C I] 609 μm falls from 1.69 to 1.21 times Cloudy's.
  The ionised gas, Hβ and the H/H₂ transition do not move.
- `pn150k` moves by 4.4% at most.

**The finer grid on `hiipdr`**, $41^3$ for $31^3$ at the same packet tracks per cell
({devlog}`D-478`):
- The lines of the ionisation front fall with the cell: [O I] 63 μm by 18% and [C II] 158 μm by
  6% over Hβ.
- The carbon turn, the PDR's temperatures and CO do not move.
- Hβ falls 5.7% and the front moves 0.11 pc inward. This matches where each grid starts its gas,
  0.89 pc on $41^3$ and 1.04 pc on $31^3$ against Cloudy's 0.97 pc, but is not yet separated
  from the cells' effect.

**The finer grid on `pn150k`**, $61^3$ for $41^3$ at the same tracks per cell ({devlog}`D-478`):
- Hβ, the fronts, the H/H₂ transition, carbon, CO and the H₂ lines move by 2% or less.
- The lines of the front's cells fall by 8–12%: [O I] 6300 Å −11%, [S II] −9% and [Ne II]
  12.8 μm −12%.

**C⁺ + OH from {cite:t}`Dagdigian2019`** ({devlog}`D-489`), in place of 3D-PDR's older UMIST value,
after the audit of the CO chemistry against Cloudy ({devlog}`D-483`, {devlog}`D-484`). Both models
were rerun with only the rate file changed:
- CO rises up to twofold where C⁺ + OH makes it: 1.7–2.05 times at `hiipdr`'s $A_V$ 0.54–1.3, and
  1.5–2.0 times at `pn150k`'s 0.20–0.45. Just behind the ionisation fronts it falls, because most
  of the reaction now goes to CO⁺, which recombines there.
- The CO lines rise 1.27–1.35 times on `hiipdr` and 1.31–1.37 times on `pn150k`.
- Hβ, the atomic and H₂ lines, the transitions and the temperatures do not move.

**Reactions of H₂ by level** ({devlog}`D-492`): C⁺ + H₂ and O + H₂ at every level, from the
quantum calculations of {cite:t}`GonzalezLezana2026` and {cite:t}`Veselinova2021`, and C + H₂,
CH + H₂ and OH + H₂ from $v\ge1$, each cell's coefficient the mean over the level model's
populations ({ref}`sec:h2levels`). Both models were rerun with the same input, seed and ranks:
- CH⁺ rises 2–3 times in `hiipdr`'s warm PDR and up to 16 times behind `pn150k`'s front; CH, OH,
  H₂O and CO follow: CO 1.3 times at `hiipdr`'s $A_V$ 0.5–1.1 and 3–6.6 times at `pn150k`'s
  0.18–0.22.
- The CO lines do not move on `hiipdr`, whose CO emission comes from deeper, and rise 8–9% on
  `pn150k`.
- Hβ, the atomic and H₂ lines, the transitions and the temperatures do not move.

**The CO shielding of {cite:t}`Visser2009`** ({devlog}`D-494`), in place of the table of
{cite:t}`vanDishoeckBlack1988`, at each cell's own CO line width and temperature ({ref}`sec:co`).
Both models were rerun with the same input, seed and ranks:
- CO's photodissociation per molecule falls to 0.69–0.92 of the old rate on `hiipdr` and 0.78–0.89
  on `pn150k`, so CO rises 1.1–1.24 times at `hiipdr`'s $A_V$ 0.5–2.6 and 1.07–1.28 times at
  `pn150k`'s 0.15–0.68.
- The CO lines rise 10–17% on `hiipdr` and 15–19% on `pn150k`, more at higher $J$.
- HCO⁺, which this network does not make from CO at these depths, Hβ, the atomic and H₂ lines, the
  transitions and the temperatures do not move.

**The recombination coefficients of CHIANTI 10.1** ({devlog}`D-497`, {ref}`sec:moc-ion-radrec`): every
stage's total coefficient, radiative and dielectronic, from CHIANTI's fits (Badnell's for most ions) in
place of MOCASSIN's older fits, which had no low-temperature dielectronic recombination for the
third-row ions and gave stages without data oxygen's rate ({lim}`L-66`). Both models were rerun with
the same input, seed and ranks:
- In the ionised gas the low-ionisation stages move toward Cloudy's, which uses the same data: on
  `hiipdr` $x(\mathrm O^+)$ and $x(\mathrm C^+)$ fall to 0.99–1.07 and 0.98–1.04 of Cloudy's, [N II]
  6584 Å to 1.06 and C II] 2326 Å to 1.00; on `pn150k` [S II] 6716/6731 Å rise 1.65–1.71 times, to
  1.2–1.3 of Cloudy's, and [Ar III] 7135 Å 1.15 times. Hβ moves by under 1%.
- C⁺ recombines 2.2–2.8 times faster at 30–100 K (Badnell's low-temperature dielectronic part), so
  the PDRs hold 2.5 times the neutral carbon in their C⁺ zones: [C I] 609 and 370 μm rise 1.4–2.6
  times, and `hiipdr`'s C⁺ = C transition moves from $A_V$ 2.80 to 2.57. Deep in `hiipdr` C⁺ falls to
  about a fifth, and the CO lines fall by a quarter to a third. On `pn150k` the CO lines rise 5–11%.
- The H₂ lines move by 2% or less.

**The level model's H⁻ route** ({devlog}`D-498`; {devlog}`H-057` to {devlog}`H-060`, {ref}`sec:hminus`): H⁻
in local balance on each cell's field; the dissociative attachment and the charge transfer
H⁺ + H₂(v,J) → H₂⁺ + H level by level as sinks of the level model's own solution, which forms H₂
by grains, H⁻ + H and H₂⁺ + H into its levels; and the chemistry taking the H⁻ route through two
rows set in each cell, and H⁺ + H₂ → H₂⁺ + H by level. Both models were rerun on the branch
`h2-model` with the same input, seed and ranks:
- H₂ in the ionised gas falls. At the sampled cells of {devlog}`H-057` it goes from 2.5–5.4 to
  1.8–3.2 times Cloudy's on `hiipdr`, and from 7.6–22 to 5.1–7.4 times on `pn150k`.
- Just behind the fronts the H⁻ route forms H₂. H₂, OH and CO rise up to twofold at `hiipdr`'s
  $A_V$ 0.39–0.49, and 3.5 times at `pn150k`'s $x(\mathrm H^+)$ 0.01–0.1.
- Lines:
  - every line of `lineFlux.out` moves by under 0.11%;
  - the H₂ lines of the tables move by under 5%;
  - the CO lines up to $J_\mathrm{up}=12$ move by under 1.2%;
  - `pn150k`'s CO lines from $J_\mathrm{up}=15$ rise 3–12 times, but carry 2×10⁻⁹ of its CO
    luminosity. They come from the gas behind the front, where CO is excited by H₂ alone
    ({lim}`L-100`).
- The PDR beyond does not move: its H₂, CO and C⁺ totals change by under 0.2%.

## How the pages are made

The figures and tables are built in two stages, so that Read the Docs, which cannot run
MOCASSIN, rebuilds them from committed data:

1. `docs/bench/reduce.py --manifest docs/bench/manifest.toml`, run locally, reads the
   runs and the Cloudy outputs and writes small CSV and JSON files to
   `docs/bench/data/<model>/`. It records the sha256 of every file it read
   (`PROVENANCE.json`). `--verify` re-reduces and checks that the committed data are
   reproduced byte for byte.
2. `docs/bench/plots.py` draws the figures from those files when the site is built.

To reproduce a run, build the code it ran and run the committed input:

```bash
cp -r docs/bench/inputs/hii-41j /tmp/hii-41j-input
git checkout 3393086          # D-498: the level model's H- route, on D-497, D-494, D-492 and D-489
make clean && make PDR=1 PDRGEOM=3D PREFIX=$HOME/.local/mocassin-d498 install
mkdir -p myrun/output && cp -r /tmp/hii-41j-input myrun/input
# delete the pdrDataDir line from myrun/input/input.in
cd myrun && mpirun -np 14 $HOME/.local/mocassin-d498/bin/mocassin
```

The release runs reproduce the same way from `docs/bench/inputs/rel-hii31` and `rel-pn41` on
`git checkout pdr-coupling-v2.0`, which has no `docs/`, so copy the input first.

With the same seed, rank count, compiler and machine the run reproduces the published
one exactly; elsewhere it differs at the level of the Monte Carlo noise.
