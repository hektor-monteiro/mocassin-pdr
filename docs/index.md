# MOCASSIN-PDR

MOCASSIN-PDR follows the gas around a hot star from the H II region, through the
photodissociation region (PDR), into the molecular gas, in three dimensions and in one
model. It is [MOCASSIN](https://mocassin.nebulousresearch.org/), the 3D Monte Carlo
photoionisation and dust radiative-transfer code of {cite:t}`Ercolano2003`, with three
additions:
- the chemistry and thermal balance of [3D-PDR](https://github.com/itamos-ism/3D-PDR)
  {cite:p}`Bisbas2012`;
- a 302-level model of H₂ solved in every cell (3D build);
- the feedback of both into the transfer and the thermal balance.

The Monte Carlo radiation field, the dust and the ionisation structure that MOCASSIN
computes drive the chemistry. The chemistry's molecules, heating and cooling feed back
into the next iteration.

:::{note}
These pages describe release `pdr-coupling-v2.0.2` and the commit they were built from,
shown at the bottom of every page. MOCASSIN-PDR is research code under active
development, and it is not the official MOCASSIN. Results for publication should cite a
release tag ({doc}`reference/citing`).
:::

## What the site holds

- **Getting started.** {doc}`getting-started/quickstart` runs two small models, a
  photoionised nebula and one with dust and a PDR, and plots them.
  {doc}`getting-started/install` covers the three builds, SUNDIALS and where the data are
  read from. {doc}`getting-started/running` covers the run directory, MPI and memory, warm
  starts and convergence.
- **User guide.** The complete references, generated from data files whose completeness (every keyword `readInput` accepts, every file the code opens in `output/`) is checked against the code on every build; the defaults and descriptions are written by hand:
  - {doc}`every input keyword <user-guide/keywords>`;
  - {doc}`every output file <user-guide/outputs>`, and {doc}`how to read them in Python
    <user-guide/python>`;
  - {doc}`the build flavours <user-guide/build-flavours>`;
  - the {doc}`dust inputs <user-guide/dust-inputs>`;
  - the {doc}`tutorial <tutorials/dust-gas-pdr>`: a complete dust + gas + PDR + H₂ model.
- **Physics and numerics.** {doc}`physics/mocassin/index` describes MOCASSIN itself: the grid,
  the Monte Carlo transfer, the iteration, the ionisation and thermal balance, the gas emission
  and the dust, with each feature marked by whether this project exercises it.
  {doc}`physics/pdr/index` follows the radiation field into
  the molecular content: the field and its estimator, the dust, the rays, the H₂ level
  model, the rates, the chemistry, the feedback and the convergence. Every process is
  linked to the code block that implements it. {doc}`physics/limitations` lists what is
  known to be wrong, and by how much.
- **Benchmarks.** The current results, with their provenance: the four
  {doc}`Lexington photoionisation models <benchmarks/lexington>` against the codes of the
  workshop, the {doc}`dust shells <benchmarks/dust-1d>` against DUSTY, and the two PDR models,
  {doc}`benchmarks/hiipdr` and {doc}`benchmarks/pn150k`, against Cloudy c25.00.
- **Developer notes.** The {doc}`code map <developer/code-map>`, the
  {doc}`vendored 3D-PDR <developer/vendored-3dpdr>`, the
  {doc}`decision log <developer/devlog-index>` and {doc}`how these pages are built
  <developer/writing-docs>`.

## How the coupling is organised

Every quantity the two codes share is computed once, by the code that owns it, and read
by the other. The chemistry runs in every active cell, and no zone threshold or input
keyword moves a quantity from one code to the other.

| Quantity | Computed by |
| :--- | :--- |
| Radiation field: stellar and diffuse, ionising and FUV, through gas and dust | MOCASSIN (Monte Carlo) |
| Dust: optical properties, temperature per species and size, charge, photoelectric heating | MOCASSIN |
| A_V, and the ratio of FUV to visual extinction | MOCASSIN, from the model's own grains |
| Ionisation balance of every element, and the electron density | MOCASSIN |
| Gas temperature: one thermal balance per cell | MOCASSIN, with the chemistry's heating and cooling terms in it |
| Gas–grain heat exchange: atoms, ions, electrons and H₂ | MOCASSIN |
| Molecular abundances: the REDUCED network, 33 species, steady state | 3D-PDR, solved with CVODE |
| Columns for self-shielding | the source-ward ray for the direct beam, and twelve HEALPix directions through the scattering sites for the diffuse field (3D build); a 1D slab otherwise |
| H₂ formation on grains | {cite:t}`CazauxTielens2002`, at MOCASSIN's dust temperatures |
| H₂ level populations, photodissociation rate and heating, the rates of six H₂ reactions by level, and H⁻ in local balance with its two reactions | the H₂ level model (3D build) |
| CO cooling and line emission | the chemistry's level populations, with escape probabilities along the rays |
| C I, C II and O I lines and cooling | MOCASSIN's own atoms, with the chemistry's colliders and escape probabilities |

Each Monte Carlo iteration:
1. transfers the stellar and diffuse packets through gas and dust;
2. from `pdrStartIter` on, derives the dust quantities, $A_V$ and the shielding
   columns, and (3D build) solves the H₂ levels in every cell with gas on this field;
3. solves each cell's ionisation, dust temperatures and charge, and thermal balance;
4. runs the chemistry in every active cell;
5. solves the ionisation balance a second time on the new molecular content, as a
   measurement; that solve replaces the first only in the final model.

The run stops when the model-integrated convergence test passes (`convTotals`).
{doc}`physics/pdr/iteration` gives the full order and the lags.

```{toctree}
:hidden:
:caption: Getting started

getting-started/quickstart
getting-started/install
getting-started/running
```

```{toctree}
:hidden:
:caption: User guide

user-guide/keywords
user-guide/outputs
user-guide/python
user-guide/build-flavours
user-guide/environment
user-guide/dust-inputs
```

```{toctree}
:hidden:
:caption: Tutorials

tutorials/dust-gas-pdr
```

```{toctree}
:hidden:
:caption: Physics and numerics

physics/mocassin/index
physics/pdr/index
physics/limitations
```

```{toctree}
:hidden:
:caption: Benchmarks

benchmarks/index
benchmarks/lexington
benchmarks/dust-1d
benchmarks/hiipdr
benchmarks/pn150k
```

```{toctree}
:hidden:
:caption: Developer notes

developer/code-map
developer/vendored-3dpdr
developer/devlog-index
developer/writing-docs
```

```{toctree}
:hidden:
:caption: Reference

reference/citing
reference/changelog
reference/licence
reference/third-party
reference/data-sources
reference/bibliography
```
