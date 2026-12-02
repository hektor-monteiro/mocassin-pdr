# hiipdr: an H II region and its PDR

`hiipdr` is the H II region and PDR of {cite:t}`Bisbas2015`, §5.4, the model they used
to test TORUS-3DPDR:
- a 40 kK blackbody emitting $Q(\mathrm H^0)=4.26\times10^{49}$ s⁻¹ into a uniform
  sphere of $n_{\mathrm H}=100$ cm⁻³;
- inner radius $3\times10^{18}$ cm, outer radius $6\times10^{19}$ cm;
- silicate grains of 0.01–0.30 μm at a dust-to-gas mass ratio of 0.0113;
- $\zeta=5\times10^{-17}$ s⁻¹ in the UMIST normalisation ($2.3\times10^{-17}$ s⁻¹ per H atom).

MOCASSIN-PDR computes one octant on $41^3$ cells, 35,377 of them active. The Cloudy
model is matched on the stellar spectrum and luminosity, the abundances, the grain
material and size range, $A_V/N_{\mathrm H}$ and $\zeta$, with 1 km s⁻¹ turbulence, and is a static
sphere ({devlog}`D-458`).

The fixture is `benchmarks/pdr/hiipdr`. The run shown is `hii-41j`, the best so far
({devlog}`D-498`): the production code on the finest grid run, with $6.83\times10^8$ packets
per iteration, C⁺ + OH from {cite:t}`Dagdigian2019`, the reactions of H₂ by level ({ref}`sec:h2levels`), the CO shielding of {cite:t}`Visser2009` ({ref}`sec:co`), the recombination coefficients of CHIANTI 10.1 ({ref}`sec:moc-ion-radrec`) and the level model's H⁻ route ({ref}`sec:hminus`). That is as many packet tracks per cell as 64 times the default gives on the
fixture's own $31^3$ grid, where the carbon turn has converged in the packet count
({devlog}`D-476`, {devlog}`D-478`). {doc}`index` gives its settings and provenance, and
{ref}`sec:bench-since` what each step from the release run changed.

## Results at a glance

| Quantity | MOCASSIN-PDR | Cloudy c25.00 |
| :--- | :--- | :--- |
| Ionisation front (H⁺ = H), $A_V$ / radius | 0.448 / 3.70 pc | 0.446 / 3.77 pc |
| H/H₂ transition (H = 2H₂), $A_V$ / radius | 1.40 / 9.63 pc | 1.28 / 8.97 pc |
| C⁺ = C, $A_V$ | 2.57 | 2.93 |
| Hβ luminosity | 8.80×10³⁶ erg s⁻¹ | 10.09×10³⁶ erg s⁻¹ |

The ionisation front is at Cloudy's $A_V$ within 0.002 mag and 1.7% nearer the star in
radius. Hβ is 0.87 of Cloudy's.
- **Part of that is where the grid starts its gas.** MOCASSIN makes a cell active when its
  centre lies at or beyond the inner radius, and the whole cell is then gas. On $41^3$ the
  inner radius falls on a row of cell centres, so along rays from the star the gas starts
  at 0.89 pc, where Cloudy's starts at 0.97 pc. The extra dust takes ionising photons from
  the gas. On $31^3$ the gas starts at 1.04 pc and Hβ is 0.92 of Cloudy's
  ({devlog}`D-478`). How much of the rest is the code has not been separated. Compared like
  for like, with the same emissivity and the H II region's own volume, Hβ was 0.95 of
  Cloudy's before the gas–grain correction of {devlog}`D-421` ({devlog}`D-371`).
- **The low-ionisation stages agree with Cloudy's.** At $A_V$ 0.17–0.31, $x(\mathrm O^+)$ is
  0.99–1.07 times Cloudy's, $x(\mathrm C^+)$ 0.98–1.04 times and $x(\mathrm O^{2+})$ 0.98–1.00
  times; C II] 2326 Å is 1.00 times. With MOCASSIN's older recombination fits they were 1.16–1.25
  and 1.26–1.37 times, and C II] 1.10: the coefficients of CHIANTI 10.1 recombine O²⁺ and C²⁺
  0.84 and 0.80 times as fast at $10^4$ K ({devlog}`D-497`). $T_e$ agrees within ±5%.
- **H₂ in the ionised gas is above Cloudy's** ({lim}`L-43`).
  - At the sampled cells of {devlog}`H-057` it is 1.8–3.2 times Cloudy's where $x(\mathrm H^+)$ is
    0.9991–0.9999, and 12.5 times at 0.990.
  - It was 2.5–5.4 and 16.3 times before the level model took the H⁻ route and the charge transfer
    with H⁺ level by level ({devlog}`D-498`, {ref}`sec:hminus`).
  - Around the ionisation front ($A_V$ 0.39–0.49) H₂, OH and CO rose up to twofold, because H⁻ + H
    now forms H₂ there.
  - What remains goes with Cloudy's lumped attachment from H₂*, which is 50 times the level-resolved
    rate; that attribution is untested.
- **The line table does not yet include the H II region's forbidden lines.**

The PDR is where the two codes differ:
- **The H/H₂ transition is deeper,** at $A_V$ 1.40 against 1.28.
  - The damping width of the pumping lines accounts for +0.21 mag. The level model
    damps each line by its upper level's total decay rate; run with Cloudy's width
    (each line's own A value), the crossing moves to $A_V$ 1.19, past Cloudy's
    ({devlog}`H-026`, {lim}`L-56`).
  - The other differences together move it −0.09 mag. Among them the silicate formation
    coefficient, 0.5–0.9 of Cloudy's from 3D-PDR's per-material surface energies (the
    tabulation of {cite:t}`Rollig2013`), contributes about +0.04 mag ({devlog}`H-022`,
    {devlog}`D-394`).
- **The C⁺/C transition is 0.36 mag shallower,** at $A_V$ 2.57 against 2.93.
  - At the default $6\times10^6$ packets it was at 2.29. Deep in the cloud few FUV packets
    reach a cell, so with 4, 16 and 64 times the packets it moves to 2.51, 2.72 and 2.80,
    where it converges ({devlog}`D-408`, {devlog}`D-476`; {lim}`L-3`, {lim}`L-26`).
  - The finer grid does not move it ({devlog}`D-478`).
  - The recombination coefficients of CHIANTI 10.1 moved it from 2.80 to 2.57. C⁺'s recombination
    now has Badnell's low-temperature dielectronic part, 2.6 times the old rate at 50 K, so the
    PDR has 2.5 times the neutral carbon in its C⁺ zone, and deeper in C⁺ falls to about a fifth
    ({devlog}`D-497`). Cloudy uses the same rate.

## Profiles

```{include} _hiipdr_tables.md
```

## Reading the comparison

- **Neutral oxygen lines.** [O I] 63 μm, 145 μm and 6300 Å are 6.2–8.9 times Cloudy's.
  - They come from the cells the ionisation front crosses. A front cell is thicker than the
    front, so its warm, partly ionised gas fills the whole cell volume and makes most of the
    model's [O I] 63 μm ({lim}`L-37`).
  - The lines fall as the cells shrink: on $31^3$ they are 6.4–10.9 times Cloudy's
    ({devlog}`D-478`). Neither grid resolves the front.
  - The `frontLines` keyword estimates [O I] 6300 Å with the front resolved inside the
    cells: 1.15 times Cloudy's.
- **Carbon fine-structure lines.**
  - [C II] 158 μm is 1.48 times Cloudy's (1.61 on $31^3$ before {devlog}`D-497`), where a third of it came from
    the front's cells ({devlog}`D-365`, {devlog}`D-478`). Cloudy's own line is 22% weaker as a
    static sphere than as an expanding one ({devlog}`D-458`). D-458 reads this, untested, as the
    static sphere's doubled line optical depth: [C II] 158 μm is optically thick in this PDR.
  - [C I] 609 μm and 370 μm are 1.83 and 1.99 times Cloudy's. They were 1.30 and 1.18 before the
    recombination coefficients of CHIANTI 10.1 raised the neutral carbon of the C⁺ zone 2.5 times
    ({devlog}`D-497`).
- **CO.** Cloudy's listing has no CO line for this model. Against its intrinsic line list, CO 1–0
  to 6–5 are 11–77 times Cloudy's ({devlog}`D-476`, {devlog}`D-478`, {devlog}`D-489`, {devlog}`D-492`, {devlog}`D-494`, {devlog}`D-497`).
  - MOCASSIN's CO rises more steeply with depth than Cloudy's: it is 0.86 of Cloudy's at $A_V$ 1.0
    and 141 times it at 2.5. Neither more packets nor smaller cells changes this.
  - The recombination coefficients of CHIANTI 10.1 lowered the CO lines by a quarter to a third
    (from 15–116 times Cloudy's): C⁺ recombines faster in the cold gas, and the CO the lines come
    from, made there by C⁺ + OH, fell up to twofold where C⁺ fell ({devlog}`D-497`).
  - Nearer the surface CO is made by C⁺ + OH. MOCASSIN takes its rate from {cite:t}`Dagdigian2019`,
    which doubled CO there ({devlog}`D-489`); Cloudy's rate is faster still ({devlog}`D-483`,
    {devlog}`D-484`).
  - Vibrationally excited H₂ adds to it: with the reactions of H₂ taken level by level from the
    level model ({ref}`sec:h2levels`; five of them at the time), CO rose a further 1.3 times at
    $A_V$ 0.5–1.1, CH 1.6 times and CH⁺ 2–3 times ({devlog}`D-492`). At that entry's sampled cells
    CH⁺ became 1.2–2 times Cloudy's and CH 0.14–0.16 of it at $A_V$ 0.6–0.7; in this run's $A_V$
    bins CH is 0.32–0.33 of Cloudy's there. Cloudy's H₂* reacts at the rates of 1985 and makes CH
    from C with $v=1$, which the reaction's endothermicity forbids.
  - Deeper in, the two codes photodissociate CO differently ({devlog}`D-483`). Cloudy scales the
    rate by its whole 6–13.6 eV field and has no H₂ shielding of CO. MOCASSIN uses its own field in
    the 11.2–13.6 eV band that breaks CO, with the CO, H₂ and H shielding of {cite:t}`Visser2009`
    at each cell's own CO line width and temperature. That shielding replaced the table of
    {cite:t}`vanDishoeckBlack1988` and raised CO 1.1–1.24 times at $A_V$ 0.5–2.6 and the CO lines
    10–17% ({devlog}`D-494`). That is a divergence, not a defect.
- **H₂ lines.** Of Cloudy's 40 strongest H₂ lines:
  - the ortho lines (odd $J$) are 0.73–0.82 of Cloudy's;
  - the para lines are 0.99–1.13.

  The split by spin is the damping width of the pumping lines: run with Cloudy's width,
  every line falls to about half of Cloudy's, ortho 0.46–0.57 and para 0.50–0.54
  ({devlog}`H-026`, {lim}`L-56`; measured on an earlier run against the expanding sphere,
  whose H₂ lines are within 3% of the static one's). The rotational lines carry a further
  caveat: in 95–119 molecular cells per run the PDR heating held by the last temperature
  solve was more than 3 times what the finished model rebuilds, so treat them as unconverged
  ({lim}`L-55`).
- **The PDR's temperature.** The gas is 1.04–1.06 times Cloudy's temperature in the atomic
  PDR ($A_V$ 0.5–1.0), 0.84–0.89 times it from $A_V$ 1.3 to 2.2 (20–39 K against Cloudy's
  23–43 K), and 0.73–0.87 times it from 2.2 to 2.9, where it was 0.87–0.95 before the faster
  C⁺ recombination of {devlog}`D-497` removed electrons and C⁺ from that gas. As a static sphere Cloudy's atomic PDR is
  4–5% warmer than as an expanding one ({devlog}`D-458`).
- **The deep gas.** Beyond $A_V\approx2$ few FUV packets reach a cell in one iteration, so
  the temperatures and abundances there carry Monte Carlo noise; at 64 times the default's
  tracks per cell it is about an eighth of the default's. The percentile bands show what is
  left ({lim}`L-26`).
- **Comparison with standalone 3D-PDR.** The standalone 3D-PDR model of this cloud is
  `benchmarks/pdr/baseline3dpdr/sec54.pdr.fin`. It takes its field from an external
  isotropic illumination attenuated along rays, so it is a reference for the chemistry
  rather than for the coupled model.
