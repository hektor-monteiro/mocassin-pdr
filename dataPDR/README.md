# Chemistry data (`dataPDR/`)

The species lists, reaction rates and coolant data the coupled 3D-PDR chemistry reads
from `PREFIX/share/mocassin/dataPDR/` (or `pdrDataDir`). They come from 3D-PDR
(https://github.com/itamos-ism/3D-PDR, vendored at commit `fabcdc6`, whose repository is
under the GNU GPL v3), which took them from the databases below. They are third-party
scientific data, redistributed under their providers' terms; see
`../THIRD_PARTY_NOTICES.md`. The H₂ data in `h2/` are described in `h2/README.md`.

## Networks (`species_*.d`, `rates_*.d`)

A subset of the UMIST Database for Astrochemistry, RATE12 release, as distributed in
3D-PDR (McElroy et al. 2013, A&A 550, A36; https://umistdatabase.uk). Cite McElroy et al.
2013 and 3D-PDR. Only the REDUCED network (`species_reduced.d`, `rates_reduced.d`) is
compiled into MOCASSIN-PDR; the `full`, `medium` and `mynetwork` files are kept as 3D-PDR
distributes them and are not read.

Changed here, as recorded in `source/pdr/UPSTREAM.md`:
- `rates_reduced.d`: reaction 332, e⁻ + H₂⁺ → e⁻ + H + H⁺, appended (DEVLOG D-395),
  with the coefficient Cloudy's `mole_co_umisthack.dat` attributes to Janev et al. 1987;
- `rates_reduced.d`: reactions 94 and 95, C⁺ + OH, at the quantum statistical rate of Dagdigian 2019
  (J. Chem. Phys. 151, 054306), fitted and split 0.80/0.20 (DEVLOG D-489);
- `rates_reduced.d`: reactions 333, H₂ + e⁻ → H + H⁻, and 334, H⁻ + H → H₂ + e⁻, appended
  with coefficient 0: the level model's H⁻ route, set per cell in the 3D build (DEVLOG-H2 H-060);
- `species_reduced.d`: the H₂⁺ and CH₅⁺ entries (lines 4 and 6) exchanged so that the
  species order matches the generated `odes_reduced.c` (DEVLOG D-357).

## Coolant and line data (`*.dat`)

`12c.dat`, `12c+.dat`, `16o.dat`, `12co.dat` and the other molecule files are from the
Leiden Atomic and Molecular Database, LAMDA (Schöier et al. 2005, A&A 432, 369; van der
Tak et al. 2020, Atoms 8, 15; https://home.strw.leidenuniv.nl/~moldata/), as distributed
in 3D-PDR `fabcdc6`; the date they were taken from LAMDA is not recorded. Each file names
the sources of its collision rates; LAMDA asks users to cite those papers as well.

Changed here: in `12c.dat` and `16o.dat` the collision rates from the ¹D and ¹S levels to
the ³P term are split among the ³P_J levels by g_J/9 (DEVLOG D-285; `tools/d285_split_3p.py`),
marked in the files.

## Reactions of H₂ by level (`rates_h2_levels.d`)

Rate coefficients of six reactions of H₂ for each rovibrational level of X, read by the 3D build only (DEVLOG D-492;
the docs, "Reactions of H₂ by level"). The file's header gives the format. Its 151 lines cover:

- **C⁺ + H₂ → CH⁺ + H, every level.** Per-level totals of the statistical quantum state-to-state coefficients of
  González-Lezana et al. 2026 (Phys. Chem. Chem. Phys. 28, 4065). The tables are those of the supplementary
  information, Part A (`CP-028-D5CP04254B-s001.pdf`), at 50, 100, 500, 1000 and 1500 K.
  - For 31 initial levels (v = 0, J ≤ 13; v = 1, J ≤ 10; v = 2, J ≤ 5), the totals are summed here over the printed
    product rows and fitted with α (T/300)^β exp(−γ/T), within 3.4%.
  - Two tables lack one product row in the PDF: (1,3) lacks (2,5), about 1e-63, and (1,5) lacks (0,0), about 1.2%
    of its total.
  - Higher levels take the nearest computed level.
  - The totals are used as printed. With the C⁺ fine-structure factor applied again they would fall below Hierl
    et al. 1997's measurement and Sil et al. 2026's lumped rate (DEVLOG D-492).
- **O + H₂ → OH + H, every level.** Table 1 of Veselinova et al. 2021 (A&A 648, A76), as printed: v ≤ 7, J ≤ 10.
  It is transcribed in the tool and was checked row by row against the paper. Higher levels take the nearest.
- **OH + H₂ → H₂O + H, v ≥ 1.** The H₂(v = 1) coefficient of Agúndez et al. 2010 (ApJ 713, 662, Table 1).
- **C + H₂ → CH + H and CH + H₂ → CH₂ + H, v ≥ 1.** No data: the network row's own coefficient, with its threshold
  lowered by the level energy (lines of type `red`).
- **H⁺ + H₂ → H₂⁺ + H, every level** (type `cx`, DEVLOG-H2 H-060): by v from `h2/hplus_h2_cx.dat` (Savin et al.
  2004 for v = 0; Janev, Reiter & Samm 2003 for v ≥ 1), which hminus_mod reads.

Levels and reactions with no line keep the network's coefficient. The file is written by
`tools/d492_h2_level_rates.py` and must not be edited by hand. The supplement is not distributed here; to
regenerate the file:

    LC_ALL=C python -I tools/d492_h2_level_rates.py CP-028-D5CP04254B-s001.pdf > dataPDR/rates_h2_levels.d
    LC_ALL=C python -I tools/d492_h2_level_rates.py CP-028-D5CP04254B-s001.pdf --check

The tool needs numpy and `pdftotext` (poppler). The PDF used has md5 `ddf691392d1bd61c2c837f0b8ddb0d8d`, and the
file written from it has md5 `0e68891ebb89e738ae3e13ef263d2cf5`. Cite González-Lezana et al. 2026,
Veselinova et al. 2021 and Agúndez et al. 2010.

## CO shielding functions (`co_shield_visser2009.d`)

The ¹²CO shielding functions Θ of Visser, van Dishoeck & Black 2009 (A&A 503, 323), read by both builds (DEVLOG
D-494; the docs, "CO photodissociation"). The file holds the ¹²C¹⁶O block of the eight tables with ¹²C/¹³C = 69,
`shield.{03,30}.{5,20,50,100}.69-557-36.dat`: b(CO) = 0.3 and 3.0 km/s and T_ex(CO) = 5, 20, 50 and 100 K, each on
47 N(¹²CO) by 42 N(H₂) values, as printed. The tables include shielding by H at a fixed N(H) = 5e20 cm⁻² and
5.2e15 cm⁻² of H₂ in J = 4–7. The file is written by `tools/d494_co_shield_visser.py` from the authors' archive
and must not be edited by hand; to regenerate it:

    curl -L -o CO_shielding_functions.zip https://home.strw.leidenuniv.nl/~ewine/photo/data/CO_photodissociation/CO_shielding_functions.zip
    LC_ALL=C python -I tools/d494_co_shield_visser.py CO_shielding_functions.zip > dataPDR/co_shield_visser2009.d
    LC_ALL=C python -I tools/d494_co_shield_visser.py CO_shielding_functions.zip --check

The archive used has md5 `36f2829251adca598664fd88efc9c5fe`, and the file written from it has md5
`8217843f40334ad42e89e2df659ff410`. Cite Visser et al. 2009.
