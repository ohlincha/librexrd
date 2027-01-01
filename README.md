# LibreXRD

**Powder X-ray diffraction, analysis only.** It controls no instrument. It reads diffraction scans and says
which phases are there, how sure that is, and what to do next. It also reports the refined cells, crystallite
sizes and strain, and layer spacings.

**Latest release: [0.3.3](https://github.com/ohlincha/librexrd/releases/latest)** (December 2026): phases judged on their strongest lines, limits when nothing is found, "if present, about x wt%", faster Rietveld (Rietveld 0.3.0). [All versions](CHANGELOG.md)

![LibreXRD on its calculated example scan](docs/screenshot.png)

The screenshot shows the calculated example (Help ▸ Open example scan).

## What it reads

- Scans: .brml, .raw (RAW1.01, RAW2 and RAW4), .xrdml, Philips .rd (V3RD), Sietronics .cpi, .xda, GSAS (constant steps), LHPM .dat, and two-column text (.xy, .csv, .txt).
- References:
  - A search of the Crystallography Open Database (COD) in the program: by formula, elements or name; the structures
    picked become references.
  - CIFs: your own, or from other sources.
  - Reference cards: ICDD PDF cards exported as text or CSV, AMCSD .dif files, or any list of d (or 2θ) and
    intensity.
  - Common standard phases are built in, from the Crystallography Open Database (CC0).
  - Your own library: a folder `LibreXRD/phases` in your data folder (Linux `~/.local/share`, Windows `%LOCALAPPDATA%`,
    macOS `~/Library/Application Support`) with CIFs and an `index.csv` (`file,name,note`) is part of the list at every start.

## Tested on weighed mixtures

The mixtures of the round robin of the IUCr Commission on Powder Diffraction, weighed corundum / fluorite / zincite, in wt%; ± is 1 σ. Sample 2 is corrected for the preferred orientation of brucite (flat plates: direction 001, r = 0.65). Sample 4 also has strong and weak absorbers side by side, and gets no amounts.

| Sample | Weighed | Found |
|---|---|---|
| 1a | 1.15 / 94.81 / 4.04 | not found (< 2.9) / 96.8 ± 1.0 / 3.2 ± 1.0 |
| 1b | 94.31 / 4.33 / 1.36 | 96.1 ± 1.1 / 3.0 ± 0.9 / 0.9 ± 0.4 |
| 1c | 5.04 / 1.36 / 93.59 | 4.0 ± 3.1 / 1.2 ± 0.7 / 94.8 ± 3.2 |
| 1d | 13.53 / 53.58 / 32.89 | 13.3 ± 1.9 / 53.8 ± 3.9 / 32.9 ± 3.5 |
| 1e | 55.12 / 29.62 / 15.25 | 57.8 ± 3.6 / 28.3 ± 3.2 / 13.9 ± 2.1 |
| 1f | 27.06 / 17.72 / 55.22 | 26.8 ± 2.9 / 16.6 ± 2.1 / 56.6 ± 3.3 |
| 1g | 31.37 / 34.42 / 34.21 | 31.4 ± 3.0 / 34.2 ± 3.2 / 34.4 ± 3.1 |
| 1h | 35.12 / 34.69 / 30.19 | 35.4 ± 4.2 / 34.3 ± 6.0 / 30.3 ± 3.8 |
| 3, crystalline part | 43.7 / 28.4 / 27.9 | 43.7 ± 3.6 / 27.7 ± 2.8 / 28.6 ± 3.6 |
| 2, with brucite | 21.27 / 22.53 / 19.94 / 36.26 | 20.5 ± 3.1 / 22.4 ± 3.5 / 19.4 ± 3.3 / 37.7 ± 7.3 ("Check first") |
| 4: corundum / magnetite / zircon | 50.46 / 19.64 / 29.90 | no amounts: line intensities too far from a powder's |

The participants of the round robin, on the same supplied scans (Madsen et al., J. Appl. Cryst. 34 (2001) 409–426, Table 4): their means lie within 2.1 wt% of the weighed values for samples 1a–1h, with standard deviations of 0.2–0.5 wt% for 1a and 1b and 0.4–6.4 wt% for 1c–1h. LibreXRD is within 2.7 wt% throughout: inside the usual spread for 1c–1h, but worse than most participants, who refined the whole pattern, for 1a and 1b, where it misses 1.15 wt% corundum.

Doubled or asymmetric lines are recognised as a second phase of the same structure type with another cell and get an amount of their own. `librexrd-cli --series` gives one row per scan,
`--limits NAME,...` an upper limit for each phase asked for.

A scan made with a variable (automatic) divergence slit is converted to a fixed slit (intensities divided by sin θ) when the .brml or .xrdml file states it; for other files use `librexrd-cli --variable-slit`. The conversion holds while the beam stays on the sample, not near the direct beam (2θ below about 5°).

Preferred orientation (March–Dollase) was tested on 500 calculated mixtures of 2 to 4 phases, one of them oriented (r 0.3 to 2), the direction not given to the program. Amounts are given for 333 of them (203 without the correction), with a median error of 2.5 wt%, and below 7.8 wt% for nine amounts of ten; 82 % lie within 1 σ and 98 % within 2 σ. In 14 mixtures one amount is wrong by more than 2 σ. None of the amounts given for 200 mixtures without orientation is changed by the correction.

Weighed values and scans: Madsen, Scarlett, Cranswick & Lwin, J. Appl. Cryst. 34 (2001) 409–426; Scarlett et al., J. Appl. Cryst. 35 (2002) 383–400.

## Rietveld refinement

**Refine ticked phases** (top right, page Phases) fits the whole scan with the patterns calculated from the crystal structures of the
ticked phases and gives wt% (Hill & Howard) and mol% with ±, cells with ±, Rwp, Rexp and the goodness of fit, and warnings in words,
each with what to do. Nothing has to be set: scales, background, cells, zero error, sample displacement and peak widths are refined in
a fixed order. Amounts are corrected for microabsorption (Brindley, grains of 5 µm). A phase that was not ticked but whose lines
stand in the difference curve is named: tick it and refine again. ± (1 σ) is the counting statistics (corrected for correlated
residuals) together with 0.5 wt% for grain size, microabsorption, structure files and weighing; a phase not refined, strong texture and
amorphous material are not in it. Every phase needs a CIF with atoms; reference cards cannot be refined.

On the weighed mixtures 1a–1h of the IUCr CPD round robin (24 amounts), with the built-in structures: rms error 0.53 wt% (largest
1.28) for the refinement, 0.92 wt% (largest 1.99) for the peak-area amounts, against 1.09 wt% for the peak-area amounts of 0.2.3.
With the structures supplied with the round robin the refinement gives 0.45 wt%. Details: `docs/rietveld.md`.

    librexrd-cli --rietveld [--library] [--cif FILE]... [--grain UM] [--json] SCAN

## What it reports

- **Phases.** Each reference gets a verdict: present, possible, not needed or absent. The verdict comes from
  three things:
  - how often its lines fall on peaks compared with chance;
  - how much of its intensity is found;
  - whether the observed intensities agree with the calculated ones.

  Phases that only coincide with lines of a phase already found are called "not needed".
- **Amounts.** Weight % of each phase found and atomic % of each element, with ±, a verdict and, for phases not found, an
  upper limit. Semi-quantitative, and of the crystalline phases found only: amorphous material is not included.
  Tested on calculated mixtures, not yet on weighed ones.
- **Peaks.** Positions, d-spacings and widths from pseudo-Voigt Kα1 + Kα2 fits, and the phase line(s) each
  peak belongs to.
- **Cell and size.** The cell of each phase, refined on its own lines, with errors. Scherrer and
  Williamson–Hall sizes come from lines that no other phase shares. Without the instrument width, sizes are
  lower limits and there is no Williamson–Hall result.
- **Layer spacing.** 00l series (clays, graphite), with d001 and whether the series is rational.
- **Findings,** each with what to do:
  - peaks no phase explains (red in the plot);
  - Cu Kβ or W lines;
  - texture;
  - amorphous humps;
  - weak or coarse scans;
  - sizes too large to measure.

The methods and references are in Help ▸ Methods and references.

## Use

Open scans or a folder, or drag them onto the window. Add your own references with **Add…** and enter the
instrument width if you know it. The window has five modes: Phases, Peaks, Cell and size, Layer spacing, and
Compare scans. File ▸ Save report writes the results as text.

On the command line:

    librexrd-cli --report [--library] [--cif FILE]... [--inst FWHM] SCAN...
    librexrd-cli --json SCAN...       # amounts for another program
    librexrd-cli --peaks SCAN...
    librexrd-cli --rietveld --library SCAN   # whole-pattern refinement
    librexrd-cli --remote COMMAND     # drives the open window
    librexrd-cli --report --example

## Build

C++17 and Qt 6:

    cmake -B build -G Ninja && cmake --build build
    ctest --test-dir build      # synthetic tests

Status: tested on synthetic patterns and measured scans. The ICDD card reader has not yet been tried on real ICDD
exports.

C. André Ohlin, Umeå University.

## Driven from outside

Everything the window can do has a command, for scripts and AI agents: `librexrd-cli --remote help` lists them, answers are JSON.
The window listens from the start, only for the same user on the same computer; the window opened first takes the commands.
See [AGENTS.md](AGENTS.md).
