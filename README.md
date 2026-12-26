# LibreXRD

**Powder X-ray diffraction, analysis only.** It controls no instrument. It reads diffraction scans and says
which phases are there, how sure that is, and what to do next. It also reports the refined cells, crystallite
sizes and strain, and layer spacings.

**Latest release: [0.2.1](https://github.com/ohlincha/librexrd/releases/latest)** (December 2026): minor phases beside a phase of many lines are named correctly much more often. [All versions](CHANGELOG.md)

![LibreXRD on its calculated example scan](docs/screenshot.png)

The screenshot shows the calculated example (Help ▸ Open example scan).

## What it reads

- Scans: .brml, .raw (RAW1.01 and RAW4), .xrdml, and two-column text (.xy, .csv, .txt).
- References:
  - A search of the Crystallography Open Database (COD) in the program: by formula, elements or name; the structures
    picked become references.
  - CIFs: your own, or from other sources.
  - Reference cards: ICDD PDF cards exported as text or CSV, AMCSD .dif files, or any list of d (or 2θ) and
    intensity.
  - Common standard phases are built in, from the Crystallography Open Database (CC0).
  - Your own library: a folder `LibreXRD/phases` in your data folder (Linux `~/.local/share`, Windows `%LOCALAPPDATA%`,
    macOS `~/Library/Application Support`) with CIFs and an `index.csv` (`file,name,note`) is part of the list at every start.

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
See [AGENTS.md](AGENTS.md).
