# Changes

## 0.3.7 (2 January 2027)

- Command line: `--inst`, `--grain`, `--cell-range` and `--mono` take a point or one comma as the decimal sign
  (`--inst 0,05`). A value that is not a number (`1,234.5`, `1,2,3`, a word), out of range or missing stops with a
  message naming the option (exit 2), before anything is printed. Before, it was read as 0 and the analysis went on.
  All options are checked before any file is read: an option without its value (also when the next word is another
  option) or an empty one, a number option or `--monochromator` given twice, an unknown `--monochromator`, an unknown
  option (e.g. `--grains`), `--cell-range`, `--mono` or `--texture` without `--rietveld`, `--csv` without `--series`
  stops with exit 2, the option named. `--limits` takes semicolons as well as commas (`Quartz;Calcite`).

## 0.3.6 (2 January 2027)

- Amounts from peak areas allow for a crystal monochromator when the file says one is fitted (.xrdml, .brml, LHPM): the
  calculated intensities get its polarisation (graphite, 2θm = 26.6° for Cu). The amounts say when it was used, and when the file
  does not say. New setting Monochromator (as the file says, fitted, none), also `--monochromator` and the remote command
  `monochromator`. Amounts of scans with a monochromator change by up to a few wt%; files without one are unchanged.
- The Rietveld refinement follows the same setting (it took a monochromator only from `--mono` before) and says so with its
  amounts; `--mono 2THETA` still sets another crystal on the command line.
- Cell and size, Peaks: the sizes' basis ("K = 1.0, integral breadth") stands once above the table, so the columns keep their
  width on smaller screens; the report and exports still give it beside every size.

## 0.3.5 (1 January 2027)

- Crystallite sizes use the Scherrer constant K = 1.0 with the integral breadth (Scherrer and Williamson–Hall). 0.9 belongs to the
  width at half height; with the integral breadth, which LibreXRD measures, it made sizes 10 % too small. Sizes from 0.3.4 and
  earlier: multiply by 1.11 to compare. Every size is shown with "K = 1.0, integral breadth" (window, report, command line).

## 0.3.4 (1 January 2027)

- Driven from outside as LibreMaterials: the socket lies in a private folder of the user, only the first window listens, files are
  never written through links or over files that appeared meanwhile, `quit` asks while work is under way; new commands `tick`
  (phases to refine) and `refinement found|result|details`.
- Phases without a crystal structure (cards) have no tick box, in the window as with `tick`. Refine with nothing ticked removes
  the earlier result instead of leaving it beside the request.

## 0.3.3 (28 December 2026)

- A possible phase whose lines found would give more than its missing lines allow no longer shows the limit as its amount
  "if present": the report says that the lines found and those missing do not fit together.
- When none of the references is found, the upper limit of a reference no longer gives the phase not in the library the peak
  area that the reference itself may have under its own lines (the limit was a little too low), and it allows for moderate
  texture as the limits beside phases found do.
- Rietveld refinement several times faster on large cells with broad lines (a minute became a few seconds): the derivatives
  and the damped tries run in parallel threads, with the same results.
- A phase with many weak calculated lines whose strongest lines are all found, every strong line among them, stayed
  "possible" (for example on a broad hump), because the weak lines it cannot show counted against it. It is now also judged
  on its strongest lines alone, down to the weakest line it needs, and the report says so. Every one of those lines must be
  found, lines of equal intensity are taken together, and the chance is corrected for the choice of cut.
- When none of the references is found, the report says plainly that the peaks belong to a phase not in the library, and
  still gives upper limits for the references: measured against the peaks taken as a phase that scatters as strongly per
  gram as each reference, which the report and the JSON (`limits_basis`) state.
- A possible phase now gets "if present, about x wt%" from its lines found, marked as not confirmed, in the report and in
  the JSON (`if_present_wt_percent`; `wt_percent` stays empty). It is never above its upper limit.

## 0.3.2 (28 December 2026)

- Rietveld: a fit that has stopped improving is now called settled. The test was an absolute drop of χ² by 0.05, which scans
  with thousands of points almost never met, so most real refinements said "did not settle" although the values no longer
  changed. It is now relative to the misfit per point (χ²/(N − P)), with the old value as a floor, and a fit whose χ² no longer
  falls over three iterations counts as settled when the undamped step also promises little (within ten times that). The
  refined values are the same.
- Rietveld: a cell may move 1.5 % from its structure file (was 3 %; angles 1.5°); `--cell-range PCT` allows up to 3 %. A main
  phase (a quarter or more of the weight) held at that limit is allowed 3 % by itself. A cell held at its limit is warned of
  (`cell-limit`): cells of minor phases no longer drift into impossible values on the lines of other phases. The range is
  measured from the structure file, also when the refinement starts from the cell the phase search has already moved.
- Rietveld: when zero error and sample displacement mirror each other (correlation above 0.95 and one at its limit, or both
  large and opposite), the displacement is held at 0 and the warning `zero-displacement` says so. The two always correlate
  strongly, so the correlation alone is not the test.
- Two lines closer together than the peak search can tell apart (a minor phase's line beside another phase's, or two phases
  of nearly the same cell) came out as one wide peak, so the minor phase was missed. A peak much wider than its neighbours is
  now fitted again as two lines of their width, and split when that describes it clearly better than one broad line.
- A phase so strongly textured that the texture correction reaches its limit, or changes its share more than threefold,
  gets no amount: from such a scan neither peak areas nor a Rietveld refinement give a reliable one (rolled foils, flakes
  lying flat). The report says so and what to do.
- Rietveld: when the fit without preferred orientation is poor (GOF above 3), it is refined again with it and the better
  fit kept, with a warning, when it settles and its parameters are determined. Textured foils and flakes no longer give
  amounts far from those of the phase search.
- A rolled metal foil whose lines of two or more kinds are many times too strong (aluminium: 220 and 311 a hundred times
  111 and 200) was only "possible". It is now recognised by the positions of its lines alone (four or more, all but one
  weak line found, by chance less than once in 10 000), and the report says that no amounts can be had beside a foil.
  The Rietveld refinement gives none beside it either, nor when a texture parameter ends at its limit (`texture-limit`).
- A phase with no line of its own is pointed to the Rietveld refinement, which uses the overlapped lines too.
- A phase that is both built in and in your own folder (or given with `--cif`) is listed once, as your file (same crystal
  system and symmetry, cell within 1 %, the same atoms per cell and the same calculated lines; a structure with vacancies or
  moved atoms is kept beside the built-in one).
- `--library` given twice loads the library once.
- Known limits are listed in `docs/rietveld.md`.

## 0.3.1 (28 December 2026)

- Built-in β-Ni(OH)₂ now from COD 9011314 (Ramesh et al. 2006); the former entry was a copy from a licensed database.

## 0.3.0 (28 December 2026)

- **Rietveld refinement.** In the window: page Phases, **Refine ticked phases** (top right, with the run controls) refines the ticked
  phases over the whole scan; tabs Refinement (wt% and mol% with ±, cells, the fit in one sentence, warnings) and Refinement details
  (R values, steps, parameters); the fit and the difference curve in the plot; the Summary then shows the refined amounts (the
  peak-area ones under Details). A phase not ticked whose lines stand in the difference curve is named, with "tick it and refine
  again". Command line: `librexrd-cli --rietveld SCAN [--library] [--cif FILE]... [--json]`. Amounts by Hill & Howard, corrected for
  microabsorption (Brindley, grains of 5 µm; `--grain UM`, 0: off). ± (1 σ) is the statistical ESD (corrected for correlated
  residuals) together with 0.5 wt% for grain size, microabsorption, structure files and weighing. Help ▸ Instructions, Refinement
  (Rietveld); `docs/rietveld.md`. Several scans with `--json`: one document, `{"program", "content", "format", "scans": [{"scan", ...}]}`
  (one scan: the refinement object alone). Warnings carry stable ids. A fit whose parameters depend on each other gives no ± and
  names the phases; a step that does not converge is said so. A phase detected with an uncertain amount is reported as
  detected with its amount and ±. mol% without a formula uses the formula unit of the atom list.
- **Tested on the weighed IUCr CPD round-robin mixtures 1a–1h** (corundum, fluorite, zincite; 24 amounts), built-in structures:
  Rietveld rms error 0.53 wt%, peak-area amounts rms 0.92 wt%; LibreXRD 0.2.3 gave 1.09 wt%. With the structures supplied with the
  round robin the refinement gives 0.45 wt%.
- Peak-area amounts: a line without a peak counts the rise of the scan in its limit; the limit uses the local peak width; weak
  lines get the shape of their strong neighbours.
- Built-in structures: Cu, Ni, CeO₂, NaCl, LaB₆, anatase, goethite, hematite and quartz now come from COD entries with thermal
  parameters (sources in `resources/phases/README.md`); the refinement no longer has to assume B = 0.5 Å² for them. Still without
  thermal parameters (no suitable COD entry): Al, Fe, NaF, LiF, LiOH, Co₃O₄, AlF₃.

## 0.2.3 (27 December 2026)

- **A second phase of the same structure type with another cell** (a solid solution in two compositions) is found from doubled or asymmetric lines, named with its
  cell, and given an amount of its own; when its share is not fixed, no amounts are given. Before, such a sample was called 100 % of the main phase. Not
  separable: cells that move the lines by less than about a fifth of their width. Beside other phases it is named only on clear evidence.
- "100 %" is no longer given when more than 5 % of the peak intensity lies where the only phase has no line; above 1 % the share is stated.
- Upper limits ("below x") are safe: they allow for texture (plates and needles), a cell up to 0.5 % from the reference, shoulders within three
  widths of a strong line and a phase of the same structure type at the displacement of the phase found. In calculated mixtures the true amount
  lay above the limit in 6 % of the cases before, now in 0.5 %; with textured minor phases (r 0.2 to 0.5) in 0.4 % (1.7 % before the texture
  allowance), with minor phases 3 to 10 times broader in 3 % (8 % before). The limits are wider than before (median of free minor phases 4.8 to
  13 wt%). The background beside a line leaves out the lines of others. Each limit says what it holds for: lines at most twice as wide as those
  found, moderate texture. `--limits NAME,...` answers for each phase asked for, with its strongest absent line.
- Strong lines absent: the smallest line the search would find scales with the data (normalised and per-second scans) and uses the threshold of the search.
- `librexrd-cli --series [--csv|--json] SCAN...` and File > Table of all scans: amounts, cells, unexplained share, phases new against the first scan.
- JSON: answers to the phases asked for, cells with errors, second cells, unexplained intensity and whether it could hide a phase.
- **Variable (automatic) divergence slit:** read from .brml and .xrdml. Such a scan has every intensity multiplied by sin θ; it is now divided by it before any intensity is
  compared, and a note says so. Before, such scans were taken for preferred orientation and their amounts were wrong or withheld. **Look again at earlier results when the
  scan was made with a variable slit.** A .raw or two-column file does not state the slit: with `librexrd-cli --variable-slit` it is converted.
- The wavelength and the tube are read from every .brml (from most of them they were not: "The file gives no wavelength").
- A phase found by few of its lines while its strong lines are absent is no longer called Present; the absent lines are named.
- No "broad hump" note where the lines of the phases found are crowded.
- No content from the cell of a mixed phase when an oxide of one of its metals stands beside it: the cell then does not follow the composition.
- The JSON output states the slit mode.
- **Copper that is not there:** a phase was called Present on one peak at a weak line of its own and rises of the scan at others. It now needs a listed peak on
  one of its strong lines, or good odds with its strongest line under another phase's, or five lines. In 500 calculated scans the phases found are the same as in 0.2.2.
- **Preferred orientation:** when the lines of a phase do not have a powder's intensities and one direction explains it (March–Dollase), the amounts are corrected and
  marked "Check first". When several directions describe the lines equally well, the face of a plate or the axis of a needle is taken, and the ± covers the amounts of the others.
  In 500 calculated mixtures with an oriented phase, amounts are given for 333 (0.2.2: 203), 98 % of them within 2 σ.
- **No amounts when a phase's own lines are far stronger than its amount gives:** such an amount came out far too low.
- **One meaning for each number:** peak intensity where the phases found have no line, and peak intensity beyond what their amounts give at their lines, are now said apart.
- Weak lines of a very strong phase are no longer listed as peaks that no phase explains, if they are at most three times as strong as calculated; equivalent lines count together.
- **New files:** Siemens/Bruker RAW2 (one range), Philips .rd (V3RD), Sietronics .cpi, .xda, GSAS with constant steps, LHPM .dat. Cut or altered files are refused when the
  length or the number of counts does not fit. GSAS and LHPM files could be misread as two columns before: open them again.
- Tested on the weighed mixtures of the IUCr round robin: table in the README and in Help.

## 0.2.2 (26 December 2026)

- **Displaced samples:** a pure Si, CaF₂ or CeO₂ sample that sat too high or too low could be named as another of the three, or as two of them; so could Al and LiF, or
  NiO and LaB₆. The cell, the zero error, the displacement and the intensities now decide together. In 480 calculated scans of the three (lines moved by up to 0.23°)
  21 had a wrong name before, none now; with up to 0.35° and uneven intensities 68 before, none now.
- Where the scan cannot tell, both names are given ("Au or Ag", "Check first").
- The same beside one or two other phases: lines that another phase moves or widens are left out of this comparison. Where most lines are hidden, or the lines are too
  scattered for one phase, both phases are kept as before.
- **Refined cells** allow for the displacement: the typical error in these scans fell from 0.03 % to 0.01 %.
- **The ± of a cell** now counts a displacement that cannot be seen or fitted, a zero error up to 0.15° and a small number of lines. In 800 calculated scans (cubic,
  tetragonal and hexagonal, to 62°, 90° or 130°) 97 % of the cells were within 2 σ. It is often larger than before, and right: the earlier one was much too small.
- **A cell from very few lines** (one more than it has parameters: two for a cubic phase, three for a tetragonal or hexagonal one, four for an orthorhombic one): the
  offset of the lines was taken for a zero error, so another cell than the reference's was hardly seen. In calculated examples (cells up to 1 % larger, displaced by
  up to 0.3°) the mean error fell from 0.20 % to 0.05 % for cubic, tetragonal and hexagonal phases and from 0.41 % to 0.25 % for orthorhombic ones; 93 to 97 % are within 2 σ.
- A fit that ended exactly at no zero error or no displacement could be taken for one that had not settled, and its cell or its ± was then the poorer one.
- **Look again at earlier results** where one of these was named and the lines had an offset above about 0.1°, and at cells refined from such scans.

## 0.2.1 (26 December 2026)

- **Minor phases beside a phase of many lines:** the wrong one was often named (quartz instead of graphite), in 0.2.0 and in earlier versions. They are now judged on
  the peaks that the clear phase leaves over, at its line offset. In 800 calculated mixtures a wrong phase was Present in 1.0 % of the scans (0.2.0: about 9 %, in other mixtures).
- **Look again at earlier results** where a phase of many lines dominates and quartz, graphite, LiF, CaF₂ or CeO₂ was named beside it on a few lines, or where graphite
  was missing; and at the weight % of these scans from 0.2.0. Open the scan again: nothing has to be measured again.
- Weak lines of a minor phase are measured where they must be, also when the peak search does not find them.
- One peak is never counted twice for the same phase.
- A minor phase is also found when a strong line of it lies on the flank of the clear phase's, or when texture takes its second line and five others are clear.
- One peak of its own: Possible, with the names of all references that fit it, best first.
- Silicon and fluorite are told apart by their cells when no other phase shows the line offset, also when the wrong one finds a larger share of its lines.
- **Amounts:** a small phase with one usable line, or with uneven ones, no longer costs the amounts of the whole scan. Its own amount is marked, with a ± of at
  least 40 %; no amounts only when it could be more than 20 wt%. In 800 calculated mixtures 11 % of the scans had no amounts, and 98 % of the amounts were within 2 σ.
- "A or B" also when only one phase is found, and when two references have the same elements in other proportions.
- A reference card without atoms: the window says that its absorption is unknown.
- Upper limits: lines closer than a peak width count together, and fewer phases are "not decidable".

## 0.2.0 (26 December 2026)

- **Amounts:** weight % and mol% (formula units) of each phase found and atomic % of each element, with ±, a verdict and what to do. On the Phases page, in the
  Summary, the report, `--json` and `--remote`. Of the crystalline phases found: amorphous material is not included.
- Phases not found: an upper limit in wt%, where the scan allows one.
- The example scan is calculated from corundum 80, quartz 14 and silicon 6 wt%.
- Tested on calculated mixtures, not yet on weighed ones.
- Lists use the same font as the rest of the window.
- A phase that fits only with a line offset of its own, which the other phases of the scan do not show, is no longer called possible.

## 0.1.6 (26 December 2026)

- **Corrected:** silicon could be named fluorite (CaF₂), whose cell is nearly the same. When two phases fit the same peaks, the one that
  sits where the other phases of the scan sit is named, and the other is listed as "not decidable".
- The built-in structures are common standards, and so is the example scan (corundum, quartz, silicon).
- Your own library: a folder `LibreXRD/phases` with CIFs and an `index.csv` is read at every start, also with solid solutions between two
  of its structures. See the README.

## 0.1.5 (26 December 2026)

- The open window can be driven from the command line: `librexrd-cli --remote help`, see AGENTS.md.
- Texts: every number says what it is, of what and in which unit. The result line gives the share of the peak intensity that the
  phases found explain; "Absent" is now "Not found", "Not needed" is "Not decidable". Every table column explains itself on hover.
- Column titles changed; order of columns and numbers did not. No calculation changed.
- The database list names the cell axes.

## 0.1.4

- More built-in phases;
  peaks that no phase explains are marked in the plot.
