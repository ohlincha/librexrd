# Changes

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
