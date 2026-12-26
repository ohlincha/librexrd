# Changes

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
