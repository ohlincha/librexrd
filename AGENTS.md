# LibreXRD for scripts and AI agents

`librexrd-cli` analyses files without a window (`librexrd-cli` alone lists the options). The open window is driven with
`librexrd-cli --remote COMMAND [arguments]`.

The window listens from the start on a local socket of this user (same computer only): in a private folder of the user on Linux and
macOS (`$XDG_RUNTIME_DIR/librexrd-UID/remote`, or under the temporary folder), a pipe for this user only on Windows. Every button, menu entry, box and table has its command, and what a
command does is seen in the window. Answers are JSON: `"ok":true` with the result, or `"ok":false` with `error` and, where there is a
question, `choices`. Exit code: 0 done, 1 refused, 2 no window. Only the window opened first listens (one per user); a second one says so in
its status line. `LIBREXRD_REMOTE` sets another socket name for both. At most 8 connections at once; a command must arrive whole within 10 s.

    librexrd-cli --remote help                      # all commands, arguments, examples
    librexrd-cli --remote open scan.xy              # closes the scans open; "add" keeps them. Answers "busy"
    librexrd-cli --remote wait 300                  # answers when the analysis is done
    librexrd-cli --remote answers                   # result, phases, findings with what to do
    librexrd-cli --remote page "Cell and size"
    librexrd-cli --remote table                     # columns with their meaning, rows
    librexrd-cli --remote references add mine.cif
    librexrd-cli --remote search hematite           # a question: goes online only with --online
    librexrd-cli --remote width 0.06                # instrument peak width, FWHM in degrees 2theta
    librexrd-cli --remote save report.txt           # an existing file is a question: add --replace
    librexrd-cli --remote picture window.png
    librexrd-cli --remote tick off all; librexrd-cli --remote tick on 1   # page Phases: the phases Refine refines
    librexrd-cli --remote refine; librexrd-cli --remote wait; librexrd-cli --remote refinement
    librexrd-cli --remote quit                      # while work runs a question: wait, or quit --anyway

- A file is never written through a link; an existing one is a question (`--replace`), and a new one is never put over a file that
  appeared meanwhile. While `quit` closes the window every command but `state` and `help` answers `closing`; `state` says `quit` when
  the window did not close (a dialog was open).
- The Rietveld refinement has no stop and no settings in the window (it takes them from the scan and the ticked phases); the CLI
  `--rietveld` has `--cell-range`, `--grain`, `--mono`, `--texture`.

- "Peak intensity explained" is a share of peak areas, not an amount.
- Amounts (wt% and mol% of formula units per phase, at.% per element, 1 σ) are in `state` under `amounts`, in `table` on the page Phases, and in
  `librexrd-cli --json SCAN`. They are of the crystalline phases found; amorphous material is not included. Read `verdict` and `reasons` first.
- A size with ≥ is a lower limit. "Not found" does not exclude an amount below the detection limit.
- The commands are listed once, in `src/gui/remote.cpp`. A new control needs its `commands` property; the test `window-remote` fails without it.
