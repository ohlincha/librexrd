# LibreXRD for scripts and AI agents

`librexrd-cli` analyses files without a window (`librexrd-cli` alone lists the options). The open window is driven with
`librexrd-cli --remote COMMAND [arguments]`.

The window listens on a local socket (same user, same computer only). Every button, menu entry, box and table has its command, and what a
command does is seen in the window. Answers are JSON: `"ok":true` with the result, or `"ok":false` with `error` and, where there is a
question, `choices`. Exit code: 0 done, 1 refused, 2 no window. The window opened first has the socket.
`LIBREXRD_REMOTE` sets another socket name for both.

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

- "Peak intensity explained" is a share of peak areas, not an amount.
- Amounts (wt% and mol% of formula units per phase, at.% per element, 1 σ) are in `state` under `amounts`, in `table` on the page Phases, and in
  `librexrd-cli --json SCAN`. They are of the crystalline phases found; amorphous material is not included. Read `verdict` and `reasons` first.
- A size with ≥ is a lower limit. "Not found" does not exclude an amount below the detection limit.
- The commands are listed once, in `src/gui/remote.cpp`. A new control needs its `commands` property; the test `window-remote` fails without it.
