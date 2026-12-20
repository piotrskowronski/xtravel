# Journal

Dated log of work and findings, newest first.

## 2026-12-20 — M0.4 deck reader

**Deck reader.** `xtravel/deck.py` ports `RMCOMMENTS`, `CHKCARD` and `ESETUP` rule for rule.
It covers comments (`C`/`REM` lines, `( … )`), `"labels"`, `'file names'` turned into 3-digit file
numbers, cards spanning several lines, text after `;` ignored, `SENTINEL`, and Fortran `NINT`. Unit
conversions are implemented for cards 3, 5, 7, 13, 15, 16, 20–24, 32–34 and 36–39; any other card
type raises `NotImplementedError`. Constants come from `xtravel/constants.py`, which
`tools/gen_constants.py` generates verbatim from `Params.f90` (e.g. the truncated `DEGREE`).

**Validated against TRAVEL itself.** Patch `0002-xtravel-dump-deck-data.patch` (build
`3c720ad+dump`) writes TRAVEL's `DATA` array to `DECKDATA.BIN` after `READDECK`. With
`XTRAVEL_DUMP=DECKONLY` it stops there (0.06 s). `tools/m0_deck_parser.py` compared all 299
`*.txt`/`*.in` files in the TRAVEL tests, the LINAC4 repository and the LINAC3 model:
- **31 decks bit-identical**, including Linac4 DTL/DTL2015, CCDTL, PIMS, chopper-off, the e2e
  references and LINAC3 `mebt29.in`;
- **47 partial**: the ported cards are bit-identical; the transfer lines need cards 4, 17, 70, 90/91,
  and the MEBT measurement decks need 82;
- **17 refused by both** for the same reason;
- **204 refused by TRAVEL only**: not decks (field maps, tables, readmes);
- **0 mismatches.**

Report: `validation/m0_deck_parser/report.md`. The tests in `tests/test_deck.py` check the
tokenizer, error cases, every conversion, and bit equality with TRAVEL on a synthetic deck and the DTL.

## 2026-12-20 (evening) — deck reader; session hand-over

**Deck reader (M0.4, in progress).** `xtravel/deck.py` translates `RdDeck.f90` (comments, labels,
file names, `NU` lengths, `ESETUP` unit conversions) for cards 3, 5, 7, 13, 15, 16, 20–24,
32–34, 36–39. `xtravel/constants.py` is generated from `Params.f90` by `tools/gen_constants.py`.
Validation: patch `0002` (build `3c720ad+dump`) makes TRAVEL write its parsed `DATA` array to
`DECKDATA.BIN` and stop when `XTRAVEL_DUMP=DECKONLY`; `xtravel.fortran.fortran_deck_data()` reads it.
`tools/deck_compare_all.py` runs all LINAC4/LINAC3 decks (about 10 min):

- 17 decks **bit-identical** (DTL test deck, LINAC3 `mebt29.in`, L4T/e2e references, benches,
  `chopperoff`), 0 with differences.
- 48 skipped: card types not yet ported (4, 17, 46, 54, 82, ...), as planned.
- 61 "Fortran did not dump": mostly not decks (readme, sample lists) or decks TRAVEL itself
  rejects; to triage.
- 12 Python errors: labels over 32 characters (TRAVEL's limit, but check what it does),
  and decks with words like `FREQ`/`DRIFT` (probably variable or keyword syntax that RdDeck
  handles elsewhere); to investigate.

**Next step:** triage the 12 Python errors and 61 non-dumps, then add `tests/test_deck.py`
(per-card unit tests and the DTL/mebt29 bit-identity check), then M0.5 coordinate conversion.

## 2026-12-20 — M0 started

**Repository.** Pushed to `git@github.com:piotrskowronski/xtravel.git` (`main`). GitHub's initial commit
(README, Python `.gitignore`, GPL-3.0 LICENSE) was merged in; the licence is Apache-2.0 (D11).
`.gitattributes` keeps `*.patch` byte-exact, because TRAVEL sources use CRLF and `core.autocrlf=input`.

**Package skeleton (M0.1).** Created `xtravel` with `pyproject.toml`, an xobjects entry point
(`include = "xtravel"`, as xcoll does) and `tests/`. It is installed in editable mode into
`~/.local` (`pip install --user --no-build-isolation --no-deps -e .`). License: Apache-2.0, the
same as the rest of xsuite, which the planned inclusion in the meta-package requires.

**Fortran reference build (M0.2).** Added `reference/build_travel.sh <commit>`. It exports `src/`
at that commit from `~/cern/travel` with `git archive` (never building in the working tree), and
deletes the `.o`, `.mod` and `travel` files that are committed in that repo. It builds with the
repo's Makefile and writes `build_info.txt` (commit, compiler, flags, sha256). Optional patches
are applied with `PATCHES=… SUFFIX=…`.

- `d501fb6` (code received from JBL) and `3c720ad` (HEAD) both compile with gfortran 16.2.1.
- `d501fb6` crashes with SIGSEGV when it writes a beam file (`DATWRITE`, reached from card 37 at
  `RayRun.f90:2211`). Cause: `MERGE(IN_P0, P0, PRESENT(IN_P0))` references an absent optional
  argument, which is invalid Fortran; see `travel_quirks.md` Q4. The fix, from HEAD, is kept as
  `reference/patches/0001-Output_mod-replace-MERGE-of-OPTIONAL-args.patch`.
- **Result:** `d501fb6+outfix` and HEAD give **bit-identical particle data** in both output beams
  of the full Linac4 DTL deck (89 203 particles, space charge on), and identical
  `AvgOut`/`RMSOut`/`DEADRAY`. Only timestamps differ. The debug instrumentation added to `src/`
  does not change the physics. Report: `validation/m0_reference_identity/report.md`, regenerated
  by `tools/m0_reference_identity.py`. Run time: about 60 s per run.
- **Reference executable from now on:** the HEAD build `3c720ad`. It has the crash fix and the
  `--debug` per-element dumps.

**Run wrapper.** `xtravel.fortran.run_travel()` runs each case in its own directory, because
TRAVEL cannot take paths in file names. It runs `travel BEAM_IN.DAT DECK.TXT BEAMT.DAT` and
collects every file TRAVEL created.

**Beam I/O (part of M0.4).** `xtravel.io.read_dat`/`write_dat` implement the `DATWRITE` stream
layout. Writing back `DTL_IN.DAT` reproduces the file byte for byte. The reader also reads the
LINAC4 repository beams and LINAC3 `RFQ_out29.dat` (Pb29+, 101.28 MHz, mass 193.752 GeV).
**Open:** `Repository_al_oct2012/3.chopper/chop_in.DAT` has a different layout (72 bytes per
particle, no per-particle markers, 8 extra header bytes). Handle it when M3 reaches the MEBT.

**Next in M0:** deck parser with `RdDeck` unit conversions; coordinate conversion and the
round-trip precision study; comparison library and report generator; full-precision dump after
every element and SC step.
