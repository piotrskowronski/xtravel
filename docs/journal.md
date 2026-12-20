# Journal

Dated log of work and findings, newest first.

## 2026-12-20 — M0 started

**Repository.** Pushed to `git@github.com:piotrskowronski/xtravel.git` (`main`). GitHub's initial commit
(README, Python `.gitignore`, GPL-3.0 LICENSE) was merged in; the licence is Apache-2.0 (D11).
`.gitattributes` keeps `*.patch` byte-exact, because TRAVEL sources use CRLF and `core.autocrlf=input`.

**Package skeleton (M0.1).** Created `xtravel` with `pyproject.toml`, an xobjects entry point
(`include = "xtravel"`, as xcoll does) and `tests/`. It is installed in editable mode into
`~/.local` (`pip install --user --no-build-isolation --no-deps -e .`). License: Apache-2.0, the
same as the rest of xsuite, which the planned inclusion in the meta-package requires. The git
repo is initialised; nothing is committed yet.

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
