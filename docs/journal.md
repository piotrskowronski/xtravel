# Journal

Dated log of work and findings, newest first.

## 2026-12-21 - D14: combined tolerance for space charge

User agreed to change D10 for space charge and asked for an OR condition: relative or absolute
difference small. Implemented in `xtravel.compare` as per-particle-coordinate
`min(rel / rtol, |diff| / (atol * rms)) <= 1` ("excess"), counted as `n_out`; defaults
`RTOL = 1e-12`, `ATOL = 1e-11` (x rms); `compare_runs(..., rtol, atol)`, `passes(combined=True)`,
excess figure and table columns in the report. `tolerance_floor()` (streamed) measures the
tolerance a perturbed run needs; `tools/m0_compare.py` appends that calibration to the 1-ULP report.
First DTL cell: floor = rtol 1e-13 with atol 5.02e-12, or atol 1e-13 with rtol 3.46e-11; the 1-ULP
run PASSES the defaults with worst excess 0.50 (dp in the quadrupole SC steps). D14 recorded, plan
criteria 1f/1g updated, and the 1-ULP findings written up for the talk in `presentation_notes.md`
(user asked to keep that knowledge for the presentations). 9 compare tests (new: OR logic).

**Next:** M1 test 1a, `DriftTrv`. Later, for the talk: 1-ULP sensitivity on the full DTL (use
`XTRAVEL_DUMP_CARDS` or SC-off snapshots to keep the dump size down).

## 2026-12-21 - M0.6 comparison library and report generator

**Library** `xtravel/compare.py`, on TRAVEL-unit `cord` arrays (row i = same particle on both
sides; TRAVEL dumps directly, xsuite via `beam_from_particles`):
- exact ULP distance (`ulp_distance`: ordered-integer keys in uint64, no overflow; +0/-0 = 1 ULP;
  NaN = max), relative difference, ULP histogram (0, 1, 2, 3-4, 5-8, ... powers of 2);
- per snapshot and coordinate: max ULP, max abs, max rel, **max |difference| / rms** (`max_norm`),
  bit-identical fraction, worst particle; loss set (lost only in ref / only in test / different
  card); ULP of P0, RFPHI, WC; centroids, rms, rms emittances (x, y, z = phi/dp);
- `compare_runs` pairs snapshots by (card, kind, SC step), lists missing ones, and keeps only one
  pair in memory; `passes(max_ulp=, max_rel=, max_norm=)` (missing snapshots or loss-set
  differences always fail);
- `write_report`: `report.md`, `steps.csv` (one row per snapshot), and PNGs (max ULP and max
  |diff|/rms by snapshot per coordinate, moments by plane, ULP histogram of the last snapshot).
  matplotlib is an optional extra (`tests`, `reports`).
`tests/test_compare.py`: 8 tests with known answers (nextafter steps, sign crossing, extremes,
located perturbation, loss sets, analytic emittances, pairing and criteria, report files).

**Validation on TRAVEL** (`tools/m0_compare.py`, first DTL cell, 89 204 particles, SC on, 53 snapshots):
- `docs/validation/m0_compare_determinism/`: two identical runs agree to **0 ULP at every snapshot**
  (PASS max_ulp = 0).
- `docs/validation/m0_compare_1ulp/`: input x of every particle +1 ULP. The difference spreads to all
  six coordinates at the **first SC kick** (the mesh couples every particle). Per particle it reaches
  1.3e6 ULP and relative 2.3e-10, but the max absolute difference is 4e-18 m in x: the large
  per-particle numbers come from coordinates near zero. At the scale of the beam (|diff| / rms) it
  stays <= 5e-12 over the cell (2e-13 at the end); rms sizes stay bit-identical, emittances within
  1e-15.

**Question for the user (D10):** D10 sets "<= 1e-13 relative" for space charge. Per particle that
cannot be met even by TRAVEL against a 1-ULP change of its own input (2.3e-10). Proposal: express
the SC criterion as max |difference| / rms (TRAVEL's own 1-ULP noise floor here: 5e-12), e.g.
<= 1e-11 on one cell, plus moments within 1e-13. Not changed until confirmed.

**State:** M0 complete (M0.1-M0.6). **Next:** M1 test 1a, `DriftTrv` (card 3) in the TRAVEL frame,
NS = 1 and 4, compared with `compare_runs` against TRAVEL dumps (criterion 0 ULP). Open: Fedora
fingerprints; D10 SC metric.

## 2026-12-21 - M0.2 remainder: full-precision tracking dumps (D13)

**Patch 0003** (`reference/patches/0003-xtravel-dump-tracking.patch`, CRLF kept): module
`XTRAVELDUMP_MOD` at the top of `Spacecharges_mod.f90` (compiled after `Beam_mod`, before `RayRun`;
no Makefile change). Hooks: `RayRun` before the element loop (initial beam) and at the end of every
loop pass (after every card, next to `WRITEDEBUGFILE`; the loop has no `CYCLE`), and `SPACECHARGES`
just before and just after the kick (covers drift, quad, fringe, bend, ... in one place).
File `TRACKDUMP.BIN`: header `XTRDUMP1`, version, 9 scalars, 9 coordinates; per record kind, seq,
NCARD, NTYPE, SC step in the card, NORAYS, NGOOD, then P0 PHI0 RFPHI WC FREQ MASS CHARGE TIME TOTLEN
and `CORD(1:9,1:NORAYS)` as real*8, all rows (dead ones keep `CORD(7)` = card of loss).
Opt-in: `XTRAVEL_DUMP` containing `ELEM` and/or `SC`; `XTRAVEL_DUMP_CARDS=first:last`.
`d452ecc+dump` is now built with 0002 + 0003 (README). Reader: `xtravel.fortran.read_trackdump`
(memory-mapped).

**Checked (full DTL deck, gfortran 11.5):** plain `d452ecc`, `+dump` with dumps off, and `+dump` with
`ELEM,SC` on cards 440-469 give bit-identical `BEAMT.DAT`, `CCDTL_in.dat` and byte-identical
`AvgOut`/`RMSOut`/`DEADRAY`. The dump's alive rows after the last card equal `BEAMT.DAT` bit for bit;
the initial record equals `DTL_IN.DAT`. Size: 6.4 MB per record at 89 204 particles; cards 440-469
gave 199 records, 1.3 GB; the whole DTL with SC would be ~20 GB, so use the card filter.
**Found:** `TIME` advances only in drifts and is never read (quirk Q7).
**Tests:** `tests/data/dtl_first_cell.txt` (first DTL cell: SC 62.44 mA, NS = 4, drift, cavity, quad,
CRLF) and `tests/test_trackdump.py` (2000-particle subsample): dumps do not change results; first
and last records exact; record sequence (4 SC steps per drift and quad, P0 changes only at cavities);
card filter gives the same records. 22 tests pass.

**State:** M0.2 done. **Next:** M0.6 comparison library and report generator (per coordinate max
abs/rel difference and ULP histogram, loss set, centroids/rms/emittances, element-by-element curves;
it should read `TRACKDUMP.BIN` records directly). Still open: identity fingerprints on the Fedora
machine (gfortran 16.2) vs this one.

## 2026-12-21 - bootstrap on the CERN desktop (RHEL 9, gfortran 11.5)

**Machine incident.** The first `xsuite-prebuild regenerate` here ran without `-n`: 12 parallel
`cc1`, each >2 GB on 5 MB kernel sources, on a 15 GB machine. Global OOM at 11:44, the desktop froze.
Rebuilt with `xsuite-prebuild regenerate -n 0 --kind serial,openmp` (one kernel at a time, inside
`systemd-run --user --scope -p MemoryMax=8G`): 12 kernels, no OOM. **On this machine never
prebuild with more than `-n 2`.**

**Reference builds.** `d501fb6+outfix`, `d452ecc`, `d452ecc+dump` rebuilt with gfortran 11.5.0
(the earlier ones used 16.2.1 on Fedora 44); about 10 s each. On this machine `d501fb6+outfix` and
`d452ecc` give bit-identical DTL output
(`validation/m0_reference_identity/report_d501fb6+outfix_vs_d452ecc_pcbe17430.md`).
**Open:** whether gfortran 11.5 / glibc (RHEL 9) and gfortran 16.2 / glibc (Fedora 44) give the same
bits is unknown, because the earlier reports kept no output data. `-mtune` does not enable FMA, so
the compiler alone should not change results; libm (`exp`, `sin`, `cos`, ...) may differ by an ULP
between glibc versions. Until checked, compare TRAVEL and the `*Trv` kernels only with both built and
run on the same machine.

**Changes.**
- `TravelBeam.data_sha256()`: fingerprint of what `same_data` compares (header date/time excluded,
  fixed byte order).
- `tools/m0_reference_identity.py`: default builds `d501fb6+outfix` vs `d452ecc` (`3c720ad` is no
  longer built by the bootstrap); report adds an output-fingerprint table and is named
  `report_<A>_vs_<B>_<host>.md`, so reports from different machines sit side by side.
- `tests/test_deck.py`: skips (instead of failing at collection) when the `+dump` build is missing.
- README check step and CLAUDE.md: run pytest from outside `~/cern/xSuite`.

**State:** 18 tests pass (each test file below 220 MB peak). **Next:** run the identity tool on the
Fedora machine and compare fingerprints; M0.2 remainder (binary full-precision dumps after every
element and SC step, plus P0, RFPHI, WC); M0.6.

## 2026-12-20 - end of session (continue on the office desktop)

**Done today:** M0.1 skeleton, M0.2 reference builds and identity (`d501fb6`, `3c720ad` and `d452ecc` give
bit-identical DTL results), M0.4 deck reader (0 mismatches against TRAVEL's READDECK on 299 files),
M0.5 coordinate conversion (D12 TRAVEL frame). 18 tests pass.
**State:** reference executable is `d452ecc` (`d452ecc+dump` for deck dumps); rebuild the
builds on a new machine (README, "Bootstrap"). xsuite install notes: `docs/INSTALL_xsuite.md`.
**Next:**
1. M0.2 remainder: an instrumented build that dumps every particle at full precision after each
   element and SC step, plus P0, RFPHI and WC. TRAVEL HEAD `--debug` already writes per-element
   files at 14 digits; we need binary dumps.
2. M0.6: comparison library and report generator.
3. M1: `DriftTrv` (card 3) in the TRAVEL frame, bit-compared against the dumps.

## 2026-12-20 - M0.5 coordinate conversion (D12)

`xtravel/coords.py`: `particles_from_beam(beam, frame)` and `beam_from_particles(p, template, frame)`.
- Phase convention, checked in `Drift.f90`: phi grows when a particle is late,
  `CORD(5) += 2*pi*f*(dt - dt0)`, so `zeta = -beta0*c*phi/(2*pi*f)`. With FREQ = 0, phi is a time and `2*pi*f` -> 1
  (as `RayRun` sets it). `.DAT` files store FREQ in Hz.
- Measured round trips (`tools/m0_coordinates.py`, `validation/m0_coordinates/report.md`):
  the TRAVEL frame is exact on the DTL, CCDTL and LINAC3 RFQ beams. The native frame is not:
  x' is off by 1 ULP for 0.04-0.4 % of particles and phi by up to 2 ULP for 17-28 %. The GeV<->eV
  round trip of P0 is inexact for 6 % of random values. Hence **D12**: the `*Trv` elements work
  in a TRAVEL frame that stores TRAVEL's numbers unconverted in the `xt.Particles` slots.
- xsuite moves lost particles to the end of the arrays. `beam_from_particles` restores TRAVEL's
  order by `particle_id`.
- Consequence for the M1 kernels: never call `LocalParticle_update_p0c`, which would rescale
  px and zeta. The cavity sets p0c, beta0 and gamma0 itself, using TRAVEL's formulas.

## 2026-12-20 - TRAVEL repo updated (27 commits, HEAD `d452ecc`)

The pulled TRAVEL commits change `Cavity.f90`, `Drift.f90`, `RayRun.f90`, `Spacecharges_mod.f90`,
`Output_mod.f90`, `TravMain.f90` and `Interface.f90`, plus new Makefiles and Python files.
Reading the diff, the Fortran changes are debug output only. The cavity RFPHI formula is split
into named temporaries (`DBG_PHASE_DENOM`, `DBG_PHASE_CORR`) without changing the arithmetic.
**Checked:** on the full DTL deck, `3c720ad` and `d452ecc` give bit-identical output beams and
identical `AvgOut`/`RMSOut`/`DEADRAY`
(`validation/m0_reference_identity/report_3c720ad_vs_d452ecc.md`). Patch 0002 applies unchanged.
The deck reader validation was regenerated against `d452ecc+dump`: still 0 mismatches.
**Reference executable from now on: `d452ecc`** (`d452ecc+dump` for deck dumps).

## 2026-12-20 - hand-over (work continues on the CERN desktop)

Bootstrap for a new machine: README "Bootstrap on a new machine"; working rules for Claude Code:
`CLAUDE.md`. Claude's conversation and auto-memory stay on the machine where they were made, so
this journal and `CLAUDE.md` are the state that moves between machines.
**State:** M0.1, M0.2 and M0.4 done (15 tests pass). **Next:** M0.5 coordinate conversion
TRAVEL <-> `xt.Particles` with the round-trip precision test, then M0.6 comparison library and
M0.2 remainder (full-precision per-element dumps).

## 2026-12-20 - M0.4 deck reader

**Deck reader.** `xtravel/deck.py` ports `RMCOMMENTS`, `CHKCARD` and `ESETUP` rule for rule.
It covers comments (`C`/`REM` lines, `( ... )`), `"labels"`, `'file names'` turned into 3-digit file
numbers, cards spanning several lines, text after `;` ignored, `SENTINEL`, and Fortran `NINT`. Unit
conversions are implemented for cards 3, 5, 7, 13, 15, 16, 20-24, 32-34 and 36-39; any other card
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

## 2026-12-20 - M0 started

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
are applied with `PATCHES=... SUFFIX=...`.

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
