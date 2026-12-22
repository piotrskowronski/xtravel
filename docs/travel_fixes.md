# Fixes in the TRAVEL source (P. Skowronski's version)

Every change to the Fortran source of TRAVEL since the code was received, what it fixes, and how it
was checked. Baseline: commit `d501fb6` "Code received from JBL" (2026-02-18), which is also what
TRAVEL master (gitlab be-abp-hsl/travel) contains. Repository: `~/cern/travel` (gitlab
skowron/travel). Authors: P. Skowronski, partly with GitHub Copilot (Feb 2026) and Claude Code
(Dec 2026).

The TRAVEL quirks (Q1-Q23) found while porting TRAVEL to xsuite, with suggested fixes, are in
`docs/travel_quirks.md`; only those listed here are fixed in the source. This file is kept
identical in both repositories (xtravel `docs/travel_fixes.md`, travel `docs/travel_fixes.md`)
apart from the paths.

## Bug fixes

| # | Commit, date | File | Problem | Fix | Effect | Checked |
|---|---|---|---|---|---|---|
| F1 | `7a75d92` 2026-02-22 | `src/Output_mod.f90` (DATWRITE) | `W_P0 = MERGE(IN_P0, P0, PRESENT(IN_P0))` (and the same for PHI0) references an OPTIONAL argument that may be absent: MERGE may evaluate both values, which is invalid Fortran (Q4) | explicit `IF (PRESENT(IN_P0)) ... ELSE ...` | the gfortran build on Linux crashed (SIGSEGV) whenever a beam file was written (BEAMT.DAT at the end, cards 36-39) | runs; `BUGFIX_OUTPUT_MOD.md` (travel repo); M0: received code plus only this fix (xtravel `reference/patches/0001-...`) gives bit-identical results to `d452ecc` on the LINAC4 DTL |
| F2 | `a90b8dc` 2026-02-25 | `src/Output_mod.f90` (DATWRITE) | `WRITEALL = PRESENT(WRITEDEAD) .AND. WRITEDEAD`: Fortran does not guarantee short-circuit evaluation, so WRITEDEAD may be referenced when absent (same class as F1) | nested `IF (PRESENT(WRITEDEAD)) THEN; IF (WRITEDEAD) WRITEALL = .TRUE.` | undefined behaviour at the end of every run: the final BEAMT.DAT write (`TravMain.f90`, `CALL DATWRITE(NEWCHANNEL(), CORD, TRIM(OUBEAM))`) omits the argument | M0 (bit-identical DTL outputs) |
| F3 | `a90b8dc` 2026-02-25 | `src/Output_mod.f90` (DATWRITE) | dummy `ARRAY` declared `REAL, POINTER, DIMENSION(:,:)` although DATWRITE only reads it | `REAL, INTENT(IN), DIMENSION(:,:)` (assumed shape) | needed for the Intel compiler build ("comparison works for intel and gnu"); no change in results | M0 |
| F4 | `8af5b3e` 2026-02-21 | `src/Interface.f90` | the explicit interfaces of DIFABSEB, DIFABSB, DIFABSE declare `F(0:6)`; the routines (`src/EB2DAbs.f90`, field maps with absorber) use `F(0:7)` (element 7: absorber coefficient) | interfaces changed to `F(0:7)` | interface and routine must agree (undefined behaviour otherwise; stricter compilers reject it) | compiles with gfortran and Intel; the field-map element is not used by the M0/M3 decks, so not exercised in a run |
| F5 | `8eac57b` 2026-02-25 | `src/RayRun.f90` | `CALL ONETRACK(TRACKED%NO, 0.D0)`: the Intel build (`ifx /real-size:64`, `src/Makefile.intel`) promotes default REAL to 8 bytes but gives the D constant a different kind, so the actual argument no longer matches the REAL dummy `ZNEW` | `0.0` (default REAL, 8 bytes under both compilers' flags) | Intel/Windows build | builds; M0 |
| F6 | uncommitted (2026-12-22, Claude Code at P. Skowronski's request) | `src/Bending.f90` (BEND, matrix branch for field index N /= 0 or BDB /= 0) | (a) `CALL FOCUS(KH2, DLEN, KH, KHL, RH)` was commented out (probably in the July 2015 rewrite of the bend delay) while RH, KHL, KH2 are still used: read without ever being set (0 with `-finit-local-zero`, undefined otherwise); KH was not declared. (b) In that branch H is q*B [C T] (what the exact N = 0 branch needs) but the matrix formulas need the curvature 1/rho [1/m], so the strengths were ~1e-38 (Q22) | at the start of the matrix branch `H = H / (P0*GEVC)`, recompute `H2` and `BDB1 = BDB0 / H2`, then `KH2 = H2 * (1 - N)` and `CALL FOCUS(KH2, DLEN, KH, KHL, RH)`; declare `KH` (13 lines) | before: any bend with N /= 0 put every particle at x = 0 at its exit, y as through a drift. No LINAC4 or LINAC3 deck uses N /= 0 (722 bends, all N = 0) | xtravel `tools/q22_bend_matrix_check.py`: N = 0.5 within 1e-9 of the textbook sector-bend matrix (second order in 1e-4 amplitudes), N = 1e-9 agrees with the exact N = 0 branch to 4.5e-9. Second-order terms (card 17) and BDB not yet checked |

## Portability and tooling (no change in results)

| # | Commits | Files | Change |
|---|---|---|---|
| P1 | `dee5132` 2026-02-18 | `src/Commons.f90`, `src/RayRun.f90`, `src/RdDeck.f90` | file names written in upper case in TRAVEL.OUT (and in two error messages of the deck reader), so Windows and Linux logs can be compared with a plain diff |
| P2 | `ec489e7`, `8eac57b`, `de9164f`, `a90b8dc`, `b461df7` (2026-02-24..26) | `src/Makefile`, `src/Makefile.gnu`, `src/Makefile.intel` | static Windows build, separate GNU and Intel makefiles; `src/Makefile` ends as it was received (flags unchanged: `-O3 -fdefault-real-8 -fdefault-double-8 -finit-local-zero ...`) |
| P3 | `3c720ad`, `77dac87` and later | `src/TravMain.f90` | command line: option flags (`--debug`, `--debugOut`, `--debugPrint`) accepted among the beam and deck file arguments (`DEBUG_FLAG_SPLIT.md`) |
| P4 | `7a75d92` .. `2a03c3a` | `src/Drift.f90`, `src/RayRun.f90`, `src/TravMain.f90`, `src/Spacecharges_mod.f90`, `src/Cavity.f90`, `src/Interface.f90` (CAVITY gets optional NCARD, DEBUG_OUT) | debug instrumentation (`WRITEDEBUGFILE` etc.), off by default, used to compare with the Python port |

Check for P1-P4 and F1-F5 together: M0 (xtravel `docs/validation/m0_reference_identity/`): the
LINAC4 DTL (62.44 mA, space charge) run with `d452ecc` and with the received code plus F1 only gives
bit-identical BEAMT.DAT, CCDTL_in.dat and identical AvgOut, RMSOut and DEADRAY files.

## Not source fixes

* xtravel `reference/patches/0002-...`, `0003-...`: instrumentation for xtravel (deck data and
  full-precision beam dumps, `XTRAVEL_DUMP`), applied only to xtravel's reference builds.
* `reference/patches/0001-...` is F1, used to build the received code and TRAVEL master on Linux.
