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
| F6 | `9338fc6` 2026-12-22 (fix written by Claude Code at P. Skowronski's request) | `src/Bending.f90` (BEND, matrix branch: field index N /= 0 or BDB /= 0) | the setup of the horizontal matrix (`CALL FOCUS`) was commented out while its results RH, KHL, KH2 are still used, and the branch used q*B [C T] where its formulas need the curvature 1/rho [1/m] (Q22); details below | restore the setup, convert H to the curvature in that branch, declare KH (13 lines) | before: every particle left a bend with N /= 0 at x = x' = 0, y as through a drift; no LINAC4 or LINAC3 deck uses N /= 0 | N = 0.5 within 1e-9 of the textbook sector bend; N -> 0 agrees with the exact branch; details below |

## F6 in detail: the combined-function bend (field index N)

**The element.** Card 4 is a bending magnet: `4 L B0 N BDB [fringe words]`. N is the field index
of a combined-function ("gradient") bend: in the TRANSPORT convention, with h = 1/rho0 the
curvature of the reference orbit and x the outward offset,

    B_y(x) = B0 (1 - N h x + BETA h^2 x^2 + ...),   N = -(rho0 / B0) dB_y/dx

so the bend focuses with kx^2 = h^2 (1 - N) horizontally and ky^2 = h^2 N vertically. N = 0 is an
ordinary dipole (horizontal weak focusing only); 0 < N < 1 focuses both planes; N = 0.5 equally.
BDB (BETA, the second derivative of B with radius) adds a sextupole-like term; the manual notes that
its unit "is a matter of discussion".

SUBROUTINE BEND (`src/Bending.f90`) has two branches, chosen per particle:
* N = 0 and BDB = 0: exact circular-arc geometry. It needs H = q B (`H = BSTRENGTH * CORD(8) * Q0`,
  unit C T), because it divides by the particle momentum: `INVRHO = H / (P1*GEVC)`.
* otherwise: the TRANSPORT-style matrix branch, first order (2x2 matrices RH and RV from
  SUBROUTINE FOCUS) plus, with second order on (card 17), the T coefficients. All its formulas are
  written for H = curvature [1/m]: `KH2 = H2*(1-N)`, `KV2 = H2*N`, `BDB1 = BDB0/H2` (dimensionless),
  `DH = H*(1 - P0/P1)` (the particle's curvature mismatch), `A1 = H**3 * (...)`.

**What was wrong (two errors).**
1. *The horizontal matrix was never computed.* The block

       !   !---- DELAY DUE TO BEND
       !   ... KH2 = H2 * (1.D0 - N)
       !   ... CALL FOCUS (KH2, DLEN, KH, KHL, RH)
       !   ... R51 = H * RH(2) ... DELL = ... CORD(5,NR) = ...

   computed the phase delay of the bend and, as a by-product, the horizontal matrix RH, its argument
   KHL and KH2. When the delay was replaced by the TRACE-based formulas (comments "JFA - ALTERNATIVE
   CALCULATION METHOD (FROM TRACE)", 30/06/2015; Bending.f90 last changed 9 Jul 2015), the whole block
   was commented out, including the FOCUS call, but the matrix branch about 130 lines further down
   still reads RH(1:4), KHL and KH2 (`CX = RH(1)`, `SX = RH(2)`, `IF (ABS(KHL) >= 0.01)`,
   `RAY2(1) = (RH(1) + DH*T116) * RAY1(1) + (RH(2) + ...) * RAY1(2) ...`). KH was not even declared
   (it appeared only in the commented call; the routine has IMPLICIT NONE).
   Fortran leaves never-set local variables undefined: the values are whatever the build leaves in
   that memory. Our builds use `-finit-local-zero` (all locals start at 0), so RH = 0, KHL = 0,
   KH2 = 0; without that flag they are stack leftovers from earlier calls, and other compilers or
   flags give other values.
2. *Wrong units in the matrix branch.* H is set once, at the top of the particle loop, as q B for the
   exact branch. The matrix branch used it unchanged, so H ~ 1e-19 instead of ~1 m^-1:
   `KV2 = H2*N` ~ 1e-38 (vertical matrix = a drift), `DH` ~ 1e-19 (no chromatic and dispersion terms),
   and `KH2` would have been ~1e-38 as well had the FOCUS call been there. Restoring the call alone
   would therefore still have produced a drift. When H was redefined is not known (the code was
   received as one commit), but the commented formula `R52 = (1 - RH(1)) / (H*(1-N))` only has the
   right unit (m) if H was a curvature when it was written.

**Consequence before the fix** (measured, `-finit-local-zero` build `d452ecc`, xtravel
`tools/q22_bend_matrix_check.py`: 0.5 m bend, rho0 = 1 m, N = 0.5, particles with offsets 1e-4):
with RH = 0 the horizontal matrix is zero and DH ~ 1e-19 removes the chromatic terms, so x and x'
after the bend are 0 for every particle (expected x = 9.4e-5 for x0 = 1e-4); y and y' move as through a
drift (expected: focusing with k = h/sqrt(2)); KHL = 0 always selects the Taylor-series branch for
X10, Q1, Q2. Any deck with N /= 0 would have given obviously wrong optics, so the branch has simply
not been used: the LINAC4 model repository (45 decks, 707 bends) and the LINAC3 decks (8 bends) all
have N = 0 and BDB = 0, and TRAVEL's own tests have no bend.

**The fix** (inserted at the start of the matrix branch, `ELSE` of `IF ((N == 0).AND.(BDB1 == 0))`):

    !-- CURVATURE [1/m] FOR THE PARTICLE'S CHARGE AT THE REFERENCE MOMENTUM.
    !-- THE MATRIX FORMALISM (TRANSPORT) NEEDS H = 1/RHO = Q*B/P0; ABOVE H IS Q*B [C.T]
    H = H / (P0*GEVC)
    H2 = H**2
    BDB1 = BDB0 / H2

    !-- CALCULATE KH, KH2, KHL, RH(1:4)
    KH2 = H2 * (1.D0 - N)
    CALL FOCUS (KH2, DLEN, KH, KHL, RH)

plus the declaration `REAL :: KH`. H is recomputed for every particle at the top of the loop, so the
conversion affects only this branch; the exact N = 0 branch and the phase (delay) update, which is
computed before the branch with its own TRACE formulas, are unchanged. For a beam of one charge state
H is now exactly 1/rho0, and DH = H (1 - P0/P1) is the curvature mismatch of an off-momentum particle,
as the TRANSPORT formulas assume.

**Checks** (`tools/q22_bend_matrix_check.py` in xtravel, built from the working tree that became
`9338fc6`; the committed file is identical):

| case | d452ecc | with F6 |
|---|---|---|
| N = 0.5 against the textbook sector-bend matrix (kx = ky = h/sqrt(2)): worst difference for offsets 1e-4 | 9.4e-5 (x = 0 at the exit) | x 1.2e-9 m, x' 4.9e-9 (second order in the offsets, ~a^2/rho), y and y' exact to 1e-20 |
| N = 1e-9 (matrix branch) against N = 0 (exact branch), same particles | - | 4.5e-9 (second-order terms are ~1e-8) |

**Not yet checked:** the second-order T coefficients (card 17 on), BDB /= 0, N outside 0..1 (one plane
defocusing: FOCUS uses COSH/SINH), and beams with several charge states (H uses the particle's own
charge at P0, so a different charge state is tracked around its own curvature, not as an off-momentum
particle of the reference orbit). The xtravel port still refuses N /= 0 and BDB /= 0 (it reproduces
d452ecc, where the branch is broken).

**How to catch this kind of error:** `gfortran -Wall -O3` reports it ("'kh2', 'khl', 'rh[0]' ...
'rh[3]' may be used uninitialized"), but the Makefile has `-pedantic` without `-Wall`; and
`-finit-local-zero` turns the undefined values into a reproducible zero, so nothing crashes or varies
from run to run. A debug build with `-finit-real=snan -ffpe-trap=invalid` stops at the first use of a
never-set REAL, and a minimal test deck for every card and branch would have shown x = 0 at once.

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
