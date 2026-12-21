# TRAVEL quirks and suspected bugs

Decision D8: each item is reproduced in the `*Trv` port, never fixed silently, and discussed with
the TRAVEL developers. Source references are to commit `d501fb6`.

| # | Where | What | Effect | Status |
|---|---|---|---|---|
| Q1 | `Drift.f90` | Position update `x += L*x'` treats x' as a slope, but `v_z = beta*c/sqrt(1+tan(x')^2+tan(y')^2)` treats it as an angle. The cavity (`Cavity.f90`) treats it as p_x/p. | Small-angle inconsistency, O(x'^3) | reproduced in `DriftTrv` (M1 1a, 0 ULP); quantify in M4 |
| Q2 | `Cavity.f90` | With RF-phase tracking on, `BETAA` comes from the mean beam energy `WC`, but `GAMMAA = 1/sqrt(1-BETA0^2)` uses the *reference* beta. The phase correction then uses `GAMMAA*GAMMAA**2`. | Mixed reference and beam quantities in the E0LT' phase correction | reproduced in `CavityTrv` (M1 1e, 0 ULP); ask |
| Q3 | `Quadrupole.f90:34` | `QUADRUPOLE` sets `COLTON = .FALSE.` on every entry, so the Colton model `QUADC`, which card 25 should select, can never run. | Card 25 has no effect; dead code | ask (presentation X3); not ported, card 25 refused |
| Q4 | `Output_mod.f90` `DATWRITE` | `MERGE(IN_P0, P0, PRESENT(IN_P0))` references an absent OPTIONAL argument (invalid Fortran: MERGE may evaluate both arguments). | SIGSEGV with gfortran when a beam file is written | fixed in our HEAD; report to developers (Linux portability) |
| Q5 | `TravMain.f90` | Deletes an old output beam with `CALL SYSTEM("DEL " // ...)`, a Windows shell command | Harmless error message on Linux | report (portability) |
| Q6 | `TravMain.f90:139` | The log header says "TRAVEL 4.06" while the welcome banner says 4.08 | Logs cannot identify the version that wrote them | report |
| Q7 | `Drift.f90:131,216` | `TIME` (POSITION_MOD) is advanced only in drifts (`TIME += DT0`), not in quadrupoles, cavities or other elements, and nothing reads it. | None on physics; the value is not the elapsed time. Seen in the M0.2 tracking dumps (scalar `time`). | reproduce in dumps only; report |
| Q8 | `Quadrupole.f90:152,168` | In QUADR, `VZ1` takes `SQRT(ABS(1+TAN(XP)**2+TAN(YP)**2))`, `VZ2` the same without ABS. The argument is >= 1 anyway. | None (same value; NaN stays NaN) | reproduced in `QuadrupoleTrv` |
| Q9 | `RayRun.f90` OPTIONS block | Card 13 without the keep flag applies the aperture to the next physical element only (entry and exit), then switches it off; losses are checked only at element entry and exit. | A one-line `13 1` is easy to misread as a permanent aperture | reproduced (`xtravel.lattice`) |
| Q10 | `Aperture_mod.f90` APPLYAPERTURE | A particle with a NaN coordinate passes every aperture test (all comparisons with NaN are false) and is never lost. | A numerically broken particle survives silently | reproduced; report |
| Q11 | `Cavity.f90:90` | RF phase tracking takes the cavity phase DPHI only if `RFPHI == 0` exactly when the cavity is reached. Any drift or quadrupole between card 21 and the first gap advances RFPHI, so DPHI of that gap is ignored and the gap runs at RFPHI - 2pi RFPH + correction (e.g. -4.45 rad instead of -35 deg). | Card 21 must sit directly before the first gap (it does in DTL.txt); a misplaced card gives a wrong phase silently | reproduced (test `drift_before_first`); report, fix suggested below |
| Q12 | `AvgOut.f90`, `Cavity.f90` | One particle with a NaN coordinate (never lost, Q10) makes WC = NaN; with RF phase tracking the next gap then gets RFPHI = NaN, P0 = NaN, and every particle becomes NaN. | One bad particle silently destroys the whole run | reproduced; report, fix suggested below |
| Q13 | `RayRun.f90` card 22 | The cavity applies no aperture, but as a physical card it ends a one-shot aperture (`13 1`), which then applies to nothing. | `13 1` just before a gap has no effect | reproduced (test `aperture_consumed`); fix suggested below |
| Q14 | `Cavity.f90:68` | `IF (NGOOD <= 0) RETURN`: with no particle alive, P0 is not updated, so the reference energy after the gap depends on whether particles survive. | Only in fully lost runs | reproduced (not tested); fix suggested below |

## Suggested improvements (for the TRAVEL developers)

The `*Trv` port keeps TRAVEL's behaviour (D8). These are proposals to discuss; each says how it
would change existing results. Deck scan (2026-12-21, `read_deck` over the LINAC4 repository, the
LINAC3 repository and `~/cern/travel/tests`, 18 decks with cards 13/21/22): no production deck hits
Q11 or Q13; four test decks in `~/cern/travel/tests/test_dtl/` hit Q11 (`deck_minimal.txt`,
`deck_no_sc.txt`, `deck_rf_drift_only.txt`, `deck_simple.txt`: card 21 is followed by a drift, so
the first gap's phase DPHI is never used).

**Q11 - first gap after card 21 detected by `RFPHI == 0`.**
* Fix: replace the sentinel by an explicit flag. Card 21 sets `RFFIRST = .TRUE.` (and `RFPHI = 0`);
  CAVITY takes `RFPHI = DPHI` when `RFFIRST`, then sets `RFFIRST = .FALSE.`. RFPHASE should not
  advance RFPHI while `RFFIRST` is set (the phase of the first gap is the reference).
* Also removes a latent case: a later gap where RFPHI happens to be exactly 0.0 would be taken as a
  "first" gap and reset to DPHI.
* Effect: none for decks with card 21 directly before the first gap (same branch, bit-identical,
  e.g. `DTL.txt`); decks with elements in between change, which is the point of the fix.
* Cheaper alternative: keep the logic and print a warning when a gap's DPHI is ignored, or reject a
  deck where card 21 is not followed directly by card 22.

**Q12 - one NaN particle turns the whole run into NaN (with Q10).**
* Fix, at the source: kill particles with non-finite coordinates. `FLAGDEAD` on input, and a check in
  APPLYAPERTURE (or after every physical element), with
  `.NOT. (IEEE_IS_FINITE(CORD(1,NR)) .AND. ... )` from `IEEE_ARITHMETIC`, reason
  'NON-FINITE COORDINATES'. Then WC, the RF phase and P0 can never see a NaN.
* Guard in the collective quantities: stop with an error message if WC (AVGOUTPUT) or NEWP0
  (CAVITY) is not finite, naming the card.
* Development aid: a debug build with `-ffpe-trap=invalid,zero,overflow` stops at the first NaN.
* Effect: none on runs without NaN (the checks only read values); runs that produce NaN today stop or
  lose the bad particle instead of finishing with a NaN beam.

**Q13 - a one-shot aperture before a gap does nothing.**
* Fix (preferred): apply the aperture at the gap, `IF (CAP) CALL APPLYAPERTURE` at the start of card 22,
  like every other physical element; a thin gap is a natural aperture position.
* Alternative: only cards that apply an aperture end a one-shot aperture (move
  `IF (.NOT. KEEPAP) CAP = .FALSE.` from the OPTIONS block into those cards), so `13 1` applies to the
  next element that can use it.
* Effect: only decks with `13 1` (without keep) directly before a gap; none found.

**Q14 - no update of P0 when the beam is fully lost.**
* Fix: compute NEWP0 even if `NGOOD == 0` (the synchronous particle does not need the beam); with RF
  phase tracking skip only the WC-based correction, since WC is undefined. Print 'BEAM FULLY LOST AT
  CARD n' once, or stop tracking there: everything after it is empty output.
* Effect: only fully lost runs.

