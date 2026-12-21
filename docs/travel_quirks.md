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
| Q11 | `Cavity.f90:90` | RF phase tracking takes the cavity phase DPHI only if `RFPHI == 0` exactly when the cavity is reached. Any drift or quadrupole between card 21 and the first gap advances RFPHI, so DPHI of that gap is ignored and the gap runs at RFPHI - 2pi RFPH + correction (e.g. -4.45 rad instead of -35 deg). | Card 21 must sit directly before the first gap (it does in DTL.txt); a misplaced card gives a wrong phase silently | reproduced (test `drift_before_first`); report |
| Q12 | `AvgOut.f90`, `Cavity.f90` | One particle with a NaN coordinate (never lost, Q10) makes WC = NaN; with RF phase tracking the next gap then gets RFPHI = NaN, P0 = NaN, and every particle becomes NaN. | One bad particle silently destroys the whole run | reproduced; report |
| Q13 | `RayRun.f90` card 22 | The cavity applies no aperture, but as a physical card it ends a one-shot aperture (`13 1`), which then applies to nothing. | `13 1` just before a gap has no effect | reproduced (test `aperture_consumed`) |
| Q14 | `Cavity.f90:68` | `IF (NGOOD <= 0) RETURN`: with no particle alive, P0 is not updated, so the reference energy after the gap depends on whether particles survive. | Only in fully lost runs | reproduced (not tested) |
