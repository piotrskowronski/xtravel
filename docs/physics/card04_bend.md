# Card 4 - bending magnet; card 17 - second order; card 7 - shift

## Deck (RdDeck)

Card 4: `4 L B N BDB [a e1 beta1 1/R1 e2 beta2 1/R2 LAY1 LAY2]`

| DATA | value | unit in deck -> internal |
|---|---|---|
| 1 | length FLL | m |
| 2 | field B | kG -> T (x 0.1) |
| 3 | field index N | 1 |
| 4 | BDB (second derivative) | / 1e-4 |
| 5 | half gap | cm -> m |
| 6, 9 | entrance, exit fringe flag | - |
| 7, 10 | entrance, exit face angle | deg -> rad |
| 8, 11 | 1/R of the entrance, exit face | 1/cm -> 1/m |
| 12, 13 | fringe integrals LAY(1), LAY(2) | 1 |

With fewer than six words DATA(5:12) = 0 and DATA(13) = 0.5. Card 17: `SEC = NINT(WORK(2)) /= 0`,
a global flag read by BENDFRINGE (and by the not ported matrix branch of BEND, the sextupole and the
quadrupole fringe). Card 7: `CORD(1:6) += (dx [cm], dx' [mrad], dy [cm], dy' [mrad], dphi [deg],
dp/p [%])` in internal units, alive particles only, after ADDPHYSICAL; no aperture.

## TRAVEL (RayRun card 4, d452ecc)

```
ADDPHYSICAL; D2 = FLL / NS
IF (entrance flag) BENDFRINGE(B, N, 2*a, LAY, 1/R1, beta1, .TRUE.)
RMSOUTPUT                                  ! extra row, stale centroids (Q23)
IF (CAP) APPLYAPERTURE
IF (B /= 0) NS x BENDINGMAGNET(D2) ELSE NS x DRIFT(D2)
RMSOUTPUT                                  ! extra row (Q23)
IF (CAP) APPLYAPERTURE
IF (exit flag) BENDFRINGE(B, N, 2*a, LAY, 1/R2, beta2, .FALSE.)
OPTIONS block (ADJOURNINDX, AVGOUTPUT, RMSOUTPUT, CAP reset)
```

BENDINGMAGNET is BEND(D2/2), SPACECHARGES(D2) (if SCHEFFCALC), RFPHASE(D2) (if RFPH), BEND(D2/2),
as for the drift and quadrupole. BEND with N = 0 and BDB = 0 tracks every particle on its exact
circular arc of radius `RHO = P1 GEVC / (B CORD(8) Q0)` (sagitta geometry with `SINT2`, a particle
whose `|SINT2| >= 1` is lost, as is a neutral one) and advances the phase with the path-length term
`DELL` of the first-order matrix (`R51 x + R52 x' + R56 dp`), with HE1 = -2 pi FREQ / c. The matrix
branch for N /= 0 or BDB /= 0 uses uninitialised RH and KHL (Q22) and is not ported.

BENDFRINGE: the first-order edge kick `x' += h x tan(beta)`, `y' -= h y tan(beta - psi)` (psi from
the gap and LAY) and, with SEC, the second-order terms (TRANSPORT-like, with face curvature 1/R).
Without SEC the first-order result is discarded (Q21): the fringe does nothing.

## Port

| TRAVEL | xtravel |
|---|---|
| BEND(D2/2) x 2 NS (N = 0, BDB = 0) | `BendTrv` (`bend_trv.h`), half steps as `DriftTrv` |
| BENDFRINGE | `BendFringeTrv` (`bend_fringe_trv.h`); `sec` fixed at translation from the card-17 state |
| B = 0 | `DriftTrv` (as TRAVEL) |
| RMSOUTPUT inside the card | `RmsRowTrv` (no beam effect; calls `state.recorder(4)`) |
| card 7 | `ShiftTrv` (`shift_trv.h`) |
| card 17 | no element; `lattice` keeps SEC while translating |
| NS = 0 (card 23 `0`) | no sections: only apertures and fringes act (D2 = FLL/0 never used) |
| cards 32, 70 | output only, no element |

Every expression keeps Fortran's order; libm `sin`, `cos`, `tan`, `atan`, `asin`, `sqrt` as gfortran.
Validation: M1 1i (32 cases, 0 ULP: horizontal and vertical L4T bends with and without SEC,
curved faces, B = 0, a 110 deg bend with losses, space charge inside the bend, shifts, NS = 0) and
all ten transfer-line decks of the LINAC4 repository (`validation/m3_transfer_line/report.md`).
