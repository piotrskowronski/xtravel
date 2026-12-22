# Card 4 - bending magnet; card 17 - second order; card 7 - shift

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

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

With fewer than six words DATA(5:12) = 0 and DATA(13) = 0.5.

**N, the field index.** N describes how the bend's field changes across the magnet, i.e. a
quadrupole component built into the dipole (a "combined-function" or "gradient" bend). In the
TRANSPORT convention, which TRAVEL's matrix branch follows, with h = 1/rho0 the curvature of the
reference orbit and x the horizontal offset from it (outward positive):

    B_y(x) = B0 * (1 - N*h*x + BETA*h^2*x^2 + ...),   i.e.   N = -(rho0 / B0) * dB_y/dx

so N is dimensionless (manual: "Field gradient N [1]"). It sets the focusing in the two planes:

    kx^2 = h^2 * (1 - N)   (horizontal: KH2 = H2 * (1 - N) in BEND)
    ky^2 = h^2 * N         (vertical:   KV2 = H2 * N)

| N | horizontal | vertical | example |
|---|---|---|---|
| 0 | focusing, kx = h (the bend's own "weak focusing") | none (drift) | ordinary dipole; every LINAC4 and LINAC3 bend |
| 0 < N < 1 | focusing | focusing | weak-focusing (betatron-like) magnets |
| 0.5 | k = h/sqrt(2) | k = h/sqrt(2) | equal focusing in both planes (used in `tools/q22_bend_matrix_check.py`) |
| N < 0 | stronger focusing | defocusing | |
| N > 1 | defocusing | focusing | |

The fifth word, BDB (BETA above, the second derivative of B with radius), is the sextupole-like
term; the manual says its unit "is a matter of discussion", and BEND uses BDB1 = BDB0 / h^2.
N /= 0 or BDB /= 0 selects BEND's matrix branch (Q22); N = 0 and BDB = 0 the exact-geometry branch. Card 17: `SEC = NINT(WORK(2)) /= 0`,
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

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

* Body (card 4, N = 0, BDB = 0): `xt.Bend(model="bend-kick-bend")` (exact in the bending plane, drift
  vertically for k1 = 0) with h = k0 = 1/rho = B c q0 / P0 at the local P0 (N2: the field is fixed,
  k0 must follow P0 along an accelerating line). TRAVEL loses particles with |SINT2| >= 1: add an
  aperture after the bend if that matters.
* Field index N, BDB (matrix branch, Q22): k1 = -N h^2 in `xt.Bend` (and k2 for BDB); compare with
  the fixed TRAVEL (F6).
* Edges (card 4 words 6-13, with card 17): `edge_entry_model="full"`, `edge_entry_angle` = face
  angle, `edge_entry_hgap` = half gap, `edge_entry_fint` = LAY1 (same for the exit). xtrack has no
  pole-face curvature (1/R) term and its second-order terms are not TRANSPORT's: N6, add the
  curvature term to the edge. Do not copy Q21 (no edge without card 17).
* Card 17: no flag in xsuite; use the full models.
* Shift (card 7): `xt.XYShift(dx=-dx, dy=-dy)` and `xt.ZetaShift` for the phase
  (dzeta = beta0 c dphi/(2 pi f)); angle and dp offsets need `xt.FirstOrderTaylorMap` (constant term,
  equal to TRAVEL's to first order in delta) or a new shift element (N7).
* RMSOut rows inside the bend (Q23) are diagnostics: monitors.
