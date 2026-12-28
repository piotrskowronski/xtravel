# Cards 85, 90, 91, 95 (and 84) - Twiss rematch, R-matrix probes

*xsuite counterpart, model differences and the effect of a swap: `../element_map.md`.*

TRAVEL frame (D12). Source: `RayRun.f90`, `Ellipse.f90` (ALPBET, ELLIPSE), `RMatrix.f90` (RMATINI,
SETRMAT, QUICKEMIT), d452ecc. NumPy ports, in TRAVEL's particle order, sums sequential.

## Card 85 - TWISS (ISPHYSICAL, no ADDPHYSICAL)

```
INDXPLANE = DATA(I+1) (truncated); WSYN = SQRT(P0^2 + MASS^2) - MASS; BG = P0 / MASS
ALPBET: over INDX, (u, bg u') with bg = P1 / CORD(9) (planes 1, 2) or (phase, W - WSYNC) (plane 3)
        -> ELLIPSE: AL = -COV / E, BE = VAR(u) / E, E = SQRT(VAR(u) VAR(v) - COV^2) (0 if < 1e-30)
OLDBETA < 1e-9: skipped (message)
NEWBETA = DATA(I+3) / BG (plane 3: DATA(I+3) DEGREE 1000)
A = SQRT(NEWBETA/OLDBETA); C = (OLDALPHA - NEWALPHA) / SQRT(OLDBETA NEWBETA); D = SQRT(OLDBETA/NEWBETA)
alive: plane 1: R1 = x - XC; R2 = (x' - XPC) bg; x = XC + R1 A; x' = XPC + (R2 D + C R1) / bg
       plane 3: R5 = phase - DPHIC; R6 = W - WSYN; phase = DPHIC + R5 A;
                dp = AMOMENT(WSYN + R6 D + C R5, CORD(9)) / P0 - 1
```

Q42: the centres (XC, XPC, ..., DPHIC) are the last AVGOUTPUT's, W is scaled about WSYN.

## Card 90 - R-matrix start (not ISPHYSICAL)

```
SCHEFFCALC = .FALSE.        ! space charge off until the next card 24
RMATINI: CLEAR (RMAT = 1, BSHIFT = ZSHIFT = 0); NGOOD < 14: return; RMATRIX = .TRUE.
   AVGOUTPUT                ! prints an AvgOut row (and folds with card 98)
   AVG(j) = sum over INDX(1..13) of CORD(j); XX(j) = (AVG(j) - 13 C(j)) / (NGOOD - 13)
   INDX(14..NGOOD): CORD(j) += XX(j)       ! keeps the centroid
   INDX(1..13): CORD(1:6) = C(1:6) (XC, XPC, YC, YPC, DPHIC, DPC), CORD(8) = CHARGE, CORD(9) = MASS
   QUICKEMIT over INDX(14..NGOOD) about C: per plane E, A, B, C (alpha, beta, gamma)
   BSHIFT(2i-1) = SQRT(E/C), BSHIFT(2i) = SQRT(E/B); ZSHIFT = DZDPHI BSHIFT(5)
   INDX(j): CORD(j) += BSHIFT(j); INDX(j+7): CORD(j) -= BSHIFT(j)   (j = 1..6)
```

## Card 91 - SETRMAT (if SCHEFFCALC is off); card 95 - RMATRIX = .FALSE.

RMAT(i, j) = (CORD(i, INDX(j)) - CORD(i, INDX(j+7))) [x DZDPHI for i = 5] / 2 / BSHIFT(j) (ZSHIFT for
j = 5). Log output only; with RMATRIX on, SPACECHARGES calls SCMATRIX (refused in xtravel).

## Card 84 - ND emittance

AVGOUTPUT (row; folding with card 98), then GETEMIT (log). GETEMIT crashes TRAVEL (Q43).

## Validation

M1 group 6m (11 cases x 3 beams, two excluded for TRAVEL crashes on NaN), 0 ULP; ALLCARDS 0 ULP.

## Native xsuite equivalent

85: a Python beam transformation (not an element): the same linear map, preferably about the beam's
own centre and mean energy (Q42). 90/91/95: `line.get_R_matrix` (no probes in the beam).
