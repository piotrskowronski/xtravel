# Cards 14, 18, 26 - arbitrary matrix row, sextupole, octupole

*xsuite counterpart, model differences and the effect of a swap: `../element_map.md`.*

TRAVEL frame (D12). Source: `RayRun.f90`, `RdDeck.f90`, `Sextupole.f90`, `Octupole.f90` (d452ecc).
gfortran -O3 with the reference flags expands `X**3 = (X*X)*X`, `X**4 = (X*X)*(X*X)`,
`X**5 = ((X*X)*X)*(X*X)` (checked on 1e5 random values); the C kernels use the same trees.

## Card 14 - one row of an arbitrary matrix (ISPHYSICAL, no ADDPHYSICAL)

ESETUP: words 2-7 = R(NROW, 1:6), word 8 = NROW, optionally words 10-30 = T(NROW, i, j), i <= j
(word 9 unused); `CONV = (0.01, 0.001, 0.01, 0.001, 0.01, 0.01)`;
`DATA(I+IB) = WORK(IB+1) * CONV(NROW) / CONV(IB)`, the T terms divided by `CONV(IB) * CONV(IB2)`;
`DATA(I+8)` = 0 if T given, else 1.

```
alive, in row order:  RAY = CORD(1:6)
   IF (PRETYPE /= 14) RAY2 = CORD(1:6)          ! RAY2: one array for all particles (Q36)
   RAY2(NROW) = 0; RAY2(NROW) += RAY(II) * DATA(I+II), II = 1..6
   IF (SEC .AND. DATA(I+8) == 0) RAY2(NROW) += RAY(II) * RAY(IJ) * DATA(IPL), IJ >= II
   IF (NEXTYPE /= 14) CORD(1:6) = RAY2
```

PRETYPE: the last executed ISPHYSICAL card; NEXTYPE: the next ISPHYSICAL card of the deck.
xtravel: `MatrixRowTrv`; NumPy element-wise in the same order; `delta` written raw (NaN kept).

## Card 18 - sextupole (ADDPHYSICAL, ISPHYSICAL)

ESETUP: length [m], pole-tip field [kG] x 0.1, radius [cm] x 0.01; radius <= 0: a drift.
Per section: SEXT(D2/2), SPACECHARGES(D2), DECAY(D2), RFPHASE(D2), SEXT(D2/2). SEXT(DLEN, H2):

```
H2 = B / A**2; C2 = H2 * CLIGHT * 1.E-9; CAYSQ = C2 * CORD(8) / P1
no SEC: x += DLEN x'; y += DLEN y'
SEC:    U = x^2 - y^2; UP = DLEN (x x' - y y'); UPP = DLEN^2 (x'^2 - y'^2)
        x  = x + DLEN (x' - CAYSQ (U/2 + UP/3 + UPP/12));  x' = x' - CAYSQ (U + UP + UPP/3)
        U = x y; UP = DLEN (x y' + x' y); UPP = DLEN^2 x' y'
        y  = y + DLEN (y' + CAYSQ (U + UP/3 + UPP/6));     y' = y' + CAYSQ (U + U + UP + UPP/1.5)
phase += TWOPIFREQ (DLEN / (0.5 (VZ1 + VZ2)) - DLEN / V0)
```

The kick lacks one power of DLEN (Q37).

## Card 26 - octupole (ADDPHYSICAL, ISPHYSICAL)

As card 18; OCTUP(DLEN, H3), H3 = B / A**3: SAY = CAYSQ0 - CAYSQ DW (Q38), and the map to DLEN^5
(`Octupole.f90:OCTUP`, the eight DD terms), no card-17 dependence.

## Validation

M1 groups 6j (card 14: 8 cases, Q36 chain included) and 6k (cards 18, 26: 12 cases), 0 ULP on the
DTL, handpicked and boundary beams (one case excluded: TRAVEL crashes, Q37); ALLCARDS 0 ULP.

## Native xsuite equivalent

14: `xt.FirstOrderTaylorMap` / `SecondOrderTaylorMap` with the row in canonical variables (a single
row: TRAVEL cannot do more, Q36). 18: `xt.Sextupole` (a physics correction, Q37). 26:
`xt.Octupole`. Strengths from the local P0 (N2).
