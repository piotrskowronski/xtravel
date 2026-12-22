# Cards 6, 8, 30 - slit, beam scale, 2D ellipse cut (`SlitTrv`, `ScaleTrv`, `Select2DTrv`)

*xsuite counterpart, model differences and the effect of a swap: `../element_map.md`.*

All three are ISPHYSICAL and call ADDPHYSICAL: the OPTIONS block (ADJOURNINDX, AVGOUTPUT,
RMSOUTPUT, aperture reset) follows them, and a particle they kill carries their NELM. Coordinates in
TRAVEL's frame (D12): 1-6 = x [m], x' [rad], y [m], y' [rad], phase [rad], dp [1].

## TRAVEL

Card 6, RdDeck (ESETUP) and `SLIT` (Slit.f90):

```
UNIT = (0.01, 0.001, 0.01, 0.001, DEGREE, 0.01)          ! cm, mrad, cm, mrad, deg, %
IFF = NINT(WORK(2)); HOF = ABS(WORK(3)*UNIT(IFF))         ! 0, 0 if IFF = 0 or WORK(3) = 0
IFG = NINT(WORK(4)); HOG = ABS(WORK(5)*UNIT(IFG))
IF (HOF /= 0 .AND. IFG == 0) T = (CORD(IFF)/HOF)**2
ELSEIF (HOG /= 0 .AND. IFF == 0) T = (CORD(IFG)/HOG)**2
ELSEIF (HOF /= 0 .AND. HOG /= 0) T = (CORD(IFF)/HOF)**2 + (CORD(IFG)/HOG)**2
IF (T > 1.) KILLPARTICLE (or RANDADD if any of the optional words 6-12 is non-zero)
```

Card 8: `CORD(1:6) = CORD(1:6) * DATA(I+1:I+6)` (factors without units).

Card 30, `SELECT2D` (Select2D.f90), words: plane, alpha, beta, epsilon (no unit conversion: m/rad and
m rad transversely, rad/GeV and rad GeV longitudinally):

```
IF (EPSILON < 0) RETURN; IF (ABS(PL) not in 1..3) RETURN
GAMMA = (1 + ALPHA**2) / BETA
(u, v) = (x, x') | (y, y') | (phase - F0, ENERGY - E0)   ! F0, E0: averages over INDX
T = ABS(GAMMA u**2 + 2 ALPHA u v + BETA v**2)
IF (T > EPSILON) count; IF (PL < 0) KILLPARTICLE
```

RDNEW needs at least NBPARAM words (card 6: 5, card 8: 7, card 30: 5); a shorter card is fatal.
xtravel checks the same rule for every card (`deck.check_length`).

## xtravel

* `SlitTrv`, `ScaleTrv`, `Select2DTrv` (C kernels, `bend_trv.py`, `select_trv.py`), the Fortran
  expressions in the same order. `Select2DBlockTrv` computes F0 and E0 for the longitudinal plane as
  sequential sums over INDX divided by NGOOD, then runs the kernel.
* A slit with random addition is refused (needs card 1, gfortran RANDOM_NUMBER).

Validation: M1 harness groups 6b (card 8, 12 cases), 6c (card 6, 21 cases), 6d (card 30, 18
cases), 0 ULP against TRAVEL, on the DTL, handpicked and boundary beams.

## Native xsuite equivalent

* Slit in x or y: `xt.LimitRect` (one side open with a large limit), or `xt.LimitEllipse` for an
  (x, y) ellipse. Slits in x', y', phase or dp, and mixed ellipses: no element; a Python call that
  sets `state` of the particles outside (or a small element).
* Scale: no element (`xt.FirstOrderTaylorMap` with a diagonal matrix only to first order in delta,
  since px = x' (1 + delta) in xsuite); a Python call.
* 2D ellipse cut: a Python call on the particles (the Twiss form is a few lines of NumPy).
These are beam manipulations, not beam-line physics: Python calls between line segments are the
native equivalent.
