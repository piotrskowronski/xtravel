# Card 24 - space charge, rings of charge (`SpaceChargeTrv`)

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

Port of TRAVEL's rings-of-charge space charge, `src/Spacecharges_mod.f90` (commit `d452ecc`):
`SPACECHARGES`, `CHECKMESH`, `SCHEFFINIT`, `GAUS`, `FLDS`, `EINT` and `SCHEFF`, plus RayRun's card
24. Code: `xtravel/beam_elements/scheff_trv.py` (Python: card 24, averages, CHECKMESH, driver) and
`elements_src/scheff_trv.h` (C: field table and kick). Validation: `docs/validation/m1_1f_spacecharge_drift/`,
`docs/validation/m1_1g_spacecharge_quad/` (0 ULP, M1 tests 1f and 1g). Out of scope: the Coulomb-law
model (negative current, `CLASCH`, X1), refused.

## Where it acts

Drifts (`Drift.f90`) and quadrupoles (`Quadrupole.f90`) split each of their NS sections into two
half steps. While `SCHEFFCALC` is on, every section calls `SPACECHARGES(D2)` between the halves, with
D2 = FLL/NS the section length, then `RFPHASE(D2)` if card 21 is on. `xtravel.lattice` translates
a drift or quadrupole after a card 24 with a positive current into

```
[aperture]  (half, SpaceChargeTrv(D2), [RFPhaseTrv(D2, 1)], half) x NS  [aperture]  AvgOutTrv
```

where *half* is the `DriftTrv`/`QuadrupoleTrv` with `n_half_steps = 1`. Without card 24 the body stays
a single element with `2*NS` half steps. `SpaceChargeTrv` checks `SCHEFFCALC` when it runs, because
card 24 switches it off if the beam has no charge (TOTQ = 0); a later `24 0` switches it off too.

## Card 24 (RayRun)

RdDeck: `DATA(I+1)` = current [A] (deck: mA), DR, DZ [m] (deck: cm), NMAXR (default 10), NMAXZ
(default 20), adjacent bunches, BOX flag, DTADJ [s] (deck: ms), DC flag (word 10 only).

* `TOTQ` = sum of CORD(8) over INDX (sequential). `SCHEFFCALC = .FALSE.` if the current or TOTQ is 0.
* `IBEAM = |I|`, negated if TOTQ < 0; `BEAMQ = IBEAM/FREQ`; `RQ = BEAMQ/(Q0*TOTQ)` (macro-charge per unit charge state).
* `DTADJ` = card value, else `1/FREQ`, else 0 with no adjacent bunches.
* `DR`, `DZ` from the card, then `ADJOURNINDX`, `CHECKMESH`. Because `LASTP0` starts at 0 the first
  `CHECKMESH` always rebuilds the mesh from the beam, so DR and DZ on the card have no effect (Q15).

State kept between calls (module variables in TRAVEL): `TrvState.sc` (`ScState`): SCHEFFCALC, RQ,
NMAXR/Z, BOX, NBUNCHES, DTADJ, DISTADJBEAM, DCBEAM, DR, DZ, LASTP0 and the tables RSSQ, ZZS, ERS, EZS.

## SPACECHARGES(DLEN)

1. `ADJOURNINDX`; `AVGOUTPUT` (XC, YC, DPHIC, WC); `RMSOUTPUT` (X2C, Y2C). Sums over INDX in row
   order, sequential (`np.add.accumulate`), divided by NGOOD. `ENVOUTPUT` and `REFOUTPUT` only print.
   TRAVEL's dump record "before SC" (kind 2) is written here.
2. `CHECKMESH`: NUMMAX = max(INT(0.954 NGOOD), 1); RMAX = sqrt of the NUMMAX-th smallest x^2+y^2
   (not centred), DPHIMAX = NUMMAX-th smallest |phi - DPHIC| (TRAVEL's QUICKSORT ascending; the port
   uses `np.partition`, which gives the same order statistic). DR1 = 1.5 RMAX/NMAXR,
   DZ1 = 1.5 * 2 DPHIMAX |DZDPHI| / NMAXZ. If DR1 or DZ1 differs by more than 5 % from DR, DZ, or
   P0 changed: DR = DR1, DZ = DZ1, LASTP0 = P0 and `SCHEFFINIT`. DISTADJBEAM = BG0 c DTADJ.
3. `SCHEFF(DLEN)`, then the dump record "after SC" (kind 3).

## SCHEFFINIT (C, `trv_scheffinit`)

Mesh in the beam frame: radial nodes `RM(i) = (i-1) DR`, ring radii^2 `RSSQ(i) = DR^2 (i^2 - i + 0.5)`,
longitudinal nodes `ZM(j) = (j-1) GAMMA0 DZ`, ZZS (phase centres). For every ring K, longitudinal
offset JZ and radial node IR the field of a unit ring (`FLDS`: complete elliptic integrals by
Cody's Chebyshev fit `EINT`, plus NBUNCHES adjacent bunches on each side at DISTADJBEAM), or with
BOX of a uniformly charged toroid (`GAUS`, 2-6 point Legendre-Gauss per direction chosen from
GAMMA0 DZ / DR), times C1 = RQ Q0 C0/pi (BOX: 2 RQ Q0 C0/(pi GAMMA0 DZ) / (RM(K+1)^2 - RM(K)^2)),
with C0 = 1e-16 CLIGHT**2/Q0. Tables ERS, EZS of NMAXR (NMAXR+1) NMAXZ values, filled in TRAVEL's
loop order.

## SCHEFF (C, `trv_scheff`)

* Elliptic beam: EPSQ = sqrt(VARX/VARY) (VARX = X2C - XC^2, 1 if a variance is 0); normalized radius
  RSQ1 = (x-XC)^2 /EPSQ + (y-YC)^2 EPSQ.
* Deposition: each particle inside the mesh (R1 < RMAX, |phi - DPHIC| < |PHIOFFSET|) adds its charge
  state to 4 mesh cells, bilinear in r^2 and phase. TOTCHARGE is an INTEGER (Fortran
  `TOTCHARGE = TOTCHARGE + CHARGESTATE` truncates every addition; the C port does the same).
* Field at the nodes: superposition of the tabulated ring fields with ISMAX/IEMAX limits, in
  TRAVEL's loop order (EZ sign flips for rings ahead).
* Kick per particle (INDX order): inside the mesh bilinear interpolation of ER, EZ with
  `MOD(RB, 1)`; outside the mesh the field of the total charge RQ Q0 TOTCHARGE as a point charge
  (plus adjacent bunches). CRP = DLEN/BG0^2 VAL ER (VAL = q Q0/m), CEN = DLEN q Q0 EZ.
  Bunched beam: if W + CEN <= 0 the particle is killed (KILLPARTICLE, NELM of the element), otherwise
  x' and y' scaled by DEVN = 1 - CEN/(GAMMA0 (GAMMA0+1) W) plus CRP XOR, YOR, and
  dp = (AMOMENT(W + CEN) - P0)/P0. DC beam: transverse kick only.
* C0 here is `1e-16 CLIGHT2/Q0` with the literal CLIGHT2 = 8.98755178736818E16, not CLIGHT**2 as in
  SCHEFFINIT: the two differ by 3.6e-16 relative (Q17); using CLIGHT**2 in SCHEFF changes the DTL cells
  by up to 30 720 ULP, so the port keeps both.

## Port notes

* Particles are passed to C as the `ParticlesData` struct with the alive index INDX (rows in
  ascending `particle_id`), so the sequence of floating-point operations is TRAVEL's. The kernels are
  xobjects kernels of a small `HybridClass` holder (JIT, D15).
* Index guards: where TRAVEL would index outside its arrays (a NaN coordinate makes INT(NaN) =
  -2**31, Q16) the port raises `RuntimeError` instead of reading out of bounds; TRAVEL crashes there
  (SIGSEGV).
* A later card 24 that changes NMAXR/NMAXZ while CHECKMESH keeps the old tables would make TRAVEL read
  its tables with the wrong sizes; the port refuses it (`NotImplementedError`).

## Validation (M1 1f, 1g)

26 runs, DTL input beam (89 204 alive particles) and the hand-picked beam, every snapshot after every
card and before/after every SC kick: **0 ULP** in all coordinates, identical loss set, P0/RFPHI/WC
identical. Cases: dynamic mesh (as `DTL.txt`) and mesh on the card, NS = 1 and 4, BOX with adjacent
bunches and an 8 x 16 mesh, DC beam, 100 A (34 390 particles stopped by the longitudinal impulse), SC
switched off by `24 0`, and the first 4 DTL cells (drifts, quadrupoles, gaps with RF phase tracking:
P0 changes, the mesh is rebuilt). Kicks are not small: up to 4 mrad in x', y' and 4e-3 in dp per
0.1 m drift at 62.44 mA, about the rms spread.

Mutations caught: XC summed with `np.sum` (up to 6.5e6 ULP over the DTL cells), CLIGHT**2 instead of
CLIGHT2 in SCHEFF (up to 30 720 ULP). Found during the port: RFPHASE applied once per element
instead of after each section's SC kick leaves every particle at 0 ULP but RFPHI wrong at the SC
snapshots; only the scalar check caught it.

## CLASCH (C, `trv_clasch`): card 24 with a negative current (D36)

```
BETA = P0/SQRT(P0^2+MASS^2); GAMMA2 = 1/(1-BETA^2); VZ = BETA c; DT = DLEN/VZ; DZDPHI = -VZ/TWOPIFREQ
Z(II) = CORD(5,II) DZDPHI for every row; ZC = DPHIC DZDPHI
DMIN = DSCHMIN, or 2 min(max|x-XC|, max|y-YC|, max|Z-ZC|) / NGOOD**0.3333333 (alive rows)
II < IJ, both alive: D = r_IJ - r_II (z from Z); DIST = max(|D|, DMIN) (DIST2 not clamped)
   F = 1 / (DIST DIST2 (1 - BETA^2 (1 - (DZ/DIST)^2))^(3/2));  F(IJ) += F D;  F(II) -= F D
Q = IBEAM / (FREQ NORAYS); XQL = Q c^2 1e-7 / GAMMA2; XQT = XQL / GAMMA2; DTBYP0 = DT/P0 c 1e-9/Q0
alive: x' += MR DTBYP0 XQT Q0 CORD(8) FX; y' likewise; dp += DTBYP0 XQL Q0 CORD(8) FZ (no MR);
       dp <= -1: KILLPARTICLE
```

Validation: M1 6n (5 cases; the DTL beam for one of them: 4e9 pairs per kick), 0 ULP, the kill
path included (10 kA on the handpicked beam); ALLCARDS 0 ULP.

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

xfields `SpaceCharge3D` (3D FFT PIC) is the native counterpart; `SpaceChargeBiGaussian` (frozen
Gaussian) gives a quick estimate. For an equivalent model:

* **N4:** `SpaceCharge3D` fixes beta0 and gamma0 (the Lorentz scaling of the bunch length) and its
  grid when it is built; in a linac both must follow the beam: read beta0 / gamma0 from the particles
  at each kick, and adapt the grid to the beam size as TRAVEL's `CHECKMESH` does (rebuild when the
  95.4 % radius or phase extent changes by more than 5 %, or P0 changes).
* Placement: one kick of length D2 = FLL/NS at the middle of each section of drifts and quadrupoles
  (TRAVEL's half step - kick - half step), i.e. uniform slicing with NS slices.
* Elliptical beams: TRAVEL scales x, y to a round beam (EPSQ); a 3D solver needs no scaling.
* Adjacent bunches (card 24 words 6, 8): periodic boundary in z or image bunches in the 3D solver.
* **N5 (optional):** an r-z rings-of-charge solver in xfields for round bunched beams, faster than 3D
  FFT and like-for-like with TRAVEL.
* Coulomb-law model (X1): not planned.
