# Card 5 - quadrupole (`QuadrupoleTrv`)

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

Port of TRAVEL's `QUADRUPOLE`, `QUADR` (`src/Quadrupole.f90`) and `FOCUS` (`src/Focus.f90`),
commit `d452ecc`, as RayRun calls them for card 5 without fringe fields. Kernel:
`xtravel/beam_elements/elements_src/quadrupole_trv.h`; element: `xtravel.QuadrupoleTrv`;
deck translation: `xtravel.lattice.elements_from_deck`.
Validation: `docs/validation/m1_1b_quadrupole/` (0 ULP, M1 test 1b).

## Card and driver

Card 5 data (after RdDeck's unit conversion): FLL [m], BSTRENGTH pole-tip field [T], PAPER
aperture radius [m], entry fringe flag and steps, exit fringe flag and steps. RayRun:
`D2 = FLL / NS`, then `CALL QUADRUPOLE(D2, BSTRENGTH, PAPER)` NS times. A card with either
fringe flag set is refused (scope exclusion X2); then D2 is never shortened and `QUADFRINGE`
never runs.

`QUADRUPOLE(DLEN)`: `HALFDLEN = 0.5 DLEN`, `H1 = BSTRENGTH / RAPER` [T/m]; then
MULTIABERRATIONS, QUADR(HALFDLEN), [SC, decay, RFPHASE], QUADR(HALFDLEN), MULTIABERRATIONS.

* `MULTIABERRATIONS` returns at once unless card 25 has set a multipole coefficient `DB`.
  Card 25 is in no deck and has no port, so a deck containing it is refused: the call is a
  no-op for every accepted deck and is not in the kernel.
* `QUADC` (Colton) never runs: `QUADRUPOLE` sets `COLTON = .FALSE.` on entry (Q3, X3).

## QUADR, per particle, in TRAVEL's order

With `h` = HALFDLEN, `C1 = H1 * CLIGHT * 1.E-9`, `DT0 = h / (BETA0 * CLIGHT)`:

| step | Fortran (`Quadrupole.f90`) | C (`quadrupole_trv.h`) |
|---|---|---|
| rigidity | `P1 = P0 * (1 + CORD(6))`; `CAYSQ = C1 * CORD(8) / P1` (139, 144) | `charge_ratio` holds CORD(8) (D12) |
| speed before | `VZ1 = BETAP * CLIGHT / SQRT(ABS(1 + TAN(XP)**2 + TAN(YP)**2))` (152) | same, with `fabs` |
| x plane | `FOCUS(+CAYSQ, h)`, `X = R1 X + R2 XP`, `XP = R3 X + R4 XP` (158-160, old X, XP) | `QuadrupoleTrv_focus` |
| y plane | `FOCUS(-CAYSQ, h)`, same (164-166) | |
| speed after | `VZ2 = ... SQRT(1 + TAN(XP')**2 + TAN(YP')**2)` (168, no ABS) | no `fabs` |
| time | `VZ = 0.5 * (VZ1 + VZ2)`; `DT = h / VZ` (170-171) | |
| phase | `CORD(5) += TWOPIFREQ * (DT - DT0)` (180) | |

`FOCUS(K2, L)`: `K = SQRT(ABS(K2))`, `KL = K L`;
* `K2 == 0`: drift matrix (1, L; 0, 1), return (charge state 0, zero field);
* `K2 > 0`: `R1 = COS(KL)`, `R3 = -SIN(KL) * K`; `K2 < 0`: `R1 = COSH(KL)`, `R3 = SINH(KL) * K`;
* `R2 = L (1 - K2 L**2 / 6)` if `|K2| < 0.001` (Taylor), else `R2 = -R3 / K2`; `R4 = R1`.

`**2` is a product in gfortran; `-SIN(KL) * K` is `-(SIN(KL) * K)` (same value, sign is exact).
BETAP is computed once per particle: CORD(6) and CORD(9) do not change in QUADR.

## Card 25 aberrations (MULTIABERRATIONS), before the first and after the second QUADR

```
MMAX = last NM with DB(NM) /= 0 (0: return); COSM, SINM = COS, SIN(ANG(1:MMAX))   ! libmvec, Q40
alive: DBX = DBY = DBT = DBC = 0, DBS = 1
   DO NM = 1, MMAX: IF (DB(NM) /= 0) DBX += DB (DBC COSM - DBS SINM); DBY += DB (DBC SINM + DBS COSM)
                    DBT = DBC x + DBS y; DBS = DBS x - DBC y; DBC = DBT
   CAYSQ = H1 CLIGHT 1E-9 CORD(8) / P1;  x' -= CAYSQ DLEN DBY;  y' += CAYSQ DLEN DBX
```

(DBS + i DBC runs through (x - i y)^(NM-1) up to a phase: DB(NM) is the relative NM-pole error.)
With SC the halves are separate elements: `half_offset` tells `QuadrupoleTrv` whether its first half
step is a first (aberration before) or a second half (aberration after).

## Fringe fields (QUADFRINGE), card 5 words 5-8

RayRun: entrance flag -> QUADFRINGE(ENFRNG, B/PAPER, 2 PAPER, .TRUE.), SPACECHARGES(2 PAPER),
RFPHASE(2 PAPER) before the first aperture; exit likewise after the last; body D2 = (FLL - 4 or 2
PAPER) / NS. Drifts: FLL - PAPER next to a fringed quadrupole, by TRAVEL's SAVEd ENFRNG / EXFRNG (Q39c).

```
CAYSQ0 = H1 (CHARGE Q0) / (P0 GEVC); EL = DLEN / (2 N2); AP = +-CAYSQ0 / DLEN, AST = 0 or CAYSQ0
CSN = -AP / ABS(AP)**(1/3)             ! Q39a: must be **(2/3); the map is then abs(AP) too strong
IS = 1 .. 2 N2: BC = AST + AP EL (IS-1); ZAX = CSN BC / AP; ZBX = CSN (EL + BC/AP); DZX = ZBX - ZAX
   FAC1 = DZX^2 (2 ZAX + ZBX)/6, FAC2 = DZX^2 (ZAX + 2 ZBX)/6, TPX = CSN DZX (ZAX + ZBX)/2
   x = (1+FAC1) x + (DZX/CSN) x';  x' = TPX x + (1+FAC2) x'
   y = (1-FAC1) y + (DZX/CSN) y';  y' = -TPX y + (1-FAC2) y'
   [THIRD: + SX, SXP, SY, SYP, cubic in (x, x', y, y'), QuadFringe.f90:104-213]
   phase += HE1 EL (1/BETA0 - 1/BETAP)
```

Check of Q39a (linear ramp to K = 99.8 /m^2 over 4 cm): exact R = (0.9735 0.0395; -1.975 0.9471);
TRAVEL N2 = 4: (43.6 0.44; -21105 65.4); with the 2/3 exponent: (0.9735 0.0395; -1.975 0.9471).

## Bit-exactness

* Each half step is `n_half_steps = 2 NS` calls of QUADR, as in DriftTrv; for SC (M1 1f)
  the line will split the quadrupole into half-step elements with the kick between them.
* Discrimination: on the DTL beam, writing `R(2) = SIN(KL)/K` (algebraically equal to
  `-R(3)/K2`) instead of TRAVEL's form changes x for 18.8 % of particles (up to 2048 ULP),
  x' 6.1 %, y 11.2 %, y' 3.4 % (one 45 mm quadrupole, NS = 1). The 0-ULP result checks the
  exact form of the matrix, not only the optics.
* Branch coverage (hand-picked and DTL beams): focusing (+31.4 T/m) and defocusing
  (-53.1 T/m) in x, Taylor branch (1e-4 T/m), `K2 == 0` (zero field, and the neutral particle),
  opposite charge (focusing and defocusing planes swap), NS = 1, 2, 4, and a 3-quadrupole
  cell with drifts.

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

* Per element, `xt.Quadrupole(model="mat-kick-mat")` (what `adaptive` selects for a pure quadrupole)
  applies TRAVEL's thick matrix: x, x', y, y' agree to rounding (M4.3). The time of flight differs:
  TRAVEL uses dt = h / ((vz1 + vz2)/2) (speeds at the two ends of each half section, a trapezoid
  for the path), xtrack integrates the path h + (1/2) integral of (x'^2 + y'^2) along the
  trajectory; the difference is second order in the angles times (K h)^2 (checked analytically,
  `tools/m4_quad.py`).
* Strength: TRAVEL fixes the gradient G = BSTRENGTH / PAPER [T/m]; xtrack's k1 is normalised to the
  reference momentum, k1 = G c q0 / P0 [1/m^2] with P0 in eV/c (c 1e-9 with P0 in GeV/c). In an
  accelerating line P0 changes at every gap, so k1 must be set per quadrupole from P0 at its position.
  Today: compute it from a reference run, or use `xtravel.native.GradientQuadrupole` (a collective
  wrapper that sets k1 from the particles' P0, D26). Proposed for xtrack (N2 in the element map): an
  option to give the gradient and let the kernel use the local p0c.
* Each particle sees K^2 = k1 chi/(1+delta), equal to TRAVEL's CAYSQ = G c q / P for particles of the
  reference mass; multi-mass beams (LINAC3) need a check of xtrack's chi convention.
* Exact kinematics: `mat-kick-mat-exact` (agrees with `drift-kick-drift-exact`, 200 kicks): 3rd order
  in the angles, large in the MEBT (4.6e-3 of the rms in y after one quadrupole at 3 MeV).
* Measured on LINAC4 (M4.3, `validation/m4_3_quadrupole/`): `mat-kick-mat` moves the moments by
  <= 7e-6 and loses nobody differently; `mat-kick-mat-exact` changes them by 1e-4 to 7e-4 and 16
  particles are lost differently, all from the MEBT.
* Fringe fields (X2): `edge_entry_qint1/2` (hard-edge fringe) if ever needed.
