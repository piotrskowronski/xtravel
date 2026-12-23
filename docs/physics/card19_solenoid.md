# Card 19 - solenoid (`SolenoidTrv`)

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

Port of TRAVEL's `SUBROUTINE SOLENOID` and `SUBROUTINE SOLO` (`src/Solenoid.f90`, commit `d452ecc`)
as RayRun calls them for card 19. Kernel: `xtravel/beam_elements/elements_src/solenoid_trv.h`;
element: `xtravel.beam_elements.SolenoidTrv`; deck translation: `xtravel.lattice.elements_from_deck`.
Validation: M6 harness group 6h (`tests/m1_cases.py`, `SOLENOID`), 29 cases 0 ULP.

## Card

`19 L B "label";` with L the length [m] and B the field [kG]. ESETUP: `DATA(I+1) = L`,
`DATA(I+2) = B * 0.1` [T]. ISPHYSICAL and ADDPHYSICAL('SOLENOID').

## Structure (RayRun card 19)

`[APPLYAPERTURE]`, NS times `SOLENOID(D2)` with `D2 = FLL / NS`, `[APPLYAPERTURE]`, then the OPTIONS
block, as for drifts and quadrupoles. `SOLENOID(D2)` is `SOLO(D2/2)`, then `SPACECHARGES(D2)`,
`DECAY(D2)` and `RFPHASE(D2)` if active, then `SOLO(D2/2)`.

## Equations of SOLO(DLEN, B), per alive particle, in TRAVEL's order

With P1 = P0 (1 + dp), beta from P1 and the particle mass, VV = beta c:

* B /= 0:
  * VZA = VV / sqrt(1 + tan^2 x' + tan^2 y')
  * KH = 0.5 B (q Q0) / (P1 GEVC) (K = B q / (2 p), the Larmor wave number), KHL = DLEN KH
  * C = cos KHL, S = sin KHL; SOK = S / KH, or DLEN (1 - KHL^2/6) if KHL < 0.01 (signed, Q30);
    SK = S KH
  * focusing, the same in both planes: (x, x') -> (C x + SOK x', -SK x + C x'), likewise (y, y')
  * rotation by KHL: x = C x1 + S y1, y = -S x1 + C y1, the same for (x', y')
  * VZB from the new angles; DT1 = DLEN ln(VZB/VZA) / (VZB - VZA), the time of flight for a v_z
    that changes linearly with s from VZA to VZB; 0 if VZB == VZA (Q31)
  * phase += TWOPIFREQ (DT1 - DT0), DT0 = DLEN / (beta0 c)
* B = 0: a drift (x += DLEN x', time DLEN / v_z), bit-identical to DRIFT's half step.

The matrix is the hard-edge solenoid with its entry and exit edge kicks (Larmor-frame form
R(KL) F(KL)). Two consecutive pieces of the same field compose exactly into one piece of the summed
length (R commutes with F, which acts alike on x and y), so the NS sections and half steps are
not an approximation of the matrix; only the time of flight and the space-charge kicks depend on the
slicing.

## Quirks

* **Q30:** for KHL < 0 (H- with B > 0, or any negative field) the series is used at any abs(KHL):
  SOK too small by 5e-4 at abs(KHL) = 0.5, 1 % at 1.0, 6 % at 1.5.
* **Q31:** particles with x' = y' = 0 stay so and neutral particles have K = 0: VZB == VZA, DT1 = 0,
  and the phase changes by minus the whole time of flight (-18.5 rad for 0.2 m at 3 MeV and 352 MHz).
  Measured on the handpicked beam: on-axis particle -18.509661 rad (expected -2 pi f L / v0 =
  -18.509661), drift 0.

## Bit-exactness

Same operation order as Fortran (left to right, `**2` as a product), no FMA (`trv_common.h`, D15).
The test cases cover both branches of Q30 (B > 0 and B < 0 with the H- beam, a weak field with
abs(KHL) < 0.01), Q31 (handpicked on-axis and neutral particles), B = 0, NS = 1, 2, 4, a strong
field (KHL ~ 1.5 per half step), the aperture around the solenoid, space charge between the half
steps, RF phase tracking (RFPHASE inside the solenoid, then a gap), and a chain with drifts and a
quadrupole. Beams: DTL (89 204 particles), handpicked, aperture boundary.

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

`xt.UniformSolenoid(length=L, ks=B/(B rho))` with its hard-edge fringes (expected; to be measured in
M4 like drift and quadrupole):

* same linear map (hard-edge solenoid with edges), in canonical px = P_x/P0 against TRAVEL's
  x' = P_x/P; xtrack's body is the exact solenoid Hamiltonian, so differences are second order in
  the angles plus the time-of-flight model (TRAVEL: v_z linear in s between the entry and exit
  values of each half step);
* B rho from the local P0 (N2): in a linac the reference momentum changes, so ks must be computed
  from the P0 at the solenoid;
* Q30 and Q31 are TRAVEL errors, not physics: a native solenoid does not have them, so the swap
  will show them on strong H- solenoids and on on-axis or neutral particles.
