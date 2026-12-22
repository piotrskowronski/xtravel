# Card 3 - drift (`DriftTrv`)

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

Port of TRAVEL's `SUBROUTINE DRIFT` (`src/Drift.f90`, commit `d452ecc`) as RayRun calls it
for card 3. Kernel: `xtravel/beam_elements/elements_src/drift_trv.h`; element:
`xtravel.DriftTrv`; deck translation: `xtravel.lattice.elements_from_deck`.
Validation: `docs/validation/m1_1a_drift/` (0 ULP, M1 test 1a).

## Equations, in TRAVEL's order of operations

RayRun (card 3): `D2 = FLL / NS`, then `CALL DRIFT(D2)` NS times. Inside DRIFT, with
`h = 0.5 * D2` (HALFDLEN) and TRAVEL's constants (`CLIGHT = 299792458`):

| step | Fortran (`Drift.f90`) | C (`drift_trv.h`) |
|---|---|---|
| reference beta | `BETA0 = P0 / SQRT(P0**2 + MASS**2)` (48) | `p0 / sqrt(p0*p0 + mass*mass)`, p0 = `p0c`, mass = `mass0` |
| reference speed | `V0 = BETA0 * CLIGHT` (50) | `beta0 * TRV_CLIGHT` |
| half length | `HALFDLEN = 0.5D0 * DLEN` (53) | `0.5 * (length / (double) ns)` |
| reference time | `DT0 = HALFDLEN / V0` (56) | `halfdlen / v0` |
| position | `CORD(1) = CORD(1) + HALFDLEN * CORD(2)` (90, 181), same for y | `x + halfdlen * px` |
| particle beta | `BETAP`: `P1 = P0 * (1 + CORD(6))`, `P1 / SQRT(P1**2 + CORD(9)**2)` (`Beam_mod.f90:184-185`) | `p0c * (1 + delta)`, mass = `chi` |
| longitudinal speed | `VZ = BETAP * CLIGHT / SQRT(1 + TAN(CORD(2))**2 + TAN(CORD(4))**2)` (101, 186) | same, `tan` from libm |
| time | `DT = HALFDLEN / VZ` (104, 189) | `halfdlen / vz` |
| phase | `CORD(5) = CORD(5) + TWOPIFREQ * (DT - DT0)` (107, 192) | `zeta + twopifreq * (dt - dt0)` |

Each section is two such half steps. `TWOPIFREQ = TWOPI * FREQ`, or 1 if FREQ = 0
(`TravMain.f90:366-372`); it is an element field (`twopifreq_from_freq`).
Lost particles (`CORD(7) /= 0`) are skipped; the kernel tests `state > 0` itself, because
xtrack's serial per-particle loop does not.

Note Q1 (`travel_quirks.md`): the position update treats x' as a slope, the speed as an angle
(`tan`). Reproduced as is.

## Between the two half steps (not in `DriftTrv`)

`Drift.f90:139-153`: space charge (`SPACECHARGES`, if card 24), decay (`DECAY`), and `RFPHASE`
(if card 21). Without them, particles are independent and the NS sections are 2 NS identical
half steps per particle, which is what the kernel does (`n_half_steps = 2 * ns`). For space
charge (M1 1f), the line will split the drift into elements with `n_half_steps = 1` and put the
SC kick between them. `TOTLEN`, `TIME` (Q7) and `ONETRACK` (single-particle output) are
bookkeeping, not ported. Quadrupole-fringe length corrections (RayRun, `PRETYPE == 5`) are out
of scope (X2).

## Bit-exactness

* Same operation order as Fortran (left to right; `**2` as a product; no reassociation).
* No FMA: gfortran and xobjects both compile for baseline x86-64. `trv_common.h` refuses to
  compile when `__FMA__` is defined (e.g. `-march=native`), because GCC would then contract
  `a*b + c` (D15).
* Discrimination: on the DTL beam, replacing the two half steps of a 0.5 m drift by one step
  `x + L x'` changes x of 5.1 % of the particles, by up to 16 ULP. The 0-ULP result therefore
  checks the operation order, not only the formula.

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

`xt.Drift(model="expanded")` is equivalent to TRAVEL's drift and needs no change (measured in M4.2,
`validation/m4_2_drift/`):

* position: x += L px/(1+delta) = L x' with x' = P_x/P (D12), identical to TRAVEL;
* time of flight: path factor 1 + (x'^2 + y'^2)/2 against TRAVEL's sqrt(1 + tan^2 x' + tan^2 y');
  the difference, (x'^4 + y'^4)/3 - (x'^2 + y'^2)^2/8 + ..., is 4th order (<= 5e-6 on LINAC4
  moments);
* `xt.Drift(model="exact")` adds the 3rd-order term L x' (x'^2 + y'^2)/2 that TRAVEL lacks; it is the
  better physics at 3 MeV and changes the MEBT results by 0.1-0.3 %.

Coordinates: a TRAVEL beam enters native elements through `ToNativeTrv` (px = x'(1+delta),
zeta = -beta0 c phi/(2 pi f)); for a fully native line, convert once at the start
(`coords.particles_from_beam(frame="native")`).
