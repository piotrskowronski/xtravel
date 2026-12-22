# Cards 13 and 15 - aperture constraints (`ApertureTrv`)

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

Port of TRAVEL's aperture handling, commit `d452ecc`: RayRun cards 13 and 15, the calls of
`APPLYAPERTURE` around physical elements, and `APPLYAPERTURE` / `KILLPARTICLE`
(`Aperture_mod.f90:131-230`, `Beam_mod.f90:35-100`). Kernel:
`xtravel/beam_elements/elements_src/aperture_trv.h`; element: `xtravel.ApertureTrv`; state
machine: `xtravel.lattice._ApertureState`. Validation: `docs/validation/m1_1c_aperture/` (M1 1c).

## The cards set state; physical elements apply it

* **Card 13** `13 on [keep]`: `CAP = (on /= 0)`, `KEEPAP = (keep /= 0)`; keep is read only if
  the card has exactly 3 words (ESETUP), otherwise 0.
* **Card 15** `15 r [a b c w h [file]]` [cm]: resets every shape, then sets
  `QAP(0) = r^2` (circle), `QAP(1:2) = a^2, b^2` (ellipse, both > 0), `QAP(3) = c^2/2`
  (hyperbola), `QAP(4:5) = |w|, |h|` (slits), each only if > 0 (RdDeck ESETUP computes the
  squares, RayRun the selection). Word 8 (aperture from a file, interpolated in TOTLEN) is
  refused: no deck uses it.
* **Physical elements** (ported: card 3 drift, card 5 quadrupole) do
  `IF (CAP) CALL APPLYAPERTURE` before their body and again after it. Then, in RayRun's
  OPTIONS block for every physical card: `IF (CAP .AND. .NOT. KEEPAP) CAP = .FALSE.` So
  `13 1` applies to the **next physical element only** (entry and exit), `13 1 1` until `13 0`.
* Losses are only checked at element entry and exit: a particle may leave the aperture inside
  an element and come back.

`elements_from_deck` reproduces this: a physical card becomes `[ApertureTrv, body,
ApertureTrv]` while CAP is on, `[body]` otherwise.

## APPLYAPERTURE and KILLPARTICLE

For each active shape in this order (circle, ellipse, hyperbola, vertical slit, horizontal
slit), every particle still alive is lost if

| shape | Fortran | C |
|---|---|---|
| circle | `CORD(1)**2 + CORD(3)**2 > R2` | `x * x + y * y > r2` |
| ellipse | `CORD(1)**2/A2 + CORD(3)**2/B2 > 1` | `(x * x) / a2 + (y * y) / b2 > 1` |
| hyperbola | `ABS(CORD(1)*CORD(3)) > K` | `fabs(x * y) > k` |
| slits | `ABS(CORD(1)) > W`, `ABS(CORD(3)) > H` | `fabs(x) > w`, `fabs(y) > h` |

A particle on the boundary survives (strict `>`); a NaN position passes every test
(comparisons with NaN are false). Applying all shapes to one particle before the next gives
the same losses as TRAVEL's one loop per shape, because a particle's fate depends only on its
own coordinates, and KILLPARTICLE does not change x and y.

`KILLPARTICLE` keeps x and y and sets `x' = y' = phase = 0`, `dp = -1` and
`CORD(7) = NELM`, **the number of the physical element** (ADDPHYSICAL increments NELM for
every physical card), not the card number; `ELMNAME(NELM)` maps it to the card, as DEADRAY.XLS
shows. In xsuite: `state = LOST_TRV`, `at_element = NELM`, values set with raw setters. The
DEADRAY.XLS line and the DEADRAYS counter are output only and are not ported.

## Tests

Decks (`tests/m1_cases.py`, `APERTURE`): each shape alone, all at once, one-shot vs keep,
switching on/off and redefining, aperture on without a shape; through drifts and quadrupoles.
Beams: DTL (14 000 to 85 000 of 89 204 particles lost depending on the deck), hand-picked,
and `aperture_beam`: particles on each boundary and 1 ULP either side, with x' = y' = 0. On
the circle, `x*x == r^2` holds bit-exactly for the on-boundary particle, so the test separates
`>` from `>=`. Criterion: 0 ULP for survivors, identical loss set and CORD(7), and lost
particles' rows bit-identical.

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

`xt.LimitEllipse` (circle, ellipse), `xt.LimitRect`, `xt.LimitRectEllipse` placed at the entry and
the exit of each element the aperture covers (TRAVEL tests nowhere else; one-shot apertures `13 1`
cover the next physical element only, D17). Nothing to add to xtrack. Differences: particles exactly
on the boundary (strict or non-strict inequality), state codes, and xtrack's optional loss
refinement (switch it off to keep TRAVEL's loss positions). Aperture from file (card 15 word 8):
`xt.LimitPolygon` per element.
