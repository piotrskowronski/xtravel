# Card 20 - beam rotation (native `xt.Rotation`)

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

## TRAVEL

RdDeck: `DATA(I+1) = WORK(2) * DEGREE` (angle in rad). RayRun card 20:

```
CSV = COS(ANGLE); SNV = SIN(ANGLE)
DO NR = 1, NORAYS                      ! alive particles only (CORD(7) == 0)
   x  =  x  * CSV + y  * SNV ;  y  = -x  * SNV + y  * CSV
   x' =  x' * CSV + y' * SNV ;  y' = -x' * SNV + y' * CSV
ENDDO
CALL ONETRACK                          ! single-particle output (card 35), not ported
```

Manual, section 20: "the rotation is taken in a clockwise sense about the beam axis".

Card 20 is ISPHYSICAL (Nu.f90), so RayRun's OPTIONS block follows it (ADJOURNINDX, AVGOUTPUT
with WC, RMSOUTPUT, and `IF (CAP .AND. .NOT. KEEPAP) CAP = .FALSE.`), but it calls neither
ADDPHYSICAL (NELM unchanged) nor APPLYAPERTURE. A one-shot aperture (`13 1`) before it is used up
without being applied (Q13).

## Port

xtrack's `Rotation(rot_s_rad=ANGLE)` runs `SRotation_single_particle`:
`x_hat = cos*x + sin*y; y_hat = -sin*x + cos*y`, the same for (px, py), on alive particles only,
with `cos`/`sin` from libm (as gfortran) on CPU contexts. In the TRAVEL frame (D12) px and py hold
x' and y', so this is TRAVEL's arithmetic operation for operation (`-a*b` and `-(a*b)` are the same
IEEE value). It is the first native xsuite element in a `*Trv` lattice (D22); `xt.SRotation` gives
the same numbers but is deprecated.

`xtravel.lattice`: card 20 -> `[Rotation, AvgOutTrv]`, plus the CAP reset. `lattice.PHYSICAL`
(ISPHYSICAL: OPTIONS block, printed AvgOut/RMSOut rows) and `lattice.ADDS_ELEMENT` (ADDPHYSICAL:
NELM) are now separate sets.

## Tests

M1 1h (`tests/m1_cases.py` ROTATION, `tools/m1_elements.py 1h`): 90 deg, a generic angle and back,
kept slits through a rotation (losses after it carry the NELM of the following drift), a one-shot
aperture used up by the rotation (Q13), and space charge around a rotation; 0 ULP on the dtl,
handpicked and boundary beams (the SC case without the boundary beam: Q16). LINAC4 MEBT (D22): 0 ULP.

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

Already native: `xt.Rotation(rot_s_rad=angle)` is used in the `*Trv` lines (D22), 0 ULP against
TRAVEL on Linux. In a fully native line it is used as is (it rotates x, y, px, py, which in the native
frame equals rotating x' and y').
