# Card 2 - RF frequency change (`RFFrequencyTrv`)

*xsuite counterpart, model differences and the effect of a swap: `../element_map.md`.*

## TRAVEL

RdDeck (ESETUP): `DATA(I+1) = WORK(2)` [MHz]; `DATA(I+2) = WORK(3)` [%] if given (duty cycle).
RayRun card 2:

```
NEWFREQ = DATA(I+1) * 1.0D6
IF (NEWFREQ /= 0) THEN
   DO NR = 1, NORAYS                        ! alive particles only (CORD(7) == 0)
      CORD(5,NR) = CORD(5,NR) * NEWFREQ / FREQ
   ENDDO
   FREQ = NEWFREQ; HE1 = -TWOPI*FREQ/CLIGHT; WAVEL = CLIGHT/FREQ; TWOPIFREQ = TWOPI*FREQ
   DCYCLE = DATA(I+2) if 1e-6 <= DATA(I+2) < 100, else 0   ! power-loss output only
   CALL CHECKMESH
   CALL ONETRACK
ENDIF
```

Card 2 is ISPHYSICAL (Nu.f90): the OPTIONS block (ADJOURNINDX, AVGOUTPUT, RMSOUTPUT, aperture
reset) follows it, also when NEWFREQ = 0. It does not call ADDPHYSICAL (NELM unchanged).

The phase CORD(5) is an RF phase at FREQ, so rescaling it keeps the arrival time; everything that
uses FREQ afterwards sees the new value: drifts, quadrupoles and bends (TWOPIFREQ, HE1, built into
the elements), RF phase tracking (RFPHASE), gaps (WAVEL: E0T, CAY2), space charge (macro charge
IBEAM / FREQ at the next card 24; CHECKMESH: BL0 = BETA0 WAVEL).

## xtravel

* `RFFrequencyTrv` (collective, `cavity_trv.py`): phases of the alive particles
  `zeta * newfreq / freq` (the Fortran order), `state.freq = newfreq`, then CHECKMESH if space
  charge is set up. Without card 24, TRAVEL's CHECKMESH only builds mesh tables that card 24's own
  CHECKMESH rebuilds from the same values, so it is skipped.
* `lattice.elements_from_deck`: after a card 2 with NEWFREQ /= 0 the elements are built with the new
  TWOPIFREQ and HE1; `CavityTrv.twopifreq` records the TWOPIFREQ of its position (for the native
  swap's frame converters).
* The duty cycle is not used (it only scales the power-loss columns of the outputs).

Validation: M1 harness, group 6a (`tests/m1_cases.py` `RFFREQ`), 0 ULP against TRAVEL.

## Native xsuite equivalent

No element is needed: xsuite's zeta is a length, independent of any RF frequency. Each native gap
carries its own frequency (`xt.Cavity`, `RFGap`), and the frame converters use the TWOPIFREQ of
their position. A card 2 becomes: the following gaps get the new frequency.
