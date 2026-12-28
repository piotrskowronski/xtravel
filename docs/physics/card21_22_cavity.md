# Cards 21 and 22 - buncher cavity and RF phase tracking (`CavityTrv`)

*xsuite counterpart, model differences and the LINAC4 effect of a swap: `../element_map.md`.*

Port of TRAVEL's `SUBROUTINE CAVITY` (`src/Cavity.f90`), `RFPHASE` (`src/RFPhase.f90`), the
WC part of `AVGOUTPUT` (`src/AvgOut.f90`) and RayRun cards 21 and 22, commit `d452ecc`.
Code: `xtravel/beam_elements/cavity_trv.py` (Python: synchronous particle and beam state),
`elements_src/cavity_trv.h` (C: per-particle loop). Validation: `docs/validation/m1_1d_cavity/`,
`docs/validation/m1_1e_rfphase/` (0 ULP, M1 tests 1d and 1e).

## Beam-level state

The cavity reads three global quantities that other parts of TRAVEL change:

| TRAVEL | changed by | xtravel |
|---|---|---|
| `P0` (REFVALUES_MOD) | every cavity: `P0 = NEWP0` | `particles._p0c` (all rows, raw write) |
| `RFPHI`, `RFPH` (RFVALUES_MOD) | card 21 (`RFPH = DATA`, `RFPHI = 0`); each drift and quadrupole section `RFPHASE(D2)` while `RFPH /= 0`; each cavity | `TrvState.rfph`, `.rfphi` |
| `WC` (CENTERVALUES_MOD) | `AVGOUTPUT` before the first card and after every physical card | `TrvState.wc` |

`xtravel.lattice` creates one `TrvState` per tracking and adds, per card:
card 21 -> `RFSwitchTrv`; drift/quad -> `[aperture], body, RFPhaseTrv (if RFPH /= 0), [aperture],
AvgOutTrv`; card 22 -> `CavityTrv, AvgOutTrv`. The snapshots carry P0, RFPHI and WC, and a
bit-exact comparison (`passes(max_ulp=0)`) requires them to be identical to TRAVEL's dump.

* `RFPHASE(DLEN)`: `RFPHI = RFPHI + TWOPI*FREQ*DLEN / (BETA0*CLIGHT)`, BETA0 from P0, once per
  section (between the two halves; the order relative to the particle push does not matter,
  RFPHI does not touch particles).
* `WC = (sum of ENERGY(NR) over alive particles, in row order) / NGOOD`, ENERGY =
  `SQRT(CORD(9)**2 + P1**2) - CORD(9)`. The sum must be sequential
  (`np.add.accumulate`); numpy's pairwise `np.sum` changes WC by up to 17 ULP on the DTL beam.

## CAVITY: the synchronous particle (Python, `CavityTrv.track`)

```
IF (NGOOD <= 0) RETURN                      ! P0 unchanged if nothing is alive
BETA0 = P0/SQRT(P0**2+MASS**2); BG0 = P0/MASS; GAMMA0 = SQRT(BG0**2+1); WSYNC = MASS*(GAMMA0-1)
GVOLT = VOLT*1.D-9
IF (RFPH /= 0 .AND. RFPHI == 0)  RFPHI = DPHI          ! "first" cavity after card 21
ELSE IF (RFPH /= 0):
   BETAA = SQRT(WC**2 + 2*WC*MASS)/(WC+MASS); GAMMAA = 1/SQRT(1-BETA0**2)       (Q2)
   RFPHI = RFPHI - TWOPI*RFPH
   RFPHI = RFPHI + E0LTP*SIN(RFPHI) / (1000*MASS*BETAA**2*GAMMAA*GAMMAA**2)
   RFPHI = RFPHI - TWOPI*INT(RFPHI/TWOPI)
ALPHA = RFPHI (RFPH /= 0) or DPHI
NEWSYNC = WSYNC + CHARGE*GVOLT*COS(ALPHA); NEWGAMMA0 = NEWSYNC/MASS + 1
NEWBG0 = SQRT(NEWGAMMA0**2 - 1); NEWP0 = NEWBG0*MASS
BL0 = BETA0*WAVEL; E0T = HARM*GVOLT/BL0; TWOPIE0T = TWOPI*E0T; CAY2 = (HARM*TWOPI/BL0)**2
```

Python floats are IEEE doubles and `math.cos/sin/sqrt` are the libm functions gfortran calls;
the order of operations is the Fortran one. Fortran does not trap: `SQRT` of a negative number,
`COS(inf)` and division by zero give NaN/inf, which the Python wrappers `_sqrt`, `_cos`, `_sin`,
`_div` reproduce instead of raising. `INT()` is emulated as gfortran does it on x86-64
(`fortran_int`: truncation; NaN, inf and out-of-range values give -2^31, checked with gfortran).

## CAVITY: the particles (C, `CavityTrvKick`, loop RAYCALC22)

Per alive particle, with the old P0 still in `p0c`:
`P1 = P0(1+dp)`, `W1 = ENERGY`, `BG = P1/M1`, `BGX = BG x'`, `BGY = BG y'`,
`ALPHA = HARM*phi + (RFPHI or DPHI)`, `ARG = 0.25 CAY2 (x^2+y^2)`,
`XI0 = 1 + ARG(1 + ARG(0.25 + ARG/36))`, `DW = Q GVOLT COS(ALPHA) XI0`, `WF = W1 + DW`;
`WF <= 0`: KILLPARTICLE ('STOPPED IN BUNCHER CAVITY', CORD(7) = NELM); otherwise
`BGF = SQRT(WFM(2+WFM))`, `BETAV` from `W1 + DW/2`, `CON = TWOPIE0T Q/M1`,
`XI1OKR = 0.5 + ARG(0.25 + ARG/24)`, `DEL = -CON SIN(ALPHA) XI1OKR (1 - BETAV BETA0)/BETAV`,
`x' = (BGX + DEL x)/BGF`, `y' = (BGY + DEL y)/BGF`, `P1 = SQRT(WF(2 M1 + WF))` (AMOMENT),
`dp = (P1 - NEWP0)/NEWP0`. Then `P0 = NEWP0`. Position and phase do not change (thin gap).

Writing `P1 = SQRT(WF**2 + 2 M1 WF)` instead (algebraically equal) changes dp of 12.3 % of the
DTL particles by up to 853 749 ULP: dp is a difference of nearly equal numbers.

## Interaction with apertures and output

Card 22 applies no aperture (RayRun calls no APPLYAPERTURE there) but is a physical card, so
RayRun's OPTIONS block still switches a one-shot aperture (`13 1`) off: the cavity "uses up" the
aperture (test `aperture_consumed`). MULTVOLT (card 99) is not ported (card refused).

## Card 16 - RF phase coupler (`RFCouplerTrv`)

RayRun card 16: `IF (RFPH /= 0) RFPHI = RFPHI + DATA(I+1)`, with DATA = word 2 x DEGREE (RdDeck).
Used in the CCDTL decks (+180 deg between the two tanks of a module fed by one klystron). Without
RF phase tracking (`RFPH = 0`) the card does nothing. Collective helper `RFCouplerTrv`, which
touches only `TrvState.rfphi`. Tested at 0 ULP (M1 1e, decks `coupler` and `output_cards`).

Cards 36-39 (beam output in XLS, DAT, DST, TXT format) only write files (`XLSWRITE`, `DATWRITE`,
`DSTWRITE`, `TXTWRITE` read CORD and P0, change nothing) and are translated to nothing.

## Card 27: electrostatic accelerator column (AccColumn.f90, d452ecc)
Card: `27 L[m] V[MV] a[cm]`. Field region L + 4a (CORRL = 2a each side), NSI = 2 NSLOC half steps
of DLEN = (L + 4a) / NSI. On axis (El-Kareh, two apertures), with T = z / a, TL = (z - L) / a:
PHIO = TL atan(TL) - T atan(T), potential q (E a / pi) PHIO + PHISHIFT, E = V / L, and its
derivatives PHI1..PHI4 give the third-order kick
x' -> x' - C1 DLEN (1 + x'^2) / (PHI - C1 PHI2 x^2) (PHI1 x' + PHI2 x + PHI3 x' x^2 + PHI4 x^3).
Particle energy W = PHI 1e-9 at the end of each half step; phase from the transit times
(log-mean velocity). Reference: PHISHIFT(0) = WSYNC [GeV] - 0.5 q V 1e-9 is used with potentials in
V (Q41b), so the reference energy collapses. RayRun's NSLOC: 0 when (L + 4a) / NS > 2a (Q41a).
Port: `trv_accl`, D40.

## Native xsuite equivalent

*Summary and status of all elements: `../element_map.md`.*

**Status (M4.4, 2026-12-22):** N1 is implemented as `RFGap` (D28; prototype in xtravel,
`beam_elements/rf_gap.py`, `elements_src/rf_gap.h`, `proposals/rf_gap.md`) and swapped for every
LINAC4 gap (`native.NativeGap`, phase from TRAVEL's synchronous particle, D30):
`validation/m4_4_gap/report.md`. Measured at the PIMS end (MEBT -> PIMS with space charge): with
`RFGap` radial_model 1, rms sizes and emittances within 0.2 %, +0.27 keV mean energy, 14 of 89200
particles lost differently; with `xt.Cavity`'s physics (radial_model 0) 3600 more particles lost and
the y emittance x4.7. Single gap: `RFGap` = the NumPy model to rounding; the NumPy model with
TRAVEL's approximations = `CavityTrv` to rounding; K with gamma (Q24) is the whole physics
difference (5e-4 of the rms energy kick).

**N3 (2026-12-27, D31, `validation/m4_4_n3/report.md`):** `TrvState.reference = "synchronous"`
(`native.set_reference`) replaces WC by the synchronous energy WSYNC in the RFPHI correction, so the
gap phases depend on P0 only; `native.freeze_gap_phases` then fixes them in advance (bit-identical
to computing them during tracking: the native line needs no beam-dependent bookkeeping). LINAC4: the
phases move by at most 1.2e-3 deg (DTL), 6e-5 deg (CCDTL), 7e-8 deg (PIMS); the beam moments by
<= 1e-5 relative, no particle lost differently: 100-1000 times below the element-model differences
of the combined swap. Default `"beam"` stays bit-exact TRAVEL.

`xt.Cavity` + `xt.ReferenceEnergyIncrease` reproduce only the longitudinal part of TRAVEL's gap.
For an equivalent native model, xtrack needs:

* **N1, a thin RF gap element** with, per particle:
  * energy gain q V T cos(phi) I0(K r) with K = 2 pi f/(beta gamma c) (TRAVEL: `DW = Q GVOLT COS(ALPHA)
    XI0`, `XI0` the series of I0, `CAY2 = (HARM 2 pi / (beta0 lambda))^2` from the reference);
  * radial kick from the I1 term evaluated at the mid-gap velocity (TRAVEL: `DEL = -CON SIN(ALPHA)
    XI1OKR (1 - BETAV BETA0)/BETAV`, `CON = 2 pi E0T Q/M1`, `XI1OKR` the series of I1(Kr)/(Kr));
  * x', y' rescaled by the momentum change (automatic in xtrack once px is updated and p0c follows);
  * the particle stopped if its energy becomes negative.
  (`xt.RFMultipole` cannot give axially symmetric RF focusing: D28.)
* **N3, the reference through the gap**: TRAVEL updates P0 from the synchronous particle (energy
  gain q V cos(phi_s)) and advances the RF phase RFPHI along the line, correcting it at each gap with
  the beam's mean kinetic energy WC (card 21). xtrack's zeta already measures the delay relative to a
  reference moving at beta0 c, so a gap's `lag` is the phase seen by the reference particle. Native
  route: run the synchronous particle once (TRAVEL's formulas, or one reference particle tracked by
  xtrack) and set every gap's `lag` and every `ReferenceEnergyIncrease` dp0c from it; card 16 adds
  its value to the following lags. This equals TRAVEL when WC equals the synchronous energy; TRAVEL's
  beam-following reference itself would need a collective element (not standard xsuite physics).
* Constants: xsuite's (CODATA 2018), with the correct H- mass (M4.1).
