# TRAVEL elements and their xsuite counterparts

*Kept up to date with every port (M1-M3) and every native swap (M4). Sources: RayRun.f90 (card
types), the TRAVEL manual, `linac4_inventory.md`, `linac3_inventory.md`, the physics files in
`physics/`, the M4 reports in `validation/m4_*`. xsuite versions: xtrack 0.122.0, xfields 0.28.2.*

Every element has one section with the same sub-sections:

* **TRAVEL**: the element as TRAVEL implements it.
* **xtravel**: the bit-exact port (or the native element used directly).
* **xsuite counterpart**: the closest native xtrack / xfields element today.
* **Model differences**: what differs between TRAVEL and that native element.
* **LINAC4 effect**: effect of replacing the TRAVEL model by the native one on the LINAC4 model
  (MEBT -> DTL -> CCDTL -> PIMS chained from 3 MeV, 62-65 mA, and the transfer line). **Measured** =
  M4 swap done (numbers from its report); **expected** = estimate, not yet measured. For scale,
  TRAVEL's own 1-ULP noise is <= 4e-9 on beam moments (`validation/m4_1_constants`).
* **Native xsuite equivalent**: what to use, or what to add to xtrack / xfields, so that the linac
  can be modelled equivalently with native xsuite elements only (D1: general physics goes to
  xtrack/xfields, without TRAVEL's quirks).

The ultimate goal is linac modelling with native xsuite elements only (D27); xtravel is the middle
step and the reference. Every change proposed below (N1-N8) is opt-in: new elements, or new fields
whose defaults keep today's behaviour bit for bit, so that nothing changes for the high-energy
machines (PSB, PS, SPS, LHC, FCC). The native model must agree with xtravel closely even for the most
complex models and studies; the "LINAC4 effect" sub-sections record how close it is.
* **Physics file**: details of the TRAVEL model and of the port.

## What native xsuite needs, in short

| # | Change in xtrack / xfields | For | Priority for LINAC4 |
|---|---|---|---|
| N1 | Thin RF gap with transit-time factor, radial I0 energy dependence and I1 RF focusing (Panofsky / TRACE-3D gap), energy kick at the mid-gap velocity | card 22 | essential: first-order transverse effect |
| N2 | Magnet strengths defined by field (gradient, B) and the local reference momentum, so that k1, k0 follow P0 along an accelerating line | cards 4, 5 (and 18, 26) | essential in a linac (P0 changes at every gap); workaround: set k1 per element from the design P0 |
| N3 | Reference momentum that follows the synchronous particle through each gap (a `ReferenceEnergyIncrease` computed from the gap instead of set by hand), and gap phases referred to the synchronous particle | cards 21, 22 | essential; workaround: compute dp0c and lags once from a reference-particle run |
| N4 | `SpaceCharge3D` reading beta0 / gamma0 from the particles at every kick (today fixed when built), and a mesh that follows the beam size | card 24 | essential with acceleration |
| N5 | An r-z (rings of charge) space-charge solver as a fast alternative to 3D FFT PIC for round bunched beams | card 24 | useful: speed, and a like-for-like comparison |
| N6 | Pole-face curvature (1/R) term and TRANSPORT-style second-order edge in the bend edge model | card 4 edges | small (transfer line) |
| N7 | A beam-shift element for x', y' and dp offsets (constant in x', not in px) | card 7 | small (misalignment studies) |
| N8 | Field-map tracking with RF and electric fields (2D r-z and 3D) | cards 40-59 | LEBT and chopper only |

Drift, quadrupole matrix, apertures and the beam rotation need nothing new: native elements are
equivalent (measured or exact).

---

# Part 1 - Ported to xtravel

## Card 3 (and card 4 with B = 0): drift

### TRAVEL
`DRIFT` (`Drift.f90`): per half section x += L x', y += L y'; time of flight
dt = L / (beta c) sqrt(1 + tan^2 x' + tan^2 y').

### xtravel
`DriftTrv`, 0 ULP (M1 1a).

### xsuite counterpart
`xt.Drift` with model `expanded` (default) or `exact`.

### Model differences
Expanded: same x and y (x += L px/(1+delta) = L x'); path factor 1 + (x'^2 + y'^2)/2, which
differs from TRAVEL's at 4th order in the angles. Exact: x += L x'/sqrt(1 - x'^2 - y'^2) (3rd order)
and the exact path length. TRAVEL reads x' as a slope in the position and as an angle (tan) in the
time of flight (Q1).

### LINAC4 effect
**Measured (M4.2).** Expanded: moments <= 5e-6, mean energy <= 5e-4 keV, no particle lost
differently; transfer line <= 1.5e-7. Exact: 57 particles lost differently in the MEBT (37 more
survive), rms sizes and emittances change by 0.1-0.3 % through the linac; transfer line <= 7e-5.
The MEBT (divergences up to 31 mrad at 3 MeV) makes the difference. Verdict: TRAVEL approximation
(paraxial position update).

### Native xsuite equivalent
`xt.Drift(model="expanded")` is equivalent: nothing to add. `exact` is the better physics at 3 MeV
and would change the MEBT results at the 0.1 % level.

### Physics file
`physics/card03_drift.md`

## Card 5: quadrupole

### TRAVEL
`QUADRUPOLE` / `QUADR` (`Quadrupole.f90`): per half section the thick linear matrix in (x, x')
with the particle's own K^2 = G c q / P (gradient G = BSTRENGTH / PAPER); time of flight from the
mean of the longitudinal speeds at the two ends of the half section; MULTIABERRATIONS (card 25)
before the first and after the second half. Optional fringe fields (words 5-8): QUADFRINGE over
2 PAPER at each flagged end, linear ramp in 2 N2 steps, body shortened to FLL - 2 or 4 PAPER, the
neighbouring drifts by PAPER. The fringe map is wrong by a factor AP = K / (2 PAPER) (Q39).

### xtravel
`QuadrupoleTrv` (aberrations: libmvec cos/sin as TRAVEL's build, Q40), `QuadFringeTrv`; 0 ULP (M1
1b, 6l; ALLCARDS).

### xsuite counterpart
`xt.Quadrupole` with model `mat-kick-mat` (what `adaptive` selects for a pure quadrupole) or
`mat-kick-mat-exact`; in M4.3 wrapped as `xtravel.native.GradientQuadrupole` (D26), which sets
k1 = G c 1e-9 q0 / P0 from the actual P0 before every track.

### Model differences
`mat-kick-mat`: the same matrix as TRAVEL (x, x', y, y' agree to rounding, 2e-15 of the rms on a
single MEBT quadrupole); the path length is integrated along the trajectory, where TRAVEL uses a
trapezoid (speeds averaged at the ends): the phases differ at second order in the angles times
(K h)^2, verified against the analytic difference to 3e-15 rad. `mat-kick-mat-exact`: exact
kinematics, 3rd order in the angles (4.6e-3 of the rms in y after one 5.6 cm MEBT quadrupole at
3 MeV, 5e-7 at 160 MeV). Neither has TRAVEL's Colton aberrations (dead code, X3). Fringes: xsuite's
`edge_entry_active` / `edge_exit_active` (hard-edge fringe integrals) are a different model; a TRAVEL
deck with fringe flags gives unphysical results (Q39) and should be compared with xsuite fringes only
after a TRAVEL fix. Card 25 errors: `knl` / `ksl` of the quadrupole (order NM - 1, rotated by ANG).

### LINAC4 effect
**Measured (M4.3).** `mat-kick-mat`: moments <= 7e-6, mean energy <= 4e-3 keV, centroid phase
<= 5e-5 deg in the linac, no particle lost differently; transfer line <= 6e-7 on moments, centroid
phase -2.9e-4 deg (the systematic trapezoid term over 34 quadrupole halves). `mat-kick-mat-exact`:
16 particles lost differently in the MEBT (14 more survive), moments change by 1e-4 to 7e-4
through the linac (less than the exact drift: 12 m of quadrupoles against 58 m of drifts); transfer
line <= 1.3e-6. Verdict: equivalent (mat-kick-mat); TRAVEL approximation (paraxial) against exact.

### Native xsuite equivalent
`xt.Quadrupole(model="mat-kick-mat")` is equivalent per element. What is missing is N2: k1 is
normalised to the reference momentum, so along an accelerating line every quadrupole needs
k1 = G c q0 / P0(s) with P0 at its position. Today: compute it per element from a reference
run (or with `GradientQuadrupole`, a collective wrapper); proposed for xtrack: an option to give the
gradient [T/m] and let the kernel use the local p0c. Fringe fields (X2), if ever needed:
`edge_entry_qint1/2` of `xt.Quadrupole` (hard-edge fringe), to be compared with TRAVEL's
`QUADFRINGE`.

### Physics file
`physics/card05_quadrupole.md`

## Card 4 (N = 0, BDB = 0): bending magnet body

### TRAVEL
`BEND`, exact-geometry branch: every particle on its exact circular arc of radius
P GEVC / (B q Q0) (sagitta geometry), y as a drift, phase from the path length; a particle with
|SINT2| >= 1 or neutral is lost. The matrix branch (field index N or BDB not 0) is not ported and
refused (Q22; fixed in the user's TRAVEL as F6).

### xtravel
`BendTrv`, 0 ULP (M1 1i, M3 transfer line).

### xsuite counterpart
`xt.Bend` / `xt.RBend` (models `bend-kick-bend`, `rot-kick-rot`, `mat-kick-mat`), k0 and h.

### Model differences
Exact (`bend-kick-bend`) is the same physics in the horizontal plane; TRAVEL's vertical plane is a
drift (no vertical focusing for N = 0, as in xtrack with k1 = 0). No geometric loss in xtrack.

### LINAC4 effect
**Expected:** transfer line only. Same first-order optics; differences at 2nd-3rd order in angle and
dp; rms divergences in the transfer line are below 1 mrad, so <= 1e-6 on moments. To measure
after the cavity.

### Native xsuite equivalent
`xt.Bend(model="bend-kick-bend")` with k0 = h = 1/rho at the local P0 (N2 as for the quadrupole:
the field is fixed, k0 must follow P0). Field index N: k1 = -N h^2 (Q22 shows what TRAVEL's
matrix branch should give). Geometric loss: an aperture after the bend.

### Physics file
`physics/card04_bend.md`

## Card 4 edges, with card 17: bend fringe fields

### TRAVEL
`BENDFRINGE`: TRANSPORT first- and second-order edge map with pole-face angle, pole-face
curvature (1/R), gap and fringe integrals LAY1, LAY2. Without card 17 the first-order kick is
computed and discarded (Q21).

### xtravel
`BendFringeTrv` (no-op without card 17, as TRAVEL), 0 ULP.

### xsuite counterpart
Edge parameters of `xt.Bend` (`edge_entry_model` `linear` / `full`, `edge_entry_angle`,
`edge_entry_hgap`, `edge_entry_fint`) or `xt.DipoleEdge`.

### Model differences
xtrack `full`: exact Hamiltonian edge; `linear`: first-order kick; no pole-face curvature term,
different second-order terms from TRANSPORT's.

### LINAC4 effect
**Expected:** every LINAC4 transfer-line deck wraps its bends in `17 1` / `17 0`, so TRAVEL applies
the second-order edges. Differences from the pole-face curvature and higher orders; small at
160 MeV; to measure with the bend.

### Native xsuite equivalent
`edge_entry_model="full"` with angle, hgap = half gap, fint = LAY1 (and LAY2 through
`edge_entry_qint`-like terms if needed). N6: add the pole-face curvature term to xtrack's edge.
TRAVEL's Q21 behaviour (no edge without card 17) should not be copied.

### Physics file
`physics/card04_bend.md`

## Card 7: beam shift

### TRAVEL
`SHIFT`: adds dx, dx', dy, dy', dphi, dp to every alive particle.

### xtravel
`ShiftTrv`, 0 ULP.

### xsuite counterpart
`xt.XYShift` (x, y), `xt.ZetaShift` (phase); no element for angle or momentum offsets.

### Model differences
xsuite shifts the frame (opposite sign) and has no x', y' or dp offset.

### LINAC4 effect
**Expected:** none for positions and phase (same additions). Used in the transfer-line
misalignment and dispersion studies.

### Native xsuite equivalent
x, y: `xt.XYShift(dx=-dx, dy=-dy)`; phase: `xt.ZetaShift(dzeta = beta0 c dphi / (2 pi f))`. Angles
and dp: `xt.FirstOrderTaylorMap` with a constant vector gives offsets in px and ptau, equal to
TRAVEL's x' and dp offsets only to first order in delta; N7: a small shift element in xtrack.

### Physics file
`physics/card04_bend.md`

## Cards 13 and 15: apertures

### TRAVEL
`APPLYAPERTURE` at the entry and exit of each physical element while the aperture is on
(circle, ellipse, rectangle); lost particles keep CORD(7) = element number.

### xtravel
`ApertureTrv` and the aperture state machine in `xtravel.lattice` (D17), 0 ULP.

### xsuite counterpart
`xt.LimitEllipse`, `xt.LimitRect`, `xt.LimitRectEllipse`.

### Model differences
Same tests; strict or non-strict inequality may differ on the boundary; own state codes; xtrack can
refine the loss position (`allow_loss_refinement`). Aperture from file (card 15 word 8) refused.

### LINAC4 effect
**Expected:** identical losses except for particles exactly on the boundary (none seen).

### Native xsuite equivalent
Place a `Limit*` element at the entry and the exit of every element covered by the aperture
(TRAVEL tests nowhere else); nothing to add.

### Physics file
`physics/card13_15_aperture.md`

## Card 20: beam rotation

### TRAVEL
Rotation of (x, y) and (x', y') by an angle.

### xtravel
Native `xt.Rotation` (D22), 0 ULP against TRAVEL on Linux (M3 MEBT and transfer line).

### xsuite counterpart
`xt.Rotation` (used as is).

### Model differences
None: same formula, cos and sin from libm.

### LINAC4 effect
None (already native).

### Native xsuite equivalent
`xt.Rotation`; nothing to add.

### Physics file
`physics/card20_rotation.md`

## Card 22: buncher cavity / RF gap

### TRAVEL
`CAVITY`: thin gap. Synchronous particle: energy gain q V cos(phi_s), new P0. Particles: energy gain
q V T cos(phi) I0(K r) (`XI0`), radial RF (de)focusing from the I1 term (`DEL`, computed at the
mid-gap velocity), x' and y' rescaled by the momentum change, particle stopped if its energy
becomes negative.

### xtravel
`CavityTrv` (Python: synchronous particle and phase; C: particles), 0 ULP (M1 1d).

### xsuite counterpart
`xt.Cavity` + `xt.ReferenceEnergyIncrease` (`xt.RFMultipole` cannot give axially symmetric RF
focusing, D28); the new `RFGap` (M4.4).

### Model differences
`xt.Cavity` gives a longitudinal kick only: no radial dependence of the energy gain, no transverse
RF focusing, no transit-time factor (it is in the voltage), the reference momentum changes only
where a `ReferenceEnergyIncrease` with a set dp0c is placed.

### LINAC4 effect
**Expected: large** (RF defocusing in every DTL, CCDTL, PIMS period). **Measured** (M4.4,
2026-12-22, `validation/m4_4_gap/report.md`; LINAC4 MEBT -> PIMS chained with space charge, every
gap swapped, the rest `*Trv`):
* `xt.Cavity` physics (no radial terms; `RFGap` radial_model 0): 3600 more particles lost (8957 of
  89200 lost differently), y emittance +370 %, x +120 %, mean energy +9 keV at the PIMS end; the
  three MEBT bunchers alone give sigma_y +85 %. Not usable for a linac.
* `RFGap` radial_model 1 (Panofsky thin gap, K with gamma, exact Bessel functions): rms sizes
  and emittances within 0.2 % (largest: erms_phiw -0.22 %, sig_w -0.15 %), mean energy +0.27 keV,
  14 particles lost differently; per particle 4-6 % of the beam rms (space charge amplifies the
  gap difference). Single gap: the whole difference is K with gamma (Q24), 5e-4 of the rms energy
  kick at sigma = 1.5 mm at every energy; the Bessel series truncation matters only at 3 MeV with
  large beams.
* Swap mechanics (frame converters around every unchanged `CavityTrv`, variant gap_roundtrip):
  ULP level, as the 1-ULP study.

### Native xsuite equivalent
`RFGap` (D28, `proposals/rf_gap.md`; prototype in xtravel): `xt.Cavity`'s fields plus
`radial_model = 1`, `transit_time_factor`, `update_p0c = 1`. Energy gain q V T I0(K r) sin(psi),
K = 2 pi f / (beta0 gamma0 c); radial kick q V T k cos(psi) [I1(Kr)/(Kr)] (1 - beta_m beta0)/beta_m x
at the mid-gap velocity; p0c follows the synchronous particle (q V T sin(phase_ref)); particles
stopped in the gap are lost (-60). In xtravel, `native.NativeGap` sets the phase from TRAVEL's
synchronous particle (card 21 RFPHI or DPHI): psi = alpha + pi/2, voltage = sign(CHARGE) VOLT (D30).
Still to do natively: the reference phase without TRAVEL's beam-following RFPHI (N3, below), and
the move of `RFGap` to the xtrack fork (user's decision).

### Physics file
`physics/card21_22_cavity.md`

## Card 21: RF phase tracking (synchronous particle)

### TRAVEL
`RFPHASE` and the cavity's phase logic: RFPHI accumulates 2 pi f L / (beta0 c) along drifts and
quadrupoles; at each gap the synchronous phase is advanced and corrected with the mean kinetic energy
WC of the beam (`AVGOUTPUT`), then P0 follows the synchronous particle.

### xtravel
`RFPhaseTrv`, `RFSwitchTrv`, `TrvState` (collective, Python), 0 ULP (M1 1e).

### xsuite counterpart
None as such: xtrack's zeta is the delay relative to a reference moving at beta0 c, so a cavity's
`lag` is the phase seen by the reference particle; p0c changes only at `ReferenceEnergyIncrease`
(or with an `EnergyProgram`).

### Model differences
TRAVEL's reference follows the beam (WC) during tracking; xtrack's reference is fixed in advance.

### LINAC4 effect
**Expected:** cannot be swapped alone; comes with the cavity (M4.4). The WC dependence makes
TRAVEL's phases depend on the beam (current, losses).

### Native xsuite equivalent
N3: (a) standard approach: run the synchronous particle once (TRAVEL's formulas, or xtrack tracking a
single reference particle) and set every gap's `lag` and every dp0c from it: equivalent to TRAVEL when
WC equals the synchronous energy; (b) to reproduce TRAVEL exactly, a beam-following reference
(a collective element computing dp0c from the beam mean), which is not standard xsuite physics.

**Measured (2026-12-27, D31, `validation/m4_4_n3/report.md`):** (a) implemented as
`TrvState.reference = "synchronous"` + `native.freeze_gap_phases`. LINAC4 MEBT -> PIMS with space
charge: gap phases change by <= 1.2e-3 deg, beam moments by <= 1e-5 relative, no particle lost
differently (TRAVEL elements and native elements alike); phases frozen in advance are bit-identical
to phases computed during tracking. Expected "equivalent when WC = WSYNC": confirmed, the beam
dependence of TRAVEL's phases is negligible for LINAC4. With N3 the native LINAC4 model
(`native_n3`: exact drift, mat-kick-mat-exact quadrupole, RFGap panofsky, phases fixed in advance)
needs no TRAVEL bookkeeping and stays within 0.4 % of TRAVEL in rms sizes and emittances.

### Physics file
`physics/card21_22_cavity.md`

## Card 24: space charge, rings of charge

### TRAVEL
`SCHEFF`: r-z rings-of-charge PIC (elliptical beams scaled to round), field tables from ring Green's
functions (`SCHEFFINIT`), mesh rebuilt from the beam size when it changes by more than 5 % or when
P0 changes (`CHECKMESH`), adjacent bunches optional; one kick per section between the half steps.
The Coulomb-law model (negative current, X1) is not ported.

### xtravel
`SpaceChargeTrv`, `SpaceChargeSetupTrv`, 0 ULP (M1 1f, 1g).

### xsuite counterpart
xfields `SpaceCharge3D` (3D FFT PIC), `SpaceChargeBiGaussian` (frozen Gaussian).

### Model differences
r-z rings against 3D PIC on a Cartesian mesh; `SpaceCharge3D` fixes beta0 / gamma0 (Lorentz scaling
of the bunch length) when built, and its grid is fixed, where TRAVEL rebuilds both as the beam
accelerates and changes size.

### LINAC4 effect
**Expected:** differences in rms sizes and emittance growth at 62 mA that depend on mesh and slicing;
size unknown (the main open physics comparison, M4.5).

### Native xsuite equivalent
N4: `SpaceCharge3D` taking beta0 / gamma0 from the particles at each kick and a grid adapted to the
beam (as `CHECKMESH`); kick length = section length, at the middle of each section (as TRAVEL);
`install_spacecharge_frozen`-like installation with the same NS slicing. N5 (optional): an r-z solver
in xfields for round beams (faster, and like-for-like with TRAVEL). Adjacent bunches: periodic
boundary in z of the 3D solver.

### Physics file
`physics/card24_spacecharge.md`

## Card 16: RF phase coupler

### TRAVEL
RFPHI += value (deg) when RF phase tracking is on (CCDTL: +180 deg between the tanks of a module).

### xtravel
`RFCouplerTrv` (collective), 0 ULP.

### xsuite counterpart
None needed: a fixed offset of the following gaps' phases.

### Model differences
None.

### LINAC4 effect
None (bookkeeping).

### Native xsuite equivalent
Add the value to the `lag` of every following gap (in N3's reference run).

### Physics file
`physics/card21_22_cavity.md`

## Card 17: second-order flag

### TRAVEL
Switches the second-order (TRANSPORT) parts of the bend and its edges on and off.

### xtravel
State in `xtravel.lattice`.

### xsuite counterpart
The choice of the bend and edge models.

### Model differences
See the bend sections.

### LINAC4 effect
See the bend edges.

### Native xsuite equivalent
Use the full models; no flag needed.

### Physics file
`physics/card04_bend.md`

## Card 23: step size

### TRAVEL
NS sections per element (two half steps each, space charge in between).

### xtravel
Slicing in `xtravel.lattice` (`n_half_steps`).

### xsuite counterpart
`line.slice_thick_elements` (uniform slicing), `num_multipole_kicks`.

### Model differences
None for single-particle optics; with space charge NS sets where the kicks are.

### LINAC4 effect
None by itself (numerical).

### Native xsuite equivalent
Uniform slicing into NS slices with the space-charge kick at the middle of each slice.

### Physics file
`physics/card03_drift.md`

## Cards 32-34, 36-39, 70: outputs and acceptance

### TRAVEL
Reference particle, centroid (AvgOut) and rms (RMSOut) printouts, beam files, acceptance.

### xtravel
`AvgOutTrv`, `RmsRowTrv`, the `validate` recorder; 70 and the file outputs are translated to nothing.
`AvgOutTrv` also computes WC, which card 21 needs.

### xsuite counterpart
`xt.ParticlesMonitor`, `line.track(..., log=...)`, Python on `xt.Particles`.

### Model differences
None (diagnostics), except that WC feeds TRAVEL's phase tracking (card 21).

### LINAC4 effect
None.

### Native xsuite equivalent
Monitors or Python; WC is not needed once N3 fixes the phases in advance.

### Physics file
`physics/card21_22_cavity.md` (WC), `physics/card04_bend.md` (RMSOut rows in bends, Q23).

## Constants (Params.f90)

### TRAVEL
Q0 = 1.6021892e-19 (CODATA 1973), GEVC typed to 8 digits, masses (MASSNHI for H-).

### xtravel
TRAVEL's values; `XTRAVEL_CONSTANTS=codata` selects CODATA 2018 (D24).

### xsuite counterpart
xtrack's constants (CODATA 2018); the particle mass is a property of `xt.Particles`.

### Model differences
7.8e-6 in Q0, cancelling everywhere except TRAVEL's rounded GEVC (-1.6e-9).

### LINAC4 effect
**Measured (M4.1):** moments <= 2e-8 (no physical effect). The H- mass of the input beam is the
real effect: the repository's linac beams carry 0.939 GeV (-3.1e-4): +34.5 keV at the PIMS exit,
28 more particles lost in the MEBT.

### Native xsuite equivalent
xsuite's constants; set `mass0` to the H- mass (m_p + 2 m_e - 14.35 eV).

### Physics file
`validation/m4_1_constants/report.md`

---

# Part 2 - TRAVEL elements not in xtravel

Not ported because no LINAC4 or LINAC3 deck of the repositories needs them (scope exclusions X1-X6 in
`presentation_notes.md`), unless marked. Model differences and LINAC4 effect do not apply (not used
in the LINAC4 model unless stated); each section gives the use, the counterpart and the native route.

## Card 1: rms beam addition (random)

### Used in
No deck.

### TRAVEL
RANDADD (RandAdd.f90): per alive particle a point uniform in the (x, x') ellipse of semi-axes
SPREAD(1:2) (sqrt(1 - u1), 2 pi u2), likewise (y, y'), a phase uniform in +-SPREAD(5) and a
momentum uniform in PSHIFT +- SPREAD(6) P0; stopped if P1 <= 0. 6 RANDOM_NUMBER per particle.

### xtravel
`RandomAddTrv` (`beam_elements/random_trv.py`, NumPy), xtravel's seeded generator (`TrvRandom`,
PCG64; `elements_from_deck(..., seed=)`) drawing in TRAVEL's order (D39). Bit-exact without spreads
(M1 6r); with spreads statistical (`test_random_statistical`: moments within 5 standard errors; a
5 % change of a spread fails at 14 sigma). TRAVEL's own runs are not reproducible (Q50).

### xsuite counterpart
None.

### Native xsuite equivalent
Python on `xt.Particles` (add random numbers to the coordinates).

## Card 2: RF frequency change

### Used in
No LINAC4 or LINAC3 deck; EOS Path Manager example (M6, test lattice 1).

### xtravel
`RFFrequencyTrv` (M6, 2026-12-22): phases rescaled, FREQ changed for everything after the card;
M1 harness group 6a.

### xsuite counterpart
The frequency of each `xt.Cavity` / `RFGap` (per element); zeta does not depend on a frequency.

### Native xsuite equivalent
No element: the following gaps get the new frequency (the frame converters use the TWOPIFREQ of
their position).

### Physics file
`physics/card02_rf_frequency.md`

## Card 6: slit

### Used in
LINAC3 ITL spectrometer; EOS LINAC3 ITL and LEBT decks (M6, test lattices 2, 3).

### TRAVEL
`SLIT` (Slit.f90): a particle is lost if (c1/h1)^2 + (c2/h2)^2 > 1, with c1, c2 two of x, x', y, y',
phase, dp (codes 1-6; a code 0 or a half opening 0 drops the term). With the optional words 6-12
the particles outside get a random addition (RANDADD, as card 1) instead of being lost. Card 6 needs
5 words (RDNEW).

### xtravel
`SlitTrv` (M6, 2026-12-22), without random addition (refused until card 1 is ported); M1 harness
group 6c, 21 cases 0 ULP (half the beam cut in x, ellipses, phase-dp, no-cut cases).

### xsuite counterpart
`xt.LimitRect` (one coordinate limited); for x' or dp, `xt.LongitudinalLimitRect` covers zeta and
pzeta only.

### Native xsuite equivalent
`LimitRect` for x or y slits; a slit in angle or momentum needs a small element (or Python). Needed
for LINAC3 ITL.

### Physics file
`physics/card06_08_30_beam_cuts.md`

## Card 8: beam scale

### Used in
No LINAC4 or LINAC3 repository deck; EOS LINAC3 ITL argon deck (M6, test lattice 2).

### TRAVEL
`CORD(1:6) = CORD(1:6) * DATA(I+1:I+6)` for the alive particles (x, x', y, y', phase, dp); 7 words.

### xtravel
`ScaleTrv` (M6, 2026-12-22); M1 harness group 6b, 12 cases 0 ULP.

### xsuite counterpart
None.

### Native xsuite equivalent
Python (or `xt.FirstOrderTaylorMap` with a diagonal matrix).

### Physics file
`physics/card06_08_30_beam_cuts.md`

## Card 9: repeat

### Used in
No repository deck; ALLCARDS (nested, in the MEBT and the chicane).

### TRAVEL
`9 N` opens a block (at most 4 nested), `9 0` closes it; RayRun jumps back to the card after the
opening one N - 1 times. Card 9 is ISPHYSICAL: the OPTIONS block (filter, ADJOURNINDX, AVGOUTPUT,
RMSOUTPUT, aperture reset) follows every pass of both cards; a jump-back pass is numbered as the
opening card (Q35).

### xtravel
`lattice.execution_order` unrolls the blocks (TRAVEL's numbering included); the cards are then built
once per pass. The comparison pairs repeated snapshot keys by occurrence. M1 group 6i (`repeat`,
`repeat_nested`, `repeat_sc`, `repeat_filter`), 0 ULP; ALLCARDS 0 ULP (M6, 2026-12-28).

### xsuite counterpart
Line construction in Python (repeat a list of elements).

### Model differences
None (bookkeeping), except the OPTIONS block of every card 9 pass: an AVGOUTPUT (WC for card 21, the
phase folding of card 98) and the continuous filter of card 82.

### Native xsuite equivalent
Python: repeat the element list when building the line.

## Card 10: absorber

### Used in
No deck.

### TRAVEL
ABSORBER (Absorber.f90): per half section ENERGYLOSS (Bethe-Bloch with density effect, energy
loss along the path DS, phase from the transit times), SOLO(D2/2) with TWOPIFREQ = 0, then
TWOPIFREQ = TWOPI * FREQ, then MULTISCAT if the Moliere parameter is not 0 (4 GAUSSDEV per
particle, polar Box-Muller with a SAVEd deviate). Q53.

### xtravel
`EnergyLossTrv`, `MultiScatTrv` (C `trv_energyloss`, `trv_multiscat`), `SolenoidTrv`,
`TwopifreqResetTrv`; Gaussian deviates from `TrvRandom.gauss` (GAUSSDEV's order and saved deviate).
Without scattering bit-exact (M1 6q, ALLCARDS); with scattering statistical (5 % change of the
Moliere parameter fails at 16 sigma).

### xsuite counterpart
xcoll (`EverestBlock`).

### Native xsuite equivalent
xcoll; different scattering model, to compare if needed.

## Card 11: MAFIA 3D field integration

### Used in
No deck.

### TRAVEL
RdDeck reads 24 words, then checks `INQUIRE(FILE=FNAME)` with FNAME a local of ESETUP that this
card never sets (blank): TRAVEL always stops, "CANNOT OPEN FILE". RayRun's branch is commented out
anyway (INTEGIN / INTEG). Q49.

### xtravel
Refused like TRAVEL (DeckError at the card), M6 test `test_deck_errors`.

### xsuite counterpart
`xt.BorisSpatialIntegrator`, `xt.SplineBoris` (static magnetic maps only).

### Native xsuite equivalent
N8 for electric and RF fields.

## Card 12: reference particle definition

### Used in
No repository deck; ALLCARDS (end: re-reference to the mean energy, phase 10 deg).

### TRAVEL
Sets a new reference: DPHI = PHI0 - NEWPHI0 is added to every phase, dp is recomputed against the
new P0 (given, or from the kinetic energy word), and the global CHARGE and MASS are replaced (0 if the
card is short, Q33). Not ISPHYSICAL, but it calls AVGOUTPUT and RMSOUTPUT itself (no ADJOURNINDX).

### xtravel
`RefParticleTrv` (`beam_elements/reference_trv.py`, C kernel `ref_particle_trv.h` for the particle
loop) + `AvgOutTrv`; it also sets the particles' `mass0`, `q0` (TRAVEL's MASS, CHARGE in the TRAVEL
frame, read by the drift, quadrupole, bend and solenoid kernels) and `TrvState` mass, charge, phi0.
M1 group 6i (`ref_p0`, `ref_energy`, `ref_charge`, `ref_short`), 0 ULP; ALLCARDS 0 ULP.

### xsuite counterpart
`line.particle_ref`; changing the reference momentum of a beam: `Particles.update_p0c_and_energy_deviations`.

### Model differences
None in physics: the particles' momenta do not change, only the reference.

### Native xsuite equivalent
`particles.update_p0c_and_energy_deviations(p0c=...)` between line segments (a reference phase shift is a
`zeta` shift). Not an element.

## Card 14: arbitrary R matrix

### Used in
No repository deck; ALLCARDS (end: two isolated first-order rows and one 30-word row with
second-order terms under card 17).

### TRAVEL
One row per card: CORD(NROW) = sum R(NROW, i) CORD(i) [+ sum_{i <= j} T(NROW, i, j) CORD(i) CORD(j)
with card 17 and the 30-word form], deck units cm, mrad, cm, mrad, % (phase, sic), %. Consecutive
rows are meant to build a full matrix through RAY2, which is shared by all particles (Q36): only an
isolated row is right. ISPHYSICAL, no ADDPHYSICAL, no aperture.

### xtravel
`MatrixRowTrv` (`beam_elements/matrix_trv.py`, NumPy in Fortran order; PRETYPE / NEXTYPE from the
builder, RAY2 in `TrvState.ray2`); M1 group 6j, 8 cases x 3 beams, 0 ULP (the Q36 chain included);
ALLCARDS 0 ULP (M6, 2026-12-28).

### xsuite counterpart
`xt.FirstOrderTaylorMap`, `xt.SecondOrderTaylorMap`.

### Model differences
TRAVEL's row is in (x, x', y, y', phase, dp) and applies per row; a full matrix in TRAVEL does not
work (Q36). The xsuite maps are full 6D maps in canonical variables.

### Native xsuite equivalent
A Taylor map with the (single) row converted to xsuite's canonical variables (x' = px / (1 + delta),
phase = -zeta 2 pi f / (beta0 c)); for a full matrix, what the user meant, not what TRAVEL does.

## Card 18: sextupole

### Used in
No repository deck; ALLCARDS (chicane centre, 0.005 kG, card 17 on).

### TRAVEL
SEXTUPOLE: NS sections of two half steps of SEXT with SC, decay and RFPHASE between them, aperture
before and after. SEXT is a drift unless card 17 is on, and its kick lacks the step length (Q37).

### xtravel
`SextupoleTrv` (C kernel `sextupole_trv.h`); M1 group 6k, 7 cases x 3 beams (one excluded: TRAVEL
crashes), 0 ULP; ALLCARDS 0 ULP (M6, 2026-12-28).

### xsuite counterpart
`xt.Sextupole` (k2 = B'' / B rho with B'' = 2 B_tip / a^2).

### Model differences
Q37: TRAVEL's kick is 25x the physical one at NS = 1 and grows with NS; first order (no card 17):
none at all in TRAVEL.

### Native xsuite equivalent
`xt.Sextupole` with k2 from the field and the local P0 (N2). It will not reproduce TRAVEL (Q37):
the swap is a physics correction, to be shown as such.

## Card 19: solenoid

### Used in
No repository deck (the LINAC4 LEBT and LINAC3 ITL solenoids are field maps, card 46); EOS
LINAC3 LEBT decks (M6, test lattice 3).

### TRAVEL
`SOLENOID`/`SOLO` (Solenoid.f90): hard-edge solenoid, per half step the focusing matrix and a
rotation by K L (K = B q / (2 p)), time of flight with v_z linear in s between entry and exit;
NS sections with space charge and RFPHASE between the half steps, as the drift. Quirks Q30 (signed
small-angle test: H- uses the series at any K L) and Q31 (on-axis and neutral particles get minus
their whole time of flight as phase).

### xtravel
`SolenoidTrv` (M6, 2026-12-23); M1 harness group 6h, 29 cases 0 ULP (both Q30 branches, Q31,
B = 0, strong field, aperture, space charge, RF phase tracking, chain).

### xsuite counterpart
`xt.UniformSolenoid` (hard-edge, with fringes), `xt.VariableSolenoid`.

### Native xsuite equivalent
`xt.UniformSolenoid(length, ks = B / (B rho))` with B rho from the local P0 (N2). Same linear map;
differences expected at second order in the angles and in the time of flight, plus Q30/Q31, which a
native solenoid does not have. Swap not measured yet (no repository deck uses card 19).

### Physics file
`physics/card19_solenoid.md`

## Card 25: quadrupole options (aberrations, third-order fringes, Colton)

### Used in
No repository deck; ALLCARDS (skew-quadrupole and octupole errors on one cavity quadrupole; THIRD on
for the fringed quadrupole).

### TRAVEL
Not ISPHYSICAL. NM > 0: DB(NM) = word 3, ANG(NM) = word 4 [rad], kept until changed; every later
quadrupole gets kicks x' -= K dl DBY, y' += K dl DBX with DBX + i DBY = sum DB(NM) e^(i ANG) (x + i y)^(NM-1)
before and after each section. NM = 0: COLTON (reset by every QUADRUPOLE call: dead, Q3) and THIRD
(third-order terms in QUADFRINGE). NM > 20 writes out of bounds (refused).

### xtravel
Builder state (`lattice.py`), passed to `QuadrupoleTrv` (db, ang) and `QuadFringeTrv` (third); M1
6l, 0 ULP; ALLCARDS 0 ULP (M6, 2026-12-28).

### xsuite counterpart
`knl` / `ksl` on `xt.Quadrupole` (or a thin `xt.Multipole` at both ends of each slice).

### Model differences
TRAVEL's kicks scale with the particle's K (chromatic, charge state); xsuite's knl with delta as well.
Same expansion order.

### Native xsuite equivalent
knl[NM-1] + i ksl[NM-1] = K L DB(NM) e^(i ANG(NM)) (NM-1)! with TRAVEL's sign convention (to be
checked when M4 swaps a card-25 deck).

## Card 26: octupole impulse

### Used in
No repository deck; ALLCARDS (after cavity 7, 0.5 kG at 2 cm).

### TRAVEL
OCTUPOLE: NS sections of two half steps of OCTUP (thick-lens expansion to DLEN^5, with SC, decay
and RFPHASE between the halves), aperture before and after; works without card 17. The chromatic
term of the strength is dimensionally wrong (Q38).

### xtravel
`OctupoleTrv` (C kernel `octupole_trv.h`, gfortran's expansion of DLEN**n); M1 group 6k, 5 cases x
3 beams, 0 ULP; ALLCARDS 0 ULP (M6, 2026-12-28).

### xsuite counterpart
`xt.Octupole`, thin `xt.Multipole`.

### Model differences
On momentum: the thick-lens kick agrees with the thin lens to 0.1 % in the Q37 example. Off
momentum: Q38.

### Native xsuite equivalent
`xt.Octupole` (k3 = 6 B_tip / (a^3 B rho)) with the local P0 (N2).

## Card 27: accelerator column (electrostatic)

### Used in
No deck.

### TRAVEL
ACCCOLUMN / ACCL (AccColumn.f90): El-Kareh potential of two apertures (radius a) over L + 4a, NS
sections of two half steps (third-order paraxial kick, energy from the potential), SPACECHARGES,
RFPHASE between the halves. Broken (Q41): skipped when (L + 4a) / NS > 2a; otherwise the reference
potential mixes GeV and V and the reference energy collapses (P0 -> ~1e-6 GeV/c, most particles lost).

### xtravel
Ported as it is (D40): `AccColumnTrv` (C `trv_accl`, `beam_elements/acccolumn_trv.py`), RayRun's
NSLOC rule in `column_sections`. M1 6p (6 cases x 3 beams) and ALLCARDS (a skipped and a running
column, last in the deck) 0 ULP. A usable column needs the Q41 fix in TRAVEL first.

### xsuite counterpart
None.

### Native xsuite equivalent
A DC accelerating gap (N1 with f = 0) plus its focusing; not planned.

## Cards 28 and 30: N-dimension ellipse, ellipse (beam cuts)

### Used in
No repository deck; card 28 in the EOS LINAC3 ITL and LEBT decks (M6, test lattices 2, 3).

### TRAVEL
Card 30, `SELECT2D`: |gamma u^2 + 2 alpha u v + beta v^2| > epsilon in (x, x'), (y, y') or
(phase - mean, W - mean); plane < 0 kills, plane > 0 only counts. Card 28, `SELTWISS`: the same in
2, 4 or 6 dimensions from Twiss parameters (sigma matrix inverted by DTRM/MIGS), cut at the total
emittance; the phase is centred on the dead flag (Q25).

### xtravel
Card 30: `Select2DTrv` + `Select2DBlockTrv` (averages in TRAVEL's order), M6 2026-12-22; M1 harness
group 6d, 18 cases 0 ULP. Card 28: `SelectNDBlockTrv` (SELTWISS, DTRM, MIGS, ELGS statement by
statement in Python floats; Q25 reproduced) + `SelectNDTrv` (per-particle test), types 1, 2 (with
card 88) and 3; M1 harness group 6g, 24 cases 0 ULP (M6 2026-12-22). A card 28 with fewer than 12
words reads past DATUM in TRAVEL (Q29; it hangs in DTRM): refused.

### xsuite counterpart
None.

### Native xsuite equivalent
Python (select particles).

### Physics file
`physics/card06_08_30_beam_cuts.md`

## Card 29: linear accelerator flag

### Used in
No LINAC4 or LINAC3 repository deck.

### TRAVEL
`HE1 = 0` (word 2 = 0) or `HE1 = -2 pi FREQ / c`. The comment says the phase is then not updated, but
drifts and quadrupole bodies use TWOPIFREQ, not HE1: only bends (body), QUADC, QUADFRINGE and the
octupole read HE1 (Q26). Not ISPHYSICAL. A later card 2 sets HE1 from the new FREQ again.

### xtravel
`lattice.elements_from_deck` builds the following bends with HE1 = 0 (M6, 2026-12-22); M1 harness
group 6e, 12 cases 0 ULP.

### xsuite counterpart
-

### Native xsuite equivalent
Not needed.

## Card 31: decay

### Used in
No deck.

### TRAVEL
Card 31 sets DECAYON (NINT(DATA) /= 0 and a pion or muon in the beam, dead ones counted, 1 %);
then DECAY(DLEN) follows SPACECHARGES(DLEN) in every section of drift, quadrupole (and fringes),
bend, sextupole, octupole, solenoid, absorber, column and cards 40-71 (not in cavities or gaps).
DECAY: muons into electrons (Michel spectrum), pions into muons (two-body), isotropic in the rest
frame, boosted along the parent; x', y' = PLAB(1:2) / PC (direction cosines), mass changed. Q54.

### xtravel
`DecayFlagTrv` (card 31, at run time) and `DecayTrv` (NumPy, xtravel's generator, D39) after
every `SpaceChargeTrv` position; with card 31 on, the sections are split as for space charge.
Proton beam (decay stays off): 0 ULP (M1 6t, ALLCARDS). Pions and muons: by moments
(`test_random_statistical`, D42: worst 1.9 sigma; 10 % longer drifts fail at 12-21 sigma).

### xsuite counterpart
None.

### Native xsuite equivalent
Not needed for H- (stripping by residual gas or fields would be a new element).

## Card 35: single-particle tracking output

### Used in
No repository deck; ALLCARDS (output only, `NO_BEAM_EFFECT`, with 72, 81, 83, 86, 97; M6).

### xsuite counterpart
`xt.ParticlesMonitor`.

### Native xsuite equivalent
Monitor.

## Cards 40-59: 2D (r, z) and 3D (x, y, z) static and RF field maps

### Used in
LINAC4 LEBT (46), LINAC4 chopper on (50, 54); LINAC3 ITL (46).

### TRAVEL
RayRun: EBINIT2D (map read once per file; FLL cut to the map length; ZSTART centred; TSTART =
-(PHI0 + DPHI) / (2 pi f), or the previous map's TEND with card 80), NS2 sections (fewer than NS if
the half step would be shorter than the mesh step) of EBMAP2D(LL), SPACECHARGES(D2), RFPHASE(D2),
EBMAP2D(LL), the aperture before every section and after the last; TEND = 0 unless the next physical
card is a map of the same type. EBMAP2D: the reference first (one Runge-Kutta-Nystroem step in t per
mesh interval, the field of the interval taken as the mean of its two z lines, new P0), then every
particle (field linearly interpolated in r, the same z mean; E cos(wt), B sin(wt) for RF types);
particles outside the mesh, stopped (vz <= 0) or at v >= c are lost. Quirks Q44-Q47.

### xtravel
2D maps (cards 40-49) and card 80: `xtravel.fieldmap.read_map2d` (EBINIT2D's reader, list-directed
records, both orders), `FieldMapInitTrv`, `FieldMap2DTrv` (C kernel `trv_ebmap2d`), `FieldMapEndTrv`,
`RFAdjustTrv` (D37). M1 6o: 23 cases on synthetic maps (all ten types, card 80, SC, RFPHASE,
aperture, losses), 0 ULP; ALLCARDS 0 ULP; **LINAC4 LEBT deck** (`1.LEBT/lebt.txt`, three
solenoid maps, 8 mA SC, 10 239 particles): 0 ULP after every card, 118/118 rows (`test_m3.py`).
3D maps (cards 50-59): `read_map3d`, `FieldMap3DTrv` (C kernel `trv_ebmap3d`, QUAF in Fortran order
so TRAVEL's out-of-dimension reads match, Q48); M1 6o (13 3D cases) 0 ULP; **LINAC4 MEBT with the
chopper on** (`3.chopper/chopperon.txt`: 3D quadrupole and plate maps, 92 841 particles): 0 ULP after
every card, 1877/1877 rows (`test_m3.py`, opt-in).

### xsuite counterpart
Static magnetic maps: `xt.BorisSpatialIntegrator`, `xt.SplineBoris`; RF and electric maps: none.

### Native xsuite equivalent
N8: field-map integration with electric and RF fields in xtrack. Deferred (X4): the largest missing
piece for LEBT and chopper studies. Differences to expect against xtravel: TRAVEL's piecewise-constant
field per mesh interval (no z interpolation) and Q44-Q47.

## Cards 60-69: absorber with mapped field

### Used in
No deck.

### TRAVEL
EBINIT2D (as cards 40-49, but with DPHI alone: PHI0 ignored), then NS x [EBABS2D, SPACECHARGES,
DECAY, EBABS2D]: an older copy of EBMAP2D (fields from one z line, no step-size correction) with
the stopping power as a drag term in DIFABSEB / DIFABSB / DIFABSE. No random numbers, no aperture,
no RFPHASE, no NS2 reduction. Q52.

### xtravel
`FieldMapAbsTrv` (C `trv_ebabs2d`, SOLF in Fortran order through a flat offset). M1 6s (11 cases,
DTL beam and the handpicked beam moved off axis) and ALLCARDS 0 ULP. A particle on the axis
(x^2 + y^2 = 0, also with denormal x, y) makes TRAVEL read before SOLF: refused.

### xsuite counterpart
None.

### Native xsuite equivalent
Not planned.

## Card 71: RFQ quadrant field map

### Used in
No deck (LINAC4's RFQ is modelled in PARMTEQ).

### TRAVEL
EBINIT3DRFQ: one quadrant (x, y >= 0) of an RF electric field, mesh from the file header (limits,
steps; POSS, set on the file's first read only), even z step (EORU 0) or z listed per point
(EORU 1); EBMAP3DRFQ as EBMAP3D with |x|, |y| and the signs put back on Ex, Ey. NS2 from POSS(3, 3),
which then also applies to every later 3D map (Q48). A second card 71 on the same file sees a field
length from uninitialised locals and does nothing (EORU 0); a NaN coordinate crashes it (Q49).

### xtravel
`read_rfq`, `FieldMapRfqTrv` (C `trv_ebmap3drfq`, QUAF in Fortran order), D38; M1 6o (7 cases on
synthetic quadrupole maps, both EORU) 0 ULP; ALLCARDS 0 ULP.

### xsuite counterpart
None.

### Native xsuite equivalent
With N8 (field-map integration with RF electric fields).

## Card 72: envelope output

### Used in
No deck.

### xsuite counterpart
Python on monitors.

### Native xsuite equivalent
Python.

## Cards 80 and 81: RF phase synchronisation and field output for field maps

### Used in
With cards 40-59 only.

### xtravel
Card 80: `RFAdjustTrv` (sets RFADJUST, read by the next EBINIT2D), M1 6o 0 ULP. Card 81: output only
(FLDOUT file), no beam effect.

### xsuite counterpart
None.

### Native xsuite equivalent
With N8 and N3.

## Card 82: filter (charge state, energy window)

### Used in
LINAC4 MEBT commissioning deck; LINAC3 ITL 29+ deck; EOS LINAC3 MEBT deck (M6, test lattice 5).

### TRAVEL
`FILTER` (Filter.f90): plane |PL| 1-5 = x, x', y, y', phase, 6 = kinetic energy, 7 = mass,
8 = charge state; PL >= 0 loses particles outside [min, max], PL < 0 those inside; bounds swapped if
min > max; values in internal units (m, rad, GeV: Q27). Word 5 /= 0 makes it continuous: applied
in the OPTIONS block of every following ISPHYSICAL card (before ADJOURNINDX), until a card 82 with
word 5 = 0 (which filters once and switches it off).

### xtravel
`FilterTrv` (C kernel, `select_trv.py`); the builder inserts it before `AvgOutTrv` of every physical
card while the continuous filter is on (M6, 2026-12-22); planes outside 1-8 refused (Q27). M1
harness group 6f, 20 cases 0 ULP (also continuous through drift, quadrupole, gap, space charge).

### xsuite counterpart
None.

### Native xsuite equivalent
Python (set `particles.state`), or a small loss element. X6.

### Physics file
`physics/card06_08_30_beam_cuts.md`

## Cards 83-89: spectrum, ND emittance, Twiss, wanted emittance, .DAT input, sigma matrix

### Used in
No deck.

Card 88 (`SMATRIX(INDEX) = VALUE`, index 1-21) is the input of card 28 type 2 (sigma-matrix
selection), not an output: ported with card 28 (`lattice.elements_from_deck` keeps SMATRIX).
`CLEAR` resets only SMATRIX(1:6) (Q28).

ALLCARDS uses 83, 85, 86, 88 (M6, 2026-12-28). **Card 85** changes the beam: it rematches one plane
(x-x', y-y', phase-W) to a wanted alpha, beta, about the centres of the last AVGOUTPUT (Q42);
`TwissRematchTrv` (`beam_elements/rematch_trv.py`, NumPy, ELLIPSE's sequential sums), ISPHYSICAL,
M1 6m 0 ULP. **Card 84** calls AVGOUTPUT (a row; folds with card 98) and GETEMIT (log output), which
crashes TRAVEL on every beam tried (Q43): ported as its AVGOUTPUT, not in ALLCARDS. 83 and 86 are
output only (`NO_BEAM_EFFECT`). **Card 87** (a .DAT beam read mid-deck, D41): DATREAD replaces the
particles (the count may change) and P0, PHI0, FREQ, MASS, CHARGE; WAVEL, TWOPIFREQ, HE1 keep the old
FREQ until a card 2 (Q51); FLAGDEAD; not ISPHYSICAL. `NewBeamTrv` (`beam_elements/newbeam_trv.py`):
`track_cards` swaps in its new Particles; `line_from_deck` refuses it (an xt.Line cannot change the
particle count). M1 `test_new_beam` (5 cases, 21 -> 777 particles) 0 ULP; not in ALLCARDS (whose
check includes the deck as one line).

### xsuite counterpart
`line.twiss` (without space charge), Python.

### Native xsuite equivalent
Python and `line.twiss`.

## Cards 90, 91, 95: R-matrix calculation (start, display, stop)

### Used in
LINAC4 transfer-line zero-dispersion study.

### xsuite counterpart
`line.get_R_matrix`, `line.twiss`.

### TRAVEL and xtravel
**These change the beam.** Card 90: SCHEFFCALC = .FALSE. (space charge off for the rest of the deck,
until a card 24), then RMATINI: if NGOOD >= 14, AVGOUTPUT (prints a row), the other particles are
moved to keep the centroid, the first 13 alive particles become probes on the centre with
+-BSHIFT (from QUICKEMIT's rms ellipses) in one coordinate each. Card 91: SETRMAT from the probes
(log output). Card 95: RMATRIX off. `RMatrixStartTrv`, `RMatrixReadTrv` (RMAT in
`RMatrixState.rmat`), `RMatrixStopTrv` (`beam_elements/rmatrix_trv.py`); space charge after card 90
(SCMATRIX) refused. M1 6m 0 ULP (with SC, with card 98); ALLCARDS 0 ULP (M6, 2026-12-28).

### Native xsuite equivalent
`line.get_R_matrix` (in xsuite's canonical variables). X6.

## RFQ

### Used in
Both machines (PARMTEQ, not TRAVEL).

### xsuite counterpart
None.

### Native xsuite equivalent
Out of scope (X5): start from the RFQ output beam.

## Cards 96-99: centre the beam, SEM grid, phase folding, voltage factor

*Found 2026-12-22 (M6); not in the earlier inventory.*

### Used in
No repository deck; ALLCARDS uses 96 (after the misaligned quadrupole), 98 (cavity section), 99 (the
last cavity at half voltage x 2).

### TRAVEL
96 subtracts the means of the last AVGOUTPUT (XC, XPC, YC, YPC, DPHIC; the words choose which) from
every alive particle; ADDPHYSICAL, ISPHYSICAL. 97 simulates a SEM-grid measurement (output file).
98 sets PS: from then on AVGOUTPUT folds the phase of every alive particle into
[PHI0 - PI, PHI0 + PI] *in place* (Q34): a beam change, not only an output option. 99 sets MULTVOLT
and PROD: every following card 22 uses VOLT * PROD (`RayRun.f90:1649`) until `99 0`.

### xtravel
96: `CentreTrv` (C kernel `centre_trv.h`) + `AvgOutTrv` keeping XPC, YPC. 98: a switch element and
the folding in `AvgOutTrv` (`_fold_phases`, NINT as gfortran). 99: the builder multiplies the
voltage. M1 group 6i (`centre_all`, `centre_xy`, `fold`, `fold_rf`, `multvolt`), 0 ULP; ALLCARDS
0 ULP (M6, 2026-12-28). 97: not ported (reporting).

### xsuite counterpart
96: none (Python on particles); 98: none (the RF elements are periodic in phase; space charge is
not); 99: the voltage of each cavity; 97: Python.

### Model differences
96 and 99: none. 98: the folding matters only where the phase enters non-periodically (space-charge
binning, drifts of a debunched beam).

### Native xsuite equivalent
96: a small shift element reading the centroids (collective), or Python between line segments;
98: Python between segments (`zeta` folding); 99: scale the gap voltages when building the line;
97: Python (reporting).

## Card 24 with a negative current: Coulomb-law space charge

### Used in
No repository deck; ALLCARDS (a 10 cm drift at the end, 2 mA, M6 2026-12-28).

### TRAVEL
CLASCH: all-pairs relativistic Coulomb field in the lab frame (1/(r^3 (1 - beta^2 sin^2 psi)^(3/2))),
distance clamped below DMIN (word 3, or 2 min(max |x - xc|, |y - yc|, |z - zc|) / NGOOD^0.3333333),
macro-charge I / (f NORAYS) (NORAYS includes the dead rows), kicks x', y' (x mass ratio) and dp;
dp <= -1 kills. The AvgOut/RMSOut rows before the kick as for the rings model.

### xtravel
`trv_clasch` (C, in `scheff_trv.h`, sequential pair loop in TRAVEL's order), called by
`SpaceChargeTrv` when card 24 has I < 0 (D36); M1 6n 0 ULP (the DTL beam's 89 204 particles too);
ALLCARDS 0 ULP.

### xsuite counterpart
None (xfields: PIC solvers, no direct summation).

### Native xsuite equivalent
Not planned; direct summation is O(N^2). A reference for xfields' PIC solvers at small N.
