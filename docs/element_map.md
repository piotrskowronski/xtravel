# TRAVEL elements and their xsuite counterparts

*Kept up to date with every port (M1-M3) and every native swap (M4). Sources: RayRun.f90 (card
types), the TRAVEL manual, `linac4_inventory.md`, `linac3_inventory.md`, the physics files in
`physics/`, the M4 reports in `validation/m4_*`. xsuite versions: xtrack 0.122.0, xfields 0.28.2.*

Status words: **ported** = bit-exact `*Trv` element (or native element used directly) in xtravel;
**measured** = M4 swap done, numbers from the M4 report; **expected** = estimate before the swap,
not yet measured. "LINAC4 effect" is the effect of replacing the TRAVEL model by the xsuite one on
the LINAC4 model (MEBT -> DTL -> CCDTL -> PIMS chained from 3 MeV, 62-65 mA, and the transfer line).
For scale: TRAVEL's own 1-ULP noise is <= 4e-9 on beam moments (`validation/m4_1_constants`).

## 1. Ported to xtravel: xsuite counterparts, differences, effect on LINAC4

| Card | TRAVEL element | xtravel | xsuite counterpart | Model differences | LINAC4 effect of the swap | Physics file |
|---|---|---|---|---|---|---|
| 3 (and 4 with B = 0) | drift `DRIFT` | `DriftTrv` | `xt.Drift` (model `expanded` or `exact`) | TRAVEL: x += L x', flight time with path factor sqrt(1 + tan^2 x' + tan^2 y'). Expanded: same x, path factor 1 + (x'^2 + y'^2)/2 (differs at 4th order). Exact: x += L x'/sqrt(1 - x'^2 - y'^2) (3rd order) and exact path. | **Measured (M4.2).** Expanded: moments <= 5e-6, mean energy <= 5e-4 keV, no particle lost differently; TL <= 1.5e-7. Exact: 57 particles lost differently in the MEBT (37 more survive), sizes and emittances change by 0.1-0.3 % through the linac, TL <= 7e-5. The MEBT (divergences up to 31 mrad at 3 MeV) makes the difference. Verdict: TRAVEL approximation (paraxial position update, Q1). | `physics/card03_drift.md` |
| 5 | quadrupole `QUADRUPOLE`/`QUADR` (hard edge, no fringes) | `QuadrupoleTrv` | `xt.Quadrupole` | TRAVEL: linear thick matrix per half section with the particle's own k (momentum and charge), phase from the mean of v_z before and after (tan-based). xtrack: thick linear map (`mat-kick-mat`) or drift-kick integrators, canonical variables, exact or expanded drift parts. Fringes (X2) and Colton aberrations (card 25, dead code, X3) in neither. | **Expected:** chromatic and linear terms identical to first order; differences of 3rd order in angle (as the drift) and in the time of flight through quads. By analogy with the drift: about 1e-6 on moments (expanded) up to 1e-3 (exact) from the MEBT, smaller downstream. M4.3. | `physics/card05_quadrupole.md` |
| 4 (N = 0, BDB = 0) | bending magnet `BEND`, exact-geometry branch | `BendTrv` | `xt.Bend` / `xt.RBend` (`model` `bend-kick-bend`, `rot-kick-rot`, `mat-kick-mat`) | TRAVEL tracks every particle on its exact circular arc (sagitta geometry), y as a drift, phase from the path length; a particle with \|SINT2\| >= 1 or neutral is lost. xtrack: exact or expanded curvilinear integrators, no loss on the geometry. Matrix branch (N or BDB not 0) not ported and refused (Q22, fixed in the user's TRAVEL as F6). | **Expected:** transfer line only (no bends in the linac). Same first-order optics; differences at 2nd-3rd order in angle and dp; rms divergences in the TL are below 1 mrad, so <= 1e-6 on moments. Not yet in the M4 plan; to add after the cavity. | `physics/card04_bend.md` |
| 4 edges with 17 | bend fringe `BENDFRINGE` (TRANSPORT, first and second order; first order discarded without card 17: Q21) | `BendFringeTrv` | `xt.Bend` edge parameters (`edge_entry_model` `linear` / `full`, `edge_entry_angle`, `edge_entry_hgap`, `edge_entry_fint`), `xt.DipoleEdge` | TRAVEL: TRANSPORT second-order edge map with pole-face curvature (1/R) and the fringe integrals LAY1, LAY2. xtrack `full`: exact Hamiltonian edge (Forest); `linear`: first-order kick; no pole-face curvature term. | **Expected:** all LINAC4 TL decks wrap the bends in `17 1` / `17 0`, so TRAVEL applies the second-order edges. Differences: pole-face curvature (absent in xtrack) and higher-order terms; small at 160 MeV, to measure with the bend. | `physics/card04_bend.md` |
| 7 | beam shift `SHIFT` | `ShiftTrv` | `xt.XYShift` (x, y), `xt.ZetaShift` (phase); none for x', y', dp | Pure additions; xsuite shifts the frame (sign convention) and has no angle or momentum offset element (a thin kick would do). | **Expected:** none (same additions). Used in the TL misalignment and dispersion studies. | `physics/card04_bend.md` |
| 13, 15 | aperture `APPLYAPERTURE` | `ApertureTrv` (state machine in `lattice.py`) | `xt.LimitEllipse`, `xt.LimitRect`, `xt.LimitRectEllipse` | TRAVEL tests at the physical element's entry and exit; lost particles keep CORD(7) = element number. xtrack: same tests (strict/non-strict inequality may differ on the boundary), own state codes, loss refinement optional. Aperture from file (card 15 word 8) refused. | **Expected:** identical losses except particles exactly on the boundary (none seen). | `physics/card13_15_aperture.md` |
| 20 | beam rotation | native `xt.Rotation` (D22) | `xt.Rotation` (used as is) | Same formula, cos and sin from libm as gfortran. | **Ported natively**, 0 ULP against TRAVEL on Linux (M3 MEBT and TL). | `physics/card20_rotation.md` |
| 22 | buncher cavity / RF gap `CAVITY` | `CavityTrv` (Python + C) | `xt.Cavity` + `xt.ReferenceEnergyIncrease`; `xt.RFMultipole` for transverse terms | TRAVEL: thin gap with transit-time factor, radial dependence `XI0` (I0 Bessel) of the energy gain, RF (de)focusing `DEL` from the I1 term, energy at the mid-gap velocity. xt.Cavity: longitudinal kick only, no radial dependence, no transverse RF focusing. | **Expected: large** (first-order effect, size to be measured): RF defocusing enters the transverse focusing of every DTL, CCDTL and PIMS period, so without it the beam is no longer matched. A native RF-gap element (D1) is likely needed. M4.4. | `physics/card21_22_cavity.md` |
| 21 | RF phase tracking `RFPHASE`, synchronous particle | `RFPhaseTrv`, `TrvState` | none: xsuite's reference energy is set per element (`ReferenceEnergyIncrease`, `EnergyProgram`), its time from beta0 c | TRAVEL's reference follows the synchronous particle (mean kinetic energy WC); the cavity phase is computed along the line from the beam's arrival time. | **Expected:** cannot be swapped alone; comes with the cavity (M4.4). | `physics/card21_22_cavity.md` |
| 24 | space charge, rings of charge `SCHEFF` (r-z mesh) | `SpaceChargeTrv`, `SpaceChargeSetupTrv` | xfields `SpaceCharge3D` (3D FFT PIC), `SpaceChargeBiGaussian` | r-z rings with a fixed table of fields (Green's function per ring) vs 3D PIC on a Cartesian mesh. `SpaceCharge3D` fixes the Lorentz factor `gamma0` when built, which matters in an accelerating linac. Coulomb-law model (negative current, X1) not ported. | **Expected:** differences in rms sizes and emittance growth at 62 mA that depend on mesh and slicing; size unknown (the main open physics comparison). M4.5. | `physics/card24_spacecharge.md` |
| 16 | RF phase coupler (RFPHI += value) | `RFCouplerTrv` | none (beam state; a phase offset of the following cavities) | | none: bookkeeping | `physics/card21_22_cavity.md` |
| 17 | second-order flag | state in `lattice.py` | none (xtrack's edge model) | | see card 4 edges | `physics/card04_bend.md` |
| 23 | step size NS | slicing in `lattice.py` | `line.slice_thick_elements`, `num_multipole_kicks` | | none (numerical) | `physics/card03_drift.md` |
| 32-34, 36-39, 70 | outputs (reference, AvgOut, RMSOut, beam files), acceptance | `AvgOutTrv`, `RmsRowTrv`, `validate` recorder; 70 ignored | `xt.ParticlesMonitor`, `line.track(..., log=...)`, Python | | none: diagnostics | - |

Constants (Params.f90) are not an element but were swapped first (M4.1, D24): with CODATA 2018 the
moments change by <= 2e-8 (no physical effect); the H- mass in the input beam files is the real
effect (0.939 GeV in the repository's linac beams: +34.5 keV at the PIMS exit). See
`validation/m4_1_constants/report.md`.

## 2. TRAVEL elements not in xtravel

Not ported because no LINAC4 or LINAC3 deck of the repositories needs them (X1-X6 in
`presentation_notes.md`), unless marked.

| Card | TRAVEL element | Used in (LINAC4 / LINAC3 repositories) | xsuite counterpart | Note |
|---|---|---|---|---|
| 1 | rms beam addition (random) | none | none (Python on `xt.Particles`) | |
| 2 | RF frequency change | none | per-element frequency of `xt.Cavity` | |
| 6 | slit | LINAC3 ITL spectrometer | `xt.LimitRect` (one coordinate) | needed for LINAC3 ITL |
| 8 | beam scale | none | none (Python) | |
| 9 | repeat | none | Python (line repetition) | |
| 10 | absorber | none | xcoll materials (`EverestBlock`) | different physics model |
| 11 | MAFIA 3D field integration | none | `xt.BorisSpatialIntegrator`, `xt.SplineBoris` (static magnetic maps only) | no RF field maps in xtrack |
| 12 | reference particle definition | none | `particle_ref` of the line | |
| 14 | arbitrary R matrix | none | `xt.FirstOrderTaylorMap`, `xt.SecondOrderTaylorMap` | |
| 18 | sextupole | none | `xt.Sextupole` | |
| 19 | solenoid / (r, z) magnetostatic field | none (solenoids are field maps, card 46) | `xt.UniformSolenoid`, `xt.VariableSolenoid` | |
| 25 | quadrupole options (Colton aberrations, fringes) | none | none | dead code in TRAVEL (Q3, X3) |
| 26 | octupole impulse | none | `xt.Octupole` (thin: `xt.Multipole`) | |
| 27 | accelerator column (electrostatic) | none | none | |
| 28, 30 | N-dimension ellipse / ellipse (beam cuts) | none | Python | |
| 29 | linear accelerator flag | none | - | |
| 31 | decay | none | none | |
| 35 | single-particle tracking output | none | `xt.ParticlesMonitor` | |
| 40-59 | 2D (r, z) and 3D (x, y, z) static and RF field maps | LINAC4 LEBT (46), chopper on (50, 54); LINAC3 ITL (46) | static magnetic: `BorisSpatialIntegrator` / `SplineBoris`; RF and electric maps: none | X4: deferred, the largest missing piece for LEBT and chopper studies |
| 60-69, 71 | absorber with mapped field | none | none | |
| 72 | envelope output | none | Python | |
| 80, 81 | RF phase synchronisation and field output for field maps | with 40-59 | none | |
| 82 | filter (charge state, energy window) | LINAC4 MEBT commissioning; LINAC3 ITL 29+ deck | Python (`particles.state`) | X6 |
| 83-89 | spectrum, ND emittance, Twiss, wanted emittance, .DAT input, sigma matrix | none | `line.twiss` (no SC), Python | |
| 90, 91, 95 | R-matrix calculation (start, display, stop) | LINAC4 TL zero-dispersion study | `line.get_R_matrix`, `line.twiss` | X6 |
| - | RFQ | both machines | none (PARMTEQ, not TRAVEL) | X5 |
| 24 (negative current) | Coulomb-law space charge `CLASCH` | none | none | X1 |
