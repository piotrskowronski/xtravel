# Points to raise with TRAVEL users and developers and the xsuite developers

*Kept up to date during the project; every item must appear in the M5 presentation.*

**Message of the talk (D27):** the ultimate goal is linac modelling with native xsuite elements only.
xtravel (TRAVEL to numerical precision) is the middle step and the reference, and an option for linac
users who want TRAVEL's numbers. Where xsuite lacks linac physics, xtrack/xfields are extended
opt-in, without changing anything for PSB, PS, SPS, LHC or FCC; xtravel and native xsuite must give
very close results, even for the most complex models and studies.

*Element-by-element table (TRAVEL element, xtravel port, xsuite counterpart, model differences, LINAC4
effect of the swap, elements not ported): `element_map.md`.*

## Features of TRAVEL left out of the port (scope exclusions)

*Revised 2026-12-22 (D29, plan M6): the aim is now to port every TRAVEL card; only dead code, cards with
an identical native xsuite element and reporting-only cards (done in Python) are left out. X1, X2, X4,
X6 and the live parts of X3 (card 25 aberrations) are ported in M6; X5: TRAVEL has an RFQ quadrant
field map (card 71), ported in M6 (PARMTEQ itself stays outside). The questions below remain useful
to set priorities.*

The port leaves these out because no LINAC4 or LINAC3 deck in the repositories uses them. We need
the users to confirm that they don't need them, today or for future studies.

| # | Feature | TRAVEL code | Evidence it is unused | Question for users / developers |
|---|---|---|---|---|
| X1 | **Coulomb-law space charge** (point-to-point, card 24 with a negative current) | `CLASCH` in `Spacecharges_mod.f90` | All 22 LINAC4 decks and both LINAC3 decks with SC use a positive current, i.e. rings of charge (`linac4_inventory.md`, `linac3_inventory.md`) | Is it used anywhere, for example in benchmark or LEBT studies? Should xsuite offer it? **Ported in M6 (2026-12-28), 0 ULP (M1 6n, ALLCARDS).** |
| X2 | **Quadrupole fringe fields** (card 5 entry/exit flags, parameters 4-7) | `QUADFRINGE` (`QuadFringe.f90`) | Flags are 0 on every quadrupole in the LINAC4 DTL/CCDTL/PIMS decks and in both LINAC3 decks | Are hard-edge quadrupoles good enough for the linac quads? Are fringes needed in the transfer lines? **Ported in M6 (2026-12-28); TRAVEL's fringe map is wrong (Q39), so fringes were never usable.** |
| X3 | **Colton quadrupole model with third-order aberrations** (card 25) | `QUADC` in `Quadrupole.f90` | Card 25 is in no deck. Also, `QUADRUPOLE` sets `COLTON = .FALSE.` on entry (`Quadrupole.f90:34`), so `QUADC` **can never run**: it is dead code. | Is this intended, or a TRAVEL bug? |
| X4 | Field-map tracking (cards 40-69) | `EB2DMap.f90`, `EB3DMap.f90`, ... | Used only in LINAC4 LEBT (card 46), LINAC4 chopper on (cards 50, 54) and LINAC3 ITL (card 46) | Deferred, not dropped: is it needed for the first version? |
| X5 | RFQ | not TRAVEL (PARMTEQ) | both machines | Out of scope; should the RFQ output beam be the start of every comparison? |
| X6 | Filter (82), cards 90/91, acceptance (70), reference output (32) | `Filter.f90`, ... | commissioning, optics studies and diagnostics only | Diagnostics: port only on request |

## Other points

* **TRAVEL version.** The port is validated against our Linux build of `d501fb6` (labelled 4.08),
  which is *not* the production version. The production version still has bugs that break
  compilation and running on Linux, and the stored reference runs used the Windows executables
  `Travel` and `TravelDNoll`. State this in the talk, and propose that the Linux fixes go back to
  the TRAVEL developers.
* **LINAC3 ITM space charge** has the DC-beam flag set right after the RFQ (`linac3_inventory.md`).
* **LINAC3 IH tanks** are not in `acc-models-linac3`.
* TRAVEL quirks found while porting are listed in `travel_quirks.md` (started in M0).

## Numerical sensitivity: what a 1-ULP change does (M0.6)

*Figures and numbers: `validation/m0_compare_1ulp/` (regenerate with `tools/m0_compare.py`, ~15 s);
reference run-to-run check: `validation/m0_compare_determinism/`.*

Experiment: TRAVEL (`d452ecc`, gfortran 11.5) on the first Linac4 DTL cell (SC 62.44 mA rings of
charge, NS = 4, drift-cavity-drift-quad-drift-cavity-drift), 89 204 particles, run twice: once as is,
once with x of every particle moved by +1 ULP. Beam compared after every card and before/after
every SC kick (53 snapshots).

* **TRAVEL is deterministic:** two identical runs agree to 0 ULP at all 53 snapshots.
* **Space charge spreads a last-bit difference to everything at once.** Before the first SC kick only
  x differs; after it x', y, y', phase and dp differ too, because every particle's kick comes from
  the shared mesh. (Observed: up to the first kick, i.e. through the first half drift, only x differs.
  Not yet measured: cavity or quadrupole without SC; to do with SC off, for the talk.)
* **Per-particle numbers look alarming and are misleading:** up to 1.3e6 ULP and 2.3e-10 relative,
  but the largest absolute difference in x is 4e-18 m. They come from particles whose coordinate is
  near zero (relative and ULP measures blow up there).
* **At the scale of the beam it stays tiny and bounded:** |difference| / rms <= 5e-12 over the whole
  cell (2e-13 at its end). The worst case is dp inside the quadrupole's SC steps (5e-12), which drops back
  after the quad. rms sizes stay bit-identical; emittances agree within 1e-15; centroids within 2e-13
  (relative to a centroid near zero).
* **Consequence for validation (D14):** "relative <= 1e-13 per particle" cannot be met even by TRAVEL
  against itself. The criterion is now relative <= 1e-12 **or** |difference| <= 1e-11 x rms per
  particle coordinate; TRAVEL's own 1-ULP noise uses half of it. Message for the talk: for space charge,
  "bit-exact" is not a meaningful target across compilers or orderings of a sum; agreement at the
  level of TRAVEL's own last-bit sensitivity is.
* **For the xsuite developers:** the same applies to any comparison of SC codes (e.g. a native
  `SpaceCharge3D` against TRAVEL in M4): state differences relative to the beam size, and quote the
  1-ULP noise floor of the reference code next to them.
* Open: repeat on the full DTL (469 cards) to show how the floor grows along a real linac.

## Bit-exact port of an element: the drift (M1 1a)

*Details: `physics/card03_drift.md`, `validation/m1_1a_drift/`.*

* `DriftTrv` (C, xsuite) reproduces TRAVEL's drift **to 0 ULP** on all 89 204 DTL particles and on
  21 hand-picked particles (subnormals, -0, phases beyond pi, angles up to 1.2 rad, dp = -0.5),
  NS = 1, 3, 4, chained drifts.
* **Order of operations is physics-neutral but not bit-neutral:** two half steps `x + h x'` twice
  vs one step `x + L x'` differ for 5.1 % of the particles, by up to 16 ULP. A port that is
  "the same formula" is not bit-identical unless it keeps the order.
* **Compiler flags matter:** with `-march=native`, GCC fuses a*b+c into FMA instructions and the
  last bits change; the kernels refuse to compile in that case (D15). Relevant for anyone
  comparing codes at this level, e.g. xsuite CPU kernels against a Fortran reference.
* TRAVEL marks particles that are dead in the input beam, or have dp <= -1, as lost (CORD(7) = -1)
  on reading (FLAGDEAD); a port must apply the same rule before tracking.

## Bit-exact quadrupole (M1 1b)

*Details: `physics/card05_quadrupole.md`, `validation/m1_1b_quadrupole/`.*

* `QuadrupoleTrv` reproduces TRAVEL's quadrupole **to 0 ULP** (DTL beam and hand-picked particles,
  focusing/defocusing, Taylor and zero-field branches, opposite and zero charge, NS = 1, 2, 4,
  a 3-quadrupole cell).
* **Algebraically equal is not bit-equal, again:** TRAVEL writes the matrix element
  R12 = -R21 / K^2; writing sin(KL)/K instead (the textbook form) moves x of 18.8 % of the
  DTL particles, by up to 2048 ULP, after a single 45 mm quadrupole.
* Small code-level findings: QUADR takes ABS() under one square root and not under the other
  (harmless, Q8); the Colton model is unreachable (Q3/X3).

## Apertures and losses (M1 1c)

*Details: `physics/card13_15_aperture.md`, `validation/m1_1c_aperture/`.*

* Same particles lost, at the same element, with the same coordinates after the loss, as TRAVEL:
  all shapes (circle, ellipse, hyperbola, slits), DTL beam (up to 85 000 of 89 204 lost) and
  particles placed exactly on and 1 ULP either side of each boundary.
* TRAVEL semantics worth knowing: `13 1` without the keep flag is a **one-element** aperture
  (Q9); apertures are checked only at element entry and exit; a lost particle's CORD(7) is the
  physical-element counter, not the card number; a NaN particle is never lost (Q10).

## Bit-exact RF gap and RF phase tracking (M1 1d, 1e)

*Details: `physics/card21_22_cavity.md`, `validation/m1_1d_cavity/`, `validation/m1_1e_rfphase/`.*

* `CavityTrv` reproduces TRAVEL's buncher gap **to 0 ULP**, together with P0, the RF phase RFPHI and
  the mean energy WC after every card, including the first 4 DTL gaps with RF phase tracking, phase
  wrapping, stopped particles and NaN propagation. The earlier Python port agreed only to ~1e-4 on a
  single cavity.
* **Last bits can hide in beam-level quantities:** summing WC with numpy's pairwise `np.sum` instead of
  TRAVEL's left-to-right loop leaves every particle at 0 ULP but WC 17 ULP off. Only comparing the
  scalars caught it. The momentum written as sqrt(W^2 + 2mW) instead of sqrt(W(2m + W)) changes dp of
  12 % of the particles by up to 850 000 ULP (dp is a small difference of large numbers).
* TRAVEL pitfalls found (`travel_quirks.md`): card 21 must come directly before the first gap or the
  gap's phase is ignored (Q11); one NaN particle turns the whole run into NaN through WC (Q12); a one-shot
  aperture before a gap does nothing (Q13).
* Suggested fixes (`travel_quirks.md`, "Suggested improvements"): an explicit first-gap flag instead of
  the `RFPHI == 0` test (no change for correctly written decks such as `DTL.txt`); kill particles with
  non-finite coordinates and stop on a non-finite WC/P0; apply the aperture at the gap. A scan of the
  LINAC3 and LINAC4 decks (61 LINAC4 decks) found none affected by Q11, Q13 or Q15, but
  four test decks in `~/cern/travel/tests/test_dtl/` run with the first gap's phase ignored.
* Suggested fixes for all quirks Q1-Q14 are in `travel_quirks.md`. For the talk: Q1 (one meaning of x':
  v_z changes by <= 1.3e-6, the cavity's p_x by <= 1e-3 relative on the DTL beam), Q2 (consistent
  gamma in the phase correction, ~1e-5 rad per gap), Q4-Q6 (portability and version stamping, no
  effect on results), Q3/Q7/Q8 (dead or unused code).

## Bit-exact space charge (M1 1f, 1g)

*Details: `physics/card24_spacecharge.md`, `validation/m1_1f_spacecharge_drift/`,
`validation/m1_1g_spacecharge_quad/`.*

* TRAVEL's rings-of-charge space charge (SCHEFF) is reproduced **to 0 ULP**: every particle before and
  after every SC kick, on the full DTL input beam (89 204 particles, 62.44 mA), in drifts, quadrupoles
  and the first 4 DTL cells with gaps. The plan only asked for 1e-12 relative (D14). Kicks are of the
  order of the rms spread per 0.1 m, so this is a strong test, not a near no-op.
* What it takes: the same order of every sum (centroids and moments summed left to right; numpy's
  pairwise sum of XC alone moves results by up to 6.5 million ULP after 4 cells), the same constants
  (TRAVEL uses two different c^2, 3.6e-16 apart; swapping them moves results by 3e4 ULP), and the RF
  phase advanced section by section, not per element (invisible in the particles, caught only by
  comparing RFPHI at the SC snapshots).
* TRAVEL findings (`travel_quirks.md`): the mesh size on card 24 is never used, CHECKMESH always
  replaces it from the beam (Q15); one NaN particle crashes SCHEFF with an out-of-bounds read (Q16);
  two c^2 values and an INTEGER total charge (Q17). Suggested fixes are in `travel_quirks.md`.
* Scope: the Coulomb-law model (negative current) stays out (X1).
* For xsuite: SCHEFF as an `xt.Line` element needs collective elements between half steps; a native
  xfields version (M4) will be compared with the D14 tolerance.

## M6: more cards, bit-exact (2026-12-22)

* Cards 2 (RF frequency), 6 (slit), 8 (scale), 28 + 88 (N-dimensional selection, with its own
  Gaussian elimination reproduced to the bit), 29 (linac flag), 30 (2D ellipse cut), 82 (filter, also
  the continuous mode that acts after every physical element) and text beam files: 0 ULP against
  TRAVEL in 119 harness cases.
* Q29: a short card can make TRAVEL read past an array (heap garbage); with card 28 TRAVEL then hangs
  forever. No real deck is affected; xtravel refuses such decks with a message.
* New quirks: Q25 (card 28 centres the phase on the dead flag, a stale loop index), Q26 (card 29
  stops the phase advance in bends but not in drifts and quadrupoles), Q27 (card 82 boundaries in
  internal units although the comments say cm and MeV; planes outside 1-8 read an undefined value).

## Solenoid (card 19, M6, 2026-12-23)

* `SolenoidTrv`: 0 ULP against TRAVEL in 29 cases (both signs of the field, strong and weak, space
  charge, RF phase tracking, aperture).
* Q31, worth showing: TRAVEL sets the time of flight to 0 when v_z does not change ("SHOULD NOT
  OCCUR"). It occurs for every on-axis particle and every neutral particle: their phase jumps by minus
  the whole time of flight (-18.5 rad in a 0.2 m solenoid at 3 MeV, 352 MHz). A one-line fix.
* Q30: the small-angle switch tests K L with its sign, so H- beams (K < 0) always use the two-term
  series: 1 % error in the x' -> x term at K L = 1 per half step.

## TRAVEL manual against the code

*Details: `travel_quirks.md`, "Comparison with the TRAVEL manual".*

* Seven quirks contradict the manual (v4.07/4.1, 2015): Q2 and Q18 (RF phase tracking should use the
  beam-average beta and gamma), Q3 (card 25 documented, never runs), Q9 (`13 1 X` documented as
  "along the line"), Q11 (master phase of the first gap after card 21), Q13 (aperture of a gap),
  Q15 (mesh threshold 20 % in the manual, 5 % in the code).
* Manual errors to fix with the developers: the card 21 formula (units, role of n), dp in the beam
  file is a fraction, not %, quad polarity for negative ions (H-!), card 24 word 9 (metres or
  milliseconds?), plus typos. Version numbers: manual v4.07 and 4.1, code banners 4.06 and 4.08.

## A small linac in xsuite, bit-identical to TRAVEL (M2)

*Details: `validation/m2_lattice/report.md` (plots of rms size and emittance along the lattice).*

* Three DTL cells (`D Q D C D Q D C D Q D C D`, protons, 3 MeV, 89 204 particles) run as **one
  `xt.Line`** - compiled C elements plus Python collective elements for the gaps and space charge -
  and give TRAVEL's final beam **bit for bit**, with space charge at 0, 30 and 62.44 mA and NS = 1, 4.
* Every intermediate beam (after each element, before and after each SC kick) is 0 ULP too, and the
  centroids, rms sizes and rms emittances equal TRAVEL's own AvgOut/RMSOut files to all 15 printed
  digits. Summing them with numpy's pairwise sum instead of TRAVEL's loop already changes the printed
  centroids in the 15th digit (up to 4.7e-10 relative): beam statistics need a fixed summation order
  to be reproducible.
* Speed, first look (serial, not tuned): `line.track` 0.6 s against TRAVEL's 2.4 s (with dumps) for
  62.44 mA, NS = 4. A real comparison comes in M3.
* xtrack detail for the talk: the default global aperture of 1 m in xtrack lines has to be switched
  off to reproduce a code without one.

## LINAC4 core in xsuite, bit-identical to TRAVEL (M3)

- DTL -> CCDTL -> PIMS, 3 -> 160 MeV, H- at 62.44 mA with space charge, 89,204 macro-particles,
  the production decks of the LINAC4 model repository unchanged: 1,048 cards, every card 0 ULP
  (all coordinates, loss set, P0, RFPHI), 7,042 printed AvgOut/RMSOut rows identical to 15 digits
  (these include every space-charge step), each section run as one `xt.Line` ends bit for bit on
  TRAVEL's beam. Plots: `validation/m3_linac4/m3_rms_size.png`, `m3_emittance.png`.
- Only one card had to be added beyond M1/M2 (card 16, the CCDTL RF phase coupler).
- Speed: xt.Line 19 s for the DTL (serial) against 45 s for TRAVEL (gfortran 11.5, -O3). OpenMP gives
  little (16 s with 4 threads): the serial SCHEFF kernel and the Python steps of space charge
  dominate. Results stay bit-identical across thread counts. Room for M4: parallel deposition.
- Cross-check against the stored outputs of the original Windows runs (2012 and 2023): every
  particle differs (up to 2e-5 relative) yet the same particles survive and beam moments agree
  to 6e-13. A different compiler/runtime gives a different but statistically identical beam; the
  1-ULP study (M0.6) predicted this. Hence bit-level references must come from one build.

## LINAC4 MEBT, and why Windows and Linux TRAVEL disagree there (M3)

- MEBT (chopper off, 3 MeV, 64.99 mA, 25 SC steps per element, 92,841 particles): 121 cards 0 ULP,
  1,825 AvgOut and 1,825 RMSOut rows identical, deck as one `xt.Line` bit-identical. Card 20 (beam
  rotation) is xtrack's own `xt.Rotation`: the first native xsuite element that reproduces TRAVEL
  bit for bit in the TRAVEL frame.
- Against the stored Windows run (2023, TRAVEL 4.06) the MEBT differs at 1e-4 (DTL, CCDTL, PIMS:
  6e-13). Traced to one event: the Windows run rebuilt the space-charge mesh at the first SC step
  after the first buncher (its log says so), ours did not (mesh changed by 0.67 %, below the 5 %
  rule). Forcing that one rebuild in xtravel reproduces all 1,825 printed Windows rows to 1e-10.
- Mechanism: CHECKMESH also rebuilds when P0 changes at all (`P0 /= LASTP0`), and the cavity
  recomputes P0 through P0 -> W -> P0 even at zero energy gain (-90 deg buncher). At 3 MeV, W = E - M
  loses ~8 bits; whether the round trip returns P0 exactly depends on the floating-point unit. The
  Windows binaries are built with 32-bit MinGW gfortran (`winbuild/Make.bat`), which uses x87 80-bit
  arithmetic by default: emulating 80-bit intermediates moves P0 by ~20 ULP at the -90 deg bunchers,
  double precision does not (supporting, not proof: x87 spill points are compiler-dependent).
- Message: an exact-equality test on a recomputed float (`P0 /= LASTP0`) turns a few-ULP
  platform difference into a discrete decision and 1e-4 differences in the beam. Fix options: rebuild
  only on a relative P0 change above a tolerance, or skip the P0 update when the energy gain is zero.
- Context: P. Skowronski's commits on top of the received code (d501fb6..d452ecc) were made to
  remove Linux/Windows differences; the stored Windows outputs predate them.
- TRAVEL master (gitlab be-abp-hsl/travel) equals the received code d501fb6 file for file; it builds
  on Linux with one small patch (0001, Output_mod MERGE of OPTIONAL arguments).

## LINAC4 transfer line, bit-identical to TRAVEL (M3)

- Every transfer-line deck of the LINAC4 repository (9 decks, 2011-2019, 2,874 cards), unchanged,
  on its `Run.bat` input beam (89,574 H- at 160 MeV): every card 0 ULP, all 5,960 AvgOut and 6,158
  RMSOut rows identical, each deck as one `xt.Line` bit for bit on TRAVEL's beam. The 2019 nominal line to
  the PSB (`L4T1.txt`, 25 mA): 530 cards, 1,326 + 1,372 rows; TRAVEL 41 s.
- New: card 4 (bend, exact circular-arc tracking, second-order TRANSPORT-like fringe fields),
  card 17 (second-order switch), card 7 (shift; the decks use 37 zero shifts as markers), NS = 0,
  cards 32 and 70 (output). Vertical bends are `20 -90`, bend, `20 90`: xtrack's own `xt.Rotation`
  around a `BendTrv`.
- Three new TRAVEL findings, all from reading the code once the numbers disagreed:
  - Q21: without card 17 a bend's fringe field does nothing: BENDFRINGE computes the first-order
    edge kick into a local array and never stores it. Every LINAC4 deck sets `17 1` around each
    bend, perhaps because of this; a user who leaves it out silently loses the edge focusing.
  - Q22: the bend's matrix branch (field index N /= 0 or second derivative /= 0) reads the horizontal matrix RH
    and KHL, but the one call that sets them (`CALL FOCUS`) is commented out while the code using
    them is not. Fortran leaves never-set local variables undefined, so the numbers are whatever the
    build leaves in memory: 0 with gfortran `-finit-local-zero` (our build), stack leftovers without
    it, anything with other compilers. Even with 0 the physics is wrong (no horizontal focusing
    matrix). Not used by any LINAC4 deck; xtravel refuses it.
    Restoring the call is not enough: in that branch H is q*B (C T) instead of the curvature 1/rho
    (1/m), so the focusing strengths come out ~1e-38. Measured with N = 0.5: d452ecc puts every
    particle at x = 0 after the bend. Fixed in the user's TRAVEL (commit 9338fc6, 13 lines): within 1e-9 of the
    textbook sector-bend matrix (`tools/q22_bend_matrix_check.py`).
    Why nobody saw it: no deck uses the branch (722 bends in the LINAC4/LINAC3 decks, all N = 0);
    probably broken in the 2015 rewrite of the bend delay (the deleted block computed RH as a by-product);
    `gfortran -Wall` would have warned, but TRAVEL builds without `-Wall` and with `-finit-local-zero`,
    which makes the wrong result reproducible instead of erratic. Lesson: warnings on, a NaN-initialised
    debug build, one test deck per branch.
    What N is: the field index of a combined-function bend, B_y(x) = B0 (1 - N h x + ...), with
    h = 1/rho0; it splits the bend's focusing between the planes, kx^2 = h^2 (1 - N), ky^2 = h^2 N.
    N = 0 is an ordinary dipole (all LINAC4/LINAC3 bends); N = 0.5 focuses both planes equally.
    Details: `physics/card04_bend.md`.
  - Q23: the two RMSOut rows printed inside every bend (an `!ELEONORA` diagnostic) subtract the
    centroids of the previous card: rms sizes off by about 1e-5 there. Tracking is unaffected; the
    harness reproduces the rows exactly once modelled. The 2012 Windows outputs in the repository
    do not have these rows: they were added between 2012 and the received code (d501fb6).
- Against the stored 2012 Windows runs (nominal, zero current, dispersion studies, dump line): same
  survivors, moments within 1e-14 to 5e-7 (rms energy spread the loosest, as in M3).
- Methodology point: a per-card 0-ULP check located each of these in minutes (the first mismatch
  named the card, the coordinate and whether it was the beam or only the printout).

## Constants: TRAVEL against CODATA, and the H- mass (M4.1)

*Details: `validation/m4_1_constants/report.md` (regenerate with `tools/m4_constants.py`, ~17 min);
switch: `XTRAVEL_CONSTANTS=codata` (D24).*

Setup: LINAC4 from 3 MeV, MEBT -> DTL -> CCDTL -> PIMS chained in xsuite (89 202 particles, SC on),
and the transfer line (nominal 2019). One change at a time against the bit-exact port.

* **TRAVEL's constants are old (Q0 = 1.6021892e-19, CODATA 1973; GEVC typed to 8 digits) but harmless.**
  Q0 is off by 7.8e-6, yet the elementary charge cancels everywhere (currents in A, momenta in GeV/c:
  the space-charge kick has Q0^(+1-1+1-1), the bend uses GEVC/Q0 = 1e9/c). What remains is TRAVEL's
  8-digit GEVC (-1.6e-9) and last-bit roundings. Measured with CODATA in every kernel: moments change
  by <= 6e-9 in the linac and <= 2e-8 in the transfer line (rms energy spread), centroid energy by
  3e-9 keV, no particle lost differently.
* **Noise floor for comparison (1 ULP in x of every input particle):** <= 4e-9 on the moments and
  1e-8 of the beam rms per particle at the end of PIMS. The CODATA constants are 10x above this
  floor, the 1-ULP perturbation's equivalent of a few dozen ULPs: numerically visible, physically zero.
* **The H- mass in the input beam is the real effect, and it is not a TRAVEL constant: TRAVEL takes
  it from the beam file.** TRAVEL's MASSNHI = 0.9392943081 GeV is 2.5e-7 above CODATA
  (m_p + 2 m_e - 14.35 eV binding = 0.9392940717 GeV). Swapping it (same kinetic energies): moments
  change by <= 3e-6, the final mean energy by -0.03 keV, no extra losses.
* **Finding: the LINAC4 linac input beams of the model repository carry 0.939 GeV**, rounded,
  3.1e-4 below MASSNHI (`MEBT_IN.DAT` and every stored section input; only the transfer-line input
  `LAYOUTDB_TLSTART.dat` has MASSNHI). With the right mass at the same kinetic energies the beam
  is 1.5e-4 slower at 3 MeV: 28 more particles lost in the MEBT (0.03 %), +34.5 keV at the end of
  PIMS (2e-4 of 160 MeV), rms sizes and emittances change by 0.1-0.3 %, centroid phase by 0.02 deg.
  Question for the LINAC4 team: were the decks and their cavity phases set with 0.939?
* **Per-particle differences amplify, beam moments do not.** The 2.5e-7 mass change moves single
  particles by up to 6 % of the beam rms at the end of PIMS (space charge mixes the beam), while the
  moments move by <= 3e-6. Compare beams through their moments, not particle by particle, once
  anything other than a last-bit change is made (relevant to every M4 swap).
* **For xsuite:** native elements can use xsuite's own CODATA constants with no visible effect; what
  matters is setting the particle mass correctly.

## Drift: TRAVEL against xt.Drift (M4.2)

*Details: `validation/m4_2_drift/report.md` (regenerate with `tools/m4_drift.py`); swap mechanism:
`xtravel.native.swap_line`, frame converters `ToNativeTrv` / `ToTravelTrv` (D25). Summary row in
`element_map.md`.*

* **The frame conversion is free:** converters around the unchanged TRAVEL drift (7 000 round trips
  through the linac) give differences at the 1-ULP noise level (<= 3e-9 on moments).
* **xsuite's default (expanded) drift is TRAVEL's drift.** Positions are identical (x += L x' in both),
  the flight times differ at 4th order in the angle (TRAVEL: sqrt(1 + tan^2 x' + tan^2 y'); xsuite:
  1 + (x'^2 + y'^2)/2). Through the whole linac: moments <= 5e-6, mean energy <= 5e-4 keV, nobody lost
  differently; transfer line <= 1.5e-7. Single drift: measured = analytic to 3e-14 rad.
* **The exact drift differs, and the MEBT is where it matters.** TRAVEL's x += L x' misses the
  3rd-order term L x' (x'^2 + y'^2)/2. At 3 MeV the beam leaving the RFQ has rms divergences of 10 mrad
  (31 mrad max): one 0.5 m drift moves particles by up to 1.5e-3 of the rms. Through the linac
  57 particles are lost differently (37 more survive) and rms sizes and emittances change by 0.1-0.3 %;
  in the transfer line (0.6 mrad) <= 7e-5. Same size as the 0.939 GeV mass rounding (M4.1).
* **Verdict: TRAVEL approximation** (paraxial position update; quirk Q1: x' used as a slope in x and as
  an angle in the time of flight). Question for TRAVEL users: is the MEBT/DTL front end ever run with a
  third-order code, and which is the reference for the low-energy part?
* **Methodology:** compare moments, not particles: per-particle differences grow to several beam rms
  through the linac (space charge mixes the beam) while the moments stay at 1e-3.

## Quadrupole: TRAVEL against xt.Quadrupole (M4.3)

*Details: `validation/m4_3_quadrupole/report.md` (regenerate with `tools/m4_quad.py`); swap:
`xtravel.native.GradientQuadrupole` (D26); section "Card 5" of `element_map.md`.*

* **Strength convention is the first thing to get right in a linac.** TRAVEL fixes the gradient
  [T/m]; xtrack's k1 is normalised to the reference momentum, which changes at every RF gap. The
  swap sets k1 = G c q0 / P0 from the actual P0 at each quadrupole. A native linac model needs the
  same (proposal N2 for xtrack: gradient-defined strengths using the local p0c).
* **xsuite's `mat-kick-mat` (the `adaptive` choice) is TRAVEL's matrix.** Transverse coordinates agree
  to rounding after a quadrupole. The time of flight differs: TRAVEL averages the speeds at the two
  ends of each half quadrupole (a trapezoid for the path), xtrack integrates the path along the
  trajectory; the measured difference equals the analytic one to 3e-15 rad. Through the linac:
  moments <= 7e-6, nobody lost differently; transfer line: a systematic 2.9e-4 deg phase shift.
* **Exact kinematics (`mat-kick-mat-exact`)**: 1e-4 to 7e-4 on the moments and 16 particles lost
  differently, again from the MEBT (angles grow to ~50 mrad inside its strong quadrupoles at 3 MeV).
  Smaller than the exact drift (0.1-0.3 %) because the linac has 12 m of quadrupoles and 58 m of drifts.
* **So far (M4.1-M4.3): xsuite's default drift and quadrupole reproduce TRAVEL to <= 1e-5**; the only
  visible differences come from exact kinematics in the MEBT and from the input mass. The cavity and
  space charge (M4.4, M4.5) are where the models really differ (`element_map.md`, N1-N5).

## Native RF gap `RFGap` and the question of defaults (M4.4, to discuss)

*Proposal: `proposals/rf_gap.md`; decision D28; prototype `xtravel.beam_elements.RFGap`.*

* **A swap to `xt.Cavity` would only measure known missing physics** (no radial dependence of the
  energy gain, no RF focusing), and no combination of existing elements can supply it: the gap's
  RF focusing is axially symmetric (dx' and dy' with the same sign), which a normal or skew
  multipole (`xt.RFMultipole`) cannot give. So xsuite gets a new element.
* **`RFGap` is bootstrapped from `xt.Cavity`:** same fields, same kernel function; with the gap
  physics off it tracks bit for bit as `xt.Cavity` (regression test over thin and thick models,
  lag/phase, absolute time, harmonic in a line, backtracking, ions, lost particles, serialisation).
  That test stays when the physics is added, so "behaves like `xt.Cavity` when needed" is guarded.
* **Gap physics, opt-in** (in xsuite's conventions, not TRAVEL's): energy gain with the radial
  dependence I0(K r), RF (de)focusing from the I1 term at the mid-gap velocity, the reference momentum
  following the reference particle through the gap. K with gamma (TRAVEL omits it: quirk Q24,
  1.2e-4 of the gain at 3 mm).
* **To discuss with the xsuite developers: should some of this become the default?** The radial terms
  are real physics of every RF cavity; for the high-energy machines they are negligible
  (K r ~ 2 pi r / (gamma lambda) is tiny at gamma >> 1), so making them default would make the model
  more accurate everywhere at a negligible cost, but it would change results of PSB, PS, SPS, LHC and
  FCC studies in the last digits, which breaks the D27 rule "defaults unchanged". Options: (a) opt-in
  forever; (b) opt-in now, default in a major release after the ring teams have checked their
  regression tests; (c) default only for new elements (`RFGap`), `xt.Cavity` unchanged.
  Questions: how large is the effect in the PSB (low gamma, large beams)? Who signs off a change of
  default physics?


### Measured (M4.4, 2026-12-22, `validation/m4_4_gap/report.md`)

* **One gap (3, 50, 160 MeV; sigma 1.5 and 3 mm; 1 MV):** `RFGap` equals an independent NumPy model
  to rounding; the same model with TRAVEL's two approximations equals TRAVEL's `CAVITY` to rounding.
  So the physics difference is fully explained: K with gamma (Q24) is 5e-4 of the rms energy kick at
  1.5 mm, 2e-3 at 3 mm, at every energy; the truncated Bessel series matters only at 3 MeV with large
  beams (2e-5 of the rms x' kick at 3 mm). `xt.Cavity` misses the whole RF (de)focusing (x' column:
  100 % of the kick).
* **LINAC4 MEBT -> DTL -> CCDTL -> PIMS with space charge, every gap swapped (261 gaps):**
  * `RFGap` (gap physics on): rms sizes and emittances within 0.2 %, mean energy +0.27 keV out of
    160 MeV, 14 of 89200 particles lost differently.
  * `xt.Cavity` physics: 3600 more particles lost, y emittance x4.7, x emittance x2.2, +9 keV; the
    three MEBT bunchers (0.3 MV in total) already give sigma_y +85 %. **A linac cannot be modelled
    with `xt.Cavity`**: this is the case for `RFGap` in xtrack.
* **Pitfall found on the way:** TRAVEL multiplies the gap voltage by the signed charge state (H- decks
  have negative voltages), xtrack by abs(q0) charge_ratio; a direct copy of the voltage loses the
  whole H- beam in the DTL. The swap uses sign(CHARGE) VOLT (D30).

## Native LINAC4 without TRAVEL bookkeeping: combined swap and N3 (M4.4, 2026-12-27)

`validation/m4_4_combined/report.md`, `validation/m4_4_n3/report.md`.
* Native drift + quadrupole + RFGap together (MEBT -> PIMS with space charge, 89k particles): rms
  sizes and emittances within 0.2 % (closest models) to 0.5 % (exact models) of TRAVEL; 14 to 68
  particles lost differently; +0.27 keV mean energy. The effects of the three swaps add: combined
  minus sum of the single swaps <= 2e-4 relative.
* With `xt.Cavity`'s physics instead (no RF focusing): 8853 particles lost differently, emittances
  x2 to x4.7: the RF gap element is the one piece xsuite must gain (N1, RFGap).
* N3: replacing TRAVEL's beam-following phase reference (mean beam energy WC) by the synchronous
  particle moves the LINAC4 gap phases by <= 1.2e-3 deg and the beam by <= 1e-5: TRAVEL's beam
  dependence is negligible here, and the native line can take phases computed in advance
  (bit-identical to computing them on the fly).
* Noise floor for comparison: 1 ULP on the physical constants changes the result by 1e-13 to 1e-9.

## Old Windows TRAVEL against today's (Linac2 2008, LINAC3 IH 2013; 2026-12-27)

`validation/m6_linac2/report.md`, `validation/m6_linac3_ih/report.md`. Our xtravel reproduces
today's TRAVEL (d452ecc) bit for bit on all 3 Linac2 decks and all 3 IH decks. Against the stored
outputs of the old Windows TRAVEL 4.06:
* IH (no space charge): identical to 1e-13 for the first 150 cards; then a rounding-level difference
  grows, one particle is lost differently, and as the beam is largely outside the bucket its mean
  energy differs by 3 % at the end. Pure numerics: chaotic amplification in a debunched beam.
* Linac2 (space charge): differs already at the first space-charge step (1.9e-7 in the energy
  spread), i.e. the space-charge kick changed between 4.06 and 4.08 (same pattern as the LINAC4
  MEBT). End of Linac2: rms phase differs by 79 %, energy spread by 49 %. Question for the TRAVEL
  developers.
* Practical lesson: old stored outputs are a reference only up to the version's space-charge
  model; a debunched beam makes any two codes (or compilers) diverge.

## ALLCARDS: one synthetic linac with every TRAVEL card (D32, 2026-12-27)

`validation/allcards/`. 1 MeV MEBT with buncher, DTL, 4-bend chicane with quadrupoles, 10
accelerating cavities with doublets and a frequency jump; 40.6 MeV, 28 m; matched with xtravel itself
to beta <= 44 m, abs(D) <= 0.21 m (limits 50 m, 2 m); 2 mA space charge. Stage A (cards ported so
far) is bit-exact: 0 ULP after every card, all output rows identical, one xt.Line identical. Each
remaining card is added as it is ported: the end state is a single deck proving the 1-to-1
transcription of every card.


Status 2026-12-28 (stage B5): 49 card types in the deck (every card ported so far but 84), still 0
ULP after every card, 1522 / 1529 output rows identical, one xt.Line identical; 1 -> 40.6 MeV in 28.9 m,
beta <= 39.9 m, abs(D) <= 0.19 m. A card is "in" only if it acts: every cut removes particles
(input 4D cut, slit, filter, ellipse cuts), card 96 corrects the orbit of a misaligned quadrupole.

## TRAVEL bugs found by porting the rarely used cards (M6, 2026-12-28)

Worth a slide each, for the TRAVEL developers:
* **Sextupole (card 18, Q37):** a drift unless card 17 is on; with it the kick per half step lacks
  the step length. 0.1 m, 5 kG at 2 cm, x = 1 mm, 3 MeV H-: 0.0128 rad at NS = 1, 0.226 at NS = 4,
  26.8 at NS = 8, against 5.0e-4 rad physically. With space charge the runaway particles crash
  TRAVEL. Any study that used card 18 is suspect.
* **Matrix (card 14, Q36):** a matrix given as consecutive rows mixes particles: the scratch vector
  RAY2 is shared by the whole beam, so every particle ends with the last particle's values in all
  rows but the last one. Only single-row use is correct.
* **Octupole (card 26, Q38):** dimensionally wrong chromatic term (on-momentum kick correct).
* **Card 12 (Q33):** a short card silently sets the reference MASS and CHARGE to 0.
* **Card 98 (Q34):** "longitudinal folding" is an option of the output routine but changes the beam.
* **Quadrupole fringe fields (card 5 words 5-8, Q39):** the Airy scaling uses ABS(AP)**(1/3)
  instead of **(2/3): the fringe kick is AP = K / (2 a) times too strong (~1000 for a real
  quadrupole). One fringe on the DTL beam: rms x 0.7 mm -> 10 m. With 2/3, the map converges to the
  exact linear-ramp solution (checked to 1e-5). Also: fringe strength achromatic, SAVEd step counts
  shorten drifts next to plain quadrupoles. Explains why no deck uses fringes (X2).
* **Build dependence (Q40):** gfortran -O3 vectorises the card-25 COS/SIN into glibc's libmvec,
  whose results differ by a few ULP from scalar cos/sin; bit-exactness needed the same vector calls.
  TRAVEL's numbers depend on the compiler's vectoriser, not only on the source.
* **Electrostatic column (card 27, Q41):** silently skipped unless NS > (L + 4a) / 2a, and the
  reference energy mixes GeV and V: a 0 kV column takes P0 from 0.075 to 2.4e-6 GeV/c.
* **Twiss rematch (card 85, Q42):** about the last AVGOUTPUT centres and, longitudinally, about the
  synchronous energy: correct only for a centred, on-energy beam. **Card 84** crashes TRAVEL (Q43).
* xtravel reproduces each of them bit for bit (D8); the native xsuite swaps will be physics
  corrections, shown as such.

## Field maps (M6, 2026-12-28)

* (r, z) field maps (cards 40-49, 80) reproduced bit for bit; the real LINAC4 LEBT deck (three
  solenoid maps, 8 mA space charge) matches TRAVEL at 0 ULP after every card.
* Quirks Q44-Q47: the reference particle reads the mesh z and r as Ex and Ey; map types 8 and 9 act
  as drifts; the reference field at the last mesh line depends on the last tracked particle; the
  particle phase is advanced with the reference's start-of-interval speed while the reference uses
  the mean speed, so a particle on the reference trajectory slips 0.02-0.08 deg per 8 cm gap
  (2 MV/m, 3 MeV), and in RF maps then gains dp ~ 2e-6.

## Random cards (M6, 2026-12-28)

* TRAVEL seeds gfortran's RANDOM_NUMBER from the operating system (bare RANDOM_SEED, Q50): runs
  with cards 1 or 10 (with multiple scattering) or 31 are not reproducible, even on the same machine
  and binary. Cards 60-69 draw no random number (deterministic, 0 ULP).
* xtravel draws from its own seeded generator (D39) in TRAVEL's order; these cards are excluded
  from the bit-precision comparisons and validated by moments (D42): card 1 at 1.1 sigma, multiple
  scattering at 0.8 sigma, while a 5 % change of the amplitude shows 14-16 sigma.
* Card 31 (pion and muon decay): ported, validated by moments on a half pion, half muon beam
  (worst 1.9 sigma; 10 % longer drifts fail at 12-21 sigma). With decays the beam has a core and
  a halo: the variance's standard error must come from the fourth moment (Gaussian formula gave a
  false 8.8 sigma). Decay products get direction cosines for slopes (Q54).
* Absorber quirks worth showing (Q52, Q53): the density-effect branch beta > epsilon gives NaN for
  every epsilon < 1; the field-map absorber drag is ~2 per mesh step even in a thin gas.
