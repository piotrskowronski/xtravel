# TRAVEL physics in xsuite - implementation plan

*Version 1.4, 2026-12-20, status: accepted, M0 started (1.1: LINAC4 inventory; 1.2: LINAC3 inventory, scope exclusions; 1.3: D1 decided; 1.4: reference version and precision criteria answered)*

## 1. Goal

Reproduce the physics of the CERN linac tracking code **TRAVEL v4.08** (linac acceleration with
space charge) inside **xsuite**, in two steps:

1. **Faithful port.** Build new xsuite elements (`DriftTrv`, `QuadrupoleTrv`, `CavityTrv`,
   `SpaceChargeTrv`, ...). Tracked with them, a beam must give the **same numbers as TRAVEL, to
   numerical precision**: first for single-element test decks, then for a simple MeV proton
   lattice, and finally for LINAC4 (H-) and LINAC3 (Pb ions).
2. **Native comparison.** Swap the `*Trv` elements for native xsuite ones (`xt.Drift`,
   `xt.Quadrupole`, `xt.Cavity`, xfields space charge), one element type at a time. Measure how
   much the results change, explain why, and write it up for the xsuite and TRAVEL developers.
3. **Native linac modelling (the ultimate goal, D27).** Linacs modelled with native xsuite elements
   only. Where xsuite lacks linac physics (RF gap, field-defined strengths in an accelerating line,
   reference following the synchronous particle, space charge with acceleration: `element_map.md`,
   N1-N8), xtrack/xfields are extended, opt-in, without changing the behaviour used for the
   high-energy machines (PSB, PS, SPS, LHC, FCC). xtravel is the middle step and the reference, and
   stays available for linac users who want TRAVEL's numbers. **xtravel and native xsuite must give
   very close results, even for the most complex models and studies** (full LINAC4 and LINAC3 with
   space charge and losses, error and parameter scans); every remaining difference is quantified and
   explained.

Every step is documented in `xtravel/docs/` so it can be presented to both developer teams.

## 2. Starting point (facts checked on 2026-12-20)

**TRAVEL Fortran** (`~/cern/travel/src`, 25.7 k lines, git repo `~/cern/travel`)
* Baseline is commit `d501fb6` "Code received from JBL" (2026-02-18).
* Later changes to `src/` are a bug fix in `Interface.f90` (`8af5b3e`), a fix for a crash in
  `Output_mod.f90`, and **debug instrumentation only** in `Drift.f90`, `RayRun.f90` and
  `TravMain.f90`. The instrumentation includes `WRITEDEBUGFILE`, which dumps the beam after every
  physical element. None of these changes alter the physics; M0 confirms this by running both
  builds.
* Built with `gfortran -O3 -mtune=native -fdefault-real-8 -fdefault-double-8`, so **all
  arithmetic is double precision**. gfortran 16.2.1 is installed.
* Physical constants are hard-coded in `Params.f90` and are **not** current CODATA values:
  `Q0 = 1.6021892e-19`, `MASSH = 0.93827203 GeV`, `DEGREE = 0.01745329251994` (truncated).
* Internal units: GeV, GeV/c, m, rad, T. The deck reader `RdDeck.f90` converts deck units
  (kG -> T, MV -> V, deg -> rad, ...).

**Earlier Python port** (`~/cern/travel/tools`, `~/cern/travel/pyTravel`, written with Copilot)
* Drift and quadrupole agree with Fortran. The single cavity agrees only to about 1e-4.
  Tracking through several elements in sequence is broken, and space charge does not work
  (last commit: "still spacecharge is not working").
* **Use:** a reading aid only. Its beam-file and deck readers are worth reusing after review.
  Its physics is not reused.

**xsuite** (`~/cern/xSuite`): xobjects 0.8.0, xtrack 0.122.0, xfields 0.28.2, xpart 0.23.26.
Your forks are `origin` for xtrack, xfields and xsuite.
* C kernels are compiled with `-O3` and **without** `-ffast-math`, the same arithmetic model as
  TRAVEL's build. Kernels can therefore match TRAVEL **bit for bit**, provided the operations are
  done in the same order.
* Each particle carries its own reference momentum `p0c`. `LocalParticle_update_p0c` changes it
  inside a kernel while keeping `zeta/beta0` constant. This is the same convention TRAVEL follows
  when `CAVITY` updates `P0`, so the acceleration model fits xsuite's design.

## 3. Architecture decisions

| # | Decision | Rationale |
|---|---|---|
| D1 | **`xtravel` is an xsuite family package, modelled on xcoll** (`~/cern/xSuite/xtravel`, own git repo, later on GitHub). It depends on xtrack/xfields, registers its C sources through the xobjects entry point and provides `prebuilt_kernel_definitions` so its kernels can be prebuilt. **Target: inclusion in the `xsuite` meta-package**, so that `pip install xsuite` gives native and TRAVEL elements together, usable in one `xt.Line`. **Physics that is useful in general, found in M4** (RF gap with radial dependence and RF focusing, r-z space-charge solver, reference energy following the synchronous particle, per-element `gamma0` in `SpaceCharge3D`) **is contributed to xtrack/xfields as native elements** through the forks and upstream PRs, without TRAVEL's constants or quirks. *Decided 2026-12-20 by P. Skowronski.* | `*Trv` elements are bit-exact copies of TRAVEL, including its constants and quirks; that belongs in its own package, not in the core. No rebasing of fast-moving forks during validation; releases independent of upstream review. xcoll shows that a separate repository can still be part of the xsuite distribution. |
| D2 | **`xt.Particles` carries the beam.** Kernels convert to TRAVEL variables on entry, compute exactly as Fortran does, and convert back on exit. | Lines can then mix `*Trv` and native elements, which step 2 of the goal (and M4) needs. |
| D3 | **`*Trv` kernels use TRAVEL's constants** (`travel_constants.h` is generated from `Params.f90`). | Precision first. The CODATA difference is then measured as a separate effect in M4. |
| D4 | **The deck loader reproduces TRAVEL's segmentation literally.** Card 23 (`NS`) splits each element into NS segments, and each segment becomes `[half, SC kick(length = segment), half]`. Half-steps are **not** merged. Quadrupoles keep `MULTIABERRATIONS` before the first half and after the second. | Two half-drifts are not bit-identical to one full drift. Space charge is applied at the middle of each segment. |
| D5 | **Collective (Python-driven) elements only where TRAVEL needs beam averages:** space charge (needs the alive-particle set, centroids and rms), and the cavity when RF-phase tracking (card 21) is on, because it uses the mean kinetic energy `WC`. The heavy per-particle loops stay in C kernels on a serial context. | Drift, quadrupole and aperture stay fully compiled. |
| D6 | **RF-phase state.** Card 21 becomes a reset marker. The deck loader records, in order, the lengths passed to `RFPHASE` between cavities. Each `CavityTrv` replays exactly that sum with the current `P0` before computing its phase. | Same additions in the same order, so bit-identical. `P0` only changes in cavities. |
| D7 | **Lost-particle bookkeeping is kept identical**: the same particles must be lost at the same element. TRAVEL's `CORD(7)` maps to xsuite's `state` (< 0, with a code per loss reason) and `at_element`. | Particle survival is part of "same results". |
| D8 | **Fortran is never fixed silently.** Every suspected TRAVEL bug or quirk is reproduced first, logged in `docs/travel_quirks.md`, and discussed with the TRAVEL developers. | We are validating against TRAVEL, not improving it. |

### Coordinate mapping (D2)

| TRAVEL `CORD(i)` | meaning | xsuite | conversion |
|---|---|---|---|
| 1, 3 | x, y [m] | `x`, `y` | identical |
| 2, 4 | x', y' ~ p_x/p [rad] (see note) | `px`, `py` (= P_x/P0) | `px = x'*(1+delta)` |
| 5 | RF phase delay phi [rad] at `FREQ` | `zeta` | `zeta = -beta0*c*phi / (2*pi*FREQ)` |
| 6 | delta = (P - P0)/P0 | `delta` | identical |
| 7 | 0 = alive, != 0 = lost | `state`, `at_element` | loss codes table |
| 8 | charge state | `q0`, `charge_ratio` | per particle |
| 9 | rest mass [GeV] | `mass0`, `chi` | *1e9, per particle |
| `P0`, `MASS` | reference [GeV/c, GeV] | `p0c`, `mass0` [eV] | *1e9 |

Note: TRAVEL uses x' inconsistently. The drift does `x += L*x'` (x' treated as a slope), the phase
is computed with `tan(x')`, and the cavity treats x' as p_x/p. The kernels copy each formula
exactly, so this inconsistency is reproduced, and it is reported in M4.

**Precision (measured in M0.5, decision D12).** A round trip through the conversions is not exact
(the phase changes by up to 2 ULP for 17-28 % of particles), so the `*Trv` elements work in a
**TRAVEL frame**: the `xt.Particles` slots hold TRAVEL's unconverted numbers (px = x', zeta = phi,
p0c = P0 in GeV/c, mass0 = MASS in GeV, charge_ratio and chi = CORD(8) and CORD(9)). The table
above is the **native frame**, used only where a `*Trv` section meets native xsuite elements
(`xtravel.coords`). A `ParticlesTrv` subclass, the earlier fallback, is not possible without
changing xtrack, because every kernel is compiled against one fixed `ParticlesData` struct.

## 4. Element inventory (Phase 1 scope, from the DTL deck)

| Card | TRAVEL routine | xtravel object | Notes |
|---|---|---|---|
| 3 | `DRIFT` | `DriftTrv` (half step) | phase from `v_z = beta*c/sqrt(1+tan(x')^2+tan(y')^2)` |
| 5 | `QUADRUPOLE`/`QUADR`, `FOCUS`, `MULTIABERRATIONS` | `QuadrupoleTrv` (half step, entry/exit flag) | `QUADC`/`THIRD` (Colton) and `QUADFRINGE` only if a lattice uses them |
| 13, 15 | `APPLYAPERTURE` | `ApertureTrv` | applied before and after each element when `CAP` is set |
| 21 | `RFVALUES_MOD` | `RFPhaseResetTrv` + loader bookkeeping | D6 |
| 22 | `CAVITY` | `CavityTrv` | thin gap: energy gain with the radial term `XI0`, transverse RF kick `DEL`, update of `P0` |
| 23 | step size | deck loader | D4 |
| 24 (+) | `SPACECHARGES` -> `CHECKMESH`, `SCHEFF`, `SCHEFFINIT` | `SpaceChargeSchefTrv` | rings/toroids of charge in r-z with elliptical scaling. Mesh rebuilt when the bunch shape or `P0` changes (`LASTP0`). Options: adjacent bunches, box integration, DC beam |
| 24 (-) | `CLASCH` | `SpaceChargeCoulombTrv` | direct pairwise Coulomb sum. **Not used in any LINAC4/LINAC3 deck -> out of scope; to confirm with users (`presentation_notes.md` X1)** |
| 16 | RF phase coupler | loader bookkeeping | `RFPHI += value`, used in CCDTL |
| 33, 34 | `AVGOUTPUT`, `RMSOUTPUT` | `StatsMonitorTrv` | **also called inside `SPACECHARGES`** (centroids and rms feed `SCHEFF`), so they double as diagnostics along s |
| 37, 39 | beam output | `xtravel.io.write_dat` | binary `.DAT`, both byte orders |

**LINAC4** (`linac4_inventory.md`): DTL, CCDTL and PIMS need only the cards above plus card 16.
MEBT adds card 20; the transfer line adds 4, 7, 17, 20, 32, 70; LEBT and chopper-on runs need field
maps (46, 50, 54). **LINAC3** (`linac3_inventory.md`): the repository has only ITL (source -> RFQ:
field maps, bends, slit, multi-charge-state) and ITM (RFQ -> IH: needs only cards 7 and 20 beyond M1).

**Left out of the port, to confirm with users and developers** (`presentation_notes.md`):
Coulomb-law space charge (X1), quadrupole fringe fields (X2), the Colton quadrupole, which is dead
code in this source (X3), field maps (X4, deferred), RFQ (X5), diagnostic-only cards (X6).

## 5. Milestones

Every milestone ends with a **validation report** in `docs/` (see section 7) and a tagged commit.

### M0 - Infrastructure (no new physics)
1. Create the `xtravel` package skeleton: `pyproject.toml`, xobjects entry point, `pytest`,
   `docs/`.
2. **Fortran reference.** Write a reproducible build script and record compiler flags and git
   hash. Build both the pristine `d501fb6` and the current `HEAD`, run the DTL deck on both, and
   show the outputs are bit-identical. This proves the extra code is debug-only. Then add a dump
   at full precision (raw binary): the beam after every element and after every SC step, plus the
   scalars `P0`, `RFPHI` and `WC`.
3. **Run wrapper.** TRAVEL cannot take paths in file names, so each run gets its own temporary
   directory, with the deck and beam copied in and the outputs collected.
4. **I/O.** `read_dat`/`write_dat` (`.DAT` <-> `xt.Particles`, both byte orders), and a deck
   parser that applies exactly `RdDeck`'s unit conversions (unit-tested card by card against the
   values Fortran prints).
5. **Coordinate conversion** and a round-trip precision test (the risk in section 3).
6. **Comparison library and report generator.** Per coordinate: max absolute and relative
   difference, ULP histogram. Also: identical loss set (`id`, element), centroids, rms,
   emittances, and difference curves element by element. Writes markdown, PNG and CSV into
   `docs/validation/`.

### M1 - Single-element decks
Each test uses two beams: the 89 204-particle `DTL_IN.DAT`, and about 20 hand-picked particles
(on axis, large amplitude, large delta, near the aperture, near +-pi in phase).

| Test | Content | Pass criterion |
|---|---|---|
| 1a | drift, NS = 1 and 4 | bit-identical (0 ULP). **Done** |
| 1b | quadrupole, focusing and defocusing, NS = 1 and 4 | 0 ULP. **Done** |
| 1c | aperture (13/15) with particles placed to be lost | identical loss set; 0 ULP for survivors. **Done** (also lost rows) |
| 1d | cavity, card 21 off | 0 ULP target, <= 1e-14 relative accepted. **Done: 0 ULP** |
| 1e | drift-cavity-drift-cavity with card 21 on | same as 1d, and identical `RFPHI` and `P0` after each cavity. **Done: 0 ULP, also WC** |
| 1f | `SCHEFF` space charge in a drift, NS = 1 and 4, fixed and dynamic mesh (`DR = DZ = 0`) | every value within relative 1e-12 OR 1e-11 x rms (D14, calibrated per deck on the 1-ULP noise floor), serial context; any larger difference explained. **Done: 0 ULP** (D19; the card's mesh is always replaced, Q15) |
| 1g | space charge in a quadrupole | same as 1f. **Done: 0 ULP**, also the first 4 DTL cells with SC |

The pass criteria are proposals to be confirmed: "0 ULP" may relax to a few ULP if gfortran
and gcc order operations differently. Any such case is analysed and documented, not just
accepted.

### M2 - Simple MeV proton lattice
About 3 MeV protons at 352.21 MHz. Layout: `D Q D C D Q D C D Q D C D`, with values taken from
the first cells of the existing Linac4 DTL deck, so the lattice is realistic and known to work.
* Runs: space charge off, then on at beam currents 0, 30 and 62.44 mA, each with NS = 1 and 4.
* Comparison: end-point beam (per particle), plus centroids, rms and emittances after every
  element and every SC step.
* **Done (2026-12-21): all 8 runs 0 ULP** at every snapshot, `xt.Line` end beam bit-identical,
  moments equal to TRAVEL's AvgOut/RMSOut (D20, `validation/m2_lattice/report.md`).

### M3 - LINAC4 (H-) and LINAC3 (Pb)
1. **LINAC4 core: Done 2026-12-21** (D21, `validation/m3_linac4/report.md`: 1,048 cards, every card
   0 ULP, 3,521 AvgOut and 3,521 RMSOut rows identical, each section as one xt.Line bit-identical).
   LINAC4 core: DTL -> CCDTL -> PIMS (3 -> 160 MeV, 62.44 mA), decks from
   `/box/Public/L4/Model_Repository_al_oct2012` (`xtravel.reference.repos`). Needs only card 16 beyond M1.
   Extensions, each through the M1 procedure: **MEBT (card 20): Done 2026-12-22** (D22, 121 cards
   0 ULP, card 20 as native `xt.Rotation`), **transfer line (4, 7, 17, 32, 70): Done 2026-12-22**
   (D23, every L4T deck of the repository 0 ULP, quirks Q21-Q23).
   Field-map sections (LEBT, chopper on) are a separate decision.
   LINAC3: ITM (Pb29+, RFQ -> IH; beam `RFQ_out29.dat` available) right after the LINAC4 core.
   ITL needs field maps and its input beam is missing. The IH tanks are not in the repository.
2. Run the full comparison as in M2. Pb adds per-particle charge and mass (multi-charge-state
   beams), which xsuite handles through `charge_ratio` and `chi`.
3. Measure performance: serial versus OpenMP context, against TRAVEL's run time. OpenMP charge
   deposition is not deterministic, so the reference runs use serial.

### M4 - Swap to native xsuite elements
Swap **one effect at a time** and leave everything else as `*Trv`. Every TRAVEL element, its xsuite
counterpart, the model differences and the expected or measured LINAC4 effect: `element_map.md`.

| Swap | Expected differences to examine |
|---|---|
| constants -> CODATA | `Q0` and masses (~ 1e-6 relative). **Done 2026-12-22** (D24, `validation/m4_1_constants/`): code constants <= 2e-8 on moments; mass of the input beams is the real effect |
| `DriftTrv` -> `xt.Drift` (expanded and exact) | TRAVEL's `x += L*x'` and `tan()`-based time of flight versus canonical drift. **Done 2026-12-22** (D25, `validation/m4_2_drift/`): expanded = TRAVEL to <= 5e-6; exact: 0.1-0.3 % from the MEBT |
| `QuadrupoleTrv` -> `xt.Quadrupole` | hard-edge linear matrix with phase from the mean v_z, versus xtrack's integrator. **Done 2026-12-22** (D26, `validation/m4_3_quadrupole/`): mat-kick-mat = TRAVEL to <= 7e-6; exact: 1e-4 to 7e-4 from the MEBT |
| `CavityTrv` -> **native RF gap** (redefined 2026-12-22, D27) | `xt.Cavity` gives a longitudinal kick only: no radial `XI0` dependence and no RF focusing `DEL`; `xt.RFMultipole` cannot give the axially symmetric RF focusing (normal/skew multipoles have opposite signs in x and y). A swap to `xt.Cavity` would only measure known missing physics, so instead: (1) quantify the missing terms with switches in `CavityTrv` (radial dependence, RF focusing off); (2) proposal `docs/proposals/rf_gap.md` for an opt-in native RF gap (N1) and a reference following the synchronous particle (N3), in xsuite's conventions; (3) prototype in xtravel, validate against `CavityTrv` (single gap, then LINAC4 with native drift and quadrupole); (4) move to the xtrack fork as a PR when the user decides. New element `RFGap` bootstrapped from `xt.Cavity` (D28): **bootstrap done 2026-12-22** (bit-identical to `xt.Cavity`); **stage 2 done 2026-12-22**: gap physics (radial_model 1, transit-time factor, update_p0c), `native.NativeGap` swap (D30); LINAC4 MEBT -> PIMS with every gap swapped: within 0.2 % in rms sizes and emittances, `xt.Cavity` physics loses 3600 more particles (`validation/m4_4_gap/report.md`). **Combined swap done 2026-12-27** (`validation/m4_4_combined/report.md`: native drift + quadrupole + RFGap within 0.2-0.5 % in rms sizes and emittances, effects additive to <= 2e-4); **N3 done 2026-12-27** (D31, `validation/m4_4_n3/report.md`: synchronous reference changes LINAC4 by <= 1e-5; phases frozen in advance bit-identical). |
| `SpaceChargeSchefTrv` -> xfields `SpaceCharge3D` (FFT PIC) / `SpaceChargeBiGaussian` | r-z rings versus 3D PIC. `SpaceCharge3D` fixes the Lorentz scaling `gamma0` when built, which matters in an accelerating linac. Mesh and slicing sensitivity. As for the cavity, missing linac physics (N4, N5) is added to xfields opt-in rather than only measured. |

* For each swap: single-element numbers, M2 and M3 numbers, a first-order analytic estimate of
  the expected difference, and a verdict ("explained", "TRAVEL approximation", or "xsuite gap").
* Optional third reference: RF-Track through xtrack's existing interface.
* Where the native element lacks physics, the M4 step becomes "extend xsuite" (D27): opt-in element or
  field, default behaviour unchanged (xtrack/xfields test suites pass), validated against the `*Trv`
  element; the end state is a LINAC4 (and LINAC3) model with native elements only that agrees with
  xtravel to the level set per study.

### M5 - Report and presentation
* A consolidated report for the xsuite and TRAVEL teams: method, M1-M4 results, the catalogue of
  physics differences, the TRAVEL quirks log, and proposals. Candidate proposals: a linac gap
  element and an r-z space-charge solver in xtrack/xfields, a reference energy that follows the
  synchronous particle, and per-element `gamma0` in `SpaceCharge3D`.
* A slide deck derived from the report.
* Proposal to the xsuite team: add `xtravel` to the `xsuite` meta-package (as xcoll), and the list
  of upstream PRs for the generic physics (D1).
* **Every item in `presentation_notes.md`** (scope exclusions X1-X6, version, model questions) is put
  to the users and developers explicitly.

### M6 - Port every TRAVEL card (full coverage, D29)
Aim (user, 2026-12-22): port **everything** in TRAVEL. A card is left out only if
(a) it is not needed (dead code, or a flag nothing reads),
(b) a native xsuite element reproduces it identically (shown by a test to the M1 precision criteria in
    TRAVEL's frame; otherwise it is ported), or
(c) it only reports, and a Python call on monitors or particles does the same (statistics, files).
A reporting card that also changes the tracking is ported for that side effect. Every port follows
the M1 recipe (`*Trv` element, `docs/physics` file, single-element deck against TRAVEL, element-map
section with its native equivalent, D27), and every card gets a test lattice (below or a new
single-element deck). This supersedes the scope exclusions X1-X6 of `presentation_notes.md` except
where the table says "not needed".

**Card classification** (from `src/RayRun.f90`, `d501fb6`; "port" = `*Trv` element or deck-reader
feature; RNG = uses Fortran `RANDOM_NUMBER`, validated statistically plus a deterministic test with
injected random numbers):

| Card | What it does | Decision | Test lattice |
|---|---|---|---|
| 1 | random addition to the coordinates (`RANDADD`) | port (RNG) | single-element |
| 2 | RF frequency change | port | EOS 1 |
| 6 | slit (any coordinate) | port | EOS 2, 3 |
| 8 | beam scale (momentum spread, emittance) | port | EOS 2 |
| 9 | repeat a block of cards | port, in the deck reader | single-element |
| 10 | absorber (energy loss, scattering) | port (RNG) | single-element |
| 11 | MAFIA 3D field | port, with the field maps | single-element |
| 12 | reference particle definition (new P0, phase, mass, charge) | port | single-element |
| 14 | arbitrary R matrix | port | single-element |
| 18 | sextupole | port | single-element |
| 19 | solenoid | port: **done 2026-12-23** (`SolenoidTrv`, 6h, 29 cases 0 ULP; Q30, Q31) | EOS 3 |
| 24, I < 0 | Coulomb-law space charge (X1) | port (O(N^2): GPU context) | LINAC4 MEBT, single-element |
| 5 fringe flags, 25 | quadrupole fringes (`QUADFRINGE`, X2) with card 25's multipole aberrations `DB` and third-order flag | port | single-element |
| 25 Colton flag | `QUADC` | **not needed**: dead code (`COLTON = .FALSE.` on entry, X3) | - |
| 26 | octupole impulse | port | single-element |
| 27 | accelerator column (electrostatic) | port | single-element |
| 28, 30 | N-dimension and 2D ellipse cuts | port (they remove particles) | EOS 2, 3 |
| 29 | linac flag: `HE1 = 0` stops the phase advance in drifts and bends (DC beams) | port | EOS 3, 4 (LEBT) |
| 31 | decay (pions, muons) | port (RNG) | single-element |
| 40-59 | 2D and 3D static and RF field maps (X4) | port | EOS 2, 4; LINAC4 LEBT, chopper |
| 60-69 | absorber with mapped field | port (RNG) | single-element |
| 71 | **RFQ quadrant field map** (`EB3DMapRFQ.f90`; X5 revised: TRAVEL can track an RFQ) | port | to find (LINAC4 or LINAC3 RFQ map) |
| 80 | RF phase synchronisation of consecutive field maps | port | with 40-59 |
| 82 | filter (charge state, energy window; X6) | port | EOS 5 |
| 85 | Twiss: rematches the beam to given Twiss parameters | port | single-element |
| 87 | read a new beam (.DAT) mid-deck | port, in the driver | single-element |
| 90, 95 | start/stop R-matrix calculation; 90 **switches space charge off** | port the side effects; matrix display in Python | LINAC4 TL zero-dispersion deck |
| 96 | centre the beam (subtract centroids) | port | single-element |
| 99 | multiply the card 22 voltages by a factor | port | single-element |
| 32-34, 36-39, 70 | outputs, acceptance | done (M1) | - |
| 35, 72, 81, 83, 84, 86, 91, 97, 98 | single-particle output, envelopes, field output, spectrum, ND emittance, wanted-emittance level, R-matrix display, SEM-grid simulation, phase folding in the averages output | Python (reporting only) | compared with TRAVEL's files |
| 88 | sigma-matrix entry (`SMATRIX`); read by card 28 type 2 (corrected 2026-12-22: not 'read by nothing') | **port** (with 28) | - |
| 89 | commented out in TRAVEL | **not needed** | - |
| text beam input | TRAVEL's formatted `.DAT` (`DATREAD`, `Output_mod.f90:419`) with a charge and mass per particle | port, in `xtravel.io` | EOS 3 |

**Test lattices from EOS** (`/eos/project/h/hsl/HadronLinacs`, found 2026-12-22; `J/` =
`Linac3/Misc/Joshua/JSHCERNWorkspace/Travel Simulations/`). Copy each into `reference/decks/` with its
beam and field maps before use (EOS is not always mounted):

| # | Deck + beam | Covers | State |
|---|---|---|---|
| 1 | `J/Path Manager/Travel/Example/BeamLine.in` + `InputBeam.dat` (Pb25+, 976) | card 2, SC 10 mA, bends, bunchers; `ExpectedResults/` from the original Windows TRAVEL | blocked: 2 |
| 2 | `Linac3/Argon/Argon_Measurement_Campaign_Spring14_Spring15/PATH_Travel_Line/ITL_opAr_LEBT_Corrected2015_04_16.in` + `Ar11_operational_dE_per_E_2percent_shuffled.dat` (Ar11+, 208 654), maps `SOL3cut1/2.mf2` | 6, 8, 28, 46 | blocked: 4 cards |
| 3 | `J/Path Manager/Early work/Beam Dynamics/PATH/LINAC3-LEBT/lebtlinac3.in` + `pathInput.dat` (16 365, text format); variant `J/Travel (no path) Work/1.LEBT/itl/27plus-path.in` | 19 (+ 6, 28) | blocked: 19, text input |
| 4 | `J/Travel (no path) Work/1.LEBT/itl/giulia/ITL_op.in` + `multi10.dat` (+ `_1percentdpp`, `_5percentdpp`, `multi10_29`), map `../SOL3.mf2` | 46 with several charge states | blocked: 46 |
| 5 | `J/Path Manager/Early work/Beam Dynamics/PATH/Import Files/mebt30.in` | 82 with SC | blocked: 82; beam `mebt_in.dat` in an unknown binary layout (try `29MEBT_in.dat`) |
| 6 | `Linac2/PATH/linac2/travel/Linac2/Linac2.in` + `travelBeam.dat` (50 000 p, 202.56 MHz) | full Linac2: 3 tanks, 130 gaps, card 21, SC; `TRAVEL.OUT` beside it | **done 2026-12-27**: copy in `~/cern/acc-models-linac2/travel/Linac2`; 3 decks bit-exact (`tools/m3_linac2.py`, `validation/m6_linac2`); the 2008 outputs differ from the first SC step on (TRAVEL 4.06 space charge) |
| 7 | `Linac2/PATH/linac2/Transfer line Linac2/bending4a.in` + `TravelBeam.dat` | 22 bends, 24 rotations, 36 quads | builds today |
| 8 | `J/Travel (no path) Work/IH/27_IHtuned_apon2.in` + `27MEBT_OUT.dat` (Pb27+, 9 464) | LINAC3 IH tanks, 99 gaps | copied by the user to `~/cern/acc-models-linac3/sections/IH` (2026-12-27): 3 decks bit-exact (`tools/m6_linac3_ih.py`, `validation/m6_linac3_ih`, Q32); the 2013 run reproduced to 1e-13 up to card 153, then rounding amplified by a debunched beam. Physical settings still to be confirmed by the expert (Jan 2027) |

The TRAVEL outputs on EOS (lattices 1, 6, 7) come from the old Windows TRAVEL: a version comparison
with our `d501fb6` build, reported in the presentation notes.

**Order:** (1) text beam input, then the cards of EOS 1-5 (2, 8, 6, 28/30, 19, 29, 82) and Linac2
(EOS 6, 7) end to end; (2) field maps 46, then 40-59, 80, 11, 71; (3) the remaining physics cards
(1, 9, 10, 12, 14, 18, 25 and quadrupole fringes, 26, 27, 31, 60-69, 85, 87, 90/95, 96, 99,
Coulomb SC); (4) the reporting cards in Python. M4's native swaps are extended to each new card
(element map, D27).

**ALLCARDS (D32, user 2026-12-27):** a synthetic proton linac with every TRAVEL card, the 1-to-1 proof
where no real model covers a card (`tools/allcards.py`, `reference/decks/allcards/`,
`validation/allcards/`). Stage A (cards ported today: 2, 3, 4, 5, 15, 21, 22, 23, 24, 33, 34, 37):
1 -> 40.6 MeV in 28.4 m, beta <= 44.3 m, abs(D) <= 0.21 m, 2 mA, **bit-exact** (0 ULP every card,
1420/1428 output rows, one xt.Line). Stage B1 (2026-12-28): + 7, 16, 17, 20, 13, 6, 8, 28+88, 29,
30, 82, 19, 32, 36, 38, 39, 70 (30 card types), beta <= 39.9 m, abs(D) <= 0.29 m, 0 ULP. Stages B2-B5
(2026-12-28): cards 9, 12, 96, 98, 99, 14, 18, 26, 25, the quadrupole fringes, 85, 90, 91, 95, 84
and the output cards ported (M1 groups 6i-6m, 0 ULP) and added: 49 card types, 0 ULP; TRAVEL bugs
Q33-Q43 found on the way. Coulomb SC (24, I < 0), all field maps (40-59, 71, 80), 27 (as broken as TRAVEL, D40), 87 (card by
card, D41) ported too; 11 refused (TRAVEL stops). 1, 10 (own seeded
generator, statistical validation of the random parts, D39, D42), 60-69 and 31 ported too: every card TRAVEL reads is ported. Stage B: each card of the order below is added to ALLCARDS
where it belongs as it is ported (plan in `validation/allcards/README.md`).

**Status (2026-12-22):** done, each 0 ULP against TRAVEL in the M1 harness: text beam IO
(`io.read_txt`, `write_txt`), card 2 (6a), 8 (6b), 6 without random addition (6c), 30 (6d), 29 (6e),
82 incl. the continuous filter (6f), 28 with 88 (6g); RDNEW's word-count check for every card;
reads past DATUM refused (Q29). Next: 19 (solenoid), then Linac2 end to end (copy the EOS decks to
`reference/decks/` first).

### M7 - Split the package into core and reference (user, 2026-12-28)
**When:** after ALLCARDS stage B is committed, and before the M5 presentation material (the talk shows
the final layout). Not started until the user says so.

**Status (2026-12-29):** done (D44), except the removal of the old-path aliases (after M5).

* **Goal:** the modelling code (`beam_elements/`, `deck.py`, `lattice.py`, `native.py`, `coords.py`,
  `io.py`, `constants.py`, `stats.py`, `beams.py`) no longer depends on the Fortran tooling: xtravel
  installs and runs with xsuite alone, without gfortran or the TRAVEL tree.
* **Move** `fortran.py`, `compare.py`, `validate.py` and `rf_gap_reference.py` into a new subpackage
  `xtravel/reference/`; also `repos.py` and `headers/` if they serve only the comparison.
* **Untangle first:**
  * `lattice.py` imports `Snapshot` from `compare`: either move `track_cards` and `Snapshot` into the
    subpackage, or keep `Snapshot` in a small core module;
  * `tools/allcards.py` takes `ROOT` from `fortran.REFERENCE_DIR`;
  * check every other core module for real imports of the Fortran tooling (mentions of `.f90` files
    in docstrings do not count).
* **Compatibility:** the old import paths stay as re-exports for a while, so the tests and
  `tools/m*.py` keep working; then the callers are updated and the re-exports removed.
* **Done when:** the full test suite passes; LINAC4, Linac2, IH and ALLCARDS still match at 0 ULP;
  `import xtravel` and a native swap work without the reference subpackage.
* A decision entry in `decisions.md` and a journal entry.

## 6. Risks

| Risk | Mitigation |
|---|---|
| Coordinate round trips break bit-exactness | Measured in M0; fallback is `ParticlesTrv` (section 3) |
| Hidden global state in Fortran (`TOTLEN`, `LASTP0`, `CHECKMESH`, statistics computed inside `SPACECHARGES`, `ONETRACK`, `-finit-local-zero`) | List every module variable an element reads; dump `P0`, `RFPHI` and `WC` at every step |
| TRAVEL bugs and quirks. Examples so far: drift `x += L*x'` versus `tan(x')` in v_z; in `CAVITY`, `GAMMAA` is computed from `BETA0` while `BETAA` comes from `WC`. | D8: reproduce, log, discuss |
| `src/` was edited by Copilot | M0 bit-identical check against `d501fb6` |
| Fast-moving xsuite upstream | Pin versions per milestone; rebase between milestones |
| The LINAC3 and LINAC4 decks need large features (field maps) | Card inventory as the first step of M3; re-plan then |

## 7. Documentation

```
xtravel/docs/
  00_PLAN.md              this document (versioned)
  decisions.md            decision log (D1..., with date, context, alternatives)
  journal.md              dated log of work and findings
  travel_quirks.md        suspected TRAVEL bugs and inconsistencies
  coordinates.md          TRAVEL <-> xsuite mapping and precision study
  physics/<card>.md       one per element: equations, Fortran line refs <-> C code
  validation/<test>/      report.md + plots + csv, generated by the harness
  report/                 M4/M5 report and slides
```
Reports are generated by scripts in the repo, so anyone can regenerate every number and plot.

## 8. Open questions for you

1. ~~Package placement (D1)~~ - decided: `xtravel` family package aimed at the `xsuite`
   meta-package; generic physics contributed upstream.
2. ~~Reference version~~ - answered 2026-12-20: `d501fb6` is **not** the production TRAVEL. The
   production version still has bugs that break compilation and running on Linux. The
   reference for this project is our Linux build of `d501fb6`; the version difference does not
   matter for the port. (`TravelDNoll` likewise.)
3. ~~Precision criteria~~ - accepted 2026-12-20: 0 ULP for per-particle kernels (a few ULP only
   with a documented reason), <= 1e-13 relative for space charge on a serial context.
4. ~~Coulomb space charge~~ - answered: only rings of charge in LINAC4 and LINAC3 (but see X1).
5. **LINAC3 IH tanks and ITL input beam** - the user is investigating in parallel.
   **Blocking only for the LINAC3 part of M3**; work stops there and asks.
