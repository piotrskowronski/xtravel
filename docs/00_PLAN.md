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
   `/box/Public/L4/Model_Repository_al_oct2012` (`xtravel.repos`). Needs only card 16 beyond M1.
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
| `CavityTrv` -> **native RF gap** (redefined 2026-12-22, D27) | `xt.Cavity` gives a longitudinal kick only: no radial `XI0` dependence and no RF focusing `DEL`; `xt.RFMultipole` cannot give the axially symmetric RF focusing (normal/skew multipoles have opposite signs in x and y). A swap to `xt.Cavity` would only measure known missing physics, so instead: (1) quantify the missing terms with switches in `CavityTrv` (radial dependence, RF focusing off); (2) proposal `docs/proposals/rf_gap.md` for an opt-in native RF gap (N1) and a reference following the synchronous particle (N3), in xsuite's conventions; (3) prototype in xtravel, validate against `CavityTrv` (single gap, then LINAC4 with native drift and quadrupole); (4) move to the xtrack fork as a PR when the user decides. New element `RFGap` bootstrapped from `xt.Cavity` (D28): **bootstrap done 2026-12-22** (bit-identical to `xt.Cavity`). |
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
