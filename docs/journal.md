# Journal

Dated log of work and findings, newest first.


## 2026-12-29 - M7: core / reference split

Done:
* `fortran`, `compare`, `validate`, `rf_gap_reference`, `repos` moved to `xtravel/reference/`;
  `Snapshot` to the core module `xtravel/snapshot.py` (the only core import of the tooling). Old
  paths kept as `sys.modules` aliases; tests, tools and docs use the new paths. scipy now an optional
  extra (`reference`). D44.
* `tests/test_core_standalone.py`: the package copied without `reference/` imports, reads a deck,
  builds the line, swaps native drift and quadrupole and tracks, in a fresh interpreter.
* Found while testing: a bare `from . import stats` in `validate.py` (fixed); an exact native drift
  gives NaN when |y'| > 1 after an absurdly strong test quadrupole (expected, TRAVEL's slope drift
  does not; test quadrupole weakened).

State: full suite 767 tests: 758 passed + the 9 hit by the import bug rerun and passed, 4 skipped;
ALLCARDS 0 ULP (59 card types).

Next: M5 presentation material; remove the old-path aliases after M5; LINAC3 ITM waits for the
expert (January 2027).

## 2026-12-28 - ALLCARDS stage B (B1-B5): 49 card types bit-exact; cards 9, 12, 14, 18, 25, 26, 84, 85, 90, 91, 95, 96, 98, 99, quadrupole fringes and output cards ported; M7 planned

Done (home machine):
* B1: the 17 card types already ported added to ALLCARDS (solenoid + decoupling rotation in the
  MEBT, bend edges and fringes with card 17, slit, filters, cuts, shift, rotated quadrupole,
  coupling cells with card 16, outputs); rematched (beta <= 39.9 m); cut levels chosen so that
  every cut removes particles.
* Ported, each with an M1 group at 0 ULP against TRAVEL: 9 (repeat, unrolled by
  `lattice.execution_order`; repeated snapshot keys paired by occurrence, D33), 12 (reference
  particle, sets mass0/q0 too; prints AvgOut/RMSOut, `lattice.PRINTS`), 96 (centre), 98 (folding in
  `AvgOutTrv`), 99 (voltage factor) - group 6i; 14 (matrix row, RAY2 shared, PRETYPE/NEXTYPE) -
  6j; 18 and 26 (sextupole, octupole; gfortran's integer-power trees checked) - 6k.
* Card 25 and quadrupole fringe fields (D34): `QuadFringeTrv`, aberrations in `QuadrupoleTrv`,
  drift shortening - group 6l (14 cases). Card-25 cos/sin needed glibc libmvec, as gfortran -O3
  vectorised TRAVEL's loop (Q40, found by objdump after a few-ULP mismatch).
* Cards 85 (Twiss rematch), 90/91/95 (R-matrix probes; 90 switches SC off), 84 (its AVGOUTPUT),
  output-only 35, 72, 81, 83, 86, 97 (D35) - group 6m (11 cases). Card 90's AvgOut row is printed
  mid-card (validate: recorder kind 5); 84 and 90 print no RMSOut row.
* Coulomb's-law space charge (card 24, I < 0; X1): `trv_clasch` C kernel, M1 6n (D36).
* (r, z) field maps (cards 40-49) and card 80: map reader as EBINIT2D, `trv_ebmap2d` C kernel
  (reference, then particles; DRKNYS), M1 6o (23 cases, synthetic maps, all ten types, losses),
  0 ULP (D37). Quirks Q44-Q47: the reference reads z and r as Ex, Ey; types 8, 9 switch on no field;
  the reference field at the last mesh line depends on the beam's last particle; the particle phase
  uses L / V0 against the reference's L / VAV (an on-reference particle slips 0.02-0.08 deg per gap).
* ALLCARDS B7: + Coulomb SC and three maps (45; 80 1, 41, 41, 80 0): 52 card types, 0 ULP,
  1530/1537 rows; full suite 568 passed before the map port, M1 6o + deck tests 97 passed after.
* LINAC4 LEBT (real deck, 3 solenoid maps `*.mf2`, SC 8 mA): 0 ULP every card, 118/118 rows, line
  0 ULP; now `tests/test_m3.py::test_linac4_lebt` (50 s, not opt-in). LINAC3 ITL still needs its beam.
* 3D maps (cards 50-59): `read_map3d`, `trv_ebmap3d` (QUAF in Fortran order: TRAVEL's reads past a
  dimension reproduced, Q48); M1 6o +13 cases, 0 ULP; **LINAC4 MEBT chopper on** (3D quadrupole and
  plate maps, 92 841 particles): 0 ULP every card, 1877/1877 rows (`test_linac4_chopper_on`, opt-in).
  With card 81 on, a 3D map aborts TRAVEL (writes to unit FLDFILE): ALLCARDS switches 81 off first.
* Card 71 (RFQ quadrant): `read_rfq`, `trv_ebmap3drfq`, POSS / EORU state (D38); M1 6o +7 cases 0 ULP
  (TRAVEL segfaults on NaN beams there). Card 11 always stops TRAVEL (FNAME never set): refused (Q49).
* User decisions (2026-12-28): random cards implemented but excluded from bit comparisons (D39; TRAVEL
  itself is not reproducible, Q50); card 27 ported as it is (D40); card 87 card by card only (D41).
* Card 87 (`NewBeamTrv`): DATREAD keeps WAVEL, TWOPIFREQ from the old FREQ (Q51, `freq_derived`);
  `test_new_beam` 5 cases (21 -> 777 particles, SC, gap, card 29, card 2) 0 ULP.
* Card 27 (`AccColumnTrv`, C `trv_accl`), Q41 reproduced: M1 6p 0 ULP (column skipped, running,
  SC, aperture, all three beams); ALLCARDS adds a skipped and a running column at the end.
* Card 1 (`RandomAddTrv`) and card 10 (`EnergyLossTrv`, `MultiScatTrv`, C kernels) with xtravel's
  seeded generator (`TrvRandom`, GAUSSDEV order): deterministic parts 0 ULP (M1 6q, 6r), random parts
  by moments (`validate.run_statistical`, D42: 1.1 and 0.8 sigma; a 5 % change fails at 14-16 sigma).
* Cards 60-69 draw no random number: `FieldMapAbsTrv` (C `trv_ebabs2d`) 0 ULP, M1 6s (11 cases);
  found Q52 (PHI0 ignored, on-axis read before SOLF, DIFABSE sign) and Q53 (density effect NaN for
  beta > eps < 1, crashes TRAVEL's RMS output; PRINT of DW).
* Card 31 (`DecayFlagTrv`, `DecayTrv`, D43): every TRAVEL card is now ported. Decays by moments on
  a pion/muon beam (1.9 sigma; altered deck 12-21 sigma); proton beam 0 ULP (M1 6t). Q54.
  `compare_statistical`: variance error from the fourth moment; mass column compared.
* ALLCARDS B7: 59 card types, 0 ULP every card and as one line, 1537/1544 rows.
* Full suite before cards 1/10/60-69: 714 passed, 4 skipped; after card 31: 766 passed, 4 skipped.

Next: M7 (core / reference split) waits for the user; LINAC3 ITM waits for the expert (January 2027).
* B2-B6: those cards added to ALLCARDS: 49 card types and Coulomb SC, 0 ULP every card,
  1527/1534 output rows, one xt.Line (84 left out: it crashes TRAVEL, Q43).
* TRAVEL quirks Q33 (short card 12 zeroes MASS, CHARGE), Q34 (card 98 changes the beam), Q35
  (repeat numbering), Q36 (card-14 rows mix particles), Q37 (sextupole kick lacks the step length,
  divergent in NS), Q38 (octupole chromatic term), Q39 (quadrupole fringe map wrong by a factor
  K/(2a): CSN exponent 1/3 instead of 2/3; fringes destroy the beam), Q40 (libmvec), Q41 (card 27
  broken: skipped, or the reference energy collapses), Q42 (card 85 centres), Q43 (card 84 crashes);
  presentation notes.
* Plan: M7 (split core / reference subpackage), user request; not started until the user says so.

State: committed. Full test suite before cards 14/18/26: 434 passed, 3 skipped; after: see below.

Next: decisions needed on 27 (broken in TRAVEL, Q41) and 87 (the beam can change size mid-deck);
then card 31 (decay, D39); the RNG cards (1, 10, 31, 60-69) need the deterministic-generator decision.

## 2026-12-27 - M4.4 combined swap and N3; Linac2 and LINAC3 IH bit-exact; ALLCARDS stage A

Done (home machine):
* M4.4 combined swap (`tools/m4_combined.py`, `validation/m4_4_combined`): native drift +
  quadrupole + RFGap on LINAC4 within 0.2-0.5 % of TRAVEL; single-swap effects additive.
* N3 (D31): `TrvState.reference`, `native.set_reference`, `native.freeze_gap_phases`;
  `tests/test_n3.py` (phases beam-independent bit for bit; frozen phases bit-identical);
  `tools/m4_n3.py`, `validation/m4_4_n3`: <= 1e-5 effect on LINAC4.
* Linac2 (EOS 6, user's copy `~/cern/acc-models-linac2`): `tools/m3_linac2.py`; 3 decks bit-exact;
  the 2008 Windows outputs differ from the first space-charge step on.
* LINAC3 IH (user's copy `~/cern/acc-models-linac3/sections/IH`): `tools/m6_linac3_ih.py`; 3 decks
  bit-exact; unquoted labels refused by d452ecc (Q32, run from quoted copies); the 2013 run
  reproduced to 1e-13 up to card 153, then rounding amplified in a debunched beam.
* ALLCARDS (D32, user request): `tools/allcards.py` builds, matches (xtravel probe tracking) and
  validates a synthetic proton linac 1 -> 40.6 MeV; stage A bit-exact against TRAVEL
  (`validation/allcards`).

State: all of the above committed. Tests after the N3 change: test_m1_elements 303, test_m2 10,
test_native, test_rf_gap 22, test_deck 22, test_coords 3, test_n3 2, test_ascii 1 pass.

Next: ALLCARDS stage B, first the cards already ported but not yet in the deck (README table), then
port the small cards (12, 96, 99, 87, 9) and add each to ALLCARDS.

## 2026-12-23 - M6: card 19 (solenoid) bit-exact; quirks Q30, Q31

Done (home machine, Fedora 44, Python 3.14): pulled the desktop's 43 commits; rebuilt `d452ecc+dump`
with patches 0002 + 0003; baseline tests pass (`test_m3` is opt-in, `XTRAVEL_M3=1`).
* `SolenoidTrv` (`solenoid_trv.py`, `elements_src/solenoid_trv.h`): SOLENOID/SOLO, hard-edge matrix
  + rotation by K L per half step, time of flight with v_z linear in s; deck card 19 (kG -> T);
  `lattice.py` card 19 as drift/quadrupole (aperture, NS sections, SC and RFPHASE between halves).
* M6 harness group 6h (`tests/m1_cases.py` `SOLENOID`): 10 decks x 3 beams = 29 cases, 0 ULP on the
  first run (both Q30 branches, Q31, B = 0, strong field, aperture, SC, RF phase tracking, chain).
* Q30 (signed small-angle test: H- uses the series at any K L; SOK 1 % low at K L = 1) and Q31
  (DT1 = 0 when v_z is unchanged: on-axis and neutral particles get minus their whole time of flight,
  -18.5 rad in 0.2 m at 3 MeV) with fixes; physics file `card19_solenoid.md`; element map; plan;
  presentation notes. EOS is not mounted on this machine: Linac2 waits for the user's copy to
  `~/cern/eos_copy`.

## 2026-12-22 - RFGap gap physics and LINAC4 swap (M4.4); M6 cards 2, 6, 8, 29, 30, 82 (status)

Done:
* **RFGap stage 2** (`rf_gap.py`, `elements_src/rf_gap.h`): opt-in `radial_model = 1` (energy gain
  q V T I0(Kr) sin(psi), K with gamma; RF kick from I1(Kr)/(Kr) at the mid-gap velocity),
  `transit_time_factor`, `update_p0c` (reference follows the synchronous particle), loss codes -60
  (stopped in the gap) and -61 (invalid). radial_model 0 without update stays bit-identical to
  `xt.Cavity`. NumPy reference model `xtravel/rf_gap_reference.py`; `tests/test_rf_gap.py` 22 tests.
* **LINAC4 swap** (`native.NativeGap`, D30; `tools/m4_gap.py`, `validation/m4_4_gap/report.md`):
  MEBT -> PIMS with space charge, all 261 gaps swapped: `RFGap` within 0.2 % in rms sizes and
  emittances, +0.27 keV, 14 particles lost differently; `xt.Cavity` physics: 3600 more lost, y
  emittance x4.7. Single gap: the whole difference is Q24 (K with gamma). Bug found by the first run:
  TRAVEL's voltage carries the signed charge, xtrack uses abs(q0): voltage = sign(CHARGE) VOLT.
* **M6:** text beam IO (`io.read_txt`, `write_txt`); cards 2 (`RFFrequencyTrv`), 6 (`SlitTrv`, no
  random addition), 8 (`ScaleTrv`), 28 + 88 (`SelectNDBlockTrv`: SELTWISS, DTRM, MIGS in Python
  floats), 29 (HE1 in the builder), 30 (`Select2DTrv`), 82 (`FilterTrv`, also continuous): M1
  groups 6a-6g, 119 cases, all 0 ULP. RDNEW's word-count rule
  (`deck.check_length`); all 189 known decks still read.
* Quirks Q25 (card 28 phase average over the dead flag), Q26 (card 29 vs drifts), Q27 (card 82
  units, plane check), Q28 (SMATRIX CLEAR), Q29 (optional words read past DATUM: a short card 28
  hangs TRAVEL; refused by xtravel, no known deck affected). Card 88 is read by card 28 (the plan
  said "read by nothing"). Docs: element map (cards 2, 6, 8, 22, 28/30, 29, 82), physics files
  `card02_rf_frequency.md`, `card06_08_30_beam_cuts.md`, `card21_22_cavity.md`; plan; D30;
  presentation notes.

State: M4.4 stage 2 done (gap alone). M6 step 1: 2, 6, 8, 28, 29, 30, 82, 88 and text input done;
19 open. All tests pass (one file at a time). Everything committed and pushed.

Next step (in this order):
1. M6: card 19 (solenoid; read `Solenoid.f90` first), then copy the EOS Linac2 decks to
   `reference/decks/` and run Linac2 end to end against TRAVEL (EOS lattices 6, 7).
2. M4.4: combined swap (native drift + quadrupole + `RFGap`) on LINAC4; then N3, the reference
   phase without TRAVEL's beam-following RFPHI.
3. Open: units of the IBSimu `pathInput.dat` (dp -1.43, -4.76); layout of `mebt_in.dat`.
Reminders: `~/cern/travel/docs/travel_fixes.md` is untracked in the user's TRAVEL tree (user to
commit). LINAC3 IH/ITL waits for the expert (January 2027).

## 2026-12-22 - EOS HadronLinacs decks; plan M6: port every TRAVEL card (D29)

Done: EOS mounted; 115 TRAVEL decks (88 unique) in `/eos/project/h/hsl/HadronLinacs` (Linac2,
LINAC3 ITL/LEBT/MEBT/IH). Unported card types in them: 2, 6, 8, 19, 28, 46, 82; plus a text beam format
and one binary beam of unknown layout. Linac2 linac and transfer line and the LINAC3 IH tanks build
today. Classified every card of `RayRun.f90` (D29); new findings: card 71 is an RFQ field map, cards
96-99 exist (centre beam, SEM grid, phase folding, voltage factor), card 85 rematches the beam,
card 88 is read by nothing, card 90 switches space charge off. Plan M6 written; element map updated.

State: M4.4 (RFGap stage 2) next; M6 queued. Next step: RFGap gap physics, then M6 step 1 (text
beam input, cards 2, 8, 6, 28/30, 19, 29, 82, Linac2 end to end).

## 2026-12-22 - RFGap bootstrapped from xt.Cavity (D28)

Done: the user chose a new element. `xtravel.beam_elements.RFGap` (`rf_gap.py`, `elements_src/rf_gap.h`):
same fields and kernel function as `xt.Cavity`; `tests/test_rf_gap.py` (11 tests) shows it is
bit-identical to `xt.Cavity` (thin, thick all models, lag, absolute time, harmonic in a line,
backtracking, ions, lost particles, serialisation). Proposal `docs/proposals/rf_gap.md`; Q24 (TRAVEL's
Bessel argument without gamma: 1.2e-4 of the gain at 3 mm); presentation item on whether gap physics
should become default.

State: RFGap stage 1 done. Next step: stage 2, the gap physics (radial_model, update_p0c) validated
against `CavityTrv` on a single gap, then the ablation runs and the LINAC4 chain.

## 2026-12-22 - Ultimate goal: native-only linac modelling (D27); M4.4 redefined

The user stated the ultimate goal: linac modelling with native xsuite elements only; xtravel is the
middle step and an option for linac users; xsuite core may be changed (opt-in, nothing changes for
PSB, PS, SPS, LHC, FCC); xtravel and native xsuite must agree closely even for the most complex
studies. Recorded as D27 in CLAUDE.md, README, plan (goal step 3, M4 rows), element map, presentation
notes. M4.4 is now "native RF gap": quantify the missing terms with switches in `CavityTrv`, write
`docs/proposals/rf_gap.md`, prototype in xtravel in xsuite's conventions, validate against
`CavityTrv`, then a PR to the xtrack fork when the user decides.

State: open choice for the user: extend `xt.Cavity` (opt-in fields) or a new element (e.g. `xt.RFGap`).
Next step: M4.4 step 1 (ablation runs) and the proposal.

## 2026-12-22 - M4.3 quadrupole swap; element map restructured

Done: D26. `xtravel.native.GradientQuadrupole` (collective; xt.Quadrupole with k1 from the gradient and
the actual P0) and `swap_line(..., quad=<model>)`. `tools/m4_quad.py` -> `validation/m4_3_quadrupole/`
(single quadrupoles with the analytic trapezoid-vs-integral phase check, chained linac, TL). Two tests
added to `tests/test_native.py` (7 in total). `element_map.md` rewritten: one section per element with
sub-sections (TRAVEL, xtravel, xsuite counterpart, model differences, LINAC4 effect, native xsuite
equivalent, physics file), a summary of the xtrack/xfields changes needed (N1-N8), and Part 2 for
the elements not ported; every `docs/physics` file has a "Native xsuite equivalent" section.

Results: mat-kick-mat = TRAVEL to <= 7e-6 on moments (no losses differ); exact 1e-4 to 7e-4, 16
particles lost differently (MEBT).

State: M4.1-M4.3 done. Next step: M4.4, the cavity: `xt.Cavity` + `ReferenceEnergyIncrease` (and
`RFMultipole` for the transverse terms) with lags and dp0c from the synchronous particle.

## 2026-12-22 - M4.2 drift swap; element map

Done: D25. Frame converters `ToNativeTrv` / `ToTravelTrv` (C, `to_native_trv.h`, `to_travel_trv.h`;
bit-identical to `coords` native conversion) and `xtravel.native.swap_line(line, drift=expanded|exact|
roundtrip)`. M4 tools share `tools/m4_common.py` (M4.1 report regenerates identically); runs in
`reference/runs/m4/`. `tools/m4_drift.py` -> `validation/m4_2_drift/`. `tests/test_native.py` (5 tests).
New `docs/element_map.md` (ported elements with xsuite counterparts, differences and LINAC4 effect;
elements not ported), referenced from the plan, presentation notes, physics files and CLAUDE.md.

Results: roundtrip at the 1-ULP floor; expanded drift = TRAVEL to <= 5e-6 on moments; exact drift
0.1-0.3 % and 57 particles lost differently, all from the MEBT's large divergences (3rd-order term
missing in TRAVEL's x += L x').

State: M4.1, M4.2 done. Next step: M4.3, `QuadrupoleTrv` -> `xt.Quadrupole`, with the same harness.

## 2026-12-22 - M4.1 constants -> CODATA

Done: D24. `tools/gen_constants.py` also writes CODATA 2018 / PDG 2020 values: a block in
`xtravel/constants.py` selected by `XTRAVEL_CONSTANTS=codata` (default `travel`; other values are
refused) and an `#ifdef XTRAVEL_CODATA` block in `travel_constants.h`. Every element's
`_extra_c_sources` goes through `beam_elements/_sources.trv_sources`, which adds the define in codata
mode. Default stays bit-exact (test_m1_elements 155 passed, deck, compare, import, ascii pass).
New `tests/test_constants.py` (3 tests: default values, the switch reaches the bend kernel with a
difference < 1e-8, a bad value is refused). New `tools/m4_constants.py`: variants travel, codata,
massnhi (linac input 0.939 -> MASSNHI), mass (MASSNHI -> CODATA H-), ulp (noise floor), on the chained
LINAC4 linac and the transfer line; report in `validation/m4_1_constants/`.

Results: code constants <= 6e-9 (linac) and <= 2e-8 (transfer line) on moments, 10x the 1-ULP floor;
CODATA H- mass vs MASSNHI <= 3e-6; the repository's linac beams carry 0.939 GeV (-3.1e-4), and
correcting it gives +34.5 keV at the PIMS end and 28 more MEBT losses (presentation notes).

State: M4.1 done. Next step: M4.2, `DriftTrv` -> `xt.Drift` (expanded and exact), same procedure.

## 2026-12-22 - F6 (Q22) committed by the user; long description

Done: the user committed the Bending.f90 fix as `9338fc6` in their TRAVEL (identical to the tested
build). `travel_fixes.md` (both repositories) gains "F6 in detail": the element and N, the two errors
(missing FOCUS setup; q*B instead of curvature), history, measured consequence, the fix, checks,
what is not checked, how to catch such errors. Q22, CLAUDE.md and notes now cite `9338fc6`.

State: `~/cern/travel/docs/travel_fixes.md` is still untracked there, for the user to commit.

## 2026-12-22 - List of fixes in the user's TRAVEL source

Done: `docs/travel_fixes.md` (also written to `~/cern/travel/docs/travel_fixes.md`, uncommitted there,
for the user to commit): every source change since d501fb6 with commit, problem, fix, effect and
check. Bug fixes F1-F6 (F1 MERGE of absent OPTIONAL args = Q4; F2 `PRESENT(...) .AND. arg`, hit by the
final BEAMT.DAT write; F3 POINTER dummy; F4 DIFABS* interface size; F5 ONETRACK constant kind;
F6 = Q22, uncommitted); portability and debug changes P1-P4 (no effect on results, M0).

## 2026-12-22 - Q22 fixed in the user's TRAVEL working tree

Done: at the user's request, `~/cern/travel/src/Bending.f90` (working tree, not committed): the matrix
branch of BEND now sets RH, KHL, KH2 (restored `CALL FOCUS`, `KH` declared) and uses the curvature
`H / (P0*GEVC)` instead of q*B, which was a second, hidden error. Built out of tree from
`git stash create` (`reference/build/3179e00-q22`). `tools/q22_bend_matrix_check.py`: N = 0.5 within
1e-9 of the textbook matrix (d452ecc: x_out = 0); N -> 0 agrees with the exact branch.

State: the TRAVEL change is uncommitted in the user's tree; xtravel still reproduces d452ecc and
refuses N /= 0.

Next: M4.

## 2026-12-22 - M3: LINAC4 transfer line bit-identical (cards 4, 7, 17, 32, 70); Q21-Q23

Done:
- Committed the MEBT work (632d0a2) after the full M3 tool (all four sections PASS) and all test files.
- Cards 4 (bend: `BendTrv`, exact-geometry branch; `BendFringeTrv`; `RmsRowTrv` for the two
  RMSOUTPUT calls inside the card), 7 (`ShiftTrv`), 17 (SEC, resolved at translation), 32 and 70
  (output only), NS = 0. Deck conversions for 4, 17, 70. Lattice: a shared `sections()` builder for
  drift, quadrupole and bend (SC and RFPHASE between the half steps). D23,
  `docs/physics/card04_bend.md`.
- M1 1i: 32 cases at 0 ULP (`validation/m1_1i_bend_shift`).
- `tools/m3_transfer_line.py`: all 9 transfer-line decks of the repository, every card 0 ULP, all
  printed rows identical, each xt.Line bit-identical (`validation/m3_transfer_line/report.md`);
  cross-check with the 2012 Windows outputs within 1e-14..5e-7, same survivors (the nominal deck has one card more since; the 2012 runs lack the in-bend rows).
- Findings: Q21 (BENDFRINGE without card 17 discards its kick: found as a 0-ULP failure of the
  first-order case), Q22 (matrix branch of BEND with uninitialised RH/KHL; refused), Q23 (the two
  in-bend RMSOut rows use stale centroids and alive list; added after 2012). Harness: kind-4 recorder
  rows, `stats.moments(centroids=...)`.
- `test_m3` (opt-in) gains the nominal L4T and L4T-L4Z decks.

State: M3 LINAC4 complete (MEBT, DTL, CCDTL, PIMS, transfer line), all tests pass.

Next: M4 (native xsuite elements against the `*Trv` ones). LINAC3 ITM waits for the expert's reply
on the IH tanks (expected January 2027). TRAVEL fixes: presentation first; a fork and merge requests
only if the TRAVEL code owners want them.

## 2026-12-22 - M3: LINAC4 MEBT bit-identical; Windows/Linux difference explained

**Done.** Card 20 (beam rotation) as native `xt.Rotation` (D22); `lattice.PHYSICAL` (ISPHYSICAL)
split from `lattice.ADDS_ELEMENT` (ADDPHYSICAL); M1 1h, 14 rotation cases at 0 ULP. `read_dat` reads
the packed 2010 layout of `chop_in.DAT`; d452ecc cannot (Q19), so the MEBT runs on `MEBT_IN.DAT`
(bit-identical data). Q13 extended to card 20. Harnesses take AvgOut/RMSOut names from the deck.
MEBT (`chopperoff.txt`): 121 cards 0 ULP, 1,825 + 1,825 printed rows identical, xt.Line
bit-identical, 89,202 of 92,841 alive. `tools/m3_linac4.py` and `tests/test_m3.py` include it.

**Finding.** Our MEBT output differs from the stored Windows output (1e-4; core sections 6e-13).
Located by comparing printed rows: agreement 1e-12 up to the first SC step after the first buncher
(card 20, -90 deg), then a jump. Not the 5 % mesh threshold (closest approach 2e-4) and not a
different threshold (the many earlier rebuilds agree). The Windows log shows a mesh rebuild at the
first SC step of card 21; forcing exactly that rebuild in xtravel reproduces all 1,825 Windows rows
to 1e-10. Cause: CHECKMESH's exact `P0 /= LASTP0` test after the cavity's P0 -> W -> P0 round trip;
the Windows builds are 32-bit MinGW gfortran (x87); an 80-bit emulation moves P0 by ~20 ULP at the
bunchers (pattern not exact). The user cloned TRAVEL master (`~/cern/travel-master`, read only): its
52 .f90 files equal d501fb6; the user's commits d501fb6..d452ecc were made to remove Linux/Windows
differences. A fork for merge requests is possible later (user's offer); nothing pushed.

**Next:** transfer line (cards 4, 7, 17, 32, 70), then LINAC3 ITM.

## 2026-12-21 - M3: LINAC4 core bit-identical

**Done.** Card 16 (`RFCouplerTrv`, RFPHI += DATA if RFPH /= 0) and cards 36-39 (file writers, no
beam effect) ported; M1 decks `coupler` and `output_cards` pass at 0 ULP. `xtravel.validate.
run_lattice_case`: streaming per-card comparison for long decks (TRAVEL `XTRAVEL_DUMP=ELEM`),
moments at every AvgOut/RMSOut row against TRAVEL's printed values, deck as one xt.Line. Checked
first on the M2 case i62_ns4 (same verdict as `run_m2_case`; one harness bug found there: the
switch-on row of card 33 was also recorded for RMSOut). `tools/m3_linac4.py` (D21) chains DTL ->
CCDTL -> PIMS through TRAVEL's card-37 output: all PASS, 0 ULP at all 1,048 cards, 7,042 printed
rows identical, xt.Line bit-identical; 89,202 of 89,204 alive at 160 MeV. Cross-check with the
stored Windows outputs: moments within 6e-13, particles within 2e-5 relative, same survivors.
Performance: xt.Line DTL 19 s serial, 16 s OpenMP (4 threads), TRAVEL 45 s; profile: trv_scheff
8 s, track_line 5 s, numpy sums 2 s. Opt-in test `tests/test_m3.py` (`XTRAVEL_M3=1`).

**State.** LINAC4 core done. TRAVEL scratch goes to `reference/runs/` (home disk), not /tmp.

**Next:** M3 extensions (MEBT: card 20; transfer line: cards 4, 7, 17, 32, 70), then LINAC3 ITM
(parked question on IH tanks / ITL beam to be asked there).

## 2026-12-21 - LINAC4 repository reachable; LINAC4 deck scan

The LINAC4 repository is on CERNBox, synced on this machine to the external disk
`/mnt/boxext/Public/L4/` (`~/box`). It appeared first as `Model_Repository_al_oct2012` only; after the
user let CERNBox sync, `Repository_al_oct2012` is there too. `tools/repo_manifest.py compare`: both
folders identical (565 files, same size and SHA-256 each, same 43 folders); one copy can be deleted
(user, via the web interface). **Correction:** an earlier entry said the repository was not on the
external disk either; it was not synced yet.

Scan of the 61 LINAC4 decks (same rules as the LINAC3 scan, refined: a later card 21 before the gap
resets RFPHI; a card 21 with no gap after it does not count): no deck hits Q11, Q9/Q13 or Q15. Recorded
in `travel_quirks.md` and `presentation_notes.md`.

The user deleted `Repository_al_oct2012` and kept `Model_Repository_al_oct2012`. References updated;
new `xtravel.repos.linac4_repository()` (tries `/box/Public/L4` and `/mnt/boxext/Public/L4`, override
`XTRAVEL_LINAC4_REPO`), used by `tools/m0_deck_parser.py` and `tools/m0_coordinates.py` instead of a
hard-coded `/box` path.

**Next:** M3 (LINAC4 core), decks now reachable.

## 2026-12-21 - M2: simple MeV proton lattice, bit-identical, also as one xt.Line

**Done.** `tests/m2_cases.py` (lattice from DTL cards 10-22, field signs flipped for protons, card 21
before the first gap, 8 cases: no SC, 0/30/62.44 mA x NS 1/4); `xtravel.beams.proton_beam`;
`xtravel.lattice.line_from_deck` (deck -> `xt.Line`, global aperture off); `xtravel.stats` (TRAVEL's
AVGOUTPUT/RMSOUTPUT/ELLIPSE, readers for AvgOut/RMSOut); `xtravel.validate.run_m2_case`;
`tools/m2_lattice.py` -> `docs/validation/m2_lattice/` (table, plots); `tests/test_m2.py` (10 tests).
D20, plan, presentation notes.

**Results.** All 8 cases: every snapshot 0 ULP (up to 101 snapshots), `xt.Line` end beam identical,
moments identical and equal to TRAVEL's printed files (54 rows x 19 values at NS = 4). Mutation: numpy
pairwise sums in the moments -> printed values differ (up to 4.7e-10 relative). No losses at the 10 mm
aperture. `line.track` 0.6 s vs TRAVEL 2.4 s (with dumps) at 62.44 mA, NS = 4.

**Found on the way.** Cards 33/34 print one row of the current beam when they switch the output on
(row pairing in `run_m2_case`).

**State.** M2 done. **Next:** M3, LINAC4 core (DTL -> CCDTL -> PIMS); needs card 16 beyond M1. The
LINAC4 decks are in `/box/Public/L4/Repository_al_oct2012`, not mounted on this machine: check
access first (`DTL.txt` from `~/cern/travel/tests/dtl` is available).

## 2026-12-21 - ASCII-only docs and sources

At the user's request: the only non-ASCII character in the repository was the superscript two
(19 times, in 4 Markdown files), replaced by `^2`. Sources and comments were already ASCII. New
rule in `CLAUDE.md`, enforced by `tests/test_ascii.py` (tracked text files). The untracked TRAVEL
source copies in `reference/build/*/src/Drift.f90` contain non-ASCII and are left as they are.

## 2026-12-21 - TRAVEL manual checked against the code and the quirks

Read `~/cern/travel/doc/Travel Manual.pdf` (formulas from the PDF; the txt extraction drops them).
New section "Comparison with the TRAVEL manual" in `travel_quirks.md`: 7 quirks contradict the manual
(Q2, Q3, Q9, Q11, Q13, Q15 threshold, new Q18: RFPHASE uses the reference beta where the manual and
the code comment say beam average); 8 manual errors or gaps (M1-M8: card 21 formula, dp in %, lost
flag, quad polarity for H-, card 24 word 9 units, typos). No code change.

## 2026-12-21 - M1 tests 1f/1g: space charge (SCHEFF) in drifts and quadrupoles, 0 ULP

**Done.** `xtravel/beam_elements/scheff_trv.py` (card 24 `SpaceChargeSetupTrv`, `SpaceChargeTrv` =
SPACECHARGES: averages, CHECKMESH, SCHEFF; `ScState`) and `elements_src/scheff_trv.h` (SCHEFFINIT,
GAUS, FLDS, EINT, SCHEFF in C, xobjects kernels on `ParticlesData` with INDX). `TrvState` carries XC,
YC, DPHIC, X2C, Y2C, the SC state and a snapshot recorder; `AvgOutTrv` also sets XC, YC, DPHIC.
`xtravel.lattice`: card 24 (negative current refused, X1); drifts/quads after card 24 become
(half, SC, RFPHASE, half) x NS; `track_cards` records the SC snapshots (kind 2/3, ISC as in the dump).
Tests: 13 decks (`SPACECHARGE_DRIFT`, `SPACECHARGE_QUAD` in `tests/m1_cases.py`) x 2 beams, all 0 ULP;
`test_sc_nan_refused`; reports `docs/validation/m1_1f_*`, `m1_1g_*`. `docs/physics/card24_spacecharge.md`,
D19, quirks Q15-Q17 with suggested fixes, presentation notes. Full suite: 137 passed.

**Found on the way.** RFPHASE must run after each section's SC kick: with one RFPhaseTrv per element
the particles were 0 ULP but RFPHI was wrong at the SC snapshots (caught by the scalar check). The card's
mesh never matters (Q15): fixed and dynamic decks are bit-identical. TRAVEL crashes on the boundary
beam's NaN particle (Q16). Mutations: XC with np.sum 6.5e6 ULP, c^2 swapped 3e4 ULP.

**Housekeeping.** /tmp filled up (TRAVEL outputs of the probes and pytest temp dirs, ~5 GB): deleted
my own run directories; the M1 test now deletes each case's TRAVEL output after the comparison.

**State.** M1 (tests 1a-1g) done. **Next:** M2, the simple MeV proton lattice (`D Q D C ...` from the
first DTL cells; SC off, then 0/30/62.44 mA, NS = 1 and 4). Open: LINAC4 deck scan for Q11/Q13/Q15
when the repository is reachable.

## 2026-12-21 - Suggested TRAVEL fixes for Q1-Q10; scan correction

Suggested fixes for Q1-Q10 added to `travel_quirks.md` (proposal, alternative, effect on results).
Q1 sized on the DTL input beam: v_z with TAN vs slope differs by <= 1.3e-6 relative; the cavity's
p_x = p x' vs the slope convention by <= 1.0e-3 relative (x' up to 44 mrad).

**Correction:** the deck scan of the previous entry did not cover LINAC4: `/box/Public/L4/...` is not
mounted on this machine (not on the external disk either), and the scan skipped it silently. The
statement "no production deck hits Q11/Q13" is corrected to LINAC3 only; LINAC4 scan still to do
when the repository is reachable (17 LINAC4 decks have card 21).

## 2026-12-21 - Suggested TRAVEL fixes for Q11-Q14

At the user's request, `travel_quirks.md` has a section "Suggested improvements" with a proposed fix,
an alternative and the effect on existing results for Q11-Q14 (Q12 includes Q10). Deck scan (LINAC3
repository, `~/cern/travel/tests`; 18 decks with cards 13/21/22; LINAC4 not reachable, see next entry):
no LINAC3 deck hits Q11 or Q13; four test decks in `~/cern/travel/tests/test_dtl/` hit Q11 (drift between card 21 and
the first gap). Summary added to `presentation_notes.md`. No code change.

**Next:** unchanged, M1 tests 1f/1g (space charge).

## 2026-12-21 - M1 tests 1d/1e: CavityTrv and RF phase tracking, 0 ULP

**Elements.** `xtravel/beam_elements/cavity_trv.py`: `TrvState` (RFPH, RFPHI, WC), `CavityTrv`
(collective: synchronous particle and RF phase in Python, IEEE-safe; per-particle kernel
`CavityTrvKick`, `elements_src/cavity_trv.h`; raw `_p0c` write), `RFPhaseTrv` (RFPHASE per section),
`AvgOutTrv` (WC, sequential sum), `RFSwitchTrv` (card 21). Kill helper moved to
`headers/trv_particles.h` (shared with ApertureTrv). `xtravel.lattice`: cards 21, 22; WC after every
physical card and before the first; RFPHASE in drifts/quads; card 22 ends a one-shot aperture.
`docs/physics/card21_22_cavity.md`; D18; quirks Q11-Q14; Q2 reproduced.

**Found on the way.** `Particles.p0c[:] = v` is not a raw write (update_p0c skips lost particles and NaN):
the first NaN test kept the old P0. Fortran's SQRT(-x), COS(inf), x/0 give NaN/inf where Python raises:
wrappers. gfortran INT(NaN/inf/huge) = -2^31 (checked with a test program): `fortran_int`.

**Compare.** `passes(max_ulp=0)` requires P0, RFPHI, WC at 0 ULP (`max_scalar_ulp`); the reports have a column
for it. Mutation checks: pairwise WC sum -> WC 17 ULP, particles 0 ULP (caught only by the scalar check);
AMOMENT as sqrt(W^2+2mW) -> dp 12.3 % of particles, up to 853 749 ULP.

**Result** (`docs/validation/m1_1d_cavity/`, `m1_1e_rfphase/`): 1d 6 decks x 3 beams, 1e 5 decks x 2 beams,
all 0 ULP with identical scalars, loss sets and dead rows: **PASS**. All M1 reports regenerated: 72 cases PASS.

**Next:** M1 tests 1f/1g, space charge (card 24) in drift and quadrupole, criterion D14.

## 2026-12-21 - M1 test 1c: ApertureTrv, identical losses

**Element.** `xtravel.ApertureTrv` (`beam_elements/aperture_trv.py`, kernel
`elements_src/aperture_trv.h`): APPLYAPERTURE + KILLPARTICLE for one call; shapes from card 15's
QAP; `nelm` stored in `at_element`. `xtravel.lattice`: aperture state of cards 13/15 (CAP, KEEPAP,
QAP), physical cards wrapped `[ApertureTrv, body, ApertureTrv]` while CAP is on, one-shot reset
after the element; NELM counted like ADDPHYSICAL; `CardEntry.elements` is now a list. Card 15 with
an aperture file refused. D17; quirks Q9 (one-shot aperture), Q10 (NaN never lost);
`docs/physics/card13_15_aperture.md`.

**Correction.** CORD(7) of a lost particle is NELM (physical-element number), not the card number
as written in D12/D13 and `coords.py`; corrected.

**Compare.** `passes(max_ulp=0)` now also requires bit-identical rows of lost particles (TRAVEL
rewrites x', y', phase, dp on a loss); NaN against NaN is 0 ULP and relative difference 0 (it made the
NaN test particle fail with "max ULP 2^64-1" although both codes agree). New test `test_nan_handling`.

**Beams.** `xtravel.beams.aperture_beam`: 35 particles on and 1 ULP either side of each boundary
(`APERTURE_CM`), plus NaN and centre. On the circle, x*x == r^2 exactly, so `>` vs `>=` is tested.

**Result** (`docs/validation/m1_1c_aperture/`): 8 decks x 3 beams, 0 ULP, identical loss sets and
CORD(7) flags, identical dead rows: **PASS**. 1a and 1b regenerated (also with the dead-row check): PASS.

**Next:** M1 tests 1d/1e, buncher cavity (card 22) with and without RF phase tracking (card 21).

## 2026-12-21 - M1 test 1b: QuadrupoleTrv, 0 ULP

**Element.** `xtravel.QuadrupoleTrv` (`beam_elements/quadrupole_trv.py`, kernel
`elements_src/quadrupole_trv.h`): fields `length`, `bstrength` [T], `raper` [m], `ns`,
`n_half_steps`, `twopifreq`; QUADR and FOCUS line by line (`docs/physics/card05_quadrupole.md`).
Card 5 with fringe flags refused (X2); MULTIABERRATIONS left out, card 25 refused (D16). Quirk Q8.

**Harness, refactored.** `xtravel.validate` (`run_case`, `write_deck`), shared case list
`tests/m1_cases.py`, one test file `tests/test_m1_elements.py` (replaces `test_m1_drift.py`; 24
tests: 10 decks x 2 beams, FLAGDEAD, 3 refusals), one report tool `tools/m1_elements.py`
(replaces `m1_1a_drift.py`; 1a reports regenerated, same results). Hand-picked beam: + a neutral
particle and one of opposite charge (23 particles).

**Result** (`docs/validation/m1_1b_quadrupole/`): 0 ULP, identical loss sets, all 7 decks x 2 beams:
focusing and defocusing, NS = 1 and 4, Taylor branch, zero field (NS = 2), a drift-quad cell.
Discrimination: `R(2) = sin(KL)/K` instead of `-R(3)/K2` changes 18.8 % of x (up to 2048 ULP).

**Next:** M1 test 1c, aperture (cards 13/15, particles placed to be lost), then 1d/1e cavity.

## 2026-12-21 - M1 test 1a: DriftTrv, 0 ULP

**Element.** `xtravel.DriftTrv` (`beam_elements/drift_trv.py`, kernel
`beam_elements/elements_src/drift_trv.h`): fields `length`, `ns`, `n_half_steps` (default 2 ns),
`twopifreq`; TRAVEL frame (D12); operation order of `Drift.f90` line by line
(`docs/physics/card03_drift.md`). `headers/trv_common.h`: TRAVEL constants
(`travel_constants.h`, now generated by `tools/gen_constants.py` next to `constants.py`) and the
FMA guard. `allow_kernel_compilation = True` (xsuite 0.122 is prebuilt-only by default). D15.

**Harness.** `xtravel.lattice`: `elements_from_deck` (cards 3, 23, 33, 34; NS state as RayRun;
anything else refused) and `track_cards` (snapshots keyed like TRACKDUMP.BIN). `xtravel.beams`:
21 hand-picked particles (on axis, large amplitudes and angles up to 1.2 rad, dp +-5 % and -0.5,
phases +-3.14 and 4, tiny, subnormal, -0, dead in file, dp = -1). `xtravel.io.flag_dead`: TRAVEL's
FLAGDEAD on input (dead in file or dp <= -1 -> CORD(7) = -1), found because the first hand-picked run
differed only in the loss flag of the particle dead in the file (TRAVEL: -1; we kept 5).

**Result** (`tools/m1_1a_drift.py`, `docs/validation/m1_1a_drift/`): 0 ULP at every snapshot, identical
loss sets, for 0.5 m NS = 1 and 4, and a chain of 4 drifts with NS = 1, 4, 4, 3 and an output card,
on the DTL beam and the hand-picked beam: **PASS**. Discrimination check: one full step instead of
two half steps changes 5.1 % of the particles by up to 16 ULP. FMA guard checked (`-march=native`
refuses, baseline compiles). Tests: `tests/test_m1_drift.py` (8). 39 tests pass.

**Next:** M1 test 1b, quadrupole (card 5), NS = 1 and 4, focusing and defocusing.

## 2026-12-21 - D14: combined tolerance for space charge

User agreed to change D10 for space charge and asked for an OR condition: relative or absolute
difference small. Implemented in `xtravel.compare` as per-particle-coordinate
`min(rel / rtol, |diff| / (atol * rms)) <= 1` ("excess"), counted as `n_out`; defaults
`RTOL = 1e-12`, `ATOL = 1e-11` (x rms); `compare_runs(..., rtol, atol)`, `passes(combined=True)`,
excess figure and table columns in the report. `tolerance_floor()` (streamed) measures the
tolerance a perturbed run needs; `tools/m0_compare.py` appends that calibration to the 1-ULP report.
First DTL cell: floor = rtol 1e-13 with atol 5.02e-12, or atol 1e-13 with rtol 3.46e-11; the 1-ULP
run PASSES the defaults with worst excess 0.50 (dp in the quadrupole SC steps). D14 recorded, plan
criteria 1f/1g updated, and the 1-ULP findings written up for the talk in `presentation_notes.md`
(user asked to keep that knowledge for the presentations). 9 compare tests (new: OR logic).

**Next:** M1 test 1a, `DriftTrv`. Later, for the talk: 1-ULP sensitivity on the full DTL (use
`XTRAVEL_DUMP_CARDS` or SC-off snapshots to keep the dump size down).

## 2026-12-21 - M0.6 comparison library and report generator

**Library** `xtravel/compare.py`, on TRAVEL-unit `cord` arrays (row i = same particle on both
sides; TRAVEL dumps directly, xsuite via `beam_from_particles`):
- exact ULP distance (`ulp_distance`: ordered-integer keys in uint64, no overflow; +0/-0 = 1 ULP;
  NaN = max), relative difference, ULP histogram (0, 1, 2, 3-4, 5-8, ... powers of 2);
- per snapshot and coordinate: max ULP, max abs, max rel, **max |difference| / rms** (`max_norm`),
  bit-identical fraction, worst particle; loss set (lost only in ref / only in test / different
  card); ULP of P0, RFPHI, WC; centroids, rms, rms emittances (x, y, z = phi/dp);
- `compare_runs` pairs snapshots by (card, kind, SC step), lists missing ones, and keeps only one
  pair in memory; `passes(max_ulp=, max_rel=, max_norm=)` (missing snapshots or loss-set
  differences always fail);
- `write_report`: `report.md`, `steps.csv` (one row per snapshot), and PNGs (max ULP and max
  |diff|/rms by snapshot per coordinate, moments by plane, ULP histogram of the last snapshot).
  matplotlib is an optional extra (`tests`, `reports`).
`tests/test_compare.py`: 8 tests with known answers (nextafter steps, sign crossing, extremes,
located perturbation, loss sets, analytic emittances, pairing and criteria, report files).

**Validation on TRAVEL** (`tools/m0_compare.py`, first DTL cell, 89 204 particles, SC on, 53 snapshots):
- `docs/validation/m0_compare_determinism/`: two identical runs agree to **0 ULP at every snapshot**
  (PASS max_ulp = 0).
- `docs/validation/m0_compare_1ulp/`: input x of every particle +1 ULP. The difference spreads to all
  six coordinates at the **first SC kick** (the mesh couples every particle). Per particle it reaches
  1.3e6 ULP and relative 2.3e-10, but the max absolute difference is 4e-18 m in x: the large
  per-particle numbers come from coordinates near zero. At the scale of the beam (|diff| / rms) it
  stays <= 5e-12 over the cell (2e-13 at the end); rms sizes stay bit-identical, emittances within
  1e-15.

**Question for the user (D10):** D10 sets "<= 1e-13 relative" for space charge. Per particle that
cannot be met even by TRAVEL against a 1-ULP change of its own input (2.3e-10). Proposal: express
the SC criterion as max |difference| / rms (TRAVEL's own 1-ULP noise floor here: 5e-12), e.g.
<= 1e-11 on one cell, plus moments within 1e-13. Not changed until confirmed.

**State:** M0 complete (M0.1-M0.6). **Next:** M1 test 1a, `DriftTrv` (card 3) in the TRAVEL frame,
NS = 1 and 4, compared with `compare_runs` against TRAVEL dumps (criterion 0 ULP). Open: Fedora
fingerprints; D10 SC metric.

## 2026-12-21 - M0.2 remainder: full-precision tracking dumps (D13)

**Patch 0003** (`reference/patches/0003-xtravel-dump-tracking.patch`, CRLF kept): module
`XTRAVELDUMP_MOD` at the top of `Spacecharges_mod.f90` (compiled after `Beam_mod`, before `RayRun`;
no Makefile change). Hooks: `RayRun` before the element loop (initial beam) and at the end of every
loop pass (after every card, next to `WRITEDEBUGFILE`; the loop has no `CYCLE`), and `SPACECHARGES`
just before and just after the kick (covers drift, quad, fringe, bend, ... in one place).
File `TRACKDUMP.BIN`: header `XTRDUMP1`, version, 9 scalars, 9 coordinates; per record kind, seq,
NCARD, NTYPE, SC step in the card, NORAYS, NGOOD, then P0 PHI0 RFPHI WC FREQ MASS CHARGE TIME TOTLEN
and `CORD(1:9,1:NORAYS)` as real*8, all rows (dead ones keep `CORD(7)` = card of loss).
Opt-in: `XTRAVEL_DUMP` containing `ELEM` and/or `SC`; `XTRAVEL_DUMP_CARDS=first:last`.
`d452ecc+dump` is now built with 0002 + 0003 (README). Reader: `xtravel.fortran.read_trackdump`
(memory-mapped).

**Checked (full DTL deck, gfortran 11.5):** plain `d452ecc`, `+dump` with dumps off, and `+dump` with
`ELEM,SC` on cards 440-469 give bit-identical `BEAMT.DAT`, `CCDTL_in.dat` and byte-identical
`AvgOut`/`RMSOut`/`DEADRAY`. The dump's alive rows after the last card equal `BEAMT.DAT` bit for bit;
the initial record equals `DTL_IN.DAT`. Size: 6.4 MB per record at 89 204 particles; cards 440-469
gave 199 records, 1.3 GB; the whole DTL with SC would be ~20 GB, so use the card filter.
**Found:** `TIME` advances only in drifts and is never read (quirk Q7).
**Tests:** `tests/data/dtl_first_cell.txt` (first DTL cell: SC 62.44 mA, NS = 4, drift, cavity, quad,
CRLF) and `tests/test_trackdump.py` (2000-particle subsample): dumps do not change results; first
and last records exact; record sequence (4 SC steps per drift and quad, P0 changes only at cavities);
card filter gives the same records. 22 tests pass.

**State:** M0.2 done. **Next:** M0.6 comparison library and report generator (per coordinate max
abs/rel difference and ULP histogram, loss set, centroids/rms/emittances, element-by-element curves;
it should read `TRACKDUMP.BIN` records directly). Still open: identity fingerprints on the Fedora
machine (gfortran 16.2) vs this one.

## 2026-12-21 - bootstrap on the CERN desktop (RHEL 9, gfortran 11.5)

**Machine incident.** The first `xsuite-prebuild regenerate` here ran without `-n`: 12 parallel
`cc1`, each >2 GB on 5 MB kernel sources, on a 15 GB machine. Global OOM at 11:44, the desktop froze.
Rebuilt with `xsuite-prebuild regenerate -n 0 --kind serial,openmp` (one kernel at a time, inside
`systemd-run --user --scope -p MemoryMax=8G`): 12 kernels, no OOM. **On this machine never
prebuild with more than `-n 2`.**

**Reference builds.** `d501fb6+outfix`, `d452ecc`, `d452ecc+dump` rebuilt with gfortran 11.5.0
(the earlier ones used 16.2.1 on Fedora 44); about 10 s each. On this machine `d501fb6+outfix` and
`d452ecc` give bit-identical DTL output
(`validation/m0_reference_identity/report_d501fb6+outfix_vs_d452ecc_pcbe17430.md`).
**Open:** whether gfortran 11.5 / glibc (RHEL 9) and gfortran 16.2 / glibc (Fedora 44) give the same
bits is unknown, because the earlier reports kept no output data. `-mtune` does not enable FMA, so
the compiler alone should not change results; libm (`exp`, `sin`, `cos`, ...) may differ by an ULP
between glibc versions. Until checked, compare TRAVEL and the `*Trv` kernels only with both built and
run on the same machine.

**Changes.**
- `TravelBeam.data_sha256()`: fingerprint of what `same_data` compares (header date/time excluded,
  fixed byte order).
- `tools/m0_reference_identity.py`: default builds `d501fb6+outfix` vs `d452ecc` (`3c720ad` is no
  longer built by the bootstrap); report adds an output-fingerprint table and is named
  `report_<A>_vs_<B>_<host>.md`, so reports from different machines sit side by side.
- `tests/test_deck.py`: skips (instead of failing at collection) when the `+dump` build is missing.
- README check step and CLAUDE.md: run pytest from outside `~/cern/xSuite`.

**State:** 18 tests pass (each test file below 220 MB peak). **Next:** run the identity tool on the
Fedora machine and compare fingerprints; M0.2 remainder (binary full-precision dumps after every
element and SC step, plus P0, RFPHI, WC); M0.6.

## 2026-12-20 - end of session (continue on the office desktop)

**Done today:** M0.1 skeleton, M0.2 reference builds and identity (`d501fb6`, `3c720ad` and `d452ecc` give
bit-identical DTL results), M0.4 deck reader (0 mismatches against TRAVEL's READDECK on 299 files),
M0.5 coordinate conversion (D12 TRAVEL frame). 18 tests pass.
**State:** reference executable is `d452ecc` (`d452ecc+dump` for deck dumps); rebuild the
builds on a new machine (README, "Bootstrap"). xsuite install notes: `docs/INSTALL_xsuite.md`.
**Next:**
1. M0.2 remainder: an instrumented build that dumps every particle at full precision after each
   element and SC step, plus P0, RFPHI and WC. TRAVEL HEAD `--debug` already writes per-element
   files at 14 digits; we need binary dumps.
2. M0.6: comparison library and report generator.
3. M1: `DriftTrv` (card 3) in the TRAVEL frame, bit-compared against the dumps.

## 2026-12-20 - M0.5 coordinate conversion (D12)

`xtravel/coords.py`: `particles_from_beam(beam, frame)` and `beam_from_particles(p, template, frame)`.
- Phase convention, checked in `Drift.f90`: phi grows when a particle is late,
  `CORD(5) += 2*pi*f*(dt - dt0)`, so `zeta = -beta0*c*phi/(2*pi*f)`. With FREQ = 0, phi is a time and `2*pi*f` -> 1
  (as `RayRun` sets it). `.DAT` files store FREQ in Hz.
- Measured round trips (`tools/m0_coordinates.py`, `validation/m0_coordinates/report.md`):
  the TRAVEL frame is exact on the DTL, CCDTL and LINAC3 RFQ beams. The native frame is not:
  x' is off by 1 ULP for 0.04-0.4 % of particles and phi by up to 2 ULP for 17-28 %. The GeV<->eV
  round trip of P0 is inexact for 6 % of random values. Hence **D12**: the `*Trv` elements work
  in a TRAVEL frame that stores TRAVEL's numbers unconverted in the `xt.Particles` slots.
- xsuite moves lost particles to the end of the arrays. `beam_from_particles` restores TRAVEL's
  order by `particle_id`.
- Consequence for the M1 kernels: never call `LocalParticle_update_p0c`, which would rescale
  px and zeta. The cavity sets p0c, beta0 and gamma0 itself, using TRAVEL's formulas.

## 2026-12-20 - TRAVEL repo updated (27 commits, HEAD `d452ecc`)

The pulled TRAVEL commits change `Cavity.f90`, `Drift.f90`, `RayRun.f90`, `Spacecharges_mod.f90`,
`Output_mod.f90`, `TravMain.f90` and `Interface.f90`, plus new Makefiles and Python files.
Reading the diff, the Fortran changes are debug output only. The cavity RFPHI formula is split
into named temporaries (`DBG_PHASE_DENOM`, `DBG_PHASE_CORR`) without changing the arithmetic.
**Checked:** on the full DTL deck, `3c720ad` and `d452ecc` give bit-identical output beams and
identical `AvgOut`/`RMSOut`/`DEADRAY`
(`validation/m0_reference_identity/report_3c720ad_vs_d452ecc.md`). Patch 0002 applies unchanged.
The deck reader validation was regenerated against `d452ecc+dump`: still 0 mismatches.
**Reference executable from now on: `d452ecc`** (`d452ecc+dump` for deck dumps).

## 2026-12-20 - hand-over (work continues on the CERN desktop)

Bootstrap for a new machine: README "Bootstrap on a new machine"; working rules for Claude Code:
`CLAUDE.md`. Claude's conversation and auto-memory stay on the machine where they were made, so
this journal and `CLAUDE.md` are the state that moves between machines.
**State:** M0.1, M0.2 and M0.4 done (15 tests pass). **Next:** M0.5 coordinate conversion
TRAVEL <-> `xt.Particles` with the round-trip precision test, then M0.6 comparison library and
M0.2 remainder (full-precision per-element dumps).

## 2026-12-20 - M0.4 deck reader

**Deck reader.** `xtravel/deck.py` ports `RMCOMMENTS`, `CHKCARD` and `ESETUP` rule for rule.
It covers comments (`C`/`REM` lines, `( ... )`), `"labels"`, `'file names'` turned into 3-digit file
numbers, cards spanning several lines, text after `;` ignored, `SENTINEL`, and Fortran `NINT`. Unit
conversions are implemented for cards 3, 5, 7, 13, 15, 16, 20-24, 32-34 and 36-39; any other card
type raises `NotImplementedError`. Constants come from `xtravel/constants.py`, which
`tools/gen_constants.py` generates verbatim from `Params.f90` (e.g. the truncated `DEGREE`).

**Validated against TRAVEL itself.** Patch `0002-xtravel-dump-deck-data.patch` (build
`3c720ad+dump`) writes TRAVEL's `DATA` array to `DECKDATA.BIN` after `READDECK`. With
`XTRAVEL_DUMP=DECKONLY` it stops there (0.06 s). `tools/m0_deck_parser.py` compared all 299
`*.txt`/`*.in` files in the TRAVEL tests, the LINAC4 repository and the LINAC3 model:
- **31 decks bit-identical**, including Linac4 DTL/DTL2015, CCDTL, PIMS, chopper-off, the e2e
  references and LINAC3 `mebt29.in`;
- **47 partial**: the ported cards are bit-identical; the transfer lines need cards 4, 17, 70, 90/91,
  and the MEBT measurement decks need 82;
- **17 refused by both** for the same reason;
- **204 refused by TRAVEL only**: not decks (field maps, tables, readmes);
- **0 mismatches.**

Report: `validation/m0_deck_parser/report.md`. The tests in `tests/test_deck.py` check the
tokenizer, error cases, every conversion, and bit equality with TRAVEL on a synthetic deck and the DTL.

## 2026-12-20 - M0 started

**Repository.** Pushed to `git@github.com:piotrskowronski/xtravel.git` (`main`). GitHub's initial commit
(README, Python `.gitignore`, GPL-3.0 LICENSE) was merged in; the licence is Apache-2.0 (D11).
`.gitattributes` keeps `*.patch` byte-exact, because TRAVEL sources use CRLF and `core.autocrlf=input`.

**Package skeleton (M0.1).** Created `xtravel` with `pyproject.toml`, an xobjects entry point
(`include = "xtravel"`, as xcoll does) and `tests/`. It is installed in editable mode into
`~/.local` (`pip install --user --no-build-isolation --no-deps -e .`). License: Apache-2.0, the
same as the rest of xsuite, which the planned inclusion in the meta-package requires.

**Fortran reference build (M0.2).** Added `reference/build_travel.sh <commit>`. It exports `src/`
at that commit from `~/cern/travel` with `git archive` (never building in the working tree), and
deletes the `.o`, `.mod` and `travel` files that are committed in that repo. It builds with the
repo's Makefile and writes `build_info.txt` (commit, compiler, flags, sha256). Optional patches
are applied with `PATCHES=... SUFFIX=...`.

- `d501fb6` (code received from JBL) and `3c720ad` (HEAD) both compile with gfortran 16.2.1.
- `d501fb6` crashes with SIGSEGV when it writes a beam file (`DATWRITE`, reached from card 37 at
  `RayRun.f90:2211`). Cause: `MERGE(IN_P0, P0, PRESENT(IN_P0))` references an absent optional
  argument, which is invalid Fortran; see `travel_quirks.md` Q4. The fix, from HEAD, is kept as
  `reference/patches/0001-Output_mod-replace-MERGE-of-OPTIONAL-args.patch`.
- **Result:** `d501fb6+outfix` and HEAD give **bit-identical particle data** in both output beams
  of the full Linac4 DTL deck (89 203 particles, space charge on), and identical
  `AvgOut`/`RMSOut`/`DEADRAY`. Only timestamps differ. The debug instrumentation added to `src/`
  does not change the physics. Report: `validation/m0_reference_identity/report.md`, regenerated
  by `tools/m0_reference_identity.py`. Run time: about 60 s per run.
- **Reference executable from now on:** the HEAD build `3c720ad`. It has the crash fix and the
  `--debug` per-element dumps.

**Run wrapper.** `xtravel.fortran.run_travel()` runs each case in its own directory, because
TRAVEL cannot take paths in file names. It runs `travel BEAM_IN.DAT DECK.TXT BEAMT.DAT` and
collects every file TRAVEL created.

**Beam I/O (part of M0.4).** `xtravel.io.read_dat`/`write_dat` implement the `DATWRITE` stream
layout. Writing back `DTL_IN.DAT` reproduces the file byte for byte. The reader also reads the
LINAC4 repository beams and LINAC3 `RFQ_out29.dat` (Pb29+, 101.28 MHz, mass 193.752 GeV).
**Open:** `Repository_al_oct2012/3.chopper/chop_in.DAT` has a different layout (72 bytes per
particle, no per-particle markers, 8 extra header bytes). Handle it when M3 reaches the MEBT.

**Next in M0:** deck parser with `RdDeck` unit conversions; coordinate conversion and the
round-trip precision study; comparison library and report generator; full-precision dump after
every element and SC step.
