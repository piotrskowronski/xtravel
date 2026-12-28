# TRAVEL quirks and suspected bugs

Decision D8: each item is reproduced in the `*Trv` port, never fixed silently, and discussed with
the TRAVEL developers. Source references are to commit `d501fb6`.
Fixes actually applied to the TRAVEL source (P. Skowronski's version): `travel_fixes.md`.

| # | Where | What | Effect | Status |
|---|---|---|---|---|
| Q1 | `Drift.f90` | Position update `x += L*x'` treats x' as a slope, but `v_z = beta*c/sqrt(1+tan(x')^2+tan(y')^2)` treats it as an angle. The cavity (`Cavity.f90`) treats it as p_x/p. | Small-angle inconsistency, O(x'^3) | reproduced in `DriftTrv` (M1 1a, 0 ULP); quantify in M4; fix suggested below |
| Q2 | `Cavity.f90` | With RF-phase tracking on, `BETAA` comes from the mean beam energy `WC`, but `GAMMAA = 1/sqrt(1-BETA0^2)` uses the *reference* beta. The phase correction then uses `GAMMAA*GAMMAA**2`. | Mixed reference and beam quantities in the E0LT' phase correction | reproduced in `CavityTrv` (M1 1e, 0 ULP); ask; fix suggested below |
| Q3 | `Quadrupole.f90:34` | `QUADRUPOLE` sets `COLTON = .FALSE.` on every entry, so the Colton model `QUADC`, which card 25 should select, can never run. | Card 25 has no effect; dead code | ask (presentation X3); not ported, card 25 refused; fix suggested below |
| Q4 | `Output_mod.f90` `DATWRITE` | `MERGE(IN_P0, P0, PRESENT(IN_P0))` references an absent OPTIONAL argument (invalid Fortran: MERGE may evaluate both arguments). | SIGSEGV with gfortran when a beam file is written | fixed in our HEAD; report to developers (Linux portability); fix below |
| Q5 | `TravMain.f90` | Deletes an old output beam with `CALL SYSTEM("DEL " // ...)`, a Windows shell command | Harmless error message on Linux | report (portability); fix suggested below |
| Q6 | `TravMain.f90:139` | The log header says "TRAVEL 4.06" while the welcome banner says 4.08 | Logs cannot identify the version that wrote them | report; fix suggested below |
| Q7 | `Drift.f90:131,216` | `TIME` (POSITION_MOD) is advanced only in drifts (`TIME += DT0`), not in quadrupoles, cavities or other elements, and nothing reads it. | None on physics; the value is not the elapsed time. Seen in the M0.2 tracking dumps (scalar `time`). | reproduce in dumps only; report; fix suggested below |
| Q8 | `Quadrupole.f90:152,168` | In QUADR, `VZ1` takes `SQRT(ABS(1+TAN(XP)**2+TAN(YP)**2))`, `VZ2` the same without ABS. The argument is >= 1 anyway. | None (same value; NaN stays NaN) | reproduced in `QuadrupoleTrv`; fix suggested below |
| Q9 | `RayRun.f90` OPTIONS block | Card 13 without the keep flag applies the aperture to the next physical element only (entry and exit), then switches it off; losses are checked only at element entry and exit. | A one-line `13 1` is easy to misread as a permanent aperture | reproduced (`xtravel.lattice`); fix suggested below |
| Q10 | `Aperture_mod.f90` APPLYAPERTURE | A particle with a NaN coordinate passes every aperture test (all comparisons with NaN are false) and is never lost. | A numerically broken particle survives silently | reproduced; report; fix suggested below |
| Q11 | `Cavity.f90:90` | RF phase tracking takes the cavity phase DPHI only if `RFPHI == 0` exactly when the cavity is reached. Any drift or quadrupole between card 21 and the first gap advances RFPHI, so DPHI of that gap is ignored and the gap runs at RFPHI - 2pi RFPH + correction (e.g. -4.45 rad instead of -35 deg). | Card 21 must sit directly before the first gap (it does in DTL.txt); a misplaced card gives a wrong phase silently | reproduced (test `drift_before_first`); report, fix suggested below |
| Q12 | `AvgOut.f90`, `Cavity.f90` | One particle with a NaN coordinate (never lost, Q10) makes WC = NaN; with RF phase tracking the next gap then gets RFPHI = NaN, P0 = NaN, and every particle becomes NaN. | One bad particle silently destroys the whole run | reproduced; report, fix suggested below |
| Q13 | `RayRun.f90` cards 22 and 20 | The cavity and the beam rotation apply no aperture, but as physical cards they end a one-shot aperture (`13 1`), which then applies to nothing. | `13 1` just before a gap or a rotation has no effect | reproduced (tests `aperture_consumed`, `rot_once_aperture`); fix suggested below |
| Q14 | `Cavity.f90:68` | `IF (NGOOD <= 0) RETURN`: with no particle alive, P0 is not updated, so the reference energy after the gap depends on whether particles survive. | Only in fully lost runs | reproduced (not tested); fix suggested below |
| Q15 | `Spacecharges_mod.f90` CHECKMESH, `RayRun.f90` card 24 | `LASTP0` starts at 0, so the CHECKMESH called by card 24 always sees a P0 change and replaces DR and DZ with values from the beam (1.5 x the 95.4 % radius / NMAXR, likewise in phase). The mesh sizes on the card (words 3, 4) never have an effect; a "fixed mesh" does not exist. Afterwards the mesh follows the beam with a 5 % hysteresis and is rebuilt after every P0 change. | Card words 3-4 are dead input; `24 62.44 0.05 0.5 ...` and `24 62.44 0 0 ...` give bit-identical results | reproduced (tests `fixed_*` = `dyn_*`); fix suggested below |
| Q16 | `Spacecharges_mod.f90:830-837` SCHEFF | The mesh filter `R1 >= RMAX .OR. ...` lets NaN through (comparisons with NaN are false). One alive particle with a NaN coordinate (never lost, Q10) makes XC NaN, so every R1 is NaN, `IR = INT(NaN)+1 = -2**31+1`, and `RSSQ(IR)` is read far out of bounds. | SIGSEGV (seen with the boundary beam) | port raises `RuntimeError` instead (test `test_sc_nan_refused`); fix suggested below |
| Q17 | `Spacecharges_mod.f90` SCHEFFINIT vs SCHEFF | The field table uses `C0 = 1D-16*CLIGHT**2/Q0`, the kick `C0 = 1D-16*CLIGHT2/Q0` with the literal `CLIGHT2 = 8.98755178736818E16`, which is not CLIGHT**2 (3.6e-16 relative). `TOTCHARGE` is an INTEGER: every `TOTCHARGE + CHARGESTATE` is truncated. | Last-bit level (c^2); TOTCHARGE wrong only for non-integer charge states | reproduced; fix suggested below |
| Q18 | `RFPhase.f90` | RFPHASE advances RFPHI with BETA0 computed from the *reference* momentum P0, although its own comment says "AVERAGE BETA" and the manual (section 21) says "beam average particle velocity". | Phase slip between gaps uses the reference, not the beam-average velocity (they differ when the beam centroid energy differs from P0) | reproduced (M1 1e, 0 ULP); ask which is intended |
| Q19 | `Output_mod.f90` DATREAD | The reader expects a 4-byte marker before and a 2-byte marker after every particle and has no format detection; the coordinate `READ` has no `IOSTAT`. A .DAT file in the older packed layout (one marker, 72 bytes per particle; LINAC4 `3.chopper/chop_in.DAT`, 2010) makes it read past the end and stop with a runtime error. TRAVEL 4.06 (Windows, 2023) read the same file. | The MEBT deck's input beam cannot be read by the current source; `MEBT_IN.DAT` (the 2023 run's card-37 rewrite) holds the same data bit for bit and is used instead | `xtravel.io.read_dat` reads both layouts; fix suggested below |
| Q20 | `Cavity.f90` + `Spacecharges_mod.f90` CHECKMESH | The cavity recomputes P0 through BG0 -> GAMMA0 -> WSYNC -> NEWSYNC -> NEWP0 even when the energy gain is zero (phase -90 deg), and CHECKMESH rebuilds the SC tables whenever `P0 /= LASTP0` (exact). Whether the round trip returns P0 exactly depends on the floating-point unit (x87 80-bit in the 32-bit MinGW Windows builds, SSE2 double on Linux). | A few-ULP platform difference becomes a discrete mesh rebuild: LINAC4 MEBT Windows vs Linux 1e-4 in the beam (one rebuild after the first buncher, `validation/m3_linac4/report.md`) | reproduced as in d452ecc (no rebuild); fix suggested below |
| Q21 | `BendFringe.f90` | Without second order (card 17 off) BENDFRINGE computes the first-order fringe kick into the local `RAY2(1:4)` and never stores it in `CORD`; only the second-order branch writes `CORD(1:4)`. (`SECB`, `SINB2`, `TCOR`, used by the first-order `PSI`, are also never set in that branch.) | A bend's edge focusing exists only with `17 1`: without it, entrance and exit faces act as normal faces whatever the deck gives. All LINAC4 transfer-line decks wrap every bend in `17 1` / `17 0`, so they are unaffected | reproduced in `BendFringeTrv` (no-op without SEC; M1 1i `mbh_first_order`, `sec_then_first`, 0 ULP); fix suggested below |
| Q22 | `Bending.f90` BEND | The matrix branch (field index N /= 0, i.e. a bend with a built-in gradient, B_y(x) = B0 (1 - N h x + ...); or BDB /= 0) uses `RH(1:4)` and `KHL`, which `CALL FOCUS(KH2, DLEN, KH, KHL, RH)` should set; that call is commented out but the code using them is not, so they are read without ever being set. Fortran leaves such a variable undefined: the value is whatever the build leaves in that memory (0 with the reference build's `-finit-local-zero`; stack leftovers from earlier calls without it; other compilers and flags differ). | Bends with a gradient or second derivative give build-dependent results, and wrong ones even in the best case: with zeros the horizontal first-order matrix vanishes and `KHL = 0` always selects the Taylor branch. Worse, `H` there is `q*B` [C T] (what the exact branch needs), not the curvature 1/rho [1/m] the matrix formulas need, so `KV2`, `KH2` ~ 1e-38 and `DH` ~ 1e-19: measured (`tools/q22_bend_matrix_check.py`, N = 0.5) x and x' after the bend = 0 for every particle, y as through a drift | not ported: xtravel refuses such a card 4; no repository deck uses one; fixed in the user's TRAVEL, commit `9338fc6` (2026-12-22; `travel_fixes.md` F6) |
| Q23 | `RayRun.f90` card 4 + `RMSOut.f90` | Card 4 calls RMSOUTPUT twice (after the entrance fringe and after the body, marked `!ELEONORA`) without AVGOUTPUT and ADJOURNINDX before it. RMSOUTPUT prints `SQRT(X2C - XC*XC)` with the centroids XC, XPC, ... of the last AVGOUTPUT and sums over `INDX(1:NGOOD)` of the last ADJOURNINDX. | The two rows inside every bend subtract stale centroids (from before the fringe, or from the last SC step in the body): rms sizes 1e-5 relative off in the L4T bends; particles lost in the bend would still be counted. The rows are in the received code (d501fb6) but not in the 2012 Windows outputs of the repository, so they were added after 2012 | reproduced in the harness (`RmsRowTrv`, `stats.moments(centroids=...)`); all 417 RMSOut rows of L4T identical; fix suggested below |
| Q24 | `Cavity.f90:158` | The Bessel argument of the gap uses `CAY2 = (HARM 2 pi / (BETA0 WAVEL))^2`, i.e. K = 2 pi / (beta lambda); the thin-gap (Panofsky) field has K = 2 pi / (beta gamma lambda). | The radial dependence I0(K r) of the energy gain is overestimated: (K r/2)^2 too large by (pi r / lambda)^2, independent of the energy: 1.2e-4 of the gain at r = 3 mm at 352.2 MHz. The I1 focusing term changes by the same small relative amount. | reproduced in `CavityTrv`; the native `RFGap` will use gamma (D28) and the difference is measured |
| Q25 | `SelTwiss.f90` SELTWISS (card 28) | The phase average is summed as `XAV(5)=XAV(5)+CORD(I,NR)` inside the particle loop, but `I` is the index of the preceding `DO I = 5,6` loop, which has ended with I = 7: the sum is over CORD(7), the dead flag, which is 0 for every alive particle. The energy average XAV(6) is correct. | The N-dimensional selection (card 28 with a longitudinal plane) cuts in phase around 0 instead of around the beam's mean phase: a beam with a phase offset loses the wrong particles. Transverse-only selections are unaffected (no centring) | to be reproduced in the card 28 port (M6); fix suggested below |
| Q26 | `RayRun.f90` card 29 | Card 29 with 0 sets `HE1 = 0`, commented 'PHASE WON'T BE UPDATED'. But drifts (`Drift.f90`) and the quadrupole body (QUAD) advance the phase with TWOPIFREQ; only the bend body, QUADC, QUADFRINGE and the octupole use HE1. | With card 29 0 the phase still advances in drifts and quadrupoles but not in bends: an inconsistent phase, unlike what the comment says | reproduced (bends built with HE1 = 0; M1 6e); fix suggested below |
| Q27 | `RdDeck.f90` ESETUP card 82, `Filter.f90` | The comments give the bounds in cm, rad, MeV, MeV/c2, but ESETUP stores the words unconverted, so FILTER compares them with CORD in m and ENERGY, MASSP in GeV. The plane check `(PLANE.GE.1).OR.(PLANE.LE.8)` is always true: plane 0 reads CORD(0,NR) (out of bounds), planes > 8 compare an undefined X. | A deck written after the comments cuts at bounds 100x (x, y) or 1000x (energy) too wide | reproduced (internal units); planes outside 1-8 refused; fix suggested below |
| Q28 | `BaseMods.f90` SELECT_MOD CLEAR | CLEAR (called by CLEARALL) resets `SMATRIX(1:6)`, but SMATRIX has 21 elements (card 88). | In the DLL (Path Manager runs several decks in one process) a card 28 type 2 can use SMATRIX(7:21) left by an earlier deck; the stand-alone executable starts from zeros | stand-alone behaviour reproduced (zeros at start); fix: `SMATRIX = 0.` |
| Q29 | `RdDeck.f90` RDNEW/ESETUP | DATUM is allocated with MAXVAL(TOTARG), the most words of any card in the deck, and cleared to that length for each card. ESETUP reads some words without checking NWORD: card 28 types 1, 3 read WORK(4:12), and cards 22 and 82 read WORK(5) when NWORD >= 4 (sic, for NWORD >= 5). When no card of the deck is that long, the read is past the allocation: heap garbage. | Measured: a deck with only `28 1 -4 ...` (6 words) and a drift gets denormal garbage as y and phase Twiss parameters, a NaN sigma matrix, and TRAVEL loops forever in DTRM (`DO WHILE (I.NE.INX(I))` with an INX broken by NaN pivots). Real decks are safe: none of the 208 known decks hits it (they contain longer cards) | refused by xtravel (`Card.w`); fix suggested below |
| Q30 | `Solenoid.f90` SOLO | The small-angle branch tests `IF (KHL < 0.01)` with its sign. For KHL < 0 (negative charge, e.g. H-, or a negative field) the two-term series `SOK = DLEN*(1 - KHL**2/6)` replaces `SIN(KHL)/KH` at any abs(KHL). | SOK too small by 5e-4 at abs(KHL) = 0.5, 1 % at 1.0, 6 % at 1.5 (KHL per half step); only the x' -> x term of the matrix; zero effect for KHL > 0 | reproduced in `SolenoidTrv` (M6 6h, 0 ULP); fix suggested below |
| Q32 | `RdDeck.f90` CHKCARD | A card label must be quoted: `READ(7,*) (DATUM(CPT), CPT=1,NWORD)` is list-directed, so an unquoted label (`3 0.0612 drift-to-gap1;`) is read as a number and fails. The 2013 Windows TRAVEL 4.06 accepted such decks (LINAC3 IH `27tunedIH.in`, 223 unquoted labels). | d452ecc stops with a Fortran runtime error while reading the deck (no tracking) | reproduced: decks refused by TRAVEL are run from a copy with the labels quoted (`tools/m6_linac3_ih.py`); our deck reader accepts both |
| Q33 | `RdDeck.f90` ESETUP card 12, RayRun card 12 | Card 12 (reference particle) is documented with optional words 8-10 (energy, charge state, rest mass), but RayRun always sets `CHARGE = DATA(I+8)` and `MASS = DATA(I+9)`, which ESETUP leaves at 0 when the card has fewer than 9 (charge) or 10 (mass) words or a mass <= 0. The global MASS and CHARGE then become 0: every later P0-to-beta conversion (drift and quadrupole phase, RFPHASE, cavity) uses beta0 = 1 and a cavity divides by MASS = 0. | silent wrong phases after a short card 12; NaN at the next gap | reproduced (M1 6i `ref_short`, 0 ULP); ALLCARDS uses all 10 words |
| Q34 | `AvgOut.f90` AVGOUTPUT, card 98 | With card 98 on (PS), the output routine AVGOUTPUT folds the phase of every alive particle into [PHI0 - PI, PHI0 + PI] in place, so the beam depends on where AVGOUTPUT is called (OPTIONS block of every physical card, cards 12, 33, 84). Card 98 is therefore physics, not an output option; with space charge it changes the bunch that SCHEFF sees. | none if no particle is more than PI from PHI0 | reproduced in `AvgOutTrv` (M1 6i `fold`, `fold_rf`; ALLCARDS) |
| Q35 | RayRun card 9 | When `9 0` jumps back to the start of a repeat block, RayRun sets `NCARD = CS(IP)` before the OPTIONS block of the `9 0` card (card 9 is ISPHYSICAL), so its AvgOut/RMSOut row and its dump carry the number of the opening `9 N` card; only the last pass is numbered as the `9 0` card. Snapshot keys repeat within a block. | AvgOut rows of repeated blocks look like duplicated cards | reproduced (`lattice.execution_order`); the comparison pairs repeated keys by occurrence |
| Q36 | `RayRun.f90` card 14 (RAYCALC14), `RdDeck.f90` ESETUP | (a) A matrix spread over consecutive card-14 rows is assembled in `RAY2(1:6)`, a single local array of RAYRUN, not one per particle: each card computes its row for every particle in turn, and the rows of the earlier cards keep the values of the last particle; the last card writes `CORD(1:6) = RAY2` into every particle, so all particles get the last particle's values in every row but the final one. Only an isolated card 14 (one row) is correct. (b) The deck unit of the phase column is taken as % (`CONV(5) = 0.01`), not degrees. (c) Word 9 of the 30-word form is never read (the second-order terms are words 10-30). | a multi-row card-14 matrix destroys the beam | reproduced bit for bit (`MatrixRowTrv`, `TrvState.ray2`; M1 6j `chain`); ALLCARDS uses isolated rows |
| Q37 | `Sextupole.f90` SEXT | (a) Without card 17 (SEC) the sextupole is a drift. (b) With it, the half-step map is x' = x' - CAYSQ (U + UP + UPP/3) with CAYSQ = B / (a^2 B rho) [1/m^3]: the kick lacks the step length (and x lacks one power of it), so it scales with the number of half steps instead of the length. 0.1 m, 5 kG at 2 cm, x = 1 mm, 3 MeV H-: x' kick 0.0128 rad at NS = 1, 0.040 at NS = 2, 0.226 at NS = 4, 26.8 at NS = 8, against 5.0e-4 rad for the physical thin lens. | sextupoles 25x too strong at NS = 1 and divergent in NS; with SC, runaway particles crash TRAVEL (M1 6k `sext_sc` on the handpicked beam) | reproduced; ALLCARDS uses a 0.005 kG sextupole |
| Q38 | `Octupole.f90` OCTUP | The strength is SAY = CAYSQ0 - CAYSQ * DW, with CAYSQ0 = H3 q / (P0 GEVC) [1/m^4] and CAYSQ = H3 c 1e-9 q / P1 [1/m^4] multiplied by DW [GeV]: the chromatic term has the wrong dimension (expected about CAYSQ0 (1 - DP)). The on-momentum kick converges in NS to the thick-lens value (2.497e-5 rad against 2.494e-5 for the thin lens in the Q37 example). | off-momentum octupole kick wrong by a term of order CAYSQ DW | reproduced (M1 6k) |
| Q39 | `QuadFringe.f90` QUADFRINGE, `RayRun.f90` cards 3, 5 | (a) **The fringe map is wrong by a factor abs(AP)**: the Airy scaling is `CSN = -AP / ABS(AP)**(1/3)`, must be `**(2/3)` (z = CSN s must be dimensionless). The linear kick is AP-times too strong, AP = K / (2 PAPER) [1/m^3] (about 1000 for a real quadrupole); with 2/3 the map converges to the exact linear-ramp solution. One fringe (0.1 m, 3 kG at 2 cm, DTL beam): rms x from 0.7 mm to 10 m; worse with more steps. (b) Strength from the reference CHARGE and P0, not per particle (achromatic). (c) ENFRNG / EXFRNG are SAVEd and set only when a fringe flag is on: a later plain quadrupole still shortens its drifts (card 3: FLL - PAPER when PRETYPE = 5 and EXFRNG > 0, NEXTYPE = 5 and ENFRNG > 0), and the drift before the first fringed quadrupole is not shortened. (d) Third-order terms (card 25 THIRD): the "last section" test is IS == N2 of 2 N2 sections. (e) B = 0 with a fringe flag: 0/0, NaN beam. | quadrupole fringe fields unusable; drifts shortened after plain quadrupoles | reproduced bit for bit (`QuadFringeTrv`, M1 6l); ALLCARDS uses abs(AP) = 1, where (a) vanishes |
| Q40 | `QuadFringe.f90` MULTIABERRATIONS (build) | gfortran -O3 vectorises `COSM(NM) = COS(ANG(NM))`, `SINM(NM) = SIN(ANG(NM))` into glibc libmvec `_ZGVbN2v_cos/sin` (NM in pairs 1-2, 3-4, ...; the odd last one scalar `sincos`), which differ from scalar cos/sin by a few ULP: card-25 kicks depend on the build (also `FLDS` uses `_ZGVbN2v_log`, there without effect so far). | build-dependent last bits | `QuadrupoleTrv` calls libmvec in the same pairs (loaded RTLD_GLOBAL; scalar fallback elsewhere) |
| Q41 | `RayRun.f90` card 27, `AccColumn.f90` ACCCOLUMN / ACCL | (a) If D2 = (L + 4 a) / NS > 2 a, RayRun prints "TRAVEL PLACED A 23. CARD ... WITH n SECTIONS" but sets NSLOC = FLOOR(2a / D2) = 0: the column is skipped. (b) The reference potential mixes units: `PHISHIFT(0) = WSYNC - 0.5 CHARGE V 1E-9` [GeV] is added to `C1 PHIO` [V] and, at the last half step, to `-0.5 CHARGE V` [V]; NEWSYNC = PHI 1E-9: the reference energy collapses (the particles use eV throughout). DTL beam, 0.2 m column, a = 2 cm, NS = 20: 0 kV -> P0 0.0751 -> 2.4e-6 GeV/c, dp = 3e4, 46 % lost; 100 kV -> all lost. (c) `HALFDLEN = 0.5D0 * HALFDLEN` (uninitialised, 0 with -finit-local-zero): TOTLEN does not advance. | card 27 unusable | reproduced (D40): `AccColumnTrv`, M1 6p, ALLCARDS |
| Q42 | `RayRun.f90` card 85, ALPBET | The rematch is about the centres of the last AVGOUTPUT (XC, XPC, YC, YPC, DPHIC) while the old alpha, beta come from ELLIPSE about its own centre; plane 3 scales the energy about the synchronous energy WSYN, not about the mean energy: a beam whose mean energy is off WSYN is distorted, not rematched. The plane word is truncated (1.7 -> 1); plane > 3: no branch in ALPBET, beta 0, card skipped; plane < 1: CORD out of bounds. | rematch only correct for a centred, on-energy beam | reproduced (`TwissRematchTrv`, M1 6m) |
| Q43 | `SelTwiss.f90` GETEMIT (card 84) | Card 84 crashes TRAVEL (SIGSEGV in QUICKSORT called from GETEMIT, `SelTwiss.f90:436`) on the DTL, handpicked and boundary beams, for ND = 4 and 6 (cause not investigated; output only). Also: ND other than 4, 6 only warns. Card 72 and other QUICKSORT users crash on a beam with NaN coordinates. | card 84 unusable | port: its AVGOUTPUT (row, folding) only; no TRAVEL reference |
| Q44 | `EB2DMap.f90` EBMAP2D, TRACK0 | The reference particle takes its field from `PT(1:6)` as if they were (Ex, Ey, Ez, Bx, By, Bz), but SOLF holds (Z, R, EZ, ER, EPHI, BZ, BR, BPHI): Ex = z ESCALE (z in m, read as V/m), Ey = r(first line) ESCALE, Bx = ER BSCALE, By = EPHI BSCALE (Ez and Bz right). | transverse kicks on the reference of order 1e-8 of Ez: the reference energy changes in the last bits | reproduced (`FieldMap2DTrv`, M1 6o) |
| Q45 | `EB2DMap.f90` EBMAP2D flags | (a) Types 8 and 9 (cards 48, 49, 58, 59) switch on no field: the EFIELD / BFIELD cases list 0-5 and 0-3, 6-7 only, so these maps are drifts through the mesh (still killing outside it). (b) RFFIELD and RFBPHI are initialised in their declaration (implicit SAVE) and never reset: once an RF map is met, ALPHA is computed in every later map (harmless); RFBPHI can never become true (it needs RFBFIELD, which types 8, 9 never set). | cards 48/49/58/59 do nothing | reproduced |
| Q46 | `EB2DMap.f90` EBMAP2D, TRACK0 | When a half step ends on the last mesh line (JZ2 = NMAXZ, e.g. FLL = map length), the reference takes PT3, PT4 = SOLF(NMAXZ, IR / IR1, :) with IR, IR1 the SAVEd indices of the last particle tracked in the previous half step: the reference field, so P0, depends on where the last particle of the beam was. Before any particle has set IR (0), the read is out of bounds. Also, if a half step stays within one mesh interval (JZ1 = JZ2; NS2 prevents it but for rounding), REFVAL0(:, JZ1) is overwritten by the final values before the particles start: their initial momentum P0 (1 + dp) uses the new P0. | reference energy depends on the beam's last particle | reproduced (IR = 0: error) |
| Q47 | `EB2DMap.f90` EBMAP2D, RAYCALC | The particle phase advances by TWOPIFREQ (DT - DT0) with DT0 = L / V0, V0 the reference speed at the start of the mesh interval, while the reference itself moves by L / VAV (mean of start and end speeds): a particle on the reference trajectory slips in phase wherever the field changes the speed, and, at the next half step (T = TSTART + DPHI / TWOPIFREQ), sees another RF phase. 8 cm gap, 2 MV/m, 3 MeV H-: static map +0.079 deg; RF map -0.019 deg and dp = 2.1e-6 for a particle starting exactly on the reference. | phase and energy offsets of order 0.01-0.1 deg per gap | reproduced; native: none |
| Q48 | `EB3DMap.f90` EBMAP3D, `RayRun.f90` cards 50-59 | (a) TRACK0 takes PT5 = QUAF(IZ + 1, ...) with no IZ < NMAXZ guard: when a half step reaches the last mesh line, the reference reads past the z dimension, i.e. (column-major) QUAF(1, IXC + 2, IYC + 1, :), a point at the map entrance one x line off axis. A particle exactly on the last x line gets IX = NMAXX and reads the next y plane. (b) RayRun's NS2 for 3D maps uses ZSTEP = POSS(3, 3), which only an RFQ map (EBINIT3DRFQ) sets: without one ZSTEP = 0 and NS2 = NS (no reduction); after one, the RFQ's step is used for every later 3D map. (c) With card 81 on, EBMAP3D writes to unit FLDFILE (the file index) instead of LIST(FLDFILE)%UNIT: TRAVEL aborts with a runtime error at `EB3DMap.f90:421` (seen in ALLCARDS; 81 0 before the 3D map avoids it). (d) The reference stopping is a STOP of the program (2D: a silent RETURN). | reference energy at the map end taken off axis; step count independent of the mesh | reproduced: QUAF kept in Fortran order and indexed through one flat offset as TRAVEL does (M1 6o fm3_full) |
| Q49 | `RdDeck.f90` ESETUP card 11; `EB3DMapRFQ.f90` card 71 | (a) Card 11 always stops TRAVEL at deck reading ("CANNOT OPEN FILE" with a blank name): its file check uses ESETUP's local FNAME, never set for this card (blank with -finit-local-zero); RayRun's card-11 branch is commented out as well. (b) Card 71: POSS (mesh limits and steps) is set only when the file is first read; a second card 71 on the same file computes FLDLENGTH from the locals NNMAXZ, DZ, uninitialised there (0): EORU 0 gives FLDLENGTH = -0, so FLL = -0 and NS2 = 0 (the card does nothing); EORU 1 reads QUAF(0, 1, 1, 4) (the last EY of the array). (c) Card 71 has no `GAMMA2 > 1` guard (EBMAP2D/3D have one): a particle that would stop gets NaN. (d) A NaN coordinate gives IX = FLOOR(ABS(NaN) / DX) + 1: SIGSEGV. (e) Fewer than 6 words leave WORK(5:6) from the previous card. | card 11 unusable; card 71 reusable only once per file | (a) refused (DeckError); (b), (c) reproduced; (d) the port raises; (e) refused |
| Q50 | `ClearAll.f90`, `Decay.f90` RANDOM_SEED; cards 1, 10, 31, 60-69 | `CALL RANDOM_SEED` without arguments: libgfortran seeds its generator (xoshiro256**) from the operating system, so every run with a random card differs (two runs of a card-1 deck on the handpicked beam: different BEAMT.DAT). Decay.f90 reseeds again when decay is set up. No deck option fixes the seed. | random-card results are not reproducible run to run | not ported yet: needs a decision (fixed-seed patched reference build plus libgfortran's generator, or statistical validation) |
| Q51 | `RayRun.f90` CASE (87), `Output_mod.f90` DATREAD | Card 87 reads FREQ (and P0, PHI0, MASS, CHARGE) from the new file, but WAVEL and TWOPIFREQ, derived from FREQ only at the start of RayRun and by card 2, keep the old value: gaps (WAVEL), drifts and space charge (TWOPIFREQ) use the old frequency, card 29 (HE1) and card 2's phase rescaling the new one. RQ (charge per particle) stays from card 24's TOTQ of the old beam. If the file is missing, DATREAD returns before reading (IERR = -1): TRAVEL logs "BEAM IMPORT CANCELED" and goes on with the old beam. | a beam file with another FREQ is tracked at two frequencies at once | reproduced (`TrvState.freq_derived`); a missing file refused |
| Q52 | `RayRun.f90` CASE (60:69), `EB2DAbs.f90` EBABS2D, DIFABS* | (a) RayRun calls EBINIT2D with DPHI, not PHI0 + DPHI as for cards 40-59: the beam's PHI0 is ignored. (b) MAXLOC finds no mesh line below R when R = 0 (on axis, or x, y so small that x^2 + y^2 underflows): IR = 0, and PT3(1) = SOLF(IZ+1, 0, 1) is read before the array (heap), the length L of the step depends on it (EBMAP2D has an R = 0 branch, EBABS2D not). (c) DIFABSE (electric field only) adds the drag with + and without the 100 / (EV beta^2 gamma^2) factor of DIFABSEB / DIFABSB; DIFABSB evaluates E x terms with F(1:3) = 0. (d) In DIFABSEB / DIFABSB the drag coefficient is ~1e11 / s for 1 mg/cm3 of carbon at 3 MeV: over one mesh step its product with the time step is ~2, so the reference "exceeds c" (FATAL) even for a thin gas; usable only at ~1e-8 g/cm3. (e) No aperture, RFPHASE or NS2 reduction (unlike 40-59). | on-axis particles unreproducible; the absorber effect wrong in E-only maps | (a), (c), (d), (e) reproduced; (b) refused (an on-axis particle) |
| Q53 | `Absorber.f90` ENERGYLOSS, ABSORBER | (a) `PRINT *, DW` at every half section (stdout noise). (b) For beta > EPSI the density effect takes LOG(ARG1 + ARG2) with ARG1 + ARG2 < 0 for every EPSI < 1: DW = NaN, P0 = NaN, and the RMS output then crashes TRAVEL (QUICKSORT on NaN, SIGSEGV); EPSI must be >= 1 (as physics wants) or above every beta. (c) After each SOLO, TWOPIFREQ = TWOPI * FREQ: 0 (not 1) when FREQ = 0, and the new FREQ after a card 87 (Q51). | absorbers with EPSI < 1 only below beta = EPSI | reproduced (`TwopifreqResetTrv`; build-time TWOPIFREQ updated) |
| Q54 | `Decay.f90` DECAY, `RayRun.f90` CASE (31) | (a) CALL RANDOM_SEED at every DECAY call (reseeded from the OS per section, Q50). (b) The auxiliary axis XX of the lab frame is chosen by sign-sensitive tests (x' + y' > 1e-9, else x' + V33, else y' + V33): with x', y' both strongly negative none holds and XX keeps the unnormalised V1 of the previous decaying particle (0 for the first of a call: a NaN frame). (c) x', y' = PLAB(1:2) / PC are direction cosines, while TRAVEL's x', y' are slopes elsewhere (tan, not sin, of the angle): the decay products' angles are too small by the difference, and V3 = (x', y', V33) takes the parent's slopes as cosines. (d) V33 = SQRT(ABS(1 - x'^2 - y'^2)): x'^2 + y'^2 > 1 (after a strong quadrupole) gives a frame anyway. (e) The card counts particles within 1 % of the masses, DECAY within 2 %; a NaN mass is taken as a pion. | decayed particles with large angles are tracked as paraxial; frame depends on the particle order in rare cases | reproduced (XX carried over in order) |
| Q31 | `Solenoid.f90` SOLO | `IF (VZB == VZA) DT1 = 0` ("JUST IN CASE, SHOULD NOT OCCUR"): the limit of `DLEN*LOG(VZB/VZA)/(VZB-VZA)` is `DLEN/VZA`, not 0. It does occur: for every particle with x' = y' = 0 (on axis: the rotation and focusing keep them 0) and for every neutral particle (K = 0). | Such particles get a phase jump of -2 pi f DLEN/V0 per half step, i.e. minus their whole time of flight: -18.5 rad in a 0.2 m solenoid at 3 MeV, 352 MHz (a drift gives 0). Real beams have few exact on-axis particles, but a reference or test particle on axis and every H0 are hit | reproduced in `SolenoidTrv` (M6 6h, 0 ULP, handpicked beam); fix suggested below |

## Comparison with the TRAVEL manual

Manual: `~/cern/travel/doc/Travel Manual.pdf` (title page "TRAVEL v4.07", text "Release 4.1",
last modified 26 Feb 2015; `travel_manual.txt` is a text extraction that loses formulas, so the
formulas were read from the PDF). Checked 2026-12-21.

**Quirks against the manual.** "Contradicts" = the code does not do what the manual says.

| Quirk | Manual | Verdict |
|---|---|---|
| Q1 x' angle/slope | beam file and outputs call x' "divergence [rad]"; no definition | undocumented |
| Q2 mixed beta/gamma | section 21: correction `E0 k L T' sin(RFPHI)/(m0 beta0^2 gamma0^3)`, beta0 of the beam-average particle, one beta0 for both factors | **contradicts** (code: beta from WC, gamma from the reference) |
| Q3 card 25 dead | section 25 documents aberrations and fringes (Colton) as working | **contradicts: bug** |
| Q4, Q5 portability | manual is for Windows/Lahey | not covered |
| Q6 version | manual itself says v4.07 (title) and 4.1 (text); code says 4.06/4.08 | worse than logged: four version numbers |
| Q7 TIME, Q8 ABS | - | undocumented, no effect |
| Q9 one-shot aperture | section 13: "A 13 1 X card will activate the apertures along the line until a 13 0 X card"; section 15: the 15 values apply to the next physical element and "are then reset to 0", use 13 1 1 for several elements | **contradicts section 13**; section 15 resets the *values*, the code switches the *constraints* off, so later 15 cards are ignored until a new 13 1 |
| Q10, Q12, Q14, Q16 NaN, lost beam | - | undocumented robustness bugs |
| Q11 RFPHI == 0 sentinel | section 21: after "21 n" before a buncher, the following gaps are calculated from *its* phase (master phase) | **contradicts** when an element sits between 21 and the first gap |
| Q13 aperture at gap | section 15: the aperture is applied to the following *physical element* (the gap is one) | **contradicts** (consumed, not applied) |
| Q15 card mesh ignored | section 24: mesh "recalculated as the beam size changes automatically", 95.4 % of particles inside, "kept until its size has changed by more than 20 %" | partly documented; **threshold contradicts (code 5 %)**; the mesh is 1.5 x the 95.4 % extent, so nearly all particles are inside |
| Q17 c^2, TOTCHARGE | - | undocumented, last bits |
| Q18 RFPHASE beta | section 21: beam-average beta0 | **contradicts** |

**Manual errors or gaps found on the way (code looks right or the intent is unclear):**

| # | Manual | Code |
|---|---|---|
| M1 | section 21 phase advance `sum 2 n pi freq dz / (beta0 lambda)`: an extra `freq` (wrong units) and n multiplies the advance | `2 pi FREQ dz/(beta c)` per section, and `2 pi n` subtracted at each gap (n = 0.5 gives the pi-mode advance correctly) |
| M2 | input beam file: 6th coordinate (P-P0)/P0 "in [%]" | a fraction (DTL beam: max 0.021; the code uses `P0*(1+dp)`) |
| M3 | input beam file: lost flag "0 or 1" | any non-zero is dead on input (FLAGDEAD sets -1); losses in tracking store NELM |
| M4 | section 5: "a positive field being horizontally-focusing" | true for positive charge only: strength uses CORD(8), so for H- (charge -1) a positive field defocuses horizontally |
| M5 | section 24 word 9: "Pulse length [m], 0 to use beta-lambda" | read as a time in ms (`ABS(0.001*WORK(9))` s, default 1/FREQ); distance = BG0 c DTADJ. **Ask which is intended** |
| M6 | section 24: "parameters 1-6 must be on the 24.0 card" | RdDeck has defaults for all of them |
| M7 | section 5 parameter 8: "steps for *entrance* fringe fields" | exit (typo) |
| M8 | section 22: "Four parameters are needed", lists five | five words |

## Suggested improvements (for the TRAVEL developers)

The `*Trv` port keeps TRAVEL's behaviour (D8). These are proposals to discuss; each says how it
would change existing results.

Deck scan (2026-12-21, `read_deck` over the LINAC3 repository and `~/cern/travel/tests`; 18 decks with
cards 13/21/22): no LINAC3 deck hits Q11 or Q13; four test decks in `~/cern/travel/tests/test_dtl/`
hit Q11 (`deck_minimal.txt`, `deck_no_sc.txt`, `deck_rf_drift_only.txt`, `deck_simple.txt`: card 21
is followed by a drift, so the first gap's phase DPHI is never used).
LINAC4 repository (`Model_Repository_al_oct2012`, scanned 2026-12-21 via `/mnt/boxext`): 61 decks, 47 with
card 21, 60 with card 24: **no deck hits Q11** (every card 21 that is followed by a gap sits directly
before it, or a later card 21 resets RFPHI first; the cards 21 after the last gap of PIMS have no gap
after them), **none uses a one-shot aperture** (Q9, Q13: always `13 1 1`), **none gives a mesh on card
24** (Q15).

### Q1-Q10

**Q1 - x' is a slope in the position update, an angle in v_z, p_x/p in the cavity.**
* Fix: choose one meaning, the slope x' = dx/dz (what the drift's `x += L x'` and the beam files
  use), and make every formula consistent with it: in DRIFT/QUADR `v_z = beta c / SQRT(1 + x'**2 +
  y'**2)` (no TAN); in CAVITY convert to and from transverse momentum with
  `p_x = p x' / SQRT(1 + x'**2 + y'**2)` instead of `p x'`.
* Size on the DTL input beam (x' up to 44 mrad, y' up to 22 mrad): v_z changes by up to 1.3e-6
  (relative); p_x in the cavity by up to 1.0e-3 (relative, largest angle), mostly cancelling between
  the conversion in and out of the gap. M4 quantifies the effect on the beam.
* Effect: small changes of phase and transverse coordinates; results are no longer bit-identical.

**Q2 - phase correction mixes beam and reference: BETAA from WC, GAMMAA from BETA0.**
* Fix: take both from the same particle. Probably the beam mean, `GAMMAA = (WC + MASS) / MASS`
  (consistent with BETAA), or both from the reference; ask which the author intended.
* Also: the factor `1000` (GeV -> MeV, so E0LT' is in MV) should be a named constant with the unit
  documented next to card 22's E0LT'.
* Effect: the correction is ~0.01 rad per gap in the DTL; the relative change of beta between
  reference and beam mean is ~1e-3, so the phase moves by ~1e-5 rad per gap.

**Q3 - Colton quadrupole model (QUADC) unreachable.**
* Fix: delete QUADC and the Colton flag of card 25, and make card 25 with that flag an error.
  QUADC also says "NOT MODIFIED FOR MULTIPLE PARTICLES" (it uses the reference CHARGE and P0, not each
  particle's), so making it reachable would be wrong without rework.
* Effect: none on results (dead code).

**Q4 - MERGE with an absent OPTIONAL argument in DATWRITE.**
* Fix: `IF (PRESENT(IN_P0)) THEN ... ELSE ... ENDIF` instead of MERGE, as in
  `reference/patches/0001-*` (the fix in our HEAD). Upstream it.
* Effect: none on results; TRAVEL no longer crashes on Linux when writing a beam.

**Q5 - `CALL SYSTEM("DEL ...")`.**
* Fix: portable Fortran: `OPEN(UNIT=u, FILE=name, STATUS='OLD', IOSTAT=ios)` then
  `CLOSE(u, STATUS='DELETE')`, or simply open the output with `STATUS='REPLACE'`.
* Effect: none on results; no shell call, no error message on Linux.

**Q6 - log header 4.06, banner 4.08.**
* Fix: one version constant (e.g. `CHARACTER(*), PARAMETER :: TRAVEL_VERSION` in Params.f90) used by
  both; since the build already uses `-cpp`, add the git commit at build time
  (`-DTRAVEL_GIT="$(git describe --always --dirty)"`) and write it to every output file header.
* Effect: none on results; every output identifies the code that wrote it.

**Q7 - TIME advanced only in drifts, read nowhere.**
* Fix: delete TIME, or make it the elapsed reference time: add the reference transit time in every
  element with length (`L / (BETA0 c)` per section in quadrupoles, solenoids, field maps, ...). If
  someone wants it in the output, the second; otherwise the first.
* Effect: none on results.

**Q8 - ABS under one SQRT in QUADR and not the other.**
* Fix: drop the ABS (the argument is >= 1); bit-identical results (ABS of a positive number is the
  identity, and ABS(NaN) is NaN).
* Effect: none.

**Q9 - `13 1` is a one-element aperture; losses only at element entry and exit.**
* Fix (behaviour kept): say it in the log ("aperture applied to card n only") and in the manual; or
  require the keep word on card 13 (two words become an error) so every deck states its intent.
* Optional: check the aperture also between the NS sections of long elements (drifts, quadrupoles),
  where particles may leave and come back; this changes loss sets, so as an option.
* Effect: none for the log/manual change; deck usage of the one-shot form still to be checked in
  LINAC4.

**Q10 - a NaN particle is never lost.**
* Fix: see Q12 (kill particles with non-finite coordinates in FLAGDEAD and APPLYAPERTURE). The
  aperture tests can also be written so that NaN fails them:
  `IF (.NOT. (CORD(1,NR)**2 + CORD(3,NR)**2 <= R2)) CALL KILLPARTICLE(...)` is the same test for
  numbers and loses NaN particles.
* Effect: none on runs without NaN.

### Q11-Q14

**Q11 - first gap after card 21 detected by `RFPHI == 0`.**
* Fix: replace the sentinel by an explicit flag. Card 21 sets `RFFIRST = .TRUE.` (and `RFPHI = 0`);
  CAVITY takes `RFPHI = DPHI` when `RFFIRST`, then sets `RFFIRST = .FALSE.`. RFPHASE should not
  advance RFPHI while `RFFIRST` is set (the phase of the first gap is the reference).
* Also removes a latent case: a later gap where RFPHI happens to be exactly 0.0 would be taken as a
  "first" gap and reset to DPHI.
* Effect: none for decks with card 21 directly before the first gap (same branch, bit-identical,
  e.g. `DTL.txt`); decks with elements in between change, which is the point of the fix.
* Cheaper alternative: keep the logic and print a warning when a gap's DPHI is ignored, or reject a
  deck where card 21 is not followed directly by card 22.

**Q12 - one NaN particle turns the whole run into NaN (with Q10).**
* Fix, at the source: kill particles with non-finite coordinates. `FLAGDEAD` on input, and a check in
  APPLYAPERTURE (or after every physical element), with
  `.NOT. (IEEE_IS_FINITE(CORD(1,NR)) .AND. ... )` from `IEEE_ARITHMETIC`, reason
  'NON-FINITE COORDINATES'. Then WC, the RF phase and P0 can never see a NaN.
* Guard in the collective quantities: stop with an error message if WC (AVGOUTPUT) or NEWP0
  (CAVITY) is not finite, naming the card.
* Development aid: a debug build with `-ffpe-trap=invalid,zero,overflow` stops at the first NaN.
* Effect: none on runs without NaN (the checks only read values); runs that produce NaN today stop or
  lose the bad particle instead of finishing with a NaN beam.

**Q13 - a one-shot aperture before a gap or a rotation does nothing.**
* Fix (preferred): apply the aperture at the gap, `IF (CAP) CALL APPLYAPERTURE` at the start of card 22,
  like every other physical element; a thin gap is a natural aperture position.
* Alternative: only cards that apply an aperture end a one-shot aperture (move
  `IF (.NOT. KEEPAP) CAP = .FALSE.` from the OPTIONS block into those cards), so `13 1` applies to the
  next element that can use it.
* Effect: only decks with `13 1` (without keep) directly before a gap or a card 20; none found.

**Q19 - DATREAD cannot read the older packed .DAT layout.**
* Fix: detect the layout from the file size (header + N x 78 bytes with markers, header + 4 + N x 72 + 4
  without), as `xtravel.io.read_dat` does, and add `IOSTAT` with a clear message to the coordinate read.
* Alternative: convert the old files in the repository once (TRAVEL's own card 37 does it).
* Effect: none on results; old input beams become readable again.

**Q20 - a zero-gain cavity can trigger a mesh rebuild, depending on the platform.**
* Fix: in CHECKMESH rebuild only on a relative change, `ABS(P0 - LASTP0) > EPS * P0` with e.g. EPS = 1e-12
  (a real energy change is far larger); and/or in CAVITY keep P0 when `GVOLT * COS(ALPHA)` is below the
  resolution of WSYNC (no energy change, no recomputation).
* Also: compute W from P0 without cancellation, `W = P0**2 / (SQRT(P0**2 + M**2) + M)`, which makes the
  round trip accurate at low energy on every platform.
* Effect: Windows and Linux builds take the same mesh decisions; results change only where a rebuild was
  triggered by such a P0 change (LINAC4 MEBT after the first buncher, 1e-4).

**Q21 - a bend's first-order fringe field is discarded.**
* Fix: in the `.NOT. SEC` branch store the result, `CORD(1:4,NR) = RAY2(1:4)`, and set `SECB`, `SINB2`
  and `TCOR` before the `IF (SEC)` block (they belong to the first-order PSI as well).
* Effect: decks that use bends with fringe flags but no card 17 gain the intended edge focusing; the
  LINAC4 decks (all with `17 1`) do not change.

**Q22 - the matrix branch of BEND uses uninitialised RH and KHL.**
* Fix (in the user's TRAVEL, commit `9338fc6`, `src/Bending.f90`, 13 lines; tested as the out-of-tree
  build `reference/build/3179e00-q22`, identical source; details in `travel_fixes.md` F6): at the start of the matrix branch convert H to the curvature
  for the particle's charge at the reference momentum, `H = H / (P0*GEVC)`, recompute `H2` and
  `BDB1 = BDB0 / H2`, then `KH2 = H2 * (1 - N)` and `CALL FOCUS(KH2, DLEN, KH, KHL, RH)` before
  `KV2`; declare `KH`.
* Check (`tools/q22_bend_matrix_check.py`): N = 0.5, paraxial particles (1e-4): d452ecc off by 9.4e-5
  (x_out = 0), fixed build within 1.2e-9 of the textbook matrix (second order) in x and exact in y;
  N = 1e-9 against the exact N = 0 branch: 4.5e-9 (second-order terms ~1e-8).
* Alternative: refuse N /= 0 and BDB /= 0 with a message until the branch is validated further
  (second-order T terms and BDB not yet checked).
* Why unnoticed: no deck reaches the branch (LINAC4 repository 707 bends in 45 decks, LINAC3 8 bends,
  TRAVEL tests none: all N = 0, BDB = 0). Likely broken in the June-July 2015 rewrite of the bend delay
  ("JFA ... FROM TRACE", Bending.f90 last change 9 Jul 2015): the old delay block called FOCUS and the
  matrix branch reused its RH; commenting out the block removed the call. `gfortran -Wall -O3` warns
  ("'kh2', 'khl', 'rh[0..3]' may be used uninitialized"), but the Makefile has `-pedantic` without
  `-Wall`, and `-finit-local-zero` makes the wrong result reproducible.
* Prevention: build with `-Wall` and act on uninitialised-variable warnings; a debug build with
  `-finit-real=snan -ffpe-trap=invalid` stops at the first use of a never-set REAL; a minimal test
  deck per card and branch.
* Effect: only bends with a gradient or second derivative; none in the LINAC4 repository.

**Q23 - the RMS rows inside a bend subtract stale centroids.**
* Fix: call ADJOURNINDX and AVGOUTPUT (or a variant that does not print) before each of the two
  RMSOUTPUT calls in card 4, or let RMSOUTPUT compute its own centroids.
* Alternative: remove the two calls (they look like a temporary diagnostic, `!ELEONORA`).
* Effect: the two rows inside every bend in RMSOut; no effect on tracking.

**Q24 - the gap's Bessel argument has no gamma.**
* Fix: `CAY2 = (HARM * TWOPI / (BETA0 * GAMMA0 * WAVEL))**2` (with the reference gamma, as the
  transverse factor `(1 - BETAV*BETA0)` already carries the 1/gamma^2 of the focusing).
* Effect: 1.2e-4 of the energy gain at r = 3 mm, at every energy (the error is (pi r / lambda)^2);
  invisible at LINAC4's beam sizes, larger for wide beams or high frequencies.

**Q25 - card 28 centres the phase on the dead flag.**
* Fix: `XAV(5)=XAV(5)+CORD(5,NR)` in the GETAV loop of SELTWISS.
* Effect: only card 28 selections that include the phase plane, on beams whose mean phase is not 0.

**Q26 - card 29 stops the phase advance only in some elements.**
* Fix: decide with the authors what the flag means (no phase advance at all, i.e. a beam line without
  RF) and make every element follow it: use one switch (HE1 = 0 and TWOPIFREQ = 0 in the drift and
  quadrupole phase updates), or remove the card if it is obsolete.
* Effect: only decks with card 29 0 (none in the LINAC4 and LINAC3 repositories).

**Q27 - card 82 bounds have no unit conversion; the plane check never fails.**
* Fix: convert in ESETUP as the comments say (cm -> m, MeV -> GeV), or correct the comments and the
  manual to internal units; `IF ((PLANE.GE.1).AND.(PLANE.LE.8))`.
* Effect: decks that follow the comments; an invalid plane.

**Q29 - optional words read past DATUM.**
* Fix: guard every optional read with its own NWORD test (`IF (NWORD >= 5) DATA(I+4) = WORK(5)` in
  cards 22 and 82; `IF (NWORD >= K)` for each of card 28's words), or allocate DATUM with the
  largest NU and clear it fully. Also in ELGS: initialise K and stop on a zero or NaN pivot column, so
  that DTRM cannot loop.
* Effect: none on the known decks; removes a hang and silent garbage for short decks.

**Q30 - signed small-angle test in the solenoid.**
* Fix: `IF (ABS(KHL) < 0.01)`; better, use the series with the next term
  (`DLEN*(1 - KHL**2/6*(1 - KHL**2/20))`) so that the switch is continuous to 1e-14.
* Effect: H- and negative-field solenoids with abs(KHL) per half step above ~0.1.

**Q31 - zero time of flight when v_z does not change in the solenoid.**
* Fix: `IF (VZB == VZA) THEN; DT1 = DLEN / VZA` (the limit); for nearly equal VZB, VZA the
  difference quotient also loses digits, so use `DT1 = DLEN * LOG1P(U)/(VZA*U)` with
  `U = (VZB-VZA)/VZA`, or the time at the mean v_z.
* Effect: on-axis and neutral particles get the right phase (today: minus their whole time of flight).

**Q14 - no update of P0 when the beam is fully lost.**
* Fix: compute NEWP0 even if `NGOOD == 0` (the synchronous particle does not need the beam); with RF
  phase tracking skip only the WC-based correction, since WC is undefined. Print 'BEAM FULLY LOST AT
  CARD n' once, or stop tracking there: everything after it is empty output.
* Effect: only fully lost runs.

### Q15-Q17

**Q15 - the mesh on card 24 is ignored.**
* Fix, if a fixed mesh is wanted: a flag (e.g. DR, DZ > 0 on the card means fixed) that skips
  CHECKMESH's resizing, and initialise `LASTP0 = P0` in card 24 after SCHEFFINIT so that only a real
  P0 change rebuilds the tables.
* Alternative (documentation only): state in the manual that DR and DZ are computed from the beam and
  drop words 3-4, or print a warning when the card gives them.
* Effect: none for decks with `DR = DZ = 0` (`DTL.txt`, LINAC3 ITM, all but one deck in
  `~/cern/travel/tests`, all 60 LINAC4 decks with card 24); decks that give a mesh
  (`tests/test_card_24/deck.txt`: 0.001 cm) would start using it, which changes their results.

**Q16 - a NaN coordinate crashes SCHEFF.**
* Fix: write the mesh filter NaN-safe, `IF (.NOT. (R1 < RMAX .AND. ABS(DPHIC-CORD(5,NR)) < ABS(PHIOFFSET))) CYCLE`,
  and, better, remove non-finite particles at the source (Q10/Q12 fix), so XC cannot be NaN.
* Development aid: `-fcheck=bounds` in a debug build turns the silent out-of-bounds access into an
  error message with the line.
* Effect: none on runs without NaN.

**Q18 - RFPHASE uses the reference beta.**
* Fix: decide with the authors. If the manual is right, compute beta from WC as CAVITY does
  (`BETAA`); otherwise correct the comment and the manual. Either way, use the same beta in RFPHASE
  and in the gap correction (see Q2).
* Effect: changes RFPHI where the mean energy and P0 differ; to size on the DTL in M4.

**Q17 - two values of c^2, integer TOTCHARGE.**
* Fix: use `CLIGHT2` (or `CLIGHT**2`) in both places, and declare `TOTCHARGE` REAL.
* Effect: c^2: last bits only (one bit of C0; up to 3e4 ULP after the DTL cells, far below any physics
  effect). TOTCHARGE: none for integer charge states (H- beams, ion beams).
