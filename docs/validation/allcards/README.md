# ALLCARDS: one lattice with every TRAVEL card (D32)

Requested by P. Skowronski (2026-12-27): "a layout that contains all types of cards. It should
start with 1 MeV, buncher, DTL, 4 bend chicane with quads, set of accelerating cavities interleaved
with quads and all types of cards that travel defines. Match it such that Twiss beta is below 50
meters, or max 250 meters, and dispersion below 2 meters. Such lattice should be sufficient proof
that transcription is 1 to 1."

* Generator, matching, validation: `tools/allcards.py match | deck | validate`.
* Deck and beam: `reference/decks/allcards/ALLCARDS.txt`, `ALLCARDS_IN.DAT` (20 000 protons).
* Results: `report.md` (bit-exact check, optics, beam), `optics.png`, `settings.json` (matched
  quadrupoles), `summary.json`, `optics.json` (beta, alpha, D after every card), `cards/` (per-card
  comparison).

## Layout (stage B7, 2026-12-28: 59 card types, Coulomb space charge, 2D, 3D and RFQ field maps)

| section | content | cards |
|---|---|---|
| start | outputs (AvgOut, RMSOut, reference particle), space charge 2 mA; apertures on and kept (13 1 1); phase spread scaled x 0.9 (8); 4D (x, x', y, y') cut at 16 x the rms emittance (28 type 1); the cut beam rematched to the design Twiss in x and y (85); output-only cards: envelopes (72), field output (81), wanted fraction (86), particle 7 tracked (35) | 33, 34, 32, 72, 81, 86, 35, 24, 13, 8, 28, 85 |
| MEBT (1 MeV, 176.1 MHz) | 25 mm aperture; the first drift as 2 x 2 x 2.5 cm (nested repeat blocks, card 9); a 1 T, 10 cm solenoid followed by card 20 by -K L (undoes its x-y rotation: the probe matrix is uncoupled to 1e-17); 6 quadrupoles around a buncher (-90 deg, no phase tracking) | 23, 15, 9, 3, 19, 20, 5, 22 |
| DTL | card 21 h = 1, 36 gaps at -30 deg, cells beta lambda at the P0 after each gap, a quadrupole in every drift tube (FODO, 70 deg per period, gradients scaled for a constant phase advance), 1 -> 13.2 MeV | 21, 22, 3, 5 |
| CHICANE (13.2 MeV) | 2 capture quadrupoles, a 176 MHz buncher, 4 bends (+12, -12, -12, +12 deg) with 6 deg face angles and fringe fields (all 14 words, second order on: 17 1 ... 17 0), HE1 = 0 in the bends (29 0 ... 29 1); 2 quadrupoles in each arm (the first arm drift as 3 x 10 cm, card 9) and 1 in the centre (dispersion closed after B4), an x slit of +-5.5 mm at the centre (2.6 sigma), a weak sextupole (0.005 kG at 2.5 cm: TRAVEL's kick is ~450 x the physical one at NS = 4, Q37), 4 matching quadrupoles; energy filter +-0.6 % at the exit (82, once) | 15, 5, 22, 17, 29, 9, 4, 3, 6, 18, 82 |
| CAVITIES | continuous mass filter (82 ... 1 ... 0); phase folding on (98 1); 10 pi-mode cavities of 7 gaps (card 21 h = 0.5 each, -25 deg, E0LT' = 0.01) with quadrupole doublets (70 deg per period); in cavity 2 the D quadrupole is an F quadrupole between 20 90 and 20 -90; cavity 4's F quadrupole is misaligned (card 7, all six words, and back), and card 96 then centres the beam in x, x', y, y' (an orbit correction); in cavities 3 and 8 the gap 4 -> 5 cell is a coupling cell of beta lambda with card 16 +180 deg; 5 at 176.1 MHz, beam files (36, 38, 39), card 2 -> 352.2 MHz, 5 at 352.2 MHz, the last at half voltage x 2 (99 1 2 ... 99 0); an octupole (0.5 kG at 2 cm) after cavity 7; card-25 skew-quadrupole and octupole errors on the F quadrupole of cavity 5; -> 40.6 MeV | 82, 98, 2, 15, 5, 7, 96, 20, 21, 22, 16, 3, 36, 38, 39, 99, 26, 25 |
| end | new reference particle at the mean energy, phase 10 deg (12, all 10 words); matrix rows (14): x and y 'drifts' of 0.1 m as two isolated rows (a zero-length drift between them, Q36) and a 30-word row with a second-order term under card 17; x cut from a sigma matrix (88 x 3 + 28 type 2) at 12 x rms, (phase, W) ellipse cut (30, plane -3) at 5 x the stage-A rms; then R-matrix probes (90: space charge off) around a quadrupole with both fringe fields and THIRD on, at abs(AP) = 1 (TRAVEL's fringe kick is abs(AP) times too strong, Q39), RMAT read (91), probes off (95); Coulomb space charge over a 10 cm drift (24 with I < 0, then 24 0); (r, z) field maps (45; 80 1, 41, 41, 80 0), a 3D map (50), an RFQ quadrant map (71), two accelerator columns (27); spectrum (83), SEM grid (97), acceptance file (70), output beam (37) | 12, 14, 3, 17, 88, 28, 30, 90, 25, 5, 91, 95, 24, 45, 80, 41, 81, 50, 71, 35, 83, 97, 70, 37 |

Particles removed (TRAVEL = xtravel, of 20 000): input 4D cut 75, MEBT aperture 2, chicane slit
409, chicane aperture (B4 and its exit drift) 63, energy filter 8, x cut 125, phase-energy cut 63;
19 255 at the end, 95.2 % of them in the bucket. A 0.02 kG sextupole (Q37) lost 444 more. The mass filter removes nothing (protons only):
it is executed in the OPTIONS block of every physical card of the section, and must not change the beam.

The misaligned quadrupole moves the beam 0.2 mm off axis; card 96 right after it puts the centroid
back on axis. Without card 96 (stage B1) the off-axis beam saw phase-dependent gap kicks, so momentum
coupled into x and D = R16 / R66 of the probe matrix reached 0.29 m in the cavities (physical,
within the 2 m limit); with it, max abs(D) is the chicane's 0.19 m and D at the end is 1 mm.

Design notes found on the way:
* sector bends without edge angles do not make an achromatic chicane (B2 enters with D = 0.2 m
  and its own weak focusing bends D'): the 5 chicane quadrupoles close it;
* at 5 mA the very short DTL bunch (0.03 rad at 176 MHz, ~1.4 mm) doubles its energy spread in the
  chicane through longitudinal space charge and the cavities do not capture it; at 2 mA 85 % is in
  the bucket at the end (91 % at zero current, limited by the DTL tails). The particles outside
  the bucket test the RF tracking far from the synchronous phase.

## Stage B: the remaining cards (order of M6) and where they go

| card(s) | what | place in ALLCARDS | note |
|---|---|---|---|
| 7, 16, 17, 20, 13, 6, 8, 28+88, 29, 30, 82, 19, 32, 36, 38, 39, 70 | ported already | see the layout above | **done (B1), 0 ULP** |
| 9, 12, 96, 98, 99 | repeat block, reference particle, centring, phase folding, voltage factor | see the layout above | **done (B2), 0 ULP**; M1 group 6i |
| 87 | read a .DAT beam in the middle of the deck | not in the deck: card by card only (D41), ALLCARDS also checks one xt.Line | ported; M1 `test_new_beam` 0 ULP |
| 14, 18, 26 | R-matrix row, sextupole, octupole | see the layout above | **done (B3), 0 ULP**; M1 groups 6j, 6k; Q36, Q37, Q38 |
| 25 + quad fringes | quadrupole aberrations, fringes | cavity 5, end | **done (B4), 0 ULP**; M1 6l; Q39 (fringe map wrong), Q40 (libmvec) |
| 27 | electrostatic column | end, after the RFQ map: NS = 1 (skipped, Q41a), then NS = 8 at 0 V (runs; the reference collapses, Q41b, about 10 000 particles lost) | **done (B7), 0 ULP**, ported as TRAVEL has it (D40); M1 6p |
| 90, 91, 95 | R-matrix start/read/stop (90 switches SC off, makes 13 probes) | end, after the cuts | **done (B5), 0 ULP**; M1 6m |
| 85 | Twiss rematch of the beam | start, after the 4D cut | **done (B5), 0 ULP**; M1 6m; Q42 |
| 40-49, 80 | (r, z) field maps, RF phase sync | end: an RF gap map (45), two synchronised RF-gap-in-solenoid maps (41, 80 1 / 80 0); synthetic maps (`xtravel.fieldmap.write_test_maps`) | **done (B7), 0 ULP**; M1 6o (D37), Q44-Q47 |
| 50-59 | 3D maps | end: a 3D gap + deflector map (50) | **done (B7), 0 ULP**; M1 6o, Q48 |
| 71 | RFQ quadrant map | end: a synthetic RFQ quadrant (EORU 0) | **done (B7), 0 ULP**; M1 6o, Q49 |
| 11 | MAFIA field | not in the deck: TRAVEL stops at the card (Q49) | refused like TRAVEL |
| 1, 10, 60-69 | random addition, absorber, absorber in a field map | end, before the columns: card 1 with a momentum shift only, a 1 um beryllium foil without scattering, card 65 (carbon gas in the RF map) | **done (B7), 0 ULP**; random parts statistical only (D39, D42): `test_random_statistical`; Q52, Q53 |
| 31 | decay | before the random cards: on, but the proton beam has no pion or muon, so DECAYON stays off (the later sections are split for DECAY) | **done (B7), 0 ULP**; decays statistical only (`test_random_statistical`, D42); Q54 |
| 24 I < 0 | Coulomb space charge | end, a 10 cm drift after card 95 | **done (B6), 0 ULP**; M1 6n (D36) |
| 35, 72, 81, 83, 86, 97 | reporting only | start and end | **done (B5)**: no beam effect (D35); their files are not compared |
| 84 | ND emittance (calls AVGOUTPUT: with card 98 on it folds phases, Q34) | - | ported (its AVGOUTPUT); not in ALLCARDS: GETEMIT crashes TRAVEL (Q43) |

Each card is added when ported; the deck is rematched if the card changes the optics, and must stay
bit-exact (`tools/allcards.py validate`).
