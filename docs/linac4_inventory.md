# LINAC4 model: card inventory

*2026-12-20, source: `/box/Public/L4/Repository_al_oct2012` (565 files, read-only). Since 2026-12-21 the
repository is `Model_Repository_al_oct2012` (identical copy; the other one was deleted), found by
`xtravel.reference.repos.linac4_repository()`.*

Card counts come from parsing every deck that a `Run*.bat` passes to `travel.exe`. The parser
script is kept in the session scratchpad; it will be added to `xtravel/tools/` in M0.

## Sections

| Section | Deck | Input beam | Code | Notes |
|---|---|---|---|---|
| 1. LEBT | `lebt.txt` | `oystein-8-11-11.dat` | TRAVEL | solenoids as 2D field maps (card 46, `*.mf2`), SC 8 mA |
| 2. RFQ | `RFQ.in` | - | **PARMTEQ** (`parmteqm.exe`) | not TRAVEL -> out of scope; its output beam is the MEBT input |
| 3. Chopper / MEBT | `chopperoff.txt` (+ `chopperon.txt`) | `chop_in.dat` | TRAVEL | card 20 beam rotation, 22 bunchers, SC 64.99 mA |
| 4. DTL | `DTL2015.txt` | `DTL_in.dat` | **TravelDNoll** executable | SC 62.44 mA; `DTL.txt` here differs from `~/cern/travel/tests/dtl/DTL.txt` |
| 5. CCDTL | `ccdtl.txt` | `ccdtl_in.dat` | TRAVEL | adds card 16 (RF phase coupler: `RFPHI += 180 deg`) |
| 6. PIMS | `pims.txt` | `pims_in.dat` | TRAVEL | |
| 7. Transfer line | `L4t.txt` (several optics variants), `L4T-L4Z.txt` (to dump) | `LAYOUTDB_TLSTART.dat`, `TL_in.dat` | TRAVEL | bends (4), shift (7), 2nd order (17), rotation (20), ref output (32), acceptance (70) |
| end to end | `e2echopperon.txt` (1589 cards), `reference2015.txt` (1201 cards) | `chop_in.dat` | TRAVEL | chopper as 3D field maps (cards 50, 54) |
| benches, MEBT commissioning | `Bench-50MeV.txt`, `Bench-107MeV.txt`, `straight.txt` | | TRAVEL | card 82 (filter) in commissioning deck |

Every folder also contains the outputs of the original Windows runs (`BEAMT.DAT`, `TRAVEL.OUT`,
`AVGOUT.XLS`, `RMSOUT.XLS`, `DEADRAY.XLS`), dated 2011-2023. Their log header says "TRAVEL 4.06",
but our 4.08 source writes the same header (`TravMain.f90:139`), so the header does not identify
the version.

## Cards per number of decks (23 runnable decks)

| Card | Meaning | Decks | Needed for | Status in plan |
|---|---|---|---|---|
| 3 | drift | 23 | all | M1 |
| 5 | quadrupole (no fringe flags used anywhere in DTL/CCDTL/PIMS) | 22 | all | M1 |
| 13, 15 | aperture | 23 | all | M1 |
| 23 | step size | 23 | all | M1 |
| 24 | space charge, **always positive current -> rings of charge** | 22 | all | M1 |
| 33, 34 | avg / rms output | 23 | all | M0/M1 |
| 37, 38, 39, 36 | beam outputs | 1-18 | all | M0 |
| 22 | buncher cavity | 19 | MEBT, DTL, CCDTL, PIMS, TL debuncher | M1 |
| 21 | RF phase calculation | 17 | DTL, CCDTL, PIMS | M1 |
| 16 | RF phase coupler | 3 | CCDTL | **new**, trivial |
| 20 | beam rotation | 16 | MEBT, TL | **new** |
| 7 | shift | 16 | TL, benches | **new** |
| 4 | bending | 11 | TL | **new** |
| 17 | second-order flag | 11 | TL (bends) | **new** |
| 32 | reference output | 11 | TL | **new** (diagnostic) |
| 70 | acceptance | 10 | TL | **new** (diagnostic) |
| 82 | filter | 1 | MEBT commissioning | optional |
| 90, 91 | (no name in RayRun) | 1 | TL zero-dispersion study | optional |
| 46 | 2D field map | 1 | LEBT | **new, large** |
| 50, 54 | 3D field maps | 1 | e2e with chopper on | **new, large** |

## Consequences for the plan

1. **Coulomb space charge (`CLASCH`) is not needed** for LINAC4 -> dropped from M1 (open question 4 answered).
2. **DTL + CCDTL + PIMS need only the M1 elements plus card 16.** They form the natural M3 target
   (3 -> 160 MeV, H-, 62.44 mA).
3. MEBT (chopper off) adds card 20. The transfer line adds 4, 7, 17, 20, 32 and 70.
4. LEBT (card 46) and chopper-on runs (cards 50/54) need field-map tracking: a separate later
   milestone, if wanted.
5. **Version question sharpened:** the 2023 DTL reference was produced with a different
   executable, `TravelDNoll`. Our results must be compared against our own Linux build of the
   source; the stored Windows outputs serve only as a cross-check of that build.
