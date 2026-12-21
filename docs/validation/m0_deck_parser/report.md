# M0.4: deck reader vs TRAVEL READDECK

Generated 2026-12-20 by `tools/m0_deck_parser.py`, against the TRAVEL build `d452ecc+dump` (HEAD plus patch 0002, which dumps the parsed DATA array and stops before tracking).

Every `*.txt` and `*.in` file under the TRAVEL tests, the LINAC4 repository and the LINAC3 model is tried (files over 2 MB are text beam files and are skipped). Many are not decks; TRAVEL rejects those.

| Result | Files |
|---|---|
| MISMATCH | 0 |
| identical | 31 |
| partial | 47 |
| both reject | 17 |
| TRAVEL rejects | 203 |

- **identical**: every card bit-identical to TRAVEL's DATA array.
- **partial**: the cards whose conversion is ported are bit-identical; the others are listed.
- **both reject**: Python and TRAVEL refuse the file, for the reason shown.
- **TRAVEL rejects**: not a deck (data tables, readme files); TRAVEL refuses it. The Python reader does not validate card types or argument counts, so it may accept such files.
- **MISMATCH**: must be zero.

## identical

| File | Detail |
|---|---|
| `TRAVEL tests/dtl/DTL.txt` | 469 cards; 469 ported cards bit-identical |
| `TRAVEL tests/test_card_03/deck.txt` | 8 cards; 8 ported cards bit-identical |
| `TRAVEL tests/test_card_05/deck.txt` | 6 cards; 6 ported cards bit-identical |
| `TRAVEL tests/test_card_22/deck.txt` | 5 cards; 5 ported cards bit-identical |
| `TRAVEL tests/test_card_24/deck.txt` | 1 cards; 1 ported cards bit-identical |
| `TRAVEL tests/test_cavity/deck.txt` | 4 cards; 4 ported cards bit-identical |
| `TRAVEL tests/test_cavity/deck_extended.txt` | 8 cards; 8 ported cards bit-identical |
| `TRAVEL tests/test_drift_20cm/deck.txt` | 8 cards; 8 ported cards bit-identical |
| `TRAVEL tests/test_drift_simple.txt` | 3 cards; 3 ported cards bit-identical |
| `TRAVEL tests/test_dtl/deck.txt` | 55 cards; 55 ported cards bit-identical |
| `TRAVEL tests/test_dtl/deck_minimal.txt` | 4 cards; 4 ported cards bit-identical |
| `TRAVEL tests/test_dtl/deck_no_sc.txt` | 16 cards; 16 ported cards bit-identical |
| `TRAVEL tests/test_dtl/deck_rf_drift_only.txt` | 10 cards; 10 ported cards bit-identical |
| `TRAVEL tests/test_dtl/deck_simple.txt` | 17 cards; 17 ported cards bit-identical |
| `TRAVEL tests/test_quad/deck.txt` | 4 cards; 4 ported cards bit-identical |
| `L4/3.chopper/chopperoff.txt` | 121 cards; 121 ported cards bit-identical |
| `L4/3.chopper/reference.txt` | 1588 cards; 1588 ported cards bit-identical |
| `L4/4.DTL/DTL.txt` | 468 cards; 468 ported cards bit-identical |
| `L4/4.DTL/DTL2015.txt` | 474 cards; 474 ported cards bit-identical |
| `L4/4.DTL/reference.txt` | 1588 cards; 1588 ported cards bit-identical |
| `L4/5.CCDTL/CCDTL.txt` | 313 cards; 313 ported cards bit-identical |
| `L4/6.PIMS/PIMS.txt` | 261 cards; 261 ported cards bit-identical |
| `L4/7.TransferLine/todump/L4T-L4Z.txt` | 59 cards; 59 ported cards bit-identical |
| `L4/7.TransferLine/todump/reference.txt` | 1588 cards; 1588 ported cards bit-identical |
| `L4/MEBT-Commissioning-04-2013/chopperoff.txt` | 118 cards; 118 ported cards bit-identical |
| `L4/benches/107MeV/Bench-107MeV.txt` | 55 cards; 55 ported cards bit-identical |
| `L4/benches/50MeV/Bench-50MeV - bkp.txt` | 36 cards; 36 ported cards bit-identical |
| `L4/benches/50MeV/Bench-50MeV.txt` | 36 cards; 36 ported cards bit-identical |
| `L4/e2e/choppertodump/reference.txt` | 1200 cards; 1200 ported cards bit-identical |
| `L4/e2e/choppertodump/reference2015.txt` | 1148 cards; 1148 ported cards bit-identical |
| `L3/ITM/mebt29.in` | 88 cards; 88 ported cards bit-identical |

## partial

| File | Detail |
|---|---|
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/3_Magnets_UptoBHZ30_400mm_PSB.in` | 781 cards; 714 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/L4T-aperturesnotfinal.txt` | 248 cards; 230 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/L4T-disp-ellypse.txt` | 251 cards; 233 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/L4T-disp.txt` | 251 cards; 233 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/L4T-version2011.txt` | 518 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/L4T-zero.txt` | 250 cards; 232 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/L4T.txt` | 251 cards; 233 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/ThreeHorBendsRec_CC.in` | 227 cards; 209 ported cards bit-identical; not ported: 4x6, 17x12 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/ThreeHorBendsRec_CCv1.txt` | 516 cards; 449 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/UptoBHZ30.in` | 439 cards; 420 ported cards bit-identical; not ported: 4x7, 17x12 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/acceptance/L4T-aperturesnotfinal.txt` | 248 cards; 230 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/acceptance/L4T-beampipe90.txt` | 248 cards; 230 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/acceptance/L4T-beampipe95.txt` | 248 cards; 230 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/acceptance/L4T-shrunk-ellypse.txt` | 250 cards; 232 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/acceptance/L4T-shrunk.txt` | 250 cards; 232 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/acceptance/check.txt` | 251 cards; 233 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/energyspread at PSB/L4T.txt` | 520 cards; 453 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/energyspread at PSB/L4TBoff.txt` | 519 cards; 452 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/energyspread at PSB/L4TmaxDw.txt` | 520 cards; 453 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/sensitivity/bendingerrors/L4T.txt` | 251 cards; 233 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/sensitivity/bendingerrors/L4T_20mrad.txt` | 522 cards; 455 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/sensitivity/bendingerrors/L4T_2mrad.txt` | 522 cards; 455 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/sensitivity/bendingerrors/L4T_4mrad.txt` | 522 cards; 455 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/sensitivity/bendingerrors/L4T_8mrad.txt` | 522 cards; 455 ported cards bit-identical; not ported: 4x23, 17x44 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/L4T.txt` | 519 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/L4Tbigbeta-disp.txt` | 522 cards; 454 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/L4Tbigbeta.txt` | 519 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/L4Tsmallbeta.txt` | 519 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/tunability/TravelBeamLine.in` | 522 cards; 454 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/tunability/TravelBeamLineE.in` | 522 cards; 454 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/L4T.txt` | 519 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/L4T-disp.txt` | 520 cards; 452 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/L4T.txt` | 519 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/L4Tbigbeta-disp.txt` | 524 cards; 454 ported cards bit-identical; not ported: 4x23, 17x44, 70x1, 90x1, 91x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/L4Tbigbeta.txt` | 519 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/L4Tsmallbeta-disp.txt` | 522 cards; 454 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/L4Tsmallbeta.txt` | 519 cards; 451 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/tunability/L4T.txt` | 522 cards; 454 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/tunability/TravelBeamLine.in` | 229 cards; 181 ported cards bit-identical; not ported: 4x16, 17x32 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/tunability/TravelBeamLineE.in` | 229 cards; 181 ported cards bit-identical; not ported: 4x16, 17x32 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/zeroC_UptoBHZ30.in` | 439 cards; 420 ported cards bit-identical; not ported: 4x7, 17x12 |
| `L4/7.TransferLine/nominal2019/L4T.txt` | 251 cards; 233 ported cards bit-identical; not ported: 4x6, 17x11, 70x1 |
| `L4/7.TransferLine/nominal2019/L4T1.txt` | 530 cards; 462 ported cards bit-identical; not ported: 4x23, 17x44, 70x1 |
| `L4/MEBT-Commissioning-04-2013/meas_vs_simu/bunchersoff/spectro.txt` | 135 cards; 131 ported cards bit-identical; not ported: 4x1, 17x2, 82x1 |
| `L4/MEBT-Commissioning-04-2013/meas_vs_simu/bunchersoff/straight.txt` | 39 cards; 38 ported cards bit-identical; not ported: 82x1 |
| `L4/MEBT-Commissioning-04-2013/spectro.txt` | 135 cards; 131 ported cards bit-identical; not ported: 4x1, 17x2, 82x1 |
| `L4/MEBT-Commissioning-04-2013/straight.txt` | 126 cards; 125 ported cards bit-identical; not ported: 82x1 |

## both reject

| File | Detail |
|---|---|
| `TRAVEL tests/test_drift_2m/fortran_debug_drift.txt` | Python: line 3: comments not closed, missing (; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `TRAVEL tests/test_drift_2m/fortran_full.txt` | Python: line 3: comments not closed, missing (; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `TRAVEL tests/test_drift_2m/python_debug_drift.txt` | Python: line 28: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `TRAVEL tests/test_drift_2m/python_full.txt` | Python: line 25: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/1.LEBT/fieldMAPs/readme.txt` | Python: line 7: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/2.RFQ/RFQ.in` | Python: cannot read number 'title'; TRAVEL: - FATAL: ERROR COUNTING ARGS ON CARD   6 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/readme.txt` | Python: line 3: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/tunability/003CDF.txt` | Python: line 1: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/tunability/003CIF.txt` | Python: line 1: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/tunability/003PDF.txt` | Python: line 1: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/1.4disp/tunability/ErrorStudy.txt` | Python: line 3: label longer than 32 characters; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/tunability/003CDF.txt` | Python: line 1: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/tunability/003CIF.txt` | Python: line 1: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/tunability/003PDF.txt` | Python: line 1: filename not closed; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/7.TransferLine/3_BENDINGS_HORIZONTAL/variousoptics/zerodisp/tunability/ErrorStudy.txt` | Python: line 3: label longer than 32 characters; TRAVEL: - FATAL : DECK LINE READING ON CARD    1 |
| `L4/MEBT-Commissioning-04-2013/Chopper-Parmt-LEBT.txt` | Python: cannot read number 'FREQ'; TRAVEL: Fortran runtime error: Bad real number in item 1 of list input |
| `L4/benches/50MeV/TW/bench.txt` | Python: cannot read number 'DRIFT'; TRAVEL: - FATAL: ERROR COUNTING ARGS ON CARD  19 |

## TRAVEL rejects

203 files, e.g.:

- `TRAVEL tests/test_drift_2m/debug_output/0001.DRIFT.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
- `TRAVEL tests/test_drift_2m/fo/0001.DRIFT.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
- `TRAVEL tests/test_drift_2m/fortran/0001.DRIFT.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
- `TRAVEL tests/test_drift_2m/py/0001.DRIFT_1.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
- `TRAVEL tests/test_drift_2m/python/0001.DRIFT.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
- `TRAVEL tests/test_dtl/CCDTL_in.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
- `TRAVEL tests/test_dtl/debug_output/0001.DRIFT.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
- `TRAVEL tests/test_dtl/debug_output/0002.CAVITY.txt`: - FATAL: ERROR COUNTING ARGS ON CARD   1
