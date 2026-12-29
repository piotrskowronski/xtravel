"""Decks of the M1 single-element tests, shared by tests/ and tools/ (plain newlines;
xtravel.reference.validate.write_deck adds CRLF and SENTINEL)."""


def quad(b_kg, length=0.045, aper_cm=100):
    return f'5 {length} {b_kg} {aper_cm} 0 0 0 0 "quad";'


DRIFT = {
    "ns1": ("drift 0.5 m, NS = 1", '23 1;\n3 0.5 "drift";'),
    "ns4": ("drift 0.5 m, NS = 4", '23 4;\n3 0.5 "drift";'),
    "chain": ("4 drifts (0.1, 0.37, 1.234, 0.0071 m), NS = 1 (default), 4, 4, 3, output card between",
              '3 0.1 "d1";\n23 4;\n3 0.37 "d2";\n34 1 \'RMSOut.xls\';\n3 1.234 "d3";\n23 3;\n'
              '3 0.0071 "d4";'),
}

QUAD = {
    "qpos_ns1": ("quad 45 mm, +31.4 T/m, NS = 1", "23 1;\n" + quad(313.752)),
    "qpos_ns4": ("quad 45 mm, +31.4 T/m, NS = 4", "23 4;\n" + quad(313.752)),
    "qneg_ns1": ("quad 45 mm, -53.1 T/m, NS = 1", "23 1;\n" + quad(-530.998)),
    "qneg_ns4": ("quad 45 mm, -53.1 T/m, NS = 4", "23 4;\n" + quad(-530.998)),
    "qweak": ("weak quad 1e-4 T/m (FOCUS Taylor branch, |K2| < 0.001), NS = 4",
              "23 4;\n" + quad(0.001)),
    "qzero": ("quad with zero field (FOCUS K2 = 0 branch), NS = 2", "23 2;\n" + quad(0)),
    "cell": ("drift-quad-drift-quad-drift-quad, first DTL cells without cavities, NS = 4, then 1",
             '23 4;\n3 0.034315 "d1";\n' + quad(313.752) + '\n3 0.01223 "d2";\n'
             + quad(-530.998) + '\n23 1;\n3 0.0128 "d3";\n' + quad(527.564)),
}


# M1 1c: aperture (cards 13, 15). Values as xtravel.beams.APERTURE_CM; boundary beam
# xtravel.beams.aperture_beam. Card 13: word 2 on/off, word 3 keep (else one element only).
APERTURE = {
    "circ_once": ("circle r = 2.5 mm, one-shot (13 1): applies to the first drift only",
                  '13 1;\n15 0.25;\n3 0.1 "d1";\n3 0.6 "d2";'),
    "circ_keep": ("circle r = 2.5 mm kept (13 1 1) through drift-quad-drift, NS = 4",
                  '23 4;\n13 1 1;\n15 0.25;\n3 0.1 "d1";\n' + quad(-530.998) + '\n3 0.4 "d2";'),
    "ellipse": ("ellipse a = 3 mm, b = 2 mm kept, quad between drifts",
                '13 1 1;\n15 0 0.3 0.2;\n3 0.1 "d1";\n' + quad(313.752) + '\n3 0.4 "d2";'),
    "hyperbola": ("hyperbola c = 2 mm (lost if abs(x*y) > c^2/2) kept, two drifts",
                  '13 1 1;\n15 0 0 0 0.2;\n3 0.1 "d1";\n3 0.3 "d2";'),
    "slits": ("slits w = 1.5 mm, h = 1 mm kept, two drifts",
              '13 1 1;\n15 0 0 0 0 0.15 0.1;\n3 0.1 "d1";\n3 0.3 "d2";'),
    "all": ("all shapes at once kept, drift-quad-drift",
            '13 1 1;\n15 0.25 0.3 0.2 0.2 0.15 0.1;\n3 0.05 "d1";\n' + quad(313.752)
            + '\n3 0.2 "d2";'),
    "switching": ("on, redefined, off and on again: 15 after 13, 13 0, 15 replacing 15, "
                  "13 without keep",
                  '15 0.25;\n13 1 1;\n3 0.1 "d1";\n15 0 0 0 0 0.15;\n3 0.1 "d2";\n13 0;\n'
                  '3 0.5 "d3";\n13 1;\n15 0.2;\n3 0.1 "d4";\n3 0.5 "d5";'),
    "no_shape": ("aperture on without any card 15: no effect", '13 1 1;\n3 0.5 "d1";'),
}


def cav(mv, deg, harm=1, e0ltp=-8.55058179645806E-02, label="cav"):
    return f'22 {mv} {deg} {harm} {e0ltp} "{label}";'


# first DTL cells (tests/dtl/DTL.txt, cards 9-20), cavities with their E0LT'
_DTL_CELLS = ('23 4;\n3 0.034315 "d1";\n21 1;\n' + cav(-0.160165, -35, label="c1")
              + '\n3 0.012095 "d2";\n' + quad(313.752) + '\n3 0.01223 "d3";\n'
              + cav(-0.164987, -34.7, 1, -8.54262832460478E-02, "c2")
              + '\n3 0.01284 "d4";\n' + quad(503.308) + '\n3 0.012955 "d5";\n'
              + cav(-0.169952, -34.4, 1, -8.51980755626359E-02, "c3")
              + '\n3 0.013545 "d6";\n' + quad(-530.998) + '\n3 0.013735 "d7";\n'
              + cav(-0.174753, -34.1, 1, -8.53073809763169E-02, "c4"))

# M1 1d: buncher cavity (card 22) without RF phase tracking: phase = HARM*phi + DPHI.
CAVITY = {
    "dtl_gap": ("first DTL gap (-0.16 MV, -35 deg, h = 1)", cav(-0.160165, -35)),
    "harm2": ("h = 2, +0.4 MV, +60 deg", cav(0.4, 60, 2)),
    "chain": ("drift-gap-drift-gap-drift, NS = 3 (P0 changes between drifts)",
              '23 3;\n3 0.05 "d1";\n' + cav(-0.160165, -35, label="c1") + '\n3 0.04 "d2";\n'
              + cav(-0.3, -20, label="c2") + '\n3 0.05 "d3";'),
    "stopping": ("+5 MV at -60 deg: the reference keeps 0.5 MeV, particles near the crest stop "
                 "(WF <= 0) and are lost",
                 cav(5.0, -60) + '\n3 0.01 "d";\n' + cav(-0.1, -30, label="c2")),
    "reference_stopped": ("+3.02 MV at 0 deg: the reference stops too, NEWGAMMA0 < 1, P0 = NaN "
                          "(SQRT of a negative number): NaN propagates identically",
                          cav(3.02, 0) + '\n3 0.01 "d";'),
    "aperture_consumed": ("one-shot aperture (13 1) before a gap: the gap applies no aperture "
                          "but switches it off, so the drift after is not limited",
                          '13 1;\n15 0.1;\n' + cav(-0.160165, -35) + '\n3 0.3 "d";'),
}

# M1 1e: RF phase tracking (card 21): RFPHI advanced by drifts and quadrupoles (RFPHASE),
# corrected in each gap with WC and E0LT'.
RFPHASE = {
    "first_gap": ("21 1 then a gap: RFPHI = DPHI", '21 1;\n' + cav(-0.160165, -35)),
    "dtl_cells": ("first 4 DTL gaps with drifts and quadrupoles, as in DTL.txt", _DTL_CELLS),
    "long_drift_wrap": ("0.3 m drift between gaps: RFPHI wraps (INT(RFPHI/2pi) /= 0)",
                        '21 1;\n' + cav(-0.160165, -35, label="c1") + '\n23 2;\n3 0.3 "d";\n'
                        + cav(-0.164987, -34.7, 1, -8.54262832460478E-02, "c2")),
    "drift_before_first": ("drift between 21 and the first gap: RFPHI /= 0 there, so DPHI is "
                           "never used (Q11)",
                           '21 1;\n3 0.02 "d0";\n' + cav(-0.160165, -35, label="c1")
                           + '\n3 0.05 "d1";\n' + cav(-0.164987, -34.7, label="c2")),
    "coupler": ("card 16 (RF phase coupler, +180 deg) between two gaps, as in the CCDTL; then 21 0 "
                "and card 16 again (no effect without RF phase tracking)",
                '21 1;\n' + cav(-0.160165, -35, label="c1") + '\n3 0.05 "d1";\n16 180;\n'
                + cav(-0.164987, -34.7, label="c2") + '\n21 0;\n16 90;\n3 0.05 "d2";\n'
                + cav(-0.2, -30, label="c3")),
    "output_cards": ("beam output cards 36-39 (XLS, DAT, DST, TXT) between elements: no beam effect",
                     '21 1;\n' + cav(-0.160165, -35, label="c1") + "\n36 'b.xls';\n37 'b.dat';\n"
                     + "38 'b.dst';\n39 'b.txt';\n" + '3 0.05 "d1";\n'
                     + cav(-0.164987, -34.7, label="c2")),
    "rfph2_then_off": ("21 2 (two periods per cell), then 21 0: back to DPHI",
                       '21 2;\n' + cav(-0.160165, -35, label="c1") + '\n3 0.1 "d1";\n'
                       + cav(-0.2, -30, label="c2") + '\n21 0;\n3 0.05 "d2";\n'
                       + cav(-0.2, -25, label="c3")),
}


# M1 1f/1g: space charge (card 24, rings of charge) in drifts and quadrupoles. Card 24 words:
# current [mA], DR [cm], DZ [cm], NMAXR, NMAXZ, adjacent bunches, BOX, DT adjacent [ms], DC.
SC_DTL = "24 62.44 0 0 0 0 0 0 0 0;"           # as DTL.txt: dynamic mesh (DR = DZ = 0)
SC_FIXED = "24 62.44 0.05 0.5 10 20 0 0 0 0;"  # mesh on the card: CHECKMESH replaces it (Q15)

SPACECHARGE_DRIFT = {
    "dyn_ns1": ("drift 0.1 m, SC as DTL.txt (dynamic mesh), NS = 1",
                SC_DTL + '\n23 1;\n3 0.1 "d";'),
    "dyn_ns4": ("drift 0.1 m, SC dynamic mesh, NS = 4", SC_DTL + '\n23 4;\n3 0.1 "d";'),
    "fixed_ns1": ("drift 0.1 m, SC mesh on the card (DR 0.5 mm, DZ 5 mm), NS = 1",
                  SC_FIXED + '\n23 1;\n3 0.1 "d";'),
    "fixed_ns4": ("drift 0.1 m, SC mesh on the card, NS = 4", SC_FIXED + '\n23 4;\n3 0.1 "d";'),
    "box_bunches": ("BOX integration (GAUS), 2 adjacent bunches each side at 1/FREQ, mesh 8 x 16, NS = 2",
                    '24 62.44 0 0 8 16 2 1 0 0;\n23 2;\n3 0.1 "d";'),
    "dc": ("DC beam (transverse kick only), 3 adjacent bunches at 5 ns, NS = 2",
           '24 62.44 0 0 0 0 3 0 0.000005 1;\n23 2;\n3 0.1 "d";'),
    "stopping": ("100 A: the longitudinal impulse stops particles (W + CEN <= 0, KILLPARTICLE)",
                 '24 100000 0 0 0 0 0 0 0 0;\n23 2;\n3 0.1 "d";'),
    "off_again": ("SC on, drift, card 24 with zero current (off), drift",
                  SC_DTL + '\n23 2;\n3 0.05 "d1";\n24 0;\n3 0.05 "d2";'),
}

SPACECHARGE_QUAD = {
    "dyn_ns1": ("quad 45 mm +31.4 T/m, SC dynamic mesh, NS = 1",
                SC_DTL + "\n23 1;\n" + quad(313.752)),
    "dyn_ns4": ("quad, SC dynamic mesh, NS = 4", SC_DTL + "\n23 4;\n" + quad(313.752)),
    "fixed_ns1": ("quad, SC mesh on the card, NS = 1", SC_FIXED + "\n23 1;\n" + quad(313.752)),
    "fixed_ns4": ("quad, SC mesh on the card, NS = 4", SC_FIXED + "\n23 4;\n" + quad(-530.998)),
    "cells": ("first 4 DTL cells with SC (drifts, quadrupoles, gaps: P0 changes, mesh rebuilt)",
              SC_DTL + "\n" + _DTL_CELLS),
}

# 1h: beam rotation (card 20, xt.SRotation with TRAVEL's cos/sin). Slits (15 word 5/6) are not
# rotation-symmetric, so the losses show whether rotation and aperture are applied in order.
_SLITS = "15 0 0 0 0 0.15 0.1;"
ROTATION = {
    "rot90": ("20 90 (as in the LINAC4 MEBT), then a drift", '20 90 "rot";\n3 0.1 "d1";'),
    "rot_generic": ("20 37.5, quadrupole, drift, 20 -37.5 (rotate back)",
                    '20 37.5;\n' + quad(313.752) + '\n3 0.2 "d1";\n20 -37.5;'),
    "rot_keep_aperture": ("slits kept (13 1 1) through drift, 20 90, drift: no aperture at the "
                          "rotation itself, losses after it keep NELM of the drift",
                          '13 1 1;\n' + _SLITS + '\n3 0.05 "d1";\n20 90;\n3 0.1 "d2";'),
    "rot_once_aperture": ("one-shot aperture (13 1) followed by 20 90: the rotation is a physical "
                          "card and uses up CAP without applying it (Q13); the drift after it has "
                          "no aperture",
                          '13 1;\n' + _SLITS + '\n20 90;\n3 0.1 "d1";'),
    "rot_sc": ("space charge (62.44 mA, NS = 4), drift, 20 90, drift: SC mesh and WC after "
               "the rotation", SC_DTL + '\n23 4;\n3 0.05 "d1";\n20 90;\n3 0.05 "d2";'),
}


def uses_sc(body: str) -> bool:
    """The deck has a card 24 (space-charge snapshots are dumped and compared)."""
    import re
    return re.search(r"(^|\n)\s*24 ", body) is not None

# 1i: bends (card 4, exact-geometry branch, fringes, card 17), shift (card 7), NS = 0, cards 32
# and 70. The test beams are at 3 MeV (P0 = 0.075 GeV/c): fields are the transfer line's scaled
# by 0.0750/0.5725, so radius and angles are as in L4T (MBH: 23 deg, faces 11.667 deg).
_MBH = '4 0.876041 -1.16288 0 0 2.5 1 11.667 0 1 11.667 0 2.8 0.45 "MBH";'
_MBV = '4 0.872317 -0.72429 0 0 2.5 1 7.237 0 1 7.237 0 0 0.45 "MBV";'
BEND = {
    "mbh_sec": ("L4T.MBH (23 deg, faces 11.667 deg) with second order (17 1), NS = 3",
                '23 3;\n17 1;\n' + _MBH + '\n17 0;\n3 0.2 "d1";'),
    "mbh_first_order": ("the same bend without card 17: fringes leave the beam unchanged (Q21)",
                        '23 3;\n' + _MBH + '\n3 0.2 "d1";'),
    "sec_then_first": ("a second-order bend, then one without card 17 (no-op fringes, Q21; no state kept "
                       "between fringe calls)", '23 2;\n17 1;\n' + _MBH + '\n17 0;\n3 0.1 "d1";\n'
                       + _MBH.replace('"MBH"', '"MBH2"') + '\n3 0.1 "d2";'),
    "mbv_rotated": ("vertical bend as in L4T: 20 -90, bend, 20 90",
                    '23 3;\n20 -90;\n17 1;\n' + _MBV + '\n17 0;\n20 90;\n3 0.2 "d1";'),
    "curved_faces": ("entrance and exit faces curved (1/R = 0.05 and -0.03 1/cm), opposite field, "
                     "second order", '23 2;\n17 1;\n4 0.6 1.0 0 0 3.5 1 -10 0.05 1 15 -0.03 0.5 0.3 "B";'
                     '\n17 0;'),
    "no_fringe_words": ("bend with five words only (no fringe: LAY(2) defaults to 0.5)",
                        '23 4;\n4 0.5 -0.8 0 0;\n3 0.1 "d1";'),
    "field_free": ("bend with B = 0 (tracked as drifts) and fringe flags on", 
                   '23 2;\n17 1;\n4 0.5 0 0 0 2.5 1 10 0 1 10 0 0.5 0.45 "B0";\n17 0;'),
    "strong": ("strong bend (110 deg) and slits kept: large angles, losses at the apertures",
               '13 1 1;\n15 0 0 0 0 1.5 1.0;\n23 6;\n17 1;\n4 0.5 -5.0 0 0 2.5 1 20 0 1 20 0 0.5 0.45 "S";\n17 0;'),
    "shift": ("card 7 with all six words, then a drift", '7 0.1 0.5 -0.2 1 3 0.2 "s";\n3 0.1 "d1";'),
    "markers_ns0": ("zero shifts as markers, kept aperture, NS = 0 before zero-length drifts, "
                    "cards 32 and 70", "32 1 'ref.xls';\n13 1 1;\n15 0.4;\n23 2;\n3 0.3 \"d1\";\n"
                    '7 0 0 0 0 0 0 "m1";\n23 0;\n3 0 "d0";\n7 0 0 0 0 0 0 "m2";\n23 2;\n3 0.3 "d2";\n'
                    "70 'acc.dat';"),
    "bend_sc": ("space charge (62.44 mA) through an L4T.MBH with NS = 4, kept slits: SC between "
                "the half steps of the bend, two RMSOUTPUT rows inside card 4",
                SC_DTL + '\n13 1 1;\n15 0 0 0 0 2.5 2.0;\n23 4;\n3 0.1 "d1";\n17 1;\n' + _MBH
                + '\n17 0;\n3 0.1 "d2";'),
}


# M6 6a: RF frequency change (card 2): phases scaled by NEWFREQ / FREQ, FREQ, WAVEL, TWOPIFREQ, HE1
# changed for everything after it; ISPHYSICAL (OPTIONS block), no ADDPHYSICAL.
RFFREQ = {
    "drifts": ("drift, 2 704.4 MHz, drift (TWOPIFREQ of the second drift doubled)",
               '23 2;\n3 0.1 "d1";\n2 704.4;\n3 0.1 "d2";'),
    "gap_after": ("gap, 2 704.4 MHz, drift, gap (WAVEL halved in the second gap)",
                  cav(-0.160165, -35, label="c1") + '\n2 704.4;\n3 0.05 "d";\n'
                  + cav(-0.3, -20, label="c2")),
    "rfphase": ("21 1, gap, quad, 2 704.4 MHz, drift, gap: RFPHASE with the new FREQ",
                '23 2;\n21 1;\n' + cav(-0.160165, -35, label="c1") + '\n' + quad(313.752)
                + '\n2 704.4;\n3 0.02 "d";\n' + cav(-0.164987, -34.7, label="c2")),
    "zero": ("2 0: no frequency change, OPTIONS block only", '3 0.1 "d1";\n2 0;\n3 0.1 "d2";'),
    "duty_back": ("2 176.1 MHz with duty cycle 5 %, drift, 2 352.2, drift",
                  '3 0.05 "d1";\n2 176.1 5;\n3 0.05 "d2";\n2 352.2;\n3 0.05 "d3";'),
    "sc": ("space charge (dynamic mesh), drift, 2 704.4 MHz (CHECKMESH), drift",
           SC_DTL + '\n23 2;\n3 0.05 "d1";\n2 704.4;\n3 0.05 "d2";'),
}


# M6 6b: beam scale (card 8): CORD(1:6) *= factors, alive particles; ADDPHYSICAL, ISPHYSICAL.
SCALE = {
    "itl_dp": ("8 1 1 1 1 1 0.2 (momentum spread x 0.2, as the LINAC3 ITL argon deck), drift",
               '8 1 1 1 1 1 0.2;\n3 0.1 "d";'),
    "emittance": ("8 1.1 1.1 1.1 1.1 1 1 (transverse emittance x 1.21), drift, quad",
                  '8 1.1 1.1 1.1 1.1 1 1;\n3 0.05 "d";\n' + quad(313.752)),
    "all_and_gap": ("all six factors /= 1 (one negative), then a gap", '8 0.9 1.3 -1.2 0.7 1.5 2.0;\n'
                    + cav(-0.160165, -35)),
    "short_card": ("8 1.2 1.2 1 1 1 1, drift, 8 with all factors 1 (no change), drift",
                   '8 1.2 1.2 1 1 1 1;\n3 0.05 "d1";\n8 1 1 1 1 1 1;\n3 0.05 "d2";'),
}

# M6 6c: slit (card 6) without random addition: lost if (c1/h1)^2 + (c2/h2)^2 > 1.
SLIT = {
    "x": ("slit in x, half opening 1 mm (6 1 0.1 0 0)", '6 1 0.1 0 0;\n3 0.1 "d";'),
    "y_only": ("slit in y only, first code 0 (6 0 0 3 0.08)", '6 0 0 3 0.08;\n3 0.1 "d";'),
    "xp": ("slit in x', 1.5 mrad (6 2 1.5 0 0)", '6 2 1.5 0 0;\n3 0.1 "d";'),
    "ellipse_x_xp": ("ellipse in (x, x'): 1.2 mm, 2 mrad", '6 1 0.12 2 2;\n3 0.1 "d";'),
    "phase_dp": ("ellipse in (phase, dp): 20 deg, 0.5 %", '6 5 20 6 0.5;\n3 0.1 "d";'),
    "itl": ("as the ITL deck: 6 1 2.5 3 100 (x 25 mm, y 1 m), between drifts",
            '3 0.1 "d1";\n6 1 0.25 3 100;\n3 0.1 "d2";'),
    "zero_opening": ("6 1 0 0 0 (half opening 0: no cut)", '6 1 0 0 0;\n3 0.1 "d";'),
}


# M6 6d: select 2D (card 30): emittance ellipse cut; plane < 0 kills, plane > 0 only counts.
SELECT2D = {
    "x_kill": ("(x, x') ellipse, alpha 0.5, beta 2 m, eps 4 mm mrad, kill", '30 -1 0.5 2 4e-6;\n3 0.1 "d";'),
    "y_kill": ("(y, y') ellipse, alpha -1.2, beta 0.8 m, eps 3 mm mrad, kill",
               '30 -2 -1.2 0.8 3e-6;\n3 0.1 "d";'),
    "long_kill": ("(phase, W) ellipse around the averages, kill", '30 -3 0.3 200 2e-4;\n3 0.1 "d";'),
    "count_only": ("plane +1: particles outside are only counted", '30 1 0.5 2 1e-6;\n3 0.1 "d";'),
    "neg_eps": ("negative emittance: error, nothing done", '30 -1 0.5 2 -1e-6;\n3 0.1 "d";'),
    "after_gap": ("gap, then the longitudinal cut", cav(-0.160165, -35) + '\n30 -3 0 300 1e-4;\n3 0.1 "d";'),
}


# M6 6e: linac flag (card 29): HE1 = 0 or -2 pi FREQ / c; read by the bend body (not drifts, Q26).
LINACFLAG = {
    "off_bend": ("29 0, then a bend with second order: no HE1 phase term in the bend",
                 '29 0;\n23 3;\n17 1;\n' + _MBH + '\n17 0;\n3 0.2 "d1";'),
    "off_on_bend": ("29 0, drift, 29 1, bend: HE1 restored",
                    '29 0;\n3 0.2 "d0";\n29 1;\n23 3;\n17 1;\n' + _MBH + '\n17 0;\n3 0.2 "d1";'),
    "off_freq_bend": ("29 0, then card 2 (new FREQ resets HE1), bend",
                      '29 0;\n2 704.4;\n23 3;\n17 1;\n' + _MBH + '\n17 0;\n3 0.2 "d1";'),
    "off_drift_quad": ("29 0 before a drift and a quad: no effect (they use TWOPIFREQ)",
                       '29 0;\n3 0.2 "d0";\n' + quad(313.752)),
}


# M6 6f: filter (card 82): window in one coordinate (internal units: m, rad, GeV), once or continuous.
FILTER = {
    "x_once": ("x in [-1 mm, 0.5 mm], once", '82 1 -0.001 0.0005 0;\n3 0.1 "d";'),
    "xp_inside": ("plane -2: x' inside [-1, 1] mrad lost", '82 -2 -0.001 0.001 0;\n3 0.1 "d";'),
    "phase_swapped": ("phase in [0.3, -0.3] rad (bounds swapped)", '82 5 0.3 -0.3 0;\n3 0.1 "d";'),
    "energy": ("kinetic energy window [2.99, 3.01] MeV", '82 6 0.00299 0.00301 0;\n3 0.1 "d";'),
    "mass_charge": ("mass window [0.9, 1.0] GeV and charge window [-2, 2]",
                    '82 7 0.9 1.0 0;\n82 8 -2 2 0;\n3 0.1 "d";'),
    "continuous": ("continuous x filter (word 5 = 1) through a drift, a quad and a gap, then off",
                   '82 1 -0.0015 0.0015 1;\n3 0.1 "d1";\n' + quad(313.752) + '\n'
                   + cav(-0.160165, -35) + '\n82 1 -1 1 0;\n3 0.3 "d2";'),
    "continuous_y_sc": ("continuous y filter with space charge in a drift",
                        '82 3 -0.0012 0.0012 1;\n' + SC_DTL + '\n23 3;\n3 0.2 "d";'),
}


# M6 6g: select ND (card 28) and sigma matrix entries (card 88). DTL beam: x alpha 3.69, beta 0.482,
# y alpha -1.16, beta 0.379, (phase, W) alpha -0.01, beta 5220 rad/GeV; total emittance = 5 rms.
SELECTND = {
    "x2d": ("type 1, N = -2: (x, x') at 1.2e-5 m rad", '28 1 -2 3.69 0.482 1.2e-5 0 0 0 0 0 0;\n3 0.1 "d";'),
    "xy4d": ("type 1, N = -4: (x, x', y, y')",
             '28 1 -4 3.69 0.482 1.5e-5 -1.16 0.379 1.4e-5 0 0 0;\n3 0.1 "d";'),
    "full6d": ("type 1, N = -6, the phase centred on 0 (Q25)",
               '28 1 -6 3.69 0.482 1.8e-5 -1.16 0.379 1.6e-5 -0.01 5220 1.2e-5;\n3 0.1 "d";'),
    "type3": ("type 3: each plane in turn (N = 2), ADJOURNINDX between",
              '28 3 -1 3.69 0.482 1.2e-5 -1.16 0.379 1.2e-5 -0.01 5220 1e-5;\n3 0.1 "d";'),
    "count_only": ("N = +4: only counted", '28 1 4 3.69 0.482 1.5e-5 -1.16 0.379 1.4e-5 0 0 0;\n3 0.1 "d";'),
    "missing_plane": ("N = -4 with one plane (emittance 0 in y): SELECT SKIPPED",
                      '28 1 -4 3.69 0.482 1.5e-5 -1.16 0.379 0 0 0 0;\n3 0.1 "d";'),
    "extra_planes": ("N = -2 with two planes: the first is used",
                     '28 1 -2 3.69 0.482 1.2e-5 -1.16 0.379 1.4e-5 0 0 0;\n3 0.1 "d";'),
    "sigma": ("type 2: sigma matrix from card 88 (x plane), E4D 1.2e-5",
              '88 1 1.7585e-6;\n88 2 -1.344e-5;\n88 3 1.1029e-4;\n28 2 -2 1.2e-5;\n3 0.1 "d";'),
}

# M6 6h: solenoid (card 19, SOLO): focusing matrix + rotation by K L per half step, K = B q / (2 p).
# H- beams (charge -1): B > 0 gives K L < 0, the two-term series branch at any |K L| (Q30);
# B < 0 gives K L > 0, the exact branch. x' = y' = 0 particles (handpicked) hit DT1 = 0 (Q31).
def sol(b_kg, length=0.2, label="sol"):
    return f'19 {length} {b_kg} "{label}";'


SOLENOID = {
    "pos_ns1": ("solenoid 0.2 m, +1 T, NS = 1 (K L < 0 for H-: series branch, Q30)", "23 1;\n" + sol(10)),
    "neg_ns1": ("solenoid 0.2 m, -1 T, NS = 1 (K L > 0: exact branch)", "23 1;\n" + sol(-10)),
    "neg_ns4": ("solenoid 0.2 m, -1 T, NS = 4", "23 4;\n" + sol(-10)),
    "strong": ("solenoid 0.5 m, -3 T, NS = 2 (K L ~ 1.5 per half step)", "23 2;\n" + sol(-30, 0.5)),
    "weak": ("solenoid 0.2 m, -5 mT, NS = 1 (K L < 0.01: series branch, legitimately)",
             "23 1;\n" + sol(-0.05)),
    "zero": ("solenoid with zero field (drift branch of SOLO), NS = 3", "23 3;\n" + sol(0)),
    "chain": ("drift, solenoid +, quad, solenoid -, drift; NS = 4", '23 4;\n3 0.05 "d1";\n' + sol(4)
              + "\n" + quad(313.752) + "\n" + sol(-4, 0.15, "sol2") + '\n3 0.05 "d2";'),
    "aperture": ("aperture (circle 2.5 mm) around a solenoid", "13 1;\n15 0.25;\n23 2;\n" + sol(-10)),
    "sc": ("space charge (DTL card 24) in a solenoid between drifts, NS = 4",
           "23 4;\n" + "24 62.44 0 0 0 0 0 0 0 0;" + '\n3 0.05 "d1";\n' + sol(-10)
           + '\n3 0.05 "d2";'),
    "rfphase": ("RF phase tracking: card 21, solenoid (RFPHASE inside), gap", "23 2;\n21 1;\n"
                + sol(-10) + "\n" + cav(-0.160165, -35)),
}

# M6 6i: repeat (9), reference particle (12), centre (96), longitudinal folding (98), voltage
# multiplier (99). DTL beam: H-, mass 0.939 GeV, P0 0.0751353 GeV/c (3.0012 MeV), PHI0 1.17e-8 rad.
SMALL = {
    "ref_p0": ("card 12 with all words, new P0 from the momentum word, phase 0, then a drift",
               '12 0 0 0 0 0 0.0752 0 -1 0.939 "ref";\n3 0.1 "d";'),
    "ref_energy": ("card 12: P0 from the kinetic energy word (3.1 MeV), phase 5 deg, then a gap "
                   "(global MASS, CHARGE) and a drift",
                   '12 0.1 0.2 0 0 5 0 0.0031 -1 0.939 "ref";\n' + cav(-0.160165, -35)
                   + '\n3 0.1 "d";'),
    "ref_charge": ("card 12 with charge -2: the gap gains twice the energy (global CHARGE)",
                   '12 0 0 0 0 0 0.0751 0 -2 0.939 "ref";\n' + cav(-0.160165, -35) + '\n3 0.1 "d";'),
    "ref_short": ("card 12 with 7 words: CHARGE = MASS = 0 (Q33), then a drift",
                  '12 0 0 0 0 0 0.075;\n3 0.1 "d";'),
    "centre_all": ("card 7 offsets, then card 96 centres x, x', y, y', phase", '7 0.1 0.5 -0.2 1 3 0 "s";\n'
                   '96 1 1 1 1 1 "c";\n3 0.1 "d";'),
    "centre_xy": ("card 96 centres x and y only, after a quadrupole", quad(313.752)
                  + '\n96 1 0 1 0 0 "c";\n3 0.1 "d";'),
    "fold": ("phases x 50 (card 8), folding on (98 1) through a drift, off, drift",
             '8 1 1 1 1 50 1 "s";\n98 1;\n3 0.1 "d1";\n98 0;\n3 0.1 "d2";'),
    "fold_rf": ("folding with RF phase tracking: 21 1, phases x 20, 98 1, gap, drift, gap",
                '21 1;\n8 1 1 1 1 20 1 "s";\n98 1;\n' + cav(-0.160165, -35, label="c1")
                + '\n3 0.05 "d";\n' + cav(-0.160165, -35, label="c2")),
    "multvolt": ("card 99: voltages x 2 for one gap, then off", '21 1;\n99 1 2;\n'
                 + cav(-0.08, -35, label="c1") + '\n3 0.05 "d";\n99 0 2;\n'
                 + cav(-0.160165, -35, label="c2")),
    "repeat": ("card 9: drift + quadrupole repeated 3 times", '9 3;\n3 0.05 "d";\n' + quad(313.752)
               + '\n9 0;'),
    "repeat_nested": ("nested repeats: 2 x (drift, 3 x (quadrupole, drift))", '9 2;\n3 0.02 "d1";\n9 3;\n'
                      + quad(313.752) + '\n3 0.01 "d2";\n9 0;\n9 0;'),
    "repeat_sc": ("space charge (DTL card 24) in a repeated drift, NS = 2",
                  SC_DTL + '\n23 2;\n9 2;\n3 0.05 "d";\n9 0;'),
    "repeat_filter": ("continuous x filter on through a repeat block (card 9 is ISPHYSICAL)",
                      '82 1 -0.0015 0.0015 1;\n9 2;\n3 0.1 "d";\n9 0;\n82 1 -1 1 0;'),
}

# M6 6j: arbitrary matrix (card 14): one row per card, deck units (cm, mrad, cm, mrad, % (phase,
# sic), %); second order with card 17 and all 30 words (word 9 is not read). Consecutive rows share one RAY2 (Q36).
_T21 = " ".join(f"{0.01 * (k % 5 - 2):g}" for k in range(21))
MATRIX = {
    "row1": ("x = x + 0.5 x' (a drift in one row), then a drift", '14 1 0.5 0 0 0 0 1 "r1";\n3 0.1 "d";'),
    "row2": ("x' = -2 x + x' (a thin lens), drift", '14 -2 1 0 0 0 0 2 "r2";\n3 0.1 "d";'),
    "row5": ("phase = phase + 0.2 dp (the phase row)", '14 0 0 0 0 1 0.2 5 "r5";\n3 0.1 "d";'),
    "isolated": ("rows 1 and 3, a drift between: each card alone", '14 1 0.5 0 0 0 0 1 "r1";\n3 0.1 "d1";\n'
                 '14 0 0 1 0.5 0 0 3 "r3";\n3 0.1 "d2";'),
    "chain": ("six consecutive rows (Q36: RAY2 shared by the particles)",
              "\n".join(f'14 {" ".join("1" if j == i else ("0.1" if j == (i + 1) % 6 else "0") for j in range(6))} '
                        f'{i + 1} "r{i + 1}";' for i in range(6)) + '\n3 0.1 "d";'),
    "chain_output": ("two rows with an output card between (NEXTYPE skips non-physical cards)",
                     '14 1 0.5 0 0 0 0 1 "r1";\n33 1 \'avg.xls\';\n14 0 0 1 0.5 0 0 3 "r3";\n3 0.1 "d";'),
    "second_order": ("row 1 with 21 second-order terms, card 17 on", '17 1;\n14 1 0.5 0 0 0 0 1 0 '
                     + _T21 + ' "r1";\n17 0;\n3 0.1 "d";'),
    "second_order_off": ("the same card without card 17: second order ignored",
                         '14 1 0.5 0 0 0 0 1 0 ' + _T21 + ' "r1";\n3 0.1 "d";'),
}

# M6 6k: sextupole (card 18, SEXT: a drift unless card 17 is on, Q37) and octupole (card 26, OCTUP).
def sext(b_kg, length=0.1, aper_cm=2.0, label="sx"):
    return f'18 {length} {b_kg} {aper_cm} "{label}";'


def octu(b_kg, length=0.1, aper_cm=2.0, label="oc"):
    return f'26 {length} {b_kg} {aper_cm} "{label}";'


MULTIPOLE = {
    "sext_first_order": ("sextupole 0.1 m, 5 kG at 2 cm, NS = 2, no card 17: a drift (Q37)",
                         "23 2;\n" + sext(5)),
    "sext_ns1": ("sextupole, card 17 on, NS = 1", "23 1;\n17 1;\n" + sext(5) + "\n17 0;"),
    "sext_ns4": ("sextupole, card 17 on, NS = 4 (kick per half step, Q37)", "23 4;\n17 1;\n" + sext(5)
                 + "\n17 0;"),
    "sext_neg": ("sextupole -8 kG, card 17 on, NS = 3", "23 3;\n17 1;\n" + sext(-8) + "\n17 0;"),
    "sext_zero_aperture": ("sextupole with aperture 0: a drift (RayRun)", "17 1;\n" + sext(5, aper_cm=0)
                           + "\n17 0;"),
    "sext_sc": ("space charge (DTL card 24) in a sextupole between drifts, card 17 on, NS = 4",
                SC_DTL + '\n23 4;\n17 1;\n3 0.05 "d1";\n' + sext(5) + '\n3 0.05 "d2";\n17 0;'),
    "sext_rfphase": ("RF phase tracking through a sextupole: 21 1, sextupole, gap",
                     "23 2;\n21 1;\n17 1;\n" + sext(5) + "\n17 0;\n" + cav(-0.160165, -35)),
    "oct_ns1": ("octupole 0.1 m, 5 kG at 2 cm, NS = 1", "23 1;\n" + octu(5)),
    "oct_ns4": ("octupole, NS = 4", "23 4;\n" + octu(5)),
    "oct_strong": ("octupole -20 kG at 1 cm, 0.3 m, NS = 3", "23 3;\n" + octu(-20, 0.3, 1.0)),
    "oct_aperture": ("aperture (circle 2.5 mm) around an octupole", "13 1;\n15 0.25;\n23 2;\n" + octu(5)),
    "oct_sc": ("space charge in an octupole, NS = 4", SC_DTL + '\n23 4;\n' + octu(5) + '\n3 0.05 "d";'),
}

# M6 6l: quadrupole fringe fields (card 5 words 5-8, QUADFRINGE), card 25 (MULTIABERRATIONS, THIRD).
def fquad(b_kg=3.0, length=0.1, aper_cm=2.0, entry=0, n_in=0, exit_=0, n_out=0, label="fq"):
    return f'5 {length} {b_kg} {aper_cm} {entry} {n_in} {exit_} {n_out} "{label}";'


FRINGE = {
    "fr_entry": ("entrance fringe (N2 = 4), 0.1 m, 3 kG at 2 cm, NS = 2",
                 "23 2;\n" + fquad(entry=1, n_in=4)),
    "fr_exit": ("exit fringe (N2 = 3), defocusing", "23 2;\n" + fquad(-3.0, exit_=1, n_out=3)),
    "fr_both": ("both fringes (4, 2), NS = 3", "23 3;\n" + fquad(entry=1, n_in=4, exit_=1, n_out=2)),
    "fr_third": ("both fringes with third-order terms (card 25 NM = 0, THIRD on)",
                 "23 2;\n25 0 0 1;\n" + fquad(5.0, entry=1, n_in=4, exit_=1, n_out=4)),
    "fr_third_odd": ("third order, N2 = 3 and 1 (the IS == N2 test, Q39)",
                     "23 1;\n25 0 0 1;\n" + fquad(-5.0, entry=1, n_in=3, exit_=1, n_out=1)),
    "fr_drifts": ("drift - quadrupole with both fringes - drift: the drifts lose one PAPER each",
                  '23 2;\n3 0.1 "d1";\n' + fquad(entry=1, n_in=4, exit_=1, n_out=4) + '\n3 0.1 "d2";'),
    "fr_stale": ("EXFRNG kept from an earlier quadrupole shortens the drift after a plain one (Q39)",
                 '23 2;\n' + fquad(exit_=1, n_out=2) + '\n3 0.1 "d1";\n' + fquad(-3.0)
                 + '\n3 0.1 "d2";'),
    "fr_sc": ("space charge in the fringes and the body, NS = 2",
              SC_DTL + "\n23 2;\n" + fquad(entry=1, n_in=4, exit_=1, n_out=4) + '\n3 0.05 "d";'),
    "fr_rfphase": ("RF phase through fringes: 21 1, quadrupole with fringes, gap",
                   "23 2;\n21 1;\n" + fquad(entry=1, n_in=2, exit_=1, n_out=2) + "\n"
                   + cav(-0.160165, -35)),
    "fr_aperture": ("aperture around a quadrupole with fringes (not applied in the fringes)",
                    "13 1;\n15 0.3;\n23 2;\n" + fquad(entry=1, n_in=2, exit_=1, n_out=2)),
    "ab_dipole": ("card 25 NM = 1 (dipole error, 0.1 mm, 0.3 rad)", "23 2;\n25 1 1e-4 0.3;\n" + fquad()),
    "ab_sext": ("card 25 NM = 3 (sextupole component, 50 /m), NS = 3",
                "23 3;\n25 3 50 0.1;\n" + fquad(-3.0)),
    "ab_multi": ("card 25 NM = 2 and 4 (skew 0.01, octupole 1e4 /m^2), then 2 reset to 0",
                 "23 2;\n25 2 0.01 1.5707963;\n25 4 1e4 0.2;\n" + fquad() + "\n25 2 0 0;\n"
                 + fquad(-3.0, label="fq2")),
    "ab_sc": ("aberrations with space charge (the half-section order)",
              SC_DTL + "\n23 2;\n25 3 50 0.1;\n" + fquad(entry=1, n_in=2) + '\n3 0.05 "d";'),
}

# M6 6m: card 85 (Twiss rematch), cards 90, 91, 95 (R-matrix probes), 84, and output-only cards.
REMATCH = {
    "rematch_x": ("card 85 plane 1: alpha -1, beta 0.5 m", "85 1 -1.0 0.5;"),
    "rematch_y": ("card 85 plane 2 after a drift: alpha 0.3, beta 2 m", '3 0.1 "d";\n85 2 0.3 2.0;'),
    "rematch_z": ("card 85 plane 3: alpha 0.5, beta 30 deg/MeV", "85 3 0.5 30;"),
    "rematch_trunc": ("card 85 plane 1.7: INTEGER = REAL truncates to plane 1", "85 1.7 0 1;"),
    "rematch_skip": ("card 85 plane 4: ALPBET gives beta 0, the card is skipped", "85 4 0 1;"),
    "rematch_fold": ("card 85 plane 3 with card 98 on", "98 1;\n85 3 0 20;\n98 0;"),
    "rmat": ("card 90, drift, quadrupole, card 91, card 95",
             '90 1;\n3 0.1 "d";\n' + quad(313.752) + '\n91 1;\n95 1;\n3 0.1 "d2";'),
    "rmat_sc": ("card 90 turns space charge off; card 91 then reads RMAT",
                SC_DTL + '\n3 0.05 "d1";\n90 1;\n3 0.1 "d2";\n91 1;'),
    "rmat_fold": ("card 90 with card 98 on (its AVGOUTPUT folds the phases)",
                  '98 1;\n90 1;\n3 0.1 "d";\n98 0;'),
    "want86": ("card 86 (wanted emittance fraction, output only)", '86 90;\n3 0.1 "d";'),
    "outputs": ("output-only cards 35, 72, 83 around a drift",
                "35 1 'RAY.TXT' 3 1;\n72 1 'ENV.XLS' 0.5 0.9 0.99;\n3 0.1 \"d\";\n"
                "83 0.938 1 20 'SPEC.XLS';\n35 0 'RAY.TXT' 3 1;\n72 0 'ENV.XLS' 0.5 0.9 0.99;"),
}

# M6 6n: card 24 with a negative current: point-to-point Coulomb's law (CLASCH, O(N^2)).
COULOMB = {
    "clb_drift": ("Coulomb's law, 62.44 mA, threshold from the beam (word 3 = 0), drift NS = 1",
                  '24 -62.44 0;\n23 1;\n3 0.1 "d";'),
    "clb_dmin": ("Coulomb's law with a 0.01 cm threshold, drift NS = 3",
                 '24 -62.44 0.01;\n23 3;\n3 0.1 "d";'),
    "clb_quad": ("Coulomb's law in a quadrupole, NS = 2", "24 -62.44 0;\n23 2;\n" + quad(313.752)),
    "clb_strong": ("Coulomb's law at 10 kA (kills 6 of 21 handpicked particles), NS = 2",
                   '24 -1e7 0.001;\n23 2;\n3 0.2 "d";'),
    "clb_off": ("Coulomb's law, then card 24 0 (off), drift", '24 -62.44 0;\n3 0.05 "d1";\n24 0;\n3 0.05 "d2";'),
}

# M6 6o: (r, z) field maps, cards 40-49 and 80, on the synthetic maps of
# xtravel.fieldmap.write_test_maps (Gaussian gap 10 cm long, r <= 1.2 cm: E0 = 2 MV/m, B0 = 0.3 T).
FIELDMAP = {
    "fm_estatic": ("static E map (44), NS = 2", "23 2;\n44 0.08 'MAP_E.txt' 0 1;"),
    "fm_rfe": ("RF E map (45) at -30 deg, NS = 2", "23 2;\n45 0.08 'MAP_E.txt' -30 1;"),
    "fm_rfe_ns": ("RF E map, NS = 20 > half the mesh steps (NS2 = 16)",
                  "23 20;\n45 0.08 'MAP_E.txt' -30 1;"),
    "fm_zfirst": ("RF E map written z-fastest (RFIRST false)", "23 2;\n45 0.08 'MAP_EZ.txt' -30 1;"),
    "fm_sol": ("static B map (46): solenoid, NS = 2", "23 2;\n46 0.08 'MAP_B.txt' 1;"),
    "fm_rfb": ("RF B map (47), NS = 1", "47 0.08 'MAP_B.txt' 45 1;"),
    "fm_eb": ("static E and B (40)", "23 2;\n40 0.08 'MAP_EB.txt' 0 1 1;"),
    "fm_rfe_b": ("RF E, static B (41)", "23 2;\n41 0.08 'MAP_EB.txt' 20 1 1;"),
    "fm_e_rfb": ("static E, RF B (42)", "23 2;\n42 0.08 'MAP_EB.txt' 20 1 1;"),
    "fm_rf_eb": ("RF E and B (43), scales 0.8, 0.5", "23 2;\n43 0.08 'MAP_EB.txt' 20 0.8 0.5;"),
    "fm_escale0": ("RF E and B (43) with E scale 0", "23 2;\n43 0.08 'MAP_EB.txt' 20 0 1;"),
    "fm_type8": ("type 48: no field is switched on (Q44), a drift through the mesh",
                 "48 0.08 'MAP_EB.txt';"),
    "fm_full": ("map at its full length 0.1 m (the last half step reaches the last mesh line)",
                "23 2;\n45 0.1 'MAP_E.txt' -30 1;"),
    "fm_long": ("FLL 0.3 m > map length: the map length is used", "45 0.3 'MAP_E.txt' -30 1;"),
    "fm_chain": ("two RF maps, no synchronisation (TSTART from the phase each time)",
                 "45 0.04 'MAP_E.txt' -30 1;\n45 0.04 'MAP_E.txt' -30 1;"),
    "fm_sync": ("80 1: the second map starts at the first one's TEND",
                "80 1;\n45 0.04 'MAP_E.txt' -30 1;\n45 0.04 'MAP_E.txt' -30 1;\n80 0;\n"
                "45 0.04 'MAP_E.txt' -30 1;"),
    "fm_sync_drift": ("80 1 with a drift between the maps (TEND = 0 after the first)",
                      "80 1;\n45 0.04 'MAP_E.txt' -30 1;\n3 0.01 \"d\";\n45 0.04 'MAP_E.txt' -30 1;"),
    "fm_sc": ("RF E map with space charge (62.44 mA), NS = 2",
              "24 62.44;\n23 2;\n45 0.08 'MAP_E.txt' -30 1;"),
    "fm_rfph": ("RF E map with RFPHASE (21 1)", "21 1;\n23 2;\n45 0.08 'MAP_E.txt' -30 1;"),
    "fm_aper": ("RF E map with a kept 2.5 mm aperture (every section)",
                "13 1 1;\n15 0.25;\n23 3;\n45 0.08 'MAP_E.txt' -30 1;"),
    "fm_line": ("drift, quad, map (41), drift",
                '3 0.02 "d";\n' + quad(313.752) + "\n23 2;\n41 0.08 'MAP_EB.txt' 20 1 1;\n"
                '3 0.02 "d2";'),
}
FIELDMAP.update({
    "fm_outside": ("map with r <= 4 mm: particles outside the mesh are lost", "23 2;\n45 0.08 'MAP_ES.txt' -30 1;"),
})
FIELDMAP.update({
    "fm_stop": ("static E map decelerating to 0.36 MeV: particles stop in the map (KILLPARTICLE)",
                "44 0.1 'MAP_E.txt' 0 41;"),
})

# M6 6o, 3D maps (cards 50-59): xtravel.fieldmap.write_synthetic_map3d, |x|, |y| <= 6 mm (the
# handpicked beam's outer particles are lost on the mesh edge), the gap plus a deflecting Ey, By.
FIELDMAP.update({
    "fm3_estatic": ("3D static E map (54), NS = 2", "23 2;\n54 0.08 'MAP3_E.txt' 0 1;"),
    "fm3_rfe": ("3D RF E map (55) at -30 deg, NS = 2", "23 2;\n55 0.08 'MAP3_E.txt' -30 1;"),
    "fm3_sol": ("3D static B map (56), NS = 2", "23 2;\n56 0.08 'MAP3_B.txt' 1;"),
    "fm3_rfb": ("3D RF B map (57)", "57 0.08 'MAP3_B.txt' 45 1;"),
    "fm3_eb": ("3D static E and B (50), as the LINAC4 chopper", "23 2;\n50 0.08 'MAP3_EB.txt' 0 1 1;"),
    "fm3_rfe_b": ("3D RF E, static B (51)", "23 2;\n51 0.08 'MAP3_EB.txt' 20 1 1;"),
    "fm3_e_rfb": ("3D static E, RF B (52)", "52 0.08 'MAP3_EB.txt' 20 1 1;"),
    "fm3_rf_eb": ("3D RF E and B (53), scales 0.8, 0.5", "23 2;\n53 0.08 'MAP3_EB.txt' 20 0.8 0.5;"),
    "fm3_type8": ("3D type 58: no field (Q45)", "58 0.08 'MAP3_EB.txt';"),
    "fm3_full": ("3D map at its full length (TRACK0 reads QUAF(NMAXZ + 1, ...), Q48)",
                 "23 2;\n55 0.1 'MAP3_E.txt' -30 1;"),
    "fm3_ns": ("3D map with NS = 20 (no NS2 reduction for 3D maps, Q48)",
               "23 20;\n55 0.08 'MAP3_E.txt' -30 1;"),
    "fm3_sync": ("2D then 3D map, synchronised (80 1)",
                 "80 1;\n45 0.04 'MAP_E.txt' -30 1;\n55 0.04 'MAP3_E.txt' -30 1;"),
    "fm3_sc": ("3D map with space charge", "24 62.44;\n23 2;\n50 0.08 'MAP3_EB.txt' 0 1 1;"),
})

# M6 6o: card 71 (RFQ quadrant, xtravel.fieldmap.write_synthetic_rfq: |x|, |y| <= 5 mm)
FIELDMAP.update({
    "rfq_even": ("RFQ quadrant map, even z step (EORU 0), NS = 2",
                 "23 2;\n71 0.08 'RFQ_EVEN.txt' -30 1 0;"),
    "rfq_uneven": ("RFQ quadrant map, z listed (EORU 1), NS = 2",
                   "23 2;\n71 0.08 'RFQ_UNEVEN.txt' -30 1 1;"),
    "rfq_ns": ("RFQ map, NS = 20 > half the z steps: NS2 = 16", "23 20;\n71 0.08 'RFQ_EVEN.txt' -30 1 0;"),
    "rfq_full": ("RFQ map at its full length", "23 2;\n71 0.1 'RFQ_EVEN.txt' -30 1 0;"),
    "rfq_twice": ("two cards 71 on the same file: the second one does nothing (Q49)",
                  "23 2;\n71 0.04 'RFQ_EVEN.txt' -30 1 0;\n71 0.04 'RFQ_EVEN.txt' -30 1 0;"),
    "rfq_then_3d": ("RFQ map, then a 3D map with NS = 20: its NS2 uses the RFQ's POSS(3, 3) (Q48)",
                    "23 20;\n71 0.04 'RFQ_EVEN.txt' -30 1 0;\n55 0.08 'MAP3_E.txt' -30 1;"),
    "rfq_sc": ("RFQ map with space charge", "24 62.44;\n23 2;\n71 0.08 'RFQ_EVEN.txt' -30 1 0;"),
})


# M6 card 87: a new beam from NEW.DAT mid-deck (test_new_beam writes it: 777 DTL particles, two of
# them dead, P0 x 1.01, PHI0 0.3, FREQ x 2, MASS x 1.001): WAVEL, TWOPIFREQ, HE1 keep the old FREQ
_NB = "87 'NEW.DAT';"
NEWBEAM = {
    "nb_drift": ("new beam between drifts, then a quadrupole",
                 '3 0.1 "d1";\n' + _NB + '\n3 0.1 "d2";\n5 0.1 3 2 "q";'),
    "nb_sc": ("new beam under space charge (RQ from the old beam's TOTQ)",
              '24 62.44 20 0 0 0 0 0 1;\n3 0.1 "d1";\n' + _NB + '\n3 0.1 "d2";'),
    "nb_cav": ("new beam then a gap (WAVEL kept)",
               '3 0.1 "d1";\n' + _NB + '\n' + cav(-0.160165, -35, label="c") + '\n3 0.1 "d2";'),
    "nb_he1": ("new beam then card 29 (HE1 from the new FREQ) and a bend",
               '3 0.1 "d1";\n' + _NB + '\n29 1;\n4 0.2 1 0 0 "b";\n3 0.1 "d2";'),
    "nb_rf2": ("new beam, card 2 (WAVEL, TWOPIFREQ from the new FREQ), gap, space charge",
               _NB + '\n2 704.4;\n' + cav(-0.160165, -35, label="c")
               + '\n24 62.44 20 0 0 0 0 0 1;\n3 0.1 "d2";'),
}


# M6 card 27: accelerator column, ported with TRAVEL's bugs (D40, Q41): skipped when
# (L + 4a) / NS > 2a; the reference energy collapses (GeV mixed with V), most particles stop
ACCCOLUMN = {
    "ac_skip": ("NS = 1: (L + 4a) / NS > 2a, the column is skipped (Q41a)",
                '27 0.2 0.1 2 "col";\n3 0.1 "d";'),
    "ac_run": ("NS = 4, 50 kV, a = 5 cm: the column runs, the reference collapses (Q41b)",
               '23 4;\n27 0.2 0.05 5 "col";\n3 0.1 "d";'),
    "ac_run0": ("NS = 10, 0 V (ESTRENGTH 0)", '23 10;\n27 0.2 0 5 "col";\n3 0.1 "d";'),
    "ac_short": ("NS = 20, a = 2 cm, 100 kV", '23 20;\n27 0.2 0.1 2 "col";\n3 0.1 "d";'),
    "ac_sc": ("NS = 4 under space charge and RF phase",
              '23 4;\n24 62.44 20 0 0 0 0 0 1;\n21 1;\n27 0.2 0.05 5 "col";\n3 0.1 "d";'),
    "ac_aper": ("NS = 6, -20 kV, circular aperture 2.5 mm kept",
                '13 1 1;\n15 0.25;\n23 6;\n27 0.2 -0.02 5 "col";\n3 0.1 "d";'),
}


# M6 card 1 without spreads (deterministic: only the momentum shift); random spreads are checked
# statistically (test_random_statistical, D39). Not on the handpicked beam: a coordinate -0.0 gets
# 0 x (random sign), whose sign is random
RANDOM_DET = {
    "r1_shift": ("card 1, momentum shift only", '3 0.1 "d";\n1 0 0 0 0 0 0 0.0005;\n3 0.1 "d2";'),
    "r1_stop": ("card 1, shift below -P1: particles stopped",
                '3 0.1 "d";\n1 0 0 0 0 0 0 -0.076;\n3 0.1 "d2";'),
    "r1_short": ("card 1 with 7 words (no shift)", '3 0.1 "d";\n1 0 0 0 0 0 0;\n3 0.1 "d2";'),
}

# M6 card 10 without multiple scattering (Moliere parameter 0): deterministic, bit-exact
ABSORBER = {
    "ab_thin": ("10 um copper foil", '3 0.1 "d";\n10 0.00001 29 63.546 8.96 322e-9 0.1;\n3 0.1 "d2";'),
    "ab_ns": ("NS = 4, 20 um carbon in a 2 kG solenoid field (SOLO)",
              '23 4;\n10 0.00002 6 12.011 2.2 78e-9 0.1 42.7 0 2;\n3 0.1 "d2";'),
    "ab_eps": ("aluminium, eps / eps0 = 1.5 (the other density-effect branch)",
               '10 0.00001 13 26.98 2.7 166e-9 1.5 24 0 0;\n3 0.1 "d2";'),
    "ab_stop": ("1 mm copper: the whole beam stopped", '10 0.001 29 63.546 8.96 322e-9 0.1;\n3 0.1 "d2";'),
    "ab_sc": ("beryllium under space charge and RF phase",
              '23 2;\n24 62.44 20 0 0 0 0 0 1;\n21 1;\n10 0.00001 4 9.012 1.85 63.7e-9 0.1 65.19 0 1;'
              '\n3 0.1 "d2";'),
}

# M6 cards 60-69 (absorber in an (r, z) map, Q52): TRAVEL reads before SOLF for a particle on the
# axis (r = 0, also x, y denormal), so the handpicked beam is shifted off axis (test fixture)
FIELDABS = {
    "fa_e": ("64: static E, carbon 1 mg/cm3", "64 0.08 6 12.011 0.001 78e-9 0.1 'MAP_E.txt' 0 1;"),
    "fa_rfe": ("65: RF E (TSTART from DPHI alone, Q52)", "65 0.08 6 12.011 0.001 78e-9 0.1 'MAP_E.txt' -30 1;"),
    "fa_b": ("66: static B, 1e-8 g/cm3 (DIFABSB drag)", "66 0.08 6 12.011 1e-8 78e-9 0.1 'MAP_B.txt' 0 1;"),
    "fa_rfb": ("67: RF B", "67 0.08 6 12.011 1e-8 78e-9 0.1 'MAP_B.txt' 45 1;"),
    "fa_eb": ("60: static E and B", "60 0.08 6 12.011 1e-8 78e-9 0.1 'MAP_EB.txt' 0 1 1;"),
    "fa_rf_eb": ("63: RF E and B, scales 0.8, 0.5", "63 0.08 6 12.011 1e-8 78e-9 0.1 'MAP_EB.txt' 20 0.8 0.5;"),
    "fa_none": ("68: no field (drift, no drag)", "68 0.08 6 12.011 0.001 78e-9 0.1 'MAP_EB.txt' 0;"),
    "fa_ns": ("61, NS = 3", "23 3;\n61 0.08 6 12.011 1e-8 78e-9 0.1 'MAP_EB.txt' 20 1 1;\n3 0.05 \"d\";"),
    "fa_sc": ("65 under space charge, NS = 2",
              "24 62.44 20 0 0 0 0 0 1;\n23 2;\n65 0.08 6 12.011 0.001 78e-9 0.1 'MAP_E.txt' -30 1;\n3 0.05 \"d\";"),
    "fa_dense": ("65, carbon 50 mg/cm3", "65 0.08 6 12.011 0.05 78e-9 0.1 'MAP_E.txt' -30 1;"),
    "fa_chain": ("two 65 cards (TEND kept)", "65 0.04 6 12.011 0.001 78e-9 0.1 'MAP_E.txt' -30 1;\n65 0.04 6 12.011 0.001 78e-9 0.1 'MAP_E.txt' -30 1;"
                 "\n3 0.05 \"d\";"),
}

# M6 card 31 on a proton beam: DECAYON stays off (no pion or muon, NPIONS = 0) while the sections
# are split for DECAY; deterministic. The decays themselves: test_random_statistical (pions, muons)
DECAYFLAG = {
    "dc_drift": ("card 31 on, protons: drift and quadrupole sections split",
                 '31 1;\n23 2;\n3 0.1 "d";\n5 0.1 3 2 "q";'),
    "dc_sc": ("card 31 on, protons, space charge",
              '24 62.44 20 0 0 0 0 0 1;\n31 1;\n23 2;\n3 0.1 "d";\n5 0.1 3 2 "q";'),
    "dc_off": ("card 31 0.4 (NINT: off)", '31 0.4;\n3 0.1 "d";'),
}

