"""Decks of the M1 single-element tests, shared by tests/ and tools/ (plain newlines;
xtravel.validate.write_deck adds CRLF and SENTINEL)."""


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
