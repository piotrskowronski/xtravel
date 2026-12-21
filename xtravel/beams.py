"""Test beams for the M1 single-element comparisons."""
from __future__ import annotations

import dataclasses

import numpy as np

from .io import TravelBeam

# (label, x [m], x' [rad], y [m], y' [rad], phi [rad], dp/p, lost flag)
HANDPICKED = [
    ("on axis",                 0.0,     0.0,    0.0,     0.0,    0.0,    0.0,   0),
    ("large +x, +x'",           9e-3,    20e-3,  0.0,     0.0,    0.0,    0.0,   0),
    ("large -x, -x'",          -9e-3,   -20e-3,  0.0,     0.0,    0.0,    0.0,   0),
    ("large y, y' opposite",    0.0,     0.0,    8e-3,   -15e-3,  0.0,    0.0,   0),
    ("diagonal",                6e-3,   -12e-3, -6e-3,    12e-3,  0.5,    1e-3,  0),
    ("large +dp",               1e-3,    1e-3,   1e-3,    1e-3,   0.0,    5e-2,  0),
    ("large -dp",               1e-3,    1e-3,   1e-3,    1e-3,   0.0,   -5e-2,  0),
    ("phase near +pi",          0.0,     1e-3,   0.0,     1e-3,   3.14,   0.0,   0),
    ("phase near -pi",          0.0,     1e-3,   0.0,     1e-3,  -3.14,   0.0,   0),
    ("phase beyond +pi",        0.0,     0.0,    0.0,     0.0,    4.0,    0.0,   0),
    ("large angle (tan)",       1e-3,    0.3,   -1e-3,   -0.2,    0.0,    0.0,   0),
    ("very large angle",        0.0,     1.2,    0.0,     0.0,    0.0,    0.0,   0),
    ("near aperture 10 mm",     9.99e-3, 1e-3,   0.0,     0.0,    0.1,    0.0,   0),
    ("tiny values",             1e-15,   1e-15,  1e-15,   1e-15,  1e-15,  1e-15, 0),
    ("subnormal values",        5e-320, -5e-320, 5e-320, -5e-320, 5e-320, 0.0,   0),
    ("negative zero",          -0.0,    -0.0,   -0.0,    -0.0,   -0.0,   -0.0,   0),
    ("mixed typical 1",         2.1e-3, -1.7e-3, -0.8e-3, 2.3e-3, -0.21,  2.2e-3, 0),
    ("mixed typical 2",        -1.3e-3,  0.9e-3, 1.9e-3, -0.4e-3,  0.33, -1.8e-3, 0),
    ("dp = -0.5",               1e-3,    1e-3,   1e-3,    1e-3,   0.1,   -0.5,   0),
    ("lost on input (card 5)",  1e-3,    1e-3,   1e-3,    1e-3,   0.1,    0.0,   5),
    ("dp = -1: no momentum",    1e-3,    1e-3,   1e-3,    1e-3,   0.1,   -1.0,   0),
    ("neutral (charge 0)",      3e-3,    2e-3,  -3e-3,    1e-3,   0.2,    1e-3,  0),
    ("opposite charge (+1)",    3e-3,    2e-3,  -3e-3,    1e-3,   0.2,    1e-3,  0),
]

# charge state CORD(8) of particular particles; all others take the template's
CHARGE = {"neutral (charge 0)": 0.0, "opposite charge (+1)": 1.0}


def handpicked_beam(template: TravelBeam) -> TravelBeam:
    """The ~20 hand-picked particles of the M1 plan (00_PLAN.md), with the reference values,
    charge state and mass of ``template`` (e.g. DTL_IN.DAT)."""
    cord = np.zeros((len(HANDPICKED), 9))
    for i, (_, *vals, lost) in enumerate(HANDPICKED):
        cord[i, :6] = vals
        cord[i, 6] = lost
    cord[:, 7] = template.cord[0, 7]
    cord[:, 8] = template.cord[0, 8]
    for i, row in enumerate(HANDPICKED):
        if row[0] in CHARGE:
            cord[i, 7] = CHARGE[row[0]]
    return dataclasses.replace(template, cord=cord)


# Aperture used by the M1 1c boundary particles (card 15 words, cm): circle r, ellipse a, b,
# hyperbola c, slits w, h. Decks of test 1c use these values (alone or together).
APERTURE_CM = {"r": 0.25, "a": 0.3, "b": 0.2, "c": 0.2, "w": 0.15, "h": 0.1}


def aperture_qap(cm: dict = APERTURE_CM) -> dict:
    """QAP values as RdDeck's ESETUP computes them from the card (TRAVEL internal units)."""
    sq = lambda v: (v * 0.01) * (v * 0.01)
    return {"r2": sq(cm["r"]), "a2": sq(cm["a"]), "b2": sq(cm["b"]),
            "k": 0.5 * sq(cm["c"]), "w": abs(cm["w"] * 0.01), "h": abs(cm["h"] * 0.01)}


def aperture_beam(template: TravelBeam, cm: dict = APERTURE_CM) -> TravelBeam:
    """Particles on, just inside and just outside (1 ULP) each aperture boundary of ``cm``,
    with x' = y' = 0 (so a drift does not move them), plus a NaN position (passes every test,
    since every comparison with NaN is false). Names: ``aperture_beam_labels``."""
    q = aperture_qap(cm)
    up = lambda v: np.nextafter(v, np.inf)
    dn = lambda v: np.nextafter(v, -np.inf)
    pts = []
    for name, (x, y) in {
        "circle +x": (np.sqrt(q["r2"]), 0.0), "circle -y": (0.0, -np.sqrt(q["r2"])),
        "circle diagonal": (np.sqrt(q["r2"] / 2), np.sqrt(q["r2"] / 2)),
        "ellipse +x": (np.sqrt(q["a2"]), 0.0), "ellipse +y": (0.0, np.sqrt(q["b2"])),
        "hyperbola": (np.sqrt(q["k"]), np.sqrt(q["k"])),
        "hyperbola -x": (-4e-3, q["k"] / 4e-3),
        "slit +x": (q["w"], 0.0), "slit -x": (-q["w"], 0.0),
        "slit +y": (0.0, q["h"]), "slit -y": (0.0, -q["h"]),
    }.items():
        # move the coordinate that sets the boundary: the larger one (both for the diagonals)
        both = name in ("circle diagonal", "hyperbola")
        for tag, f in (("on", lambda v: v), ("+1 ULP out", lambda v: up(v) if v > 0 else dn(v)),
                       ("-1 ULP in", lambda v: dn(v) if v > 0 else up(v))):
            if both:
                pts.append((f"{name} {tag}", f(x), f(y)))
            elif abs(x) >= abs(y):
                pts.append((f"{name} {tag}", f(x), y))
            else:
                pts.append((f"{name} {tag}", x, f(y)))
    pts.append(("NaN x", np.nan, 1e-4))
    pts.append(("centre", 0.0, 0.0))
    cord = np.zeros((len(pts), 9))
    for i, (_, x, y) in enumerate(pts):
        cord[i, 0], cord[i, 2] = x, y
        cord[i, 4] = 0.1
        cord[i, 5] = 1e-3
    cord[:, 7] = template.cord[0, 7]
    cord[:, 8] = template.cord[0, 8]
    aperture_beam.labels = [p[0] for p in pts]
    return dataclasses.replace(template, cord=cord)


def proton_beam(template: TravelBeam) -> TravelBeam:
    """The DTL H- input beam as a proton beam (M2): same coordinates and P0, charge +1 in the
    header and in every row, proton rest mass MASSH. With the field signs of the H- lattice
    flipped (quadrupoles, gap voltages, E0LT') the dynamics are those of the original DTL."""
    import dataclasses
    from .constants import MASSH
    cord = template.cord.copy()
    cord[:, 7] = 1.0
    cord[:, 8] = MASSH
    return dataclasses.replace(template, charge=1.0, mass=MASSH, cord=cord,
                               title="M2 proton beam (DTL_IN.DAT, charge +1, mass MASSH)")

