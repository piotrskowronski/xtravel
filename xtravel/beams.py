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
