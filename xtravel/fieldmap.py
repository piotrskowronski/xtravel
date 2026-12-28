# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL field-map files, read as TRAVEL reads them (EBINIT2D, `EB2DMap.f90`, d452ecc).

2D (r, z) maps (cards 40-49): a header line, then one record per mesh point
``R Z ER EZ EPHI BR BZ BPHI`` (types 0-3, 8, 9), ``R Z ER EZ`` (4, 5) or ``R Z BR BZ`` (6, 7);
R, Z [cm], E [V/m], B [kG]. Either R or Z may vary fastest (RFIRST: R changed between the first
two records). Each READ is Fortran list-directed: it takes the values it needs from the current
record and the following ones, and skips the rest of the last record it used.

``SOLF[iz, ir, k]`` (0-based) holds Z [m], R [m] (both rounded to 1e-4 cm: NINT(cm 1e4) / 1e6),
EZ, ER, EPHI [V/m], BZ, BR, BPHI [T]."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

N_VALUES = {0: 8, 1: 8, 2: 8, 3: 8, 8: 8, 9: 8, 4: 4, 5: 4, 6: 4, 7: 4}


def _fortran_float(tok: str) -> float:
    return float(tok.replace("D", "E").replace("d", "e"))


def _nint(v: float) -> int:
    """Fortran NINT: round half away from zero."""
    return int(math.copysign(math.floor(abs(v) + 0.5), v))


class _ListReader:
    """Fortran list-directed READ over the records of a file (blank- or comma-separated)."""

    def __init__(self, lines):
        self.lines = lines
        self.pos = 0

    def read(self, n):
        vals = []
        while len(vals) < n:
            if self.pos >= len(self.lines):
                raise EOFError
            toks = self.lines[self.pos].replace(",", " ").split()
            self.pos += 1
            vals.extend(_fortran_float(t) for t in toks[:n - len(vals)])
        return vals


def read_map2d(path: Path | str, typefield: int) -> np.ndarray:
    """EBINIT2D's SOLF for the file ``path`` and the map type (card number mod 10)."""
    lines = Path(path).read_text().splitlines()
    body = lines[1:]                                   # READ(...,*) skips the header record
    # COUNTLINES: NMAXR / NMAXZ = number of strict increases of R / Z over the records
    rd = _ListReader(body)
    nmaxr = nmaxz = 0
    rmax = zmax = -10.0e10
    first = []
    while True:
        try:
            r, z = rd.read(2)
        except EOFError:
            break
        if len(first) < 2:
            first.append(r)
        if r > rmax:
            rmax, nmaxr = r, nmaxr + 1
        if z > zmax:
            zmax, nmaxz = z, nmaxz + 1
    rfirst = len(first) == 2 and first[1] != first[0]
    solf = np.zeros((nmaxz, nmaxr, 8))
    rd = _ListReader(body)
    n = N_VALUES[typefield]
    order = ([(ik, ij) for ik in range(nmaxz) for ij in range(nmaxr)] if rfirst
             else [(ik, ij) for ij in range(nmaxr) for ik in range(nmaxz)])
    for ik, ij in order:
        v = rd.read(n)
        r, z = v[0], v[1]
        er = ez = ephi = br = bz = bphi = 0.0
        if n == 8:
            er, ez, ephi, br, bz, bphi = v[2:8]
        elif typefield in (4, 5):
            er, ez = v[2], v[3]
        else:
            br, bz = v[2], v[3]
        solf[ik, ij, 0] = _nint(z * 1.0e4) / 1.0e6
        solf[ik, ij, 1] = _nint(r * 1.0e4) / 1.0e6
        solf[ik, ij, 2] = ez
        solf[ik, ij, 3] = er
        solf[ik, ij, 4] = ephi
        solf[ik, ij, 5] = bz * 0.1
        solf[ik, ij, 6] = br * 0.1
        solf[ik, ij, 7] = bphi * 0.1
    return solf


# Synthetic (r, z) maps for the tests and ALLCARDS (no field-map file in the LINAC decks we have):
# a gap-like Gaussian profile g(z) on z = 0..10 cm (0.25 cm), r = 0..1.2 cm (0.1 cm), with the
# paraxial radial component -r/2 dF/dz (Maxwell to first order in r).
SYNTH_Z_CM = np.linspace(0.0, 10.0, 41)
SYNTH_R_CM = np.linspace(0.0, 1.2, 13)


def _synth_fields(r, z, e0, b0, bphi0):
    g = math.exp(-((z - 5.0) / 2.0) ** 2)
    dg = -2.0 * (z - 5.0) / 4.0 * g                    # dg/dz [1/cm]
    ez, er = e0 * g, -0.5 * r * e0 * dg                # [V/m]
    bz, br = b0 * g, -0.5 * r * b0 * dg                # [kG]
    return er, ez, 0.0, br, bz, bphi0 * r * g


def write_synthetic_map2d(path: Path | str, columns: str = "EB", e0: float = 2.0e6,
                          b0: float = 3.0, bphi0: float = 1.0e-3, r_fastest: bool = True,
                          r_cm=SYNTH_R_CM):
    """Write a TRAVEL (r, z) map: ``columns`` "EB" (R Z ER EZ EPHI BR BZ BPHI, types 0-3, 8, 9),
    "E" (R Z ER EZ, types 4, 5) or "B" (R Z BR BZ, types 6, 7). E [V/m], B [kG], R, Z [cm]."""
    rows = ["R[cm] Z[cm] fields (xtravel synthetic map)"]
    pts = ([(r, z) for z in SYNTH_Z_CM for r in r_cm] if r_fastest
           else [(r, z) for r in r_cm for z in SYNTH_Z_CM])
    for r, z in pts:
        er, ez, ephi, br, bz, bphi = _synth_fields(r, z, e0, b0, bphi0)
        vals = {"EB": (er, ez, ephi, br, bz, bphi), "E": (er, ez), "B": (br, bz)}[columns]
        rows.append(" ".join(f"{v:.12e}" for v in (r, z) + tuple(vals)))
    Path(path).write_text("\n".join(rows) + "\n")


def write_test_maps(directory: Path | str):
    """The maps the M1 field-map cases (tests/m1_cases.py FIELDMAP) and ALLCARDS read."""
    d = Path(directory)
    write_synthetic_map2d(d / "MAP_E.txt", "E")
    write_synthetic_map2d(d / "MAP_B.txt", "B")
    write_synthetic_map2d(d / "MAP_EB.txt", "EB")
    write_synthetic_map2d(d / "MAP_EZ.txt", "E", r_fastest=False)
    write_synthetic_map2d(d / "MAP_ES.txt", "E", r_cm=np.linspace(0.0, 0.4, 5))   # r <= 4 mm
