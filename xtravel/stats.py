# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Beam moments exactly as TRAVEL computes them (commit d452ecc), for TRAVEL-frame CORD arrays.

* ``moments``: AVGOUTPUT (centroids), RMSOUTPUT (rms values) and the rms emittances of EMITTANCE /
  ELLIPSE for the planes (x, bg x'), (y, bg y'), (phi, dW), (phi, dP), in the units of TRAVEL's
  AvgOut and RMSOut files.
* ``read_avgout`` / ``read_rmsout``: TRAVEL's text outputs (cards 33, 34).

All sums run over the alive particles in row order, sequentially (``np.add.accumulate``), like
TRAVEL's DO loops, so for the same particles the values are bit-identical to TRAVEL's own.
The longitudinal folding of card 98 (PS) is not ported; it is off unless card 98 is used.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .constants import TODEGREE

TODEGMEV = TODEGREE * 1.0e3        # RMSOut.f90: CONVERSION OF [rad.GeV] TO [deg.MeV]

# RMSOut columns (1-based, as in the manual) compared with ``moments``
RMS_COLUMNS = {"sig_x": 6, "sig_xp": 7, "sig_y": 8, "sig_yp": 9, "sig_phi": 10, "sig_p": 11,
               "sig_w": 12, "erms_x": 18, "erms_y": 21, "erms_phiw": 24, "erms_phip": 27}
# AvgOut columns: 1 card, 2 type, 3 TOTLEN, 4 alive %, then:
AVG_COLUMNS = {"xc": 5, "xpc": 6, "yc": 7, "ypc": 8, "dphic": 9, "pc": 10, "wc": 11, "mc": 12}


def _sum(v):
    return float(np.add.accumulate(v)[-1])


def _div(a, b):
    with np.errstate(all="ignore"):
        return float(np.float64(a) / np.float64(b))


def _sqrt(v):
    with np.errstate(all="ignore"):
        return float(np.sqrt(np.float64(v)))


def ellipse(x, y):
    """ELLIPSE (Ellipse.f90): rms emittance and centre of the points (x, y)."""
    n = len(x)
    if n == 0:
        return 0.0
    sx, sy = _sum(x), _sum(y)
    sx2, sy2, sxy = _sum(x * x), _sum(y * y), _sum(x * y)
    nf = float(n)
    xc, yc = _div(sx, nf), _div(sy, nf)
    x2c, y2c, xyc = _div(sx2, nf), _div(sy2, nf), _div(sxy, nf)
    varx = x2c - xc * xc
    vary = y2c - yc * yc
    covxy = xyc - xc * yc
    emit2 = varx * vary - covxy * covxy
    return _sqrt(emit2) if emit2 >= 1e-30 else 0.0


def moments(cord: np.ndarray, p0: float, mass: float, centroids: dict | None = None) -> dict:
    """TRAVEL's AVGOUTPUT, RMSOUTPUT and rms EMITTANCE for the alive rows of ``cord``.

    p0 [GeV/c] and mass [GeV] are the reference values (REFVALUES_MOD). Keys: see RMS_COLUMNS and
    AVG_COLUMNS; also ``n_alive``.

    ``centroids``: the averages (xc, xpc, ...) RMSOUTPUT subtracts, i.e. CENTERVALUES_MOD as the last
    AVGOUTPUT left it (default: those of ``cord``). They differ inside card 4, whose RMSOUTPUT calls
    have no AVGOUTPUT before them (quirk Q23)."""
    c = cord[cord[:, 6] == 0]
    n = len(c)
    out = {"n_alive": n}
    if n == 0:
        return out | {k: 0.0 for k in list(AVG_COLUMNS) + list(RMS_COLUMNS)}
    nf = float(n)
    x, xp, y, yp, phi, dp, m = c[:, 0], c[:, 1], c[:, 2], c[:, 3], c[:, 4], c[:, 5], c[:, 8]
    with np.errstate(all="ignore"):
        p1 = p0 * (1.0 + dp)
        energy = np.sqrt(m * m + p1 * p1) - m                 # ENERGY(NR)
    avg = {k: _div(_sum(v), nf) for k, v in
           (("xc", x), ("xpc", xp), ("yc", y), ("ypc", yp), ("dphic", phi), ("dpc", dp),
            ("wc", energy), ("mc", m))}
    out.update(avg)
    cen = avg if centroids is None else centroids
    out["pc"] = p0 * (1.0 + avg["dpc"])                       # P0*(1.D0 + DPC)
    sq = {k: _div(_sum(v * v), nf) for k, v in
          (("x2c", x), ("xp2c", xp), ("y2c", y), ("yp2c", yp), ("dphi2c", phi), ("dp2c", dp),
           ("w2c", energy), ("m2c", m))}
    rms = lambda a2, a: _sqrt(max(a2 - a * a, 0.0))          # SQRT(MAX(A2C-AC*AC, 0.0D0))
    out["sig_x"] = rms(sq["x2c"], cen["xc"])
    out["sig_xp"] = rms(sq["xp2c"], cen["xpc"])
    out["sig_y"] = rms(sq["y2c"], cen["yc"])
    out["sig_yp"] = rms(sq["yp2c"], cen["ypc"])
    out["sig_phi"] = rms(sq["dphi2c"], cen["dphic"])
    out["sig_p"] = p0 * rms(sq["dp2c"], cen["dpc"])
    out["sig_w"] = rms(sq["w2c"], cen["wc"])
    # EMITTANCE planes 1-4 (Emittance.f90)
    with np.errstate(all="ignore"):
        bg1 = p1 / m
        wsync = _sqrt(p0 * p0 + mass * mass) - mass
        out["erms_x"] = ellipse(x, xp * bg1)
        out["erms_y"] = ellipse(y, yp * bg1)
        out["erms_phiw"] = ellipse(phi, energy - wsync) * TODEGMEV
        out["erms_phip"] = ellipse(phi, p0 * dp) * TODEGMEV
    return out


@dataclass
class TextRow:
    ncard: int
    ntype: int
    values: list            # every column as float (column k is values[k - 1])


def _read_xls(path: Path | str) -> list[TextRow]:
    rows = []
    for line in Path(path).read_text().splitlines():
        parts = line.split("\t")
        try:
            ncard, ntype = int(parts[0]), int(parts[1])
        except (ValueError, IndexError):
            continue                                          # header lines
        vals = [float(ncard), float(ntype)] + [float(v.replace("D", "E")) for v in parts[2:]]
        rows.append(TextRow(ncard, ntype, vals))
    return rows


def read_avgout(path):
    """Rows of TRAVEL's AvgOut file (card 33)."""
    return _read_xls(path)


def read_rmsout(path):
    """Rows of TRAVEL's RMSOut file (card 34)."""
    return _read_xls(path)


def printed(v: float) -> float:
    """``v`` as TRAVEL prints it (E25.15: 15 significant digits, correctly rounded) and read
    back."""
    return float(f"{v:.14e}")


__all__ = ["moments", "ellipse", "read_avgout", "read_rmsout", "printed", "RMS_COLUMNS",
           "AVG_COLUMNS"]
