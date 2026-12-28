# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL cards 90, 91, 95 (R-matrix probes), bit-exact port of RayRun CASE (90, 91, 95) and
RMatrix.f90 RMATINI, SETRMAT, QUICKEMIT (d452ecc), in NumPy, in TRAVEL's particle order.

Card 90 turns space charge off (SCHEFFCALC = .FALSE., done by the deck builder) and makes the first
13 alive particles probes: all 13 on the beam centre, then +-BSHIFT in one coordinate each
(INDX(1..6) +, INDX(8..13) -, INDX(7) the centre); the other alive particles are shifted so that the
beam centroid stays where it was. Card 91 computes RMAT from the probes (log output only). Card 95
switches RMATRIX off (it matters only to SCMATRIX, i.e. to space charge after card 90: refused)."""
import math

import numpy as np

from ..constants import CLIGHT, TWOPI
from .cavity_trv import AvgOutTrv, TrvState

COLUMNS = ("x", "px", "y", "py", "zeta", "delta")


def _rows(particles):
    ctx = particles._context
    get = lambda n: np.asarray(ctx.nparray_from_context_array(getattr(particles, n)))
    order = np.argsort(get("particle_id"), kind="stable")    # NR = 1, NORAYS
    return get, order[get("state")[order] > 0]                # INDX(1:NGOOD)


class RMatrixState:
    """RMATRIX_MOD: RMAT (6x6), RMATRIX, BSHIFT(1:6), ZSHIFT (CLEAR: RMAT = 1, the rest 0)."""

    def __init__(self):
        self.clear()

    def clear(self):
        self.rmat = np.eye(6)
        self.rmatrix = False
        self.bshift = [0.0] * 6
        self.zshift = 0.0


def _quickemit(cord, centres, ngood):
    """QUICKEMIT(A, B, C, E) over INDX(14..NGOOD), about the AVGOUTPUT centres."""
    a, b, c, e = [], [], [], []
    for ii in range(3):
        jj = 2 * ii
        with np.errstate(all="ignore"):
            x = cord[13:, jj] - centres[jj]
            y = cord[13:, jj + 1] - centres[jj + 1]
            xx = float(np.add.accumulate(x * x)[-1]) if len(x) else 0.0
            xy = float(np.add.accumulate(x * y)[-1]) if len(x) else 0.0
            yy = float(np.add.accumulate(y * y)[-1]) if len(x) else 0.0
            n = np.float64(ngood - 13)
            xx, xy, yy = float(xx / n), float(xy / n), float(yy / n)
            ei = float(np.sqrt(np.float64(xx * yy - xy * xy)))
            e.append(ei)
            a.append(float(np.float64(-xy) / np.float64(ei)))
            b.append(float(np.float64(xx) / np.float64(ei)))
            c.append(float(np.float64(yy) / np.float64(ei)))
    return a, b, c, e


class RMatrixStartTrv:
    """Card 90 after its SCHEFFCALC reset: RMATINI. ``freq``: FREQ [Hz] at this card."""

    iscollective = True
    isthick = False

    def __init__(self, state: TrvState, rstate: RMatrixState, freq: float):
        self.state, self.rstate, self.freq = state, rstate, float(freq)
        self.avg = AvgOutTrv(state)
        self.started = False

    def track(self, particles):
        st, rs = self.state, self.rstate
        rs.clear()                                            # CALL CLEARRMAT
        get, rows = _rows(particles)
        ngood = len(rows)
        if ngood < 14:
            return
        rs.rmatrix = True
        self.avg.track(particles)                             # CALL AVGOUTPUT (may fold, Q34)
        if st.recorder is not None:
            st.recorder(5)                                    # the AvgOut row is printed here
        self.started = True
        get, rows = _rows(particles)
        ctx = particles._context
        cord = np.stack([get(c)[rows] for c in COLUMNS], axis=1)
        avg = [float(np.add.accumulate(cord[:13, jj])[-1]) for jj in range(6)]
        centres = [st.xc, st.xpc, st.yc, st.ypc, st.dphic, st.dpc]
        # .NOT. SCHEFFCALC (always, card 90 has just reset it): keep the centroid
        noffset = 1.0 / (ngood - 13.0)
        xx = [(avg[jj] - 13.0 * centres[jj]) * noffset for jj in range(6)]
        for jj in range(6):
            cord[13:, jj] = cord[13:, jj] + xx[jj]
        cord[:13, :] = centres                                # the 13 probes on the centre
        a, b, c, e = _quickemit(cord, centres, ngood)
        for ii in range(3):
            jj = 2 * ii
            rs.bshift[jj] = float(np.sqrt(np.float64(e[ii]) / np.float64(c[ii])))
            rs.bshift[jj + 1] = float(np.sqrt(np.float64(e[ii]) / np.float64(b[ii])))
        p0 = float(get("p0c")[0])
        mass = float(particles.mass0)
        pc = p0 * (1 + st.dpc)
        q = pc / mass
        beta = pc / (mass * math.sqrt(q * q + 1.0))
        dzdphi = -(beta * CLIGHT) / (self.freq * TWOPI)
        rs.zshift = dzdphi * rs.bshift[4]
        for ii in range(6):
            cord[ii, ii] = cord[ii, ii] + rs.bshift[ii]
        for ii in range(6):
            cord[ii + 7, ii] = cord[ii + 7, ii] - rs.bshift[ii]
        for k, col in enumerate(COLUMNS):
            v = get(col).copy()
            v[rows] = cord[:, k]
            getattr(particles, "_delta" if col == "delta" else col)[:] = \
                ctx.nparray_to_context_array(v)
        for col, val in (("charge_ratio", st.charge), ("chi", mass)):
            v = get(col).copy()
            v[rows[:13]] = val                                # CORD(8) = CHARGE, CORD(9) = MASS
            getattr(particles, col)[:] = ctx.nparray_to_context_array(v)


class RMatrixReadTrv:
    """Card 91 (with SCHEFFCALC off): SETRMAT, RMAT from the probes (TRAVEL writes it to the log)."""

    iscollective = True
    isthick = False

    def __init__(self, state: TrvState, rstate: RMatrixState, freq: float):
        self.state, self.rstate, self.freq = state, rstate, float(freq)

    def track(self, particles):
        rs = self.rstate
        get, rows = _rows(particles)
        if len(rows) < 7:
            return                                            # (TRAVEL reads INDX(7) first)
        cord = np.stack([get(c)[rows] for c in COLUMNS], axis=1)
        p0 = float(get("p0c")[0])
        mass = float(particles.mass0)
        pc = p0 * (1 + cord[6, 5])
        q = pc / mass
        beta = pc / (mass * math.sqrt(q * q + 1.0))
        dzdphi = -(beta * CLIGHT) / (self.freq * TWOPI)
        if len(rows) < 14 or not rs.rmatrix:
            return
        for j in range(6):
            den = rs.zshift if j == 4 else rs.bshift[j]
            for i in range(6):
                d = cord[j, i] - cord[j + 7, i]
                if i == 4:
                    d = d * dzdphi
                rs.rmat[i, j] = d / 2.0 / den


class RMatrixStopTrv:
    """Card 95: RMATRIX = .FALSE."""

    iscollective = True
    isthick = False

    def __init__(self, rstate: RMatrixState):
        self.rstate = rstate

    def track(self, particles):
        self.rstate.rmatrix = False
