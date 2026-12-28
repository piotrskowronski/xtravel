# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL card 85 (TWISS: rematch one plane of the beam to a wanted alpha, beta), bit-exact port
of RayRun CASE (85), ALPBET and ELLIPSE (d452ecc), in NumPy, in TRAVEL's particle order with
sequential sums."""
import math

import numpy as np

from ..constants import DEGREE
from .cavity_trv import TrvState


def _seqsum(v):
    return float(np.add.accumulate(v)[-1]) if len(v) else 0.0


def ellipse_twiss(x, y):
    """ELLIPSE (Ellipse.f90): (AL, BE, GA, XC, YC, RMSEMIT) of the points (x, y)."""
    n = len(x)
    if n == 0:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    with np.errstate(all="ignore"):
        sx, sy = _seqsum(x), _seqsum(y)
        sx2, sy2, sxy = _seqsum(x * x), _seqsum(y * y), _seqsum(x * y)
        nf = np.float64(n)
        xc, yc = float(np.float64(sx) / nf), float(np.float64(sy) / nf)
        x2c, y2c = float(np.float64(sx2) / nf), float(np.float64(sy2) / nf)
        xyc = float(np.float64(sxy) / nf)
        varx = x2c - xc * xc
        vary = y2c - yc * yc
        covxy = xyc - xc * yc
        emit2 = varx * vary - covxy * covxy
    al = be = ga = rms = 0.0
    if emit2 >= 1e-30:
        rms = math.sqrt(emit2)
        al = -covxy / rms
        be = varx / rms
        ga = vary / rms
    return al, be, ga, xc, yc, rms


def _amoment(e, m):
    v = e * (2.0 * m + e)                                    # AMOMENT: SQRT(E * (2 M + E))
    with np.errstate(all="ignore"):
        return np.sqrt(v)


class TwissRematchTrv:
    """Card 85. ``data`` = DATA(I:I+3): plane (1 x-x', 2 y-y', 3 phase-W), new alpha, new beta
    (transverse: the geometric beta [m], divided by BG0 = P0 / MASS to the (x, bg x') beta; plane 3:
    [deg/MeV], x DEGREE x 1000).

        ALPBET(plane) -> OLDALPHA, OLDBETA (ELLIPSE of the INDX particles); OLDBETA < 1e-9: skip
        COEFFA = SQRT(NEWBETA/OLDBETA); COEFFC = (OLDALPHA - NEWALPHA)/SQRT(OLDBETA NEWBETA);
        COEFFD = SQRT(OLDBETA/NEWBETA); alive, about XC, XPC (YC, YPC; DPHIC, WSYN):
        u = c + (u - c) COEFFA;  bg u' = bg c' + (bg (u' - c') COEFFD + COEFFC (u - c))

    The centres are those of the last AVGOUTPUT, not ELLIPSE's own; plane 3 scales the energy about
    the synchronous energy WSYN, not about the mean (Q42). ISPHYSICAL, no ADDPHYSICAL."""

    iscollective = True
    isthick = False

    def __init__(self, data, state: TrvState):
        self.plane = int(float(data[1]))          # INDXPLANE = DATA(I+1): INTEGER = REAL truncates
        if self.plane < 1:
            raise ValueError(f"card 85 plane {self.plane}: TRAVEL indexes CORD out of bounds")
        self.alpha, self.beta = float(data[2]), float(data[3])
        self.state = state
        self.skipped = False

    def track(self, particles):
        ctx = particles._context
        get = lambda n: np.asarray(ctx.nparray_from_context_array(getattr(particles, n)))
        st = self.state
        order = np.argsort(get("particle_id"), kind="stable")    # NR = 1, NORAYS
        rows = order[get("state")[order] > 0]                    # INDX(1:NGOOD), CORD(7) == 0
        p0 = float(get("p0c")[0])
        mass = float(particles.mass0)
        with np.errstate(all="ignore"):
            wsyn = math.sqrt(p0 * p0 + mass * mass) - mass
            bg0 = p0 / mass
            dp = get("delta")[rows]
            m = get("chi")[rows]
            p1 = p0 * (1.0 + dp)
            # ALPBET
            if self.plane <= 2:
                ik = 2 * self.plane - 2
                cols = ("x", "px") if ik == 0 else ("y", "py")
                bg1 = p1 / m
                xx, yy = get(cols[0])[rows], get(cols[1])[rows] * bg1
            elif self.plane == 3:
                energy = np.sqrt(m * m + p1 * p1) - m
                xx, yy = get("zeta")[rows], energy - wsyn
            else:                                    # no branch: X = Y = 0, BE = 0 (skipped)
                xx = yy = np.zeros(len(rows))
        oldalpha, oldbeta = ellipse_twiss(xx, yy)[:2]
        if oldbeta < 1e-9:
            self.skipped = True                                   # 'Card 85: ... Skipping card.'
            return
        newalpha = self.alpha
        newbeta = self.beta / bg0
        if self.plane == 3:
            newbeta = self.beta * DEGREE * 1000
        coeffa = math.sqrt(newbeta / oldbeta)
        coeffc = (oldalpha - newalpha) / math.sqrt(oldbeta * newbeta)
        coeffd = math.sqrt(oldbeta / newbeta)
        with np.errstate(all="ignore"):
            if self.plane in (1, 2):
                cu, cup = (st.xc, st.xpc) if self.plane == 1 else (st.yc, st.ypc)
                name_u, name_up = ("x", "px") if self.plane == 1 else ("y", "py")
                bg = p1 / m
                u, up = get(name_u).copy(), get(name_up).copy()
                r1 = u[rows] - cu
                r2 = (up[rows] - cup) * bg
                u[rows] = cu + r1 * coeffa
                up[rows] = cup + (r2 * coeffd + coeffc * r1) / bg
                getattr(particles, name_u)[:] = ctx.nparray_to_context_array(u)
                getattr(particles, name_up)[:] = ctx.nparray_to_context_array(up)
            else:
                z, d = get("zeta").copy(), get("delta").copy()
                energy = np.sqrt(m * m + p1 * p1) - m              # ENERGY(NR)
                r5 = z[rows] - st.dphic
                r6 = energy - wsyn
                z[rows] = st.dphic + r5 * coeffa
                r6 = wsyn + r6 * coeffd + coeffc * r5
                d[rows] = _amoment(r6, m) / p0 - 1
                particles.zeta[:] = ctx.nparray_to_context_array(z)
                particles._delta[:] = ctx.nparray_to_context_array(d)
