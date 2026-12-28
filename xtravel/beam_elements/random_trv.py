# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL's random cards (D39): the random numbers come from xtravel's own seeded generator.

TRAVEL calls gfortran's RANDOM_NUMBER after a bare RANDOM_SEED (seeded from the operating system,
Q50), so its own runs differ from each other: these elements are validated statistically, not bit
for bit. They draw in TRAVEL's order (per particle, in the order of the RANDOM_NUMBER calls), so
with TRAVEL's stream they would reproduce it.

Card 1 (RandAdd.f90, d452ecc): RANDADD adds to every alive particle a point uniform in the ellipse
(x, x') of semi-axes SPREAD(1:2), likewise (y, y'), a phase uniform in [-SPREAD(5), SPREAD(5)[ and
a momentum uniform in [PSHIFT - SPREAD(6) P0, PSHIFT + SPREAD(6) P0[."""
from __future__ import annotations

import numpy as np

from ..constants import TWOPI
from .cavity_trv import TrvState
from .scheff_trv import indx

LOST = -380                                    # xtravel.coords.LOST_TRV


class TrvRandom:
    """RANDOM_NUMBER: uniform in [0, 1[ from ``numpy.random.Generator`` (PCG64), seeded."""

    def __init__(self, seed=None):
        self.seed = seed
        self.gen = np.random.default_rng(seed)

        self.iset, self.gset = 0, 0.0          # GAUSSDEV's SAVEd deviate

    def uniform(self, shape):
        return self.gen.random(shape)

    def gauss(self, n: int) -> np.ndarray:
        """``n`` calls of GAUSSDEV (Absorber.f90): polar Box-Muller on uniform pairs in the unit
        circle; each accepted pair gives V2 FAC now and V1 FAC at the next call (SAVEd)."""
        out = np.empty(n)
        k = 0
        if n and self.iset == 1:
            out[0], self.iset, k = self.gset, 0, 1
        need = (n - k + 1) // 2                  # accepted pairs needed
        if need == 0:
            return out
        pairs = []
        while sum(len(p) for p in pairs) < need:
            u = self.uniform((2 * max(need, 16), 2))
            v1, v2 = 2.0 * u[:, 0] - 1.0, 2.0 * u[:, 1] - 1.0
            rsq = v1 * v1 + v2 * v2
            ok = (rsq > 0.0) & (rsq < 1.0)
            pairs.append(np.stack([v1[ok], v2[ok], rsq[ok]], axis=1))
        acc = np.concatenate(pairs)[:need]       # (surplus draws are lost: TRAVEL's own stream
        fac = np.sqrt(-2.0 * np.log(acc[:, 2]) / acc[:, 2])   # differs anyway, D39)
        seq = np.empty(2 * need)
        seq[0::2], seq[1::2] = acc[:, 1] * fac, acc[:, 0] * fac
        m = n - k
        out[k:] = seq[:m]
        if m % 2:                                # the V1 FAC of the last pair stays SAVEd
            self.iset, self.gset = 1, float(seq[m])
        return out


def rng(state: TrvState) -> TrvRandom:
    if state.rng is None:
        state.rng = TrvRandom()
    return state.rng


def kill(particles, rows, nelm):
    """KILLPARTICLE for ``rows``: x' = y' = phase = 0, dp = -1, CORD(7) = NELM."""
    if len(rows) == 0:
        return
    ctx = particles._context
    for name, value in (("px", 0.0), ("py", 0.0), ("zeta", 0.0), ("_delta", -1.0)):
        a = np.asarray(ctx.nparray_from_context_array(getattr(particles, name))).copy()
        a[rows] = value
        getattr(particles, name)[:] = ctx.nparray_to_context_array(a)
    for name, value in (("state", LOST), ("at_element", nelm)):
        a = np.asarray(ctx.nparray_from_context_array(getattr(particles, name))).copy()
        a[rows] = value
        getattr(particles, name)[:] = ctx.nparray_to_context_array(a)


class RandomAddTrv:
    """Card 1: RANDADD on every alive particle (INDX order). ``spread``: x [m], x' [rad], y [m],
    y' [rad], phase [rad], momentum fraction [1]; ``pshift`` [GeV/c]. Not ADDPHYSICAL: a particle
    stopped here gets the NELM of the previous element."""

    iscollective = True
    isthick = False
    length = 0.0

    def __init__(self, spread, pshift, state: TrvState, nelm):
        self.spread = [float(v) for v in spread]
        self.pshift, self.state, self.nelm = float(pshift), state, int(nelm)

    def track(self, particles):
        ctx = particles._context
        get = lambda n: np.asarray(ctx.nparray_from_context_array(getattr(particles, n))).copy()
        rows = indx(particles)
        u = rng(self.state).uniform((len(rows), 6))   # 6 RANDOM_NUMBER calls per particle
        s = self.spread
        p0 = float(get("p0c")[0])
        with np.errstate(all="ignore"):
            aa, aal = np.sqrt(1.0 - u[:, 0]), TWOPI * u[:, 1]
            bb, bbl = np.sqrt(1.0 - u[:, 2]), TWOPI * u[:, 3]
            cols = {n: get(n) for n in ("x", "px", "y", "py", "zeta", "delta")}
            cols["x"][rows] += s[0] * (aa * np.cos(aal))
            cols["px"][rows] += s[1] * (aa * np.sin(aal))
            cols["y"][rows] += s[2] * (bb * np.cos(bbl))
            cols["py"][rows] += s[3] * (bb * np.sin(bbl))
            cols["zeta"][rows] += s[4] * (2.0 * u[:, 4] - 1.0)
            p1 = p0 * (1.0 + cols["delta"][rows])
            p1 = p1 + s[5] * p0 * (2.0 * u[:, 5] - 1.0) + self.pshift
            cols["delta"][rows] = (p1 - p0) / p0
        for n, a in cols.items():
            getattr(particles, "_delta" if n == "delta" else n)[:] = ctx.nparray_to_context_array(a)
        kill(particles, rows[p1 <= 0], self.nelm)
