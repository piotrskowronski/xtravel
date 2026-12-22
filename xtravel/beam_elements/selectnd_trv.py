# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL card 28 (SELECT ND, SUBROUTINE SELTWISS) and card 88 (sigma matrix entry).

The scalar part of SELTWISS (sigma matrix from Twiss parameters or SMATRIX, determinant DTRM,
inverse MIGS, ETEST, averages) is ported statement by statement in Python floats (IEEE double,
no FMA, the Fortran operation order); the per-particle test is the C kernel `SelectNDTrv`.
"""
import math

import numpy as np
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources
from .bend_trv import _TrvFlags
from .scheff_trv import _get, _seqsum, indx


class SelectNDTrv(_TrvFlags, xt.BeamElement):
    """Card 28 kernel (SELTWISS loop WOOPA); the fields are set by `SelectNDBlockTrv`."""
    _xofields = {'n': xo.Int64, 'sign': xo.Int64, 'id': xo.Int64[3], 'sigm': xo.Float64[36],
                 'etest': xo.Float64, 'xav5': xo.Float64, 'xav6': xo.Float64, 'nelm': xo.Int64}
    _extra_c_sources = trv_sources("selectnd_trv.h")


def elgs(a, n):
    """SUBROUTINE ELGS: partial-pivoting Gaussian elimination in place; returns INX (1-based)."""
    inx = list(range(1, n + 1))
    c = [0.0] * (n + 1)
    for i in range(1, n + 1):
        c1 = 0.0
        for j in range(1, n + 1):
            if c1 <= abs(a[i][j]):
                c1 = abs(a[i][j])
        c[i] = c1
    inx = [0] + inx
    k = None
    for j in range(1, n):
        pi1 = 0.0
        for i in range(j, n + 1):
            pi = abs(a[inx[i]][j]) / c[inx[i]]
            if pi > pi1:
                pi1 = pi
                k = i
        if k is None:
            raise FloatingPointError("ELGS: singular column (K undefined in TRAVEL)")
        inx[j], inx[k] = inx[k], inx[j]
        for i in range(j + 1, n + 1):
            pj = a[inx[i]][j] / a[inx[j]][j]
            a[inx[i]][j] = pj
            for kk in range(j + 1, n + 1):
                a[inx[i]][kk] = a[inx[i]][kk] - pj * a[inx[j]][kk]
    return inx


def dtrm(m, n):
    """SUBROUTINE DTRM: determinant of the 1-based n x n matrix ``m`` (not modified)."""
    a = [row[:] for row in m]
    inx = elgs(a, n)
    d = 1.0
    for i in range(1, n + 1):
        d = d * a[inx[i]][i]
    msgn = 1
    for i in range(1, n + 1):
        while i != inx[i]:
            msgn = -msgn
            j = inx[i]
            inx[i] = inx[j]
            inx[j] = j
    return msgn * d


def migs(m, n):
    """SUBROUTINE MIGS: inverse of the 1-based n x n matrix ``m`` (1-based result)."""
    a = [row[:] for row in m]
    b = [[0.0] * (n + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        b[i][i] = 1.0
    inx = elgs(a, n)
    for i in range(1, n):
        for j in range(i + 1, n + 1):
            for k in range(1, n + 1):
                b[inx[j]][k] = b[inx[j]][k] - a[inx[j]][i] * b[inx[i]][k]
    x = [[0.0] * (n + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        x[n][i] = b[inx[n]][i] / a[inx[n]][n]
        for j in range(n - 1, 0, -1):
            x[j][i] = b[inx[j]][i]
            for k in range(j + 1, n + 1):
                x[j][i] = x[j][i] - a[inx[j]][k] * x[k][i]
            x[j][i] = x[j][i] / a[inx[j]][j]
    return x


def seltwiss_setup(typ: int, nd: int, param):
    """SELTWISS up to the particle loop. ``param`` = PARAM(1:22) (0-based list). Returns None for
    the early RETURNs, else dict(n, sign, id, sigm (1-based), etest)."""
    n = abs(nd)
    sign = -1 if nd < 0 else 1
    if n not in (2, 4, 6):
        return None                                   # WRONG NUMBER OF DIMENSIONS
    cvar = [0.0] * 22                                 # CVAR(1:21), index 0 unused
    pid = [0, 0, 0, 0]                                # ID(1:3)
    if typ == 1:
        alpha, beta, gamma, e2d = [0.0] * 4, [0.0] * 4, [0.0] * 4, [0.0] * 4
        l = 0
        for i in range(1, 4):
            alpha[i] = param[l]
            beta[i] = param[l + 1]
            e2d[i] = param[l + 2]
            l += 3
            if beta[i] > 0:
                gamma[i] = (1.0 + alpha[i] * alpha[i]) / beta[i]
            else:
                gamma[i] = 0.0
                e2d[i] = 0.0
        l = 1
        for j in range(1, 4):
            pid[l] = 0
            if e2d[j] > 0.0:
                pid[l] = j
                l += 1
        l = int(2.0 * (l - 1))
        if l == 0 or l < n:
            return None                               # no emittance / emittances missing
        e4d = 1.0
        for i in range(1, n // 2 + 1):
            if e2d[pid[i]] > 0.0:
                e4d = e4d * e2d[pid[i]]
        i1 = pid[1]
        cvar[1] = beta[i1] * e2d[i1] / 5.0
        cvar[2] = -alpha[i1] * e2d[i1] / 5.0
        if n == 2:
            cvar[3] = gamma[i1] * e2d[i1] / 5.0
        elif n == 4:
            i2 = pid[2]
            cvar[5] = gamma[i1] * e2d[i1] / 5.0
            cvar[8] = beta[i2] * e2d[i2] / 5.0
            cvar[9] = -alpha[i2] * e2d[i2] / 5.0
            cvar[10] = gamma[i2] * e2d[i2] / 5.0
        else:
            i2, i3 = pid[2], pid[3]
            cvar[7] = gamma[i1] * e2d[i1] / 5.0
            cvar[12] = beta[i2] * e2d[i2] / 5.0
            cvar[13] = -alpha[i2] * e2d[i2] / 5.0
            cvar[16] = gamma[i2] * e2d[i2] / 5.0
            cvar[19] = beta[i3] * e2d[i3] / 5.0
            cvar[20] = -alpha[i3] * e2d[i3] / 5.0
            cvar[21] = gamma[i3] * e2d[i3] / 5.0
    else:
        e4d = param[0]
        for i in range(1, 22):
            cvar[i] = param[i]
        pid = [0, 1, 2, 3]
    mi = [[0.0] * (n + 1) for _ in range(n + 1)]
    i = j = 1
    for k in range(1, n * (n + 1) // 2 + 1):
        mi[i][j] = cvar[k]
        mi[j][i] = cvar[k]
        i += 1
        if i > n:
            j += 1
            i = j
    d = dtrm(mi, n)
    erms = math.sqrt(abs(d))
    sigm = migs(mi, n)
    if n == 2:
        etest = e4d / erms
    elif n == 4:
        etest = math.sqrt(e4d / erms)
    else:
        etest = (e4d / erms) ** (1.0 / 3.0)
    return dict(n=n, sign=sign, id=pid[1:4], sigm=sigm, etest=etest)


class SelectNDBlockTrv:
    """Card 28 as RayRun runs it: SELTYPE 1 (Twiss), 2 (sigma matrix from card 88's SMATRIX) or 3
    (each plane with positive beta and emittance in turn, N = 2, ADJOURNINDX after each)."""

    iscollective = True
    isthick = False

    def __init__(self, seltype: int, planeindex: int, data, smatrix, nelm: int):
        self.calls = []                               # (TYPE, ND, PARAM) of each SELTWISS call
        selv = [0.0] * 22
        if seltype != 2:
            selv[0:9] = [float(v) for v in data[3:12]]
            if seltype == 1:
                self.calls.append((1, planeindex, selv))
            if seltype == 3:
                sign = -2 if planeindex < 0 else 2
                for ii in (0, 3, 6):
                    selv2 = [0.0] * 22
                    selv2[ii:ii + 3] = selv[ii:ii + 3]
                    if selv2[ii + 1] > 0 and selv2[ii + 2] > 0:
                        self.calls.append((1, sign, selv2))
        else:
            selv[0] = float(data[3])
            selv[1:22] = [float(v) for v in smatrix]
            self.calls.append((2, planeindex, selv))
        self.setups = [seltwiss_setup(*c) for c in self.calls]
        self.kernels = []
        for st in self.setups:
            k = SelectNDTrv(nelm=nelm)
            if st is not None:
                k.n, k.sign, k.etest = st["n"], st["sign"], st["etest"]
                k.id = np.array(st["id"], dtype=np.int64)
                flat = np.zeros(36)
                n = st["n"]
                for j in range(1, n + 1):
                    for kk in range(1, n + 1):
                        flat[(j - 1) * n + (kk - 1)] = st["sigm"][j][kk]
                k.sigm = flat
            self.kernels.append(k)

    def track(self, particles):
        for k in self.kernels:
            if k.n == 0 or k.sign != -1:
                continue                              # RETURN, or only counted
            rows = indx(particles)                    # INDX (ADJOURNINDX after each type-3 plane)
            if len(rows) == 0:
                continue
            m = _get(particles, "chi")[rows]
            p0 = float(_get(particles, "p0c")[rows[0]])
            p1 = p0 * (1.0 + _get(particles, "delta")[rows])
            energy = np.sqrt(m * m + p1 * p1) - m
            ngood = float(len(rows))
            # GETAV: XAV(5) sums CORD(I,NR) with I = 7 left over from the DO I = 5,6 loop: the dead
            # flag, 0 for every alive particle (Q25). XAV(6) sums ENERGY.
            k.xav5 = _seqsum(np.zeros(len(rows))) / ngood
            k.xav6 = _seqsum(energy) / ngood
            k.track(particles)
