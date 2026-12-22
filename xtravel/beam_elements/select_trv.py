# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL card 30 (SELECT 2D): emittance ellipse cut in (x, x'), (y, y') or (phase, energy);
card 82 (FILTER): window cut in one coordinate, energy, mass or charge."""
import numpy as np
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources
from .bend_trv import _TrvFlags
from .scheff_trv import _get, _seqsum, indx


class Select2DTrv(_TrvFlags, xt.BeamElement):
    """Card 30 kernel: lost if |gamma u^2 + 2 alpha u v + beta v^2| > epsilon and plane < 0.
    For plane -3, e0 and f0 (the averages) must be set first: use Select2DBlockTrv."""
    _xofields = {'plane': xo.Int64, 'alpha': xo.Float64, 'beta': xo.Float64,
                 'epsilon': xo.Float64, 'e0': xo.Float64, 'f0': xo.Float64, 'nelm': xo.Int64}
    _extra_c_sources = trv_sources("select2d_trv.h")


class Select2DBlockTrv:
    """Card 30 as RayRun calls SELECT2D(PLANEINDEX, ALPHA, BETA, EPSILON): for the longitudinal
    plane, F0 and E0 are sequential sums over INDX of CORD(5) and ENERGY divided by NGOOD; then the
    per-particle cut (Select2DTrv)."""

    iscollective = True
    isthick = False

    def __init__(self, plane: int, alpha: float, beta: float, epsilon: float, nelm: int):
        if epsilon < 0 or abs(plane) not in (1, 2, 3):
            plane = 0                      # SELECT2D prints an error and RETURNs
        self.kernel = Select2DTrv(plane=plane, alpha=alpha, beta=beta, epsilon=epsilon,
                                  nelm=nelm)

    def track(self, particles):
        k = self.kernel
        if k.plane >= 0:                   # nothing lost: SELECT2D only counts
            return
        if k.plane == -3:
            rows = indx(particles)
            if len(rows) == 0:
                return
            m = _get(particles, "chi")[rows]
            p0 = float(_get(particles, "p0c")[rows[0]])
            p1 = p0 * (1.0 + _get(particles, "delta")[rows])
            energy = np.sqrt(m * m + p1 * p1) - m
            n = float(len(rows))
            k.f0 = _seqsum(_get(particles, "zeta")[rows]) / n
            k.e0 = _seqsum(energy) / n
        k.track(particles)


class FilterTrv(_TrvFlags, xt.BeamElement):
    """Card 82 kernel (FILTER): plane >= 0 loses particles outside [xmin, xmax], plane < 0 those
    inside; |plane| 1-5 = x, x', y, y', phase, 6 = kinetic energy [GeV], 7 = mass [GeV],
    8 = charge state. xmin <= xmax (the builder swaps them as FILTER does)."""
    _xofields = {'plane': xo.Int64, 'xmin': xo.Float64, 'xmax': xo.Float64, 'nelm': xo.Int64}
    _extra_c_sources = trv_sources("filter_trv.h")
