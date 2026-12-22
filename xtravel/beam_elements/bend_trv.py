# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL card 4 (bending magnet, exact-geometry branch, with fringe fields) and card 7 (shift)."""
import xobjects as xo
import xtrack as xt

from ..constants import CLIGHT, TWOPI
from ._sources import trv_sources


def he1_from_freq(freq: float) -> float:
    """HE1 as RayRun sets it: - TWOPI * FREQ / CLIGHT, or 0 when FREQ = 0."""
    return - TWOPI * freq / CLIGHT if freq != 0 else 0.0


class _TrvFlags:
    """Class attributes shared by these *Trv elements (a plain mixin: not an element itself)."""
    isthick = False
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True     # no prebuilt xtravel kernels yet (D15)


class BendTrv(_TrvFlags, xt.BeamElement):
    """Body of a TRAVEL bend (card 4, BENDINGMAGNET/BEND with N = 0 and BDB = 0), bit-exact.

    length : FLL [m]; ns : NS (card 23), D2 = FLL / NS; n_half_steps : half steps to apply
    (default 2 * ns; 1 per element when space charge sits between the halves); bstrength [T];
    he1 : HE1 (``he1_from_freq``); nelm : NELM of the card (loss flag)."""
    _xofields = {'length': xo.Float64, 'ns': xo.Int64, 'n_half_steps': xo.Int64,
                 'bstrength': xo.Float64, 'he1': xo.Float64, 'nelm': xo.Int64}
    isthick = True
    _extra_c_sources = trv_sources("bend_trv.h")

    def __init__(self, length=0.0, ns=1, bstrength=0.0, he1=0.0, nelm=0, n_half_steps=None,
                 **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        if int(ns) < 1:
            raise ValueError(f"ns must be >= 1, not {ns}")
        if bstrength == 0:
            raise ValueError("BendTrv needs a field; TRAVEL tracks a field-free bend as drifts")
        super().__init__(length=length, ns=int(ns), bstrength=bstrength, he1=he1, nelm=int(nelm),
                         n_half_steps=2 * int(ns) if n_half_steps is None else int(n_half_steps),
                         **kwargs)


class BendFringeTrv(_TrvFlags, xt.BeamElement):
    """BENDFRINGE (card 4 with an entrance or exit fringe flag), bit-exact. ``sec``: second
    order on (card 17) when the card is tracked; with sec = 0 TRAVEL leaves the beam unchanged
    (the first-order kick is never stored, quirk Q21), and so does this element."""
    _xofields = {'bstrength': xo.Float64, 'n': xo.Float64, 'bendgap': xo.Float64,
                 'lay1': xo.Float64, 'lay2': xo.Float64, 'rab': xo.Float64, 'face': xo.Float64,
                 'entrance': xo.Int64, 'sec': xo.Int64}
    _extra_c_sources = trv_sources("bend_fringe_trv.h")


class ShiftTrv(_TrvFlags, xt.BeamElement):
    """Card 7: CORD(1:6) += (dx, dx', dy, dy', dphi, ddp) for alive particles, bit-exact."""
    _xofields = {'dx': xo.Float64, 'dxp': xo.Float64, 'dy': xo.Float64, 'dyp': xo.Float64,
                 'dphi': xo.Float64, 'ddp': xo.Float64}
    _extra_c_sources = trv_sources("shift_trv.h")


class SlitTrv(_TrvFlags, xt.BeamElement):
    """Card 6 without random addition: particles with (c1/h1)^2 + (c2/h2)^2 > 1 are lost
    (coordinate codes 1-6 = x, x', y, y', phase, dp; a code 0 or half opening 0 drops the term)."""
    _xofields = {'iff': xo.Int64, 'hof': xo.Float64, 'ifg': xo.Int64, 'hog': xo.Float64,
                 'nelm': xo.Int64}
    _extra_c_sources = trv_sources("slit_trv.h")


class ScaleTrv(_TrvFlags, xt.BeamElement):
    """Card 8: CORD(1:6) *= (sx, sx', sy, sy', sphi, sdp) for alive particles, bit-exact."""
    _xofields = {'sx': xo.Float64, 'sxp': xo.Float64, 'sy': xo.Float64, 'syp': xo.Float64,
                 'sphi': xo.Float64, 'sdp': xo.Float64}
    _extra_c_sources = trv_sources("scale_trv.h")
