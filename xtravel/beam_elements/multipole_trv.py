# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL card 18 (sextupole, SEXT) and card 26 (octupole, OCTUP), bit-exact (C kernels in
elements_src/sextupole_trv.h, octupole_trv.h). Parameters as for DriftTrv, plus the pole-tip field BSTRENGTH [T]
and aperture RAPER [m] (a card with RAPER <= 0 is a drift: RAPER = 1, BSTRENGTH = 0, as RayRun)."""
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources


class _MultipoleTrv:
    """Mixin (not an element itself): class attributes and the constructor."""
    isthick = True
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True

    def __init__(self, length=0.0, ns=1, twopifreq=1.0, bstrength=0.0, raper=1.0,
                 n_half_steps=None, **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        ns = int(ns)
        if ns < 1:
            raise ValueError(f"ns must be >= 1, not {ns}")
        if n_half_steps is None:
            n_half_steps = 2 * ns
        super().__init__(length=length, ns=ns, twopifreq=twopifreq, bstrength=bstrength,
                         raper=raper, n_half_steps=int(n_half_steps), **kwargs)


class SextupoleTrv(_MultipoleTrv, xt.BeamElement):
    """Card 18. ``sec``: SECONDORDER_MOD SEC (card 17). Without it SEXT is a drift; with it the kick
    per half step lacks the step length and does not converge in NS (Q37)."""
    _xofields = {'length': xo.Float64, 'ns': xo.Int64, 'n_half_steps': xo.Int64,
                 'twopifreq': xo.Float64, 'bstrength': xo.Float64, 'raper': xo.Float64,
                 'sec': xo.Int64}
    _extra_c_sources = trv_sources("sextupole_trv.h")


class OctupoleTrv(_MultipoleTrv, xt.BeamElement):
    """Card 26 (OCTUP: third-order expansion in the half-step length; chromatic term Q38)."""
    _xofields = {'length': xo.Float64, 'ns': xo.Int64, 'n_half_steps': xo.Int64,
                 'twopifreq': xo.Float64, 'bstrength': xo.Float64, 'raper': xo.Float64}
    _extra_c_sources = trv_sources("octupole_trv.h")
