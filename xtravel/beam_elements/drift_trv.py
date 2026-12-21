# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
import xobjects as xo
import xtrack as xt

from ..constants import TWOPI


def twopifreq_from_freq(freq: float) -> float:
    """TWOPIFREQ as TravMain/RayRun set it: TWOPI * FREQ, or 1 when FREQ = 0 [Hz]."""
    return TWOPI * freq if freq != 0 else 1.0


class DriftTrv(xt.BeamElement):
    """TRAVEL card 3 (drift), bit-exact port of TRAVEL's DRIFT (decision D10: 0 ULP).

    Works in the TRAVEL frame (D12) only: use ``xtravel.coords.particles_from_beam``.

    Parameters
    ----------
    length : float
        Drift length FLL [m] as on the card.
    ns : int
        Number of sections NS (card 23); each section is two half steps.
    twopifreq : float
        TWOPIFREQ [rad/s]: 2 pi FREQ, or 1 if FREQ = 0 (``twopifreq_from_freq``).
    n_half_steps : int
        Half steps to apply, default 2 * ns (the whole drift). A line that puts space charge
        between the half steps uses 1 per element.
    """

    _xofields = {
        'length': xo.Float64,
        'ns': xo.Int64,
        'n_half_steps': xo.Int64,
        'twopifreq': xo.Float64,
    }

    isthick = True
    behaves_like_drift = False      # not an xtrack drift: never sliced or merged by xtrack
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    # xsuite >= 0.122 uses prebuilt kernels only unless a class allows JIT; xtravel has no
    # prebuilt kernels yet, and a *Trv kernel is small (one element class).
    allow_kernel_compilation = True

    _extra_c_sources = [
        '#include "xtravel/beam_elements/elements_src/drift_trv.h"',
    ]

    def __init__(self, length=0.0, ns=1, twopifreq=1.0, n_half_steps=None, **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        ns = int(ns)
        if ns < 1:
            raise ValueError(f"ns must be >= 1, not {ns}")
        if n_half_steps is None:
            n_half_steps = 2 * ns
        super().__init__(length=length, ns=ns, twopifreq=twopifreq,
                         n_half_steps=int(n_half_steps), **kwargs)
