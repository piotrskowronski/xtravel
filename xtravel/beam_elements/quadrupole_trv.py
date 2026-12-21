# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
import xobjects as xo
import xtrack as xt


class QuadrupoleTrv(xt.BeamElement):
    """TRAVEL card 5 (quadrupole, no fringe fields), bit-exact port of TRAVEL's QUADRUPOLE /
    QUADR / FOCUS (decision D10: 0 ULP). TRAVEL frame (D12) only.

    Parameters
    ----------
    length : float
        Pole length FLL [m].
    bstrength : float
        Pole-tip field BSTRENGTH [T] (card value in kG x 0.1, as RdDeck converts it).
    raper : float
        Pole-tip aperture radius PAPER [m] (card value in cm x 0.01). Gradient = bstrength/raper.
    ns : int
        Number of sections NS (card 23); each section is two QUADR half steps.
    twopifreq : float
        TWOPIFREQ [rad/s] (``twopifreq_from_freq``).
    n_half_steps : int
        Half steps to apply, default 2 * ns.
    """

    _xofields = {
        'length': xo.Float64,
        'bstrength': xo.Float64,
        'raper': xo.Float64,
        'ns': xo.Int64,
        'n_half_steps': xo.Int64,
        'twopifreq': xo.Float64,
    }

    isthick = True
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True      # see DriftTrv (D15)

    _extra_c_sources = [
        '#include "xtravel/beam_elements/elements_src/quadrupole_trv.h"',
    ]

    def __init__(self, length=0.0, bstrength=0.0, raper=1.0, ns=1, twopifreq=1.0,
                 n_half_steps=None, **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        ns = int(ns)
        if ns < 1:
            raise ValueError(f"ns must be >= 1, not {ns}")
        if n_half_steps is None:
            n_half_steps = 2 * ns
        super().__init__(length=length, bstrength=bstrength, raper=raper, ns=ns,
                         twopifreq=twopifreq, n_half_steps=int(n_half_steps), **kwargs)
