# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources


class SolenoidTrv(xt.BeamElement):
    """TRAVEL card 19 (solenoid), bit-exact port of TRAVEL's SOLENOID/SOLO (D10: 0 ULP).

    Hard-edge solenoid: per half step the focusing matrix and a rotation by K*L, with
    K = B q / (2 p), and the time of flight from the entry and exit v_z. Works in the TRAVEL
    frame (D12) only. Quirks Q30 (signed small-angle test) and Q31 (DT1 = 0 when v_z does not
    change) are reproduced.

    Parameters
    ----------
    length : float
        Solenoid length FLL [m] as on the card.
    bstrength : float
        Field B [T] (card value in kG x 0.1).
    ns : int
        Number of sections NS (card 23); each section is two half steps.
    twopifreq : float
        TWOPIFREQ [rad/s] (``twopifreq_from_freq``).
    n_half_steps : int
        Half steps to apply, default 2 * ns. A line that puts space charge between the half
        steps uses 1 per element.
    """

    _xofields = {
        'length': xo.Float64,
        'bstrength': xo.Float64,
        'ns': xo.Int64,
        'n_half_steps': xo.Int64,
        'twopifreq': xo.Float64,
    }

    isthick = True
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True

    _extra_c_sources = trv_sources("solenoid_trv.h")

    def __init__(self, length=0.0, bstrength=0.0, ns=1, twopifreq=1.0, n_half_steps=None,
                 **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        ns = int(ns)
        if ns < 1:
            raise ValueError(f"ns must be >= 1, not {ns}")
        if n_half_steps is None:
            n_half_steps = 2 * ns
        super().__init__(length=length, bstrength=bstrength, ns=ns, twopifreq=twopifreq,
                         n_half_steps=int(n_half_steps), **kwargs)
