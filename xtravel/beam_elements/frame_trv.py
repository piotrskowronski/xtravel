# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Frame converters between the TRAVEL frame of the *Trv elements and native xsuite (D12, D25)."""
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources


class _FrameTrv:
    """Mixin (not an xt.BeamElement: a BeamElement base class would get a kernel of its own)."""
    isthick = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True

    def __init__(self, twopifreq=1.0, **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        super().__init__(twopifreq=twopifreq, **kwargs)


class ToNativeTrv(_FrameTrv, xt.BeamElement):
    """TRAVEL frame -> native xsuite frame for alive particles (px = x'(1+delta),
    zeta = -beta0 c phi / TWOPIFREQ, charge_ratio and chi relative to q0, mass0; beta0, gamma0,
    rpp, rvv, pzeta set). p0c and mass0 stay in GeV. ``twopifreq``: as ``DriftTrv``."""
    _xofields = {'twopifreq': xo.Float64}
    _extra_c_sources = trv_sources("to_native_trv.h")


class ToTravelTrv(_FrameTrv, xt.BeamElement):
    """Native xsuite frame -> TRAVEL frame; inverse of ``ToNativeTrv`` (up to rounding)."""
    _xofields = {'twopifreq': xo.Float64}
    _extra_c_sources = trv_sources("to_travel_trv.h")
