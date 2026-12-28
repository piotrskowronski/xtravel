# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
import ctypes
import ctypes.util

import xobjects as xo
import xtrack as xt
from ._sources import trv_sources

# glibc's vector math library, for the card-25 COS/SIN as TRAVEL's binary computes them (Q40): loaded
# RTLD_GLOBAL so that the compiled kernels resolve _ZGVbN2v_cos / _ZGVbN2v_sin
try:
    ctypes.CDLL(ctypes.util.find_library("mvec") or "libmvec.so.1", mode=ctypes.RTLD_GLOBAL)
except OSError:                                  # pragma: no cover (non-glibc)
    pass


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
    half_offset : int
        1 if the first half step applied is the second half of a section (SC between halves).
    db, ang : sequence of 20 floats
        Card 25 aberration coefficients DB(NM) and angles ANG(NM) [rad], NM = 1..20 (all 0: none).
    """

    _xofields = {
        'length': xo.Float64,
        'bstrength': xo.Float64,
        'raper': xo.Float64,
        'ns': xo.Int64,
        'n_half_steps': xo.Int64,
        'twopifreq': xo.Float64,
        'half_offset': xo.Int64,
        'db': xo.Float64[20],
        'ang': xo.Float64[20],
    }

    isthick = True
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True      # see DriftTrv (D15)

    _extra_c_sources = trv_sources("quadrupole_trv.h")

    def __init__(self, length=0.0, bstrength=0.0, raper=1.0, ns=1, twopifreq=1.0,
                 n_half_steps=None, half_offset=0, db=None, ang=None, **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        ns = int(ns)
        if ns < 1:
            raise ValueError(f"ns must be >= 1, not {ns}")
        if n_half_steps is None:
            n_half_steps = 2 * ns
        super().__init__(length=length, bstrength=bstrength, raper=raper, ns=ns,
                         twopifreq=twopifreq, n_half_steps=int(n_half_steps),
                         half_offset=int(half_offset),
                         db=[0.0] * 20 if db is None else [float(v) for v in db],
                         ang=[0.0] * 20 if ang is None else [float(v) for v in ang], **kwargs)


class QuadFringeTrv(xt.BeamElement):
    """TRAVEL card 5 fringe field (QUADFRINGE, QuadFringe.f90): 2 * N2 linear-ramp sections over
    DLEN = 2 * PAPER, with the third-order terms if card 25 set THIRD. The strength is the
    reference one (CHARGE, P0), not per particle (Q39). TRAVEL frame (D12).

    Parameters: n2 (ENFRNG / EXFRNG), h1 = BSTRENGTH / PAPER [T/m], dlen = 2 PAPER [m],
    entrance (1: ramp up, 0: ramp down), third (card 25 THIRD), he1 (HE1 = 2 pi f / c).
    """

    _xofields = {
        'length': xo.Float64,
        'n2': xo.Int64,
        'h1': xo.Float64,
        'entrance': xo.Int64,
        'third': xo.Int64,
        'he1': xo.Float64,
    }

    isthick = True
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True

    _extra_c_sources = trv_sources("quad_fringe_trv.h")

    def __init__(self, length=0.0, n2=1, h1=0.0, entrance=1, third=0, he1=0.0, **kwargs):
        if '_xobject' in kwargs:
            super().__init__(**kwargs)
            return
        super().__init__(length=length, n2=int(n2), h1=h1, entrance=int(bool(entrance)),
                         third=int(bool(third)), he1=he1, **kwargs)
