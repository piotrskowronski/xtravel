# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Card 22 (buncher cavity) and TRAVEL's beam-level RF state (card 21, RFPHI, WC).

TRAVEL keeps P0, RFPHI (RF phase tracking, card 21) and WC (mean kinetic energy, AVGOUTPUT
after every physical element) as global state; the cavity reads all three. Here:

* ``TrvState``: RFPH, RFPHI, WC and the beam constants (MASS, CHARGE, FREQ) of one tracking.
* ``CavityTrv``: collective element. Computes CAVITY's synchronous quantities in Python with
  TRAVEL's order of operations (Python floats are IEEE doubles; math.* is the same libm the
  Fortran calls), runs the per-particle kernel ``CavityTrvKick``, then sets P0 = NEWP0 for
  every particle.
* ``RFPhaseTrv``: RFPHASE(DLEN) for each section of a drift or quadrupole (RFPHI only).
* ``AvgOutTrv``: AVGOUTPUT's WC after every physical element.
* ``RFSwitchTrv``: card 21.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import xobjects as xo
import xtrack as xt

from ..constants import CLIGHT, PI, TWOPI
from ._sources import trv_sources


@dataclass
class TrvState:
    mass: float                # REFVALUES MASS [GeV]
    charge: float              # REFVALUES CHARGE
    freq: float                # PARAMS FREQ [Hz]
    rfph: float = 0.0          # RFVALUES_MOD RFPH (card 21)
    rfphi: float = 0.0         # RFVALUES_MOD RFPHI [rad]
    wc: float = 0.0            # CENTERVALUES_MOD WC [GeV]
    xc: float = 0.0            # CENTERVALUES_MOD XC, YC [m], DPHIC [rad] (AVGOUTPUT)
    yc: float = 0.0
    dphic: float = 0.0
    xpc: float = 0.0           # XPC, YPC [rad] (AVGOUTPUT; read by card 96)
    ypc: float = 0.0
    dpc: float = 0.0           # DPC (AVGOUTPUT; read by card 90)
    phi0: float = 0.0          # REFVALUES PHI0 [rad] (beam file; card 12 changes it)
    decayon: bool = False      # DECAY_MOD DECAYON (card 31)
    ps: bool = False           # PHASESHIFT_MOD PS (card 98): longitudinal folding in AVGOUTPUT
    ray2: object = None        # RAYRUN RAY2(1:6), carried between card-14 rows (Q36)
    x2c: float = 0.0           # RMSOUTPUT X2C, Y2C [m2]
    y2c: float = 0.0
    sc: object = None          # scheff_trv.ScState once card 24 was seen
    # N3 (M4.4): "beam" = TRAVEL (the RFPHI correction uses the beam mean energy WC, bit-exact);
    # "synchronous" = WC replaced by the synchronous energy WSYNC, so the gap phases no longer
    # depend on the beam and can be computed in advance
    reference: str = "beam"
    gap_phases: list = field(default_factory=list)   # ALPHA of every gap passage, in order
    recorder: object = None    # callable(kind) for the SC snapshots (track_cards), or None
    # the FREQ that PARAMS WAVEL and TWOPIFREQ were derived from (RayRun start, card 2), when FREQ
    # moved since: card 87 (DATREAD) changes FREQ only. None = FREQ itself
    freq_derived: float | None = None
    rng: object = None         # random_trv.TrvRandom of the random cards (D39), seeded or not
    # PARAMS TWOPIFREQ set directly: the absorber (card 10) leaves TWOPI * FREQ (0 when FREQ = 0)
    twopifreq_set: float | None = None

    @property
    def wavel(self) -> float:
        # RayRun: WAVEL = CLIGHT / FREQ, or 0 if FREQ == 0 (TRAVEL_RAYRUN overrides TravMain)
        f = self.freq if self.freq_derived is None else self.freq_derived
        return CLIGHT / f if f != 0 else 0.0

    @property
    def twopifreq(self) -> float:
        """PARAMS TWOPIFREQ: TWOPI * FREQ, or 1 if FREQ = 0."""
        from .drift_trv import twopifreq_from_freq
        if self.twopifreq_set is not None:
            return self.twopifreq_set
        return twopifreq_from_freq(self.freq if self.freq_derived is None else self.freq_derived)


# IEEE semantics for the scalar arithmetic, as in the Fortran: NaN or +-inf instead of Python
# exceptions (math.sqrt(-1), math.cos(inf), x / 0.0). sqrt, cos, sin are libm's, as gfortran's.
def _sqrt(x):
    return math.sqrt(x) if x >= 0 else (x if math.isnan(x) else math.nan)


def _cos(x):
    return math.cos(x) if math.isfinite(x) else math.nan


def _sin(x):
    return math.sin(x) if math.isfinite(x) else math.nan


def _div(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(np.float64(a) / np.float64(b))


def fortran_int(v: float) -> int:
    """gfortran's INT() to a default (4-byte) INTEGER on x86-64: truncation toward zero;
    NaN, infinities and values out of range give -2**31 (cvttsd2si), checked with gfortran
    11.5 at -O2."""
    if not math.isfinite(v):
        return -2**31
    i = int(v)
    return i if -2**31 <= i < 2**31 else -2**31


def _p0(particles) -> float:
    return float(particles._context.nparray_from_context_array(particles.p0c)[0])


def _alive_sorted(particles, name):
    """``name`` of the alive particles in TRAVEL's row order (INDX: ascending particle_id)."""
    ctx = particles._context
    get = lambda n: np.asarray(ctx.nparray_from_context_array(getattr(particles, n)))
    order = np.argsort(get("particle_id"), kind="stable")
    alive = get("state")[order] > 0
    return get(name)[order][alive]


class CavityTrvKick(xt.BeamElement):
    """Per-particle part of TRAVEL's CAVITY (loop RAYCALC22); use through ``CavityTrv``."""

    _xofields = {
        'newp0': xo.Float64,
        'gvolt': xo.Float64,
        'harm': xo.Int64,
        'phase_offset': xo.Float64,
        'beta0': xo.Float64,
        'cay2': xo.Float64,
        'twopie0t': xo.Float64,
        'nelm': xo.Int64,
    }

    isthick = False
    behaves_like_drift = False
    allow_loss_refinement = False
    has_backtrack = False
    allow_rot_and_shift = False
    allow_kernel_compilation = True      # see DriftTrv (D15)

    _extra_c_sources = trv_sources("cavity_trv.h")


class CavityTrv:
    """TRAVEL card 22, thin buncher gap (SUBROUTINE CAVITY), bit-exact port (D10).

    volt [V], dphi [rad], harm, e0ltp as RdDeck stores them; ``state`` is shared with the
    other elements of the same tracking; ``nelm`` is the physical-element number (loss flag).
    """

    iscollective = True
    isthick = False

    def __init__(self, volt, dphi, harm, e0ltp, state: TrvState, nelm: int):
        self.volt, self.dphi, self.harm, self.e0ltp = float(volt), float(dphi), int(harm), float(e0ltp)
        self.state, self.nelm = state, int(nelm)
        self._kick = None
        self.last = {}               # synchronous quantities of the last call (for reports)

    def synchronous_phase(self, p0: float) -> float:
        """ALPHA of the synchronous particle (RFPHI with card 21, else DPHI); updates the shared
        RFPHI as CAVITY does. Also used by the native swap (xtravel.native.NativeGap)."""
        st, mass = self.state, self.state.mass
        beta0 = _div(p0, _sqrt(p0 * p0 + mass * mass))          # BETA0
        if st.rfph != 0 and st.rfphi == 0:                     # first cavity after card 21
            st.rfphi = self.dphi
        elif st.rfph != 0:
            if st.reference == "beam":
                wc = st.wc
            else:                                              # N3: WSYNC as in track()
                bg0 = _div(p0, mass)
                wc = mass * (_sqrt(bg0 * bg0 + 1.0) - 1.0)
            betaa = _div(_sqrt(wc * wc + 2 * wc * mass), wc + mass)   # BETAAA from WC
            gammaa = _div(1.0, _sqrt(1 - beta0 * beta0))                    # from BETA0 (Q2)
            rfphi = st.rfphi - TWOPI * st.rfph                           # RFPHI - TWOPI*RFPH
            # 1000 * MASS * BETAA**2 * GAMMAA * GAMMAA**2
            denom = 1000.0 * mass * (betaa * betaa) * gammaa * (gammaa * gammaa)
            rfphi = rfphi + _div(self.e0ltp * _sin(rfphi), denom)
            rfphi = rfphi - TWOPI * float(fortran_int(_div(rfphi, TWOPI)))    # INT(RFPHI / TWOPI)
            st.rfphi = rfphi
        alpha = st.rfphi if st.rfph != 0 else self.dphi
        st.gap_phases.append(alpha)
        return alpha

    def track(self, particles):
        st = self.state
        if len(_alive_sorted(particles, "x")) <= 0:          # IF (NGOOD <= 0) RETURN
            return
        p0, mass, charge = _p0(particles), st.mass, st.charge
        beta0 = _div(p0, _sqrt(p0 * p0 + mass * mass))          # BETA0
        bg0 = _div(p0, mass)                                       # BG0
        gamma0 = _sqrt(bg0 * bg0 + 1.0)                    # GAMMA0
        wsync = mass * (gamma0 - 1.0)                          # WSYNC
        gvolt = self.volt * 1.0e-9                             # GVOLT = VOLT * 1.D-9
        alpha = self.synchronous_phase(p0)

        newsync = wsync + charge * gvolt * _cos(alpha)     # NEWSYNC
        newgamma0 = _div(newsync, mass) + 1.0
        newbg0 = _sqrt(newgamma0 * newgamma0 - 1.0)
        newp0 = newbg0 * mass                                  # NEWP0
        bl0 = beta0 * st.wavel                                 # BL0 = BETA0 * WAVEL
        harm = float(self.harm)
        e0t = _div(harm * gvolt, bl0)                               # E0T = HARM * GVOLT / BL0
        twopie0t = TWOPI * e0t
        t = _div(harm * TWOPI, bl0)
        cay2 = t * t                                           # (HARM * TWOPI / BL0)**2

        kick = CavityTrvKick(newp0=newp0, gvolt=gvolt, harm=self.harm,
                             phase_offset=alpha if st.rfph != 0 else self.dphi,
                             beta0=beta0, cay2=cay2, twopie0t=twopie0t, nelm=self.nelm,
                             _context=particles._context)
        kick.track(particles)
        # P0 = NEWP0, raw, for every row: Particles.p0c[:] = ... would go through update_p0c,
        # which skips lost particles and NaN values and recomputes beta0/gamma0
        particles._p0c[:] = newp0
        self.last = dict(p0_in=p0, newp0=newp0, alpha=alpha, rfphi=st.rfphi)


class RFPhaseTrv:
    """RFPHASE(DLEN) called once per section (``n`` sections of length ``dlen``) of a drift or
    quadrupole while RFPH /= 0: RFPHI = RFPHI + TWOPI*FREQ*DELTAZ/(BETA0*CLIGHT)."""

    iscollective = True
    isthick = False

    def __init__(self, dlen: float, n: int, state: TrvState):
        self.dlen, self.n, self.state = float(dlen), int(n), state

    def track(self, particles):
        st = self.state
        p0 = _p0(particles)
        beta0 = _div(p0, _sqrt(p0 * p0 + st.mass * st.mass))
        deltaphi = _div(TWOPI * st.freq * self.dlen, beta0 * CLIGHT)
        for _ in range(self.n):
            st.rfphi = st.rfphi + deltaphi


class AvgOutTrv:
    """AVGOUTPUT's WC, XC, XPC, YC, YPC, DPHIC: sums over INDX in order, divided by NGOOD (0 if
    none). XC, YC, DPHIC are read by space charge (card 24's CHECKMESH), XC-DPHIC by card 96.

    With PS (card 98) the loop first folds the phase of every alive particle into
    [PHI0 - PI, PHI0 + PI] (in place, in CORD(5)) before it adds it to DPHIC:
    CORD(5) > PHI0 + PI: I = NINT(CORD(5) / TWOPI), CORD(5) = CORD(5) - I * TWOPI;
    CORD(5) < PHI0 - PI: I = NINT(ABS(CORD(5) / TWOPI)), CORD(5) = CORD(5) + I * TWOPI."""

    iscollective = True
    isthick = False

    def __init__(self, state: TrvState):
        self.state = state

    def track(self, particles):
        st = self.state
        if st.ps:
            _fold_phases(particles, st.phi0)
        p0 = _p0(particles)
        dp = _alive_sorted(particles, "delta")
        m = _alive_sorted(particles, "chi")
        if len(dp) == 0:
            st.wc = st.xc = st.yc = st.dphic = st.xpc = st.ypc = st.dpc = 0.0
            return
        n = float(len(dp))
        for attr, name in (("xc", "x"), ("xpc", "px"), ("yc", "y"), ("ypc", "py"),
                           ("dphic", "zeta"), ("dpc", "delta")):
            v = _alive_sorted(particles, name)
            setattr(st, attr, _div(float(np.add.accumulate(v)[-1]), n))
        p1 = p0 * (1.0 + dp)
        with np.errstate(all="ignore"):
            energy = np.sqrt(m * m + p1 * p1) - m              # ENERGY(NR), element-wise
        total = float(np.add.accumulate(energy)[-1])           # sequential, like the DO loop
        st.wc = _div(total, float(len(dp)))


def _nint_array(x):
    """Fortran NINT (round half away from zero) to a default INTEGER, element-wise."""
    return np.copysign(np.floor(np.abs(x) + 0.5), x)


def _fold_phases(particles, phi0):
    ctx = particles._context
    state = np.asarray(ctx.nparray_from_context_array(particles.state))
    zeta = np.asarray(ctx.nparray_from_context_array(particles.zeta)).copy()
    alive = state > 0
    z = zeta[alive]
    with np.errstate(all="ignore"):
        hi = z > (phi0 + PI)
        lo = (~hi) & (z < (phi0 - PI))
        z[hi] = z[hi] - _nint_array(z[hi] / TWOPI) * TWOPI
        z[lo] = z[lo] + _nint_array(np.abs(z[lo] / TWOPI)) * TWOPI
    zeta[alive] = z
    particles.zeta[:] = ctx.nparray_to_context_array(zeta)


class RFFrequencyTrv:
    """Card 2 (RayRun): with NEWFREQ = DATA(I+1) * 1.D6 /= 0, CORD(5) = CORD(5) * NEWFREQ / FREQ for
    the alive particles, then FREQ = NEWFREQ (WAVEL, TWOPIFREQ, HE1 follow: the line builder gives
    the elements after the card the new TWOPIFREQ and HE1), then CHECKMESH (only with space charge
    set up: without card 24 it would only build tables that card 24 rebuilds) and ONETRACK. The
    duty cycle (DATA(I+2)) only enters the power-loss output."""

    iscollective = True
    isthick = False

    def __init__(self, newfreq: float, state: TrvState):
        self.newfreq, self.state = float(newfreq), state

    def track(self, particles):
        st = self.state
        if self.newfreq == 0:
            return
        ctx = particles._context
        state = np.asarray(ctx.nparray_from_context_array(particles.state))
        zeta = np.asarray(ctx.nparray_from_context_array(particles.zeta)).copy()
        alive = state > 0
        with np.errstate(all="ignore"):
            zeta[alive] = zeta[alive] * self.newfreq / st.freq   # (CORD(5) * NEWFREQ) / FREQ
        particles.zeta[:] = ctx.nparray_to_context_array(zeta)
        st.freq = self.newfreq
        st.freq_derived = None                     # RayRun: WAVEL, TWOPIFREQ from FREQ
        st.twopifreq_set = None
        if st.sc is not None:
            from .scheff_trv import checkmesh, indx
            checkmesh(particles, st, indx(particles))


class RFSwitchTrv:
    """Card 21: RFPH = DATA(I+1); RFPHI = 0."""

    iscollective = True
    isthick = False

    def __init__(self, rfph: float, state: TrvState):
        self.rfph, self.state = float(rfph), state

    def track(self, particles):
        self.state.rfph = self.rfph
        self.state.rfphi = 0.0


class RFCouplerTrv:
    """Card 16 (RF phase coupler, RayRun): ``IF (RFPH /= 0) RFPHI = RFPHI + DATA(I+1)`` [rad]."""

    iscollective = True
    isthick = False

    def __init__(self, dphi: float, state: TrvState):
        self.dphi, self.state = float(dphi), state

    def track(self, particles):
        if self.state.rfph != 0:
            self.state.rfphi = self.state.rfphi + self.dphi


class RmsRowTrv:
    """A ``CALL RMSOUTPUT`` that only prints (RayRun card 4 calls it after the entrance fringe and
    after the body): no beam effect; tells ``state.recorder`` (kind 4) so that harnesses can
    reproduce TRAVEL's RMSOut rows."""

    iscollective = True
    isthick = False

    def __init__(self, state: TrvState):
        self.state = state

    def track(self, particles):
        if self.state.recorder is not None:
            self.state.recorder(4)
