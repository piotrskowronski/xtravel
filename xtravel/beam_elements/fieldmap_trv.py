# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Field maps (cards 40-49: (r, z) maps; EB2DMap.f90, d452ecc), bit-exact (D37).

RayRun card 40-49: EBINIT2D (map, ZSTART, TSTART), then NS2 sections of EBMAP2D(LL),
SPACECHARGES(D2), RFPHASE(D2), EBMAP2D(LL), with the aperture before every section and after the
last; then, if the next physical card is not of the same type, TEND = 0. EBMAP2D tracks the
reference particle through the mesh lines of the half step first (new P0), then every particle
(Runge-Kutta-Nystroem in t, the field of each mesh interval taken constant)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources
from .cavity_trv import TrvState

_KERNELS = {
    "trv_ebmap2d": xo.Kernel(c_name="trv_ebmap2d", ret=xo.Arg(xo.Int64), args=[
        xo.Arg(xt.Particles._XoStruct, name="part"),
        xo.Arg(xo.Int64, pointer=True, const=True, name="rows"), xo.Arg(xo.Int64, name="npart"),
        xo.Arg(xo.Float64, pointer=True, const=True, name="solf"),
        xo.Arg(xo.Int64, name="nmaxz"), xo.Arg(xo.Int64, name="nmaxr"),
        xo.Arg(xo.Int64, name="typefield"), xo.Arg(xo.Float64, name="dlen"),
        xo.Arg(xo.Float64, name="escale"), xo.Arg(xo.Float64, name="bscale"),
        xo.Arg(xo.Float64, name="twopifreq"), xo.Arg(xo.Float64, name="mass"),
        xo.Arg(xo.Float64, name="charge"), xo.Arg(xo.Int64, name="nelm"),
        xo.Arg(xo.Float64, pointer=True, name="io"), xo.Arg(xo.Int64, pointer=True, name="iio"),
        xo.Arg(xo.Float64, pointer=True, name="refval"),
        xo.Arg(xo.Int64, pointer=True, name="nkilled")]),
}

_ERRORS = {-1: "the reference particle stopped in the field map (TRAVEL: BEAM STOPPED, returns "
               "without tracking the particles)",
           -2: "reference particle speed >= c (TRAVEL: FATAL, INTEGRATION STEP TOO LARGE)",
           -3: "half step ends on the last mesh line before any particle set IR (TRAVEL reads "
               "SOLF(IZ, 0, :), out of bounds)",
           -4: "a particle at R on the first mesh line > 0 or a half step before the map (TRAVEL "
               "reads out of bounds)"}


class _FieldMapKernels(xo.HybridClass):
    _xofields = {"_dummy": xo.Int64}
    _depends_on = [xt.Particles]
    _extra_c_sources = trv_sources("fieldmap2d_trv.h")
    _kernels = _KERNELS
    allow_kernel_compilation = True


_holders = {}


def _kernels(context):
    key = id(context)
    if key not in _holders:
        h = _FieldMapKernels(_context=context)
        h.compile_kernels(only_if_needed=True)
        _holders[key] = h
    return context.kernels


@dataclass
class FieldMapRun:
    """EBFIELDS_MOD (ZSTART, ZEND, TSTART, TEND; RFADJUST of card 80) and the SAVEd locals of
    EBMAP2D (IR, IR1, RFFIELD, RFBPHI): one per deck, shared by every field-map card."""
    zstart: float = 0.0
    zend: float = 0.0
    tstart: float = 0.0
    tend: float = 0.0
    rfadjust: bool = False
    ir: int = 0
    ir1: int = 0
    rffield: bool = False
    rfbphi: bool = False


def map_ns2(solf: np.ndarray, fll: float, ns: int) -> tuple[float, int]:
    """EBINIT2D's FLL (the map length if shorter) and RayRun's NS2 (fewer sections when the half
    step would be shorter than the mesh step): (FLL, NS2)."""
    nmz = solf.shape[0]
    z0 = solf[0, 0, 0]
    fldlength = solf[nmz - 1, 0, 0] - z0
    if fldlength < fll:
        fll = fldlength                       # 'FILE FIELD SHORTER THAN CALCULATION LENGTH'
    zstep = (solf[nmz - 1, 0, 0] - solf[0, 0, 0]) / (nmz - 1)
    ns2 = ns
    if (0.5 * fll / ns) < zstep:
        ns2 = int(0.5 * fll / zstep)
    return fll, ns2


class FieldMapInitTrv:
    """EBINIT2D: ZSTART = Z0 + (FLDLENGTH - FLL) / 2 = ZEND; TSTART = TEND if RFADJUST (card 80)
    else -(PHI0 + DPHI) / TWOPIFREQ; TEND = TSTART."""

    iscollective = True
    isthick = False

    def __init__(self, run: FieldMapRun, solf, fll, dphi, twopifreq, state: TrvState):
        self.run, self.dphi, self.twopifreq, self.state = run, float(dphi), twopifreq, state
        nmaxz = solf.shape[0]
        z0 = solf[0, 0, 0]
        fldlength = solf[nmaxz - 1, 0, 0] - z0
        self.zstart = z0 + 0.5 * (fldlength - fll)

    def track(self, particles):
        r = self.run
        r.zstart = r.zend = self.zstart
        if r.rfadjust:
            r.tstart = r.tend
        else:
            r.tstart = -(self.state.phi0 + self.dphi) / self.twopifreq
        r.tend = r.tstart


class FieldMap2DTrv:
    """EBMAP2D(DLEN, TYPEFIELD): one half step of length ``dlen`` through the (r, z) map
    ``solf`` (xtravel.fieldmap.read_map2d)."""

    iscollective = True
    isthick = True

    def __init__(self, run: FieldMapRun, solf, typefield, dlen, escale, bscale, twopifreq,
                 state: TrvState, nelm):
        self.run, self.solf = run, np.ascontiguousarray(solf, dtype=np.float64)
        self.typefield, self.length = int(typefield), float(dlen)
        self.escale, self.bscale, self.twopifreq = float(escale), float(bscale), twopifreq
        self.state, self.nelm = state, int(nelm)

    def track(self, particles):
        r, st = self.run, self.state
        ctx = particles._context
        p0 = float(ctx.nparray_from_context_array(particles.p0c)[0])
        io = np.array([r.zstart, r.zend, r.tstart, r.tend, p0])
        iio = np.array([r.ir, r.ir1, int(r.rffield), int(r.rfbphi)], dtype=np.int64)
        nk = np.zeros(1, dtype=np.int64)
        nmaxz, nmaxr = self.solf.shape[:2]
        pid = ctx.nparray_from_context_array(particles.particle_id)
        rows = np.argsort(pid, kind="stable").astype(np.int64)
        ret = _kernels(ctx).trv_ebmap2d(
            part=particles, rows=rows, npart=len(rows), solf=self.solf.ravel(), nmaxz=nmaxz,
            nmaxr=nmaxr, typefield=self.typefield, dlen=self.length, escale=self.escale,
            bscale=self.bscale, twopifreq=self.twopifreq, mass=st.mass, charge=st.charge,
            nelm=self.nelm, io=io, iio=iio, refval=np.zeros(2 * nmaxz), nkilled=nk)
        if ret != 0:
            raise RuntimeError(f"field map (element {self.nelm}): {_ERRORS[int(ret)]}")
        r.zstart, r.zend, r.tstart, r.tend = io[:4]
        r.ir, r.ir1, r.rffield, r.rfbphi = int(iio[0]), int(iio[1]), bool(iio[2]), bool(iio[3])
        particles._p0c[:] = io[4]                     # P0 = REFVAL0(2, JZ2) (raw, every row)


class FieldMapEndTrv:
    """RayRun after a field-map card: IF (NEXTYPE /= NTYPE) TEND = 0."""

    iscollective = True
    isthick = False

    def __init__(self, run: FieldMapRun):
        self.run = run

    def track(self, particles):
        self.run.tend = 0.0


class RFAdjustTrv:
    """Card 80: RFADJUST = DATA(I+1) /= 0 (the next map starts at the time the last one ended)."""

    iscollective = True
    isthick = False

    def __init__(self, run: FieldMapRun, on: bool):
        self.run, self.on = run, bool(on)

    def track(self, particles):
        self.run.rfadjust = self.on
