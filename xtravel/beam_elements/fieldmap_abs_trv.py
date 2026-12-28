# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Cards 60-69: absorber inside an (r, z) field map (EB2DAbs.f90, d452ecc), bit-exact (Q52).

EBINIT2D as for cards 40-49 (``FieldMapInitTrv``); EBABS2D integrates the motion with the stopping
power as a drag term. No random numbers (no multiple scattering), no NS2 reduction, no aperture and
no RFPHASE: NS x [EBABS2D(LL), SPACECHARGES(D2), EBABS2D(LL)]."""
from __future__ import annotations

import numpy as np
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources
from .cavity_trv import TrvState
from .fieldmap_trv import FieldMapRun, _ERRORS

_KERNELS = {
    "trv_ebabs2d": xo.Kernel(c_name="trv_ebabs2d", ret=xo.Arg(xo.Int64), args=[
        xo.Arg(xt.Particles._XoStruct, name="part"),
        xo.Arg(xo.Int64, pointer=True, const=True, name="rows"), xo.Arg(xo.Int64, name="npart"),
        xo.Arg(xo.Float64, pointer=True, const=True, name="solf"),
        xo.Arg(xo.Int64, name="nmaxz"), xo.Arg(xo.Int64, name="nmaxr"),
        xo.Arg(xo.Int64, name="typefield"), xo.Arg(xo.Float64, name="dlen"),
        xo.Arg(xo.Float64, name="escale"), xo.Arg(xo.Float64, name="bscale"),
        xo.Arg(xo.Float64, name="twopifreq"), xo.Arg(xo.Float64, name="mass"),
        xo.Arg(xo.Float64, name="charge"), xo.Arg(xo.Int64, name="nelm"),
        xo.Arg(xo.Int64, name="znumber"), xo.Arg(xo.Float64, name="a"),
        xo.Arg(xo.Float64, name="density"), xo.Arg(xo.Float64, name="excitw"),
        xo.Arg(xo.Float64, name="epsi"), xo.Arg(xo.Float64, pointer=True, name="io"),
        xo.Arg(xo.Float64, pointer=True, name="refval"),
        xo.Arg(xo.Int64, pointer=True, name="nkilled")]),
}


class _AbsMapKernels(xo.HybridClass):
    _xofields = {"_dummy": xo.Int64}
    _depends_on = [xt.Particles]
    _extra_c_sources = trv_sources("fieldmap_abs_trv.h")
    _kernels = _KERNELS
    allow_kernel_compilation = True


_holders = {}


def _kernels(context):
    key = id(context)
    if key not in _holders:
        h = _AbsMapKernels(_context=context)
        h.compile_kernels(only_if_needed=True)
        _holders[key] = h
    return context.kernels


class FieldMapAbsTrv:
    """EBABS2D(DLEN, TYPEFIELD, Z, A, DENSITY, EXCITW, EPSI): one half step of length ``dlen``
    through the map ``solf`` (xtravel.fieldmap.read_map2d) filled with the absorber ``mat``
    (Z, A, density [g/cm3], I [GeV], epsilon / epsilon0)."""

    iscollective = True
    isthick = True

    def __init__(self, run: FieldMapRun, solf, typefield, dlen, escale, bscale, mat, twopifreq,
                 state: TrvState, nelm):
        solf = np.asarray(solf, dtype=np.float64)
        self.run, self.shape = run, solf.shape[:2]
        self.flat = np.ascontiguousarray(np.ravel(solf, order="F"))
        self.typefield, self.length = int(typefield), float(dlen)
        self.escale, self.bscale, self.twopifreq = float(escale), float(bscale), twopifreq
        self.znumber, self.amass, self.density, self.excitw, self.epsi = mat
        self.state, self.nelm = state, int(nelm)

    def track(self, particles):
        r, st = self.run, self.state
        ctx = particles._context
        p0 = float(ctx.nparray_from_context_array(particles.p0c)[0])
        io = np.array([r.zstart, r.zend, r.tstart, r.tend, p0])
        nk = np.zeros(1, dtype=np.int64)
        nmaxz, nmaxr = self.shape
        pid = ctx.nparray_from_context_array(particles.particle_id)
        rows = np.argsort(pid, kind="stable").astype(np.int64)
        ret = _kernels(ctx).trv_ebabs2d(
            part=particles, rows=rows, npart=len(rows), solf=self.flat, nmaxz=nmaxz, nmaxr=nmaxr,
            typefield=self.typefield, dlen=self.length, escale=self.escale, bscale=self.bscale,
            twopifreq=self.twopifreq, mass=st.mass, charge=st.charge, nelm=self.nelm,
            znumber=int(self.znumber), a=float(self.amass), density=float(self.density),
            excitw=float(self.excitw), epsi=float(self.epsi), io=io,
            refval=np.zeros(2 * (nmaxz + 2)), nkilled=nk)
        if ret != 0:
            raise RuntimeError(f"absorber field map (element {self.nelm}): {_ERRORS[int(ret)]}")
        r.zstart, r.zend, r.tstart, r.tend = io[:4]
        particles._p0c[:] = io[4]
