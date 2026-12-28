# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Card 71: RFQ quadrant field map (EB3DMapRFQ.f90, d452ecc), bit-exact (D38).

EBINIT3DRFQ reads the map once per file and sets POSS (EBFIELDS_MOD: the mesh limits and steps,
also used by RayRun's NS2 for cards 50-59, Q48) only then; EBMAP3DRFQ mirrors the quadrant with the
signs of x and y. A later card 71 on an already-read file sees FLDLENGTH from uninitialised locals
(Q49)."""
from __future__ import annotations

import numpy as np
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources
from .cavity_trv import TrvState
from .fieldmap_trv import FieldMapRun, _ERRORS

_KERNELS = {
    "trv_ebmap3drfq": xo.Kernel(c_name="trv_ebmap3drfq", ret=xo.Arg(xo.Int64), args=[
        xo.Arg(xt.Particles._XoStruct, name="part"),
        xo.Arg(xo.Int64, pointer=True, const=True, name="rows"), xo.Arg(xo.Int64, name="npart"),
        xo.Arg(xo.Float64, pointer=True, const=True, name="quaf"),
        xo.Arg(xo.Int64, name="az"), xo.Arg(xo.Int64, name="ax"), xo.Arg(xo.Int64, name="ay"),
        xo.Arg(xo.Int64, name="ak"), xo.Arg(xo.Float64, pointer=True, const=True, name="poss"),
        xo.Arg(xo.Int64, name="eoru"), xo.Arg(xo.Int64, name="typefield"),
        xo.Arg(xo.Float64, name="dlen"), xo.Arg(xo.Float64, name="escale"),
        xo.Arg(xo.Float64, name="twopifreq"), xo.Arg(xo.Float64, name="mass"),
        xo.Arg(xo.Float64, name="charge"), xo.Arg(xo.Int64, name="nelm"),
        xo.Arg(xo.Float64, pointer=True, name="io"),
        xo.Arg(xo.Float64, pointer=True, name="refval"), xo.Arg(xo.Int64, name="nref"),
        xo.Arg(xo.Int64, pointer=True, name="nkilled")]),
}


class _RfqKernels(xo.HybridClass):
    _xofields = {"_dummy": xo.Int64}
    _depends_on = [xt.Particles]
    _extra_c_sources = trv_sources("fieldmap_rfq_trv.h")
    _kernels = _KERNELS
    allow_kernel_compilation = True


_holders = {}


def _kernels(context):
    key = id(context)
    if key not in _holders:
        h = _RfqKernels(_context=context)
        h.compile_kernels(only_if_needed=True)
        _holders[key] = h
    return context.kernels


class FieldMapRfqTrv:
    """EBMAP3DRFQ(DLEN, 5): one half step through the RFQ quadrant ``quaf`` (Fortran order), with
    POSS as it stood when the card was built (``poss``: xmax, ymax, zmax, dx, dy, dz)."""

    iscollective = True
    isthick = True

    def __init__(self, run: FieldMapRun, quaf, poss, eoru, dlen, escale, twopifreq,
                 state: TrvState, nelm):
        self.run, self.quaf = run, quaf
        self.flat = np.ascontiguousarray(np.ravel(quaf, order="F"), dtype=np.float64)
        self.poss = np.array([poss["xmax"], poss["ymax"], poss["zmax"], poss["dx"], poss["dy"],
                              poss.get("dz", 0.0)], dtype=np.float64)
        self.eoru, self.length, self.escale = int(eoru), float(dlen), float(escale)
        self.twopifreq, self.state, self.nelm = twopifreq, state, int(nelm)

    def track(self, particles):
        r, st = self.run, self.state
        ctx = particles._context
        p0 = float(ctx.nparray_from_context_array(particles.p0c)[0])
        io = np.array([r.zstart, r.zend, r.tstart, r.tend, p0])
        nk = np.zeros(1, dtype=np.int64)
        az, ax, ay, ak = self.quaf.shape
        nref = 2 * az + 4                    # REFVAL0(:, JZ1:JZ2); the kernel checks JZ2 < nref
        pid = ctx.nparray_from_context_array(particles.particle_id)
        rows = np.argsort(pid, kind="stable").astype(np.int64)
        ret = _kernels(ctx).trv_ebmap3drfq(
            part=particles, rows=rows, npart=len(rows), quaf=self.flat, az=az, ax=ax, ay=ay, ak=ak,
            poss=self.poss, eoru=self.eoru, typefield=5, dlen=self.length, escale=self.escale,
            twopifreq=self.twopifreq, mass=st.mass, charge=st.charge, nelm=self.nelm, io=io,
            refval=np.zeros(2 * nref), nref=nref, nkilled=nk)
        if ret != 0:
            raise RuntimeError(f"RFQ field map (element {self.nelm}): {_ERRORS[int(ret)]}")
        r.zstart, r.zend, r.tstart, r.tend = io[:4]
        particles._p0c[:] = io[4]
