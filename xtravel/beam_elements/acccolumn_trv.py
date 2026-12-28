# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Card 27: electrostatic accelerator column (AccColumn.f90, d452ecc), ported as it is (D40).

ACCCOLUMN runs NSLOC sections of two ACCL half steps, with SPACECHARGES, RFPHASE between them.
TRAVEL's own bugs are kept (Q41): RayRun skips the column whenever (L + 4a) / NS > 2a, and the
reference potential mixes GeV and V, so the reference energy collapses."""
from __future__ import annotations

import numpy as np
import xobjects as xo
import xtrack as xt

from ._sources import trv_sources
from .cavity_trv import TrvState

_KERNELS = {
    "trv_accl": xo.Kernel(c_name="trv_accl", ret=xo.Arg(xo.Int64), args=[
        xo.Arg(xt.Particles._XoStruct, name="part"),
        xo.Arg(xo.Int64, pointer=True, const=True, name="rows"), xo.Arg(xo.Int64, name="npart"),
        xo.Arg(xo.Int64, name="isi"), xo.Arg(xo.Int64, name="nsi"),
        xo.Arg(xo.Float64, name="columnlength"), xo.Arg(xo.Float64, name="accvolt"),
        xo.Arg(xo.Float64, name="raper"), xo.Arg(xo.Float64, name="twopifreq"),
        xo.Arg(xo.Float64, name="mass"), xo.Arg(xo.Float64, name="charge"),
        xo.Arg(xo.Int64, name="nelm"), xo.Arg(xo.Float64, pointer=True, name="io"),
        xo.Arg(xo.Float64, pointer=True, name="phishift"),
        xo.Arg(xo.Int64, pointer=True, name="nkilled")]),
}


class _AccColumnKernels(xo.HybridClass):
    _xofields = {"_dummy": xo.Int64}
    _depends_on = [xt.Particles]
    _extra_c_sources = trv_sources("acccolumn_trv.h")
    _kernels = _KERNELS
    allow_kernel_compilation = True


_holders = {}


def _kernels(context):
    key = id(context)
    if key not in _holders:
        h = _AccColumnKernels(_context=context)
        h.compile_kernels(only_if_needed=True)
        _holders[key] = h
    return context.kernels


def column_sections(length, volt, raper, ns):
    """RayRun card 27: NSLOC, the number of ACCCOLUMN sections (Q41: 0 or less whenever
    D2 = FLL / NS exceeds CORRL = 2a), and DLEN = (L + 4a) / NSLOC of ACCCOLUMN."""
    import math
    corrl = 0.0 if length == 0 else 2.0 * raper
    fll = length + 2.0 * corrl
    if ns > 0 and abs(fll / ns) > abs(corrl):   # (.NOT. DLL): TravMain sets DLL = .FALSE.
        nsloc = math.floor(corrl / (fll / ns)) if fll != 0 else 0
    else:
        nsloc = ns
    dlen = (length + 4.0 * raper) / nsloc if nsloc > 0 else 0.0
    return nsloc, dlen


class AccColumnTrv:
    """ACCL(ISI, NSI, ...): half section ``isi`` of ``nsi``. The half sections of one column share
    ``column`` (a dict holding PHISHIFT(0:NORAYS), SAVEd by ACCL from ISI = 1 to ISI = NSI)."""

    iscollective = True
    isthick = True

    def __init__(self, isi, nsi, columnlength, accvolt, raper, twopifreq, state: TrvState, nelm,
                 column: dict):
        self.isi, self.nsi = int(isi), int(nsi)
        self.columnlength, self.accvolt, self.raper = float(columnlength), float(accvolt), float(raper)
        self.length = (self.columnlength + 4.0 * self.raper) / self.nsi
        self.twopifreq, self.state, self.nelm, self.column = twopifreq, state, int(nelm), column

    def track(self, particles):
        st = self.state
        ctx = particles._context
        pid = ctx.nparray_from_context_array(particles.particle_id)
        rows = np.argsort(pid, kind="stable").astype(np.int64)
        if self.isi == 1:
            self.column["phishift"] = np.zeros(len(rows) + 1)   # ALLOCATE(PHISHIFT(0:NORAYS))
        io = np.array([float(ctx.nparray_from_context_array(particles.p0c)[0])])
        nk = np.zeros(1, dtype=np.int64)
        _kernels(ctx).trv_accl(
            part=particles, rows=rows, npart=len(rows), isi=self.isi, nsi=self.nsi,
            columnlength=self.columnlength, accvolt=self.accvolt, raper=self.raper,
            twopifreq=self.twopifreq, mass=st.mass, charge=st.charge, nelm=self.nelm, io=io,
            phishift=self.column["phishift"], nkilled=nk)
        particles._p0c[:] = io[0]                # P0 = NEWP0
