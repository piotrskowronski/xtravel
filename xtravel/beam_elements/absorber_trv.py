# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Card 10: absorber (Absorber.f90, d452ecc). Per half section: ENERGYLOSS (Bethe-Bloch with the
density effect), SOLO with TWOPIFREQ = 0 (``SolenoidTrv``), then TWOPIFREQ = TWOPI * FREQ, then
MULTISCAT if the Moliere parameter is not 0 (Gaussian deviates from xtravel's generator, D39).
Without multiple scattering the absorber is deterministic and bit-exact."""
from __future__ import annotations

import numpy as np
import xobjects as xo
import xtrack as xt

from ..constants import TWOPI
from ._sources import trv_sources
from .cavity_trv import TrvState
from .random_trv import rng

_P = [xo.Arg(xt.Particles._XoStruct, name="part"),
      xo.Arg(xo.Int64, pointer=True, const=True, name="rows"), xo.Arg(xo.Int64, name="npart")]
_KERNELS = {
    "trv_energyloss": xo.Kernel(c_name="trv_energyloss", ret=xo.Arg(xo.Int64), args=_P + [
        xo.Arg(xo.Float64, name="dlen"), xo.Arg(xo.Int64, name="znumber"),
        xo.Arg(xo.Float64, name="a"), xo.Arg(xo.Float64, name="density"),
        xo.Arg(xo.Float64, name="excitw"), xo.Arg(xo.Float64, name="epsi"),
        xo.Arg(xo.Float64, name="twopifreq"), xo.Arg(xo.Float64, name="mass"),
        xo.Arg(xo.Int64, name="nelm"), xo.Arg(xo.Float64, pointer=True, name="io"),
        xo.Arg(xo.Int64, pointer=True, name="nkilled")]),
    "trv_multiscat": xo.Kernel(c_name="trv_multiscat", ret=xo.Arg(xo.Int64), args=_P + [
        xo.Arg(xo.Float64, name="dz"), xo.Arg(xo.Float64, name="molierpar"),
        xo.Arg(xo.Float64, name="density"), xo.Arg(xo.Float64, name="radlen"),
        xo.Arg(xo.Float64, name="p0"), xo.Arg(xo.Float64, pointer=True, const=True, name="z")]),
}


class _AbsorberKernels(xo.HybridClass):
    _xofields = {"_dummy": xo.Int64}
    _depends_on = [xt.Particles]
    _extra_c_sources = trv_sources("absorber_trv.h")
    _kernels = _KERNELS
    allow_kernel_compilation = True


_holders = {}


def _kernels(context):
    key = id(context)
    if key not in _holders:
        h = _AbsorberKernels(_context=context)
        h.compile_kernels(only_if_needed=True)
        _holders[key] = h
    return context.kernels


def _rows(particles):
    ctx = particles._context
    pid = ctx.nparray_from_context_array(particles.particle_id)
    return np.argsort(pid, kind="stable").astype(np.int64)


def _p0(particles):
    return float(particles._context.nparray_from_context_array(particles.p0c)[0])


class EnergyLossTrv:
    """ENERGYLOSS(DLEN, Z, A, DENSITY, EXCITW, EPSI); TWOPIFREQ as it stands (``state``)."""

    iscollective = True
    isthick = True

    def __init__(self, dlen, znumber, amass, density, excitw, epsi, state: TrvState, nelm):
        self.length = float(dlen)
        self.znumber, self.amass, self.density = int(znumber), float(amass), float(density)
        self.excitw, self.epsi, self.state, self.nelm = float(excitw), float(epsi), state, int(nelm)
        self.dw = []                                  # TRAVEL prints DW (PRINT *, DW) every call

    def track(self, particles):
        st = self.state
        rows = _rows(particles)
        io = np.array([_p0(particles), 0.0])
        nk = np.zeros(1, dtype=np.int64)
        _kernels(particles._context).trv_energyloss(
            part=particles, rows=rows, npart=len(rows), dlen=self.length, znumber=self.znumber,
            a=self.amass, density=self.density, excitw=self.excitw, epsi=self.epsi,
            twopifreq=st.twopifreq, mass=st.mass, nelm=self.nelm, io=io, nkilled=nk)
        if self.length != 0:
            particles._p0c[:] = io[0]
            self.dw.append(io[1])


class TwopifreqResetTrv:
    """Absorber.f90: TWOPIFREQ = TWOPI * FREQ after each SOLO (0 if FREQ = 0)."""

    iscollective = True
    isthick = False
    length = 0.0

    def __init__(self, state: TrvState):
        self.state = state

    def track(self, particles):
        self.state.twopifreq_set = TWOPI * self.state.freq


class MultiScatTrv:
    """MULTISCAT(|DZ|, MOLIERPAR, DENSITY, RADLEN): 4 GAUSSDEV per alive particle (TRAVEL order)."""

    iscollective = True
    isthick = False
    length = 0.0

    def __init__(self, dz, molierpar, density, radlen, state: TrvState):
        self.dz, self.molierpar = abs(float(dz)), float(molierpar)
        self.density, self.radlen, self.state = float(density), float(radlen), state

    def track(self, particles):
        ctx = particles._context
        rows = _rows(particles)
        alive = np.asarray(ctx.nparray_from_context_array(particles.state))[rows] > 0
        z = rng(self.state).gauss(4 * int(alive.sum()))
        _kernels(ctx).trv_multiscat(part=particles, rows=rows, npart=len(rows), dz=self.dz,
                                    molierpar=self.molierpar, density=self.density,
                                    radlen=self.radlen, p0=_p0(particles), z=z)
