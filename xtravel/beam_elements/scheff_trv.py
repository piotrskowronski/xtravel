# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Card 24 (space charge, rings of charge) and SPACECHARGES (Spacecharges_mod.f90, d452ecc).

* ``SpaceChargeSetupTrv``: card 24 (RayRun): TOTQ, RQ, mesh parameters, first CHECKMESH.
* ``SpaceChargeTrv``: one SPACECHARGES(DLEN) call, between the two halves of a drift or
  quadrupole section: ADJOURNINDX, AVGOUTPUT (XC, YC, DPHIC, WC), RMSOUTPUT (X2C, Y2C), CHECKMESH
  (SCHEFFINIT if the mesh changed), SCHEFF.

Sums over particles are sequential in TRAVEL's row order (``np.add.accumulate``); SCHEFFINIT and
SCHEFF are C (``elements_src/scheff_trv.h``), called through xobjects kernels with the alive
index INDX. The mesh state and the field table persist in ``TrvState.sc`` between calls, as
TRAVEL's module variables do.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import xobjects as xo
import xtrack as xt

from ..constants import CLIGHT, Q0, TWOPI
from .cavity_trv import TrvState, _div, _sqrt, fortran_int
from .drift_trv import twopifreq_from_freq
from ._sources import trv_sources

_KERNELS = {
    "trv_scheffinit": xo.Kernel(c_name="trv_scheffinit", args=[
        xo.Arg(xo.Int64, name="nmaxr"), xo.Arg(xo.Int64, name="nmaxz"),
        xo.Arg(xo.Float64, name="dr"), xo.Arg(xo.Float64, name="dz"),
        xo.Arg(xo.Float64, name="p0"), xo.Arg(xo.Float64, name="mass"),
        xo.Arg(xo.Float64, name="wavel"), xo.Arg(xo.Float64, name="rq"),
        xo.Arg(xo.Int64, name="box"), xo.Arg(xo.Int64, name="nbunches"),
        xo.Arg(xo.Float64, name="distadjbeam"),
        xo.Arg(xo.Float64, pointer=True, name="rssq"), xo.Arg(xo.Float64, pointer=True, name="zzs"),
        xo.Arg(xo.Float64, pointer=True, name="ers"), xo.Arg(xo.Float64, pointer=True, name="ezs")]),
    "trv_scheff": xo.Kernel(c_name="trv_scheff", ret=xo.Arg(xo.Int64), args=[
        xo.Arg(xt.Particles._XoStruct, name="part"),
        xo.Arg(xo.Int64, pointer=True, const=True, name="indx"), xo.Arg(xo.Int64, name="ngood"),
        xo.Arg(xo.Float64, name="dlen"), xo.Arg(xo.Float64, name="p0"),
        xo.Arg(xo.Float64, name="mass"), xo.Arg(xo.Float64, name="wavel"),
        xo.Arg(xo.Int64, name="nmaxr"), xo.Arg(xo.Int64, name="nmaxz"),
        xo.Arg(xo.Float64, name="dr"), xo.Arg(xo.Float64, name="dz"),
        xo.Arg(xo.Float64, pointer=True, const=True, name="rssq"),
        xo.Arg(xo.Float64, pointer=True, const=True, name="zzs"),
        xo.Arg(xo.Float64, pointer=True, const=True, name="ers"),
        xo.Arg(xo.Float64, pointer=True, const=True, name="ezs"),
        xo.Arg(xo.Float64, name="xc"), xo.Arg(xo.Float64, name="yc"),
        xo.Arg(xo.Float64, name="dphic"), xo.Arg(xo.Float64, name="x2c"),
        xo.Arg(xo.Float64, name="y2c"), xo.Arg(xo.Float64, name="rq"),
        xo.Arg(xo.Int64, name="nbunches"), xo.Arg(xo.Float64, name="distadjbeam"),
        xo.Arg(xo.Int64, name="dcbeam"), xo.Arg(xo.Int64, name="nelm"),
        xo.Arg(xo.Int64, pointer=True, name="nkilled")]),
    "trv_clasch": xo.Kernel(c_name="trv_clasch", ret=xo.Arg(xo.Int64), args=[
        xo.Arg(xt.Particles._XoStruct, name="part"),
        xo.Arg(xo.Int64, pointer=True, const=True, name="rows"), xo.Arg(xo.Int64, name="norays"),
        xo.Arg(xo.Float64, name="dlen"), xo.Arg(xo.Float64, name="p0"),
        xo.Arg(xo.Float64, name="mass"), xo.Arg(xo.Float64, name="twopifreq"),
        xo.Arg(xo.Float64, name="freq"), xo.Arg(xo.Float64, name="xc"),
        xo.Arg(xo.Float64, name="yc"), xo.Arg(xo.Float64, name="dphic"),
        xo.Arg(xo.Int64, name="ngood"), xo.Arg(xo.Float64, name="dschmin"),
        xo.Arg(xo.Float64, name="ibeam"), xo.Arg(xo.Int64, name="nelm"),
        xo.Arg(xo.Float64, pointer=True, name="fx"), xo.Arg(xo.Float64, pointer=True, name="fy"),
        xo.Arg(xo.Float64, pointer=True, name="fz"), xo.Arg(xo.Float64, pointer=True, name="z")]),
}


class _ScheffKernels(xo.HybridClass):
    """Holder of the SCHEFF C kernels (compiled on first use, like the *Trv elements, D15)."""
    _xofields = {"_dummy": xo.Int64}
    _depends_on = [xt.Particles]
    _extra_c_sources = trv_sources("scheff_trv.h")
    _kernels = _KERNELS
    allow_kernel_compilation = True     # no prebuilt kernels for xtravel (as the *Trv elements)


_holders = {}


def _kernels(context):
    key = id(context)
    if key not in _holders:
        h = _ScheffKernels(_context=context)
        h.compile_kernels(only_if_needed=True)
        _holders[key] = h
    return context.kernels


@dataclass
class ScState:
    """SPACECHARGES_MOD (rings of charge) and BEAM_MOD's IBEAM."""
    scheffcalc: bool = False
    coulomblaw: bool = False     # card 24 with a negative current: CLASCH
    dschmin: float = 0.0         # Coulomb's-law interaction threshold [m] (0: from the beam)
    ibeam: float = 0.0
    rq: float = 0.0
    nmaxr: int = 0
    nmaxz: int = 0
    nbunches: int = 0
    box: bool = False
    dtadj: float = 0.0
    distadjbeam: float = 0.0
    dcbeam: bool = False
    dr: float = 0.0
    dz: float = 0.0
    lastp0: float = 0.0
    rssq: np.ndarray = field(default_factory=lambda: np.zeros(0))
    zzs: np.ndarray = field(default_factory=lambda: np.zeros(0))
    ers: np.ndarray = field(default_factory=lambda: np.zeros(0))
    ezs: np.ndarray = field(default_factory=lambda: np.zeros(0))
    n_init: int = 0              # SCHEFFINIT calls (diagnostics)
    table_nmax: tuple = (0, 0)   # (NMAXR, NMAXZ) the tables were built for


def _get(particles, name):
    return np.asarray(particles._context.nparray_from_context_array(getattr(particles, name)))


def indx(particles) -> np.ndarray:
    """ADJOURNINDX: rows of the alive particles in TRAVEL's order (ascending particle_id)."""
    order = np.argsort(_get(particles, "particle_id"), kind="stable")
    return order[_get(particles, "state")[order] > 0].astype(np.int64)


def _seqsum(v):
    return float(np.add.accumulate(v)[-1])


def avg_rms(particles, st: TrvState, rows):
    """AVGOUTPUT (XC, YC, DPHIC, WC) and RMSOUTPUT (X2C, Y2C) over ``rows``, sequential sums."""
    n = len(rows)
    if n == 0:
        st.xc = st.yc = st.dphic = st.wc = st.x2c = st.y2c = 0.0
        return
    x, y = _get(particles, "x")[rows], _get(particles, "y")[rows]
    phi = _get(particles, "zeta")[rows]
    p0 = float(_get(particles, "p0c")[0])
    dp, m = _get(particles, "delta")[rows], _get(particles, "chi")[rows]
    with np.errstate(all="ignore"):
        p1 = p0 * (1.0 + dp)
        energy = np.sqrt(m * m + p1 * p1) - m
    nf = float(n)
    st.xc = _div(_seqsum(x), nf)
    st.yc = _div(_seqsum(y), nf)
    st.dphic = _div(_seqsum(phi), nf)
    st.wc = _div(_seqsum(energy), nf)
    st.x2c = _div(_seqsum(x * x), nf)
    st.y2c = _div(_seqsum(y * y), nf)


def checkmesh(particles, st: TrvState, rows):
    """CHECKMESH: mesh from the 95.4 % radius and phase extent; SCHEFFINIT if DR or DZ moved by
    more than 5 % or P0 changed."""
    sc = st.sc
    ngood = len(rows)
    if ngood <= 1:
        return
    p0, mass = float(_get(particles, "p0c")[0]), st.mass
    beta0 = _div(p0, _sqrt(p0 * p0 + mass * mass))
    bg0 = _div(p0, mass)
    bl0 = beta0 * st.wavel
    dzdphi = -_div(bl0, TWOPI)
    sc.distadjbeam = bg0 * CLIGHT * sc.dtadj                  # DISTADJBEAM = BG0*CLIGHT*DTADJ
    nummax = max(fortran_int(0.954 * float(ngood)), 1)       # MAX(INT(0.954 * NGOOD), 1)
    x, y = _get(particles, "x")[rows], _get(particles, "y")[rows]
    r2 = x * x + y * y
    r2max = float(np.partition(r2, nummax - 1)[nummax - 1])  # QUICKSORT (ascending); R2(NUMMAX)
    rmax = _sqrt(r2max)
    absdphi = np.abs(_get(particles, "zeta")[rows] - st.dphic)
    dphimax = float(np.partition(absdphi, nummax - 1)[nummax - 1])
    zmax = 2.0 * dphimax * abs(dzdphi)
    dr1 = _div(1.5 * rmax, float(sc.nmaxr))
    dz1 = _div(1.5 * zmax, float(sc.nmaxz))
    if (abs(dr1 - sc.dr) > 0.05 * sc.dr) or (abs(dz1 - sc.dz) > 0.05 * sc.dz) \
            or (abs(p0 - sc.lastp0) > 0):
        sc.dr, sc.dz, sc.lastp0 = dr1, dz1, p0
        scheffinit(particles._context, st, p0)


def scheffinit(context, st: TrvState, p0):
    sc = st.sc
    nr, nz = sc.nmaxr, sc.nmaxz
    sc.rssq, sc.zzs = np.zeros(nr), np.zeros(nz)
    sc.ers, sc.ezs = np.zeros(nr * (nr + 1) * nz), np.zeros(nr * (nr + 1) * nz)
    _kernels(context).trv_scheffinit(
        nmaxr=nr, nmaxz=nz, dr=sc.dr, dz=sc.dz, p0=p0, mass=st.mass, wavel=st.wavel,
        rq=sc.rq, box=int(sc.box), nbunches=sc.nbunches, distadjbeam=sc.distadjbeam,
        rssq=sc.rssq, zzs=sc.zzs, ers=sc.ers, ezs=sc.ezs)
    sc.n_init += 1
    sc.table_nmax = (nr, nz)


class SpaceChargeSetupTrv:
    """Card 24: rings of charge (positive current) or Coulomb's law (negative current, D36).
    ``data`` as RdDeck stores it."""

    iscollective = True
    isthick = False

    def __init__(self, data, state: TrvState):
        self.data = [float(v) for v in data]
        self.state = state

    def track(self, particles):
        st, d = self.state, self.data
        if st.sc is None:
            st.sc = ScState()
        sc = st.sc
        rows = indx(particles)
        totq = _seqsum(_get(particles, "charge_ratio")[rows]) if len(rows) else 0.0   # TOTQ
        if d[1] == 0 or totq == 0:
            sc.scheffcalc = False
            return
        sc.scheffcalc = True
        sc.coulomblaw = d[1] < 0
        if sc.coulomblaw:
            sc.dschmin = d[2]                                 # DSCHMIN = DATA(I+2)
        ibeam = abs(d[1])
        if totq < 0:
            ibeam = -ibeam
        sc.ibeam = ibeam
        beamq = _div(ibeam, st.freq)                          # BEAMQ = IBEAM / FREQ
        sc.rq = _div(beamq, Q0 * totq)                        # RQ = BEAMQ / (Q0 * TOTQ)
        if sc.coulomblaw:
            return                                            # (no mesh: NMAXR... not read)
        sc.nmaxr, sc.nmaxz = int(d[4]), int(d[5])
        sc.nbunches = int(d[6])
        sc.box = d[7] != 0
        if d[8] != 0:
            sc.dtadj = d[8]
        elif st.freq != 0:
            sc.dtadj = _div(1.0, st.freq)
        else:
            sc.dtadj, sc.nbunches = 0.0, 0
        sc.dcbeam = d[9] != 0
        sc.dr, sc.dz = d[2], d[3]
        checkmesh(particles, st, rows)                        # ADJOURNINDX; CHECKMESH


class SpaceChargeTrv:
    """SPACECHARGES(DLEN) with the rings-of-charge model (SCHEFF)."""

    iscollective = True
    isthick = False

    def __init__(self, dlen: float, state: TrvState, nelm: int):
        self.dlen, self.state, self.nelm = float(dlen), state, int(nelm)

    def track(self, particles):
        st = self.state
        sc = st.sc
        if sc is None or not sc.scheffcalc:
            return
        rows = indx(particles)                                # ADJOURNINDX
        avg_rms(particles, st, rows)                          # AVGOUTPUT, RMSOUTPUT
        if st.recorder is not None:
            st.recorder(2)
        if sc.coulomblaw:
            self._clasch(particles, st, sc, rows)
            if st.recorder is not None:
                st.recorder(3)
            return
        checkmesh(particles, st, rows)
        if sc.table_nmax != (sc.nmaxr, sc.nmaxz):
            # a later card 24 changed NMAXR/NMAXZ and CHECKMESH kept the old tables: TRAVEL
            # then indexes ERS/EZS with the new sizes (out of their bounds)
            raise NotImplementedError("card 24 changed NMAXR/NMAXZ without a new SCHEFFINIT")
        p0 = float(_get(particles, "p0c")[0])
        nkilled = np.zeros(1, dtype=np.int64)
        status = _kernels(particles._context).trv_scheff(
            part=particles, indx=rows, ngood=len(rows), dlen=self.dlen, p0=p0, mass=st.mass,
            wavel=st.wavel, nmaxr=sc.nmaxr, nmaxz=sc.nmaxz, dr=sc.dr, dz=sc.dz,
            rssq=sc.rssq, zzs=sc.zzs, ers=sc.ers, ezs=sc.ezs, xc=st.xc, yc=st.yc,
            dphic=st.dphic, x2c=st.x2c, y2c=st.y2c, rq=sc.rq, nbunches=sc.nbunches,
            distadjbeam=sc.distadjbeam, dcbeam=int(sc.dcbeam), nelm=self.nelm,
            nkilled=nkilled)
        if status != 0:
            raise RuntimeError(f"SCHEFF: mesh index out of range (code {status}); TRAVEL reads "
                               "outside its arrays here")
        if st.recorder is not None:
            st.recorder(3)

    def _clasch(self, particles, st, sc, rows):
        """CLASCH(DLEN): O(N^2) over all NORAYS rows in TRAVEL's order."""
        order = np.argsort(_get(particles, "particle_id"), kind="stable").astype(np.int64)
        n = len(order)
        p0 = float(_get(particles, "p0c")[0])
        scratch = [np.zeros(n) for _ in range(4)]
        _kernels(particles._context).trv_clasch(
            part=particles, rows=order, norays=n, dlen=self.dlen, p0=p0, mass=st.mass,
            twopifreq=twopifreq_from_freq(st.freq), freq=st.freq, xc=st.xc, yc=st.yc,
            dphic=st.dphic, ngood=len(rows), dschmin=sc.dschmin, ibeam=sc.ibeam,
            nelm=self.nelm, fx=scratch[0], fy=scratch[1], fz=scratch[2], z=scratch[3])
