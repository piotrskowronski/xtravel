# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""TRAVEL card 12 (reference particle definition) and card 96 (centre the beam)."""
import math

import xobjects as xo
import xtrack as xt

from ._sources import trv_sources
from .bend_trv import _TrvFlags
from .cavity_trv import TrvState


class RefParticleTrvKick(_TrvFlags, xt.BeamElement):
    """Card 12 particle loop (RAYCALC12); the fields are set by `RefParticleTrv`."""
    _xofields = {'dphi': xo.Float64, 'newp0': xo.Float64}
    _extra_c_sources = trv_sources("ref_particle_trv.h")


class RefParticleTrv:
    """Card 12 as RayRun runs it. ``data`` = DATA(I:I+9) (deck.card_data): X0, X'0, Y0, Y'0 (read,
    unused), NEWPHI0 [rad], P0 [GeV/c], kinetic energy [GeV] (overrides P0 if /= 0), CHARGE, MASS.

        DPHI = PHI0 - NEWPHI0; CHARGE = DATA(I+8); MASS = DATA(I+9)
        NEWP0 = DATA(I+6); IF (DATA(I+7) /= 0) NEWP0 = AMOMENT(DATA(I+7), MASS)
        alive: CORD(5) += DPHI; CORD(6) = (P0 (1 + CORD(6)) - NEWP0) / NEWP0
        P0 = NEWP0; PHI0 = NEWPHI0

    CHARGE and MASS are the global reference values (cavity, space charge, RF phase: TrvState;
    drift, quadrupole, bend, solenoid kernels: the particles' mass0, q0), not the particles'
    CORD(8), CORD(9); a card with fewer than 10 words sets them to 0 (Q33). Not
    ISPHYSICAL: no OPTIONS block (WC keeps the old value until the next AVGOUTPUT)."""

    iscollective = True
    isthick = False

    def __init__(self, data, state: TrvState):
        self.newphi0 = float(data[5])
        self.p0 = float(data[6])
        self.w = float(data[7])
        self.charge = float(data[8])
        self.mass = float(data[9])
        self.state = state

    def track(self, particles):
        st = self.state
        dphi = st.phi0 - self.newphi0
        st.charge, st.mass = self.charge, self.mass
        newp0 = self.p0
        if self.w != 0:
            e, m = self.w, self.mass
            with_nan = e * (2.0 * m + e)                      # AMOMENT: SQRT(E * (2 M + E))
            newp0 = math.sqrt(with_nan) if with_nan >= 0 else math.nan
        RefParticleTrvKick(dphi=dphi, newp0=newp0, _context=particles._context).track(particles)
        particles._p0c[:] = newp0                             # P0 = NEWP0 (raw, every row)
        # MASS and CHARGE of the kernels (D12: mass0, q0 hold TRAVEL's MASS, CHARGE); xtrack sets
        # these scalars raw (no derived quantity is recomputed)
        particles.mass0 = self.mass
        particles.q0 = self.charge
        st.phi0 = self.newphi0


class CentreTrvKick(_TrvFlags, xt.BeamElement):
    """Card 96 particle loop (RAYCALC96); the means are set by `CentreTrv`."""
    _xofields = {'fx': xo.Int64, 'fxp': xo.Int64, 'fy': xo.Int64, 'fyp': xo.Int64,
                 'fphi': xo.Int64, 'xc': xo.Float64, 'xpc': xo.Float64, 'yc': xo.Float64,
                 'ypc': xo.Float64, 'dphic': xo.Float64}
    _extra_c_sources = trv_sources("centre_trv.h")


class CentreTrv:
    """Card 96: subtract from x, x', y, y', phase (each where its word is /= 0) the means XC, XPC,
    YC, YPC, DPHIC of the last AVGOUTPUT (the OPTIONS block of the previous physical card, or
    TravMain's at the start), for the alive particles. ADDPHYSICAL('SHIFT'), ISPHYSICAL."""

    iscollective = True
    isthick = False

    def __init__(self, data, state: TrvState):
        self.flags = [int(float(v) != 0) for v in data[1:6]]
        self.state = state

    def track(self, particles):
        st = self.state
        fx, fxp, fy, fyp, fphi = self.flags
        CentreTrvKick(fx=fx, fxp=fxp, fy=fy, fyp=fyp, fphi=fphi, xc=st.xc, xpc=st.xpc, yc=st.yc,
                      ypc=st.ypc, dphic=st.dphic, _context=particles._context).track(particles)
