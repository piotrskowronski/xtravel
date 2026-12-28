# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Card 31: decay of pions and muons (Decay.f90, d452ecc); random (D39, D42).

Card 31 (RayRun): DATA /= 0 turns DECAYON on when the beam holds a particle whose mass is within
1 % of the pion or the muon mass (dead ones counted too); 0 turns it off. While DECAYON, every
section that calls SPACECHARGES(DLEN) calls DECAY(DLEN) right after it (before RFPHASE): drift,
quadrupole (and its fringes), bend, sextupole, octupole, solenoid, absorber, column, cards 40-71.

DECAY(DZ), per particle (storage order), alive at entry:
* muon (mass within 2 %): decays with probability 1 - exp(-DZ / (c tau_mu P1 / m_mu)) into an
  electron (three-body: electron energy from the Michel spectrum by the closed-form inverse);
* pion (within 2 %, after the muon block): likewise with tau_pi into a muon (two-body, P* fixed).
The decay product is emitted isotropically in the rest frame, boosted along the parent direction
(BETAP, GAMMAP of the parent), and rotated into the lab frame; x', y' = PLAB(1:2) / PC,
dp = (PC - P0) / P0 with PC = SQRT(PR^2 + PZS^2) (Q54), mass set to the product's.
PLAB(3) <= 0: stopped. TRAVEL reseeds from the OS at every call (Q50); xtravel draws from its
generator, all XRAY first, then the angles of the decaying particles (D39: the stream differs)."""
from __future__ import annotations

import numpy as np

from ..constants import CLIGHT, MASSEL, MASSMU, MASSPI, TAUMU, TAUPI, TWOPI
from .cavity_trv import TrvState
from .random_trv import kill, rng


def _consts():
    massn = 0.0
    pstar = (np.sqrt((MASSPI**2 - (MASSMU + massn)**2) * (MASSPI**2 - (MASSMU - massn)**2))
             / (2.0 * MASSPI))
    ecstar = (MASSPI**2 + MASSMU**2 - massn**2) / (2.0 * MASSPI)
    m2 = MASSMU * MASSMU
    m3 = m2 * MASSMU
    cn = MASSEL * (-0.25 * m2 + (MASSEL**2) * (1 - MASSEL / MASSMU)) + m3 / 16.
    return dict(pstar=pstar, ecstar=ecstar, m3=m3, cc1=0.25 * m2,
                cc2=27. * m3 / (256. * cn), cc3=1. / 3.,
                cc4=9. * np.sqrt(m3) / (16 * np.sqrt(3 * cn)), cc5=np.sqrt(MASSMU * cn / 3.) * 2,
                const3=CLIGHT * TAUMU / MASSMU, const2=CLIGHT * TAUPI / MASSPI)


_C = _consts()


def decayable(mass) -> int:
    """NPIONS of card 31: masses within 1 % of the pion or the muon mass (dead included)."""
    m = np.asarray(mass, dtype=float)
    return int(np.sum(np.abs((m - MASSPI) / MASSPI) <= 0.01)
               + np.sum(np.abs((m - MASSMU) / MASSMU) <= 0.01))


class DecayFlagTrv:
    """Card 31: DECAYON = DATA /= 0 and a decayable particle in the beam."""

    iscollective = True
    isthick = False
    length = 0.0

    def __init__(self, on: bool, state: TrvState):
        self.on, self.state = bool(on), state

    def track(self, particles):
        on = self.on
        if on:
            chi = particles._context.nparray_from_context_array(particles.chi)
            on = decayable(chi) > 0
        self.state.decayon = on


def _frame(xp, yp, xx_prev):
    """V(1:3, 1:3) of DECAY for the decaying particles in TRAVEL's order: V3 the parent direction,
    V1 = XX x V3, V2 = V1 x V3, then normalised. XX = z if x' + y' > 1e-9, else y if
    x' + V33 > 1e-9, else x if y' + V33 > 1e-9, else unchanged: the unnormalised V1 of the previous
    decaying particle of this DECAY call (``xx_prev`` from the muon block, 0 at the call's start;
    -finit-local-zero), Q54. Returns the frame and the XX left for the next particle."""
    v31, v32 = xp, yp
    v33 = np.sqrt(np.abs(1 - v31 * v31 - v32 * v32))
    c1 = v31 + v32 > 1.e-9
    c2 = ~c1 & (v31 + v33 > 1.e-9)
    c3 = ~c1 & ~c2 & (v32 + v33 > 1.e-9)
    x1, x2, x3 = c3.astype(float), c2.astype(float), c1.astype(float)
    v11 = x2 * v33 - x3 * v32
    v12 = x3 * v31 - x1 * v33
    v13 = x1 * v32 - x2 * v31
    none = np.flatnonzero(~(c1 | c2 | c3))
    for i in none:                             # rare: sequential, in order
        a, b, c = xx_prev if i == 0 else (v11[i - 1], v12[i - 1], v13[i - 1])
        v11[i] = b * v33[i] - c * v32[i]
        v12[i] = c * v31[i] - a * v33[i]
        v13[i] = a * v32[i] - b * v31[i]
    xx_next = (v11[-1], v12[-1], v13[-1]) if len(v11) else xx_prev
    v21 = v12 * v33 - v13 * v32
    v22 = v13 * v31 - v11 * v33
    v23 = v11 * v32 - v12 * v31
    out = []
    for a, b, c in ((v11, v12, v13), (v21, v22, v23), (v31, v32, v33)):
        n = 0.
        n = n + a * a
        n = n + b * b
        n = n + c * c
        n = np.sqrt(n)
        out.append((a / n, b / n, c / n))
    return out, xx_next


class DecayTrv:
    """DECAY(DZ) if DECAYON (set by card 31 at run time)."""

    iscollective = True
    isthick = False
    length = 0.0

    def __init__(self, dz: float, state: TrvState, nelm: int):
        self.dz, self.state, self.nelm = float(dz), state, int(nelm)

    def _decay(self, rows, cols, p0, parent_m, tau_c, muon):
        # self._xx: DECAY's local XX, carried from one decaying particle to the next
        """Decay of ``rows`` (parents of mass ``parent_m``); returns the rows to kill."""
        r = rng(self.state)
        p1 = p0 * (1.0 + cols["delta"][rows])
        ctaubg = tau_c * p1
        with np.errstate(all="ignore"):
            probab = np.where(ctaubg > 1e-20, 1.0 - np.exp(-self.dz / ctaubg), 1.0)
        xray = r.uniform(len(rows))
        dec = rows[xray <= probab]
        if len(dec) == 0:
            return dec
        u = r.uniform((len(dec), 3 if muon else 2))
        with np.errstate(all="ignore"):
            rdm = u[:, 0]
            t = np.arccos(1. - 2. * rdm)
            cost = 1. - 2. * rdm
            sint = np.sin(t)
            phi = TWOPI * u[:, 1]
            cosphi, sinphi = np.cos(phi), np.sin(phi)
            ((v11, v12, v13), (v21, v22, v23), (v31, v32, v33)), self._xx = _frame(
                cols["px"][dec], cols["py"][dec], self._xx)
            m = cols["chi"][dec]
            pp = p0 * (1.0 + cols["delta"][dec])
            betap = pp / np.sqrt(pp**2 + m**2)
            gammap = np.sqrt(1.0 + (pp / m)**2)
            if muon:
                c = _C
                uu = u[:, 2]
                u2 = uu * uu
                u3 = u2 * uu
                vc1 = (c["cc4"] * uu + np.sqrt(c["cc2"] * u2 - u3))**c["cc3"]
                vc2 = c["cc1"] + (c["cc5"] * uu) / vc1 + c["cc5"] * vc1
                vc3 = np.sqrt(vc2)
                ekel = np.where(uu > 0., 0.25 * MASSMU + 0.5 * vc3
                                - 0.5 * np.sqrt(3 * c["cc1"] - vc2 + 0.25 * c["m3"] / vc3), 0.)
                ec = ekel + MASSEL
                ps = np.sqrt(ec * ec - MASSEL * MASSEL)
            else:
                ec, ps = _C["ecstar"], _C["pstar"]
            pr = ps * sint
            pz = ps * cost
            pzs = gammap * pz + betap * gammap * ec
            pxs = pr * cosphi
            pys = pr * sinphi
            pc = np.sqrt(pr**2 + pzs**2)
            pl1 = pxs * v11 + pys * v21 + pzs * v31
            pl2 = pxs * v12 + pys * v22 + pzs * v32
            pl3 = pxs * v13 + pys * v23 + pzs * v33
        ok = ~(pl3 <= 0)
        k = dec[ok]
        cols["px"][k] = pl1[ok] / pc[ok]
        cols["py"][k] = pl2[ok] / pc[ok]
        cols["delta"][k] = (pc[ok] - p0) / p0
        cols["chi"][k] = MASSEL if muon else MASSMU
        return dec[~ok]

    def track(self, particles):
        if not self.state.decayon:
            return
        ctx = particles._context
        get = lambda n: np.asarray(ctx.nparray_from_context_array(getattr(particles, n))).copy()
        order = np.argsort(get("particle_id"), kind="stable")    # TRAVEL storage order
        alive = get("state")[order] > 0
        cols = {n: get(n) for n in ("px", "py", "delta", "chi")}
        p0 = float(get("p0c")[0])
        self._xx = (0.0, 0.0, 0.0)
        m = cols["chi"][order]
        rows_mu = order[alive & (np.abs((m - MASSMU) / MASSMU) < 0.02)]
        rows_pi = order[alive & ~(np.abs((m - MASSPI) / MASSPI) > 0.02)]
        dead = [self._decay(rows_mu, cols, p0, MASSMU, _C["const3"], True)]
        dead.append(self._decay(rows_pi, cols, p0, MASSPI, _C["const2"], False))
        for n, a in cols.items():
            getattr(particles, "_delta" if n == "delta" else n)[:] = ctx.nparray_to_context_array(a)
        kill(particles, np.concatenate(dead), self.nelm)
