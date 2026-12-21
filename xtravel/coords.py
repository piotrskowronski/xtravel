"""TRAVEL beam <-> xt.Particles (decision D12: two frames).

``frame="travel"`` (the frame of all *Trv elements) stores TRAVEL's own numbers,
unconverted, in the xt.Particles slots, so a round trip is exact by construction:

=============  ==========================  =====================================
slot           holds                       TRAVEL
=============  ==========================  =====================================
x, y           position [m]                CORD(1), CORD(3)
px, py         divergence x', y' [rad]     CORD(2), CORD(4)
zeta           RF phase delay phi [rad]    CORD(5)
delta          (P - P0)/P0                 CORD(6)
charge_ratio   charge state                CORD(8)
chi            rest mass [GeV]             CORD(9)
p0c            P0 [GeV/c]                  P0
mass0, q0      MASS [GeV], CHARGE          MASS, CHARGE
state          1 alive, LOST_TRV lost      CORD(7) == 0 / != 0
at_element     CORD(7) of lost particles   NELM, number of the physical element where lost
                                           (ADDPHYSICAL counter; -1: lost on input)
=============  ==========================  =====================================

``frame="native"`` gives standard xsuite coordinates (eV units, px = P_x/P0,
zeta = -beta0 c phi / (2 pi f)). Converting costs up to 1 ULP per round trip
(measured in docs/validation/m0_coordinates), which is why the *Trv elements
work in the TRAVEL frame and conversion happens only at frame boundaries.
"""
from __future__ import annotations

import numpy as np
import xtrack as xt

from .constants import CLIGHT, TWOPI
from .io import TravelBeam

LOST_TRV = -380          # xsuite state code for a particle TRAVEL flagged as lost


def particles_from_beam(beam: TravelBeam, frame: str = "travel", context=None) -> xt.Particles:
    c = beam.cord
    alive = c[:, 6] == 0
    common = dict(x=c[:, 0], y=c[:, 2], delta=c[:, 5],
                  state=np.where(alive, 1, LOST_TRV),
                  at_element=np.where(alive, 0, c[:, 6]).astype(np.int64))
    if frame == "travel":
        # xt.Particles derives rpp = 1/(1+delta), which divides by zero for particles that
        # FLAGDEAD killed for dp = -1; those values are never used (the particle is lost).
        with np.errstate(divide="ignore"):
            p = xt.Particles(_context=context, p0c=beam.p0, mass0=beam.mass, q0=beam.charge,
                             px=c[:, 1], py=c[:, 3], zeta=c[:, 4],
                             charge_ratio=c[:, 7], chi=c[:, 8], **common)
    elif frame == "native":
        beta0 = beam.p0 / np.sqrt(beam.p0**2 + beam.mass**2)
        charge_ratio = c[:, 7] / beam.charge
        p = xt.Particles(_context=context, p0c=beam.p0 * 1e9, mass0=beam.mass * 1e9,
                         q0=beam.charge,
                         px=c[:, 1] * (1 + c[:, 5]), py=c[:, 3] * (1 + c[:, 5]),
                         zeta=-beta0 * CLIGHT * c[:, 4] / _omega(beam.freq),
                         charge_ratio=charge_ratio, chi=charge_ratio * beam.mass / c[:, 8],
                         **common)
    else:
        raise ValueError(f"frame must be 'travel' or 'native', not {frame!r}")
    _check_untouched(p, common, frame)
    return p


def beam_from_particles(p: xt.Particles, template: TravelBeam, frame: str = "travel") -> TravelBeam:
    """Inverse of particles_from_beam; header fields other than P0 come from ``template``."""
    pid = np.asarray(p._context.nparray_from_context_array(p.particle_id))
    order = np.argsort(pid, kind="stable")   # xsuite moves lost particles to the end
    get = lambda name: np.asarray(p._context.nparray_from_context_array(getattr(p, name)))[order]
    n = len(order)
    cord = np.zeros((n, 9))
    alive = get("state") > 0
    cord[:, 0], cord[:, 2], cord[:, 5] = get("x"), get("y"), get("delta")
    cord[:, 6] = np.where(alive, 0, get("at_element"))
    if frame == "travel":
        p0 = float(get("p0c")[0])  # all particles share P0
        cord[:, 1], cord[:, 3], cord[:, 4] = get("px"), get("py"), get("zeta")
        cord[:, 7], cord[:, 8] = get("charge_ratio"), get("chi")
    elif frame == "native":
        p0 = float(get("p0c")[0]) / 1e9
        beta0 = p0 / np.sqrt(p0**2 + template.mass**2)
        cord[:, 1] = get("px") / (1 + cord[:, 5])
        cord[:, 3] = get("py") / (1 + cord[:, 5])
        cord[:, 4] = -get("zeta") * _omega(template.freq) / (beta0 * CLIGHT)
        cord[:, 7] = get("charge_ratio") * p.q0
        cord[:, 8] = get("charge_ratio") * (p.mass0 / 1e9) / get("chi")
    else:
        raise ValueError(f"frame must be 'travel' or 'native', not {frame!r}")
    return TravelBeam(p0=p0, phi0=template.phi0, freq=template.freq, mass=template.mass,
                      charge=template.charge, cord=cord, title=template.title,
                      date=template.date, time=template.time, real_dtype=template.real_dtype)


def _omega(freq: float) -> float:
    """TWOPIFREQ as RayRun sets it: 2 pi f, or 1 when FREQ = 0 (phase is then a time [s])."""
    return TWOPI * freq if freq != 0 else 1.0


def _check_untouched(p, common, frame):
    """xt.Particles must store the given coordinates as they are (no recomputation)."""
    order = np.argsort(np.asarray(p._context.nparray_from_context_array(p.particle_id)))
    for k in ("x", "y", "delta"):
        a = np.asarray(p._context.nparray_from_context_array(getattr(p, k)))[order]
        if not np.array_equal(np.asarray(a).view(np.uint64),
                              np.asarray(common[k], dtype=float).view(np.uint64)):
            raise RuntimeError(f"xt.Particles altered {k} in frame {frame!r}")
