"""M4: replace *Trv elements of a line by native xsuite elements, one effect at a time (D25).

A swapped element sits between frame converters: ``ToNativeTrv``, the native element(s),
``ToTravelTrv``; everything else stays in the TRAVEL frame (D12). Consecutive swapped elements
share one pair of converters.

Swaps (``swap_line(line, drift=..., quad=...)``):

* ``drift="expanded"`` / ``"exact"``: every ``DriftTrv`` (card 3, and card 4 with B = 0) becomes
  one ``xt.Drift`` of the same length (``n_half_steps`` half sections of FLL / NS / 2) with
  that model.
* ``quad=<xt.Quadrupole model>`` (e.g. ``"mat-kick-mat"``, ``"drift-kick-drift-exact"``): every
  ``QuadrupoleTrv`` becomes a ``GradientQuadrupole`` of the same length: an ``xt.Quadrupole``
  whose k1 is set from TRAVEL's gradient BSTRENGTH / PAPER [T/m] and the reference momentum at the
  moment of tracking (P0 changes at every cavity; TRAVEL fixes the gradient). ``quad_kicks``:
  ``num_multipole_kicks`` (for the drift-kick-drift models).
* ``gap="cavity"`` / ``"panofsky"``: every ``CavityTrv`` (card 22) becomes a ``NativeGap``: a thin
  ``RFGap`` (native, D28) whose phase is TRAVEL's synchronous phase (DPHI, or RFPHI with card 21,
  computed by the original ``CavityTrv`` from the shared state) and whose reference follows the
  synchronous particle (``update_p0c=1``). ``"cavity"``: ``radial_model=0`` (xt.Cavity's
  longitudinal kick only); ``"panofsky"``: ``radial_model=1`` (gap physics, K with gamma).
* ``"roundtrip"`` (drift, quad or gap): the converters only, around the unchanged ``*Trv`` element
  (cost of the frame conversion itself).
"""
from __future__ import annotations

import xtrack as xt

import math

import numpy as np

from .beam_elements import (DriftTrv, QuadrupoleTrv, RFGap, ToNativeTrv, ToTravelTrv,
                             twopifreq_from_freq)
from .beam_elements.cavity_trv import CavityTrv, TrvState
from .constants import CLIGHT

DRIFT_MODELS = ("expanded", "exact")     # xt.Drift models (kernel model 1, 2)
GAP_MODELS = {"cavity": 0, "panofsky": 1}  # RFGap radial_model


class GradientQuadrupole:
    """``xt.Quadrupole`` with a fixed gradient [T/m] (native frame, p0c in GeV as ToNativeTrv
    leaves it): k1 = G c 1e-9 q0 / P0 is set from the particles' P0 before every track, so each
    particle sees K^2 = k1 chi / (1 + delta) = G c 1e-9 q / P (TRAVEL's CAYSQ for chi = q/q0,
    i.e. particles of the reference mass)."""

    iscollective = True
    isthick = True

    def __init__(self, length: float, gradient: float, model: str, num_multipole_kicks: int = 0):
        self.length, self.gradient = float(length), float(gradient)
        kw = {"num_multipole_kicks": int(num_multipole_kicks)} if num_multipole_kicks else {}
        self.quad = xt.Quadrupole(length=self.length, k1=0.0, model=model, **kw)

    def track(self, particles):
        ctx = particles._context
        p0 = float(ctx.nparray_from_context_array(particles.p0c)[0])
        self.quad.k1 = self.gradient * CLIGHT * 1e-9 * float(particles.q0) / p0
        self.quad.track(particles)


class NativeGap:
    """Card 22 with the native ``RFGap`` (native frame, p0c and mass0 in GeV as ToNativeTrv leaves
    them, so the voltage is in GV, times sign(CHARGE): see __init__). The phase comes from
    TRAVEL's own bookkeeping
    (``CavityTrv.synchronous_phase``: DPHI, or RFPHI from WC with card 21), so that only the gap
    physics changes. TRAVEL's gain is ``cos(HARM phi + ALPHA)``, RFGap's ``sin(phase - 2 pi f tau)``
    with ``tau = -phi / (2 pi FREQ)`` in this frame: phase = ALPHA + pi/2, f = HARM FREQ."""

    iscollective = True
    isthick = False

    def __init__(self, cav: CavityTrv, radial_model: int):
        self.cav = cav
        # TRAVEL multiplies by the signed charge state (CORD(8), CHARGE: -1 for H-, whose decks
        # have negative VOLT); xt.Cavity / RFGap by |q0| charge_ratio = sign(q0) CORD(8) in the
        # native frame (charge_ratio = CORD(8)/CHARGE): so voltage = sign(CHARGE) VOLT.
        sign = math.copysign(1.0, cav.state.charge)
        self.gap = RFGap(voltage=sign * cav.volt * 1e-9, frequency=cav.harm * cav.state.freq,
                         radial_model=int(radial_model), update_p0c=1)
        self.fixed_phases = None     # N3 frozen: iterator of ALPHA computed in advance, or None

    def track(self, particles):
        ctx = particles._context
        state = np.asarray(ctx.nparray_from_context_array(particles.state))
        alive = state > 0
        if not alive.any():                                   # IF (NGOOD <= 0) RETURN
            return
        p0 = float(ctx.nparray_from_context_array(particles.p0c)[0])
        self.gap.frequency = self.cav.harm * self.cav.state.freq       # FREQ now (card 2)
        if self.fixed_phases is not None:                    # N3: phase fixed in advance
            alpha = next(self.fixed_phases)
        else:
            alpha = self.cav.synchronous_phase(p0)
        self.gap.phase = alpha + math.pi / 2
        self.gap.track(particles)
        # TRAVEL sets P0 = NEWP0 for every row; RFGap updates the alive ones only
        p0c = np.asarray(ctx.nparray_from_context_array(particles.p0c))
        state = np.asarray(ctx.nparray_from_context_array(particles.state))
        alive = state > 0
        if alive.any() and not alive.all():
            new = p0c[alive][0]
            p0c[~alive] = new
            particles._p0c[:] = ctx.nparray_to_context_array(p0c)


def _native_drift(el: DriftTrv, how: str):
    if how == "roundtrip":
        return [el]
    length = el.length / el.ns * 0.5 * el.n_half_steps
    return [xt.Drift(length=length, model=how)]


def _native_quad(el: QuadrupoleTrv, how: str, kicks: int):
    if how == "roundtrip":
        return [el]
    length = el.length / el.ns * 0.5 * el.n_half_steps
    return [GradientQuadrupole(length, el.bstrength / el.raper, how, kicks)]


def _native_gap(el: CavityTrv, how: str):
    if how == "roundtrip":
        return [el]
    return [NativeGap(el, GAP_MODELS[how])]


def swap_line(line: xt.Line, drift: str | None = None, quad: str | None = None,
              quad_kicks: int = 0, gap: str | None = None) -> xt.Line:
    """A new xt.Line with the requested swaps; ``line`` is not modified (its collective
    elements, which hold the shared TRAVEL state, are reused: track only one of the two)."""
    if drift is not None and drift not in DRIFT_MODELS + ("roundtrip",):
        raise ValueError(f"drift must be expanded, exact or roundtrip, not {drift!r}")
    if quad is not None and quad != "roundtrip" and quad not in xt.Quadrupole.get_available_models():
        raise ValueError(f"quad must be roundtrip or an xt.Quadrupole model, not {quad!r}")
    if gap is not None and gap not in tuple(GAP_MODELS) + ("roundtrip",):
        raise ValueError(f"gap must be cavity, panofsky or roundtrip, not {gap!r}")
    swaps = []
    if gap is not None:
        swaps.append((CavityTrv, gap, lambda el: _native_gap(el, gap)))
    if drift is not None:
        swaps.append((DriftTrv, drift, lambda el: _native_drift(el, drift)))
    if quad is not None:
        swaps.append((QuadrupoleTrv, quad, lambda el: _native_quad(el, quad, quad_kicks)))

    elements, names = [], []
    native_freq = None                    # TWOPIFREQ of the open native section, else None

    def open_(freq):
        nonlocal native_freq
        native_freq = freq
        elements.append(ToNativeTrv(twopifreq=freq))
        names.append(f"to_native_{len(elements)}")

    def close():
        nonlocal native_freq
        if native_freq is not None:
            elements.append(ToTravelTrv(twopifreq=native_freq))
            names.append(f"to_travel_{len(elements)}")
            native_freq = None

    for name in line.element_names:
        el = line.element_dict[name]
        swap = next((s for s in swaps if isinstance(el, s[0])), None)
        if swap is None:
            close()
            elements.append(el)
            names.append(name)
            continue
        _, how, make = swap
        freq = (float(el.twopifreq) if hasattr(el, "twopifreq")
                else twopifreq_from_freq(el.state.freq))
        if native_freq is not None and native_freq != freq:
            close()
        if native_freq is None:
            open_(freq)
        new = make(el)
        if how == "roundtrip":             # converters around each *Trv element (TRAVEL frame)
            close()
        for i, e in enumerate(new):
            elements.append(e)
            names.append(name if len(new) == 1 else f"{name}_{i}")
    close()
    out = xt.Line(elements=elements, element_names=names)
    out.config.XTRACK_GLOBAL_XY_LIMIT = None
    return out


def set_reference(line: xt.Line, reference: str):
    """N3: ``"beam"`` (TRAVEL: gap phases follow the beam mean energy WC) or ``"synchronous"`` (WC
    replaced by the synchronous energy: phases independent of the beam). Sets the TrvState shared
    by the line's elements and returns it (its ``gap_phases`` logs ALPHA of every gap)."""
    if reference not in ("beam", "synchronous"):
        raise ValueError(f"reference must be beam or synchronous, not {reference!r}")
    states = {id(e.state): e.state for e in line.element_dict.values()
              if isinstance(getattr(e, "state", None), TrvState)}
    for e in line.element_dict.values():
        if isinstance(e, NativeGap):
            states[id(e.cav.state)] = e.cav.state
    if len(states) != 1:
        raise RuntimeError(f"expected one TrvState in the line, found {len(states)}")
    state = next(iter(states.values()))
    state.reference = reference
    return state


def freeze_gap_phases(line: xt.Line, phases):
    """N3: every NativeGap of ``line`` takes its phase, in passage order, from ``phases`` (ALPHA
    [rad], e.g. the ``gap_phases`` of a synchronous-reference run) instead of TRAVEL's bookkeeping."""
    it = iter([float(a) for a in phases])
    gaps = [e for e in line.element_dict.values() if isinstance(e, NativeGap)]
    for g in gaps:
        g.fixed_phases = it
    return len(gaps)

