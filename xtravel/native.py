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
* ``"roundtrip"`` (drift or quad): the converters only, around the unchanged ``*Trv`` element
  (cost of the frame conversion itself).
"""
from __future__ import annotations

import xtrack as xt

from .beam_elements import DriftTrv, QuadrupoleTrv, ToNativeTrv, ToTravelTrv
from .constants import CLIGHT

DRIFT_MODELS = ("expanded", "exact")     # xt.Drift models (kernel model 1, 2)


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


def swap_line(line: xt.Line, drift: str | None = None, quad: str | None = None,
              quad_kicks: int = 0) -> xt.Line:
    """A new xt.Line with the requested swaps; ``line`` is not modified (its collective
    elements, which hold the shared TRAVEL state, are reused: track only one of the two)."""
    if drift is not None and drift not in DRIFT_MODELS + ("roundtrip",):
        raise ValueError(f"drift must be expanded, exact or roundtrip, not {drift!r}")
    if quad is not None and quad != "roundtrip" and quad not in xt.Quadrupole.get_available_models():
        raise ValueError(f"quad must be roundtrip or an xt.Quadrupole model, not {quad!r}")
    swaps = []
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
        freq = float(el.twopifreq)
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
