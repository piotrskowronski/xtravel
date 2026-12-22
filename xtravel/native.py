"""M4: replace *Trv elements of a line by native xsuite elements, one effect at a time (D25).

A swapped element sits between frame converters: ``ToNativeTrv``, the native element(s),
``ToTravelTrv``; everything else stays in the TRAVEL frame (D12). Consecutive swapped elements
share one pair of converters.

Swaps (``swap_line(line, drift=...)``):

* ``drift="expanded"`` / ``"exact"``: every ``DriftTrv`` (card 3, and card 4 with B = 0) becomes
  one ``xt.Drift`` of the same length (``n_half_steps`` half sections of FLL / NS / 2) with
  ``model`` 1 (expanded) or 2 (exact).
* ``drift="roundtrip"``: the converters only, around the unchanged ``DriftTrv`` (cost of the
  frame conversion itself).
"""
from __future__ import annotations

import xtrack as xt

from .beam_elements import DriftTrv, ToNativeTrv, ToTravelTrv

DRIFT_MODELS = ("expanded", "exact")     # xt.Drift models (kernel model 1, 2)


def _native_drift(el: DriftTrv, how: str):
    if how == "roundtrip":
        return [el]
    length = el.length / el.ns * 0.5 * el.n_half_steps
    return [xt.Drift(length=length, model=how)]


def swap_line(line: xt.Line, drift: str | None = None) -> xt.Line:
    """A new xt.Line with the requested swaps; ``line`` is not modified (its collective
    elements, which hold the shared TRAVEL state, are reused: track only one of the two)."""
    if drift is not None and drift not in DRIFT_MODELS + ("roundtrip",):
        raise ValueError(f"drift must be expanded, exact or roundtrip, not {drift!r}")
    elements, names = [], []
    native_freq = None                    # TWOPIFREQ of the open native section, else None

    def close():
        nonlocal native_freq
        if native_freq is not None:
            elements.append(ToTravelTrv(twopifreq=native_freq))
            names.append(f"to_travel_{len(elements)}")
            native_freq = None

    for name in line.element_names:
        el = line.element_dict[name]
        if drift is not None and isinstance(el, DriftTrv):
            if native_freq is not None and native_freq != el.twopifreq:
                close()
            if native_freq is None:
                native_freq = float(el.twopifreq)
                elements.append(ToNativeTrv(twopifreq=native_freq))
                names.append(f"to_native_{len(elements)}")
            new = _native_drift(el, drift)
            if drift == "roundtrip":      # converters around each DriftTrv, which needs TRAVEL frame
                elements.append(ToTravelTrv(twopifreq=native_freq))
                names.append(f"to_travel_{len(elements)}")
                native_freq = None
            for i, e in enumerate(new):
                elements.append(e)
                names.append(name if len(new) == 1 else f"{name}_{i}")
            continue
        close()
        elements.append(el)
        names.append(name)
    close()
    out = xt.Line(elements=elements, element_names=names)
    out.config.XTRACK_GLOBAL_XY_LIMIT = None
    return out
