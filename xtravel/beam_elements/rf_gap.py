# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""RFGap: native xsuite RF gap, prototype for xtrack (D27, docs/proposals/rf_gap.md).

Bootstrapped from ``xt.Cavity``: same fields, same kernel function and the same Python behaviour
(frequency / harmonic exclusivity, deprecated ``lag``), so that with the gap physics off it tracks
bit for bit as ``xt.Cavity`` (checked by tests/test_rf_gap.py). Written in xtrack's conventions so
that moving it to xtrack is mechanical: no TRAVEL constants, no *Trv frame.
"""
import xobjects as xo
import xtrack as xt
from xtrack.beam_elements._common import _HasIntegrator, _HasModelRF, _NOEXPR_FIELDS


class RFGap(_HasModelRF, _HasIntegrator, xt.BeamElement):
    """RF gap (native xsuite conventions).

    Parameters: as ``xt.Cavity`` (length, voltage [V], frequency [Hz] or harmonic, phase [rad],
    lag [deg, deprecated], absolute_time, num_kicks, model, integrator), plus

    * ``radial_model``: 0 (default) no radial dependence, as ``xt.Cavity``; 1: thin Panofsky gap,
      energy gain ``V T I0(K r) sin(psi)`` and RF (de)focusing with ``I1(K r)/(K r)`` at the mid-gap
      velocity, K = 2 pi f / (beta0 gamma0 c);
    * ``transit_time_factor``: T (default 1), used only by the gap physics;
    * ``update_p0c``: 0 (default) or 1: the reference momentum follows the reference particle
      (zeta = 0, on axis) through the gap.

    With the defaults the element tracks bit for bit as ``xt.Cavity``. The gap physics
    (``radial_model`` or ``update_p0c`` not 0) needs ``length = 0`` and cannot backtrack.
    """

    isthick = True
    has_backtrack = True
    allow_loss_refinement = True
    allow_kernel_compilation = True     # prototype: no prebuilt kernels

    _xofields = {**xt.Cavity._xofields,
                 'radial_model': xo.Int64,
                 'transit_time_factor': xo.Float64,
                 'update_p0c': xo.Int64}

    _extra_c_sources = ['#include "xtravel/beam_elements/elements_src/rf_gap.h"']

    _rename = dict(xt.Cavity._rename)
    _default_frequency = 0.0
    _default_harmonic = 0.0
    _noexpr_fields = _NOEXPR_FIELDS

    def __init__(self, **kwargs):
        if '_xobject' in kwargs and kwargs['_xobject'] is not None:
            self.xoinitialize(**kwargs)
            return
        props = {k: kwargs.pop(k, None) for k in ('model', 'integrator', 'frequency', 'harmonic', 'lag')}
        kwargs.setdefault('transit_time_factor', 1.0)
        if (kwargs.get('radial_model', 0) or kwargs.get('update_p0c', 0)) and kwargs.get('length', 0) != 0:
            raise ValueError("RFGap: radial_model and update_p0c need a thin gap (length = 0)")
        if kwargs.get('radial_model', 0) not in (0, 1):
            raise ValueError("RFGap: radial_model must be 0 or 1")
        self.xoinitialize(**kwargs)
        for k, v in props.items():          # trigger the properties, as xt.Cavity does
            if v is not None:
                setattr(self, k, v)

    # Same Python behaviour as xt.Cavity (frequency/harmonic exclusivity, deprecated lag).
    def track(self, particles, *args, **kwargs):
        if self.harmonic != 0:
            raise RuntimeError("RFGap cannot be used in standalone tracking when harmonic is not "
                               "zero: use it within a Line or set frequency instead.")
        return super().track(particles, *args, **kwargs)

    frequency = xt.Cavity.frequency
    lag = xt.Cavity.lag
    harmonic = xt.Cavity.harmonic
