# copyright ################################# #
# This file is part of the Xtravel package.   #
# Licensed under the Apache License 2.0.      #
# ########################################### #
"""Independent NumPy model of the thin RF gap of ``RFGap`` (radial_model = 1), for validation.

Written in physical quantities (momenta and energies in eV, SciPy's Bessel functions), not in
the kernel's normalised variables, so that agreement with the C kernel checks the normalisation
as well as the formulas (docs/proposals/rf_gap.md).

``travel=True`` reproduces TRAVEL's approximations instead (card 22, ``Cavity.f90``): Bessel
argument without gamma (quirk Q24) and the truncated series XI0 (to a^3) and XI1OKR (to a^2).
With it, the model in the native frame must match ``CavityTrv`` in the TRAVEL frame up to the
frame-conversion rounding.
"""
from __future__ import annotations

import numpy as np
from scipy.special import i0 as _i0, i1 as _i1

C_LIGHT = 299792458.0


def _bessel(a, z, travel):
    """I0(z) and I1(z)/z, with a = (z/2)^2."""
    if travel:
        return 1.0 + a * (1.0 + a * (0.25 + a / 36.0)), 0.5 + a * (0.25 + a / 24.0)
    small = z < 1e-8
    zs = np.where(small, 1.0, z)
    return _i0(z), np.where(small, 0.5 + a / 4.0, _i1(zs) / zs)


def thin_gap(p: dict, voltage, frequency, phase, transit_time_factor=1.0, update_p0c=False,
             travel=False, k_without_gamma=None, truncated_series=None) -> dict:
    """Apply the gap to a dict of NumPy arrays (keys: x, y, px, py, zeta, delta, charge_ratio,
    chi, state, and scalars p0c, mass0, q0). Returns a new dict; lost particles get state -60.

    ``travel`` sets both TRAVEL approximations; ``k_without_gamma`` (Q24) and
    ``truncated_series`` select them one at a time."""
    out = {k: (np.array(v, dtype=float, copy=True) if np.ndim(v) else v) for k, v in p.items()}
    p0c, mass0, absq0 = float(p['p0c']), float(p['mass0']), abs(float(p['q0']))
    e0 = np.hypot(p0c, mass0)
    beta0, gamma0 = p0c / e0, e0 / mass0
    mass_ratio = p['charge_ratio'] / p['chi']
    m = mass0 * mass_ratio
    q = absq0 * p['charge_ratio']
    alive = p['state'] > 0

    P = p0c * (1.0 + p['delta']) * mass_ratio            # momentum [eV/c]
    Px, Py = p['px'] * p0c * mass_ratio, p['py'] * p0c * mass_ratio
    E = np.sqrt(P * P + m * m)
    W = E - m
    vt = voltage * transit_time_factor
    psi = phase - 2.0 * np.pi * frequency * (p['zeta'] / beta0) / C_LIGHT
    k_cell = 2.0 * np.pi * frequency / (beta0 * C_LIGHT)
    no_gamma = travel if k_without_gamma is None else k_without_gamma
    trunc = travel if truncated_series is None else truncated_series
    kk = k_cell if no_gamma else k_cell / gamma0
    r2 = p['x'] ** 2 + p['y'] ** 2
    a = 0.25 * kk * kk * r2
    bi0, bi1z = _bessel(a, np.sqrt(4.0 * a), trunc)

    dE = q * vt * bi0 * np.sin(psi)
    Wf = W + dE
    lost = alive & ~(Wf > 0)
    ok = alive & ~lost
    Wm = W + 0.5 * dE
    beta_m = np.sqrt(Wm * (2.0 * m + Wm)) / (m + Wm)
    g = q * vt * k_cell * np.cos(psi) * bi1z * (1.0 - beta_m * beta0) / beta_m   # dPx / x [eV/m]
    Ef = m + Wf
    Pf = np.sqrt(np.maximum(Wf * (Wf + 2.0 * m), 0.0))
    Pxf, Pyf = Px + g * p['x'], Py + g * p['y']

    new_p0c, zeta_scale = p0c, 1.0
    if update_p0c:
        w0 = p0c * p0c / (e0 + mass0) + absq0 * vt * np.sin(phase)
        new_p0c = float(np.sqrt(w0 * (w0 + 2.0 * mass0)))
        zeta_scale = (new_p0c / np.hypot(new_p0c, mass0)) / beta0
    out['delta'] = np.where(ok, Pf / (new_p0c * mass_ratio) - 1.0, p['delta'])
    out['px'] = np.where(ok, Pxf / (new_p0c * mass_ratio), p['px'])
    out['py'] = np.where(ok, Pyf / (new_p0c * mass_ratio), p['py'])
    out['zeta'] = np.where(ok, p['zeta'] * zeta_scale, p['zeta'])
    out['state'] = np.where(lost, -60, p['state'])
    out['p0c'] = new_p0c
    out['energy'] = np.where(ok, Ef, E)
    return out


def from_particles(particles) -> dict:
    """The dict ``thin_gap`` expects, from an ``xt.Particles`` (CPU context)."""
    d = {k: np.array(getattr(particles, k), dtype=float)
         for k in ('x', 'y', 'px', 'py', 'zeta', 'delta', 'charge_ratio', 'chi')}
    d['state'] = np.array(particles.state)
    d['p0c'], d['mass0'], d['q0'] = float(particles.p0c[0]), float(particles.mass0), float(particles.q0)
    return d
