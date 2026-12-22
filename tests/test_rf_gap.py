"""RFGap (native RF gap prototype, D27): with the gap physics off it must track exactly as xt.Cavity.

Bit-for-bit comparison of every particle coordinate over the xt.Cavity feature set: thin and thick,
all models, lag and phase, absolute time, harmonic in a Line, backtracking, ions, lost particles,
serialisation. Keep this test when the gap physics is added: it guards "behaves like xt.Cavity
when needed" (and, once in xtrack, that nothing changes for PSB, PS, SPS, LHC, FCC).
"""
import warnings

import numpy as np
import pytest
import xtrack as xt

from xtravel.beam_elements import RFGap

COORDS = ("x", "px", "y", "py", "zeta", "delta", "ptau", "rpp", "rvv", "s", "state", "p0c")


def _particles(n=2000, seed=1, **kw):
    rng = np.random.default_rng(seed)
    base = dict(p0c=0.5e9, mass0=xt.PROTON_MASS_EV, q0=1)
    base.update(kw)
    return xt.Particles(x=rng.normal(0, 2e-3, n), px=rng.normal(0, 1e-3, n),
                        y=rng.normal(0, 2e-3, n), py=rng.normal(0, 1e-3, n),
                        zeta=rng.normal(0, 0.05, n), delta=rng.normal(0, 2e-3, n), **base)


def _same(a, b):
    for k in COORDS:
        va, vb = np.asarray(getattr(a, k)), np.asarray(getattr(b, k))
        assert np.array_equal(va, vb), k


CASES = {
    "thin": dict(voltage=1.5e6, frequency=352.2e6, phase=0.7),
    "thin_negative_voltage": dict(voltage=-2e6, frequency=704.4e6, phase=-1.1),
    "thick_default": dict(length=0.3, voltage=1e6, frequency=352.2e6, phase=0.2, num_kicks=5),
    "thick_exact": dict(length=0.3, voltage=1e6, frequency=352.2e6, phase=0.2, num_kicks=3,
                        model="drift-kick-drift-exact"),
    "thick_rot_kick_rot": dict(length=0.2, voltage=1e6, frequency=352.2e6, num_kicks=4,
                               model="rot-kick-rot-high-order"),
    "lag_deg": dict(voltage=1e6, frequency=352.2e6, lag=30.0),
    "absolute_time": dict(voltage=1e6, frequency=352.2e6, phase=0.4, absolute_time=1),
}


@pytest.mark.parametrize("name", sorted(CASES))
def test_standalone_like_cavity(name):
    kw = CASES[name]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)        # deprecated lag
        cav, gap = xt.Cavity(**kw), RFGap(**kw)
    a, b = _particles(), _particles()
    cav.track(a)
    gap.track(b)
    _same(a, b)


def test_ions_and_lost_particles():
    kw = dict(voltage=3e6, frequency=101.28e6, phase=0.5)
    a = _particles(mass0=193.7e9, q0=54, p0c=4.2e9 * 208)
    for p in (a,):
        p.charge_ratio[::3] = 53 / 54
        p.chi[::3] = (53 / 54)
        p.state[::7] = 0
    b = a.copy()
    xt.Cavity(**kw).track(a)
    RFGap(**kw).track(b)
    _same(a, b)


@pytest.mark.parametrize("backtrack", [False, True])
def test_in_line_with_harmonic(backtrack):
    def line(cls):
        ln = xt.Line(elements=[xt.Drift(length=10.0), cls(voltage=2e6, harmonic=4, phase=0.3),
                               xt.Drift(length=5.0)])
        ln.particle_ref = xt.Particles(p0c=0.5e9, mass0=xt.PROTON_MASS_EV)
        ln.build_tracker()
        return ln
    la, lb = line(xt.Cavity), line(RFGap)
    a, b = _particles(), _particles()
    la.track(a, backtrack=backtrack)
    lb.track(b, backtrack=backtrack)
    _same(a, b)


def test_properties_and_serialisation():
    with pytest.raises(ValueError):
        RFGap(frequency=1e6, harmonic=3)
    with pytest.raises(RuntimeError):
        RFGap(voltage=1e6, harmonic=2).track(_particles(10))
    g = RFGap(length=0.1, voltage=1e6, frequency=352.2e6, phase=0.2, num_kicks=2,
              model="drift-kick-drift-exact")
    g2 = RFGap.from_dict(g.to_dict())
    assert g2.model == g.model == "drift-kick-drift-exact"
    a, b = _particles(), _particles()
    g.track(a)
    g2.track(b)
    _same(a, b)
    assert set(RFGap._xofields) >= set(xt.Cavity._xofields)
