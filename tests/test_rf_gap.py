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


# ---- Stage 2: gap physics (radial_model, transit_time_factor, update_p0c) -------------------

from xtravel.reference.rf_gap_reference import from_particles, thin_gap  # noqa: E402


def _gap_particles(ions=False, n=4000, seed=5):
    rng = np.random.default_rng(seed)
    if ions:
        mass0, q0, ekin = 193.7e9, 54.0, 4.2e6 * 208
    else:
        mass0, q0, ekin = xt.PROTON_MASS_EV, 1.0, 3e6
    p0c = np.sqrt((mass0 + ekin) ** 2 - mass0 ** 2)
    p = xt.Particles(p0c=p0c, mass0=mass0, q0=q0,
                     x=rng.normal(0, 3e-3, n), px=rng.normal(0, 2e-3, n),
                     y=rng.normal(0, 3e-3, n), py=rng.normal(0, 2e-3, n),
                     zeta=rng.normal(0, 0.02, n), delta=rng.normal(0, 3e-3, n))
    if ions:
        cr = np.where(rng.random(n) < 0.3, 53 / 54, 1.0)
        p.charge_ratio[:] = cr
        p.chi[:] = cr
    return p


def _close(a, b, rel=1e-12):
    a, b = np.asarray(a, float), np.asarray(b, float)
    assert np.max(np.abs(a - b)) <= rel * max(np.max(np.abs(b)), 1.0), np.max(np.abs(a - b))


@pytest.mark.parametrize("ions", [False, True])
@pytest.mark.parametrize("update", [0, 1])
@pytest.mark.parametrize("ttf", [1.0, 0.83])
def test_gap_matches_reference_model(ions, update, ttf):
    """C kernel = independent NumPy model (physical momenta, SciPy Bessel) to rounding."""
    p = _gap_particles(ions)
    ref = thin_gap(from_particles(p), 0.8e6, 352.2e6, 0.4, ttf, bool(update))
    RFGap(voltage=0.8e6, frequency=352.2e6, phase=0.4, radial_model=1, update_p0c=update,
          transit_time_factor=ttf).track(p)
    for k in ("x", "y", "zeta"):
        _close(getattr(p, k), ref[k], 1e-15)
    for k in ("px", "py"):
        _close(getattr(p, k), ref[k], 1e-13)
    # absolute in 1 + delta: xtrack's add_to_energy (pzeta -> delta, as in xt.Cavity) loses
    # ~1/beta0 ULP at 3 MeV (beta0 = 0.08): measured 3.5e-14
    _close(p.delta, ref["delta"], 2e-13)
    assert p.p0c[0] == pytest.approx(ref["p0c"], rel=1e-15)
    moved = np.abs(np.asarray(p.px) - np.asarray(_gap_particles(ions).px))
    assert np.max(moved) > 1e-5                     # the RF (de)focusing is really there


def test_model_with_travel_approximations_matches_cavitytrv():
    """Model with TRAVEL's approximations (native frame) = CavityTrv (TRAVEL frame), card 22."""
    from xtravel.beam_elements.cavity_trv import CavityTrv, TrvState
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.io import TravelBeam
    rng = np.random.default_rng(2)
    n, mass, ekin, freq = 5000, 0.93827208816, 0.003, 352.2e6
    c = np.zeros((n, 9))
    c[:, 0], c[:, 1], c[:, 2], c[:, 3] = (rng.normal(0, s, n) for s in (3e-3, 2e-3, 3e-3, 2e-3))
    c[:, 4], c[:, 5], c[:, 7], c[:, 8] = rng.normal(0, 0.3, n), rng.normal(0, 3e-3, n), 1.0, mass
    b = TravelBeam(p0=np.sqrt((mass + ekin) ** 2 - mass ** 2), phi0=0.0, freq=freq, mass=mass,
                   charge=1.0, cord=c)
    volt, dphi, harm = 0.4e6, -1.2, 1
    pt = particles_from_beam(b, "travel")
    CavityTrv(volt, dphi, harm, 0.0, TrvState(b.mass, b.charge, b.freq), nelm=1).track(pt)
    bt = beam_from_particles(pt, b, "travel")
    pn = particles_from_beam(b, "native")
    r = thin_gap(from_particles(pn), volt, harm * freq, dphi + np.pi / 2, 1.0, True, travel=True)
    for k in ("px", "py", "zeta", "delta"):
        getattr(pn, k)[:] = r[k]
    pn.p0c[:] = r["p0c"]
    bm = beam_from_particles(pn, b, "native")
    assert bm.p0 == pytest.approx(bt.p0, rel=1e-13)
    for col, tol in ((1, 1e-14), (3, 1e-14), (4, 1e-14), (5, 1e-12)):
        assert np.max(np.abs(bm.cord[:, col] - bt.cord[:, col])) < tol, col


def test_radial_model_zero_with_update_is_cavity_plus_reference_update():
    p0 = _gap_particles()
    a, b = p0.copy(), p0.copy()
    g = RFGap(voltage=0.8e6, frequency=352.2e6, phase=0.4, update_p0c=1)
    g.track(b)
    xt.Cavity(voltage=0.8e6, frequency=352.2e6, phase=0.4).track(a)
    xt.ReferenceEnergyIncrease(Delta_p0c=float(b.p0c[0] - a.p0c[0])).track(a)
    for k in ("x", "px", "y", "py", "zeta", "delta"):
        _close(getattr(a, k), getattr(b, k), 1e-12)


def test_gap_refusals_and_losses():
    with pytest.raises(ValueError):
        RFGap(length=0.1, voltage=1e6, frequency=1e8, radial_model=1)
    with pytest.raises(ValueError):
        RFGap(voltage=1e6, frequency=1e8, radial_model=2)
    p = _gap_particles(n=100)                                # 3 MeV protons, -20 MV: stopped
    p.zeta[:] = 0.0                                          # all at the RF crest
    RFGap(voltage=-20e6, frequency=352.2e6, phase=np.pi / 2, radial_model=1).track(p)
    assert np.all(np.asarray(p.state) == -60)
    line = xt.Line(elements=[xt.Drift(length=1.0),
                             RFGap(voltage=1e6, frequency=352.2e6, radial_model=1)])
    line.particle_ref = xt.Particles(p0c=1e9, mass0=xt.PROTON_MASS_EV)
    line.build_tracker()
    p = _gap_particles(n=50)
    line.track(p, backtrack=True)
    assert np.all(np.asarray(p.state) == -32)                 # XT_BACKTRACK_NOT_SUPPORTED
