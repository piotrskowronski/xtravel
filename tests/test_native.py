"""Frame converters and native swaps (M4, D25)."""
from pathlib import Path

import numpy as np
import pytest
import xtrack as xt

from xtravel.beam_elements import (DriftTrv, QuadrupoleTrv, ToNativeTrv, ToTravelTrv,
                                   twopifreq_from_freq)
from xtravel.constants import CLIGHT
from xtravel.coords import beam_from_particles, particles_from_beam
from xtravel.deck import read_deck
from xtravel.io import flag_dead, read_dat
from xtravel.lattice import line_from_deck
from xtravel.native import swap_line
from xtravel.reference.validate import write_deck

DTL_BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"
pytestmark = pytest.mark.skipif(not DTL_BEAM.exists(), reason="TRAVEL test beam not available")


def _beam(n=5000):
    b = flag_dead(read_dat(DTL_BEAM))
    return type(b)(**{**b.__dict__, "cord": b.cord[:n].copy()})


def _track(beam, elements):
    line = xt.Line(elements=elements)
    line.config.XTRACK_GLOBAL_XY_LIMIT = None
    line.build_tracker()
    p = particles_from_beam(beam)
    line.track(p)
    return p


def _arr(p, k):
    order = np.argsort(p.particle_id)
    return np.asarray(getattr(p, k))[order]


def test_to_native_matches_coords():
    """The kernel converts exactly as coords.particles_from_beam(frame="native"), bit for bit."""
    beam = _beam()
    w = twopifreq_from_freq(beam.freq)
    p = _track(beam, [ToNativeTrv(twopifreq=w)])
    ref = particles_from_beam(beam, frame="native")
    alive = _arr(ref, "state") > 0
    for k in ("px", "py", "zeta", "charge_ratio", "chi", "x", "y", "delta"):
        assert np.array_equal(_arr(p, k)[alive], _arr(ref, k)[alive]), k
    p1 = beam.p0 * (1 + beam.cord[alive, 5])
    beta = p1 / np.sqrt(p1 ** 2 + beam.cord[alive, 8] ** 2)
    np.testing.assert_allclose(_arr(p, "rvv")[alive] * _arr(p, "beta0")[alive], beta, rtol=1e-15)


def test_roundtrip_within_ulps():
    beam = _beam()
    w = twopifreq_from_freq(beam.freq)
    p = _track(beam, [ToNativeTrv(twopifreq=w), ToTravelTrv(twopifreq=w)])
    back = beam_from_particles(p, beam).cord
    a = beam.cord[:, 6] == 0
    for j in range(9):
        np.testing.assert_allclose(back[a, j], beam.cord[a, j], rtol=4.5e-16, atol=0, err_msg=str(j))


@pytest.mark.parametrize("model", ["expanded", "exact"])
def test_one_drift_against_analytic(model):
    beam = _beam()
    w = twopifreq_from_freq(beam.freq)
    L = 0.5
    trv = beam_from_particles(_track(beam, [DriftTrv(length=L, ns=1, twopifreq=w)]), beam).cord
    nat = beam_from_particles(_track(beam, [ToNativeTrv(twopifreq=w), xt.Drift(length=L, model=model),
                                            ToTravelTrv(twopifreq=w)]), beam).cord
    a = beam.cord[:, 6] == 0
    c = beam.cord[a]
    xp, yp = c[:, 1], c[:, 3]
    p1 = beam.p0 * (1 + c[:, 5])
    beta = p1 / np.sqrt(p1 ** 2 + c[:, 8] ** 2)
    f_trv = np.sqrt(1 + np.tan(xp) ** 2 + np.tan(yp) ** 2)
    if model == "expanded":
        f, dx = 1 + (xp ** 2 + yp ** 2) / 2, 0 * xp
    else:
        f = 1 / np.sqrt(1 - xp ** 2 - yp ** 2)
        dx = L * xp * (f - 1)
    np.testing.assert_allclose(nat[a, 0] - trv[a, 0], dx, rtol=0, atol=1e-17)
    np.testing.assert_allclose(nat[a, 4] - trv[a, 4], w * L / (beta * CLIGHT) * (f - f_trv),
                               rtol=0, atol=1e-13)


def test_swap_line_structure(tmp_path):
    deck = write_deck(tmp_path / "d.txt", '23 2;\n3 0.2 "d1";\n3 0.3 "d2";\n5 0.1 0.5 0.01 0 0 0 0 "q";\n3 0.2 "d3";')
    beam = _beam(200)
    line, _ = line_from_deck(read_deck(deck), beam)
    els = lambda ln: [ln.element_dict[n] for n in ln.element_names]   # ln.elements gives views
    n_drift = sum(isinstance(e, DriftTrv) for e in els(line))
    assert n_drift == 3
    for how in ("expanded", "exact", "roundtrip"):
        s = swap_line(line, drift=how)
        types = [type(e).__name__ for e in els(s)]
        if how == "roundtrip":
            assert types.count("DriftTrv") == 3 and types.count("ToNativeTrv") == 3
        else:
            assert "DriftTrv" not in types and types.count("Drift") == 3
            # d1, d2 are separated by an AvgOutTrv, so every drift has its own converters
            assert types.count("ToNativeTrv") == types.count("ToTravelTrv") == 3
            lengths = [e.length for e in els(s) if type(e).__name__ == "Drift"]
            assert lengths == [0.2, 0.3, 0.2]
        assert any(isinstance(e, QuadrupoleTrv) for e in els(s))
    with pytest.raises(ValueError):
        swap_line(line, drift="bogus")


def test_one_quad_mat_kick_mat():
    """mat-kick-mat = TRAVEL's matrix in x, x', y, y'; the phase differs by the analytic amount
    (TRAVEL's trapezoid for the time of flight against xtrack's path integral)."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
    from m4_quad import analytic_dphi
    from xtravel.native import GradientQuadrupole
    beam = _beam()
    w = twopifreq_from_freq(beam.freq)
    L, B, a = 0.045, 0.6, 0.012          # 50 T/m
    trv = beam_from_particles(_track(beam, [QuadrupoleTrv(length=L, bstrength=B, raper=a, ns=1,
                                                          twopifreq=w)]), beam).cord
    nat = beam_from_particles(_track(beam, [ToNativeTrv(twopifreq=w),
                                            GradientQuadrupole(L / 2, B / a, "mat-kick-mat"),
                                            GradientQuadrupole(L / 2, B / a, "mat-kick-mat"),
                                            ToTravelTrv(twopifreq=w)]), beam).cord
    al = beam.cord[:, 6] == 0
    for j in range(4):
        np.testing.assert_allclose(nat[al, j], trv[al, j], rtol=0, atol=1e-13 * trv[al, j].std())
    an = analytic_dphi(beam.cord[al], beam.p0, w, L, B / a)
    assert np.abs(an).max() > 1e-9
    np.testing.assert_allclose(nat[al, 4] - trv[al, 4], an, rtol=0, atol=1e-13)


def test_swap_line_quad(tmp_path):
    deck = write_deck(tmp_path / "d.txt", '23 2;\n3 0.2 "d1";\n5 0.1 0.5 0.01 0 0 0 0 "q";\n3 0.2 "d3";')
    line, _ = line_from_deck(read_deck(deck), _beam(200))
    els = lambda ln: [ln.element_dict[n] for n in ln.element_names]
    s = swap_line(line, quad="mat-kick-mat")
    types = [type(e).__name__ for e in els(s)]
    assert "QuadrupoleTrv" not in types and types.count("GradientQuadrupole") == 1
    assert types.count("DriftTrv") == 2 and types.count("ToNativeTrv") == 1
    q = next(e for e in els(s) if type(e).__name__ == "GradientQuadrupole")
    orig = next(e for e in els(line) if isinstance(e, QuadrupoleTrv))
    assert q.length == orig.length and q.gradient == orig.bstrength / orig.raper
    both = swap_line(line, drift="expanded", quad="mat-kick-mat")   # AvgOutTrv after every card
    t2 = [type(e).__name__ for e in els(both)]
    assert t2.count("ToNativeTrv") == t2.count("ToTravelTrv") == 3
    assert t2.count("Drift") == 2 and t2.count("GradientQuadrupole") == 1
    with pytest.raises(ValueError):
        swap_line(line, quad="bogus")



@pytest.mark.parametrize("charge", [1.0, -1.0])
@pytest.mark.parametrize("how", ["cavity", "panofsky"])
def test_native_gap_matches_cavitytrv_on_axis(charge, how):
    """NativeGap (RFGap with TRAVEL's synchronous phase) = CavityTrv for a beam within 0.5 um of
    the axis, where the radial terms (and Q24) vanish: H- (CHARGE -1, negative VOLT) and protons.
    x' only for "panofsky": "cavity" has no RF kick (the size of the missing physics)."""
    import numpy as np
    import xtrack as xt
    from xtravel.beam_elements.cavity_trv import CavityTrv, TrvState
    from xtravel.coords import beam_from_particles, particles_from_beam
    from xtravel.io import TravelBeam
    from xtravel.native import swap_line
    rng = np.random.default_rng(7)
    n, mass, ekin = 3000, 0.93929, 0.05
    c = np.zeros((n, 9))
    c[:, 0], c[:, 2] = rng.normal(0, 1e-7, n), rng.normal(0, 1e-7, n)
    c[:, 1], c[:, 3] = rng.normal(0, 1e-3, n), rng.normal(0, 1e-3, n)
    c[:, 4], c[:, 5], c[:, 7], c[:, 8] = rng.normal(0, 0.3, n), rng.normal(0, 1e-3, n), charge, mass
    b = TravelBeam(p0=float(np.sqrt((mass + ekin) ** 2 - mass ** 2)), phi0=0.0, freq=352.2e6,
                   mass=mass, charge=charge, cord=c)

    def run(swap):
        st = TrvState(b.mass, b.charge, b.freq)
        line = xt.Line(elements=[CavityTrv(charge * 0.8e6, -0.6, 1, 0.0, st, nelm=1)])
        if swap:
            line = swap_line(line, gap=how)
        line.build_tracker()
        p = particles_from_beam(b)
        line.track(p)
        return beam_from_particles(p, b)
    ref, out = run(False), run(True)
    assert out.p0 == pytest.approx(ref.p0, rel=1e-14)
    assert np.max(np.abs(out.cord[:, 5] - ref.cord[:, 5])) < 1e-12        # dp
    if how == "panofsky":                                                 # RF kick ~1e-7 rad
        assert np.max(np.abs(out.cord[:, 1] - ref.cord[:, 1])) < 1e-13
    assert np.max(np.abs(out.cord[:, 4] - ref.cord[:, 4])) < 1e-13        # phase
