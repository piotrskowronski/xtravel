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
from xtravel.validate import write_deck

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
