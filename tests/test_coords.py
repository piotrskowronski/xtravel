"""TRAVEL beam <-> xt.Particles: exact in the TRAVEL frame, <= 2 ULP in the native frame."""
import numpy as np
import pytest

from xtravel.coords import LOST_TRV, beam_from_particles, particles_from_beam
from xtravel.io import TravelBeam


def beam(freq=352.21e6, n=2000, seed=3):
    r = np.random.default_rng(seed)
    cord = np.zeros((n, 9))
    cord[:, [0, 2]] = r.normal(0, 2e-3, (n, 2))
    cord[:, [1, 3]] = r.normal(0, 2e-3, (n, 2))
    cord[:, 4] = r.normal(0, 0.2, n)
    cord[:, 5] = r.normal(0, 3e-3, n)
    cord[::97, 6] = 17                       # lost at card 17
    cord[5, 6] = -1                          # lost on input
    cord[:, 7], cord[:, 8] = -1.0, 0.939
    return TravelBeam(p0=0.0751352692, phi0=0.0, freq=freq, mass=0.939, charge=-1.0, cord=cord)


def ulps(a, b):
    return np.abs(a.view(np.int64) - b.view(np.int64))


@pytest.mark.parametrize("freq", [352.21e6, 0.0])
def test_travel_frame_exact(freq):
    b = beam(freq)
    p = particles_from_beam(b, "travel")
    o = np.argsort(p.particle_id)           # xsuite moves lost particles to the end
    assert (p.state[o][b.cord[:, 6] != 0] == LOST_TRV).all()
    assert p.at_element[o][5] == -1 and p.at_element[o][0] == 17
    bb = beam_from_particles(p, b, "travel")
    assert bb.p0 == b.p0 and np.array_equal(bb.cord.view(np.uint64), b.cord.view(np.uint64))


def test_native_frame_meaning_and_precision():
    b = beam()
    b.cord[:, 6] = 0                         # keep the particle order for the checks below
    p = particles_from_beam(b, "native")
    c = b.cord
    beta0 = b.p0 / np.hypot(b.p0, b.mass)
    assert p.p0c[0] == b.p0 * 1e9 and p.mass0 == b.mass * 1e9
    np.testing.assert_allclose(p.px, c[:, 1] * (1 + c[:, 5]), rtol=0, atol=0)
    late = c[:, 4] > 0                       # positive phase = late = negative zeta
    assert (p.zeta[late] < 0).all()
    np.testing.assert_allclose(p.zeta, -beta0 * 299792458 * c[:, 4] / (2 * np.pi * b.freq),
                               rtol=1e-15)
    bb = beam_from_particles(p, b, "native")
    assert ulps(bb.cord, c).max() <= 2
