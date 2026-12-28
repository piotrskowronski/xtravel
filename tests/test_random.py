"""xtravel's generator for the random cards (D39)."""
import numpy as np

from xtravel.beam_elements import TrvRandom
from xtravel.beam_elements.decay_trv import decayable
from xtravel.constants import MASSH, MASSMU, MASSPI


def test_seeded():
    assert np.array_equal(TrvRandom(3).uniform(5), TrvRandom(3).uniform(5))


def test_gauss_saved_deviate():
    """GAUSSDEV keeps the second deviate of a pair for the next call: gauss(3) then gauss(1) give
    gauss(4) (a later call draws a new batch of uniforms: the stream differs anyway, D39)."""
    a = TrvRandom(7)
    split = np.concatenate([a.gauss(3), a.gauss(1)])
    assert np.array_equal(split, TrvRandom(7).gauss(4))
    assert a.iset == 0


def test_gauss_moments():
    g = TrvRandom(1).gauss(200001)
    assert abs(g.mean()) < 5 / np.sqrt(len(g))
    assert abs(g.var() - 1) < 5 * np.sqrt(2 / len(g))


def test_decayable():
    assert decayable([MASSH, MASSH]) == 0
    assert decayable([MASSPI * 1.009, MASSMU, MASSH, MASSMU * 1.011]) == 2
