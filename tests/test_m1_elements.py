"""M1 tests 1a (drift) and 1b (quadrupole): *Trv elements against TRAVEL's own dumps,
criterion 0 ULP (D10), identical loss set, same snapshots."""
from pathlib import Path

import pytest

from m1_cases import APERTURE, CAVITY, DRIFT, QUAD, RFPHASE
from xtravel.beams import aperture_beam, handpicked_beam
from xtravel.deck import read_deck
from xtravel.fortran import travel_executable
from xtravel.io import flag_dead, read_dat, write_dat
from xtravel.lattice import elements_from_deck
from xtravel.validate import run_case, write_deck

DTL_BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"


def _have():
    try:
        travel_executable("d452ecc+dump")
    except FileNotFoundError:
        return False
    return DTL_BEAM.exists()


needs_travel = pytest.mark.skipif(not _have(), reason="TRAVEL d452ecc+dump or DTL beam missing")


@pytest.fixture(scope="module")
def beams(tmp_path_factory):
    d = tmp_path_factory.mktemp("beams")
    dtl = read_dat(DTL_BEAM)
    out = {}
    for name, b in {"dtl": dtl, "handpicked": handpicked_beam(dtl),
                    "boundary": aperture_beam(dtl)}.items():
        out[name] = d / f"{name}.DAT"
        write_dat(out[name], b)
    return out


CASES = ([("1a", k, v[1], b) for k, v in DRIFT.items() for b in ("dtl", "handpicked")]
         + [("1b", k, v[1], b) for k, v in QUAD.items() for b in ("dtl", "handpicked")]
         + [("1c", k, v[1], b) for k, v in APERTURE.items()
            for b in ("dtl", "handpicked", "boundary")]
         + [("1d", k, v[1], b) for k, v in CAVITY.items()
            for b in ("dtl", "handpicked", "boundary")]
         + [("1e", k, v[1], b) for k, v in RFPHASE.items() for b in ("dtl", "handpicked")])


@needs_travel
@pytest.mark.parametrize("test,name,body,beam_name", CASES,
                         ids=[f"{t}-{n}-{b}" for t, n, _, b in CASES])
def test_bit_identical(test, name, body, beam_name, beams, tmp_path):
    deck = write_deck(tmp_path / "deck.txt", body, f"M1 {test} {name}")
    cmp = run_case(deck, beams[beam_name], tmp_path / "trv")
    assert cmp.passes(max_ulp=0), (cmp.max_ulp, cmp.missing_in_test, cmp.missing_in_ref,
                                   cmp.loss_sets_equal, cmp.dead_rows_identical,
                                   cmp.max_scalar_ulp)
    assert len(cmp.steps) == len(read_deck(deck).cards) + 1


@needs_travel
def test_flag_dead_rules():
    b = flag_dead(handpicked_beam(read_dat(DTL_BEAM)))
    dead = [i for i in range(b.n) if b.cord[i, 6] != 0]
    assert all(b.cord[i, 6] == -1 for i in dead) and len(dead) == 2


@needs_travel
@pytest.mark.parametrize("body,match", [
    ('6 1 2 3 4 5 6 7 8 9 10 11 "slit";', "card type 6"),
    ('5 0.045 313.752 100 1 4 0 0 "quad with entry fringe";', "fringe"),
    ('5 0.045 313.752 100 0 0 1 4 "quad with exit fringe";', "fringe"),
    ('15 0.25 0 0 0 0 0 1;', "from file"),
])
def test_refused(body, match, tmp_path):
    deck = write_deck(tmp_path / "deck.txt", body)
    with pytest.raises(NotImplementedError, match=match):
        elements_from_deck(read_deck(deck), read_dat(DTL_BEAM))
