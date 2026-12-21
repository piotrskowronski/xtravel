"""M1 test 1a: DriftTrv against TRAVEL's own dumps, criterion 0 ULP (D10), identical loss set."""
from pathlib import Path

import pytest

from xtravel.beams import handpicked_beam
from xtravel.compare import compare_runs, snapshots_from_trackdump
from xtravel.coords import particles_from_beam
from xtravel.deck import read_deck
from xtravel.fortran import read_trackdump, run_travel, travel_executable
from xtravel.io import flag_dead, read_dat, write_dat
from xtravel.lattice import elements_from_deck, track_cards

DTL_BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"
DUMP = "d452ecc+dump"

DECKS = {
    "ns1": 'c M1 1a\r\n23 1;\r\n3 0.5 "drift";\r\nSENTINEL\r\n',
    "ns4": 'c M1 1a\r\n23 4;\r\n3 0.5 "drift";\r\nSENTINEL\r\n',
    # NS changes between drifts; default NS = 1 before any card 23; output cards in between
    "chain": ('c M1 1a chain\r\n3 0.1 "d1";\r\n23 4;\r\n3 0.37 "d2";\r\n34 1 \'RMSOut.xls\';\r\n'
              '3 1.234 "d3";\r\n23 3;\r\n3 0.0071 "d4";\r\nSENTINEL\r\n'),
}


def _have():
    try:
        travel_executable(DUMP)
    except FileNotFoundError:
        return False
    return DTL_BEAM.exists()


pytestmark = pytest.mark.skipif(not _have(), reason="TRAVEL d452ecc+dump build or DTL beam missing")


@pytest.fixture(scope="module")
def beams(tmp_path_factory):
    d = tmp_path_factory.mktemp("beams")
    dtl = read_dat(DTL_BEAM)
    out = {}
    for name, b in {"dtl": dtl, "handpicked": handpicked_beam(dtl)}.items():
        write_dat(d / f"{name}.DAT", b)
        out[name] = d / f"{name}.DAT"
    return out


@pytest.mark.parametrize("deck_name", list(DECKS))
@pytest.mark.parametrize("beam_name", ["dtl", "handpicked"])
def test_drift_bit_identical(deck_name, beam_name, beams, tmp_path):
    deck = tmp_path / "deck.txt"
    deck.write_bytes(DECKS[deck_name].encode())
    run = run_travel(travel_executable(DUMP), beams[beam_name], deck, tmp_path / "trv",
                     env={"XTRAVEL_DUMP": "ELEM"}, timeout=300)
    assert run.returncode == 0, run.stdout[-1500:]
    ref = snapshots_from_trackdump(read_trackdump(run.workdir / "TRACKDUMP.BIN"))
    beam = flag_dead(read_dat(beams[beam_name]))          # as TravMain reads it
    test = track_cards(elements_from_deck(read_deck(deck), beam), particles_from_beam(beam), beam)
    cmp = compare_runs(ref, test)
    assert cmp.passes(max_ulp=0), (cmp.max_ulp, cmp.missing_in_test, cmp.missing_in_ref,
                                   cmp.loss_sets_equal)
    assert len(cmp.steps) == len(read_deck(deck).cards) + 1


def test_flag_dead_rules():
    dtl = read_dat(DTL_BEAM)
    b = flag_dead(handpicked_beam(dtl))
    assert b.cord[-2, 6] == -1 and b.cord[-1, 6] == -1     # dead in file; dp = -1
    assert (b.cord[:-2, 6] == 0).all()


def test_unported_card_is_refused(tmp_path):
    deck = tmp_path / "deck.txt"
    deck.write_bytes(b'5 0.045 313.752 100 0 0 0 0 "quad";\r\nSENTINEL\r\n')
    with pytest.raises(NotImplementedError, match="card type 5"):
        elements_from_deck(read_deck(deck), read_dat(DTL_BEAM))
