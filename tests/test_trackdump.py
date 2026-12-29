"""Tracking dumps from the instrumented TRAVEL build (patches 0002 + 0003, D13):
the dump is complete and exact, and switching it on does not change TRAVEL's results."""
import dataclasses
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from xtravel.reference.fortran import read_trackdump, run_travel, travel_executable
from xtravel.io import read_dat, write_dat

DECK = Path(__file__).parent / "data" / "dtl_first_cell.txt"
DTL_BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"
PLAIN, DUMP = "d452ecc", "d452ecc+dump"
NPART = 2000   # subsample: keeps every dump a few MB


def _have(*builds):
    try:
        for b in builds:
            travel_executable(b)
    except FileNotFoundError:
        return False
    return True


pytestmark = pytest.mark.skipif(
    not _have(PLAIN, DUMP) or not DTL_BEAM.exists(),
    reason="TRAVEL builds d452ecc and d452ecc+dump (README, Bootstrap) not available")


@pytest.fixture(scope="module")
def beam(tmp_path_factory):
    full = read_dat(DTL_BEAM)
    b = dataclasses.replace(full, cord=full.cord[:NPART].copy())
    path = tmp_path_factory.mktemp("beam") / "BEAM.DAT"
    write_dat(path, b)
    return path


def run(build, beam, workdir, **env):
    r = run_travel(travel_executable(build), beam, DECK, workdir, env=env, timeout=120)
    assert r.returncode == 0, r.stdout[-2000:]
    return r


@pytest.fixture(scope="module")
def dumped(beam, tmp_path_factory):
    r = run(DUMP, beam, tmp_path_factory.mktemp("dump"), XTRAVEL_DUMP="ELEM,SC")
    return r, read_trackdump(r.workdir / "TRACKDUMP.BIN")


def test_dump_does_not_change_results(beam, dumped, tmp_path):
    plain = run(PLAIN, beam, tmp_path / "plain")
    off = run(DUMP, beam, tmp_path / "off")
    assert "TRACKDUMP.BIN" not in off.outputs
    ref = read_dat(plain.beam_out)
    for r in (off, dumped[0]):
        assert read_dat(r.beam_out).same_data(ref)


def test_initial_and_final_records_are_exact(beam, dumped):
    r, recs = dumped
    assert recs[0].kind_name == "initial" and recs[0].ncard == 0
    assert recs[0].cord.tobytes() == read_dat(beam).cord.tobytes()
    last = [q for q in recs if q.kind_name == "after_card"][-1]
    out = read_dat(r.beam_out)
    alive = np.asarray(last.cord)[:, 6] == 0      # BEAMT.DAT holds alive particles only
    assert np.asarray(last.cord)[alive].tobytes() == out.cord.tobytes()
    assert last.scalars["p0"] == out.p0


def test_record_sequence(dumped):
    _, recs = dumped
    assert [q.seq for q in recs] == list(range(1, len(recs) + 1))
    cards = [(q.ncard, q.ntype) for q in recs if q.kind_name == "after_card"]
    # deck cards: 24 13 15 23 3 21 22 3 5 3 22 3
    assert [t for _, t in cards] == [24, 13, 15, 23, 3, 21, 22, 3, 5, 3, 22, 3]
    assert [c for c, _ in cards] == list(range(1, 13))
    # card 23 sets NS = 4: every drift and quadrupole gives 4 SC steps, each dumped before and after
    sc = Counter((q.ncard, q.kind_name) for q in recs if q.kind >= 2)
    for ncard, ntype in cards:
        n = 4 if ntype in (3, 5) else 0
        assert sc[(ncard, "before_sc")] == n and sc[(ncard, "after_sc")] == n
    for q in recs:
        if q.kind >= 2:
            assert 1 <= q.isc <= 4
    # the cavity (card 22) changes the reference momentum, nothing else does
    p0 = [q.scalars["p0"] for q in recs if q.kind_name == "after_card"]
    changed = [cards[i][1] for i in range(1, len(p0)) if p0[i] != p0[i - 1]]
    assert changed == [22, 22]


def test_card_filter(beam, dumped, tmp_path):
    r = run(DUMP, beam, tmp_path / "filtered", XTRAVEL_DUMP="ELEM,SC", XTRAVEL_DUMP_CARDS="8:9")
    recs = read_trackdump(r.workdir / "TRACKDUMP.BIN")
    assert recs[0].kind_name == "initial"
    assert {q.ncard for q in recs[1:]} == {8, 9}
    full = {(q.ncard, q.kind, q.isc): q for q in dumped[1] if q.ncard in (8, 9)}
    assert len(full) == len(recs) - 1
    for q in recs[1:]:
        assert q.cord.tobytes() == full[(q.ncard, q.kind, q.isc)].cord.tobytes()
