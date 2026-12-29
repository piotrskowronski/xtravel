"""M1 tests 1a-1g (drift, quadrupole, aperture, cavity, RF phase, space charge in drifts and
quadrupoles): *Trv elements against TRAVEL's own dumps, criterion 0 ULP (D10), identical loss
set, same snapshots."""
import shutil
from pathlib import Path

import numpy as np
import pytest

from m1_cases import (DECAYFLAG, ABSORBER, FIELDABS, RANDOM_DET, ACCCOLUMN, NEWBEAM, APERTURE, BEND, CAVITY, DRIFT, FILTER, COULOMB, FIELDMAP, FRINGE, LINACFLAG, MATRIX, MULTIPOLE, QUAD, REMATCH, RFFREQ, RFPHASE,
                      ROTATION, SCALE, SELECT2D, SELECTND, SLIT, SMALL, SOLENOID, SPACECHARGE_DRIFT,
                      SPACECHARGE_QUAD, uses_sc)
from xtravel.beams import aperture_beam, handpicked_beam
from xtravel.deck import read_deck
from xtravel.fieldmap import write_test_maps
from xtravel.lattice import execution_order
from xtravel.reference.fortran import travel_executable
from xtravel.io import flag_dead, read_dat, write_dat
from xtravel.lattice import elements_from_deck
from xtravel.reference.validate import run_case, write_deck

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
    hp = handpicked_beam(dtl)
    c = hp.cord.copy()
    c[(c[:, 0] * c[:, 0] + c[:, 2] * c[:, 2]) == 0, 0] = 1e-6    # off axis: x^2 + y^2 > 0 (Q52)
    import dataclasses
    for name, b in {"dtl": dtl, "handpicked": hp, "boundary": aperture_beam(dtl),
                    "offaxis": dataclasses.replace(hp, cord=c)}.items():
        out[name] = d / f"{name}.DAT"
        write_dat(out[name], b)
    return out


CASES_M6 = ([("6r", k, v[1], b) for k, v in RANDOM_DET.items() for b in ("dtl", "boundary")]
            + [("6s", k, v[1], b) for k, v in FIELDABS.items() for b in ("dtl", "offaxis")]
            + [("6t", k, v[1], "dtl") for k, v in DECAYFLAG.items()])

CASES = ([("1a", k, v[1], b) for k, v in DRIFT.items() for b in ("dtl", "handpicked")]
         + [("1b", k, v[1], b) for k, v in QUAD.items() for b in ("dtl", "handpicked")]
         + [("1c", k, v[1], b) for k, v in APERTURE.items()
            for b in ("dtl", "handpicked", "boundary")]
         + [("1d", k, v[1], b) for k, v in CAVITY.items()
            for b in ("dtl", "handpicked", "boundary")]
         + [("1e", k, v[1], b) for k, v in RFPHASE.items() for b in ("dtl", "handpicked")]
         + [("1f", k, v[1], b) for k, v in SPACECHARGE_DRIFT.items()
            for b in ("dtl", "handpicked")]
         + [("1g", k, v[1], b) for k, v in SPACECHARGE_QUAD.items()
            for b in ("dtl", "handpicked")]
         + [(t, k, v[1], b) for t, group in (("1h", ROTATION), ("1i", BEND))
            for k, v in group.items() for b in ("dtl", "handpicked", "boundary")
            if not (uses_sc(v[1]) and b == "boundary")]   # NaN under SC crashes TRAVEL (Q16)
         + [("6a", k, v[1], b) for k, v in RFFREQ.items() for b in ("dtl", "handpicked")]
         + [(t, k, v[1], b) for t, group in (("6b", SCALE), ("6c", SLIT), ("6d", SELECT2D),
                                            ("6e", LINACFLAG), ("6f", FILTER), ("6g", SELECTND),
                                            ("6h", SOLENOID), ("6i", SMALL), ("6j", MATRIX),
                                            ("6k", MULTIPOLE), ("6l", FRINGE),
                                            ("6m", REMATCH), ("6n", COULOMB), ("6o", FIELDMAP),
                                            ("6p", ACCCOLUMN), ("6q", ABSORBER))
            for k, v in group.items() for b in ("dtl", "handpicked", "boundary")
            if not (uses_sc(v[1]) and b == "boundary")    # NaN under SC crashes TRAVEL (Q16)
            # the sextupole kick does not converge in NS (Q37): with NS = 4 handpicked particles
            # reach |x'| ~ 1e170 and TRAVEL's SC mesh crashes (SIGSEGV)
            and not (k == "sext_sc" and b == "handpicked")
            # NaN in the beam: TRAVEL's envelope QUICKSORT (card 72) crashes
            and not (k == "outputs" and b == "boundary")
            # NaN in the beam: EBMAP3DRFQ indexes QUAF with FLOOR(ABS(NaN) / DX) (Q49): SIGSEGV
            and not (k.startswith("rfq") and b == "boundary")
            # Coulomb's law is O(N^2): the DTL beam (89 204 particles) for one case only
            and not (k.startswith("clb_") and k != "clb_drift" and b == "dtl")])


CASES = CASES + CASES_M6


@needs_travel
@pytest.mark.parametrize("test,name,body,beam_name", CASES,
                         ids=[f"{t}-{n}-{b}" for t, n, _, b in CASES])
def test_bit_identical(test, name, body, beam_name, beams, tmp_path):
    deck = write_deck(tmp_path / "deck.txt", body, f"M1 {test} {name}")
    if "MAP" in body or "RFQ_" in body:
        write_test_maps(tmp_path)
    sc = uses_sc(body)
    cmp = run_case(deck, beams[beam_name], tmp_path / "trv", sc=sc)
    shutil.rmtree(tmp_path / "trv")            # TRAVEL output: up to ~100 MB per case
    assert cmp.passes(max_ulp=0), (cmp.max_ulp, cmp.missing_in_test, cmp.missing_in_ref,
                                   cmp.loss_sets_equal, cmp.dead_rows_identical,
                                   cmp.max_scalar_ulp)
    after_card = [s for s in cmp.steps if s.key[1] <= 1]
    assert len(after_card) == len(execution_order(read_deck(deck).cards)) + 1
    if sc:                                     # SC snapshots: pre and post of every kick
        n_pre = sum(s.key[1] == 2 for s in cmp.steps)
        assert n_pre > 0 and n_pre == sum(s.key[1] == 3 for s in cmp.steps)


@needs_travel
def test_flag_dead_rules():
    b = flag_dead(handpicked_beam(read_dat(DTL_BEAM)))
    dead = [i for i in range(b.n) if b.cord[i, 6] != 0]
    assert all(b.cord[i, 6] == -1 for i in dead) and len(dead) == 2


@needs_travel
@pytest.mark.parametrize("body,match", [
    ('6 1 2 3 4 5 6 7 8 9 10 11 "slit";', "random addition"),
    ('15 0.25 0 0 0 0 0 1;', "from file"),
    ('90 1;\n24 62.44;\n3 0.1 "d";', "SCMATRIX"),
])
def test_refused(body, match, tmp_path):
    deck = write_deck(tmp_path / "deck.txt", body)
    with pytest.raises(NotImplementedError, match=match):
        elements_from_deck(read_deck(deck), read_dat(DTL_BEAM))


@needs_travel
@pytest.mark.parametrize("body,match", [
    ('25 21 1 0;\n5 0.045 313.752 100 "quad";', "> 20"),
    ('5 0.1 3 2 1 4 0 0 "fringed";\n3 0.01 "short";\n5 0.1 3 2 0 0 0 0 "plain";', "too short"),
    ("11 0.1 'MAP_E.txt' 1 1 1 30 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 10;", "CANNOT OPEN FILE"),
])
def test_deck_errors(body, match, tmp_path):
    """Card 25 NM > 20 (out of DB(1:20)); a drift shorter than the fringe correction (TRAVEL:
    FATAL, EXIT): ENFRNG, left by the first quadrupole, shortens the drift before the second (Q39)."""
    from xtravel.deck import DeckError
    deck = write_deck(tmp_path / "deck.txt", body)
    with pytest.raises(DeckError, match=match):
        elements_from_deck(read_deck(deck), read_dat(DTL_BEAM))


@needs_travel
def test_sc_nan_refused(beams, tmp_path):
    """Q16: an alive particle with x = NaN makes XC NaN; TRAVEL's SCHEFF then indexes RSSQ with
    INT(NaN) and crashes (SIGSEGV). The port raises instead."""
    from xtravel.coords import particles_from_beam
    from xtravel.lattice import track_cards
    deck = write_deck(tmp_path / "deck.txt", SPACECHARGE_DRIFT["dyn_ns1"][1])
    beam = flag_dead(read_dat(beams["boundary"]))
    assert np.isnan(beam.cord[:, 0]).any()
    with pytest.raises(RuntimeError, match="SCHEFF"):
        track_cards(elements_from_deck(read_deck(deck), beam), particles_from_beam(beam), beam)


def _new_beam_file(path):
    import dataclasses
    dtl = read_dat(DTL_BEAM)
    c = dtl.cord[:777].copy()
    c[5, 6], c[9, 5] = 3.0, -1.5                  # dead in the file; no momentum (FLAGDEAD)
    write_dat(path, dataclasses.replace(dtl, cord=c, p0=dtl.p0 * 1.01, phi0=0.3,
                                        freq=dtl.freq * 2, mass=dtl.mass * 1.001))


@needs_travel
@pytest.mark.parametrize("key", list(NEWBEAM))
def test_new_beam(key, beams, tmp_path):
    """Card 87 (D41): the handpicked beam (21 particles) replaced by 777 particles mid-deck."""
    body = NEWBEAM[key][1]
    _new_beam_file(tmp_path / "NEW.DAT")
    deck = write_deck(tmp_path / "deck.txt", body, key)
    cmp = run_case(deck, beams["handpicked"], tmp_path / "trv", sc="24 " in body)
    assert cmp.passes(max_ulp=0), cmp.max_ulp
    assert cmp.steps[-1].n_alive_test == 775


@needs_travel
def test_new_beam_not_in_line(tmp_path):
    from xtravel.lattice import line_from_deck
    _new_beam_file(tmp_path / "NEW.DAT")
    deck = write_deck(tmp_path / "deck.txt", NEWBEAM["nb_drift"][1])
    with pytest.raises(NotImplementedError, match="card 87"):
        line_from_deck(read_deck(deck), read_dat(DTL_BEAM))


RANDOM_STAT = {
    "r1_spread": ('3 0.1 "d";\n1 0.1 1 0.1 1 5 1;\n3 0.1 "d2";\n5 0.1 3 2 "q";',
                  '3 0.1 "d";\n1 0.1 1 0.1 1 5 1.05;\n3 0.1 "d2";\n5 0.1 3 2 "q";'),
    "decay": ('31 1;\n23 4;\n3 1 "d";\n5 0.1 0.3 2 "q";\n3 20 "long";',
              '31 1;\n23 4;\n3 1.1 "d";\n5 0.1 0.3 2 "q";\n3 22 "long";'),
    "ab_scat": ('23 2;\n10 0.00001 6 12.011 2.2 78e-9 0.1 42.7 1 0;\n3 0.1 "d2";',
                '23 2;\n10 0.00001 6 12.011 2.2 78e-9 0.1 42.7 1.05 0;\n3 0.1 "d2";'),
}


@needs_travel
@pytest.mark.parametrize("key", list(RANDOM_STAT))
def test_random_statistical(key, beams, tmp_path):
    """Random cards (D39, D42): TRAVEL's generator is seeded from the OS (Q50), so the beams are
    compared by moments (5 standard errors); a 5 % (decay: 10 % longer drifts) change must fail."""
    from xtravel.reference.compare import snapshots_from_trackdump
    from xtravel.coords import particles_from_beam
    from xtravel.reference.fortran import read_trackdump
    from xtravel.lattice import track_cards
    from xtravel.reference.validate import compare_statistical, run_statistical
    body, altered = RANDOM_STAT[key]
    beam_file = beams["dtl"]
    if key == "decay":                         # half pions, half muons (DTL coordinates)
        import dataclasses
        from xtravel.constants import MASSMU, MASSPI
        from xtravel.io import write_dat
        b = read_dat(beam_file)
        c = b.cord.copy()
        c[:, 8] = MASSPI
        c[1::2, 8] = MASSMU
        beam_file = tmp_path / "pimu.dat"
        write_dat(beam_file, dataclasses.replace(b, mass=MASSPI, cord=c))
    deck = write_deck(tmp_path / "deck.txt", body, key)
    res = run_statistical(deck, beam_file, tmp_path / "trv", seed=1)
    assert res.passes, list(zip(res.keys, res.worst))
    ref = snapshots_from_trackdump(read_trackdump(tmp_path / "trv" / "TRACKDUMP.BIN"))
    beam = flag_dead(read_dat(beam_file))
    deck2 = write_deck(tmp_path / "deck2.txt", altered, key)
    test = track_cards(elements_from_deck(read_deck(deck2), beam, seed=1),
                       particles_from_beam(beam), beam)
    assert not compare_statistical(ref, test).passes
