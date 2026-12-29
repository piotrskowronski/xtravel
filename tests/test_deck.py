"""Deck reader: RdDeck tokenizer rules, ESETUP unit conversions, and bit-equality
with TRAVEL's own READDECK (when the instrumented build is available)."""
from pathlib import Path

import numpy as np
import pytest

from xtravel.constants import DEGREE
from xtravel.deck import card_data, deck_data, nint, read_deck, DeckError
from xtravel.reference.fortran import REFERENCE_DIR, fortran_deck_data, travel_executable

DATA = Path(__file__).parent / "data"
SYNTH = DATA / "synthetic_deck.txt"
DUMP_BUILD = "d452ecc+dump"
BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"


def write(tmp_path, text):
    p = tmp_path / "deck.txt"
    p.write_text(text)
    return p


def test_tokenizer_rules():
    d = read_deck(SYNTH)
    words = [c.words for c in d.cards]
    assert words[0] == [34, 1, 1]                  # file name -> file number
    assert words[1] == [33, 1, 2]                  # tabs, leading blanks, ';' glued
    assert words[3] == [24, -5, 0.3]               # comment in () dropped
    assert d.cards[16].label == "drift one"
    assert words[17] == [3, 0.15]                  # card over two lines, D exponent
    assert words[18] == [3, 1e-3]                  # text after ';' is ignored
    assert words[19] == [36, 3, 1] and d.files[2] == "out.txt"
    assert words[21] == [34, 0, 1]                 # repeated file name reuses number
    assert len(d.cards) == 22                      # nothing after SENTINEL
    assert d.cards[0].line == 4


def test_case_and_comment_lines(tmp_path):
    d = read_deck(write(tmp_path, "c lower-case comment\n  C indented comment\nrem x\n3 1 ;\n"))
    assert [c.words for c in d.cards] == [[3, 1]]


@pytest.mark.parametrize("text, err", [
    ("3 1 'unclosed ;\n", "filename not closed"),
    ('3 1 "unclosed ;\n', "label not closed"),
    ('3 1 "' + "x" * 33 + '" ;\n', "longer than 32"),
    ("3 (unclosed ;\n", "comments not closed"),
    ("DRIFT 1 ;\n", "cannot read number"),
])
def test_errors(tmp_path, text, err):
    with pytest.raises(DeckError, match=err):
        read_deck(write(tmp_path, text))


def test_nint():
    assert [nint(x) for x in (2.5, -2.5, 2.4999, -0.5, 0.49)] == [3, -3, 2, -1, 0]


def conv(tmp_path, card):
    return card_data(read_deck(write(tmp_path, card + " ;\n")).cards[0])


def test_unit_conversions(tmp_path):
    q = conv(tmp_path, "5 0.045 -38.5 1.0")
    assert q.tolist() == [5, 0.045, -38.5 * 0.1, 1.0 * 0.01, 0, 0, 0, 0]
    with pytest.raises(DeckError, match="Q29"):    # 4 words: WORK(5) read past DATUM (sic)
        conv(tmp_path, "22 -0.160165 -35.0 1.")
    c = conv(tmp_path, "22 1.5 -30 -2.4 0.95")
    assert c.tolist() == [22, 1.5e6, -30 * DEGREE, 2, 0.95]
    s = conv(tmp_path, "24 62.44 0.1 0.2")
    assert s.tolist() == [24, 62.44e-3, 0.1 * 0.01, 0.2 * 0.01, 10, 20, 0, 0, 0, 0]
    s = conv(tmp_path, "24 -5 -0.3 7 7")                 # Coulomb: only the threshold
    assert s.tolist() == [24, -5e-3, 0.3 * 0.01, 0, 0, 0, 0, 0, 0, 0]
    a = conv(tmp_path, "15 1.1 1.2 1.3 1.4 -1.5")
    assert a[1] == (1.1 * 0.01) ** 2 and a[4] == 0.5 * (1.4 * 0.01) ** 2 and a[5] == 1.5 * 0.01
    assert conv(tmp_path, "16 -60").tolist() == [16, -60 * DEGREE]
    assert conv(tmp_path, "23 4.4").tolist() == [23, 4]
    assert conv(tmp_path, "7 1 2 3 4 5 6").tolist() == [
        7, 0.01, 0.002, 0.03, 0.004, 5 * DEGREE, 0.06]


def test_every_card_supported(tmp_path):
    """M6: every card type TRAVEL reads (NU) is converted (card 11 then refused: Q49)."""
    from xtravel.deck import NU, SUPPORTED
    assert set(NU) <= SUPPORTED
    assert conv(tmp_path, "31 0.6").tolist() == [31, 1]          # NINT(WORK(2))
    assert conv(tmp_path, "31 0.4").tolist() == [31, 0]


def test_column_conversion(tmp_path):
    assert conv(tmp_path, "27 0.2 0.1 2").tolist() == [27, 0.2, 0.1 * 1.0e6, 2 * 0.01]   # MV, cm


def test_solenoid_conversion(tmp_path):
    assert conv(tmp_path, "19 0.2 4.05").tolist() == [19, 0.2, 4.05 * 0.1]   # kG -> T


def _have_dump_build():
    # travel_executable raises when the build is missing; that must skip, not error.
    try:
        travel_executable(DUMP_BUILD)
    except FileNotFoundError:
        return False
    return True


needs_fortran = pytest.mark.skipif(
    not _have_dump_build() or not BEAM.exists(),
    reason="instrumented TRAVEL build d452ecc+dump (README, Bootstrap) not available")


@needs_fortran
@pytest.mark.parametrize("deck", [SYNTH, Path.home() / "cern/travel/tests/dtl/DTL.txt"],
                         ids=lambda p: p.name)
def test_bit_identical_to_fortran(deck, tmp_path):
    py = deck_data(read_deck(deck))
    fo = fortran_deck_data(deck, BEAM, tmp_path / "run", commit=DUMP_BUILD)
    assert py.shape == fo.shape
    assert np.array_equal(py.view(np.uint64), fo.view(np.uint64))


@pytest.mark.parametrize("body,ok", [
    ('6 1 0.1;', False),                  # card 6 needs 5 words (NBPARAM)
    ('6 1 0.1 0 0;', True),
    ('6 1 0.1 0 0 1 1 1 1 1 1 0;', True),  # optional random addition, up to NU = 12
    ('5 0.1 1 1 0;', False),              # card 5: 4 words, or all 8 (fringes)
    ('5 0.1 1 1 0 0 0 0;', True),
    ('2 352.2 5;', True),
    ('2 352.2 5 1;', False),              # too many
    ('8 1 1 1 1 1;', False),
])
def test_rdnew_word_count(body, ok, tmp_path):
    """RDNEW's check of the number of words per card (NBPARAM, NU), as TRAVEL (fatal)."""
    from xtravel.deck import DeckError, read_deck
    f = tmp_path / "d.txt"
    f.write_text(body + '\n3 0.1 "d";\nSENTINEL\n')
    if ok:
        read_deck(f)
    else:
        with pytest.raises(DeckError):
            read_deck(f)


def test_reads_beyond_datum_refused(tmp_path):
    """Q29: DATUM has as many elements as the longest card; ESETUP of card 28 reads WORK(4:12) and
    card 82 WORK(5) unconditionally: beyond DATUM TRAVEL reads garbage (a card 28 then hangs in
    DTRM). Refused; fine when a longer card makes DATUM large enough (then the words are 0)."""
    from xtravel.deck import DeckError, read_deck
    short = tmp_path / "short.txt"
    short.write_text('28 1 -2 3.69 0.482 1.2e-5;\n3 0.1 "d";\nSENTINEL\n')
    with pytest.raises(DeckError, match="Q29"):
        deck_data(read_deck(short))
    f82 = tmp_path / "f82.txt"
    f82.write_text('82 1 -0.001 0.0005;\n3 0.1 "d";\nSENTINEL\n')
    with pytest.raises(DeckError, match="Q29"):
        deck_data(read_deck(f82))
    ok = tmp_path / "ok.txt"
    ok.write_text('82 1 -0.001 0.0005;\n24 62.44 0 0 0 0 0 0 0 0;\n3 0.1 "d";\nSENTINEL\n')
    assert deck_data(read_deck(ok))[4] == 0.0
