"""N3 (M4.4): gap phases from the synchronous particle instead of the beam mean energy WC.

reference="synchronous" makes the phases independent of the beam, so they can be fixed in advance
(freeze_gap_phases): a native line with frozen phases must then be bit-identical to the same line
computing them during tracking. The default reference "beam" is TRAVEL (checked bit for bit by the
M1/M2 tests)."""
from pathlib import Path

import numpy as np
import pytest

from m1_cases import RFPHASE
from xtravel.beams import handpicked_beam
from xtravel.coords import beam_from_particles, particles_from_beam
from xtravel.deck import read_deck
from xtravel.io import flag_dead, read_dat
from xtravel.lattice import line_from_deck
from xtravel.native import freeze_gap_phases, set_reference, swap_line
from xtravel.reference.validate import write_deck

DTL_BEAM = Path.home() / "cern/travel/tests/dtl/DTL_IN.DAT"
pytestmark = pytest.mark.skipif(not DTL_BEAM.exists(), reason="DTL beam missing")
BODY = RFPHASE["dtl_cells"][1] + "\n" + RFPHASE["long_drift_wrap"][1].split("\n", 1)[1]


def run(deck, beam, reference, native=False, frozen=None):
    line, _ = line_from_deck(read_deck(deck), beam)
    if native:
        line = swap_line(line, drift="exact", quad="mat-kick-mat-exact", gap="panofsky")
    state = set_reference(line, reference)
    if frozen is not None:
        assert freeze_gap_phases(line, frozen) > 0
    line.build_tracker()
    p = particles_from_beam(beam)
    line.track(p)
    return beam_from_particles(p, beam), list(state.gap_phases)


@pytest.fixture(scope="module")
def deck(tmp_path_factory):
    return write_deck(tmp_path_factory.mktemp("n3") / "deck.txt", BODY, "N3 test")


def test_synchronous_phases_do_not_depend_on_the_beam(deck):
    dtl = flag_dead(read_dat(DTL_BEAM))
    _, a = run(deck, dtl, "synchronous")
    _, b = run(deck, handpicked_beam(dtl), "synchronous")
    _, c = run(deck, dtl, "beam")
    assert len(a) >= 5 and a == b                      # bit for bit
    assert a[0] == c[0] and a[1:] != c[1:]             # first gap DPHI; then WC matters


def test_frozen_phases_bit_identical(deck):
    dtl = flag_dead(read_dat(DTL_BEAM))
    end, phases = run(deck, dtl, "synchronous", native=True)
    end2, _ = run(deck, dtl, "synchronous", native=True, frozen=phases)
    assert np.array_equal(end.cord.view(np.uint64), end2.cord.view(np.uint64)) and end.p0 == end2.p0
